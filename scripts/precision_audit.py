"""
Hand-adjudicated precision estimation for ProxiPDB.

The problem
-----------
Both benchmarks in this project measure **recall**: the keyword comparison
against the internal reference set, and `external_validation.ipynb` against
TPDdb and PROTAC-DB. Neither measures **precision**, because there is no
external list of structures that are *not* ligand-bridged ternary complexes.
Precision has to be sampled and adjudicated by hand.

This module makes that cheap and reproducible:

1. :func:`draw_sample` takes a stratified random sample of pipeline hits with
   a fixed seed, and writes a CSV worklist carrying every piece of evidence
   needed to judge an entry — plus PDBe and RCSB links — so the adjudicator
   never has to re-derive anything from the pickles.
2. The adjudicator fills ``verdict`` in a spreadsheet, and for a decided
   row the column that records its kind: ``bridge_class`` for a true
   positive, ``fp_reason`` for a false positive (``unsure_reason`` for an
   undecided one, optional).
3. :func:`score_precision` reads it back and reports precision per stratum
   and overall, with Wilson confidence intervals and an explicit bound on
   the undecided cases.

Two precision questions, not one
--------------------------------
They have different denominators and different answers, and conflating them
is the main way a precision figure misleads:

- **Structural precision.** Of the entries in ``df_final_all``, how many
  really are a single ligand copy bridging two distinct proteins? This is
  the claim the pipeline makes, and the one that can be checked from the
  deposited coordinates.
- **Degrader precision.** Of the entries in the UPS-filtered modality
  subsets, how many really are targeted-degradation complexes? This needs
  the literature, not just the structure, and the UPS set is keyword-derived
  and known to include substrates (``assumptions.md`` §11n).

:func:`draw_sample` stratifies so both can be answered from one worklist.

Adjudication: two questions, recorded separately
-------------------------------------------------
The scope of the resource includes natural glues, so a promiscuous molecule
can be a genuine bridge. Whether a molecule is promiscuous therefore does not
decide a verdict; the role it plays at the interface does. Each row is judged
in two steps (``assumptions.md`` §29c):

1. **Structure.** Does one copy of the ligand contact two distinct proteins
   at a real interface? If not, ``false_positive`` with a structural reason
   (``single_protein_pocket``, ``crystal_packing``, ``homodimer_only``,
   ``peptide_additive``, ``annotation_error``).
2. **Role.** If it does, does the association depend on the ligand? The
   test is the same for designed and natural ligands; only the qualifier
   records the origin. A ligand the association depends on is a
   ``true_positive`` with ``bridge_class`` ``designed`` or ``natural_glue``.
   A ligand in a constitutive complex - one that forms stably without it -
   is a ``false_positive``: ``constitutive_complex_ligand`` when the ligand
   is designed (an inhibitor at the tubulin or RabGGTase heterodimer
   interface), ``cofactor_ride_along`` when it is endogenous. A
   crystallisation additive (``crystallisation_additive``) and a
   co-substrate at a catalytic interface (``catalytic_cosubstrate``) are
   false positives too. These four are ligand-bridged pairs, so the
   structural reading counts them as true positives.

A row the coordinates and the literature do not settle is ``unsure``, with a
note naming the class it may belong to.

Sampling
--------
Equal allocation per stratum by default. The strata differ in size by two
orders of magnitude (8,234 broad entries against 46 hooks), so a
proportional sample of 100 would put ~0 hooks in it and say nothing about
the modality subsets. Equal allocation gives each stratum a usable estimate;
:func:`score_precision` then reweights by true stratum size for the overall
figure, so the headline number is still unbiased for the population.

Usage
-----
    from scripts import precision_audit as pa

    # once, to produce the worklist
    sample = pa.draw_sample(df_all, modality_frames, n=100, random_state=20261019)
    pa.write_worklist(sample, "../outputs/precision_audit_worklist.csv")

    # ... adjudicate the CSV by hand, filling the `verdict` column ...

    scored = pa.score_precision("../outputs/precision_audit_worklist.csv")
    print(pa.format_precision(scored))
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd

# --------------------------------------------------------------------------
# The verdict vocabulary
# --------------------------------------------------------------------------
#: Version of the adjudication vocabulary. Recorded in the instructions file
#: and in the results table, so a precision figure can be traced to the rule
#: it was scored under. "2026-12-03" introduced ``bridge_class``, narrowed
#: ``cofactor_ride_along`` and added ``crystallisation_additive``,
#: ``catalytic_cosubstrate``, ``constitutive_complex_ligand`` and
#: ``unsure_reason`` (``assumptions.md`` §29h).
#: Figures scored before it are old-rule figures.
VOCABULARY_VERSION = "2026-12-03"

#: What the adjudicator may write in the ``verdict`` column. Anything else is
#: reported as unrecognised rather than silently dropped.
VERDICTS: dict[str, str] = {
    "true_positive":
        "one ligand copy contacts two distinct proteins at a real interface, "
        "and their association depends on the ligand (a designed bridge or a "
        "natural glue) - fill bridge_class",
    "false_positive":
        "not a ligand-bridged protein pair, or a bridge by a ligand the "
        "association does not depend on - fill fp_reason",
    "unsure":
        "the coordinates and the literature do not settle it; counted as a "
        "bound, not a result - name the candidate class in verdict_note",
}

#: For a ``true_positive``: what kind of bridge it is. Lets natural-glue
#: precision be reported apart from designed-chemistry precision, in line
#: with the designed and endogenous layers of ``proximity_layers``.
BRIDGE_CLASSES: dict[str, str] = {
    "designed":
        "a designed or drug-like compound on which the association of the "
        "two proteins depends: a glue, a bivalent molecule (PROTAC) or a "
        "covalent hook. A designed ligand in a complex that forms without it "
        "is not one (fp_reason constitutive_complex_ligand)",
    "natural_glue":
        "an endogenous or natural-product molecule on which the association "
        "of the two proteins depends, or which is the physiological signal "
        "that brings them together (auxin or JA-Ile in their receptor "
        "complexes, fusicoccin on 14-3-3, a lipid antigen between CD1d and a "
        "T-cell receptor)",
}

#: For a ``false_positive``. Keeping these separate is what turns a
#: precision figure into an actionable one: each reason maps to a different
#: fix, and some are scope choices rather than defects.
FP_REASONS: dict[str, str] = {
    # --- structure: not a ligand-bridged protein pair ---------------------
    "single_protein_pocket":
        "the ligand sits in one protein's pocket and merely grazes the other",
    "crystal_packing":
        "the two proteins are symmetry mates or lattice neighbours, not a "
        "biological assembly",
    "homodimer_only":
        "the two 'distinct proteins' are two copies of the same protein "
        "(kept by design - see assumptions.md §17b - but count it here so "
        "the choice is priced)",
    "peptide_additive":
        "the small partner is a crystallisation additive, purification tag, "
        "linker or expression-construct remnant rather than a biological "
        "client peptide - the false-positive population the v1.2 asymmetric "
        "weight floor admits. DISTINGUISH FROM `single_protein_pocket`: use "
        "that one when the small partner is a real protein the ligand merely "
        "grazes, and this one when the partner itself does not belong in a "
        "ternary complex at all",
    "annotation_error":
        "the PDBe annotation the pipeline relied on is wrong",
    # --- role: a ligand-bridged pair, but not induced proximity -----------
    "cofactor_ride_along":
        "an incidental endogenous molecule in a constitutive complex: a "
        "membrane lipid, pigment, glycan, metal cluster or nucleotide that "
        "sits in the seam of a complex that assembles without it. Not a "
        "natural glue (use bridge_class natural_glue for that)",
    "constitutive_complex_ligand":
        "a designed or drug-like ligand in a constitutive complex: the two "
        "proteins form a stable complex under physiological conditions "
        "without it, and the ligand binds at or across the existing interface "
        "without being required for it (an inhibitor at the alpha/beta-tubulin "
        "interface, in the RabGGTase heterodimer or in HadAB). A ligand that "
        "stabilises a weak or transient interaction is a glue, not this; if "
        "the literature does not settle which, use unsure / role_unclear. The "
        "designed counterpart of cofactor_ride_along",
    "crystallisation_additive":
        "a crystallisation or purification additive that is not a peptide "
        "(PEG, MES, glycerol, a detergent) bridging two proteins",
    "catalytic_cosubstrate":
        "a substrate, co-substrate or product held at a catalytic interface, "
        "typically touching the second protein at one or a few atoms "
        "(a nucleotide or flavin in transfer)",
    "other":
        "something else; put it in verdict_note",
}

#: False-positive reasons that describe a ligand-bridged protein pair. Under
#: the structural reading these rows are true positives: the coordinates show
#: one ligand copy at an interface between two distinct proteins, and only
#: the role of the molecule disqualifies it as induced proximity.
STRUCTURAL_TP_REASONS = frozenset({
    "cofactor_ride_along", "constitutive_complex_ligand",
    "crystallisation_additive", "catalytic_cosubstrate",
})

#: For an ``unsure`` row (optional): why it is undecided, when the reason is
#: systematic enough to be reported in its own right (``assumptions.md`` §29f).
UNSURE_REASONS: dict[str, str] = {
    "partner_not_resolved":
        "most of the second protein is not modelled, so the interface "
        "cannot be judged",
    "role_unclear":
        "the bridge is real but whether the association depends on the "
        "ligand (glue) or the complex forms without it (cofactor_ride_along, "
        "constitutive_complex_ligand) is not settled; name the candidate in "
        "verdict_note",
    "other":
        "something else; put it in verdict_note",
}

#: False-positive reasons only a v1.2-scope build can produce.
#:
#: Tracked separately so the audit can price the scope change on its own
#: instead of folding it into one precision figure. The v1.1 and v1.2 samples
#: are drawn from different populations - v1.2 admits entries v1.1 could not
#: contain - and §29b already requires both samples to be reported rather than
#: merged. A single pooled number would move for two reasons at once and could
#: not be attributed to either.
V12_SCOPE_FP_REASONS = frozenset({"peptide_additive"})

#: The scorings :func:`score_precision` supports, with the question each
#: answers. Printed by :func:`format_precision`.
SCOPES: dict[str, str] = {
    "structural":
        "structural precision (is this a ligand-bridged protein pair at all?)",
    "induced_proximity":
        "induced-proximity precision (is this a designed bridge or a natural "
        "glue?)",
    "designed":
        "designed-chemistry precision (is this a designed bridge?)",
}

#: Column the adjudicator fills, plus the ones they may fill.
ADJUDICATION_COLUMNS = ("verdict", "bridge_class", "fp_reason",
                        "unsure_reason", "verdict_note",
                        "adjudicator", "adjudicated_at")

PDBE_PAGE = "https://www.ebi.ac.uk/pdbe/entry/pdb/{pdb_id}"
RCSB_PAGE = "https://www.rcsb.org/structure/{pdb_id}"
PDBE_3D = "https://www.ebi.ac.uk/pdbe/entry/pdb/{pdb_id}/bound/{ccd}"


# --------------------------------------------------------------------------
# Sampling
# --------------------------------------------------------------------------
def assign_strata(df_all: pd.DataFrame,
                  modality_ids: Mapping[str, set[str]] | None = None,
                  ) -> pd.Series:
    """Label every entry with the stratum it will be sampled from.

    An entry in more than one modality subset is assigned to the smallest,
    so the rare strata are not starved. ``broad_only`` is everything the
    pipeline validated that no UPS-filtered subset claims — the large
    majority, and the stratum where structural precision is least known.
    """
    modality_ids = modality_ids or {}
    ids = df_all["pdb_id"].astype(str).str.lower()
    out = pd.Series("broad_only", index=df_all.index, dtype=object)
    # Assign largest subset first and smallest last, so the smallest wins an
    # overlap: a structure in both the glue and hook sets is counted as a
    # hook, because the hook stratum is the one that would otherwise be too
    # small to estimate.
    for label in sorted(modality_ids, key=lambda k: -len(modality_ids[k])):
        out[ids.isin({str(i).lower() for i in modality_ids[label]})] = label
    return out


def _first_ccd(row: pd.Series) -> str | None:
    d = row.get("valid_ligand_entity_to_id")
    if isinstance(d, dict) and d:
        return sorted(set(d.values()))[0]
    return None


def _all_ccds(row: pd.Series) -> str:
    d = row.get("valid_ligand_entity_to_id")
    if isinstance(d, dict) and d:
        return ";".join(sorted(set(d.values())))
    return ""


def _evidence_row(row: pd.Series) -> dict[str, Any]:
    """Everything needed to judge one entry, flattened out of the dict columns.

    The adjudicator should not have to open a pickle. Residue counts per side
    are the single most useful column here: a 1-versus-20 split is the shape
    of a grazing contact, and a 12-versus-14 split is the shape of a real
    bridged interface.
    """
    ccds = _all_ccds(row)
    first = _first_ccd(row) or ""

    # per-(entity, bm) residue counts, as a compact readable string
    rc = row.get("residueCounts")
    rc_str = ""
    if isinstance(rc, dict) and rc:
        rc_str = "; ".join(f"{k}={v}" for k, v in sorted(rc.items()))

    # topology label (v1.1 name, falling back to the v1.0 one)
    topo = row.get("bridging_topology", row.get("interaction_type"))
    topo_str = ""
    if isinstance(topo, dict) and topo:
        topo_str = ";".join(sorted(set(str(v) for v in topo.values())))

    # protein identities
    names = row.get("uniprot_names_valid_int_only")
    name_str = ";".join(sorted(names.values())) if isinstance(names, dict) else ""
    accs = row.get("primary_uniprot_accessions_valid_int_only_list")
    acc_str = ";".join(sorted(map(str, accs))) if isinstance(accs, (list, tuple)) else ""

    ups = row.get("ubi_uniprots")
    ups_str = ";".join(sorted(set(ups.values()))) if isinstance(ups, dict) else ""

    freq = row.get("frequency_in_pdb")
    freq_str = ""
    if isinstance(freq, dict) and freq:
        freq_str = "; ".join(f"{k}={v}" for k, v in sorted(freq.items()))

    method = row.get("experimental_method")
    method_str = ";".join(method) if isinstance(method, (list, tuple)) else str(method)

    pid = str(row.get("pdb_id", "")).lower()
    return {
        "pdb_id": pid,
        "title": str(row.get("title", ""))[:160],
        "deposition_year": row.get("deposition_year"),
        "experimental_method": method_str,
        "resolution": row.get("resolution"),
        "bridging_ccds": ccds,
        "n_bridging_ccds": len(ccds.split(";")) if ccds else 0,
        "frequency_in_pdb": freq_str,
        "bridging_topology": topo_str,
        "n_protein_entities": len(row.get("interacting_protein_entities_all") or []),
        "residue_counts_per_entity_bm": rc_str,
        "protein_names": name_str,
        "uniprot_accessions": acc_str,
        "ups_accessions": ups_str,
        "assembly_type": str(row.get("assembly_type", "")),
        "pdbe_entry": PDBE_PAGE.format(pdb_id=pid),
        "rcsb_entry": RCSB_PAGE.format(pdb_id=pid),
        "pdbe_bound_view": (PDBE_3D.format(pdb_id=pid, ccd=first)
                            if first else ""),
    }


def draw_sample(df_all: pd.DataFrame,
                modality_ids: Mapping[str, set[str]] | None = None,
                n: int = 100,
                random_state: int = 20261019,
                allocation: str = "equal",
                strata: Sequence[str] | None = None,
                ) -> pd.DataFrame:
    """Draw a reproducible stratified sample of pipeline hits to adjudicate.

    Parameters
    ----------
    n
        Total sample size. 100 is enough to bound precision to roughly
        ±8 percentage points overall; per stratum with equal allocation of
        100 across four strata it is ±18, which is wide but still decides
        whether a stratum is ~95% or ~60%.
    allocation
        ``"equal"`` (default) splits ``n`` evenly across strata, so the small
        modality subsets get a usable estimate; ``"proportional"`` samples in
        proportion to stratum size, which is simpler to reason about but puts
        almost nothing in the hook stratum.
    random_state
        Fixed so the sample is reproducible and auditable. Record it in the
        manuscript alongside the figure. Changing it after seeing the result
        is the one thing that would invalidate this exercise.

    The returned frame carries the evidence columns plus the empty
    adjudication columns, and a ``stratum_size`` column that
    :func:`score_precision` needs for reweighting.
    """
    if allocation not in ("equal", "proportional"):
        raise ValueError("allocation must be 'equal' or 'proportional'")

    df = df_all.copy()
    df["_stratum"] = assign_strata(df, modality_ids)
    present = [s for s in (strata or sorted(df["_stratum"].unique()))
               if s in set(df["_stratum"])]
    if not present:
        raise ValueError("no strata to sample from")

    sizes = {s: int((df["_stratum"] == s).sum()) for s in present}
    if allocation == "equal":
        base, rem = divmod(n, len(present))
        # give the remainder to the largest strata, so rounding never starves
        # a small one below its base allocation
        order = sorted(present, key=lambda s: -sizes[s])
        alloc = {s: base + (1 if i < rem else 0) for i, s in enumerate(order)}
    else:
        total = sum(sizes.values())
        alloc = {s: int(round(n * sizes[s] / total)) for s in present}

    rng = np.random.default_rng(random_state)
    picked = []
    for s in present:
        pool = df[df["_stratum"] == s]
        take = min(alloc[s], len(pool))
        if take == 0:
            continue
        idx = rng.choice(pool.index.to_numpy(), size=take, replace=False)
        picked.append(pool.loc[idx].assign(_stratum=s))
    sample = pd.concat(picked) if picked else df.iloc[0:0]

    rows = []
    for _, r in sample.iterrows():
        rec = _evidence_row(r)
        rec["stratum"] = r["_stratum"]
        rec["stratum_size"] = sizes[r["_stratum"]]
        for c in ADJUDICATION_COLUMNS:
            rec[c] = ""
        rows.append(rec)

    out = pd.DataFrame(rows)
    # Shuffle so the adjudicator does not work through one stratum at a time;
    # judging 25 hooks in a row invites a consistent bias.
    out = out.sample(frac=1.0, random_state=random_state).reset_index(drop=True)
    out.insert(0, "audit_id", [f"A{i:03d}" for i in range(1, len(out) + 1)])
    out.attrs["random_state"] = random_state
    out.attrs["allocation"] = allocation
    out.attrs["stratum_sizes"] = sizes
    return out


def write_worklist(sample: pd.DataFrame, path: str | Path) -> Path:
    """Write the worklist CSV, and a sibling README telling the adjudicator what to do."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    sample.to_csv(p, index=False)
    write_instructions(sample, p)
    return p


def instructions_path(worklist_path: str | Path) -> Path:
    """The instructions file that belongs to a worklist."""
    p = Path(worklist_path)
    return p.with_name(p.stem + "_INSTRUCTIONS.md")


def ensure_adjudication_columns(sample: pd.DataFrame) -> list[str]:
    """Add any adjudication column the worklist lacks, empty, in place.

    A worklist drawn under an earlier vocabulary has no ``bridge_class`` or
    ``unsure_reason`` column. Adding them empty changes no verdict, so a
    worklist can be brought up to the current vocabulary without re-drawing
    it. Returns the names of the columns added.
    """
    added = [c for c in ADJUDICATION_COLUMNS if c not in sample.columns]
    for c in added:
        sample[c] = ""
    return added


def write_instructions(sample: pd.DataFrame, worklist_path: str | Path,
                       random_state: int | None = None,
                       allocation: str | None = None) -> Path:
    """Write the instructions file for a worklist, from the current vocabulary.

    Safe to call on a worklist that is being adjudicated: it rewrites only the
    instructions, never the worklist. ``random_state`` and ``allocation`` are
    taken from the frame's attributes when not given (a worklist read back
    from CSV has none, so pass them).
    """
    p = Path(worklist_path)
    readme = instructions_path(p)
    seed = random_state if random_state is not None else sample.attrs.get("random_state")
    alloc = allocation if allocation is not None else sample.attrs.get("allocation")
    sizes = sample.attrs.get("stratum_sizes") or (
        sample.groupby("stratum")["stratum_size"].max().astype(int).to_dict()
        if {"stratum", "stratum_size"} <= set(sample.columns) else {})
    lines = [
        "# Precision audit - how to fill this in",
        "",
        f"Worklist: `{p.name}` - {len(sample)} entries, "
        f"seed {seed}, {alloc} allocation. "
        f"Adjudication vocabulary of {VOCABULARY_VERSION}.",
        "",
        "## Two questions per row",
        "",
        "Judge the interaction first and the molecule second, and record the",
        "two answers in separate columns. Whether the molecule is promiscuous",
        "does not decide the verdict: a lipid or a cofactor can be a natural",
        "glue, and a designed drug can sit in a complex that forms without it.",
        "What decides it is whether the association depends on the ligand;",
        "the same test applies to designed and natural ligands.",
        "",
        "**1. Structure.** Does a single physical copy of the bridging ligand",
        "contact two distinct proteins, as a real interface? Open",
        "`pdbe_bound_view` (or `rcsb_entry`) and look at the bound molecule.",
        "`residue_counts_per_entity_bm` is the fastest tell: a roughly balanced",
        "split is a bridged interface, and a 1-versus-20 split is usually a",
        "grazing contact. If the answer is no, the row is a `false_positive`",
        "with a structural reason.",
        "",
        "**2. Role.** If the ligand does bridge, does the association of the two",
        "proteins depend on it? A complex is *constitutive* when it forms stably",
        "under physiological conditions without the ligand (the alpha/beta-tubulin",
        "heterodimer, RabGGTase, HadAB, a photosystem). A ligand that stabilises a",
        "weak or transient interaction is a glue (14-3-3 with a client).",
        "",
        "| | association depends on the ligand | constitutive complex |",
        "|---|---|---|",
        "| designed ligand | `true_positive`, `bridge_class` = `designed` | `false_positive`, `fp_reason` = `constitutive_complex_ligand` |",
        "| endogenous or natural ligand | `true_positive`, `bridge_class` = `natural_glue` | `false_positive`, `fp_reason` = `cofactor_ride_along` |",
        "",
        "In full:",
        "",
        "| The ligand is | verdict | column to fill |",
        "|---|---|---|",
        "| a designed glue, PROTAC or covalent hook on which the association depends | `true_positive` | `bridge_class` = `designed` |",
        "| a natural glue: the association depends on it, or it is the physiological signal that brings the proteins together | `true_positive` | `bridge_class` = `natural_glue` |",
        "| a designed or drug-like ligand in a constitutive complex (an inhibitor at the tubulin or RabGGTase heterodimer interface) | `false_positive` | `fp_reason` = `constitutive_complex_ligand` |",
        "| an incidental endogenous molecule in a complex that assembles without it (membrane lipid, pigment, glycan, metal cluster, nucleotide in a constitutive machine) | `false_positive` | `fp_reason` = `cofactor_ride_along` |",
        "| a crystallisation or purification additive that is not a peptide (PEG, MES, glycerol, detergent) | `false_positive` | `fp_reason` = `crystallisation_additive` |",
        "| a substrate or co-substrate at a catalytic interface, touching the second protein at one or a few atoms | `false_positive` | `fp_reason` = `catalytic_cosubstrate` |",
        "| not settled | `unsure` | `verdict_note` names the candidate class; `unsure_reason` = `role_unclear` |",
        "",
        "## `verdict` - exactly one of",
        "",
    ]
    for k, v in VERDICTS.items():
        lines.append(f"- `{k}` - {v}")
    lines += ["", "## `bridge_class` - for a `true_positive`", ""]
    for k, v in BRIDGE_CLASSES.items():
        lines.append(f"- `{k}` - {v}")
    lines += ["", "## `fp_reason` - for a `false_positive`", ""]
    for k, v in FP_REASONS.items():
        lines.append(f"- `{k}` - {v}")
    lines += [
        "",
        "`cofactor_ride_along`, `constitutive_complex_ligand`,",
        "`crystallisation_additive` and `catalytic_cosubstrate` describe a",
        "ligand-bridged pair whose ligand does not induce proximity: the",
        "structural reading counts them as true positives, the induced-proximity",
        "and designed readings as false positives.",
        "",
        "## `unsure_reason` - for an `unsure` row (optional)",
        "",
    ]
    for k, v in UNSURE_REASONS.items():
        lines.append(f"- `{k}` - {v}")
    lines += [
        "",
        "`verdict_note` is free text. `adjudicator` and `adjudicated_at` are",
        "for provenance - fill them once per session, not per row.",
        "",
        "## Rules that keep the estimate honest",
        "",
        "1. **Do not change the seed or the sample after seeing results.**",
        "   If you need a larger sample, draw a *second* one with a new seed",
        "   and report both.",
        "2. **Use `unsure` freely.** It is scored as a bound, not discarded:",
        "   the report gives precision both excluding the unsure rows and",
        "   counting them all as false positives, which brackets the truth.",
        "3. **Judge the deposited coordinates first.** A known degrader whose",
        "   coordinates show no bridging copy is a false positive for this",
        "   resource's structural claim, whatever the compound is known to do.",
        "4. **Judge the role, not the compound class.** The same compound can",
        "   be a natural glue in one structure and an incidental molecule in",
        "   another; decide each row from its own structure and literature,",
        "   and say in `verdict_note` what the decision rests on.",
        "5. **`homodimer_only` is a scope choice, not an error.** Record it as",
        "   a false positive anyway, so the choice has a price attached.",
        "6. **Apply one vocabulary to every row.** If the vocabulary changes",
        "   during an audit, revisit the rows judged under the earlier one.",
        "",
        "## Strata in this sample",
        "",
        "| stratum | population | sampled |",
        "|---|---|---|",
    ]
    for s_, size in sorted(sizes.items(), key=lambda kv: -kv[1]):
        n_s = int((sample["stratum"] == s_).sum()) if "stratum" in sample else 0
        lines.append(f"| {s_} | {size:,} | {n_s} |")
    lines += [
        "",
        "Equal allocation means the overall figure must be reweighted by",
        "population size - `score_precision()` does that automatically.",
    ]
    readme.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return readme


# --------------------------------------------------------------------------
# Scoring
# --------------------------------------------------------------------------
def wilson_interval(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """Wilson score interval for a binomial proportion.

    Used rather than the normal approximation because it behaves at the
    extremes, which is exactly where a precision estimate lands: a stratum
    with 25 of 25 true positives has a normal interval of [1.0, 1.0], which
    is nonsense, and a Wilson interval of [0.86, 1.00], which is not.
    """
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    d = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / d
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, centre - half), min(1.0, centre + half)


#: Encodings tried, in order, when reading an adjudicated worklist.
#:
#: The worklist is written as UTF-8 and then edited in a spreadsheet, and a
#: spreadsheet will re-encode it. Excel on a Western-European Windows locale
#: writes Windows-1252, so a verdict note containing a smart quote — which is
#: what Excel autocorrects a typed quote into — makes the file undecodable as
#: UTF-8 and `pd.read_csv` fails with a byte offset and no explanation.
#:
#: This is not an edge case: it happens on the first real adjudication, after
#: the work is done, and the error names neither the cause nor the fix.
READ_ENCODINGS = ("utf-8", "utf-8-sig", "cp1252", "latin-1")


def read_worklist(path: str | Path,
                  verbose: bool = True) -> tuple[pd.DataFrame, str]:
    """Read an adjudicated worklist whatever a spreadsheet re-encoded it to.

    Returns ``(frame, encoding_used)``. Tries UTF-8 first, so a file that was
    never opened in a spreadsheet reads exactly as written.
    """
    last: Exception | None = None
    for enc in READ_ENCODINGS:
        try:
            df = pd.read_csv(path, encoding=enc)
        except UnicodeDecodeError as exc:
            last = exc
            continue
        if verbose and enc != "utf-8":
            print(f"  note: {Path(path).name} is {enc}, not UTF-8 — a "
                  f"spreadsheet re-encoded it on save.\n"
                  f"        Read correctly; nothing to fix.")
        return df, enc
    raise UnicodeDecodeError(                                 # pragma: no cover
        "utf-8", b"", 0, 1,
        f"could not decode {path} as any of {READ_ENCODINGS}; "
        f"last error: {last}")


def _clean(col: pd.Series) -> pd.Series:
    return col.fillna("").astype(str).str.strip().str.lower()


def check_vocabulary(df: pd.DataFrame) -> dict[str, list]:
    """Inconsistencies between the verdict and the columns that qualify it.

    Returns a dict of lists (``audit_id`` or row index), empty when the
    worklist is consistent. Nothing is corrected: the adjudicator decides.
    """
    d = df.copy()
    for c in ("verdict", "bridge_class", "fp_reason", "unsure_reason"):
        d[c] = _clean(d[c]) if c in d.columns else ""
    key = d["audit_id"] if "audit_id" in d.columns else pd.Series(d.index, index=d.index)
    tp = d["verdict"] == "true_positive"
    fp = d["verdict"] == "false_positive"
    un = d["verdict"] == "unsure"
    out = {
        "unrecognised_bridge_class":
            sorted(set(d.loc[(d["bridge_class"] != "")
                             & ~d["bridge_class"].isin(BRIDGE_CLASSES),
                             "bridge_class"])),
        "unrecognised_fp_reason":
            sorted(set(d.loc[(d["fp_reason"] != "")
                             & ~d["fp_reason"].isin(FP_REASONS), "fp_reason"])),
        "unrecognised_unsure_reason":
            sorted(set(d.loc[(d["unsure_reason"] != "")
                             & ~d["unsure_reason"].isin(UNSURE_REASONS),
                             "unsure_reason"])),
        "true_positive_without_bridge_class":
            key[tp & (d["bridge_class"] == "")].tolist(),
        "false_positive_without_fp_reason":
            key[fp & (d["fp_reason"] == "")].tolist(),
        "bridge_class_on_non_true_positive":
            key[~tp & (d["bridge_class"] != "")].tolist(),
        "fp_reason_on_non_false_positive":
            key[~fp & (d["fp_reason"] != "")].tolist(),
        "unsure_reason_on_decided_row":
            key[~un & (d["unsure_reason"] != "")].tolist(),
    }
    return out


def score_precision(worklist: str | Path | pd.DataFrame,
                    scope: str = "induced_proximity") -> dict:
    """Read an adjudicated worklist and compute precision.

    Returns a dict with a per-stratum frame, the reweighted overall estimate,
    breakdowns of the false-positive reasons and of the true positives by
    ``bridge_class``, and the vocabulary checks of :func:`check_vocabulary`.
    ``unsure`` rows are reported as a bound in both directions rather than
    dropped.

    ``scope`` selects which question is being answered (``SCOPES``):

    ``"induced_proximity"`` (default)
        Is this a designed bridge or a natural glue? Every ``true_positive``
        counts, whatever its ``bridge_class``. A ligand the association does
        not depend on (``cofactor_ride_along``,
        ``constitutive_complex_ligand``, ``crystallisation_additive``,
        ``catalytic_cosubstrate``) is a false positive. This is the claim the
        resource makes.
    ``"structural"``
        Is this a ligand-bridged protein pair at all? Rows marked
        ``false_positive`` for a reason in ``STRUCTURAL_TP_REASONS`` are
        counted as true positives: the coordinates show a bridge, and only the
        role of the molecule disqualifies it. This is the claim the pipeline's
        validation step makes.
    ``"designed"``
        Is this a designed bridge? A ``true_positive`` of ``bridge_class``
        ``natural_glue`` is counted as a false positive. A true positive with
        no ``bridge_class`` is counted as designed and reported, so a worklist
        adjudicated before the class existed can still be scored.

    The adjudicated verdicts are never overwritten in place; each reading is
    applied to a copy, so the scorings can be taken in any order.
    """
    if scope not in SCOPES:
        raise ValueError(f"scope must be one of {', '.join(SCOPES)}")
    if isinstance(worklist, pd.DataFrame):
        df = worklist.copy()
    else:
        df, _enc = read_worklist(worklist)
    if "verdict" not in df.columns:
        raise KeyError("worklist has no 'verdict' column - is this the "
                       "right file, and has it been adjudicated?")

    for c in ("verdict", "bridge_class", "fp_reason", "unsure_reason"):
        df[c] = _clean(df[c]) if c in df.columns else ""
    checks = check_vocabulary(df)
    unrecognised = sorted(set(df.loc[~df["verdict"].isin(VERDICTS)
                                     & (df["verdict"] != ""), "verdict"]))
    n_blank = int((df["verdict"] == "").sum())

    # Breakdowns from the adjudicated verdicts, before any reading is applied.
    is_tp = df["verdict"] == "true_positive"
    bridge_classes = (df.loc[is_tp, "bridge_class"].replace("", "unspecified")
                      .value_counts().to_dict())
    unsure_reasons = (df.loc[df["verdict"] == "unsure", "unsure_reason"]
                      .replace("", "unspecified").value_counts().to_dict())
    tp_by_class_stratum = (df.loc[is_tp]
                           .assign(bridge_class=lambda x: x["bridge_class"]
                                   .replace("", "unspecified"))
                           .groupby(["stratum", "bridge_class"]).size()
                           .unstack(fill_value=0)
                           if is_tp.any() else pd.DataFrame())

    n_reclassified = 0
    n_unspecified_as_designed = 0
    if scope == "structural":
        mask = ((df["verdict"] == "false_positive")
                & df["fp_reason"].isin(STRUCTURAL_TP_REASONS))
        n_reclassified = int(mask.sum())
        df.loc[mask, "verdict"] = "true_positive"
    elif scope == "designed":
        mask = is_tp & (df["bridge_class"] == "natural_glue")
        n_reclassified = int(mask.sum())
        df.loc[mask, "verdict"] = "false_positive"
        df.loc[mask, "fp_reason"] = "natural_glue"
        n_unspecified_as_designed = int((is_tp & (df["bridge_class"] == "")).sum())

    rows = []
    for stratum, g in df[df["verdict"].isin(VERDICTS)].groupby("stratum"):
        tp = int((g["verdict"] == "true_positive").sum())
        fp = int((g["verdict"] == "false_positive").sum())
        un = int((g["verdict"] == "unsure").sum())
        decided = tp + fp
        lo_d, hi_d = wilson_interval(tp, decided)
        lo_w, hi_w = wilson_interval(tp, decided + un)      # unsure as FP
        rows.append({
            "stratum": stratum,
            "stratum_size": int(pd.to_numeric(g["stratum_size"],
                                              errors="coerce").max()),
            "n_adjudicated": len(g),
            "n_true_positive": tp,
            "n_false_positive": fp,
            "n_unsure": un,
            "precision": tp / decided if decided else float("nan"),
            "ci_low": lo_d,
            "ci_high": hi_d,
            "precision_worst_case": (tp / (decided + un)
                                     if (decided + un) else float("nan")),
            "ci_low_worst": lo_w,
            "ci_high_worst": hi_w,
        })
    per_stratum = pd.DataFrame(rows)
    if not per_stratum.empty:
        per_stratum = per_stratum.sort_values("stratum_size", ascending=False)
        per_stratum["scope"] = scope
        per_stratum["vocabulary"] = VOCABULARY_VERSION

    # Reweight to the population. Equal allocation oversamples the small
    # strata, so an unweighted mean would be badly wrong for the overall
    # figure.
    overall = {"precision": float("nan"), "precision_worst_case": float("nan"),
               "n_adjudicated": 0, "method": "size-weighted over strata"}
    if not per_stratum.empty:
        w = per_stratum["stratum_size"].to_numpy(dtype=float)
        w = w / w.sum()
        ok = per_stratum["precision"].notna().to_numpy()
        if ok.any():
            overall["precision"] = float(
                np.nansum(per_stratum["precision"].to_numpy()[ok] * w[ok])
                / w[ok].sum())
            overall["precision_worst_case"] = float(
                np.nansum(per_stratum["precision_worst_case"].to_numpy()[ok]
                          * w[ok]) / w[ok].sum())
        overall["n_adjudicated"] = int(per_stratum["n_adjudicated"].sum())

    sub = df[df["verdict"] == "false_positive"]
    fp_reasons = (sub["fp_reason"].replace("", "unspecified")
                  .value_counts().to_dict())

    return {
        "per_stratum": per_stratum,
        "overall": overall,
        "fp_reasons": fp_reasons,
        "bridge_classes": bridge_classes,
        "tp_by_class_stratum": tp_by_class_stratum,
        "unsure_reasons": unsure_reasons,
        "checks": checks,
        "n_blank": n_blank,
        "n_total": len(df),
        "unrecognised_verdicts": unrecognised,
        "scope": scope,
        "vocabulary": VOCABULARY_VERSION,
        "n_reclassified_by_scope": n_reclassified,
        "n_unspecified_counted_as_designed": n_unspecified_as_designed,
    }


_CHECK_TEXT = {
    "unrecognised_bridge_class": "unrecognised bridge_class value(s)",
    "unrecognised_fp_reason": "unrecognised fp_reason value(s)",
    "unrecognised_unsure_reason": "unrecognised unsure_reason value(s)",
    "true_positive_without_bridge_class": "true positives without bridge_class",
    "false_positive_without_fp_reason": "false positives without fp_reason",
    "bridge_class_on_non_true_positive": "bridge_class filled on a row that is not a true positive",
    "fp_reason_on_non_false_positive": "fp_reason filled on a row that is not a false positive",
    "unsure_reason_on_decided_row": "unsure_reason filled on a decided row",
}


def format_checks(checks: dict[str, list], max_ids: int = 12) -> list[str]:
    """Printable lines for the vocabulary checks; empty when there is nothing to report."""
    lines = []
    for k, v in checks.items():
        if v:
            shown = ", ".join(map(str, v[:max_ids])) + (" ..." if len(v) > max_ids else "")
            lines.append(f"    {_CHECK_TEXT.get(k, k)} ({len(v)}): {shown}")
    return lines


def format_precision(scored: dict) -> str:
    """Printable precision report."""
    ps = scored["per_stratum"]
    ov = scored["overall"]
    scope = scored.get("scope", "induced_proximity")
    lines = [f"PRECISION - hand-adjudicated sample",
             f"  scope: {SCOPES[scope]}",
             f"  vocabulary: {scored.get('vocabulary', VOCABULARY_VERSION)}", ""]
    n_re = scored.get("n_reclassified_by_scope", 0)
    if scope == "structural" and n_re:
        lines += [
            f"  {n_re} row(s) adjudicated as false positives for "
            f"{', '.join(sorted(STRUCTURAL_TP_REASONS))}",
            "  are counted as TRUE positives here: the ligand does bridge two "
            "proteins.",
            "",
        ]
    if scope == "designed":
        if n_re:
            lines += [f"  {n_re} natural-glue true positive(s) are counted as "
                      f"false positives here.", ""]
        if scored.get("n_unspecified_counted_as_designed"):
            lines += [f"  {scored['n_unspecified_counted_as_designed']} true "
                      f"positive(s) without bridge_class are counted as designed.", ""]

    if scored["n_blank"]:
        lines += [
            f"  ** {scored['n_blank']} of {scored['n_total']} rows are not yet "
            f"adjudicated **",
            "  The figures below cover only the completed rows and are not "
            "final.",
            "",
        ]
    if scored["unrecognised_verdicts"]:
        lines += [
            f"  ** unrecognised verdict(s): "
            f"{', '.join(scored['unrecognised_verdicts'])} **",
            f"  Allowed: {', '.join(VERDICTS)}",
            "",
        ]
    chk = format_checks(scored.get("checks", {}))
    if chk:
        lines += ["  ** vocabulary checks **"] + chk + [""]
    if ps.empty:
        lines.append("  Nothing adjudicated yet.")
        return "\n".join(lines)

    lines += [
        f"  {'stratum':<14}{'pop':>8}{'n':>5}{'TP':>5}{'FP':>5}{'?':>4}"
        f"{'precision':>12}{'95% CI':>18}",
    ]
    for _, r in ps.iterrows():
        ci = (f"[{r['ci_low']:.2f}, {r['ci_high']:.2f}]"
              if pd.notna(r["ci_low"]) else "-")
        prec = f"{r['precision']:.1%}" if pd.notna(r["precision"]) else "-"
        lines.append(
            f"  {r['stratum']:<14}{r['stratum_size']:>8,}"
            f"{int(r['n_adjudicated']):>5}{int(r['n_true_positive']):>5}"
            f"{int(r['n_false_positive']):>5}{int(r['n_unsure']):>4}"
            f"{prec:>12}{ci:>18}"
        )
    lines += [
        "",
        f"  OVERALL (size-weighted): {ov['precision']:.1%}"
        if pd.notna(ov["precision"]) else "  OVERALL: -",
        f"  worst case, counting every 'unsure' as a false positive: "
        f"{ov['precision_worst_case']:.1%}"
        if pd.notna(ov["precision_worst_case"]) else "",
        "",
        "  The overall figure is weighted by stratum population, because the",
        "  sample allocates equally across strata that differ in size by two",
        "  orders of magnitude. Quote the per-stratum figures too.",
    ]
    bc = scored.get("bridge_classes") or {}
    if bc:
        lines += ["", "  True positives (as adjudicated) by bridge_class:"]
        for k, v in sorted(bc.items(), key=lambda kv: -kv[1]):
            lines.append(f"    {k:<28}{v:>4}  {BRIDGE_CLASSES.get(k, '')[:54]}")
    if scored["fp_reasons"]:
        lines += ["", "  False positives under this reading, by reason:"]
        for k, v in sorted(scored["fp_reasons"].items(), key=lambda kv: -kv[1]):
            note = FP_REASONS.get(k, "a natural glue, counted against designed chemistry"
                                  if k == "natural_glue" else "")
            lines.append(f"    {k:<28}{v:>4}  {note[:54]}")
        if "homodimer_only" in scored["fp_reasons"]:
            lines += [
                "",
                "  Note: homodimer_only is a documented scope choice "
                "(assumptions.md §17b),",
                "  not a defect. Report precision both with and without it.",
            ]
    ur = scored.get("unsure_reasons") or {}
    if ur and set(ur) != {"unspecified"}:
        lines += ["", "  Unsure rows by reason:"]
        for k, v in sorted(ur.items(), key=lambda kv: -kv[1]):
            lines.append(f"    {k:<28}{v:>4}")
    return "\n".join(lines)
