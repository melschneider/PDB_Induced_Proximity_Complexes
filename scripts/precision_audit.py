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
2. The adjudicator fills one column, ``verdict``, in a spreadsheet.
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
#: What the adjudicator may write in the ``verdict`` column. Anything else is
#: reported as unrecognised rather than silently dropped.
VERDICTS: dict[str, str] = {
    "true_positive":
        "a single physical ligand copy contacts two distinct proteins, and "
        "the contact is a real interface rather than crystal packing",
    "false_positive":
        "it is not a ligand-bridged protein pair — see fp_reason",
    "unsure":
        "the coordinates do not settle it; counted as a bound, not a result",
}

#: Optional, for a ``false_positive``. Keeping these separate is what turns a
#: precision figure into an actionable one: each reason maps to a different
#: fix, and some are scope choices rather than defects.
FP_REASONS: dict[str, str] = {
    "cofactor_ride_along":
        "the bridging ligand is a promiscuous cofactor or structural lipid, "
        "not designed or natural induced-proximity chemistry",
    "crystal_packing":
        "the two proteins are symmetry mates or lattice neighbours, not a "
        "biological assembly",
    "homodimer_only":
        "the two 'distinct proteins' are two copies of the same protein "
        "(kept by design — see assumptions.md §17b — but count it here so "
        "the choice is priced)",
    "single_protein_pocket":
        "the ligand sits in one protein's pocket and merely grazes the other",
    "annotation_error":
        "the PDBe annotation the pipeline relied on is wrong",
    # --- new in v1.2 (§2.6) ------------------------------------------------
    "peptide_additive":
        "the small partner is a crystallisation additive, purification tag, "
        "linker or expression-construct remnant rather than a biological "
        "client peptide — the false-positive population the v1.2 asymmetric "
        "weight floor admits, and the price of the scope change that "
        "recovers 14-3-3 and auxin/TIR1 complexes (§2.1). DISTINGUISH FROM "
        "`single_protein_pocket`: use that one when the small partner is a "
        "real protein the ligand merely grazes, and this one when the "
        "partner itself does not belong in a ternary complex at all. The "
        "two have different remedies — a contact threshold versus a weight "
        "floor — so conflating them would hide which lever to pull",
    "other":
        "something else; put it in verdict_note",
}

#: False-positive reasons only a v1.2-scope build can produce.
#:
#: Tracked separately so the audit can price the scope change on its own
#: instead of folding it into one precision figure. The v1.1 and v1.2 samples
#: are drawn from different populations — v1.2 admits entries v1.1 could not
#: contain — and §29b already requires both samples to be reported rather than
#: merged. A single pooled number would move for two reasons at once and could
#: not be attributed to either.
V12_SCOPE_FP_REASONS = frozenset({"peptide_additive"})

#: Column the adjudicator fills, plus the ones they may fill.
ADJUDICATION_COLUMNS = ("verdict", "fp_reason", "verdict_note",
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

    readme = p.with_name(p.stem + "_INSTRUCTIONS.md")
    sizes = sample.attrs.get("stratum_sizes", {})
    lines = [
        "# Precision audit — how to fill this in",
        "",
        f"Worklist: `{p.name}` — {len(sample)} entries, "
        f"seed {sample.attrs.get('random_state')}, "
        f"{sample.attrs.get('allocation')} allocation.",
        "",
        "## The question",
        "",
        "For each row: **does a single physical copy of the bridging ligand",
        "contact two distinct proteins, as a real interface?**",
        "",
        "Open `pdbe_bound_view` (or `rcsb_entry`) and look at the bound",
        "molecule. `residue_counts_per_entity_bm` is the fastest tell: a",
        "roughly balanced split is a bridged interface, and a 1-versus-20",
        "split is usually a grazing contact.",
        "",
        "## Fill in `verdict` with exactly one of",
        "",
    ]
    for k, v in VERDICTS.items():
        lines.append(f"- `{k}` — {v}")
    lines += [
        "",
        "For a `false_positive`, also fill `fp_reason` with one of:",
        "",
    ]
    for k, v in FP_REASONS.items():
        lines.append(f"- `{k}` — {v}")
    lines += [
        "",
        "`verdict_note` is free text. `adjudicator` and `adjudicated_at` are",
        "for provenance — fill them once per session, not per row.",
        "",
        "## Rules that keep the estimate honest",
        "",
        "1. **Do not change the seed or the sample after seeing results.**",
        "   If you need a larger sample, draw a *second* one with a new seed",
        "   and report both.",
        "2. **Use `unsure` freely.** It is scored as a bound, not discarded:",
        "   the report gives precision both excluding the unsure rows and",
        "   counting them all as false positives, which brackets the truth.",
        "3. **Judge the structure, not the compound.** A known degrader whose",
        "   deposited coordinates show no bridging copy is a false positive",
        "   for this resource's structural claim. That is the distinction the",
        "   whole pipeline exists to make.",
        "4. **`homodimer_only` is a scope choice, not an error.** Record it as",
        "   a false positive anyway, so the choice has a price attached.",
        "",
        "## Strata in this sample",
        "",
        "| stratum | population | sampled |",
        "|---|---|---|",
    ]
    for s, size in sorted(sizes.items(), key=lambda kv: -kv[1]):
        lines.append(f"| {s} | {size:,} | "
                     f"{int((sample['stratum'] == s).sum())} |")
    lines += [
        "",
        "Equal allocation means the overall figure must be reweighted by",
        "population size — `score_precision()` does that automatically.",
    ]
    readme.write_text("\n".join(lines) + "\n")
    return p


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


def score_precision(worklist: str | Path | pd.DataFrame,
                    scope: str = "induced_proximity") -> dict:
    """Read an adjudicated worklist and compute precision.

    Returns a dict with a per-stratum frame, the reweighted overall estimate,
    and a breakdown of the false-positive reasons. ``unsure`` rows are
    reported as a bound in both directions rather than dropped.

    ``scope`` selects which question is being answered, because the audit
    supports two and they have very different answers:

    ``"induced_proximity"`` (default)
        Is this designed or natural induced-proximity pharmacology? A
        promiscuous cofactor that happens to bridge two proteins is a false
        positive. This is the claim the resource's title makes.
    ``"structural"``
        Is this a ligand-bridged protein pair at all? A cofactor ride-along
        **is** one, so rows marked ``false_positive`` for
        ``cofactor_ride_along`` are counted as true positives. This is the
        claim the pipeline's validation step makes.

    Reporting only one of these would be misleading in either direction, so
    :func:`format_precision` prints the scope it used and names the other.
    """
    if scope not in ("induced_proximity", "structural"):
        raise ValueError("scope must be 'induced_proximity' or 'structural'")
    if isinstance(worklist, pd.DataFrame):
        df = worklist.copy()
    else:
        df, _enc = read_worklist(worklist)
    if "verdict" not in df.columns:
        raise KeyError("worklist has no 'verdict' column — is this the "
                       "right file, and has it been adjudicated?")

    df["verdict"] = df["verdict"].fillna("").astype(str).str.strip().str.lower()
    if "fp_reason" in df.columns:
        df["fp_reason"] = (df["fp_reason"].fillna("").astype(str)
                           .str.strip().str.lower())
    else:
        df["fp_reason"] = ""
    unrecognised = sorted(set(df.loc[~df["verdict"].isin(VERDICTS)
                                     & (df["verdict"] != ""), "verdict"]))
    n_blank = int((df["verdict"] == "").sum())

    # Under the structural reading a cofactor ride-along is a genuine
    # ligand-bridged pair, so it moves from false positive to true positive.
    # The adjudicated verdict is never overwritten in place; the reading is
    # applied to a separate column, so re-scoring under the other scope needs
    # no re-adjudication.
    n_reclassified = 0
    if scope == "structural":
        mask = ((df["verdict"] == "false_positive")
                & (df["fp_reason"] == "cofactor_ride_along"))
        n_reclassified = int(mask.sum())
        df.loc[mask, "verdict"] = "true_positive"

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

    fp_reasons = {}
    if "fp_reason" in df.columns:
        sub = df[df["verdict"] == "false_positive"]
        fp_reasons = (sub["fp_reason"].fillna("unspecified").astype(str)
                      .str.strip().replace("", "unspecified")
                      .value_counts().to_dict())

    return {
        "per_stratum": per_stratum,
        "overall": overall,
        "fp_reasons": fp_reasons,
        "n_blank": n_blank,
        "n_total": len(df),
        "unrecognised_verdicts": unrecognised,
        "scope": scope,
        "n_reclassified_by_scope": n_reclassified,
    }


def format_precision(scored: dict) -> str:
    """Printable precision report."""
    ps = scored["per_stratum"]
    ov = scored["overall"]
    SCOPE_TITLE = {
        "induced_proximity": "induced-proximity precision "
                             "(is this designed or natural proximity chemistry?)",
        "structural": "structural precision "
                      "(is this a ligand-bridged protein pair at all?)",
    }
    scope = scored.get("scope", "induced_proximity")
    lines = [f"PRECISION — hand-adjudicated sample", f"  scope: {SCOPE_TITLE[scope]}", ""]
    if scope == "structural" and scored.get("n_reclassified_by_scope"):
        lines += [
            f"  {scored['n_reclassified_by_scope']} row(s) adjudicated as "
            f"'cofactor_ride_along' are counted as TRUE positives here: a",
            "  promiscuous cofactor that bridges two proteins genuinely is a "
            "ligand-bridged pair.",
            "",
        ]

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
    if ps.empty:
        lines.append("  Nothing adjudicated yet.")
        return "\n".join(lines)

    lines += [
        f"  {'stratum':<14}{'pop':>8}{'n':>5}{'TP':>5}{'FP':>5}{'?':>4}"
        f"{'precision':>12}{'95% CI':>18}",
    ]
    for _, r in ps.iterrows():
        ci = (f"[{r['ci_low']:.2f}, {r['ci_high']:.2f}]"
              if pd.notna(r["ci_low"]) else "—")
        prec = f"{r['precision']:.1%}" if pd.notna(r["precision"]) else "—"
        lines.append(
            f"  {r['stratum']:<14}{r['stratum_size']:>8,}"
            f"{int(r['n_adjudicated']):>5}{int(r['n_true_positive']):>5}"
            f"{int(r['n_false_positive']):>5}{int(r['n_unsure']):>4}"
            f"{prec:>12}{ci:>18}"
        )
    lines += [
        "",
        f"  OVERALL (size-weighted): {ov['precision']:.1%}"
        if pd.notna(ov["precision"]) else "  OVERALL: —",
        f"  worst case, counting every 'unsure' as a false positive: "
        f"{ov['precision_worst_case']:.1%}"
        if pd.notna(ov["precision_worst_case"]) else "",
        "",
        "  The overall figure is weighted by stratum population, because the",
        "  sample allocates equally across strata that differ in size by two",
        "  orders of magnitude. Quote the per-stratum figures too: structural",
        "  precision on broad_only and degrader precision on the modality",
        "  strata are different claims with different denominators.",
        "",
        "  Re-score with scope='structural' (or 'induced_proximity') for the",
        "  other reading. Both belong in a write-up: the gap between them is",
        "  the gap between 'ligand-bridged' and 'induced proximity', which is",
        "  the resource's central scope question measured directly.",
    ]
    if scored["fp_reasons"]:
        lines += ["", "  False positives by reason:"]
        for k, v in sorted(scored["fp_reasons"].items(), key=lambda kv: -kv[1]):
            note = FP_REASONS.get(k, "")
            lines.append(f"    {k:<24}{v:>4}  {note[:54]}")
        if "homodimer_only" in scored["fp_reasons"]:
            lines += [
                "",
                "  Note: homodimer_only is a documented scope choice "
                "(assumptions.md §17b),",
                "  not a defect. Report precision both with and without it.",
            ]
    return "\n".join([l for l in lines if l != ""] if False else lines)
