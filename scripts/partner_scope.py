"""
partner_scope.py — what counts as a valid protein partner, and how a peptide
partner is labelled. New in v1.2.

WHAT THIS DECIDES
-----------------
Two scope questions that were previously answered by one hardcoded threshold in
pipeline cell 17:

1. **Is this protein pair admissible as a candidate bridged pair?** v1.1 required
   both partners above 2000 Da. v1.2 applies an **asymmetric** floor: one
   partner must be a real protein (> 2000 Da), the other may be a peptide client
   (> 300 Da).
2. **Does this entity have a usable UniProt accession?** An entity whose
   `uniprot_accession` list carries only `PRO_*` chain-feature identifiers has
   no accession that can be fetched, name-mapped or clustered.

WHY THE ASYMMETRIC FLOOR
------------------------
Measured against the curated gold standard (assumptions.md §26a): the symmetric
2000 Da floor accounts for **170 of 178** otherwise-unexplained misses. Those
170 reduce to **14 independent systems, 12 of them 14-3-3** complexes with a
client phosphopeptide stabilised by a fusicoccane, plus the auxin/TIR1 system.
Both are canonical natural molecular glues, and the v1.1 database contained no
representative of either.

The threshold was doing real work — crystallisation-additive peptides are a
genuine false-positive source — but applying it to *both* partners is what
rejected genuine peptide-client glues. Induced proximity needs *one* substantial
protein; the other partner may legitimately be a peptide.

**The asymmetric floor is a strict superset of the symmetric one.** Any pair
passing `both > 2000` also satisfies `max > 2000 and min > 300`, so no v1.1
entry is lost. `tests/test_partner_scope.py` asserts this over randomised
weights rather than trusting the arithmetic.

**300 Da, not 500.** The smallest real partner observed among the excluded
structures is 433 Da (~4 residues), and `3iqv` is explicitly a 6-mer, so a
500 Da floor would clip real cases. Quality control for short peptides belongs
with Step 4's instance-level bridging test and `MIN_RESIDUE_CONTACTS`, not with
a mass threshold: a 4-mer that one ligand copy genuinely bridges to a 26 kDa
presenter is a real ternary complex.

WHY PEPTIDE PARTNERS MUST STAY LABELLED
---------------------------------------
A peptide-client interface is not comparable with a protein–protein one. The
client contributes fewer residues *by construction*, so pooling the two
populations would bias every per-site statistic — residue counts, interface
composition, hydrophobicity, conservation — in a direction that has nothing to
do with the mechanism being studied.

The excluded set is also extremely redundant: two systems (14-3-3σ/ERα and
14-3-3σ/RELA) account for 132 of the 170 structures, because each is a
fragment- and stabiliser-screening campaign against one interface. Admitting
them unlabelled would make the database look much larger while adding 14
systems — the pseudo-replication `cluster_stats` exists to prevent (§25b).

So every consumer gets `partner_class` and decides explicitly. The analysis
notebooks default to **excluding** peptide sites from protein–protein
comparisons and reporting them as their own stratum.

No network calls. Pure functions, covered by tests/test_partner_scope.py.
"""

from __future__ import annotations

import re
from typing import Any, Iterable, Mapping, Sequence

import pandas as pd

__all__ = [
    "PROTEIN_ANCHOR_FLOOR",
    "PEPTIDE_PARTNER_FLOOR",
    "LEGACY_SYMMETRIC_FLOOR",
    "PARTNER_CLASSES",
    "entity_weight_numeric",
    "classify_partner",
    "pair_weights_qualify",
    "UNIPROT_ACCESSION_RE",
    "FEATURE_ID_RE",
    "is_real_accession",
    "is_feature_id",
    "pick_primary_accession",
    "entity_accession_status",
    "peptide_partner_entities",
    "annotate_peptide_partners",
    "label_site_partner_class",
    "split_by_partner_class",
    "partner_class_report",
]


# ---------------------------------------------------------------------------
# Thresholds — the single definition for the pipeline and every notebook
# ---------------------------------------------------------------------------

#: At least one partner of a candidate pair must exceed this (Da). ~18 residues.
PROTEIN_ANCHOR_FLOOR = 2000

#: The other partner must exceed this (Da). ~3 residues: enough to exclude
#: single residues and dipeptides, low enough to admit a 4-mer client.
PEPTIDE_PARTNER_FLOOR = 300

#: The v1.1 threshold, applied to BOTH partners. Kept so a v1.1-scope build is
#: reproducible from a v1.2 one by filtering, and so tests can assert the
#: superset property.
LEGACY_SYMMETRIC_FLOOR = 2000

#: Ordered most-substantial first.
PARTNER_CLASSES: dict[str, str] = {
    "protein": (
        f"> {PROTEIN_ANCHOR_FLOOR} Da — a folded protein domain or larger; "
        f"the only class that can serve as the anchor of a pair"
    ),
    "peptide": (
        f"{PEPTIDE_PARTNER_FLOOR}-{PROTEIN_ANCHOR_FLOOR} Da — a client peptide "
        f"or degron. Admissible as the NON-anchor partner from v1.2, and "
        f"reported as its own stratum in every interface and contact analysis"
    ),
    "below_floor": (
        f"<= {PEPTIDE_PARTNER_FLOOR} Da — a single residue, dipeptide or "
        f"crystallisation additive. Never admissible"
    ),
    "unknown": (
        "no numeric weight could be read; treated as inadmissible, because an "
        "unknown weight cannot be SHOWN to clear a floor"
    ),
}


def entity_weight_numeric(value: Any) -> float | None:
    """
    Coerce a stored entity weight to a float, or None.

    The pipeline stores `entity.get("entity_weight", "Unknown")`, so the value
    may be the STRING "Unknown". This coerces rather than casting:
    `float("Unknown")` raises, and `"Unknown" or 0` is the truthy string
    "Unknown", so an `or 0` guard is ineffective (assumptions.md §16 Gotcha 26).

    None is returned rather than 0.0 so the caller can tell "no weight" from
    "a weight of zero" — `classify_partner` maps the former to `unknown`.

    Only scalars and single-valued sequences are accepted. `pd.to_numeric`
    RAISES `ValueError` on a dict or a set rather than coercing, and returns an
    *array* for a multi-element list, whose `pd.isna` is then ambiguous in a
    boolean context — either would crash Step 2 on one malformed entity. Both
    are mapped to None here: the Solr list-vs-scalar shape confusion
    (assumptions.md §16 Gotcha 12) has bitten this pipeline often enough that a
    weight coercion must not trust the shape it is handed.
    """
    if isinstance(value, (list, tuple)):
        if len(value) != 1:
            return None
        value = value[0]
    if not isinstance(value, (int, float, str)) or isinstance(value, bool):
        return None
    try:
        w = pd.to_numeric(value, errors="coerce")
    except (ValueError, TypeError):            # pragma: no cover - defensive
        return None
    if w is None or pd.isna(w):
        return None
    return float(w)


def classify_partner(
    weight: Any,
    *,
    anchor_floor: float = PROTEIN_ANCHOR_FLOOR,
    partner_floor: float = PEPTIDE_PARTNER_FLOOR,
) -> str:
    """Classify one protein entity by weight. See PARTNER_CLASSES."""
    w = entity_weight_numeric(weight)
    if w is None:
        return "unknown"
    if w > anchor_floor:
        return "protein"
    if w > partner_floor:
        return "peptide"
    return "below_floor"


def pair_weights_qualify(
    wa: Any,
    wb: Any,
    *,
    anchor_floor: float | None = PROTEIN_ANCHOR_FLOOR,
    partner_floor: float | None = PEPTIDE_PARTNER_FLOOR,
    symmetric_floor: float | None = None,
) -> bool:
    """
    Does this pair of weights clear the floor?

    Two modes, and exactly one is used:

    * **asymmetric** (v1.2 default): ``max > anchor_floor and min > partner_floor``.
      One real protein, the other may be a peptide client.
    * **symmetric** (v1.1): pass ``symmetric_floor=2000`` and both must exceed
      it. Set this to reproduce a v1.1-scope build.

    An unreadable weight never qualifies: it cannot be *shown* to clear a floor,
    so the pair is rejected rather than admitted on missing evidence.
    """
    a = entity_weight_numeric(wa)
    b = entity_weight_numeric(wb)
    if a is None or b is None:
        return False
    if symmetric_floor is not None:
        return a > symmetric_floor and b > symmetric_floor
    if anchor_floor is None or partner_floor is None:
        raise ValueError(
            "pair_weights_qualify needs either symmetric_floor, or both "
            "anchor_floor and partner_floor")
    return max(a, b) > anchor_floor and min(a, b) > partner_floor


# ---------------------------------------------------------------------------
# Accessions: a PRO_* feature identifier is not an accession
# ---------------------------------------------------------------------------
#
# Surfaced by the v1.2 assessment: a 14-3-3γ/CAMKK2 entry carries
# ('P61981', 'PRO_0000058606', 'PRO_0000086144', 'Q96RR4', ...). `PRO_*` is a
# UniProt chain/peptide FEATURE identifier — exactly what appears when an entity
# is a processed peptide rather than a whole protein. It is not fetchable from
# the UniProt REST API, has no canonical sequence of its own, and is not a
# cluster key.
#
# Three places broke on it before this module existed:
#   * Step 3's primary-accession selection took `accessions[0]`, so a PRO_* ID
#     could become an entity's primary accession;
#   * Step 5.3's name mapping and Step 5.6c's FASTA fetch both fail on it,
#     recording `unavailable` provenance and depressing conversion coverage;
#   * cluster_stats.e3_target_pair_key() keys on accession strings, so a PRO_*
#     ID formed its own singleton cluster and inflated the cluster count.

#: UniProt accession format, both historical patterns, with an optional isoform
#: suffix. Deliberately strict: the point is to tell an accession from a
#: feature identifier, not to accept anything accession-shaped.
UNIPROT_ACCESSION_RE = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]"
    r"|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?$"
)

#: UniProt feature identifiers: PRO_ (chain/peptide), VAR_, VSP_, CAR_.
FEATURE_ID_RE = re.compile(r"^(?:PRO|VAR|VSP|CAR)_[0-9]+$")


def is_real_accession(value: Any) -> bool:
    """True for a fetchable UniProt accession (isoform suffix allowed)."""
    return bool(UNIPROT_ACCESSION_RE.match(str(value or "").strip().upper()))


def is_feature_id(value: Any) -> bool:
    """True for a UniProt feature identifier such as ``PRO_0000058606``."""
    return bool(FEATURE_ID_RE.match(str(value or "").strip().upper()))


def pick_primary_accession(accessions: Any) -> str | None:
    """
    The primary accession for one entity: the FIRST real accession, in the order
    the source listed them.

    UniProt, and the PDB search index that carries UniProt's mapping, list an
    entity's primary accession first. So the order of the list *is* the
    information, and this function must not reorder it before choosing:

    1. walk the accessions in the order given and return the first that is a
       real, fetchable UniProt accession (an isoform such as ``P12345-2`` counts,
       and is returned as written);
    2. skip chain-feature identifiers (``PRO_*``/``VAR_*``/``VSP_*``/``CAR_*``)
       and blanks wherever they sit in the list;
    3. return None when the entity carries only feature identifiers, or nothing.

    Returning None rather than a `PRO_*` string is what makes the failure
    visible: a consumer sees an absent accession instead of an identifier that
    looks usable and 404s three steps later.

    **Order-preserving, not sorted.** An earlier revision sorted the accessions
    "for determinism". That was wrong for an entity with several accessions (a
    fusion construct, say): the lowest-sorting accession is not the primary one,
    so the entity was keyed by whichever protein sorted first. Sorting also
    added nothing for the Solr lists the pipeline passes, which already arrive
    in a fixed order — the same entity gives the same answer on every run.

    The one exception is a ``set``/``frozenset``: it has no order to preserve,
    so it is sorted, which is the only deterministic choice available. Do not
    pass a set when the source order is known.
    """
    if accessions is None:
        return None
    if isinstance(accessions, str):
        accessions = [accessions]
    elif hasattr(accessions, "tolist") and not isinstance(accessions, (list, tuple, set, frozenset)):
        accessions = accessions.tolist()        # numpy array / pandas Series
    if isinstance(accessions, (set, frozenset)):
        accessions = sorted(str(a) for a in accessions if a is not None)
    elif not isinstance(accessions, (list, tuple)):
        return None
    for candidate in accessions:
        if candidate is None:
            continue
        cleaned = str(candidate).strip()
        if cleaned and is_real_accession(cleaned):
            return cleaned
    return None


def entity_accession_status(accessions: Any) -> str:
    """
    ``"ok"`` | ``"feature_id_only"`` | ``"none"``.

    ``feature_id_only`` is the case worth acting on: the entity IS annotated,
    but only with a chain-feature identifier, so nothing downstream can resolve
    it. Distinguishing it from ``none`` matters because the two have different
    causes — a processed peptide versus an unmapped chain.
    """
    if accessions is None:
        return "none"
    if isinstance(accessions, str):
        accessions = [accessions]
    if not isinstance(accessions, (list, tuple, set)):
        return "none"
    cleaned = [str(a).strip() for a in accessions if a is not None and str(a).strip()]
    if not cleaned:
        return "none"
    if any(is_real_accession(a) for a in cleaned):
        return "ok"
    if any(is_feature_id(a) for a in cleaned):
        return "feature_id_only"
    return "none"


def entity_admissible(
    accessions: Any,
    *,
    require_real_accession: bool = True,
) -> bool:
    """
    May this entity serve as a partner at all?

    With ``require_real_accession`` (the v1.2 default), an entity carrying only
    `PRO_*` identifiers is rejected: it cannot be name-mapped, sequence-fetched
    or used as a cluster key, so admitting it produces a row that every later
    step has to special-case.

    **This interacts with the asymmetric floor and the interaction is not
    free.** A processed-peptide entity is precisely the kind of partner §2.1
    exists to admit, and it is also the kind most likely to carry only a feature
    identifier. The pipeline therefore reports how many pairs this rejects
    (`n_pairs_rejected_feature_id_only`) rather than discarding them quietly —
    if that count is material, the right response is to map the feature ID to
    its parent accession, not to widen the filter.

    ``require_real_accession=False`` relaxes only the feature-identifier
    rejection, restoring v1.1 scope. An entity with **no** annotation at all
    stays inadmissible either way: it cannot be keyed, named or clustered under
    any scope, so admitting it would not widen the database, only produce rows
    with a null identifier that later steps would have to special-case.
    """
    if not require_real_accession:
        return entity_accession_status(accessions) != "none"
    return entity_accession_status(accessions) == "ok"


# ---------------------------------------------------------------------------
# Row-level annotation, for df_final / df_final_all
# ---------------------------------------------------------------------------

def peptide_partner_entities(
    row: Mapping,
    *,
    weight_col: str = "protein_entity_to_weight_valid_int_only",
    anchor_floor: float = PROTEIN_ANCHOR_FLOOR,
    partner_floor: float = PEPTIDE_PARTNER_FLOOR,
) -> dict[str, float]:
    """
    ``{entity_id: weight}`` for the validated entities of one row that fall in
    the peptide band.

    Reads the *validated* weight map, so only entities that actually survived
    into the row are considered. Entities with no numeric weight are omitted
    rather than guessed at.
    """
    out: dict[str, float] = {}
    for ent, w in (row.get(weight_col) or {}).items():
        cls = classify_partner(w, anchor_floor=anchor_floor,
                               partner_floor=partner_floor)
        if cls == "peptide":
            num = entity_weight_numeric(w)
            if num is not None:
                out[str(ent)] = num
    return out


def annotate_peptide_partners(
    df: pd.DataFrame,
    *,
    weight_col: str = "protein_entity_to_weight_valid_int_only",
    anchor_floor: float = PROTEIN_ANCHOR_FLOOR,
    partner_floor: float = PEPTIDE_PARTNER_FLOOR,
    copy: bool = True,
) -> pd.DataFrame:
    """
    Add the two peptide-partner columns to an entry-level frame.

    ``peptide_partner_entities``  dict  {entity_id: weight_Da}
    ``has_peptide_partner``       bool  True when the entry rests on at least
                                        one peptide-band partner

    Purely additive, following the v1.1.3 precedent (§25d): nothing is renamed
    or dropped, and a v1.1-scope view is recoverable by filtering on
    ``~has_peptide_partner``.
    """
    out = df.copy() if copy else df
    ents = out.apply(
        lambda r: peptide_partner_entities(
            r, weight_col=weight_col, anchor_floor=anchor_floor,
            partner_floor=partner_floor),
        axis=1,
    )
    out["peptide_partner_entities"] = ents
    out["has_peptide_partner"] = ents.map(bool)
    return out


# ---------------------------------------------------------------------------
# Per-site frame integration — the distinct group for interface analysis
# ---------------------------------------------------------------------------

def label_site_partner_class(
    site_df: pd.DataFrame,
    entry_df: pd.DataFrame,
    *,
    weight_col: str = "protein_entity_to_weight_valid_int_only",
    anchor_floor: float = PROTEIN_ANCHOR_FLOOR,
    partner_floor: float = PEPTIDE_PARTNER_FLOOR,
    verbose: bool = True,
) -> pd.DataFrame:
    """
    Add ``entity_weight`` and ``partner_class`` to a per-site frame.

    A site belongs to one protein entity, so the class describes **that side**
    of the interface: a `peptide` site is one where the contacting entity is
    itself a client peptide. That is the granularity the interface statistics
    need — a peptide side contributes fewer residues by construction, so
    pooling it with protein sides biases residue counts, interface composition,
    hydrophobicity and conservation in a direction unrelated to mechanism.

    Call this immediately after `extract_site_descriptors`, before the bridging
    and frequency filters, so every later cell can stratify.
    """
    weights: dict[tuple[str, str], Any] = {}
    for _, row in entry_df.iterrows():
        pid = str(row["pdb_id"]).lower()
        for ent, w in (row.get(weight_col) or {}).items():
            weights[(pid, str(ent))] = w

    out = site_df.copy()
    keys = list(zip(out["pdb_id"].astype(str).str.lower(),
                    out["entity_id"].astype(str)))
    raw = [weights.get(k) for k in keys]
    out["entity_weight"] = [entity_weight_numeric(w) for w in raw]
    out["partner_class"] = [
        classify_partner(w, anchor_floor=anchor_floor,
                         partner_floor=partner_floor) for w in raw
    ]
    if verbose:
        counts = out["partner_class"].value_counts()
        print(f"  label_site_partner_class: {len(out)} sites — "
              + ", ".join(f"{k} {v}" for k, v in counts.items()))
        n_unknown = int(counts.get("unknown", 0))
        if n_unknown:
            print(f"    ⚠  {n_unknown} site(s) have no readable entity weight; "
                  f"they are labelled 'unknown' and are excluded from both "
                  f"strata rather than defaulted into one.")
    return out


def split_by_partner_class(
    site_df: pd.DataFrame,
    *,
    verbose: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Split a labelled site frame into ``(protein_sites, peptide_sites)``.

    `unknown` and `below_floor` sites appear in **neither** frame. That is
    deliberate: defaulting an unweighted site into one stratum would make a
    missing value look like a measurement, which is the failure mode
    assumptions.md §25d's empty-list contract exists to prevent.

    The protein frame is what every protein–protein comparison should use. The
    peptide frame is reported in its own right and must not be pooled with it.
    """
    if "partner_class" not in site_df.columns:
        raise KeyError(
            "split_by_partner_class needs a 'partner_class' column — call "
            "label_site_partner_class(site_df, entry_df) first.")
    prot = site_df[site_df["partner_class"] == "protein"].copy()
    pept = site_df[site_df["partner_class"] == "peptide"].copy()
    if verbose:
        held = len(site_df) - len(prot) - len(pept)
        print(f"  split_by_partner_class: {len(prot)} protein-side sites, "
              f"{len(pept)} peptide-side sites"
              + (f", {held} withheld (unknown/below_floor)" if held else ""))
    return prot, pept


def entry_peptide_flag_lookup(entry_df: pd.DataFrame) -> dict[str, bool]:
    """
    ``{pdb_id: has_peptide_partner}`` from an entry-level frame.

    Returns ``{}`` when the column is absent, which is how a **pre-v1.2 build**
    presents itself: `annotate_peptide_partners` had not run, so nothing was
    labelled. Callers must read an empty lookup as "unlabelled", never as "no
    entry has a peptide partner" — see `stratify_by_peptide_partner`.
    """
    if "has_peptide_partner" not in entry_df.columns:
        return {}
    return {
        str(p).lower(): bool(f)
        for p, f in zip(entry_df["pdb_id"], entry_df["has_peptide_partner"])
    }


def stratify_by_peptide_partner(
    df: pd.DataFrame,
    flag_lookup: Mapping[str, bool] | None = None,
    *,
    label: str = "",
    verbose: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Split an ENTRY-level or bound-molecule-level frame into
    ``(without_peptide_partner, with_peptide_partner)``.

    The companion to `split_by_partner_class`, for frames that have no per-site
    row. `df_pisa`, `area_df` and `hbond_by_role` are keyed by `pdb_id` (and
    `bm_id`), not by entity, so a per-site `partner_class` cannot apply to them
    — the correct key there is the entry-level `has_peptide_partner` flag.

    Resolution order, and each case matters:

    1. ``df`` already carries `has_peptide_partner` — used directly.
    2. ``flag_lookup`` is non-empty — joined on a lowercased `pdb_id`.
    3. **Neither** — the frame is from a pre-v1.2 build. Everything is returned
       in the first element and the second is empty, with a warning. This is
       the correct degradation: under the v1.1 symmetric floor no entry COULD
       have a peptide-band partner, so "unlabelled" and "none" coincide for
       that build. They would NOT coincide for a v1.2 build whose labelling
       step was skipped, which is why it warns rather than passing silently.
    """
    out = df.copy()
    name = f" [{label}]" if label else ""

    if "has_peptide_partner" in out.columns:
        flags = out["has_peptide_partner"].fillna(False).astype(bool)
        source = "the frame's own column"
    elif flag_lookup:
        flags = (out["pdb_id"].astype(str).str.lower()
                 .map(dict(flag_lookup)))
        n_unknown = int(flags.isna().sum())
        flags = flags.fillna(False).astype(bool)
        source = "the entry-level lookup"
        if n_unknown and verbose:
            print(f"  ⚠{name} {n_unknown} row(s) name a pdb_id absent from the "
                  f"reference frame; treated as having no peptide partner.")
    else:
        if verbose:
            print(f"  ⚠{name} no `has_peptide_partner` label available — this "
                  f"frame is from a pre-v1.2 build.")
            print(f"     All {len(out):,} rows are treated as protein–protein. "
                  f"Correct for a v1.1 build (the symmetric 2000 Da floor made "
                  f"a peptide partner impossible), WRONG for a v1.2 build whose "
                  f"labelling step was skipped — re-run Step 6.1 if in doubt.")
        return out, out.iloc[0:0].copy()

    without = out[~flags].copy()
    with_pep = out[flags].copy()
    if verbose:
        print(f"  stratify_by_peptide_partner{name}: {len(without):,} without, "
              f"{len(with_pep):,} with a peptide-band partner "
              f"(from {source})")
        if len(with_pep):
            print(f"     The {len(with_pep):,} peptide-partner row(s) are "
                  f"reported separately and must NOT be pooled into a "
                  f"protein–protein comparison.")
    return without, with_pep


def partner_class_report(
    site_df: pd.DataFrame,
    *,
    group_col: str | None = "modality",
    cluster_col: str | None = "system_pair",
) -> pd.DataFrame:
    """
    Per-class site counts, with the independent-system count beside them.

    Both are reported because the peptide stratum is extremely redundant: on the
    v1.1 gold-standard analysis, 170 structures reduced to 14 systems and two
    systems held 132 of them. A site count alone would badly overstate how much
    independent evidence the stratum carries (§25b).
    """
    rows = []
    groups: list[tuple[str, pd.DataFrame]] = [("ALL", site_df)]
    if group_col and group_col in site_df.columns:
        groups += [(str(g), sub) for g, sub in site_df.groupby(group_col)]

    for gname, sub in groups:
        for cls in PARTNER_CLASSES:
            block = sub[sub["partner_class"] == cls] if "partner_class" in sub else sub.iloc[0:0]
            if block.empty:
                continue
            rec = {
                "group": gname,
                "partner_class": cls,
                "n_sites": len(block),
                "n_entries": block["pdb_id"].nunique(),
                "n_proteins": (block["uniprot_id"].nunique()
                               if "uniprot_id" in block else None),
            }
            if cluster_col and cluster_col in block.columns:
                rec["n_systems"] = block[cluster_col].nunique()
                rec["sites_per_system"] = round(
                    len(block) / max(rec["n_systems"], 1), 2)
            rows.append(rec)
    return pd.DataFrame(rows)
