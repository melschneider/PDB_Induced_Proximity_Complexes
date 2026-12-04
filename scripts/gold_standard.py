"""
gold_standard.py — external validation of ProxiPDB against literature-curated
ternary-complex sets.

WHY
---
Every validation in this project up to now has been internal: spot-check
entries, consistency checks, and a keyword benchmark scored against ProxiPDB's
own output.  None of it answers the question a reviewer asks first — *how much
of what the literature already knows does this pipeline recover?*

This module reads the structure lists published by the compound-centric
degrader databases and turns them into a recall measurement with a miss
analysis.  A miss is not automatically a pipeline failure: a gold-standard row
may point at a binary co-crystal rather than a ternary complex, or at a
structure in which no single ligand copy bridges two proteins, which ProxiPDB
excludes by design.  The classification below separates those cases from
genuine gaps.

SUPPORTED SOURCES
-----------------
=================  ==================================  ========================
source             file                                PDB column
=================  ==================================  ========================
TPDdb              TPD_PDB.txt (tab-separated)         Complex_PDB_ID
PROTAC-DB PROTAC   PROTAC-DB_protac_<release>.xlsx     PDB
PROTAC-DB glue     PROTAC-DB_mg_<release>.xlsx         PDB ID
=================  ==================================  ========================

All three pack several accessions into one cell, with different separators
("/" in TPDdb, ", " in PROTAC-DB), so parsing goes through one tolerant
splitter rather than per-source special cases.

Pure logic only: no network calls, no file-format assumptions beyond the column
name.  Covered by tests/test_gold_standard.py and
tests/test_gold_standard_miss_classes.py.

─────────────────────────────────────────────────────────────────────────────
v1.1 CORRECTION (2026-10-26) — THE MISS CLASSIFIER WAS MISATTRIBUTING
─────────────────────────────────────────────────────────────────────────────
`classify_miss` reported `failed_mutual_ppi` as the largest miss class, 178 of
483 curated structures (36.9%).  Measured offline against the Step 2 filter,
relaxing the mutual-PPI requirement recovers **1** of those 178.  The real
cause for 170 of them is Step 2's **protein-weight floor** (both partners must
exceed 2000 Da), which excludes peptide-client glue complexes — the 14-3-3 /
fusicoccin platform and the auxin/TIR1 system.

The classifier could not say so because it tested **neither** of Step 2's two
remaining conditions:

  * the entity-sharing test — one ligand *entity* must appear in the
    `int_lig_entity` list of >= 2 protein entities;
  * the protein-weight floor.

A structure failing either fell through to the `mutual_ppi` test and was
labelled there.  Three further defects were found in the same pass:

  1. **Test order did not follow pipeline order.** `outside_structural_prefilter`
     (a Step 1 condition) was tested second-to-last, and `no_bridging_instance`
     (Step 4) before the Step 2 conditions.  A structure is now attributed to
     the FIRST pipeline stage that rejects it, which is the only attribution
     that means anything.
  2. **`in_structural_baseline` is not Step 1 membership.** It was tested
     against `keyword_search_comparison.ipynb`'s `BASE_FQ`, which differs from
     the pipeline's Step 1 `FILTERS` in at least two clauses (`compound_weight`
     150–1700 vs 200–1700; `assembly_form` `hetero OR homo` vs `hetero` only).
     Only 1 of 483 structures was ever assigned to that class.  Prefer the new
     `in_step1` argument, fed from the pipeline's own `pdb_data`.
  3. **The diagnostic's mutual-PPI test is not Step 2's.** It pooled
     `uniprot_accession` and `interacting_uniprot_id` across every protein
     entity in the entry and intersected, where Step 2 requires a specific pair
     to annotate each other and reads `uniprot_id`.  `failed_mutual_ppi` is now
     returned only from the per-pair field, `mutual_ppi_pairwise`.

This is the third time this diagnostic has mislabelled a miss class
(assumptions.md §26 records the first two).  Each time the symptom was the
same: a plausible-looking breakdown with no error raised.  The classifier now
reports `undiagnosed_*` rather than guessing when the evidence for a stage is
absent, so a missing diagnostic field is visible instead of being absorbed by
the next test down.

─────────────────────────────────────────────────────────────────────────────
2026-11-28 CORRECTION — TWO CONDITIONS THE DIAGNOSTIC DID NOT TEST
─────────────────────────────────────────────────────────────────────────────
On the 2026-11-18 build 19 curated structures were reported `unexplained`.
Opened by hand, at least seven were not gaps:

  * **Step 4 was tested on the wrong ligands.** The notebook's
    `has_bridging_instance` accepted ANY bound molecule contacting two protein
    entities. Step 4 accepts only a bound molecule of a Step 2 candidate ligand
    (`valid_shared_ligands`). In 3ogk, 3zvu, 4ds8, 5m36, 5m37 and 7jux the
    candidate ligand contacts one protein only (checked by hand), so Step 4
    rejects them, yet the diagnostic did not report `no_bridging_instance`.
    `step2_candidate_ligands` now returns the candidate ligands, and the
    diagnostic tests only those. When the endpoint gives the diagnostic no
    answer at all, the miss is now `undiagnosed_step4`, not `unexplained`.
  * **Step 2's accession requirement was not tested.** Step 2 rejects a pair
    whose entity has no UniProt accession, or only a chain-feature identifier
    (`require_real_accession`; the largest Step 2 rejection, 76,996 pairs on
    that build). It is now the class `no_uniprot_accession`.

A third class, `binding_sites_unanswered`, separates "Step 4 saw no bridging
instance" from "PDBe did not answer for one of the entities", which Step 4
treats as unanswered and does not cache.

The re-run then showed why those six had no Step 4 candidate at all: the only
ligand entities annotated against two proteins were light (ions, buffer
molecules), so Step 2 had no candidate ligand. That is Step 2's ligand-weight
test applied to the SHARED ligands, which the entry-wide weight window cannot
see; it is now the class `shared_ligand_too_light` (`shared_ligand_weights`).
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping, Sequence

import pandas as pd

__all__ = [
    "PDB_ID_RE",
    "GoldSource",
    "GOLD_SOURCES",
    "extract_pdb_ids",
    "load_gold_source",
    "load_all_gold_sources",
    "build_gold_standard",
    "MISS_CLASSES",
    "PIPELINE_STAGE",
    "classify_miss",
    "recall_table",
    "summarise_gold_overlap",
    "miss_class_summary",
    "LIGAND_WEIGHT_FLOOR",
    "LIGAND_WEIGHT_CEILING",
    "PROTEIN_WEIGHT_FLOOR",
]

# A PDB accession is a digit followed by three alphanumerics.  Extended
# 8-character PDB IDs (pdb_0000xxxx) are also accepted and reduced to their
# 4-character short form, which is what df_final_all carries.
PDB_ID_RE = re.compile(r"^[0-9][a-z0-9]{3}$")
_EXTENDED_RE = re.compile(r"^pdb_0000([0-9][a-z0-9]{3})$")
_SPLIT_RE = re.compile(r"[,/;|+&\s]+")


# ---------------------------------------------------------------------------
# Pipeline thresholds, mirrored so the diagnostic and the pipeline cannot drift
#
# These MUST match assumptions.md §10 and pipeline cell 17.  They are declared
# here rather than passed in because a diagnostic that silently used a
# different threshold from the pipeline it diagnoses would be worse than no
# diagnostic at all.
# ---------------------------------------------------------------------------

#: Step 2: a candidate bridging ligand must exceed this (Da).
LIGAND_WEIGHT_FLOOR = 150

#: Step 1: the Solr `compound_weight` window's upper bound (Da).
LIGAND_WEIGHT_CEILING = 1700

#: Step 2 (v1.1): BOTH protein partners of a candidate pair had to exceed this
#: (Da). This is the threshold the v1.1 correction identified as the dominant
#: miss cause — 170 of the 178 structures the old diagnostic had blamed on
#: mutual PPI. See the module docstring and assumptions.md §10.
PROTEIN_WEIGHT_FLOOR = 2000

# ---------------------------------------------------------------------------
# v1.2: the weight rule is IMPORTED, not mirrored
#
# The note above says these constants must match pipeline cell 17, "because a
# diagnostic that silently used a different threshold from the pipeline it
# diagnoses would be worse than no diagnostic at all". v1.2 takes that
# further: the pair test itself now comes from `partner_scope`, the same
# module Step 2 calls, so the two cannot disagree even in principle.
#
# This is the direct lesson of the v1.1 failure. The old `classify_miss`
# reimplemented a mutual-PPI test that *looked* like Step 2's but pooled
# accessions across the entry instead of testing each pair, and it never
# implemented the weight test at all. Both copies parsed; they just answered
# different questions, and the result was three successive mislabelled miss
# classes. A mirrored constant is an invitation to that; a shared function is
# not.
# ---------------------------------------------------------------------------
try:                                             # noqa: E402
    from . import partner_scope as _pscope       # imported as scripts.gold_standard
except ImportError:                              # pragma: no cover
    import partner_scope as _pscope              # imported by path (tests)

#: v1.2: one partner must exceed this (Da) — the "real protein" side.
PROTEIN_ANCHOR_FLOOR = _pscope.PROTEIN_ANCHOR_FLOOR      # 2000

#: v1.2: the other partner must exceed this (Da) — the peptide-client side.
PEPTIDE_PARTNER_FLOOR = _pscope.PEPTIDE_PARTNER_FLOOR    # 300


@dataclass(frozen=True)
class GoldSource:
    """One external structure list."""
    key: str
    label: str
    filename: str
    pdb_column: str
    reader: str                 # "tsv" | "excel"
    citation: str
    modality_hint: str          # what this source is mostly about


GOLD_SOURCES: tuple[GoldSource, ...] = (
    GoldSource(
        key="tpddb",
        label="TPDdb",
        filename="TPD_PDB.txt",
        pdb_column="Complex_PDB_ID",
        reader="tsv",
        citation="Qin et al., Nucleic Acids Res 2026",
        modality_hint="all targeted-degradation modalities",
    ),
    GoldSource(
        key="protacdb_protac",
        label="PROTAC-DB (PROTAC set)",
        filename="PROTAC-DB_protac_*.xlsx",
        pdb_column="PDB",
        reader="excel",
        citation="Ge et al., Nucleic Acids Res 2025",
        modality_hint="PROTACs",
    ),
    GoldSource(
        key="protacdb_glue",
        label="PROTAC-DB (molecular glue set)",
        filename="PROTAC-DB_mg_*.xlsx",
        pdb_column="PDB ID",
        reader="excel",
        citation="Ge et al., Nucleic Acids Res 2025",
        modality_hint="molecular glues",
    ),
)


# ---------------------------------------------------------------------------
# Parsing
# ---------------------------------------------------------------------------

def _normalise_one(token: str) -> str | None:
    tok = token.strip().strip(".").lower()
    if not tok:
        return None
    ext = _EXTENDED_RE.match(tok)
    if ext:
        return ext.group(1)
    return tok if PDB_ID_RE.match(tok) else None


def extract_pdb_ids(values: Iterable) -> set[str]:
    """
    Pull every well-formed PDB accession out of a column of free text.

    Handles the several accessions per cell that all three sources use, with
    their different separators, and silently drops anything that is not a PDB
    accession ("N/A", "-", a DOI, a compound name).  Lower-cased to match
    `df_final_all["pdb_id"]`.
    """
    out: set[str] = set()
    for value in values:
        if value is None or (isinstance(value, float) and pd.isna(value)):
            continue
        for token in _SPLIT_RE.split(str(value)):
            norm = _normalise_one(token)
            if norm:
                out.add(norm)
    return out


def resolve_source_file(
    source: GoldSource,
    directory: str | Path,
    filename: str | None = None,
) -> Path:
    """
    Work out which file on disk a source should be read from.

    `filename` overrides the source's default and may be either an exact name
    or a glob. The glob is what makes release-dated downloads workable: point
    at ``PROTAC-DB_protac_*.xlsx`` and the newest match wins, so re-downloading
    a release needs no code change. ISO dates sort lexically, so "newest" is
    simply the last match in sorted order.

    Returns the chosen path, which may not exist — the caller reports that.
    """
    directory = Path(directory)
    name = filename or source.filename
    if any(ch in name for ch in "*?["):
        matches = sorted(p for p in directory.glob(name) if p.is_file())
        if matches:
            return matches[-1]
        return directory / name            # report the pattern itself as missing
    return directory / name


def load_gold_source(
    source: GoldSource,
    directory: str | Path = "../external_data",
    filename: str | None = None,
) -> tuple[set[str], dict]:
    """
    Read one gold-standard file and return (pdb_ids, provenance).

    `filename` overrides the source's default name, so a notebook can point at
    a release-dated download (``PROTAC-DB_protac_2026-06-06.xlsx``) without
    editing this module. Globs are accepted; see `resolve_source_file`.

    A missing file is not an error: it returns an empty set with
    `available=False`, so the notebook runs with whichever sources are present
    and says which it used.
    """
    path = resolve_source_file(source, directory, filename)
    prov: dict = {
        "key": source.key,
        "label": source.label,
        "file": str(path),
        "citation": source.citation,
        "modality_hint": source.modality_hint,
        "available": path.exists(),
        "n_rows": 0,
        "n_rows_with_pdb": 0,
        "n_pdb_ids": 0,
        "error": None,
    }
    if not path.exists():
        return set(), prov

    try:
        if source.reader == "tsv":
            df = pd.read_csv(path, sep="\t", dtype=str)
        else:
            df = pd.read_excel(path, sheet_name=0)
    except Exception as exc:                       # pragma: no cover
        prov["error"] = f"{type(exc).__name__}: {exc}"
        return set(), prov

    prov["n_rows"] = len(df)
    if source.pdb_column not in df.columns:
        prov["error"] = (
            f"column {source.pdb_column!r} not found; columns are "
            f"{list(df.columns)[:12]}..."
        )
        return set(), prov

    col = df[source.pdb_column]
    prov["n_rows_with_pdb"] = int(col.notna().sum())
    ids = extract_pdb_ids(col)
    prov["n_pdb_ids"] = len(ids)
    return ids, prov


def load_all_gold_sources(
    directory: str | Path = "../external_data",
    sources: Sequence[GoldSource] = GOLD_SOURCES,
    filenames: Mapping[str, str] | None = None,
) -> tuple[dict[str, set[str]], pd.DataFrame]:
    """
    Read every available source; returns ({key: ids}, provenance frame).

    `filenames` maps a source key to the file to read it from, overriding the
    default. Exact names and globs both work, so a notebook can name its
    downloads by release date without touching this module::

        gs.load_all_gold_sources(EXT, filenames={
            "protacdb_protac": "PROTAC-DB_protac_*.xlsx",
            "protacdb_glue":   "PROTAC-DB_mg_*.xlsx",
        })

    An unknown key is reported rather than ignored, because a silently
    unapplied override would look like a parsing failure later.
    """
    filenames = dict(filenames or {})
    unknown = set(filenames) - {s.key for s in sources}
    if unknown:
        raise KeyError(
            f"load_all_gold_sources: unknown source key(s) {sorted(unknown)}. "
            f"Valid keys are {[s.key for s in sources]}."
        )

    by_key: dict[str, set[str]] = {}
    rows = []
    for src in sources:
        ids, prov = load_gold_source(src, directory, filenames.get(src.key))
        by_key[src.key] = ids
        rows.append(prov)
    return by_key, pd.DataFrame(rows)


def build_gold_standard(by_key: Mapping[str, set[str]]) -> pd.DataFrame:
    """
    One row per gold-standard PDB ID, recording which sources list it.

    The union is the benchmark; the per-source columns let a miss be attributed
    to the source that claimed it, and let the two independent sources be
    cross-checked against each other.
    """
    all_ids = sorted(set().union(*by_key.values()) if by_key else set())
    rows = []
    for pid in all_ids:
        rec = {"pdb_id": pid}
        for key, ids in by_key.items():
            rec[f"in_{key}"] = pid in ids
        rec["n_sources"] = sum(bool(rec[f"in_{k}"]) for k in by_key)
        rows.append(rec)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Miss classification
# ---------------------------------------------------------------------------
#
# ORDERED BY PIPELINE STAGE.  A structure is attributed to the FIRST stage that
# rejects it, because that is the only attribution that supports a decision:
# relaxing a Step 4 condition cannot recover a structure Step 2 already threw
# away.  The pre-v1.1-correction order mixed stages and produced a dominant
# miss class that measurement showed to be worth one structure.
#
# `PIPELINE_STAGE` names the stage each class belongs to, so a report can group
# by stage without re-deriving the mapping.
# ---------------------------------------------------------------------------

MISS_CLASSES: dict[str, str] = {
    "recovered": "present in df_final_all — ProxiPDB found it",
    "obsolete_entry": (
        "the PDB entry does not resolve (superseded or withdrawn); the gold "
        "standard points at an accession that no longer exists"
    ),
    "not_a_ternary_candidate": (
        "fewer than two protein entities, or no interacting ligand — the gold "
        "standard row points at a binary co-crystal, not a ternary complex"
    ),
    "outside_structural_prefilter": (
        "does not pass the pipeline's Step 1 Solr filters at all (assembly "
        "composition, chain count, compound-weight window, or no interacting "
        "ligand annotation)"
    ),
    "ligand_entity_not_shared": (
        "no single ligand ENTITY is annotated as interacting with two or more "
        "protein entities, so Step 2's entity-level sharing test drops it. "
        "This is an entity-level test and is weaker than the instance-level "
        "one in Step 4 — failing it means the PDBe annotation does not even "
        "place one compound type on two proteins"
    ),
    "shared_ligand_too_light": (
        f"the only ligand entities shared by two protein entities weigh "
        f"{LIGAND_WEIGHT_FLOOR} Da or less, or have no recorded weight (ions, "
        f"buffer molecules), so Step 2 has no candidate ligand. The designed "
        f"ligand, if any, is annotated against one protein only"
    ),
    "outside_weight_window": (
        f"the bridging ligand falls outside the {LIGAND_WEIGHT_FLOOR}-"
        f"{LIGAND_WEIGHT_CEILING} Da candidate window"
    ),
    "protein_below_weight_floor": (
        f"no candidate protein pair has BOTH partners above "
        f"{PROTEIN_WEIGHT_FLOOR} Da, so Step 2's peptide floor drops it. This "
        f"is the dominant miss cause and it excludes peptide-client glue "
        f"complexes (14-3-3/fusicoccin, auxin/TIR1) by construction — a scope "
        f"choice, not a defect, but a consequential one"
    ),
    "no_uniprot_accession": (
        "every protein pair that shares a ligand and clears the weight floor has "
        "an entity with no UniProt accession (or only a chain-feature "
        "identifier), so Step 2's accession requirement drops it — typical of "
        "synthetic or unmapped peptides"
    ),
    "failed_mutual_ppi": (
        "no candidate protein pair mutually annotates the other as an "
        "interaction partner, so the Step 2 metadata filter drops it"
    ),
    "binding_sites_unanswered": (
        "PDBe did not answer the binding-sites request for at least one protein "
        "entity, and the entities it did answer for show no bridging instance; "
        "Step 4 leaves such an entry out and retries it on the next run"
    ),
    "no_bridging_instance": (
        "two or more proteins and a shared ligand type, but no single "
        "bound molecule of a Step 2 candidate ligand contacts two of them — "
        "excluded by design, and exactly the ambiguity instance-level "
        "validation exists to resolve"
    ),
    "undiagnosed_step1": (
        "no Step 1 membership evidence was supplied, so an earlier-stage "
        "rejection cannot be ruled out — pass in_step1="
    ),
    "undiagnosed_step2": (
        "Step 1 was passed but no Step 2 evidence was supplied, so the stage "
        "that rejected this structure is unknown — extend the live diagnostic"
    ),
    "undiagnosed_step4": (
        "every Step 2 test passed, but the diagnostic could not test Step 4 "
        "(no candidate ligand identified, or no binding-sites answer) — "
        "re-run the diagnostic or open the entry"
    ),
    "unexplained": "passed every check we can test offline — inspect by hand",
}

#: Which pipeline stage each miss class belongs to.  Reporting grouped by stage
#: is what makes the breakdown actionable: a Step 2 class is a threshold to
#: reconsider, a Step 4 class is the resource working as designed.
PIPELINE_STAGE: dict[str, str] = {
    "recovered": "recovered",
    "obsolete_entry": "source",
    "not_a_ternary_candidate": "source",
    "outside_structural_prefilter": "step1",
    "ligand_entity_not_shared": "step2",
    "shared_ligand_too_light": "step2",
    "outside_weight_window": "step2",
    "protein_below_weight_floor": "step2",
    "no_uniprot_accession": "step2",
    "failed_mutual_ppi": "step2",
    "binding_sites_unanswered": "step4",
    "no_bridging_instance": "step4",
    "undiagnosed_step1": "undiagnosed",
    "undiagnosed_step2": "undiagnosed",
    "undiagnosed_step4": "undiagnosed",
    "unexplained": "unexplained",
}

#: Classes where ProxiPDB's behaviour is correct rather than a scope choice.
NOT_A_PIPELINE_FAULT = frozenset({
    "recovered", "obsolete_entry", "not_a_ternary_candidate",
    "no_bridging_instance",
})

#: Classes that are consequences of a documented, adjustable threshold.
SCOPE_CHOICE = frozenset({
    "outside_structural_prefilter", "ligand_entity_not_shared",
    "shared_ligand_too_light", "outside_weight_window", "protein_below_weight_floor",
    "no_uniprot_accession", "failed_mutual_ppi",
})


def classify_miss(
    pdb_id: str,
    *,
    in_final: bool,
    in_step1: bool | None = None,
    in_structural_baseline: bool | None = None,
    diagnosis: Mapping | None = None,
    require_mutual_ppi: bool = False,
    require_symmetric_floor: bool = False,
) -> tuple[str, str]:
    """
    Classify one gold-standard structure, attributing it to the FIRST pipeline
    stage that rejects it.

    Parameters
    ----------
    in_final
        Whether the accession is in `df_final_all`.
    in_step1
        Whether the accession is in the pipeline's own Step 1 output
        (``pdb_id in pdb_data``).  **Prefer this.**  It is the only evidence
        that actually tests Step 1.
    in_structural_baseline
        Legacy fallback: whether the accession appears in the cached PDBe
        structural-baseline hit set from `keyword_search_comparison`
        (``BASE_FQ`` with no keyword).  **This is NOT Step 1** — the two filter
        sets differ (see the module docstring) — so it is used only when
        `in_step1` is None, and the returned detail says so.
    diagnosis
        Per-entry result from the live PDBe diagnostic in the notebook. Keys,
        all optional, each ``None`` when not determined:

        ``exists``                    bool
        ``n_protein_entities``        int
        ``has_interacting_ligand``    bool
        ``shared_ligand_entity``      bool  — Step 2 entity-sharing test
        ``shared_ligand_above_floor`` bool — Step 2 ligand-weight test, on the
                                              ligand entities shared by two
                                              proteins (`shared_ligand_weights`)
        ``shared_ligands``            dict[str, float|None] — those ligands,
                                              for the detail message
        ``ligand_weights``            list[float]
        ``has_weight_qualifying_pair`` bool — Step 2 protein-weight floor
        ``min_protein_weight``        float — for the detail message only
        ``has_accession_qualifying_pair`` bool — Step 2 accession requirement
                                              (from `step2_candidate_ligands`)
        ``mutual_ppi_pairwise``       bool  — Step 2, per-pair (matches Step 2)
        ``mutual_ppi``               bool  — legacy POOLED approximation;
                                              never used for the verdict
        ``has_bridging_instance``     bool  — Step 4, on the Step 2 candidate
                                              ligands only
        ``step4_ligands``             list[str] — those candidate ligands (CCD),
                                              for the detail message
        ``binding_sites_unanswered``  list[str] — protein entities whose
                                              binding-sites request was not
                                              answered with HTTP 200
    require_mutual_ppi
        Whether the build being diagnosed applied Step 2's mutual-PPI
        requirement.  Defaults to ``False`` (v1.2 scope); pass ``True`` to
        diagnose a v1.1 build, so the same code path diagnoses both.
    require_symmetric_floor
        Whether the build applied the v1.1 symmetric 2000 Da protein floor to
        BOTH partners.  Defaults to ``False`` (v1.2's asymmetric 2000/300).

        **Both flags must match the build being diagnosed.** A diagnostic run
        at the wrong scope does not merely mislabel the odd structure — it
        reports a filter that is no longer in the pipeline as the dominant
        miss cause, which is precisely the v1.1 failure this module was
        rewritten to fix.  The caller gets them from `STEP2_SCOPE`, which the
        pipeline records in SNAPSHOT.json, rather than assuming.

    Returns
    -------
    (class_key, detail)
    """
    if in_final:
        return "recovered", ""

    d = diagnosis or {}

    # ---- the source itself ------------------------------------------------
    if d.get("exists") is False:
        return "obsolete_entry", "PDBe returned no entry for this accession"

    n_ent = d.get("n_protein_entities")
    if n_ent is not None and n_ent < 2:
        return ("not_a_ternary_candidate",
                f"{n_ent} protein entit{'y' if n_ent == 1 else 'ies'}")

    if d.get("has_interacting_ligand") is False:
        return "not_a_ternary_candidate", "no interacting ligand reported"

    # ---- Step 1 -----------------------------------------------------------
    # Tested FIRST among the pipeline stages. The pre-correction order tested
    # it second-to-last, so a Step 1 rejection was attributed to Step 2.
    if in_step1 is False:
        return ("outside_structural_prefilter",
                "absent from the pipeline's Step 1 output (pdb_data)")
    if in_step1 is None:
        if in_structural_baseline is False:
            return ("outside_structural_prefilter",
                    "absent from the keyword-free BASE_FQ baseline — NOTE this "
                    "is not the pipeline's Step 1 filter set; pass in_step1")
        if in_structural_baseline is None:
            return ("undiagnosed_step1",
                    "no Step 1 membership supplied; pass in_step1=(pdb_id in "
                    "pdb_data)")

    # ---- Step 2, in the order the filter applies them ---------------------
    if d.get("shared_ligand_entity") is False:
        return ("ligand_entity_not_shared",
                "no ligand entity is annotated against two or more protein "
                "entities")

    if d.get("shared_ligand_above_floor") is False:
        shared = d.get("shared_ligands") or {}
        listed = ", ".join(
            f"{c} {w:.0f} Da" if isinstance(w, (int, float)) else f"{c} (no weight)"
            for c, w in sorted(shared.items()))
        return ("shared_ligand_too_light",
                f"ligands shared by two protein entities: {listed or 'none named'}; "
                f"none above {LIGAND_WEIGHT_FLOOR} Da")

    weights = d.get("ligand_weights")
    if weights:
        numeric = [w for w in weights if w is not None]
        in_window = [w for w in numeric
                     if LIGAND_WEIGHT_FLOOR <= w <= LIGAND_WEIGHT_CEILING]
        if numeric and not in_window:
            return ("outside_weight_window",
                    f"ligand weights {min(numeric)}-{max(numeric)} Da all "
                    f"outside {LIGAND_WEIGHT_FLOOR}-{LIGAND_WEIGHT_CEILING}")

    if d.get("has_weight_qualifying_pair") is False:
        w_min = d.get("min_protein_weight")
        detail = (f"smallest protein partner {w_min:.0f} Da"
                  if isinstance(w_min, (int, float)) else
                  "no pair clears the floor")
        # The detail must name the floor THAT WAS ACTUALLY APPLIED. Reporting
        # the symmetric 2000 Da figure while running the asymmetric test would
        # reproduce the v1.1 defect in miniature: a correct verdict with a
        # misleading reason, which is what sent this investigation down the
        # mutual-PPI path for three rounds.
        floor_text = (f"floor is {PROTEIN_WEIGHT_FLOOR} Da on BOTH partners"
                      if require_symmetric_floor else
                      f"floor is {PROTEIN_ANCHOR_FLOOR} Da on one partner and "
                      f"{PEPTIDE_PARTNER_FLOOR} Da on the other")
        return ("protein_below_weight_floor", f"{detail}; {floor_text}")

    if d.get("has_accession_qualifying_pair") is False:
        return ("no_uniprot_accession",
                "every ligand-sharing pair that clears the weight floor has an "
                "entity without a UniProt accession")

    if require_mutual_ppi and d.get("mutual_ppi_pairwise") is False:
        return ("failed_mutual_ppi",
                "no candidate pair mutually annotates the other (per-pair test)")

    # ---- Step 4 -----------------------------------------------------------
    if d.get("has_bridging_instance") is False:
        ligs = d.get("step4_ligands")
        on = f" of {', '.join(ligs)}" if ligs else ""
        unanswered = d.get("binding_sites_unanswered")
        if unanswered:
            return ("binding_sites_unanswered",
                    f"no answer for protein entit"
                    f"{'y' if len(unanswered) == 1 else 'ies'} "
                    f"{', '.join(map(str, unanswered))}; no bound molecule{on} "
                    f"contacts two of the entities that were answered")
        return ("no_bridging_instance",
                f"no bound molecule{on} contacts two distinct protein entities")

    # ---- nothing left to test --------------------------------------------
    step2_fields = ("shared_ligand_entity", "has_weight_qualifying_pair",
                    "mutual_ppi_pairwise")
    if all(d.get(k) is None for k in step2_fields):
        return ("undiagnosed_step2",
                "no Step 2 evidence supplied (shared_ligand_entity, "
                "has_weight_qualifying_pair, mutual_ppi_pairwise all absent)")

    if d.get("has_bridging_instance") is None:
        return ("undiagnosed_step4",
                "Step 4 could not be tested: no Step 2 candidate ligand was "
                "identified, or the binding-sites endpoint gave no answer")

    return "unexplained", "no offline check accounts for this miss"


# ---------------------------------------------------------------------------
# Reporting
# ---------------------------------------------------------------------------

def recall_table(
    gold: pd.DataFrame,
    proxipdb_ids: set[str],
    modality_ids: Mapping[str, set[str]] | None = None,
) -> pd.DataFrame:
    """
    Recall of each gold-standard source, and of their union, against
    `df_final_all` and optionally against each modality subset.

    Recall here means: of the structures the literature lists as ternary
    complexes, what fraction does ProxiPDB contain.  Unlike the keyword
    benchmark, the denominator is external to this project.
    """
    rows = []
    source_cols = [c for c in gold.columns if c.startswith("in_")]

    def _row(label: str, ids: set[str]) -> dict:
        n = len(ids)
        found = ids & proxipdb_ids
        rec = {
            "gold_source": label,
            "n_gold": n,
            "n_recovered": len(found),
            "recall": round(len(found) / n, 3) if n else float("nan"),
        }
        if modality_ids:
            for mod, mids in modality_ids.items():
                rec[f"in_{mod}"] = len(ids & mids)
        return rec

    for col in source_cols:
        label = col[3:]
        ids = set(gold.loc[gold[col], "pdb_id"])
        rows.append(_row(label, ids))

    rows.append(_row("UNION (all sources)", set(gold["pdb_id"])))
    multi = set(gold.loc[gold["n_sources"] >= 2, "pdb_id"])
    if multi:
        rows.append(_row("listed by 2+ sources", multi))
    return pd.DataFrame(rows)


def miss_class_summary(classifications: Iterable[str]) -> pd.DataFrame:
    """
    Counts per miss class, in pipeline order, with the stage and roll-up
    attached.

    Returned rather than printed so a figure cell can read it, which is what
    Figure 8 panel C needs after the v1.1 correction split the old
    `failed_mutual_ppi` bar.
    """
    counts = pd.Series(list(classifications)).value_counts()
    total = int(counts.sum())
    rows = []
    for cls in MISS_CLASSES:
        n = int(counts.get(cls, 0))
        if n == 0:
            continue
        rows.append({
            "classification": cls,
            "stage": PIPELINE_STAGE.get(cls, "unknown"),
            "n": n,
            "share": n / total if total else float("nan"),
            "roll_up": ("correct" if cls in NOT_A_PIPELINE_FAULT else
                        "scope_choice" if cls in SCOPE_CHOICE else
                        "needs_attention"),
            "description": MISS_CLASSES[cls],
        })
    unknown = sorted(set(counts.index) - set(MISS_CLASSES))
    for cls in unknown:                                   # pragma: no cover
        rows.append({
            "classification": cls, "stage": "unknown",
            "n": int(counts[cls]), "share": int(counts[cls]) / total,
            "roll_up": "needs_attention",
            "description": "UNRECOGNISED class — classify_miss and MISS_CLASSES "
                           "have drifted apart",
        })
    return pd.DataFrame(rows)


def summarise_gold_overlap(by_key: Mapping[str, set[str]]) -> str:
    """How much the external sources agree with each other — context for how
    authoritative any single one of them is."""
    keys = [k for k, v in by_key.items() if v]
    lines = ["Agreement between the external sources:", ""]
    for i, a in enumerate(keys):
        for b in keys[i + 1:]:
            inter = by_key[a] & by_key[b]
            union = by_key[a] | by_key[b]
            lines.append(
                f"  {a} vs {b}: {len(inter)} shared of {len(union)} combined "
                f"(Jaccard {len(inter) / max(len(union), 1):.3f})"
            )
    only = {k: len(by_key[k] - set().union(*(by_key[o] for o in keys if o != k)))
            for k in keys}
    lines.append("")
    for k, n in only.items():
        lines.append(f"  listed ONLY by {k}: {n}")
    lines += [
        "",
        "  Low agreement between two curated databases is itself a result: it",
        "  means neither is a complete list, so the union is the fairer",
        "  benchmark and recall against any single source understates coverage.",
    ]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# PDBe Solr field conventions
#
# These helpers live here, rather than in the notebook that uses them,
# because they encode an external contract that has broken this project twice
# and both failures were silent. Keeping them importable is what makes them
# testable; see tests/test_gold_standard.py.
# ---------------------------------------------------------------------------

#: What counts as a protein entity, on either PDBe service.
#:
#: The Solr SEARCH index uses "Protein" / "DNA" / "RNA" / "Sugar". The
#: entry/Graph API uses "polypeptide(L)". Matching only one of the two
#: conventions yields zero protein entities for every structure, with no error
#: raised — which is exactly what happened, twice, to the miss diagnostic.
PROTEIN_MOLECULE_TYPES = ("protein", "polypeptide")

#: Solr's mutual-PPI field is SINGULAR, despite being array-valued.
INTERACTING_PARTNER_FIELD = "interacting_uniprot_id"

#: Solr's ligand-entity field, needed for Step 2's entity-sharing test.
#: Absent from the pre-correction diagnostic's field list, which is why that
#: test could not be performed — see the module docstring.
LIGAND_ENTITY_FIELD = "int_lig_entity"

#: Solr's per-entity weight field, needed for Step 2's protein-weight floor.
#: Also absent from the pre-correction field list.
ENTITY_WEIGHT_FIELD = "entity_weight"


def as_list(value):
    """Normalise a PDBe Solr field, which is usually an array and sometimes not.

    This matters more than it looks: ``str(["Polypeptide(L)"]).lower()`` starts
    with ``"['"``, not ``"polypeptide"``, so treating a list-valued
    ``molecule_type`` as a string made every entry look like it had no protein
    entities at all.
    """
    if value is None:
        return []
    if isinstance(value, (list, tuple, set)):
        return [v for v in value if v is not None]
    return [value]


def is_protein_entity(doc: Mapping) -> bool:
    """True when a Solr or entry-API document describes a protein entity.

    Accepts either service's ``molecule_type`` convention, and accepts it
    whether the field arrives scalar or array-valued.
    """
    return any(
        str(t).lower().startswith(PROTEIN_MOLECULE_TYPES)
        for t in as_list(doc.get("molecule_type"))
    )


def interacting_partners(doc: Mapping) -> set[str]:
    """The UniProt accessions a Solr document reports as interacting partners."""
    return {str(v) for v in as_list(doc.get(INTERACTING_PARTNER_FIELD))}


def entity_weight(doc: Mapping) -> float | None:
    """A protein entity's weight in Da, or None when not determinable.

    Coerced rather than cast: the field can arrive as a string, and
    ``float("Unknown")`` raises while ``"Unknown" or 0`` is the truthy string
    ``"Unknown"`` — assumptions.md §16 Gotcha 18.
    """
    vals = as_list(doc.get(ENTITY_WEIGHT_FIELD))
    if not vals:
        return None
    w = pd.to_numeric(vals[0], errors="coerce")
    return None if pd.isna(w) else float(w)


def shared_ligand_entities(entity_docs: Sequence[Mapping]) -> dict[str, list[str]]:
    """{ligand_entity_id: [protein entity_id, ...]} from Solr entity documents.

    Reproduces Step 2's entity-level sharing test on the diagnostic's own data,
    so `classify_miss` can attribute a miss to it instead of letting it fall
    through to the mutual-PPI test.
    """
    out: dict[str, list[str]] = {}
    for doc in entity_docs:
        if not is_protein_entity(doc):
            continue
        ent = str(doc.get("entity_id"))
        for lig in as_list(doc.get(LIGAND_ENTITY_FIELD)):
            out.setdefault(str(lig), []).append(ent)
    return out


def has_weight_qualifying_pair(
    entity_docs: Sequence[Mapping],
    floor: float = PROTEIN_WEIGHT_FLOOR,
    *,
    anchor_floor: float | None = PROTEIN_ANCHOR_FLOOR,
    partner_floor: float | None = PEPTIDE_PARTNER_FLOOR,
    symmetric: bool = False,
) -> tuple[bool | None, float | None]:
    """Does any ligand-sharing protein pair clear Step 2's weight floor?

    Returns ``(verdict, min_partner_weight)``.  The verdict is ``None`` when no
    weights could be read at all, so a missing field is reported rather than
    silently becoming a rejection.

    The pair arithmetic is `partner_scope.pair_weights_qualify` — the same call
    Step 2 makes — so this cannot diverge from the pipeline.

    ``symmetric=True`` (or passing ``floor`` positionally with
    ``anchor_floor=None``) reproduces v1.1: the floor applied to BOTH partners,
    which is why a 26 kDa presenter with a 433 Da peptide client failed it.
    The default is v1.2's asymmetric floor, under which that pair passes.
    """
    by_entity = {str(d.get("entity_id")): entity_weight(d)
                 for d in entity_docs if is_protein_entity(d)}
    if not any(w is not None for w in by_entity.values()):
        return None, None

    # The floor is evaluated PER PAIR, not against a running `best_min`.
    #
    # v1.1 tracked the largest minimum weight and compared it to the floor at
    # the end. That is only equivalent to a per-pair test when the rule is
    # symmetric. Under `max > 2000 and min > 300` it is not: a 26 kDa + 433 Da
    # pair (min 433) and a 1.5 kDa + 1.4 kDa pair (min 1400) rank in the
    # opposite order to how they qualify — the pair with the LOWER minimum is
    # the one that passes. Keeping the shortcut would have made the diagnostic
    # reject exactly the peptide-client complexes §2.1 exists to admit, while
    # reporting a weight that looks like it should have passed.
    symmetric_floor = floor if (symmetric or anchor_floor is None) else None
    sharing = shared_ligand_entities(entity_docs)
    best_min: float | None = None
    found_pair = False
    any_qualifies = False
    for ents in sharing.values():
        distinct = sorted(set(ents))
        if len(distinct) < 2:
            continue
        for i, a in enumerate(distinct):
            for b in distinct[i + 1:]:
                wa, wb = by_entity.get(a), by_entity.get(b)
                if wa is None or wb is None:
                    continue
                found_pair = True
                if _pscope.pair_weights_qualify(
                        wa, wb,
                        anchor_floor=anchor_floor,
                        partner_floor=partner_floor,
                        symmetric_floor=symmetric_floor):
                    any_qualifies = True
                pair_min = min(wa, wb)
                if best_min is None or pair_min > best_min:
                    best_min = pair_min        # for the detail string only
    if not found_pair:
        return None, None
    return any_qualifies, best_min


#: Solr's per-entity ligand list, "CCD : name", aligned with `int_lig_entity`.
INTERACTING_LIGANDS_FIELD = "interacting_ligands"


def shared_ligand_weights(
    entity_docs: Sequence[Mapping],
    ccd_weights: Mapping[str, float] | None,
    *,
    ligand_floor: float = LIGAND_WEIGHT_FLOOR,
) -> tuple[bool | None, dict[str, float | None]]:
    """Step 2's ligand-weight test, on the ligands shared by two protein entities.

    Returns ``(verdict, {ccd: weight})``. The verdict is True when a ligand entity
    shared by two DISTINCT protein entities weighs more than ``ligand_floor``,
    False when every shared one is at or below it or has no recorded weight
    (Step 2 reads a missing weight as 0 Da), and None when ``ccd_weights`` is None
    or no ligand entity is shared, so the verdict belongs elsewhere.

    The entry-wide weight window (`outside_weight_window`) cannot see this case:
    a 700 Da glue annotated against one protein and a 96 Da sulfate annotated
    against two pass that window, and Step 2 still has no candidate ligand.
    """
    if ccd_weights is None:
        return None, {}
    prots = [d for d in entity_docs if is_protein_entity(d)]
    lig_ccd: dict[str, str] = {}
    for d in prots:
        for name, lig in zip(as_list(d.get(INTERACTING_LIGANDS_FIELD)),
                             as_list(d.get(LIGAND_ENTITY_FIELD))):
            lig_ccd[str(lig)] = str(name).split(" : ")[0].strip()
    shared: dict[str, float | None] = {}
    for lig, ents in shared_ligand_entities(prots).items():
        if len(set(ents)) < 2:
            continue
        ccd = lig_ccd.get(lig, f"entity {lig}")
        w = pd.to_numeric(ccd_weights.get(ccd), errors="coerce")
        shared[ccd] = None if pd.isna(w) else float(w)
    if not shared:
        return None, {}
    heavy = any(w is not None and w > ligand_floor for w in shared.values())
    return heavy, shared


def step2_candidate_ligands(
    entity_docs: Sequence[Mapping],
    ccd_weights: Mapping[str, float] | None = None,
    *,
    anchor_floor: float | None = PROTEIN_ANCHOR_FLOOR,
    partner_floor: float | None = PEPTIDE_PARTNER_FLOOR,
    symmetric_floor: float | None = None,
    require_real_accession: bool = True,
    ligand_floor: float = LIGAND_WEIGHT_FLOOR,
) -> tuple[bool | None, set[str]]:
    """The ligands Step 2 hands to Step 4, and whether the accession test passed.

    Reproduces Step 2's per-pair loop (`_pair_qualifies` in the pipeline): a
    ligand entity shared by two DISTINCT protein entities, heavier than
    ``ligand_floor``, for which at least one pair clears the weight floor and,
    with ``require_real_accession``, has a real UniProt accession on both
    entities (`partner_scope.entity_accession_status == "ok"`).

    Returns ``(accession_ok, ccds)``:

    * ``accession_ok`` — True when some weight-qualifying pair also passes the
      accession test; False when weight-qualifying pairs exist and none does;
      None when no pair clears the weight floor, so the verdict belongs to
      `has_weight_qualifying_pair`, not here.
    * ``ccds`` — the CCD codes of the qualifying ligand entities: the values of
      the pipeline's `valid_shared_ligands`, which are the only ligands Step 4
      tests for a bridging instance.

    ``ccd_weights`` maps CCD → weight (Solr `compound_id` / `compound_weight`).
    When given, a ligand with no recorded weight counts as 0 Da and is skipped,
    as Step 2 does; when None, the ligand-weight test is not applied.
    """
    prots = [d for d in entity_docs if is_protein_entity(d)]
    weights = {str(d.get("entity_id")): entity_weight(d) for d in prots}
    status = {str(d.get("entity_id")):
              _pscope.entity_accession_status(d.get("uniprot_accession"))
              for d in prots}

    lig_ccd: dict[str, str] = {}
    for d in prots:
        for name, lig in zip(as_list(d.get(INTERACTING_LIGANDS_FIELD)),
                             as_list(d.get(LIGAND_ENTITY_FIELD))):
            lig_ccd[str(lig)] = str(name).split(" : ")[0].strip()

    weight_pair_seen = False
    accession_ok = False
    ccds: set[str] = set()
    for lig, ents in shared_ligand_entities(prots).items():
        distinct = sorted(set(ents))
        if len(distinct) < 2:
            continue
        ccd = lig_ccd.get(lig)
        if ccd_weights is not None:
            w = ccd_weights.get(ccd, 0) if ccd else 0
            w = pd.to_numeric(w, errors="coerce")
            if pd.isna(w) or w <= ligand_floor:
                continue
        for i, a in enumerate(distinct):
            for b in distinct[i + 1:]:
                if not _pscope.pair_weights_qualify(
                        weights.get(a), weights.get(b),
                        anchor_floor=anchor_floor,
                        partner_floor=partner_floor,
                        symmetric_floor=symmetric_floor):
                    continue
                weight_pair_seen = True
                if require_real_accession and not (
                        status.get(a) == "ok" and status.get(b) == "ok"):
                    continue
                accession_ok = True
                if ccd:
                    ccds.add(ccd)
    if not weight_pair_seen:
        return None, ccds
    return accession_ok, ccds


def mutual_ppi_pairwise(entity_docs: Sequence[Mapping]) -> bool | None:
    """Step 2's mutual-PPI test, per pair rather than pooled.

    Step 2 requires, for a specific pair (A, B), that B's UniProt ID appears in
    A's partner list AND A's in B's.  The pre-correction diagnostic pooled
    accessions and partners across every entity in the entry and intersected,
    which is a different and looser question.

    Returns ``None`` when no entity carries both an accession and a partner
    list, so "could not tell" is distinguishable from "no".
    """
    prots = [d for d in entity_docs if is_protein_entity(d)]
    accs = {str(d.get("entity_id")): {str(a) for a in as_list(d.get("uniprot_accession"))}
            for d in prots}
    partners = {str(d.get("entity_id")): interacting_partners(d) for d in prots}
    if not any(accs.values()) or not any(partners.values()):
        return None

    sharing = shared_ligand_entities(prots)
    checked = False
    for ents in sharing.values():
        distinct = sorted(set(ents))
        for i, a in enumerate(distinct):
            for b in distinct[i + 1:]:
                if not (accs.get(a) and accs.get(b)):
                    continue
                checked = True
                if (accs[b] & partners.get(a, set())) and \
                   (accs[a] & partners.get(b, set())):
                    return True
    return False if checked else None
