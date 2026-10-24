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
name.  Covered by tests/test_gold_standard.py.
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
    "classify_miss",
    "recall_table",
    "summarise_gold_overlap",
]

# A PDB accession is a digit followed by three alphanumerics.  Extended
# 8-character PDB IDs (pdb_0000xxxx) are also accepted and reduced to their
# 4-character short form, which is what df_final_all carries.
PDB_ID_RE = re.compile(r"^[0-9][a-z0-9]{3}$")
_EXTENDED_RE = re.compile(r"^pdb_0000([0-9][a-z0-9]{3})$")
_SPLIT_RE = re.compile(r"[,/;|+&\s]+")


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

# Ordered most-informative first.  The first four are NOT pipeline failures.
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
    "no_bridging_instance": (
        "two or more proteins and a shared ligand type, but no single "
        "bound-molecule instance contacts two of them — excluded by design, "
        "and exactly the ambiguity instance-level validation exists to resolve"
    ),
    "outside_weight_window": (
        "the bridging ligand falls outside the 150-1700 Da candidate window"
    ),
    "failed_mutual_ppi": (
        "the two protein entities do not mutually annotate each other as "
        "interaction partners, so the Step 2 metadata filter drops it"
    ),
    "outside_structural_prefilter": (
        "does not pass the PDBe structural pre-filter at all (assembly "
        "composition, chain count, or no interacting ligand)"
    ),
    "unexplained": "passed every check we can test offline — inspect by hand",
}


def classify_miss(
    pdb_id: str,
    *,
    in_final: bool,
    in_structural_baseline: bool | None = None,
    diagnosis: Mapping | None = None,
) -> tuple[str, str]:
    """
    Classify one gold-standard structure.

    Parameters
    ----------
    in_final
        Whether the accession is in `df_final_all`.
    in_structural_baseline
        Whether it appears in the cached PDBe structural-baseline hit set from
        `keyword_search_comparison` (BASE_FQ with no keyword).  None when that
        cache is unavailable.
    diagnosis
        Optional per-entry result from the live PDBe diagnostic in the
        notebook, with keys: `exists`, `n_protein_entities`,
        `has_interacting_ligand`, `has_bridging_instance`, `mutual_ppi`,
        `ligand_weights`.

    Returns
    -------
    (class_key, detail)
    """
    if in_final:
        return "recovered", ""

    d = diagnosis or {}

    if d.get("exists") is False:
        return "obsolete_entry", "PDBe returned no entry for this accession"

    n_ent = d.get("n_protein_entities")
    if n_ent is not None and n_ent < 2:
        return ("not_a_ternary_candidate",
                f"{n_ent} protein entit{'y' if n_ent == 1 else 'ies'}")

    if d.get("has_interacting_ligand") is False:
        return "not_a_ternary_candidate", "no interacting ligand reported"

    weights = d.get("ligand_weights")
    if weights:
        in_window = [w for w in weights if w is not None and 150 <= w <= 1700]
        if not in_window:
            lo = min(w for w in weights if w is not None) if any(
                w is not None for w in weights) else None
            hi = max(w for w in weights if w is not None) if any(
                w is not None for w in weights) else None
            return ("outside_weight_window",
                    f"ligand weights {lo}-{hi} Da all outside 150-1700")

    if d.get("has_bridging_instance") is False:
        return ("no_bridging_instance",
                "no boundMoleculeId contacts two distinct protein entities")

    if d.get("mutual_ppi") is False:
        return "failed_mutual_ppi", "entities do not mutually annotate"

    if in_structural_baseline is False:
        return ("outside_structural_prefilter",
                "absent from the keyword-free BASE_FQ baseline")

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
# These two helpers live here, rather than in the notebook that uses them,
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
