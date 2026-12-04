"""Which validated entries are bridged by chemistry registered in a pharmacology database.

A ligand-side complement to the UPS reference set: the UPS set selects entries by what
their *proteins* are annotated as, this module selects them by whether their *bridging
compound* is known outside the PDB as a drug, a clinical candidate, a patented compound
or a chemical probe.

The link alone is not evidence of design. PDBe's cross-links come from UniChem, and the
registries hold the PDB's commonest chemistry too: NAG, ATP, NAD, FAD, citrate, MES,
HEPES, triethylene glycol and cholesterol all carry DrugBank, ClinicalTrials or
SureChEMBL links. An entry therefore counts only when a bridging compound is **both** in
the designed-chemistry scope of pipeline Step 5.6d **and** linked to a registry of the
chosen tier.

Tiers (an entry in ``drug`` is also in ``registry``):

    drug      DrugBank, ClinicalTrials, DrugCentral
    registry  the drug tier + SureChEMBL (patents), Probes And Drugs (probes),
              ChEMBL (bioactivity from the medicinal-chemistry literature)

PubChem is deliberately not a tier: most bridging compounds carry a PubChem link, so it
records that a compound exists, not that anyone pursued it.
"""

from __future__ import annotations

import json
from collections import Counter
from typing import Callable, Iterable, Mapping

import pandas as pd

DRUG_RESOURCES: tuple[str, ...] = ("DrugBank", "ClinicalTrials", "DrugCentral")
PATENT_PROBE_RESOURCES: tuple[str, ...] = ("SureChEMBL", "Probes And Drugs")
BIOACTIVITY_RESOURCES: tuple[str, ...] = ("ChEMBL",)

#: Tier name -> resources that admit a compound to it, ordered from strict to broad.
REGISTRY_TIERS: dict[str, tuple[str, ...]] = {
    "drug": DRUG_RESOURCES,
    "registry": DRUG_RESOURCES + PATENT_PROBE_RESOURCES + BIOACTIVITY_RESOURCES,
}


def parse_cross_links(value) -> frozenset[str]:
    """Resource names in one ``compound_summary.cross_links`` value.

    The pipeline serialises the field as a JSON string (``[{"resource": ...,
    "resource_id": ...}, ...]``); a list of such dicts is accepted too. Anything
    unreadable, empty or missing gives the empty set.
    """
    if isinstance(value, str):
        try:
            value = json.loads(value)
        except ValueError:
            return frozenset()
    if not isinstance(value, (list, tuple)):
        return frozenset()
    return frozenset(
        str(link["resource"]) for link in value
        if isinstance(link, Mapping) and link.get("resource")
    )


def resources_by_ccd(df_compound_summary: pd.DataFrame,
                     column: str = "cross_links") -> dict[str, frozenset[str]]:
    """``{ccd: frozenset(resource names)}`` for every compound in the table."""
    return {str(ccd): parse_cross_links(v)
            for ccd, v in df_compound_summary[column].items()}


def _bridging_ccds(value) -> tuple[str, ...]:
    """CCD codes of one ``valid_shared_ligands`` cell (ligand entity -> CCD)."""
    if isinstance(value, Mapping):
        return tuple(sorted({str(v) for v in value.values() if v}))
    return ()


def _year(value):
    y = pd.to_numeric(value, errors="coerce")
    return None if pd.isna(y) else int(y)


def entry_registry_flags(
    df_all: pd.DataFrame,
    resources: Mapping[str, frozenset[str]],
    is_designed: Callable[[str], bool],
    tiers: Mapping[str, Iterable[str]] = REGISTRY_TIERS,
    ligand_col: str = "valid_shared_ligands",
) -> pd.DataFrame:
    """One row per entry: its bridging compounds, and which tier each entry reaches.

    Columns: ``pdb_id``, ``deposition_year`` (int or None), ``bridging_ccds``,
    ``designed_ccds`` (the in-scope ones), ``designed`` (any in scope), and for each
    tier ``<tier>`` (bool) and ``<tier>_ccds`` (in-scope compounds linked to it).
    """
    tiers = {k: frozenset(v) for k, v in tiers.items()}
    rows = []
    for pdb_id, year, lig in zip(df_all["pdb_id"], df_all["deposition_year"],
                                 df_all[ligand_col]):
        ccds = _bridging_ccds(lig)
        designed = tuple(c for c in ccds if is_designed(c))
        row = {"pdb_id": pdb_id, "deposition_year": _year(year),
               "bridging_ccds": ccds, "designed_ccds": designed,
               "designed": bool(designed)}
        for tier, wanted in tiers.items():
            hit = tuple(c for c in designed if resources.get(c, frozenset()) & wanted)
            row[f"{tier}_ccds"] = hit
            row[tier] = bool(hit)
        rows.append(row)
    return pd.DataFrame(rows)


def yearly_counts(flags: pd.DataFrame,
                  tiers: Iterable[str] = tuple(REGISTRY_TIERS)) -> pd.DataFrame:
    """Entries per deposition year: all, designed scope, each tier, and each tier's
    share of the designed-scope entries. Entries without a year are left out."""
    tiers = list(tiers)
    f = flags.dropna(subset=["deposition_year"])
    out = (f.groupby("deposition_year")
            .agg(n_all=("pdb_id", "nunique"),
                 n_designed=("designed", "sum"),
                 **{f"n_{t}": (t, "sum") for t in tiers})
            .astype(int)
            .sort_index())
    for t in tiers:
        out[f"share_{t}"] = (out[f"n_{t}"] / out["n_designed"]).where(out["n_designed"] > 0)
    out.index = out.index.astype(int)
    out.index.name = "deposition_year"
    return out


def compounds_driving(flags: pd.DataFrame, tier: str,
                      resources: Mapping[str, frozenset[str]] | None = None,
                      names: Mapping[str, str] | None = None) -> pd.DataFrame:
    """In-scope compounds that put entries into ``tier``, by the number of entries.

    An entry with several qualifying compounds counts once for each of them, so the
    column does not sum to the tier's entry count.
    """
    counts = Counter(c for ccds in flags[f"{tier}_ccds"] for c in ccds)
    df = pd.DataFrame(counts.most_common(), columns=["ccd", "n_entries"])
    if names is not None:
        df["compound_name"] = df["ccd"].map(lambda c: names.get(c, ""))
    if resources is not None:
        wanted = set(REGISTRY_TIERS["registry"])
        df["resources"] = df["ccd"].map(
            lambda c: ", ".join(sorted(resources.get(c, frozenset()) & wanted)))
    return df


def link_rate_by_tier(resources: Mapping[str, frozenset[str]], ccds: Iterable[str],
                      tiers: Mapping[str, Iterable[str]] = REGISTRY_TIERS,
                      extra: Iterable[str] = ("PubChem", "ChEMBL", "SureChEMBL")) -> pd.Series:
    """Fraction of ``ccds`` linked to each tier and to each ``extra`` single resource."""
    ccds = list(ccds)
    if not ccds:
        return pd.Series(dtype=float)
    out = {}
    for tier, wanted in tiers.items():
        wanted = frozenset(wanted)
        out[tier] = sum(bool(resources.get(c, frozenset()) & wanted) for c in ccds) / len(ccds)
    for res in extra:
        out[res] = sum(res in resources.get(c, frozenset()) for c in ccds) / len(ccds)
    return pd.Series(out)


# ---------------------------------------------------------------------------
# Pipeline labels (Step 5.6d): one tier per compound, one per entry
# ---------------------------------------------------------------------------
# ``registry_tier`` is the STRICTEST tier reached: "drug", else "registry", else None.
# So the value "registry" means "registry tier but not drug tier"; an entry is in the
# registry tier when its value is either "drug" or "registry".

def compound_tier(resources: frozenset[str], in_scope: bool,
                  tiers: Mapping[str, Iterable[str]] = REGISTRY_TIERS) -> str | None:
    """The strictest tier one compound reaches, or None. Out-of-scope compounds get None
    whatever they are linked to: the link alone never admits a compound."""
    if not in_scope:
        return None
    for tier, wanted in tiers.items():            # insertion order: strict -> broad
        if resources & frozenset(wanted):
            return tier
    return None


def compound_tiers(ccds: Iterable[str], resources: Mapping[str, frozenset[str]],
                   is_designed: Callable[[str], bool],
                   tiers: Mapping[str, Iterable[str]] = REGISTRY_TIERS) -> dict[str, str | None]:
    """``{ccd: strictest tier or None}`` for every compound in ``ccds``."""
    return {str(c): compound_tier(resources.get(str(c), frozenset()), bool(is_designed(str(c))),
                                  tiers)
            for c in ccds}


def _strictest(found: Iterable[str], tiers: Mapping[str, Iterable[str]]) -> str | None:
    found = set(found)
    for tier in tiers:
        if tier in found:
            return tier
    return None


def annotate_registry_tier(df: pd.DataFrame, tier_of_ccd: Mapping[str, str | None], *,
                           ccd_column: str = "valid_ligand_entity_to_id",
                           tiers: Mapping[str, Iterable[str]] = REGISTRY_TIERS,
                           copy: bool = True) -> pd.DataFrame:
    """Add ``registry_tier`` (strictest tier among the entry's bridging compounds, or None)
    and ``registry_ccds`` (the entry's bridging compounds that reach a tier, sorted) to an
    entry frame. Purely additive; re-running overwrites the two columns."""
    out = df.copy() if copy else df
    hits = out[ccd_column].map(
        lambda m: tuple(c for c in _bridging_ccds(m) if tier_of_ccd.get(c)))
    # Built as an object Series by hand: Series.map turns None into NaN, and the label
    # should read None for "no tier" in the pickle (``.isna()`` is true for both).
    out["registry_tier"] = pd.Series(
        [_strictest((tier_of_ccd[c] for c in cc), tiers) for cc in hits],
        index=out.index, dtype=object)
    out["registry_ccds"] = hits
    return out


def tier_entry_counts(df: pd.DataFrame,
                      tiers: Mapping[str, Iterable[str]] = REGISTRY_TIERS) -> dict[str, int]:
    """Entries per tier, each tier counted INCLUSIVELY (an entry in a strict tier is also in
    every broader one), plus "none". Read from an annotated frame's ``registry_tier``."""
    col = df["registry_tier"]
    names = list(tiers)
    out = {}
    for i, tier in enumerate(names):
        out[tier] = int(col.isin(names[: i + 1]).sum())
    out["none"] = int(col.isna().sum())
    return out


def flags_from_registry_columns(df: pd.DataFrame, tier_of_ccd: Mapping[str, str | None],
                                is_designed: Callable[[str], bool], *,
                                ccd_column: str = "valid_ligand_entity_to_id",
                                tiers: Mapping[str, Iterable[str]] = REGISTRY_TIERS
                                ) -> pd.DataFrame:
    """The frame ``entry_registry_flags`` returns, built from the pipeline's
    ``registry_tier`` / ``registry_ccds`` columns instead of from the cross-links, so an
    analysis uses the tiers exactly as the build assigned them."""
    names = list(tiers)
    rows = []
    for pdb_id, year, lig, tier, rccds in zip(df["pdb_id"], df["deposition_year"],
                                              df[ccd_column], df["registry_tier"],
                                              df["registry_ccds"]):
        ccds = _bridging_ccds(lig)
        designed = tuple(c for c in ccds if is_designed(c))
        rccds = tuple(rccds) if isinstance(rccds, (tuple, list)) else ()
        row = {"pdb_id": pdb_id, "deposition_year": _year(year), "bridging_ccds": ccds,
               "designed_ccds": designed, "designed": bool(designed)}
        for i, name in enumerate(names):
            ok = set(names[: i + 1])              # this tier and the stricter ones
            hit = tuple(c for c in rccds if tier_of_ccd.get(c) in ok)
            row[f"{name}_ccds"] = hit
            row[name] = bool(hit)
        rows.append(row)
    return pd.DataFrame(rows)
