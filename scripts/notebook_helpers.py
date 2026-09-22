"""Pure-logic helpers extracted from notebook cells.

These functions contain the filtering and validation logic of the
ProxiPDB pipeline but are defined inside notebook cells and therefore
not importable.  They have been extracted here with identical behaviour
so that (a) notebooks continue to work unchanged and (b) the logic is
testable via plain pytest.

The notebook cells that originally defined these functions still run;
Python resolves names at runtime, so the originals shadow these imports
only if explicitly imported.  The notebook code is unchanged — this
module is additive.
"""
from __future__ import annotations

import pandas as pd

# --- Filter thresholds (from notebook cell 108) ---
lig_freq_threshold_60 = 60
mglue_range = (200, 700)
protac_range = (700, 1700)
mhook_range = (200, 1700)

# Interaction types that mark a strong / specific single-residue contact.
PI_ITYPES = frozenset({"aromatic", "FT", "ET", "OT", "CARBONPI", "DONORPI", "AMIDERING"})
HBOND_ITYPES = frozenset({"hbond", "weak_hbond"})
MIN_STRONG_HBONDS = 2


def filter_min_residues(df: pd.DataFrame, df_min2res: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Split df into (>=2 residue contacts per entity) and (1 residue contact
    on at least one entity), using the precomputed df_min2res membership."""
    df_with_min = df[df["pdb_id"].isin(df_min2res["pdb_id"])]
    df_low_res  = df[~df["pdb_id"].isin(df_min2res["pdb_id"])]
    return df_with_min, df_low_res


def filter_by_ligand_frequency(df: pd.DataFrame, threshold: float) -> pd.DataFrame:
    """Keep rows where at least one ligand has PDB frequency <= threshold."""
    return df[df["frequency_in_pdb"].apply(
        lambda freq_dict: any(
            (freq is not None and freq <= threshold) for freq in freq_dict.values()
        )
    )]


def row_has_ligand_in_weight_range(row: pd.Series, lower_bound: float, upper_bound: float) -> bool:
    """True if the row contains any ligand with weight in [lower, upper]."""
    for ligand_id, freq in row["frequency_in_pdb"].items():
        weight = row["valid_ligand_id_to_weight"].get(ligand_id)
        if weight is not None and lower_bound <= weight <= upper_bound:
            return True
    return False


def filter_by_weight(df: pd.DataFrame, weight_range: tuple[float, float]) -> pd.DataFrame:
    """Keep rows with any ligand in the given molecular-weight range."""
    return df[df.apply(
        lambda row: row_has_ligand_in_weight_range(row, *weight_range), axis=1
    )]


def filter_by_uniprot_set(df: pd.DataFrame, uniprot_set: set) -> pd.DataFrame:
    """Keep rows where at least one UniProt is in uniprot_set."""
    return df[df["primary_uniprot_accessions_valid_int_only_list"].apply(
        lambda uniprots: bool(set(uniprots) & uniprot_set)
    )]


def is_higher_order_row(row: pd.Series) -> bool:
    """True if any bridging molecule is a higher-order (4-body+) interaction."""
    itypes = row.get("interaction_type", {}) or {}
    return any(str(t).startswith("higher_order_") for t in itypes.values())


def filter_higher_order(df: pd.DataFrame) -> pd.DataFrame:
    """Subset of rows containing at least one higher-order bridging molecule."""
    return df[df.apply(is_higher_order_row, axis=1)]


def row_has_strong_single_residue_interaction(row: pd.Series) -> bool:
    """True if any contacted entity engages the ligand through a pi-type
    interaction or at least MIN_STRONG_HBONDS hydrogen bonds."""
    profile = row.get("bm_interaction_profile") or {}
    for bm_data in profile.values():
        for ent_counts in (bm_data.get("by_entity") or {}).values():
            if any(ent_counts.get(t, 0) > 0 for t in PI_ITYPES):
                return True
            if sum(ent_counts.get(t, 0) for t in HBOND_ITYPES) >= MIN_STRONG_HBONDS:
                return True
    return False


def covalent_bm_ids(profile: dict) -> list:
    """Return the bm_ids in one bm_interaction_profile whose ligand forms a
    covalent bond to a contacted protein entity."""
    hits = []
    for bm_id, bm_data in (profile or {}).items():
        for ent_counts in (bm_data.get("by_entity") or {}).values():
            if ent_counts.get("covalent", 0) > 0:
                hits.append(bm_id)
                break
    return hits


def row_has_covalent_bond(row: pd.Series) -> bool:
    """True if any bound molecule in the row makes a covalent protein-ligand bond."""
    return bool(covalent_bm_ids(row.get("bm_interaction_profile") or {}))
