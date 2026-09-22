"""Tests for pure-logic helpers extracted from notebook cells.

These functions are the validation and filtering logic of the ProxiPDB
pipeline.  They are tested here so that real logic bugs are caught
without running the full notebook (which requires network calls).
"""
import pandas as pd
import pytest
from scripts.notebook_helpers import (
    filter_min_residues,
    filter_by_ligand_frequency,
    row_has_ligand_in_weight_range,
    filter_by_weight,
    filter_by_uniprot_set,
    is_higher_order_row,
    filter_higher_order,
    row_has_strong_single_residue_interaction,
    covalent_bm_ids,
    row_has_covalent_bond,
    mglue_range,
    protac_range,
    mhook_range,
    lig_freq_threshold_60,
    PI_ITYPES,
    HBOND_ITYPES,
)


# ── filter_by_weight ───────────────────────────────────────────────────

def make_row(pdb_id, ligands_weights, interaction_type=None, bm_profile=None, uniprots=None):
    """Helper to build a minimal DataFrame row."""
    return pd.Series({
        "pdb_id": pdb_id,
        "frequency_in_pdb": ligands_weights,
        "valid_ligand_id_to_weight": {lid: w for lid, w in ligands_weights.items()},
        "interaction_type": interaction_type or {},
        "bm_interaction_profile": bm_profile or {},
        "primary_uniprot_accessions_valid_int_only_list": uniprots or [],
    })


def make_df(rows):
    """Build a DataFrame from a list of row dicts."""
    return pd.DataFrame(rows, columns=[
        "pdb_id", "frequency_in_pdb", "valid_ligand_id_to_weight",
        "interaction_type", "bm_interaction_profile",
        "primary_uniprot_accessions_valid_int_only_list",
    ])


class TestFilterByWeight:
    def test_keeps_in_range(self):
        df = make_df([
            make_row("8vl9", {"ccd1": 350.0}),
            make_row("9efv", {"ccd2": 900.0}),
        ])
        result = filter_by_weight(df, mglue_range)
        assert len(result) == 1
        assert result.iloc[0]["pdb_id"] == "8vl9"

    def test_filters_outside_range(self):
        df = make_df([
            make_row("8vl9", {"ccd1": 100.0}),   # below mglue min
            make_row("9efv", {"ccd2": 2000.0}),  # above mglue max
        ])
        result = filter_by_weight(df, mglue_range)
        assert len(result) == 0

    def test_protac_range(self):
        df = make_df([
            make_row("8vl9", {"ccd1": 350.0}),
            make_row("9efv", {"ccd2": 1000.0}),
        ])
        result = filter_by_weight(df, protac_range)
        assert len(result) == 1
        assert result.iloc[0]["pdb_id"] == "9efv"

    def test_boundary_lower(self):
        df = make_df([make_row("8vl9", {"ccd1": 200.0})])
        result = filter_by_weight(df, mglue_range)
        assert len(result) == 1  # inclusive boundary

    def test_boundary_upper(self):
        df = make_df([make_row("8vl9", {"ccd1": 700.0})])
        result = filter_by_weight(df, mglue_range)
        assert len(result) == 1  # inclusive boundary

    def test_empty_dataframe(self):
        df = make_df([])
        result = filter_by_weight(df, mglue_range)
        assert len(result) == 0

    def test_no_ligands(self):
        df = make_df([make_row("8vl9", {})])
        result = filter_by_weight(df, mglue_range)
        assert len(result) == 0


# ── row_has_ligand_in_weight_range ─────────────────────────────────────

class TestRowHasLigandInWeightRange:
    def test_true_when_in_range(self):
        row = make_row("8vl9", {"ccd1": 350.0})
        assert row_has_ligand_in_weight_range(row, 200, 700) is True

    def test_false_when_outside_range(self):
        row = make_row("8vl9", {"ccd1": 100.0})
        assert row_has_ligand_in_weight_range(row, 200, 700) is False

    def test_false_when_no_ligands(self):
        row = make_row("8vl9", {})
        assert row_has_ligand_in_weight_range(row, 200, 700) is False

    def test_ignores_missing_weight(self):
        row = make_row("8vl9", {"ccd1": 100.0, "ccd2": 500.0})
        # ccd2 not in valid_ligand_id_to_weight → treated as weight None → skipped
        result = row_has_ligand_in_weight_range(row, 600, 800)
        assert result is False


# ── filter_by_ligand_frequency ─────────────────────────────────────────

class TestFilterByLigandFrequency:
    def test_keeps_below_threshold(self):
        df = make_df([
            make_row("8vl9", {"ccd1": 50}),
            make_row("9efv", {"ccd2": 500}),
        ])
        result = filter_by_ligand_frequency(df, lig_freq_threshold_60)
        assert len(result) == 1
        assert result.iloc[0]["pdb_id"] == "8vl9"

    def test_filters_above_threshold(self):
        df = make_df([make_row("8vl9", {"ccd1": 100})])
        result = filter_by_ligand_frequency(df, lig_freq_threshold_60)
        assert len(result) == 0

    def test_empty_dataframe(self):
        df = make_df([])
        result = filter_by_ligand_frequency(df, 100)
        assert len(result) == 0


# ── filter_by_uniprot_set ──────────────────────────────────────────────

class TestFilterByUniprotSet:
    def test_keeps_matching_rows(self):
        df = make_df([
            make_row("8vl9", {}, uniprots=["P12345", "Q67890"]),
            make_row("9efv", {}, uniprots=["P99999"]),
        ])
        result = filter_by_uniprot_set(df, {"P12345"})
        assert len(result) == 1
        assert result.iloc[0]["pdb_id"] == "8vl9"

    def test_filters_non_matching(self):
        df = make_df([make_row("8vl9", {}, uniprots=["P99999"])])
        result = filter_by_uniprot_set(df, {"P12345"})
        assert len(result) == 0

    def test_empty_uniprot_set_matches_nothing(self):
        df = make_df([make_row("8vl9", {}, uniprots=["P12345"])])
        result = filter_by_uniprot_set(df, set())
        assert len(result) == 0


# ── filter_min_residues ────────────────────────────────────────────────

class TestFilterMinResidues:
    def test_splits_correctly(self):
        df = make_df([
            make_row("8vl9", {}),
            make_row("9efv", {}),
        ])
        df_min2res = make_df([{"pdb_id": "8vl9"}])
        with_min, low = filter_min_residues(df, df_min2res)
        assert len(with_min) == 1
        assert with_min.iloc[0]["pdb_id"] == "8vl9"
        assert len(low) == 1
        assert low.iloc[0]["pdb_id"] == "9efv"

    def test_empty_min2res(self):
        df = make_df([make_row("8vl9", {})])
        df_min2res = make_df([])
        with_min, low = filter_min_residues(df, df_min2res)
        assert len(with_min) == 0
        assert len(low) == 1


# ── is_higher_order_row / filter_higher_order ──────────────────────────

class TestIsHigherOrderRow:
    def test_true_for_higher_order(self):
        row = make_row("8vl9", {}, interaction_type={"bm1": "higher_order_4body"})
        assert is_higher_order_row(row) is True

    def test_false_for_ternary(self):
        row = make_row("8vl9", {}, interaction_type={"bm1": "ternary_3body"})
        assert is_higher_order_row(row) is False

    def test_false_for_empty(self):
        row = make_row("8vl9", {})
        assert is_higher_order_row(row) is False

    def test_true_with_higher_order_5body(self):
        row = make_row("8vl9", {}, interaction_type={"bm1": "higher_order_5body"})
        assert is_higher_order_row(row) is True


class TestFilterHigherOrder:
    def test_keeps_only_higher_order_rows(self):
        df = make_df([
            make_row("8vl9", {}, interaction_type={"bm1": "higher_order_4body"}),
            make_row("9efv", {}, interaction_type={"bm1": "ternary_3body"}),
        ])
        result = filter_higher_order(df)
        assert len(result) == 1
        assert result.iloc[0]["pdb_id"] == "8vl9"


# ── row_has_strong_single_residue_interaction ──────────────────────────

class TestRowHasStrongSingleResidueInteraction:
    def test_true_with_pi_interaction(self):
        profile = {
            "bm1": {"by_entity": {"5": {"aromatic": 1}}}
        }
        row = make_row("8vl9", {}, bm_profile=profile)
        assert row_has_strong_single_residue_interaction(row) is True

    def test_true_with_multiple_hbonds(self):
        profile = {
            "bm1": {"by_entity": {"5": {"hbond": 2}}}
        }
        row = make_row("8vl9", {}, bm_profile=profile)
        assert row_has_strong_single_residue_interaction(row) is True

    def test_false_with_weak_hbonds(self):
        profile = {
            "bm1": {"by_entity": {"5": {"weak_hbond": 1}}}
        }
        row = make_row("8vl9", {}, bm_profile=profile)
        assert row_has_strong_single_residue_interaction(row) is False

    def test_false_when_no_interactions(self):
        profile = {
            "bm1": {"by_entity": {"5": {"hydrophobic": 3}}}
        }
        row = make_row("8vl9", {}, bm_profile=profile)
        assert row_has_strong_single_residue_interaction(row) is False

    def test_false_with_empty_profile(self):
        row = make_row("8vl9", {}, bm_profile={})
        assert row_has_strong_single_residue_interaction(row) is False


# ── covalent_bm_ids ────────────────────────────────────────────────────

class TestCovalentBmIds:
    def test_returns_covalent_bm_ids(self):
        profile = {
            "bm1": {"by_entity": {"5": {"covalent": 1}}},
            "bm2": {"by_entity": {"6": {"hydrophobic": 2}}},
        }
        assert covalent_bm_ids(profile) == ["bm1"]

    def test_returns_empty_for_no_covalent(self):
        profile = {
            "bm1": {"by_entity": {"5": {"hbond": 2}}}
        }
        assert covalent_bm_ids(profile) == []

    def test_returns_empty_for_none(self):
        assert covalent_bm_ids(None) == []

    def test_returns_empty_for_empty_dict(self):
        assert covalent_bm_ids({}) == []

    def test_multiple_covalent_bms(self):
        profile = {
            "bm1": {"by_entity": {"5": {"covalent": 1}}},
            "bm2": {"by_entity": {"6": {"covalent": 2, "hbond": 1}}},
        }
        result = covalent_bm_ids(profile)
        assert sorted(result) == ["bm1", "bm2"]


# ── row_has_covalent_bond ──────────────────────────────────────────────

class TestRowHasCovalentBond:
    def test_true_with_covalent_bond(self):
        row = pd.Series({
            "bm_interaction_profile": {
                "bm1": {"by_entity": {"5": {"covalent": 1}}}
            }
        })
        assert row_has_covalent_bond(row) is True

    def test_false_without_covalent_bond(self):
        row = pd.Series({
            "bm_interaction_profile": {
                "bm1": {"by_entity": {"5": {"hbond": 2}}}
            }
        })
        assert row_has_covalent_bond(row) is False

    def test_false_with_empty_profile(self):
        row = pd.Series({"bm_interaction_profile": {}})
        assert row_has_covalent_bond(row) is False

    def test_false_with_none_profile(self):
        row = pd.Series({"bm_interaction_profile": None})
        assert row_has_covalent_bond(row) is False
