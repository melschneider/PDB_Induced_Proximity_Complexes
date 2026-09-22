"""Tests for pure logic in scripts/pdbe_pisa_data_retrieval.py."""
import pandas as pd
import pytest
from scripts.pdbe_pisa_data_retrieval import (
    _norm_chain,
    parse_entity_to_chains,
    _interface_sides,
    _interface_metrics,
    _seq_ids_from_molecules,
    _seq_ids_from_bonds,
    _build_chain_maps,
    _empty_summary,
    _classify_interface,
    roles_from_p1_p2,
    roles_from_ubi_split,
    roles_from_ubi_with_p1p2_fallback,
    _summarise_structure,
)
from scripts.pdbe_pisa_data_retrieval import (
    ROLE_ANCHOR, ROLE_RECRUITED,
    IFACE_INDUCED, IFACE_HOMOMERIC, IFACE_OTHER,
    STATUS_OK, STATUS_NO_INTERFACE, STATUS_NOT_FOUND, STATUS_ERROR, STATUS_PENDING,
)


# ── _norm_chain ────────────────────────────────────────────────────────

class TestNormChain:
    def test_strips_suffix(self):
        assert _norm_chain("A-2") == "A"

    def test_returns_empty_for_none(self):
        assert _norm_chain(None) == ""

    def test_returns_empty_for_empty_string(self):
        assert _norm_chain("") == ""

    def test_preserves_case(self):
        assert _norm_chain("BA") == "BA"

    def test_passes_through_simple_id(self):
        assert _norm_chain("C") == "C"


# ── parse_entity_to_chains ─────────────────────────────────────────────

class TestParseEntityToChains:
    def test_single_chain_string(self):
        result = parse_entity_to_chains({"5": "A"})
        assert result == {"5": ["A"]}

    def test_list_of_chains(self):
        result = parse_entity_to_chains({"5": ["A", "B"]})
        assert result == {"5": ["A", "B"]}

    def test_none_chains_skipped(self):
        result = parse_entity_to_chains({"5": None, "6": "B"})
        assert result == {"6": ["B"]}

    def test_returns_empty_for_non_dict(self):
        assert parse_entity_to_chains("not a dict") == {}
        assert parse_entity_to_chains(None) == {}
        assert parse_entity_to_chains([]) == {}

    def test_entity_ids_are_strings(self):
        result = parse_entity_to_chains({5: ["A"], 6: ["B"]})
        assert list(result.keys()) == ["5", "6"]

    def test_filters_empty_chain_strings(self):
        result = parse_entity_to_chains({"5": ["A", ""]})
        assert result == {"5": ["A"]}


# ── _interface_sides ───────────────────────────────────────────────────

class TestInterfaceSides:
    def test_reads_other_bonds(self):
        iface = {
            "other_bonds": {
                "atom_site_1_orig_label_asym_ids": ["A", "B"],
                "atom_site_2_orig_label_asym_ids": ["C"],
            }
        }
        s1, s2 = _interface_sides(iface)
        assert s1 == frozenset({"A", "B"})
        assert s2 == frozenset({"C"})

    def test_returns_empty_for_no_bond_data(self):
        s1, s2 = _interface_sides({})
        assert s1 == frozenset() and s2 == frozenset()

    def test_reads_fallback_bond_keys(self):
        iface = {
            "hydrogen_bonds": {
                "atom_site_1_orig_label_asym_ids": ["D"],
                "atom_site_2_orig_label_asym_ids": ["E"],
            }
        }
        s1, s2 = _interface_sides(iface)
        assert s1 == frozenset({"D"}) and s2 == frozenset({"E"})

    def test_strips_suffixes(self):
        iface = {
            "other_bonds": {
                "atom_site_1_orig_label_asym_ids": ["A-2"],
                "atom_site_2_orig_label_asym_ids": ["B"],
            }
        }
        s1, s2 = _interface_sides(iface)
        assert s1 == frozenset({"A"})


# ── _classify_interface ────────────────────────────────────────────────

class TestClassifyInterface:
    def test_induced_proximity_with_roles(self):
        chain_to_role = {"A": ROLE_ANCHOR, "B": ROLE_RECRUITED}
        assert _classify_interface(
            frozenset({"A"}), frozenset({"B"}), {}, chain_to_role
        ) == IFACE_INDUCED

    def test_homomeric_same_role(self):
        chain_to_role = {"A": ROLE_ANCHOR, "B": ROLE_ANCHOR}
        assert _classify_interface(
            frozenset({"A"}), frozenset({"B"}), {}, chain_to_role
        ) == IFACE_HOMOMERIC

    def test_other_when_mixed_unmapped(self):
        chain_to_role = {"A": ROLE_ANCHOR}
        assert _classify_interface(
            frozenset({"A"}), frozenset({"B"}), {}, chain_to_role
        ) == IFACE_OTHER

    def test_entity_fallback_induced(self):
        chain_to_entity = {"A": "ent1", "B": "ent2"}
        assert _classify_interface(
            frozenset({"A"}), frozenset({"B"}), chain_to_entity, {}
        ) == IFACE_INDUCED

    def test_entity_fallback_homomeric(self):
        chain_to_entity = {"A": "ent1", "B": "ent1"}
        assert _classify_interface(
            frozenset({"A"}), frozenset({"B"}), chain_to_entity, {}
        ) == IFACE_HOMOMERIC


# ── _build_chain_maps ──────────────────────────────────────────────────

class TestBuildChainMaps:
    def test_maps_chains_to_entities(self):
        e2c = {"5": ["A", "B"], "6": ["C"]}
        chain_to_entity, chain_to_role = _build_chain_maps(e2c, None)
        assert chain_to_entity == {"A": "5", "B": "5", "C": "6"}
        assert chain_to_role == {}

    def test_maps_roles_when_provided(self):
        e2c = {"5": ["A"], "6": ["B"]}
        e2r = {"5": ROLE_ANCHOR, "6": ROLE_RECRUITED}
        chain_to_entity, chain_to_role = _build_chain_maps(e2c, e2r)
        assert chain_to_role == {"A": ROLE_ANCHOR, "B": ROLE_RECRUITED}


# ── roles_from_p1_p2 ───────────────────────────────────────────────────

class TestRolesFromP1P2:
    def test_assigns_anchor_and_recruited(self):
        row = pd.Series({
            "anchored_proteins_P1": {"1": {"protein_entity": "5"}},
            "recruited_proteins_P2": {"2": {"protein_entity": "7"}},
        })
        roles = roles_from_p1_p2(row)
        assert roles["5"] == ROLE_ANCHOR
        assert roles["7"] == ROLE_RECRUITED

    def test_empty_when_no_data(self):
        row = pd.Series({"anchored_proteins_P1": {}, "recruited_proteins_P2": {}})
        assert roles_from_p1_p2(row) == {}

    def test_entity_ids_are_strings(self):
        row = pd.Series({
            "anchored_proteins_P1": {"1": {"protein_entity": 5}},
        })
        roles = roles_from_p1_p2(row)
        assert roles["5"] == ROLE_ANCHOR


# ── roles_from_ubi_split ───────────────────────────────────────────────

class TestRolesFromUbiSplit:
    def test_assigns_roles_by_ubi_membership(self):
        row = pd.Series({
            "ubi_uniprots": {"5": True},
            "other_uniprots": {"7": True},
        })
        roles = roles_from_ubi_split(row)
        assert roles["5"] == ROLE_ANCHOR
        assert roles["7"] == ROLE_RECRUITED


# ── roles_from_ubi_with_p1p2_fallback ──────────────────────────────────

class TestRolesFromUbiWithFallback:
    def test_uses_ubi_when_both_populated(self):
        row = pd.Series({
            "ubi_uniprots": {"5": True},
            "other_uniprots": {"7": True},
            "anchored_proteins_P1": {"1": {"protein_entity": "99"}},
        })
        roles = roles_from_ubi_with_p1p2_fallback(row)
        assert roles["5"] == ROLE_ANCHOR
        assert roles["7"] == ROLE_RECRUITED
        assert "99" not in roles  # fallback not used

    def test_falls_back_to_p1_p2(self):
        row = pd.Series({
            "ubi_uniprots": {},
            "other_uniprots": {},
            "anchored_proteins_P1": {"1": {"protein_entity": "5"}},
            "recruited_proteins_P2": {"2": {"protein_entity": "7"}},
        })
        roles = roles_from_ubi_with_p1p2_fallback(row)
        assert roles["5"] == ROLE_ANCHOR
        assert roles["7"] == ROLE_RECRUITED


# ── _interface_metrics ─────────────────────────────────────────────────

class TestInterfaceMetrics:
    def test_extracts_numeric_values(self):
        iface = {"interface_id": "1", "interface_area": 500.5, "number_hydrogen_bonds": 3}
        m = _interface_metrics(iface)
        assert m["area"] == 500.5
        assert m["n_hbonds"] == 3
        assert m["interface_id"] == "1"

    def test_returns_none_for_missing(self):
        iface = {"interface_id": "1"}
        m = _interface_metrics(iface)
        assert m["area"] is None
        assert m["n_residues"] == 0

    def test_returns_zero_for_non_numeric(self):
        iface = {"number_interface_residues": "not-a-number"}
        m = _interface_metrics(iface)
        assert m["n_residues"] == 0


# ── _seq_ids_from_molecules ────────────────────────────────────────────

class TestSeqIdsFromMolecules:
    def test_extracts_buried_residues(self):
        iface = {
            "molecules": [
                {
                    "molecule_class": "Protein",
                    "chain_id": "A",
                    "residue_label_seq_ids": [10, 20, 30],
                    "buried_surface_areas": [100.0, 0.0, 50.0],
                }
            ]
        }
        result = _seq_ids_from_molecules(iface)
        assert result == {"A": {10, 30}}

    def test_returns_empty_for_no_molecules(self):
        assert _seq_ids_from_molecules({}) == {}

    def test_skips_non_protein(self):
        iface = {
            "molecules": [
                {"molecule_class": "DNA", "chain_id": "A",
                 "residue_label_seq_ids": [10], "buried_surface_areas": [100.0]}
            ]
        }
        assert _seq_ids_from_molecules(iface) == {}


# ── _seq_ids_from_bonds ────────────────────────────────────────────────

class TestSeqIdsFromBonds:
    def test_extracts_residues_from_bonds(self):
        iface = {
            "other_bonds": {
                "atom_site_1_orig_label_asym_ids": ["A", "A"],
                "atom_site_2_orig_label_asym_ids": ["B"],
                "atom_site_1_label_seq_ids": [10, 20],
                "atom_site_2_label_seq_ids": [30],
            }
        }
        result = _seq_ids_from_bonds(iface)
        assert result["A"] == {10, 20}
        assert result["B"] == {30}

    def test_returns_empty_for_no_bonds(self):
        assert _seq_ids_from_bonds({}) == {}


# ── _empty_summary ─────────────────────────────────────────────────────

class TestEmptySummary:
    def test_has_expected_keys(self):
        s = _empty_summary(STATUS_NOT_FOUND)
        assert s["pisa_fetch_status"] == STATUS_NOT_FOUND
        assert s["pisa_has_pp_contact"] is False
        assert s["pisa_data"]["ip_area"] is None
        assert s["pisa_data"]["ip_n_residues"] == 0

    def test_different_statuses(self):
        for status in [STATUS_OK, STATUS_ERROR, STATUS_PENDING]:
            s = _empty_summary(status)
            assert s["pisa_fetch_status"] == status
