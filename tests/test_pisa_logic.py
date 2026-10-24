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


class TestParseEntityToChains:


    def test_returns_empty_for_non_dict(self):
        assert parse_entity_to_chains("not a dict") == {}
        assert parse_entity_to_chains(None) == {}
        assert parse_entity_to_chains([]) == {}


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


    def test_reads_fallback_bond_keys(self):
        iface = {
            "hydrogen_bonds": {
                "atom_site_1_orig_label_asym_ids": ["D"],
                "atom_site_2_orig_label_asym_ids": ["E"],
            }
        }
        s1, s2 = _interface_sides(iface)
        assert s1 == frozenset({"D"}) and s2 == frozenset({"E"})


class TestClassifyInterface:
    def test_induced_proximity_with_roles(self):
        chain_to_role = {"A": ROLE_ANCHOR, "B": ROLE_RECRUITED}
        assert _classify_interface(
            frozenset({"A"}), frozenset({"B"}), {}, chain_to_role
        ) == IFACE_INDUCED


    def test_entity_fallback_induced(self):
        chain_to_entity = {"A": "ent1", "B": "ent2"}
        assert _classify_interface(
            frozenset({"A"}), frozenset({"B"}), chain_to_entity, {}
        ) == IFACE_INDUCED


class TestRolesFromP1P2:
    def test_assigns_anchor_and_recruited(self):
        row = pd.Series({
            "anchored_proteins_P1": {"1": {"protein_entity": "5"}},
            "recruited_proteins_P2": {"2": {"protein_entity": "7"}},
        })
        roles = roles_from_p1_p2(row)
        assert roles["5"] == ROLE_ANCHOR
        assert roles["7"] == ROLE_RECRUITED


class TestRolesFromUbiWithFallback:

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


class TestEmptySummary:
    def test_has_expected_keys(self):
        s = _empty_summary(STATUS_NOT_FOUND)
        assert s["pisa_fetch_status"] == STATUS_NOT_FOUND
        assert s["pisa_has_pp_contact"] is False
        assert s["pisa_data"]["ip_area"] is None
        assert s["pisa_data"]["ip_n_residues"] == 0
