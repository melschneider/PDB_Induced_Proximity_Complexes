"""Tests for scripts/ligand_weights.py — the Step 2 ligand-weight fallback."""

from scripts.ligand_weights import (
    apply_weight_fallback,
    fallback_eligible,
    ligand_code,
    ligand_weight_lookup,
    missing_weight_shared_ligands,
    weight_from_summary,
)


def _prot(entity_id, ligs):
    return {
        "entity_id": entity_id,
        "molecule_type": "Protein",
        "interacting_ligands": [f"{c} : name" for _, c in ligs],
        "int_lig_entity": [e for e, _ in ligs],
    }


def _entry_5exa_like():
    """14-3-3 + peptide sharing 5SO; the index lists only MG/TPO/BEZ."""
    return {
        "compound_ids": ["MG", "TPO", "MG", "TPO", "BEZ"],
        "compound_weights": [24.305, 199.099, 24.305, 199.099, 122.121],
        "entities": [
            _prot("1", [("3", "5SO"), ("4", "BEZ")]),
            _prot("2", [("3", "5SO")]),
            {"entity_id": "3", "molecule_type": "Bound"},
        ],
    }


def test_ligand_code():
    assert ligand_code("5SO : Fusicoccin A-THF derivative") == "5SO"
    assert ligand_code("PRD_001243 : CARFILZOMIB, bound form") == "PRD_001243"


def test_eligibility():
    assert fallback_eligible("5SO")
    assert not fallback_eligible("PRD_001243")
    assert not fallback_eligible("UNL")
    assert not fallback_eligible("")


def test_shared_ligand_absent_from_index_is_found():
    data = {"5exa": _entry_5exa_like()}
    assert missing_weight_shared_ligands(data) == {"5SO": {"5exa"}}


def test_ligand_on_one_protein_or_in_index_is_not_reported():
    e = _entry_5exa_like()
    e["entities"][1] = _prot("2", [("4", "BEZ")])       # 5SO now on entity 1 only
    assert missing_weight_shared_ligands({"x": e}) == {}  # BEZ shared but in index


def test_same_entity_twice_is_not_sharing():
    e = _entry_5exa_like()
    e["entities"] = [_prot("1", [("3", "5SO"), ("3", "5SO")])]
    assert missing_weight_shared_ligands({"x": e}) == {}


def test_weight_from_summary_shapes():
    assert weight_from_summary([{"weight": 712.8}]) == 712.8
    assert weight_from_summary({"weight": "352.6"}) == 352.6
    assert weight_from_summary([{"weight": None}]) is None
    assert weight_from_summary([{"weight": 0}]) is None
    assert weight_from_summary(None) is None


def test_fallback_fills_only_gaps_and_index_wins():
    data = {"5exa": _entry_5exa_like()}
    missing = missing_weight_shared_ligands(data)
    rep = apply_weight_fallback(data, missing, {"5SO": 712.8, "BEZ": 999.0})
    assert rep["filled"] == {"5SO": 712.8} and rep["n_entries_filled"] == 1
    table = ligand_weight_lookup(data["5exa"])
    assert table["5SO"] == 712.8
    assert table["BEZ"] == 122.121           # the index weight is never overridden
    # the index lists are left exactly as retrieved
    assert data["5exa"]["compound_ids"] == ["MG", "TPO", "MG", "TPO", "BEZ"]


def test_index_weight_wins_even_if_fallback_present():
    doc = {"compound_ids": ["ABC"], "compound_weights": [300.0],
           "compound_weight_fallback": {"ABC": 1.0, "XYZ": 500.0}}
    assert ligand_weight_lookup(doc) == {"ABC": 300.0, "XYZ": 500.0}


def test_bird_and_unknown_are_reported_not_filled():
    data = {"4r67": {"compound_ids": [], "compound_weights": [], "entities": []}}
    missing = {"PRD_001243": {"4r67"}, "UNL": {"4r67"}, "SY9": {"4r67"}}
    rep = apply_weight_fallback(data, missing, {"PRD_001243": 719.9, "SY9": None})
    assert rep["skipped_bird"] == ["PRD_001243"]
    assert rep["skipped_unknown"] == ["UNL"]
    assert rep["unresolved"] == ["SY9"]
    assert rep["filled"] == {} and "compound_weight_fallback" not in data["4r67"]


def test_lookup_without_fallback_is_the_old_table():
    doc = {"compound_ids": ["A", "B"], "compound_weights": [1.0, 2.0]}
    assert ligand_weight_lookup(doc) == dict(zip(["A", "B"], [1.0, 2.0]))
