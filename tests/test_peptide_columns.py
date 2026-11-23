"""The per-entry peptide label (peptide_ligand, n_peptide_bonds) and the peptide subset loader."""
import json
from pathlib import Path

import pandas as pd
import pytest

from scripts import designed_chemistry as dc
from scripts import modality_sets as ms

rdkit_only = pytest.mark.skipif(not dc.HAVE_RDKIT, reason="RDKit not installed")
NOTEBOOK = Path(__file__).resolve().parent.parent / "notebooks" / "ProxiPDB_pipeline.ipynb"

HEPTA = "N" + "C(C)C(=O)N" * 6 + "C(C)C(=O)O"
TLD = "O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1"


@pytest.fixture
def verdict():
    frame, _ = dc.apply_scope_rule(["PEP", "TLD"], None, None, {"PEP": HEPTA, "TLD": TLD})
    return frame


LOOKUP = {"bonds": {"PEP": 6, "TLD": 1}, "peptides": {"PEP"}}


def test_row_columns_take_the_largest_count_and_list_the_peptides():
    r = dc.row_peptide_columns({"1": "TLD", "2": "PEP"}, LOOKUP)
    assert r == {"peptide_ligand": True, "n_peptide_bonds": 6, "peptide_ligand_ccds": ["PEP"]}
    r = dc.row_peptide_columns({"1": "TLD"}, LOOKUP)
    assert r == {"peptide_ligand": False, "n_peptide_bonds": 1, "peptide_ligand_ccds": []}


def test_a_compound_without_a_label_is_missing_not_zero():
    r = dc.row_peptide_columns({"1": "XXX"}, LOOKUP)
    assert r["peptide_ligand"] is False and r["n_peptide_bonds"] is None
    assert dc.row_peptide_columns(None, LOOKUP)["n_peptide_bonds"] is None


def test_the_label_follows_the_compounds_that_still_bridge():
    """After the residue-contact pruning removes PEP from an entry, the entry is not a peptide entry."""
    before = dc.row_peptide_columns({"1": "TLD", "2": "PEP"}, LOOKUP)
    after = dc.row_peptide_columns({"1": "TLD"}, LOOKUP)
    assert before["peptide_ligand"] and not after["peptide_ligand"]


@rdkit_only
def test_annotate_adds_three_columns_and_changes_nothing_else(verdict):
    df = pd.DataFrame({"pdb_id": ["a", "b", "c", "d"],
                       "valid_ligand_entity_to_id": [{"1": "PEP"}, {"1": "TLD"}, {"1": "TLD", "2": "PEP"}, {"1": "XXX"}]})
    out = dc.annotate_peptide_ligands(df, verdict)
    assert list(df.columns) == ["pdb_id", "valid_ligand_entity_to_id"]          # input untouched
    assert out[["pdb_id", "valid_ligand_entity_to_id"]].equals(df)
    assert out["peptide_ligand"].tolist() == [True, False, True, False]
    assert out["n_peptide_bonds"].tolist()[:3] == [6, 1, 6] and pd.isna(out["n_peptide_bonds"].iloc[3])
    assert str(out["n_peptide_bonds"].dtype) == "Int64"
    assert out["peptide_ligand_ccds"].tolist() == [["PEP"], [], ["PEP"], []]


@rdkit_only
def test_annotating_twice_gives_the_same_columns(verdict):
    df = pd.DataFrame({"valid_ligand_entity_to_id": [{"1": "PEP"}]})
    once = dc.annotate_peptide_ligands(df, verdict)
    twice = dc.annotate_peptide_ligands(once, verdict)
    assert once.equals(twice)


def test_an_old_verdict_table_is_refused_not_read_as_no_peptides():
    old = pd.DataFrame({"is_designed_chemistry": [True]}, index=["X"])
    with pytest.raises(KeyError, match="Step 5.6d"):
        dc.peptide_lookup(old)
    with pytest.raises(KeyError):
        dc.annotate_peptide_ligands(pd.DataFrame({"valid_ligand_entity_to_id": [{}]}), old)


def test_the_loader_refuses_a_missing_or_unlabelled_peptide_file(tmp_path):
    with pytest.raises(FileNotFoundError, match="Step 6.1"):
        ms.load_peptide_frame(tmp_path)
    pd.DataFrame({"pdb_id": ["a"]}).to_pickle(tmp_path / "df_peptide.pkl")
    with pytest.raises(ValueError, match="peptide_ligand"):
        ms.load_peptide_frame(tmp_path)


def test_the_loader_reads_both_scopes(tmp_path):
    df = pd.DataFrame({"pdb_id": ["a"], "peptide_ligand": [True]})
    df.to_pickle(tmp_path / "df_peptide.pkl")
    df.to_pickle(tmp_path / "df_peptide_ubipathway.pkl")
    assert len(ms.load_peptide_frame(tmp_path)) == 1
    assert len(ms.load_peptide_frame(tmp_path, ups=True)) == 1


def _cell(contains):
    nb = json.loads(NOTEBOOK.read_text())
    return next("".join(c["source"]) for c in nb["cells"]
                if c["cell_type"] == "code" and contains in "".join(c["source"]))


def test_step_6_1_labels_prunes_and_writes_the_peptide_subset():
    s = _cell("def filter_by_residue_contacts")
    assert "annotate_peptide_ligands(df_final" in s
    assert "row_peptide_columns(row.get(" in s                  # recomputed inside _prune_row
    assert s.index("row_peptide_columns") < s.index("# Topology labels must be recomputed")
    for name in ("df_peptide.pkl", "df_peptide_ubipathway.pkl", "df_peptide.csv"):
        assert name in s


def test_step_5_6d_writes_the_columns_into_df_final_all():
    s = _cell("designed-chemistry scope for the bridging compounds")
    assert "annotate_peptide_ligands(_df_dc" in s and 'df_final_all.pkl' in s.split("annotate_peptide_ligands")[1]


# ---- the peptide MOLECULES leave the modality subsets (Step 6.1, per bound molecule) ----
def test_step_6_1_takes_the_peptides_out_of_the_modality_subsets():
    s = _cell("def filter_by_residue_contacts")
    assert "assign_bound_molecules(" in s and "build_subset_frames(" in s
    assert "route_peptide_entries" not in s                  # superseded: routing is per molecule
    # the subsets are built before any of them is written
    assert s.index("build_subset_frames(") < s.index('df_small_glues.to_pickle("../outputs/df_small_glues.pkl")')
    assert s.index("build_subset_frames(") < s.index('df_mhook.to_pickle("../outputs/df_mhook.pkl")')
    assert s.count('df_mhook.to_pickle("../outputs/df_mhook.pkl")') == 1
    assert "bound_molecule_moa.pkl" in s


# ---- the macrocycle label, per entry (the same path as the peptide label) ----
MLOOKUP = {"rings": {"MAC": 15, "TLD": 6}, "macrocycles": {"MAC"}}


def test_macrocycle_row_columns_take_the_largest_ring_and_list_the_macrocycles():
    r = dc.row_macrocycle_columns({"1": "TLD", "2": "MAC"}, MLOOKUP)
    assert r == {"macrocycle_ligand": True, "max_ring_size": 15, "macrocycle_ligand_ccds": ["MAC"]}
    r = dc.row_macrocycle_columns({"1": "XXX"}, MLOOKUP)
    assert r == {"macrocycle_ligand": False, "max_ring_size": None, "macrocycle_ligand_ccds": []}


@rdkit_only
def test_annotate_macrocycles_adds_three_columns_and_removes_nothing(verdict):
    frame, _ = dc.apply_scope_rule(["MAC", "TLD"], None, None,
                                   {"MAC": "C1C(=O)NCC(=O)NCC(=O)NCC(=O)NCC(=O)N1", "TLD": TLD})
    df = pd.DataFrame({"pdb_id": ["a", "b", "c"],
                       "valid_ligand_entity_to_id": [{"1": "MAC"}, {"1": "TLD"}, {"1": "XXX"}]})
    out = dc.annotate_macrocycle_ligands(df, frame)
    assert list(df.columns) == ["pdb_id", "valid_ligand_entity_to_id"]
    assert out["macrocycle_ligand"].tolist() == [True, False, False]
    assert out["max_ring_size"].tolist()[:2] == [15, 6] and pd.isna(out["max_ring_size"].iloc[2])
    assert str(out["max_ring_size"].dtype) == "Int64"
    assert dc.annotate_macrocycle_ligands(out, frame).equals(out)       # idempotent


def test_a_verdict_table_without_the_macrocycle_label_is_refused():
    old = pd.DataFrame({"is_peptide": [True], "n_peptide_bonds": [6]}, index=["X"])
    with pytest.raises(KeyError, match="Step 5.6d"):
        dc.macrocycle_lookup(old)


def test_step_5_6d_and_6_1_carry_the_macrocycle_label():
    s = _cell("designed-chemistry scope for the bridging compounds")
    assert '"max_ring_size", "is_macrocycle"' in s and "annotate_macrocycle_ligands(_df_dc" in s
    s = _cell("def filter_by_residue_contacts")
    assert "annotate_macrocycle_ligands(df_final" in s
    assert "row_macrocycle_columns(row.get(" in s
    assert s.index("row_macrocycle_columns") < s.index("# Topology labels must be recomputed")


def test_the_macrocycle_label_never_routes_an_entry_out_of_a_subset():
    s = _cell("def filter_by_residue_contacts")
    assert "route_macrocycle" not in s and "in_macrocycle" not in s
