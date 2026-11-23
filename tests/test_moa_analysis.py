"""Tests for the analysis helpers: modality frames and the MoA checks."""
import pandas as pd
import pytest

from scripts import moa_analysis as ma
from scripts import modality_sets as ms


def _bm(bm_id, ccd, call, basis="atom_geometry", rule="G2", small=False):
    return {"bm_id": bm_id, "ccd_code": ccd, "moa_call": call, "moa_basis": basis,
            "rule": rule, "size_excluded": small}


def _frame():
    rows = [
        # small, glue-like: as expected
        ("1aaa", "glue_like", "atom_geometry", "bm1", True, [_bm("bm1", "SMA", "glue_like", small=True)]),
        # small, but bivalent-like: a validation exception
        ("2bbb", "bivalent_like", "atom_geometry", "bm1", True, [_bm("bm1", "SMB", "bivalent_like", small=True)]),
        # small, ambiguous (missing contacts): an exception too
        ("3ccc", "ambiguous", "no_ligand_atoms", "bm1", True, [_bm("bm1", "SMC", "ambiguous", "no_ligand_atoms", None, True)]),
        # large compound LRG: glue-like here ...
        ("4ddd", "glue_like", "atom_geometry", "bm1", False, [_bm("bm1", "LRG", "glue_like")]),
        # ... bivalent-like here ...
        ("5eee", "bivalent_like", "atom_geometry", "bm1", False, [_bm("bm1", "LRG", "bivalent_like", rule="B1")]),
        # ... and ambiguous here
        ("6fff", "ambiguous", "inconclusive", "bm1", False, [_bm("bm1", "LRG", "ambiguous", "inconclusive", None)]),
        # an entry with two bound molecules of the same CCD that disagree
        ("7ggg", "bivalent_like", "atom_geometry", "bm2", False,
         [_bm("bm1", "TWO", "glue_like"), _bm("bm2", "TWO", "bivalent_like", rule="B1")]),
        ("8hhh", "glue_like", "atom_geometry", "bm1", False, [_bm("bm1", "TWO", "glue_like")]),
        # no profile at all
        ("9iii", "ambiguous", "no_ligand_atoms", None, False, []),
    ]
    return pd.DataFrame([{
        "pdb_id": p, "moa_call": c, "moa_basis": b, "moa_bm_id": bm,
        "size_excluded_bivalency": f, "moa_per_bm": per,
        "moa_evidence": ["x"], "moa_n_bm": len(per), "moa_bm_disagreement": False,
    } for p, c, b, bm, f, per in rows])


def test_bm_table_has_one_row_per_bound_molecule():
    t = ma.bm_call_table(_frame())
    assert len(t) == 9
    assert t.loc[t.pdb_id == "7ggg", "is_entry_basis"].tolist() == [False, True]
    assert ma.bm_call_table(_frame().iloc[[8]]).empty


def test_size_flag_validation_lists_the_exceptions():
    v = ma.size_flag_validation(_frame())
    assert v["n_flagged"] == 3 and v["n_flagged_glue_like"] == 1
    assert v["share_glue_like"] == pytest.approx(1 / 3)
    assert v["passed"] is False
    assert list(v["exceptions"]["pdb_id"]) == ["3ccc", "2bbb"] or \
        set(v["exceptions"]["pdb_id"]) == {"2bbb", "3ccc"}
    assert set(v["exceptions"]["ccd_code"]) == {"SMB", "SMC"}
    assert v["by_call"].loc[True, "glue_like"] == 1
    assert v["bm_by_call"].loc[True, "bivalent_like"] == 1


def test_size_flag_validation_passes_when_all_small_are_glue_like():
    df = _frame().iloc[[0, 3]]
    assert ma.size_flag_validation(df)["passed"] is True


def test_ccd_conflicts_all_labels():
    c = ma.ccd_label_conflicts(ma.bm_call_table(_frame())).set_index("ccd_code")
    assert set(c.index) == {"LRG", "TWO"}
    assert c.loc["LRG", "labels"] == ("glue_like", "bivalent_like", "ambiguous")
    assert c.loc["LRG", "pdb_ids_glue_like"] == "4ddd"
    assert c.loc["LRG", "pdb_ids_bivalent_like"] == "5eee"
    assert c.loc["LRG", "pdb_ids_ambiguous"] == "6fff"
    assert c.loc["TWO", "n_structures"] == 2
    assert c.loc["TWO", "n_structures_internal_conflict"] == 1
    # the structure whose own bound molecules disagree is listed under both labels
    assert "7ggg" in c.loc["TWO", "pdb_ids_glue_like"]
    assert "7ggg" in c.loc["TWO", "pdb_ids_bivalent_like"]


def test_ccd_conflicts_decided_only_drops_ambiguous():
    c = ma.ccd_label_conflicts(ma.bm_call_table(_frame()), decided_only=True)
    lrg = c.set_index("ccd_code").loc["LRG"]
    assert lrg["labels"] == ("glue_like", "bivalent_like") and lrg["n_ambiguous"] == 0


def test_a_single_structure_compound_is_not_assessed():
    c = ma.ccd_label_conflicts(ma.bm_call_table(_frame()))
    assert "SMA" not in set(c["ccd_code"])
    only = ma.ccd_label_conflicts(ma.bm_call_table(_frame()), min_structures=3)
    assert set(only["ccd_code"]) == {"LRG"}


def test_summary_counts():
    s = ma.ccd_label_summary(ma.bm_call_table(_frame()))
    assert s["n_ccds"] == 5 and s["n_ccds_2plus_structures"] == 2
    assert s["all_labels"]["n_conflicting_ccds"] == 2
    assert s["decided_only"]["n_conflicting_ccds"] == 2
    assert s["all_labels"]["share_of_assessable"] == 1.0


def test_empty_input_gives_empty_tables():
    empty = _frame().iloc[[8]]
    assert ma.ccd_label_conflicts(ma.bm_call_table(empty)).empty
    assert ma.size_flag_validation(empty)["n_flagged"] == 0


# ── modality frames ───────────────────────────────────────────────────────────
def _sets():
    mk = lambda ids: pd.DataFrame({"pdb_id": ids, "x": range(len(ids)),  # noqa: E731
                                   "moa_call": "glue_like", "size_excluded_bivalency": False})
    return mk(["a", "b", "c"]), mk(["c", "d"]), mk(["e", "a"]), mk(["f"])


def test_union_glues_marks_size_class():
    small, large, *_ = _sets()
    g = ms.union_glues(small, large).set_index("pdb_id")
    assert g["glue_size_class"].to_dict() == {"a": "small", "b": "small", "c": "both", "d": "large"}
    assert g.index.is_unique


def test_load_modality_frames_roundtrip(tmp_path):
    small, large, biv, hook = _sets()
    for name, df in (("df_small_glues_ubipathway.pkl", small), ("df_large_glues_ubipathway.pkl", large),
                     ("df_protac_ubipathway.pkl", biv), ("df_mhook_ubipathway.pkl", hook)):
        df.to_pickle(tmp_path / name)
    f = ms.load_modality_frames(tmp_path, ups=True)
    assert set(f["glue"]["modality"]) == {ms.GLUE}
    assert set(f["protac"]["modality"]) == {ms.PROTAC} and set(f["hook"]["modality"]) == {ms.HOOK}
    assert len(f["glue"]) == 4
    assert "glue_size_class" not in f["protac"].columns
    assert "a" in ms.overlap_report(f) or "glue" in ms.overlap_report(f)


def test_missing_new_files_point_to_the_rerun(tmp_path):
    with pytest.raises(FileNotFoundError, match="Step 5.5b"):
        ms.load_modality_frames(tmp_path)


def test_stale_v11_files_with_the_same_names_are_refused(tmp_path):
    """df_bivalent.pkl / df_protac_ubipathway.pkl / df_mhook*.pkl existed in v1.1 under the
    same names, without moa_call; they must not be read as v1.2 subsets."""
    small, large, biv, hook = _sets()
    for name, df in (("df_small_glues_ubipathway.pkl", small), ("df_large_glues_ubipathway.pkl", large),
                     ("df_protac_ubipathway.pkl", biv.drop(columns=["moa_call", "size_excluded_bivalency"])),
                     ("df_mhook_ubipathway.pkl", hook)):
        df.to_pickle(tmp_path / name)
    with pytest.raises(ValueError, match="older than v1.2"):
        ms.load_modality_frames(tmp_path, ups=True)
