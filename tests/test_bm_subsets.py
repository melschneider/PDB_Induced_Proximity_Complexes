"""Step 6.1 subsets built per bound molecule (CCD code + boundMoleculeId)."""
import json
from pathlib import Path

import pandas as pd
import pytest

from scripts import bm_subsets as bs
from scripts import moa_classifier as mc
from scripts import notebook_helpers as nh

NOTEBOOK = Path(__file__).resolve().parent.parent / "notebooks" / "ProxiPDB_pipeline.ipynb"
PEPTIDES = {"bonds": {"PEP": 8, "GLU": 0}, "peptides": {"PEP"}}
MACROS = {"rings": {"PEP": 18}, "macrocycles": {"PEP"}}


def per_bm(bm, ccd, call, weight, basis="atom_geometry", rule="G1", size=None):
    return {"bm_id": bm, "ccd_code": ccd, "moa_call": call, "moa_basis": basis, "rule": rule,
            "evidence": [f"{ccd} {call}"], "size_excluded": weight < 600 if size is None else size,
            "two_site_contact": None, "n_atoms_a": 5, "n_atoms_b": 5}


def entry(pdb_id, bms, counts, extra_profile=None):
    """bms: {bm: (ccd, weight, freq, call)}; counts: {"<entity> - <bm>": residues}."""
    prof = {}
    for key, n in counts.items():
        ent, bm = key.split(" - ")
        prof.setdefault(bm, {"by_entity": {}})["by_entity"][ent] = {"hbond": 1}
    for bm, extra in (extra_profile or {}).items():
        for ent, add in extra.items():
            prof[bm]["by_entity"].setdefault(ent, {}).update(add)
    ents = sorted({k.split(" - ")[0] for k in counts})
    return {
        "pdb_id": pdb_id,
        "boundMoleculeIds_filtered": {bm: v[0] for bm, v in bms.items()},
        "residueCounts": counts,
        "bm_interaction_profile": prof,
        "bridging_topology": {bm: "ternary_3body" for bm in bms},
        "frequency_in_pdb": {v[0]: v[2] for v in bms.values()},
        "valid_ligand_id_to_weight": {v[0]: v[1] for v in bms.values()},
        "valid_ligand_entity_to_id": {f"L{i}": v[0] for i, v in enumerate(bms.values())},
        "protein_entity_to_uniprot_primary_valid_int_only": {e: f"P{e}" for e in ents},
        "primary_uniprot_accessions_valid_int_only_list": [f"P{e}" for e in ents],
        "valid_entity_sequences_construct": {e: "AAA" for e in ents},
        "moa_per_bm": [per_bm(bm, v[0], v[3], v[1]) for bm, v in bms.items()],
        "moa_bm_id": next(iter(bms)),
        **{k: None for k in ()},
    }


@pytest.fixture
def df():
    mixed = entry(
        "1mix",
        {"1": ("GLU", 400.0, 5, "glue_like"), "2": ("BIV", 900.0, 3, "bivalent_like"),
         "3": ("PEP", 1200.0, 2, "glue_like"), "4": ("COV", 300.0, 7, "glue_like")},
        {"1 - 1": 5, "2 - 1": 4,                       # glue: proteins 1, 2
         "1 - 2": 6, "3 - 2": 5,                       # bivalent: proteins 1, 3
         "1 - 3": 4, "2 - 3": 4,                       # peptide
         "1 - 4": 3, "2 - 4": 3},                      # covalent hook
        {"4": {"1": {"covalent": 1}}})
    large = entry(
        "2large",
        {"1": ("LGL", 800.0, 4, "glue_like"), "2": ("LBV", 1000.0, 4, "bivalent_like"),
         "3": ("RARE", 700.0, 400, "glue_like")},
        {"1 - 1": 3, "2 - 1": 3, "1 - 2": 4, "2 - 2": 4, "1 - 3": 4, "2 - 3": 4})
    below = entry("3below", {"1": ("WEAK", 300.0, 10, "glue_like")},
                  {"1 - 1": 1, "2 - 1": 1}, {"1": {"1": {"aromatic": 1}}})
    passing_plus_weak = entry(
        "4passweak", {"1": ("GLU", 400.0, 5, "glue_like"), "2": ("WEAK", 300.0, 10, "glue_like")},
        {"1 - 1": 5, "2 - 1": 5, "1 - 2": 1, "2 - 2": 1}, {"2": {"1": {"aromatic": 1}}})
    return pd.DataFrame([mixed, large, below, passing_plus_weak])


def table(df, **kw):
    return bs.assign_bound_molecules(df, peptide_lookup=PEPTIDES, macrocycle_lookup=MACROS, **kw)


def pick(t, pdb, bm):
    return t[(t.pdb_id == pdb) & (t.bm_id == bm)].iloc[0]


def test_each_molecule_keeps_its_own_ccd_bm_and_call(df):
    t = table(df)
    r = pick(t, "1mix", "2")
    assert (r.ccd_code, r.moa_call, r.weight) == ("BIV", "bivalent_like", 900.0)
    assert r.subsets == "bivalent"
    assert pick(t, "1mix", "1").subsets == "small_glues"
    assert pick(t, "1mix", "3").subsets == "peptide"           # a peptide leaves the other sets
    assert pick(t, "1mix", "4").subsets == "mhook" and pick(t, "1mix", "4").covalent
    assert pick(t, "1mix", "3").macrocycle and pick(t, "1mix", "3").max_ring_size == 18


def test_large_band_is_sorted_by_the_molecules_own_call(df):
    t = table(df)
    assert pick(t, "2large", "1").subsets == "large_glues"
    assert pick(t, "2large", "2").subsets == "bivalent"
    assert pick(t, "2large", "3").subsets == "" and pick(t, "2large", "3").reason_none == "ligand_frequency"


def test_entry_is_in_every_subset_with_only_the_respective_molecule(df):
    t = table(df)
    fr = bs.build_subset_frames(df, t, nh._prune_row)
    assert set(fr["small_glues"].pdb_id) == {"1mix", "3below", "4passweak"}
    for name, bm, ccd in [("small_glues", "1", "GLU"), ("bivalent", "2", "BIV"),
                          ("peptide", "3", "PEP"), ("mhook", "4", "COV")]:
        row = fr[name][fr[name].pdb_id == "1mix"].iloc[0]
        assert row.subset_bm_ids == [bm] and row.subset_ccd_codes == [ccd]
        assert list(row.boundMoleculeIds_filtered) == [bm]
        assert row.boundMoleculeIds_filtered[bm] == ccd
        assert all(k.endswith(f" - {bm}") for k in row.residueCounts)
        assert list(row.frequency_in_pdb) == [ccd]
        assert list(row.bm_interaction_profile) == [bm]
        assert row.moa_bm_id == bm and row.moa_ccd_code == ccd
        assert row.moa_n_bm == 1 and [p["bm_id"] for p in row.moa_per_bm] == [bm]
    # the protein that touches only the bivalent compound is in that row only
    assert fr["bivalent"].set_index("pdb_id").loc["1mix", "primary_uniprot_accessions_valid_int_only_list"] \
        == ["P1", "P3"]
    assert fr["small_glues"].set_index("pdb_id").loc["1mix", "primary_uniprot_accessions_valid_int_only_list"] \
        == ["P1", "P2"]
    assert all(len(f) == f.pdb_id.nunique() for f in fr.values())         # one row per entry and subset


def test_row_call_is_the_call_of_its_molecule(df):
    fr = bs.build_subset_frames(df, table(df), nh._prune_row)
    assert fr["bivalent"].set_index("pdb_id").loc["1mix", "moa_call"] == "bivalent_like"
    assert fr["small_glues"].set_index("pdb_id").loc["1mix", "moa_call"] == "glue_like"
    assert fr["large_glues"].set_index("pdb_id").loc["2large", "moa_call"] == "glue_like"
    assert fr["bivalent"].set_index("pdb_id").loc["2large", "moa_call"] == "bivalent_like"
    row = fr["bivalent"].set_index("pdb_id").loc["2large"]
    assert row.subset_moa_calls == ["bivalent_like"] and not row.moa_bm_disagreement


def test_rescue_only_in_entries_without_a_passing_molecule(df):
    t = table(df)
    assert pick(t, "3below", "1").subsets == "small_glues" and pick(t, "3below", "1").stream == "rescued"
    weak = pick(t, "4passweak", "2")
    assert weak.subsets == "" and weak.reason_none == "below_min_residues_entry_has_passing_molecule"
    assert bool(weak.rescue_candidate_in_passing_entry)
    t2 = table(df, rescue_in_passing_entries=True)
    assert pick(t2, "4passweak", "2").subsets == "small_glues"


def test_rescued_row_is_cut_to_its_molecule_at_one_residue(df):
    fr = bs.build_subset_frames(df, table(df), nh._prune_row)
    row = fr["small_glues"].set_index("pdb_id").loc["3below"]
    assert list(row.boundMoleculeIds_filtered) == ["1"] and row.moa_ccd_code == "WEAK"


def test_core_row_counts_residues_at_the_threshold(df):
    t = table(df)
    fr = bs.build_subset_frames(df, t, nh._prune_row, min_residues=2)
    assert "4passweak" in set(fr["small_glues"].pdb_id)
    row = fr["small_glues"].set_index("pdb_id").loc["4passweak"]
    assert row.subset_bm_ids == ["1"]                       # the weak molecule is not in the row
    assert list(row.boundMoleculeIds_filtered) == ["1"]


def test_no_molecule_is_in_two_subsets_and_none_is_lost(df):
    t = table(df)
    assert (t[[f"in_{s}" for s in bs.SUBSET_NAMES]].sum(axis=1) <= 1).all()
    fr = bs.build_subset_frames(df, t, nh._prune_row)
    assert fr["mhook"].attrs["n_lost"] == 0
    n_assigned = int((t.subsets != "").sum())
    assert sum(len(f) for f in fr.values()) <= n_assigned     # rows <= molecules (a row can hold several)


def test_report_text(df):
    t = table(df)
    fr = bs.build_subset_frames(df, t, nh._prune_row)
    text = bs.format_assignment_report(t, fr)
    assert "entries in more than one subset" in text and "ligand_frequency" in text


def test_restrict_moa_follows_the_kept_molecules():
    per = [per_bm("1", "A", "glue_like", 400.0), per_bm("2", "B", "bivalent_like", 900.0)]
    both = mc.summarise_per_bm(per)
    assert both["moa_call"] == "bivalent_like" and both["moa_ccd_code"] == "B"   # the large one decides
    only = mc.restrict_moa(per, ["1"])
    assert (only["moa_call"], only["moa_bm_id"], only["moa_ccd_code"], only["moa_n_bm"]) \
        == ("glue_like", "1", "A", 1)
    assert only["size_excluded_bivalency"] is True and only["moa_bm_disagreement"] is False
    assert mc.restrict_moa(per, [])["moa_call"] == "ambiguous"
    assert "moa_ccd_code" in mc.MOA_COLUMNS


def test_prune_row_without_only_bms_is_unchanged(df):
    row = df.to_dict("records")[0]
    out = nh._prune_row(row, 2, False)
    assert len(out["moa_per_bm"]) == 4                     # entry-level frames keep every molecule's result
    assert out["moa_bm_id"] == row["moa_bm_id"]


# ---------------------------------------------------------------------------------------------
# the Step 6.1 notebook cell, run on the synthetic entries

HEPTA = "N" + "C(C)C(=O)N" * 6 + "C(C)C(=O)O"


def _step_61_source():
    nb = json.loads(NOTEBOOK.read_text())
    for cell in nb["cells"]:
        s = "".join(cell["source"])
        if cell["cell_type"] == "code" and "RESCUE_IN_PASSING_ENTRIES" in s and "Apply Filtering" in s:
            return s
    raise AssertionError("Step 6.1 cell not found")


@pytest.fixture
def run_cell(df, tmp_path, monkeypatch):
    from scripts import designed_chemistry as dc
    if not dc.HAVE_RDKIT:
        pytest.skip("RDKit not installed")
    (tmp_path / "outputs").mkdir()
    (tmp_path / "notebooks").mkdir()
    verdict, _ = dc.apply_scope_rule(
        ["PEP", "GLU", "BIV", "COV", "LGL", "LBV", "RARE", "WEAK"], None, None,
        {"PEP": HEPTA, **{c: "CCO" for c in ("GLU", "BIV", "COV", "LGL", "LBV", "RARE", "WEAK")}})
    verdict.to_pickle(tmp_path / "outputs" / "compound_designed_chemistry.pkl")
    monkeypatch.chdir(tmp_path / "notebooks")
    full = df.copy()
    for col in ("protein_entity_to_weight_valid_int_only",):
        full[col] = [{e: 30000.0 for e in d} for d in full["protein_entity_to_uniprot_primary_valid_int_only"]]
    ns = {"pd": pd, "df_final": full, "MOA_ENABLED": True, "MOA_SIZE_EXCLUSION_DA": 600.0,
          "ubi_uniprot_accessions": {"P3"}, "row_has_covalent_bond": nh.row_has_covalent_bond}
    exec(compile(_step_61_source(), "step_6_1", "exec"), ns)
    return ns, tmp_path / "outputs"


def test_notebook_cell_writes_per_molecule_subsets(run_cell):
    ns, out = run_cell
    mix = lambda name: ns[name][ns[name].pdb_id == "1mix"]
    assert len(mix("df_small_glues")) == len(mix("df_protac")) == len(mix("df_peptide")) \
        == len(mix("df_mhook")) == 1                       # the mixed entry is in four subsets
    assert mix("df_large_glues").empty
    for name, bm in (("df_small_glues", "1"), ("df_protac", "2"), ("df_peptide", "3"), ("df_mhook", "4")):
        row = mix(name).iloc[0]
        assert row.subset_bm_ids == [bm] and row.moa_bm_id == bm
        assert list(row.boundMoleculeIds_filtered) == [bm]
    # peptide label follows the molecules in the row
    assert bool(mix("df_peptide").iloc[0].peptide_ligand)
    assert not bool(mix("df_protac").iloc[0].peptide_ligand)
    # ubiquitination pathway: only the bivalent row holds the P3 protein
    assert set(ns["df_protac_ubipathway"].pdb_id) >= {"1mix"}
    assert "1mix" not in set(ns["df_small_glues_ubipathway"].pdb_id)
    # the long table is written with the CCD code and the boundMoleculeId of every call
    table = pd.read_pickle(out / "bound_molecule_moa.pkl")
    assert {"pdb_id", "bm_id", "ccd_code", "moa_call", "moa_basis", "subsets"} <= set(table.columns)
    assert table.ccd_code.notna().all() and table.bm_id.notna().all()
    assert (out / "bound_molecule_moa.csv").exists() and (out / "df_bivalent.pkl").exists()
    # every subset row carries the pair that identifies the molecule behind its call
    for name in ("df_small_glues", "df_large_glues", "df_protac", "df_mhook", "df_peptide"):
        f = ns[name]
        assert (f.moa_ccd_code.notna() & f.moa_bm_id.notna()).all()


def test_union_glues_keeps_both_molecules_of_an_entry():
    from scripts import modality_sets as ms
    small = pd.DataFrame({"pdb_id": ["a", "b", "e"], "subset_bm_ids": [["1"], ["1"], ["1"]]})
    large = pd.DataFrame({"pdb_id": ["a", "c", "e"], "subset_bm_ids": [["2"], ["1"], ["1"]]})
    g = ms.union_glues(small, large)
    assert sorted(zip(g.pdb_id, g.glue_size_class)) == [
        ("a", "large"), ("a", "small"), ("b", "small"), ("c", "large"), ("e", "both")]


# ---- v1.2.1: one covalent rule, shared by Step 5.5 and Step 6.1 ----------------------------
# PDBe's interactions endpoint names exactly one covalent type, "covalent". The website's
# "covalent clash" (9c5v / A1AUO) does not come back from the API and is a model-geometry
# problem, not a bond, so it must NOT reach the hook subset.
@pytest.mark.parametrize("label", ["covalent", "COVALENT", "Covalent"])
def test_covalent_label_is_recognised_whatever_its_case(label):
    assert bs.is_covalent_itype(label)


@pytest.mark.parametrize("label", ["clash", "vdw_clash", "covalent clash", "covalent_clash",
                                  "Covalent-Clash", "hbond", "covalently", ""])
def test_other_labels_are_not_covalent(label):
    assert not bs.is_covalent_itype(label)


def test_a_covalent_clash_does_not_make_a_hook():
    """9c5v / A1AUO: the website shows a covalent clash, the API returns clash + vdw_clash."""
    clash = entry("9cla", {"1": ("CLS", 450.0, 3, "glue_like"), "2": ("GLU", 400.0, 5, "glue_like")},
                  {"1 - 1": 4, "2 - 1": 4, "1 - 2": 5, "2 - 2": 5},
                  {"1": {"1": {"clash": 1, "vdw_clash": 2, "covalent clash": 1}}})
    t = table(pd.DataFrame([clash]))
    assert not pick(t, "9cla", "1").covalent
    assert pick(t, "9cla", "1").subsets == "small_glues"      # a glue, not a hook
    prof = clash["bm_interaction_profile"]
    assert bs.covalent_bm_set(prof) == set() and nh.covalent_bm_ids(prof) == []


def test_a_covalent_bond_routes_the_molecule_to_the_hooks():
    cov = entry("9cov", {"1": ("CVL", 450.0, 3, "glue_like"), "2": ("GLU", 400.0, 5, "glue_like")},
                {"1 - 1": 4, "2 - 1": 4, "1 - 2": 5, "2 - 2": 5},
                {"1": {"1": {"covalent": 1}}})
    t = table(pd.DataFrame([cov]))
    assert pick(t, "9cov", "1").covalent and pick(t, "9cov", "1").subsets == "mhook"
    assert pick(t, "9cov", "2").subsets == "small_glues"      # its neighbour is unchanged
    prof = cov["bm_interaction_profile"]
    assert bs.covalent_bm_set(prof) == {"1"}
    assert nh.covalent_bm_ids(prof) == ["1"]                  # Step 5.5 and Step 6.1 agree
    assert nh.row_has_covalent_bond(pd.Series(cov))


def test_zero_count_covalent_is_ignored():
    prof = {"1": {"by_entity": {"1": {"covalent": 0, "hbond": 2}}}}
    assert bs.covalent_bm_set(prof) == set() and nh.covalent_bm_ids(prof) == []
