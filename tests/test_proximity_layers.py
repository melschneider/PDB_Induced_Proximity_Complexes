"""Tests for scripts/proximity_layers.py: the reading of the scope verdict into layers."""
import numpy as np
import pandas as pd
import pytest

from scripts import proximity_layers as pl


def _verdicts():
    rows = {
        # in scope: designed, whatever its class or families say
        "A1ACI": dict(ligand_class="unclassified", substructure_terms="", is_designed_chemistry=True,
                      excluded_by_list=False),
        "RAP": dict(ligand_class="other (classified)", substructure_terms="",
                    is_designed_chemistry=True, excluded_by_list=False),
        # additives: named detergent list, detergent family, polyether family
        "CPS": dict(ligand_class="lipid", substructure_terms="", is_designed_chemistry=False,
                    excluded_by_list=True),
        "LMT": dict(ligand_class="saccharide", substructure_terms="detergent",
                    is_designed_chemistry=False, excluded_by_list=False),
        "12P": dict(ligand_class="unclassified", substructure_terms="polyether",
                    is_designed_chemistry=False, excluded_by_list=False),
        # endogenous: by class and by family, each family once
        "CLA": dict(ligand_class="unclassified", substructure_terms="tetrapyrrole;prenyl;acyl_lipid",
                    is_designed_chemistry=False, excluded_by_list=False),
        "SF4": dict(ligand_class="unclassified", substructure_terms="metal_cluster",
                    is_designed_chemistry=False, excluded_by_list=False),
        "BCR": dict(ligand_class="lipid", substructure_terms="polyene",
                    is_designed_chemistry=False, excluded_by_list=False),
        "CDL": dict(ligand_class="unclassified", substructure_terms="acyl_lipid;glycerolipid",
                    is_designed_chemistry=False, excluded_by_list=False),
        "NAG": dict(ligand_class="saccharide", substructure_terms="",
                    is_designed_chemistry=False, excluded_by_list=False),
        "ATP": dict(ligand_class="cofactor", substructure_terms="",
                    is_designed_chemistry=False, excluded_by_list=False),
        # recurrent: frequency alone, nothing says what it is
        "MES": dict(ligand_class="unclassified", substructure_terms="",
                    is_designed_chemistry=False, excluded_by_list=False),
    }
    return pd.DataFrame(rows).T


def test_layers_follow_the_scope_verdict_first():
    lt = pl.layer_table(_verdicts())
    assert lt.loc["A1ACI", "layer"] == "designed"
    assert lt.loc["RAP", "layer"] == "designed"
    # a designed compound never gets an endogenous family
    assert pd.isna(lt.loc["RAP", "family"])


@pytest.mark.parametrize("ccd", ["CPS", "LMT", "12P"])
def test_additives_are_not_endogenous(ccd):
    # LMT is class saccharide and CPS class lipid: the additive test must come first
    assert pl.layer_table(_verdicts()).loc[ccd, "layer"] == "additive"


@pytest.mark.parametrize("ccd,family", [("CLA", "tetrapyrrole"), ("SF4", "metal cluster"),
                                        ("BCR", "isoprenoid"), ("CDL", "lipid"),
                                        ("NAG", "glycan"), ("ATP", "cofactor")])
def test_endogenous_families_first_match(ccd, family):
    lt = pl.layer_table(_verdicts())
    assert lt.loc[ccd, "layer"] == "endogenous"
    assert lt.loc[ccd, "family"] == family


def test_frequency_only_is_recurrent_not_endogenous():
    assert pl.layer_table(_verdicts()).loc["MES", "layer"] == "recurrent"


def test_substructure_families_parsing():
    assert pl.substructure_families("acyl_lipid; glycerolipid") == {"acyl_lipid", "glycerolipid"}
    assert pl.substructure_families(None) == frozenset()
    assert pl.substructure_families(np.nan) == frozenset()
    assert pl.substructure_families("") == frozenset()
    assert pl.substructure_families(["glycan"]) == {"glycan"}


def test_every_natural_family_maps_to_a_named_family():
    # the module docstring promises the two lists agree
    covered = set().union(*(f for _, f, _ in pl.ENDOGENOUS_FAMILY_ORDER))
    assert pl.NATURAL_FAMILIES <= covered
    covered_cls = set().union(*(c for _, _, c in pl.ENDOGENOUS_FAMILY_ORDER))
    assert pl.NATURAL_CLASSES <= covered_cls


def _molecules():
    return pd.DataFrame([
        dict(pdb_id="1aaa", bm_id="bm1", ccd_code="A1ACI", moa_call="glue_like", higher_order=False,
             subsets="small_glues"),
        dict(pdb_id="1aaa", bm_id="bm2", ccd_code="NAG", moa_call="glue_like", higher_order=False,
             subsets=""),
        dict(pdb_id="2bbb", bm_id="bm1", ccd_code="CLA", moa_call="bivalent_like", higher_order=True,
             subsets=""),
        dict(pdb_id="2bbb", bm_id="bm2", ccd_code="CLA", moa_call="glue_like", higher_order=False,
             subsets=""),
        dict(pdb_id="3ccc", bm_id="bm1", ccd_code="LMT", moa_call="glue_like", higher_order=False,
             subsets=""),
        dict(pdb_id="4ddd", bm_id="bm1", ccd_code="ZZZ", moa_call="ambiguous", higher_order=False,
             subsets=""),
    ])


def test_entries_by_layer_counts_entries_and_only():
    mol = pl.label_molecules(_molecules(), pl.layer_table(_verdicts()))
    t = pl.entries_by_layer(mol)
    assert t.loc["designed", "entries"] == 1 and t.loc["designed", "only"] == 0
    assert t.loc["endogenous", "entries"] == 2          # 1aaa (NAG) and 2bbb (CLA)
    assert t.loc["endogenous", "only"] == 1             # 2bbb
    assert t.loc["endogenous", "molecules"] == 3
    assert t.loc["endogenous", "compounds"] == 2
    assert t.loc["additive", "only"] == 1
    assert t.loc["unknown", "entries"] == 1             # ZZZ is not in the verdict table


def test_endogenous_by_family_higher_order():
    mol = pl.label_molecules(_molecules(), pl.layer_table(_verdicts()))
    t = pl.endogenous_by_family(mol)
    assert t.loc["tetrapyrrole", "entries"] == 1
    assert t.loc["tetrapyrrole", "entries_higher_order"] == 1
    assert t.loc["glycan", "entries_higher_order"] == 0
    assert t.loc["cofactor", "entries"] == 0            # every family is listed


def test_per_molecule_asymmetry_reads_list_and_dict():
    df = pd.DataFrame({"pdb_id": ["1aaa", "2bbb", "3ccc"], "moa_per_bm": [
        [{"bm_id": "bm1", "ccd_code": "A1ACI", "n_hbond_a": 9, "n_hbond_b": 2,
          "hbond_asymmetry": 7 / 11, "engaged_asymmetry": 0.357}],
        {"bm1": {"bm_id": "bm1", "ccd_code": "CLA", "n_hbond_a": 0, "n_hbond_b": 0,
                 "hbond_asymmetry": None, "engaged_asymmetry": 0.1}},
        None]})
    t = pl.per_molecule_asymmetry(df)
    assert len(t) == 2
    assert t.loc[0, "hbond_asymmetry"] == pytest.approx(7 / 11)
    assert pd.isna(t.loc[1, "hbond_asymmetry"])


def test_compound_medians_one_value_per_compound():
    v = pd.DataFrame({"ccd_code": ["CLA", "CLA", "CLA", "A1ACI"],
                      "layer": ["endogenous"] * 3 + ["designed"],
                      "family": ["tetrapyrrole"] * 3 + [None],
                      "hbond_asymmetry": [0.2, 0.4, np.nan, 0.9]})
    m = pl.compound_medians(v, "hbond_asymmetry").set_index("ccd_code")
    assert m.loc["CLA", "hbond_asymmetry"] == pytest.approx(0.3)
    assert m.loc["CLA", "n_molecules"] == 2
    assert m.loc["A1ACI", "n_molecules"] == 1


def test_named_compounds_lists_absent_codes():
    mol = pl.label_molecules(_molecules(), pl.layer_table(_verdicts()))
    t = pl.named_compounds(["RAP", "A1ACI", "XXX"], _verdicts(), mol, {"RAP": "rapamycin"})
    t = t.set_index("ccd_code")
    assert t.loc["RAP", "in_build"] and t.loc["RAP", "entries"] == 0
    assert t.loc["A1ACI", "subsets"] == "small_glues"
    assert not t.loc["XXX", "in_build"] and t.loc["XXX", "designed_scope"] is None
