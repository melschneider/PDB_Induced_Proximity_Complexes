"""The named-lipid list of the scope rule (2026-12-03; assumptions.md §45)."""

import pandas as pd

from scripts import designed_chemistry as dc
from scripts import proximity_layers as pl

A1JAX = "CC1CCC2(OC1)OC1CC3C4CCC5CC(O)CCC5(C)C4CCC3(C)C1C2C"   # stand-in steroid skeleton, not the CCD structure
HXG = "CCCCCC(=O)OCC(COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCC"  # 1,2-dihexanoyl-sn-glycero-3-PC


def test_both_codes_are_listed_with_a_reason():
    assert set(dc.NAMED_LIPIDS) == {"A1JAX", "HXG"}
    assert all(dc.NAMED_LIPIDS.values())


def test_named_lipids_leave_the_designed_scope():
    frame, rule = dc.apply_scope_rule(
        ["A1JAX", "HXG", "CBO"],
        ligand_class={"A1JAX": "other (classified)", "HXG": "unclassified",
                      "CBO": "other (classified)"},
        frequency={"A1JAX": 6, "HXG": 2, "CBO": 3},
        smiles={"A1JAX": A1JAX, "HXG": HXG, "CBO": None})
    assert not frame.at["A1JAX", "is_designed_chemistry"]
    assert not frame.at["HXG", "is_designed_chemistry"]
    assert frame.at["CBO", "is_designed_chemistry"]
    assert frame.at["HXG", "excluded_by_named_lipid"] and not frame.at["HXG", "excluded_by_list"]
    assert "list:lipid" in frame.at["A1JAX", "exclusion_reason"]
    assert rule["n_excluded_by_named_lipid"] == 2
    assert "not a named lipid" in rule["rule"]


def test_hxg_is_too_short_for_the_glycerolipid_family():
    """Why HXG needs the list: its hexanoyl tails are below GLYCEROLIPID_MIN_TAIL."""
    frame, _ = dc.apply_scope_rule(["HXG"], smiles={"HXG": HXG}, named_lipids=None)
    assert frame.at["HXG", "is_designed_chemistry"]
    assert dc.GLYCEROLIPID_MIN_TAIL > 6


def test_disabling_the_list_restores_the_previous_verdict():
    frame, rule = dc.apply_scope_rule(["A1JAX"], ligand_class={"A1JAX": "other (classified)"},
                                      frequency={"A1JAX": 6}, named_lipids=None)
    assert frame.at["A1JAX", "is_designed_chemistry"]
    assert "not a named lipid" not in rule["rule"]


def test_a_named_lipid_is_an_endogenous_lipid_not_an_additive():
    row = {"is_designed_chemistry": False, "excluded_by_list": False,
           "excluded_by_named_lipid": True, "ligand_class": "other (classified)",
           "substructure_terms": ""}
    assert pl.compound_layer(row) == "endogenous"
    assert pl.endogenous_family(row) == "lipid"
    detergent = dict(row, excluded_by_named_lipid=False, excluded_by_list=True)
    assert pl.compound_layer(detergent) == "additive"


def test_old_verdict_tables_without_the_column_still_read():
    row = {"is_designed_chemistry": False, "excluded_by_list": False,
           "ligand_class": "unclassified", "substructure_terms": "", "frequency_in_pdb": 99}
    assert pl.compound_layer(row) == "recurrent"


def test_report_names_the_listed_lipids():
    frame, rule = dc.apply_scope_rule(["HXG"], ligand_class={"HXG": "unclassified"},
                                      frequency={"HXG": 2})
    text = dc.format_scope_report(frame, rule)
    assert "named-lipid list" in text and "HXG" in text
