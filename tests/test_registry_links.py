"""
Tests for scripts/registry_links.py — the registry-linked entry subset.

The load-bearing test is the scope one: a registry link alone must never admit an
entry, because DrugBank, ClinicalTrials and SureChEMBL list NAG, ATP, NAD, citrate,
MES and HEPES. If that test failed, the "designed medicinal chemistry" curve would
be the PDB's cofactor inventory.

No network calls.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import registry_links as rl  # noqa: E402


def _links(*resources):
    return json.dumps([{"resource": r, "resource_id": f"id-{i}"}
                       for i, r in enumerate(resources)])


# ── parse_cross_links ────────────────────────────────────────────────────────

def test_parse_json_string():
    assert rl.parse_cross_links(_links("PubChem", "DrugBank", "PubChem")) == {"PubChem", "DrugBank"}


def test_parse_list_of_dicts():
    assert rl.parse_cross_links([{"resource": "SureChEMBL"}]) == {"SureChEMBL"}


@pytest.mark.parametrize("value", [None, float("nan"), "", "not json", "[]", "{}", 42,
                                   [{"resource_id": "x"}], [{"resource": ""}], ["DrugBank"]])
def test_parse_unreadable_is_empty(value):
    assert rl.parse_cross_links(value) == frozenset()


# ── tiers ────────────────────────────────────────────────────────────────────

def test_drug_tier_is_inside_registry_tier():
    assert set(rl.REGISTRY_TIERS["drug"]) < set(rl.REGISTRY_TIERS["registry"])


def test_pubchem_is_not_a_tier_resource():
    for wanted in rl.REGISTRY_TIERS.values():
        assert "PubChem" not in wanted


def test_tiers_hold_the_six_chosen_resources():
    assert set(rl.REGISTRY_TIERS["drug"]) == {"DrugBank", "ClinicalTrials", "DrugCentral"}
    assert set(rl.REGISTRY_TIERS["registry"]) == {
        "SureChEMBL", "Probes And Drugs", "DrugBank", "ClinicalTrials", "DrugCentral", "ChEMBL"}


def test_chembl_admits_to_registry_tier_only(designed):
    df = pd.DataFrame({"pdb_id": ["c1"], "deposition_year": [2022],
                       "valid_shared_ligands": [{"2": "RRC"}]})
    res = {"RRC": frozenset({"ChEMBL", "PubChem"})}
    f = rl.entry_registry_flags(df, res, designed).iloc[0]
    assert f["registry"] and not f["drug"]


# ── entry_registry_flags ─────────────────────────────────────────────────────

@pytest.fixture
def resources():
    return {
        "ATP": frozenset({"DrugBank", "ClinicalTrials", "SureChEMBL", "PubChem"}),  # out of scope
        "RRC": frozenset({"SureChEMBL", "PubChem"}),                                # patent only
        "EF2": frozenset({"DrugBank", "PubChem"}),                                  # drug tier
        "A1X": frozenset({"PubChem"}),                                              # PubChem only
        "NEW": frozenset(),                                                         # no links
    }


@pytest.fixture
def designed():
    scope = {"RRC", "EF2", "A1X", "NEW"}
    return lambda c: c in scope


@pytest.fixture
def df_all():
    return pd.DataFrame({
        "pdb_id": ["e1", "e2", "e3", "e4", "e5", "e6", "e7"],
        "deposition_year": [2010, 2010, 2020, "Unknown", 2020, 2020, None],
        "valid_shared_ligands": [
            {"2": "ATP"},                 # e1: linked, but out of scope -> not counted
            {"2": "RRC", "3": "ATP"},     # e2: registry via RRC
            {"2": "EF2"},                 # e3: drug (and registry)
            {"2": "EF2"},                 # e4: unknown year
            {"2": "A1X"},                 # e5: designed, PubChem only
            None,                         # e6: no bridging dict
            {"2": "NEW", "3": "NEW"},     # e7: designed, no links, no year
        ],
    })


def test_out_of_scope_link_is_not_counted(df_all, resources, designed):
    f = rl.entry_registry_flags(df_all, resources, designed).set_index("pdb_id")
    assert not f.loc["e1", "designed"]
    assert not f.loc["e1", "drug"] and not f.loc["e1", "registry"]


def test_tier_membership(df_all, resources, designed):
    f = rl.entry_registry_flags(df_all, resources, designed).set_index("pdb_id")
    assert f.loc["e2", "registry"] and not f.loc["e2", "drug"]
    assert f.loc["e2", "registry_ccds"] == ("RRC",)        # ATP is not credited
    assert f.loc["e3", "drug"] and f.loc["e3", "registry"]
    assert f.loc["e5", "designed"] and not f.loc["e5", "registry"]   # PubChem alone is not enough
    assert f.loc["e7", "designed"] and not f.loc["e7", "registry"]


def test_drug_implies_registry(df_all, resources, designed):
    f = rl.entry_registry_flags(df_all, resources, designed)
    assert (~f["drug"] | f["registry"]).all()


def test_missing_ligand_dict_and_duplicates(df_all, resources, designed):
    f = rl.entry_registry_flags(df_all, resources, designed).set_index("pdb_id")
    assert f.loc["e6", "bridging_ccds"] == () and not f.loc["e6", "designed"]
    assert f.loc["e7", "bridging_ccds"] == ("NEW",)        # de-duplicated


def test_year_coercion(df_all, resources, designed):
    f = rl.entry_registry_flags(df_all, resources, designed).set_index("pdb_id")
    assert f.loc["e2", "deposition_year"] == 2010
    assert f.loc["e4", "deposition_year"] is None or pd.isna(f.loc["e4", "deposition_year"])


def test_compound_without_resources_entry(df_all, designed):
    f = rl.entry_registry_flags(df_all, {}, designed)
    assert not f["registry"].any() and f["designed"].sum() == 5


# ── yearly_counts ────────────────────────────────────────────────────────────

def test_yearly_counts(df_all, resources, designed):
    f = rl.entry_registry_flags(df_all, resources, designed)
    y = rl.yearly_counts(f)
    assert list(y.index) == [2010, 2020]                   # unknown years dropped
    assert y.loc[2010, "n_all"] == 2 and y.loc[2010, "n_designed"] == 1
    assert y.loc[2010, "n_registry"] == 1 and y.loc[2010, "n_drug"] == 0
    assert y.loc[2020, "n_all"] == 3 and y.loc[2020, "n_designed"] == 2
    assert y.loc[2020, "n_drug"] == 1 and y.loc[2020, "n_registry"] == 1
    assert y.loc[2020, "share_registry"] == pytest.approx(0.5)
    assert y.loc[2010, "share_drug"] == pytest.approx(0.0)


def test_share_is_nan_without_designed_entries(resources):
    df = pd.DataFrame({"pdb_id": ["a"], "deposition_year": [2001],
                       "valid_shared_ligands": [{"1": "ATP"}]})
    y = rl.yearly_counts(rl.entry_registry_flags(df, resources, lambda c: False))
    assert y.loc[2001, "n_designed"] == 0 and math.isnan(y.loc[2001, "share_registry"])


# ── compounds_driving / link_rate_by_tier ────────────────────────────────────

def test_compounds_driving(df_all, resources, designed):
    f = rl.entry_registry_flags(df_all, resources, designed)
    d = rl.compounds_driving(f, "registry", resources, {"EF2": "S-thalidomide"})
    assert d.set_index("ccd").loc["EF2", "n_entries"] == 2
    assert d.set_index("ccd").loc["EF2", "compound_name"] == "S-thalidomide"
    assert d.set_index("ccd").loc["RRC", "resources"] == "SureChEMBL"
    assert "ATP" not in set(d["ccd"])


def test_link_rate_by_tier(resources):
    r = rl.link_rate_by_tier(resources, ["RRC", "EF2", "A1X", "NEW"])
    assert r["registry"] == pytest.approx(0.5)
    assert r["drug"] == pytest.approx(0.25)
    assert r["PubChem"] == pytest.approx(0.75)
    assert rl.link_rate_by_tier(resources, []).empty


# ── pipeline labels: compound_tier / annotate_registry_tier ──────────────────

def test_compound_tier_strictest_and_scope():
    assert rl.compound_tier(frozenset({"DrugBank", "SureChEMBL"}), True) == "drug"
    assert rl.compound_tier(frozenset({"ChEMBL"}), True) == "registry"
    assert rl.compound_tier(frozenset({"PubChem"}), True) is None
    assert rl.compound_tier(frozenset({"DrugBank"}), False) is None      # link alone never admits


def test_compound_tiers(resources, designed):
    t = rl.compound_tiers(["ATP", "RRC", "EF2", "A1X", "NEW", "XXX"], resources, designed)
    assert t == {"ATP": None, "RRC": "registry", "EF2": "drug", "A1X": None, "NEW": None, "XXX": None}


def test_annotate_registry_tier(df_all, resources, designed):
    tiers = rl.compound_tiers(["ATP", "RRC", "EF2", "A1X", "NEW"], resources, designed)
    a = rl.annotate_registry_tier(df_all, tiers, ccd_column="valid_shared_ligands").set_index("pdb_id")
    assert a.loc["e1", "registry_tier"] is None                 # ATP: out of scope
    assert a.loc["e2", "registry_tier"] == "registry" and a.loc["e2", "registry_ccds"] == ("RRC",)
    assert a.loc["e3", "registry_tier"] == "drug"
    assert a.loc["e5", "registry_tier"] is None and a.loc["e6", "registry_ccds"] == ()
    assert "registry_tier" not in df_all.columns                # copy=True leaves the input alone


def test_strictest_tier_wins_on_a_mixed_entry(resources, designed):
    df = pd.DataFrame({"pdb_id": ["m"], "deposition_year": [2020],
                       "valid_ligand_entity_to_id": [{"2": "RRC", "3": "EF2"}]})
    tiers = rl.compound_tiers(["RRC", "EF2"], resources, designed)
    a = rl.annotate_registry_tier(df, tiers).iloc[0]
    assert a["registry_tier"] == "drug" and a["registry_ccds"] == ("EF2", "RRC")


def test_tier_entry_counts_are_inclusive(df_all, resources, designed):
    tiers = rl.compound_tiers(["ATP", "RRC", "EF2", "A1X", "NEW"], resources, designed)
    a = rl.annotate_registry_tier(df_all, tiers, ccd_column="valid_shared_ligands")
    assert rl.tier_entry_counts(a) == {"drug": 2, "registry": 3, "none": 4}


def test_reading_the_columns_equals_computing_from_links(df_all, resources, designed):
    tiers = rl.compound_tiers(["ATP", "RRC", "EF2", "A1X", "NEW"], resources, designed)
    a = rl.annotate_registry_tier(df_all, tiers, ccd_column="valid_shared_ligands")
    from_cols = rl.flags_from_registry_columns(a, tiers, designed, ccd_column="valid_shared_ligands")
    from_links = rl.entry_registry_flags(df_all, resources, designed)
    cols = ["pdb_id", "designed", "drug", "registry", "drug_ccds", "registry_ccds"]
    pd.testing.assert_frame_equal(from_cols[cols], from_links[cols])
