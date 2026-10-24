"""
Tests for scripts/designed_chemistry.py — the three-term scope rule.

The substructure term is a published scope decision, so it is tested against a
named reference panel: every compound class the rule is meant to exclude, and
every class it must not touch.  A regression here changes which compounds the
manuscript's chemistry statistics are about.

No network calls.
"""

import json

import pandas as pd
import pytest

from scripts import designed_chemistry as dc

rdkit_only = pytest.mark.skipif(not dc.HAVE_RDKIT, reason="RDKit not installed")


# ---------------------------------------------------------------------------
# Reference panel
# ---------------------------------------------------------------------------

# (label, SMILES, should_be_excluded_by_term_3)
PANEL = [
    # --- must be caught: prenyl / isoprenoid ---------------------------------
    ("FAR farnesyl",      r"CC(C)=CCC\C(C)=C\CC\C(C)=C\CO",                True),
    ("GER geranyl",       r"CC(C)=CCC\C(C)=C\CO",                          True),
    ("squalene",          "CC(C)=CCCC(C)=CCCC(C)=CCCC=C(C)CCC=C(C)CCC=C(C)C", True),
    # --- must be caught: polyene --------------------------------------------
    ("BCR beta-carotene",
     "CC1=C(C(CCC1)(C)C)/C=C/C(=C/C=C/C(=C/C=C/C=C(C)/C=C/C=C(C)/C=C/C2=C(CCCC2(C)C)C)/C)/C",
     True),
    ("REA retinal",
     "CC1=C(C(CCC1)(C)C)/C=C/C(=C/C=C/C(=C/C=O)/C)/C",                     True),
    # --- must be caught: tetrapyrrole ---------------------------------------
    ("HEM heme, metal-free",
     "CC1=C(CCC(=O)O)C2=CC3=NC(=CC4=C(C)C(C=C)=C(N4)C=C5N=C(C=C1N2)C(C)=C5CCC(=O)O)C(C=C)=C3C",
     True),
    ("CLA chlorin core",
     "CCC1=C(C)C2=NC1=CC1=C(C)C(C=C)=C(N1)C=C1N=C(C=C3N=C2C(C)C3CCC(=O)O)C(C)=C1C",
     True),
    # --- must NOT be caught: the degrader chemistry this resource is about ---
    ("thalidomide",       "O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1",           False),
    ("lenalidomide",      "NC1=CC=CC2=C1CN(C3CCC(=O)NC3=O)C2=O",           False),
    ("pomalidomide",      "NC1=CC=CC2=C1C(=O)N(C1CCC(=O)NC1=O)C2=O",       False),
    ("VHL ligand",
     "CC(C)(C)[C@H](NC(=O)C)C(=O)N1C[C@H](O)C[C@H]1C(=O)NCc1ccc(cc1)-c1scnc1C",
     False),
    ("PROTAC-like",
     "O=C1CCC(N2C(=O)c3ccc(NCCOCCOCCNC(=O)c4ccccc4)cc3C2=O)C(=O)N1",      False),
    # --- must NOT be caught: common cofactors handled by terms 1 and 2 ------
    ("ATP",
     "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O",
     False),
    ("NAG",               "CC(=O)N[C@@H]1[C@@H](O)[C@H](O)[C@@H](CO)O[C@H]1O", False),
    ("flavin-like",
     "Cc1cc2nc3c(=O)[nH]c(=O)nc-3n(C[C@H](O)[C@H](O)[C@H](O)COP(=O)(O)O)c2cc1C",
     False),
    ("biotin",            "O=C1N[C@@H]2CS[C@@H](CCCCC(=O)O)[C@@H]2N1",     False),
    # --- must NOT be caught: lipids and steroids (terms 1 and 2 own these) ---
    ("palmitate",         "CCCCCCCCCCCCCCCC(=O)O",                         False),
    ("cholesterol",
     "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C",
     False),
    ("vitamin D3",
     r"C[C@H](CCCC(C)C)[C@H]1CC[C@H]2/C(=C\C=C3/C[C@@H](O)CCC3=C)/CCC[C@]12C",
     False),
    # --- must NOT be caught: conjugated natural products that ARE drug-like -
    ("resveratrol",       "Oc1ccc(/C=C/c2cc(O)cc(O)c2)cc1",                False),
    ("curcumin",
     "COc1cc(/C=C/C(=O)CC(=O)/C=C/c2ccc(O)c(OC)c2)ccc1O",                  False),
    ("warfarin",          "CC(=O)CC(c1ccccc1)c1c(O)c2ccccc2oc1=O",         False),
    # --- must NOT be caught: short conjugation and Kekule aromatics ---------
    ("cyclohexa-1,3-diene", "C1=CCCC=C1",                                  False),
    ("naphthalene, Kekule", "C1=CC2=CC=CC=C2C=C1",                         False),
    ("single prenyl group", "CC(C)=CCO",                                   False),
]


@rdkit_only
@pytest.mark.parametrize("label,smiles,expect", PANEL,
                         ids=[p[0] for p in PANEL])
def test_reference_panel(label, smiles, expect):
    v = dc.classify_substructure(smiles)
    assert v.parse_ok, f"{label}: SMILES failed to parse"
    assert v.matched is expect, (
        f"{label}: expected excluded={expect}, got {v.matched} "
        f"(counts {dict(v.counts)})"
    )


@rdkit_only
def test_farnesyl_is_caught_by_the_prenyl_term_specifically():
    """The whole point of term 3: FAR survived terms 1 and 2 and topped the
    'most versatile designed compound' ranking."""
    v = dc.classify_substructure(r"CC(C)=CCC\C(C)=C\CC\C(C)=C\CO")
    assert "prenyl" in v.terms
    assert v.counts["prenyl"] >= 2


@rdkit_only
def test_carotene_is_caught_by_the_polyene_term_specifically():
    v = dc.classify_substructure(
        "CC1=C(C(CCC1)(C)C)/C=C/C(=C/C=C/C(=C/C=C/C=C(C)/C=C/C=C(C)/C=C/C2=C(CCCC2(C)C)C)/C)/C"
    )
    assert "polyene" in v.terms


@rdkit_only
def test_heme_is_caught_by_the_tetrapyrrole_term_specifically():
    v = dc.classify_substructure(
        "CC1=C(CCC(=O)O)C2=CC3=NC(=CC4=C(C)C(C=C)=C(N4)C=C5N=C(C=C1N2)C(C)=C5CCC(=O)O)C(C=C)=C3C"
    )
    assert "tetrapyrrole" in v.terms


@rdkit_only
def test_single_prenyl_substituent_is_retained():
    """A threshold of two isoprene units is deliberate: one prenyl group on a
    drug-like scaffold is a legitimate medicinal-chemistry motif."""
    v = dc.classify_substructure("CC(C)=CCOc1ccc(cc1)C(=O)NC1CCNCC1")
    assert not v.matched


# ---------------------------------------------------------------------------
# Parse failures must not exclude
# ---------------------------------------------------------------------------

@rdkit_only
@pytest.mark.parametrize("bad", [None, "", "   ", "not-a-smiles", "C1CC"])
def test_unparsable_smiles_is_not_an_exclusion(bad):
    v = dc.classify_substructure(bad)
    assert v.matched is False
    assert v.parse_ok is False
    assert v.reason == "smiles_unparsable"


# ---------------------------------------------------------------------------
# classify_many
# ---------------------------------------------------------------------------

def test_classify_many_shapes_and_columns():
    out = dc.classify_many({
        "FAR": r"CC(C)=CCC\C(C)=C\CC\C(C)=C\CO",
        "TLD": "O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1",
    })
    assert list(out.index) == ["FAR", "TLD"]
    assert out.at["FAR", "excluded_by_substructure"]
    assert not out.at["TLD", "excluded_by_substructure"]
    for rule in dc.SUBSTRUCTURE_RULES:
        assert f"n_{rule.name}" in out.columns


# ---------------------------------------------------------------------------
# The full three-term union
# ---------------------------------------------------------------------------

def _tiny_inputs():
    ccds = ["FAR", "TLD", "NAG", "BTB", "CLA"]
    ligand_class = {
        "FAR": "unclassified",      # invisible to term 1
        "TLD": "other (classified)",
        "NAG": "saccharide",        # term 1 fires
        "BTB": "unclassified",
        "CLA": "cofactor",          # term 1 fires
    }
    frequency = {
        "FAR": 4,                   # invisible to term 2
        "TLD": 30,
        "NAG": 23400,               # term 2 fires
        "BTB": 491,                 # term 2 fires
        "CLA": 468,
    }
    smiles = {
        "FAR": r"CC(C)=CCC\C(C)=C\CC\C(C)=C\CO",      # term 3 fires
        "TLD": "O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1",
        "NAG": "CC(=O)N[C@@H]1[C@@H](O)[C@H](O)[C@@H](CO)O[C@H]1O",
        "BTB": "OCC(CO)(CO)N",
        "CLA": "CCC1=C(C)C2=NC1=CC1=C(C)C(C=C)=C(N1)C=C1N=C(C=C3N=C2C(C)C3CCC(=O)O)C(C)=C1C",
    }
    return ccds, ligand_class, frequency, smiles


@rdkit_only
def test_three_term_union_closes_the_farnesyl_hole():
    ccds, lc, freq, smi = _tiny_inputs()
    frame, rule = dc.apply_scope_rule(ccds, lc, freq, smi)
    far = frame.loc["FAR"]
    assert not far["excluded_by_class"]       # term 1 misses it
    assert not far["excluded_by_frequency"]   # term 2 misses it
    assert far["excluded_by_substructure"]    # term 3 catches it
    assert not far["is_designed_chemistry"]
    assert rule["n_excluded_by_substructure_only"] >= 1


def test_designed_compound_survives_all_three_terms():
    ccds, lc, freq, smi = _tiny_inputs()
    frame, _ = dc.apply_scope_rule(ccds, lc, freq, smi)
    assert frame.at["TLD", "is_designed_chemistry"]


def test_exclusion_reason_names_every_term_that_fired():
    ccds, lc, freq, smi = _tiny_inputs()
    frame, _ = dc.apply_scope_rule(ccds, lc, freq, smi)
    assert "class:saccharide" in frame.at["NAG", "exclusion_reason"]
    assert "frequency:23400" in frame.at["NAG", "exclusion_reason"]
    assert "substructure:prenyl" in frame.at["FAR", "exclusion_reason"]


def test_two_term_fallback_when_no_smiles_supplied():
    """Degrade deliberately, and say so in the rule record."""
    ccds, lc, freq, _ = _tiny_inputs()
    frame, rule = dc.apply_scope_rule(ccds, lc, freq, smiles=None)
    assert rule["substructure_term_applied"] is False
    assert "substructure" not in rule["rule"]
    assert "NOT applied" in rule["substructure_term_note"]
    # FAR now survives, which is the behaviour the old build had.
    assert frame.at["FAR", "is_designed_chemistry"]


def test_rule_json_is_serialisable_and_self_documenting(tmp_path):
    ccds, lc, freq, smi = _tiny_inputs()
    _, rule = dc.apply_scope_rule(ccds, lc, freq, smi)
    path = tmp_path / "rule.json"
    dc.write_rule_json(rule, str(path))
    loaded = json.loads(path.read_text())
    assert loaded["substructure_term_applied"] is True
    assert loaded["rdkit_available"] is True
    names = {r["name"] for r in loaded["substructure_rules"]}
    assert names == {"prenyl", "polyene", "tetrapyrrole"}
    # Every rule carries its rationale, so a caption can quote it.
    assert all(r["rationale"] for r in loaded["substructure_rules"])


def test_scope_report_mentions_the_substructure_only_compounds():
    ccds, lc, freq, smi = _tiny_inputs()
    frame, rule = dc.apply_scope_rule(ccds, lc, freq, smi)
    txt = dc.format_scope_report(frame, rule)
    assert "by substructure" in txt
    assert "caught ONLY here" in txt
    assert "FAR" in txt


@rdkit_only
def test_all_declared_smarts_compile():
    for rule in dc.SUBSTRUCTURE_RULES:
        for sma in rule.smarts:
            from rdkit import Chem
            assert Chem.MolFromSmarts(sma) is not None, sma
