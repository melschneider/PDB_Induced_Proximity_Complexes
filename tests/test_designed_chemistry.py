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
    # --- must be caught: oligosaccharide (three or more joined sugar rings) ---
    ("chitotriose",
     "CC(=O)N[C@@H]1[C@@H](O[C@H]2[C@H](O)[C@@H](NC(C)=O)[C@@H](O[C@H]3[C@H](O)[C@@H](NC(C)=O)[C@@H](O)O[C@@H]3CO)O[C@@H]2CO)[C@H](O)[C@@H](CO)O[C@H]1O",
     True),
    ("maltotriose",
     "OC[C@H]1O[C@H](O[C@H]2[C@H](O)[C@@H](O)[C@H](O[C@H]3[C@H](O)[C@@H](O)[C@@H](O)O[C@@H]3CO)O[C@@H]2CO)[C@H](O)[C@@H](O)[C@@H]1O",
     True),
    # --- must be caught: detergent polyether -----------------------------------
    ("Triton-like detergent, 30 ethoxy units",
     "CC(C)(C)CC(C)(C)c1ccc(O" + "CCO" * 30 + ")cc1", True),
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
    # --- must NOT be caught: PROTAC-type linkers and short peptidic ligands ----
    ("PROTAC with an 8-unit PEG linker",
     "O=C1CCC(N2C(=O)c3ccc(NCC" + "OCC" * 8 + "NC(=O)c4ccccc4)cc3C2=O)C(=O)N1", False),
    ("heptapeptide (Ala)7: labelled, never excluded",
     "N" + "C(C)C(=O)N" * 6 + "C(C)C(=O)O", False),
    # --- must NOT be caught: one or two sugars ------------------------------
    ("lactose, a disaccharide",
     "OC[C@H]1O[C@@H](O[C@H]2[C@H](O)[C@@H](O)[C@@H](O)O[C@@H]2CO)[C@H](O)[C@@H](O)[C@H]1O",
     False),
    ("phlorizin, one sugar on an aglycone",
     "OC[C@H]1O[C@@H](Oc2cc(O)cc(O)c2C(=O)CCc2ccc(O)cc2)[C@H](O)[C@@H](O)[C@@H]1O",
     False),
    ("tetrahydropyran amide", "O=C(NC1CCOCC1)c1ccccc1", False),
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
    assert names == {"prenyl", "polyene", "glycan", "polyether", "acyl_lipid", "glycerolipid", "detergent",
                     "metal_cluster", "tetrapyrrole"}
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


# ---------------------------------------------------------------------------
# The glycan family: the unclassified, rare oligosaccharide that terms 1 and 2 miss
# ---------------------------------------------------------------------------

MALTOTRIOSE = ("OC[C@H]1O[C@H](O[C@H]2[C@H](O)[C@@H](O)[C@H](O[C@H]3[C@H](O)[C@@H](O)"
               "[C@@H](O)O[C@@H]3CO)O[C@@H]2CO)[C@H](O)[C@@H](O)[C@@H]1O")


@rdkit_only
def test_an_unclassified_rare_oligosaccharide_is_closed_out_by_the_glycan_term():
    """The JSG case: ClassyFire has no record, the PDB frequency is low."""
    frame, rule = dc.apply_scope_rule(["JSG"], {"JSG": "unclassified"}, {"JSG": 16},
                                      {"JSG": MALTOTRIOSE})
    row = frame.loc["JSG"]
    assert not row["excluded_by_class"] and not row["excluded_by_frequency"]
    assert row["excluded_by_substructure"] and not row["is_designed_chemistry"]
    assert row["exclusion_reason"] == "substructure:glycan"
    assert rule["n_excluded_by_substructure_only"] == 1


@rdkit_only
def test_the_glycan_score_counts_joined_rings_not_rings():
    from rdkit import Chem
    assert dc._glycan_score(Chem.MolFromSmiles(MALTOTRIOSE)) == 3
    # two glucose units in one molecule, not joined through an oxygen: score 1
    two_apart = ("OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O.OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O")
    assert dc._glycan_score(Chem.MolFromSmiles(two_apart)) == 1
    assert dc._glycan_score(Chem.MolFromSmiles("c1ccccc1")) == 0


@rdkit_only
def test_a_ribose_in_a_nucleotide_is_one_sugar_not_a_glycan():
    from rdkit import Chem
    atp = "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O"
    assert dc._glycan_score(Chem.MolFromSmiles(atp)) == 1


@rdkit_only
def test_the_polyether_boundary_sits_between_a_linker_and_a_detergent():
    from rdkit import Chem
    prot = lambda n: "O=C1CCC(N2C(=O)c3ccc(NCC" + "OCC" * n + "NC(=O)c4ccccc4)cc3C2=O)C(=O)N1"
    assert dc._polyether_score(Chem.MolFromSmiles(prot(11))) == 11
    assert not dc.classify_substructure(prot(11)).matched
    assert dc.classify_substructure(prot(12)).terms == ("polyether",)


@rdkit_only
def test_peptide_bonds_are_counted_once_per_carbonyl():
    from rdkit import Chem
    for n, bonds in ((3, 2), (7, 6)):
        smi = "N" + "C(C)C(=O)N" * (n - 1) + "C(C)C(=O)O"
        assert dc._peptide_score(Chem.MolFromSmiles(smi)) == bonds
    vhl = "CC(C)(C)[C@H](NC(=O)C)C(=O)N1C[C@H](O)C[C@H]1C(=O)NCc1ccc(cc1)-c1scnc1C"
    assert dc._peptide_score(Chem.MolFromSmiles(vhl)) == 2


HEPTA = "N" + "C(C)C(=O)N" * 6 + "C(C)C(=O)O"
TRITON = "CC(C)(C)CC(C)(C)c1ccc(O" + "CCO" * 30 + ")cc1"


@rdkit_only
def test_a_peptide_is_labelled_and_stays_in_scope():
    """Unclassified and rare, like PEP: the label does not touch the verdict."""
    frame, rule = dc.apply_scope_rule(["PEP"], {"PEP": "unclassified"}, {"PEP": 5}, {"PEP": HEPTA})
    row = frame.loc["PEP"]
    assert bool(row["is_peptide"]) is True and row["n_peptide_bonds"] == 6
    assert row["is_designed_chemistry"] and row["exclusion_reason"] == ""
    assert rule["peptide_label_applied"] and rule["n_peptide"] == 1 and rule["n_peptide_in_scope"] == 1


@rdkit_only
def test_a_vhl_ligand_and_a_pentapeptide_are_not_peptides():
    vhl = "CC(C)(C)[C@H](NC(=O)C)C(=O)N1C[C@H](O)C[C@H]1C(=O)NCc1ccc(cc1)-c1scnc1C"
    penta = "N" + "C(C)C(=O)N" * 4 + "C(C)C(=O)O"
    frame, _ = dc.apply_scope_rule(["VHL", "PEN"], None, None, {"VHL": vhl, "PEN": penta})
    assert not frame["is_peptide"].astype(bool).any()


@rdkit_only
def test_the_detergent_is_excluded_not_labelled():
    frame, _ = dc.apply_scope_rule(["DR6"], {"DR6": "unclassified"}, {"DR6": 1}, {"DR6": TRITON})
    assert frame.at["DR6", "exclusion_reason"] == "substructure:polyether;detergent"
    assert not bool(frame.at["DR6", "is_peptide"])


def test_without_smiles_the_label_is_missing_not_false():
    frame, rule = dc.apply_scope_rule(["PEP"], {"PEP": "unclassified"}, {"PEP": 5}, smiles=None)
    assert frame.at["PEP", "is_peptide"] is None
    assert rule["peptide_label_applied"] is False
    assert "NOT computed" in dc.format_scope_report(frame, rule)


@rdkit_only
def test_an_unparsable_smiles_gives_a_missing_label():
    assert dc.peptide_label("not-a-smiles") == (None, None)
    assert dc.peptide_label(None) == (None, None)


@rdkit_only
def test_entries_are_flagged_from_their_bridging_compounds():
    frame, _ = dc.apply_scope_rule(["PEP", "TLD"], None, None,
                                   {"PEP": HEPTA, "TLD": "O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1"})
    df = pd.DataFrame({"valid_ligand_entity_to_id": [{"1": "PEP"}, {"1": "TLD"}, {"1": "TLD", "2": "PEP"}, None]})
    assert dc.entry_peptide_flag(df, frame).tolist() == [True, False, True, False]


def test_an_old_verdict_table_without_the_label_is_refused():
    old = pd.DataFrame({"is_designed_chemistry": [True]}, index=["X"])
    df = pd.DataFrame({"valid_ligand_entity_to_id": [{"1": "X"}]})
    with pytest.raises(KeyError, match="Step 5.6d"):
        dc.entry_peptide_flag(df, old)


# ---- 1->6 links and the SMILES that strict valence checking refuses (Step 5.6d review) ----
ISOMALTOTRIOSE = "OCC1OC(OCC2OC(OCC3OC(O)C(O)C(O)C3O)C(O)C(O)C2O)C(O)C(O)C1O"        # alpha-1,6
ISOMALTOSE = "OCC1OC(OCC2OC(O)C(O)C(O)C2O)C(O)C(O)C1O"


@rdkit_only
def test_one_to_six_linked_sugars_are_joined_through_the_hydroxymethyl_carbon():
    """The lipid-IZL case: ring-O-CH2-ring links were not counted, so a glycolipid with four
    pyranoses in a 1->6 chain scored 1 and passed all three terms."""
    from rdkit import Chem
    assert dc._glycan_score(Chem.MolFromSmiles(ISOMALTOTRIOSE)) == 3
    assert dc._glycan_score(Chem.MolFromSmiles(ISOMALTOSE)) == 2          # a disaccharide stays in scope
    assert dc.classify_substructure(ISOMALTOTRIOSE).terms == ("glycan",)
    assert not dc.classify_substructure(ISOMALTOSE).matched


@rdkit_only
def test_a_hydroxymethyl_on_one_sugar_does_not_join_an_unrelated_ring():
    from rdkit import Chem
    # glucose 6-O-benzyl ether: the CH2 belongs to the ring, the benzene is not a sugar
    assert dc._glycan_score(Chem.MolFromSmiles("OC1C(O)C(O)C(COCc2ccccc2)OC1O")) == 1


@rdkit_only
def test_a_smiles_with_a_bare_bracket_nitrogen_is_evaluated_not_dropped():
    """PDBe writes some quaternary N as [N](C)(C)C; strict valence checking returns None for it,
    which left such compounds without a verdict or a peptide label."""
    from rdkit import Chem
    smi = "CCCCCCCCCCCCCCOP(=O)(O)OCC[N](C)(C)C"
    assert Chem.MolFromSmiles(smi) is None                                   # the premise
    assert dc._mol_from_smiles(smi) is not None
    assert dc.classify_substructure(smi).parse_ok
    assert dc.peptide_label(smi) == (0, False)
    assert dc._mol_from_smiles("not a smiles") is None
    assert not dc.classify_substructure("not a smiles").parse_ok


# ---- tetrapyrrole needs LINKED rings; acyl lipids; the peptide cut-off (Step 5.6d, 2026-11-17) ----
# A VHL-based degrader (compound YFH of the 2026-11-11 build): a thiazole, a pyrrolidine and a
# bicyclic pyrrolidine on three separate arms, and several piperazines. The unlinked test excluded it.
YFH_PROTAC = ("Cc1c(scn1)c2ccc(cc2)[C@H](C)NC(=O)[C@@H]3C[C@@H](CN3C(=O)[C@H](C(C)(C)C)NC(=O)CN4CCN(CC4)"
              "CC(=O)N5CCN(CC5)C[C@@]6(CCC(=C(C6)CN7CCN(CC7)c8ccc(cc8)C(=O)NS(=O)(=O)c9ccc(c(c9)S(=O)(=O)"
              "C(F)(F)F)N[C@H](CCN1C[C@H]2C[C@@H]1CO2)CSc1ccccc1)c1ccc(cc1)Cl)C)O")
# an acylated, phosphorylated glucosamine lipid (L0W): one sugar ring, an open-chain second unit, six chains
LIPID_A_LIKE = ("CCCCCCCCCCCCCC(=O)O[C@H](CCCCCCCCCCC)CC(=O)O[C@@H]1[C@H]([C@@H](O[C@@H]([C@H]1OP(=O)(O)O)COC)"
                "OC[C@H](CO)O[C@@H]([C@@H](COC(=O)C[C@@H](CCCCCCCCCCC)O)NC(=O)C[C@@H](CCCCCCCCCCC)O)OP(=O)(O)O)"
                "NC(=O)C[C@@H](CCCCCCCCCCC)OC(=O)CCCCCCCCCCC")


@rdkit_only
def test_a_degrader_with_separate_pyrrole_like_rings_is_not_a_tetrapyrrole():
    from rdkit import Chem
    mol = Chem.MolFromSmiles(YFH_PROTAC)
    assert dc._tetrapyrrole_score_unlinked(mol) == 1          # the premise: the old test fired
    assert dc._tetrapyrrole_score(mol) == 0
    assert not dc.classify_substructure(YFH_PROTAC).matched


@rdkit_only
def test_a_proline_oligomer_is_not_a_tetrapyrrole():
    tetra_pro = "O=C(O)[C@@H]1CCCN1C(=O)[C@@H]1CCCN1C(=O)[C@@H]1CCCN1C(=O)[C@@H]1CCCN1C(=O)C"
    assert not dc.classify_substructure(tetra_pro).matched


@rdkit_only
def test_an_open_chain_tetrapyrrole_is_still_caught():
    from rdkit import Chem
    bilane = "C1=CNC(=C1)CC1=CNC(=C1)CC1=CNC(=C1)CC1=CNC=C1"          # four pyrroles, meso carbons
    assert dc._tetrapyrrole_score(Chem.MolFromSmiles(bilane)) == 1


@rdkit_only
def test_acyl_lipids_are_excluded_and_single_chains_are_not():
    assert "acyl_lipid" in dc.classify_substructure(LIPID_A_LIKE).terms
    diacyl = "CCCCCCCCCCCCCCCC(=O)OCC(COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCC"
    assert "acyl_lipid" in dc.classify_substructure(diacyl).terms
    lyso = "CCCCCCCCCCCCCCCC(=O)OC[C@H](O)COP(=O)([O-])OCC[N+](C)(C)C"
    # one tail, so not acyl_lipid - but an acylated glycerol, so excluded since v1.2.1
    assert dc.classify_substructure(lyso).terms == ("glycerolipid",)
    c8_linker = "O=C(Cc1ccccc1)NCCCCCCCCNC(=O)c1ccccc1"            # a PROTAC-length alkyl linker
    assert not dc.classify_substructure(c8_linker).matched


@rdkit_only
def test_the_peptide_cut_off_is_a_hexapeptide_or_a_cyclic_pentapeptide():
    hexa = "N" + "C(C)C(=O)N" * 5 + "C(C)C(=O)O"
    cyclo_penta = "C1(C)C(=O)NC(C)C(=O)NC(C)C(=O)NC(C)C(=O)NC(C)C(=O)N1"
    assert dc.peptide_label(hexa) == (5, True)
    assert dc.peptide_label(cyclo_penta)[1] is True
    assert dc.PEPTIDE_MIN_BONDS == 5
    assert dc.peptide_label(YFH_PROTAC)[1] is False                # the VHL-based degrader stays unlabelled


# ---- found in the check-cell-3 output of the 2026-11-11 build ----
# lenalidomide-based CRBN glues: an isoindolinone, an azaindole and a pyrrolidine, which the unlinked
# tetrapyrrole test took for a tetrapyrrole
CRBN_GLUES = {
    "A1CAC": "c1cc2c(cc1c3cc(c4cc[nH]c4n3)CN5CCCC5)CN(C2=O)[C@H]6CCC(=O)NC6=O",
    "A1CBG": "c1cc2c(cc1c3cc(c4ccn(c4n3)C5COC5)CN6CCCC6)CN(C2=O)[C@H]7CCC(=O)NC7=O",
    "A1CBH": "Cn1ccc2c1nc(cc2CN3CCCC3)c4ccc5c(c4)CN(C5=O)[C@H]6CCC(=O)NC6=O",
}
# a peptidic inhibitor whose N-terminal bicyclic is written with a CH2 (non-aromatic Kekule form)
BICYCLIC_PEPTIDE = ("CC1=C2C=CCC=C2C=C1C(=O)N[C@@H](C)C(=O)N[C@@H](Cc3ccc(cc3)OC)C(=O)N[C@@H](Cc4ccccc4)"
                    "[C@H]([C@H](C)CO)O")


@rdkit_only
@pytest.mark.parametrize("ccd", sorted(CRBN_GLUES))
def test_cereblon_glues_are_not_tetrapyrroles(ccd):
    from rdkit import Chem
    mol = Chem.MolFromSmiles(CRBN_GLUES[ccd])
    assert dc._tetrapyrrole_score_unlinked(mol) == 1           # the premise: the old test fired
    assert not dc.classify_substructure(CRBN_GLUES[ccd]).matched


@rdkit_only
def test_a_meso_substituted_tetrapyrrole_is_still_caught():
    """Cobalamin carries a methyl on two of its meso carbons; the first linking rule demanded none."""
    hem = "CC1=C(CCC(=O)O)C2=CC3=NC(=CC4=C(C)C(C=C)=C(N4)C=C5N=C(C=C1N2)C(C)=C5CCC(=O)O)C(C=C)=C3C"
    meso_methyl = hem.replace("C2=CC3=N", "C2=C(C)C3=N")
    assert meso_methyl != hem
    assert dc.classify_substructure(meso_methyl).terms == ("tetrapyrrole",)


@rdkit_only
def test_a_ring_bound_conjugated_system_is_not_a_polyene():
    assert not dc.classify_substructure(BICYCLIC_PEPTIDE).matched
    retinal = "CC1=C(C(CCC1)(C)C)/C=C/C(=C/C=C/C(=C/C=O)/C)/C"
    assert "polyene" in dc.classify_substructure(retinal).terms


# ---- metal clusters and the macrocycle label (2026-11-17) ----
FE4S4 = "S1[Fe]2S[Fe]3S[Fe]1S[Fe]23"
FE2S2 = "S1[Fe]S[Fe]1"
CYCLO_PENTAGLY = "C1C(=O)NCC(=O)NCC(=O)NCC(=O)NCC(=O)N1"          # 15-membered ring


@rdkit_only
@pytest.mark.parametrize("smiles", [FE4S4, FE2S2, "[Fe][Fe]"])
def test_a_metal_cluster_is_excluded(smiles):
    assert dc.classify_substructure(smiles).terms == ("metal_cluster",)


@rdkit_only
@pytest.mark.parametrize("smiles", ["N[Pt](N)(Cl)Cl", "C[Fe]", "O=C(O[Zn])CCCC(=O)O[Zn]"])
def test_one_metal_or_metals_without_a_link_are_not_a_cluster(smiles):
    """A mononuclear drug, and two metals that sit on different atoms of a ligand, are not clusters."""
    assert "metal_cluster" not in dc.classify_substructure(smiles).terms


@rdkit_only
def test_the_cluster_test_is_a_count_of_linked_metals():
    from rdkit import Chem
    assert dc._metal_cluster_score(Chem.MolFromSmiles(FE4S4)) == 4
    assert dc._metal_cluster_score(Chem.MolFromSmiles("CC")) == 0


@rdkit_only
def test_a_cluster_is_not_confused_with_a_metalloid():
    assert "metal_cluster" not in dc.classify_substructure("[B][B]").terms


@rdkit_only
@pytest.mark.parametrize("smiles,ring,flag", [
    ("C1CCCCCCCCCCC1", 12, True),            # the boundary
    ("C1CCCCCCCCCC1", 11, False),
    (CYCLO_PENTAGLY, 15, True),
    ("c1ccccc1", 6, False),
    ("CC", 0, False),
])
def test_macrocycle_label(smiles, ring, flag):
    assert dc.macrocycle_label(smiles) == (ring, flag)


def test_the_macrocycle_label_is_missing_not_false_without_a_smiles():
    assert dc.macrocycle_label(None) == (None, None)
    assert dc.macrocycle_label("") == (None, None)


@rdkit_only
def test_a_macrocycle_is_labelled_and_never_excluded():
    frame, rule = dc.apply_scope_rule(["MAC", "TLD"], None, None,
                                      {"MAC": CYCLO_PENTAGLY, "TLD": "O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1"})
    assert bool(frame.at["MAC", "is_macrocycle"]) and not bool(frame.at["TLD", "is_macrocycle"])
    assert frame.at["MAC", "max_ring_size"] == 15
    assert bool(frame.at["MAC", "is_designed_chemistry"])                # a label, not a term
    assert rule["n_macrocycle"] == 1 and rule["n_macrocycle_in_scope"] == 1
    assert rule["macrocycle_min_ring"] == dc.MACROCYCLE_MIN_RING == 12
    assert "macrocycles (a ring of >= 12 atoms)" in dc.format_scope_report(frame, rule)


# ---- cyclic peptides with spacers (2026-11-18): one scaffold must not be split by the bond cut-off ----
# a cyclic peptide series of one scaffold: DE6/DUU replace one residue by an aminomethylphenylacetic acid or a GABA unit
CYCLIC_SPACER = {
    "DE6": r"[H]/N=C(/N)\N[C@@H]1CCCCNC(=O)[C@@H](NC(=O)[C@@H](NC(=O)Cc2cccc(c2)CNC(=O)[C@H](NC1=O)C)CCCCN)CCCCN",
    "DUU": r"[H]/N=C(\N)/N[C@@H]1CCCCNC(=O)[C@@H](NC(=O)[C@@H](NC(=O)Cc2ccc(cc2)CNC(=O)CCCNC1=O)CCCCN)CCCCN",
}
# natural cyclopeptides and macrolactams with fewer ring amides, and a macrocyclic glue-like peptidomimetic
NOT_RING_PEPTIDES = {
    "YRE": "c1cc2cc(c1)OCCCC[C@H](NC(=O)[C@@H](NC(=O)[C@H](C2)N3CCCC3=O)CCN4CCOCC4)C(=O)NC5CCCC5",
    "TTX": r"C[C@H]1C(=O)N[C@H](C(=O)N(/C(=C\c2ccccc2)/C(=O)NCC(=O)N1C)C)CC(C)C",
    "RQK": "C[C@H]1C[C@H]2C(=O)O[C@H](C(=O)N([C@H](C(=O)N([C@H](C(=O)NC(=C)C(=O)N2C1)C)O)[C@H](C(=O)N)O)C)C",
}


@rdkit_only
@pytest.mark.parametrize("ccd", sorted(CYCLIC_SPACER))
def test_a_cyclic_peptide_with_a_spacer_is_a_peptide_by_its_ring(ccd):
    frame, rule = dc.apply_scope_rule([ccd], None, {ccd: 1}, {ccd: CYCLIC_SPACER[ccd]})
    row = frame.loc[ccd]
    assert row["n_peptide_bonds"] < dc.PEPTIDE_MIN_BONDS            # the bond count alone says no
    assert row["n_ring_amides"] >= dc.PEPTIDE_MIN_RING_AMIDES == 5
    assert bool(row["is_peptide"]) and bool(row["is_macrocycle"])
    assert rule["n_peptide_by_ring_amides_only"] == 1 and rule["peptide_min_ring_amides"] == 5
    assert bool(row["is_designed_chemistry"])                       # still a label, not a term


@rdkit_only
@pytest.mark.parametrize("ccd", sorted(NOT_RING_PEPTIDES))
def test_macrocycles_with_fewer_ring_amides_are_not_peptides(ccd):
    frame, _ = dc.apply_scope_rule([ccd], None, {ccd: 1}, {ccd: NOT_RING_PEPTIDES[ccd]})
    assert frame.at[ccd, "n_ring_amides"] < dc.PEPTIDE_MIN_RING_AMIDES
    assert not bool(frame.at[ccd, "is_peptide"])


@rdkit_only
def test_amides_outside_a_ring_do_not_count_toward_the_ring_criterion():
    chain = "NCCC(=O)NCCC(=O)NCCC(=O)NCCC(=O)NCCC(=O)NCCC(=O)O"    # six beta-alanine amides, no ring
    assert dc.ring_amide_label(chain) == 0
    assert dc.ring_amide_label("C1CCNC(=O)CC1") == 0                 # one amide in a seven-membered ring
    assert dc.ring_amide_label(None) is None
    frame, _ = dc.apply_scope_rule(["BAL"], None, {"BAL": 1}, {"BAL": chain})
    assert not bool(frame.at["BAL", "is_peptide"])



# ---- v1.2.1 (2026-11-25): detergents and phospholipids inside the designed scope ----------
# On the 2026-11-18 build the designed-scope compounds carrying both MoA labels were led by
# two maltoside detergents (UMQ, LMN) and three phospholipids (EPH, T7X, 9PE). The SMILES of
# the CCD-coded entries below are the wwPDB CCD descriptors, checked against the CCD formula.

_M1 = "C1OC(CO)C(OC2OC(CO)C(O)C(O)C2O)C(O)C1O"
_M2 = "C3OC(CO)C(OC4OC(CO)C(O)C(O)C4O)C(O)C3O"
DETERGENTS_AND_LIPIDS = {
    "UMQ": ("CCCCCCCCCCCOC1OC(CO)C(OC2OC(CO)C(O)C(O)C2O)C(O)C1O", "detergent"),
    "LMN": ("CCCCCCCCCCC(CCCCCCCCCC)(CO" + _M1 + ")CO" + _M2, "acyl_lipid"),
    "EPH": ("CCCC=CCC=CCCCCCCCC(=O)OC(COC(=O)CCCCCCC=CCCC=CCCC=CC)COP(O)(=O)OCCN", "glycerolipid"),
    "T7X": ("CCCCCCCCCCCCCCCCCC(=O)OCC(COP(O)(=O)OC1C(O)C(O)C(O)C(O)C1O)OC(=O)CCCC=CCC=CCC=CCC=CCCCCC",
            "glycerolipid"),
    "9PE": ("CCCCCCCCCCCCCCCCCC(=O)OC(COC(=O)CCCCCC)COP(O)(=O)OCCN", "glycerolipid"),
    "BOG": ("O(CCCCCCCC)C1OC(C(O)C(O)C1O)CO", "detergent"),
    "BNG": ("O(CCCCCCCCC)C1OC(C(O)C(O)C1O)CO", "detergent"),
    "HTG": ("S(CCCCCCC)C1OC(C(O)C(O)C1O)CO", "detergent"),
    "SOG": ("S(CCCCCCCC)C1OC(C(O)C(O)C1O)CO", "detergent"),
    "DMU": ("O(CCCCCCCCCC)C2OC(C(OC1OC(CO)C(O)C(O)C1O)C(O)C2O)CO", "detergent"),
    "LMT": ("O(CCCCCCCCCCCC)C2OC(C(OC1OC(CO)C(O)C(O)C1O)C(O)C2O)CO", "detergent"),
    "CM5": ("O(CCCCCC1CCCCC1)C3OC(C(OC2OC(CO)C(O)C(O)C2O)C(O)C3O)CO", "detergent"),
    "MA4": ("O(CCCCCCC1CCCCC1)C3OC(C(OC2OC(CO)C(O)C(O)C2O)C(O)C3O)CO", "detergent"),
    "LDA": ("CCCCCCCCCCCC[N+](C)(C)[O-]", "detergent"),
    "SDS": ("O=S(=O)(OCCCCCCCCCCCC)O", "detergent"),
    "C8E": ("CCCCCCCCOCCOCCOCCOCCO", "detergent"),
    "TRT": ("O(c1ccc(cc1)C(C)(C)CC(C)(C)C)CCOCCOCCOC", "detergent"),
    # built from their names, no CCD code checked
    "Fos-choline-12": ("CCCCCCCCCCCCOP(=O)([O-])OCC[N+](C)(C)C", "detergent"),
    "C12E8": ("CCCCCCCCCCCCO" + "CCO" * 8, "detergent"),
    "MEGA-8": ("CCCCCCCC(=O)N(C)CC(O)C(O)C(O)C(O)CO", "detergent"),
    "SB3-12": ("CCCCCCCCCCCC[N+](C)(C)CCCS(=O)(=O)[O-]", "detergent"),
    "monoolein": ("CCCCCCCCC=CCCCCCCCC(=O)OCC(O)CO", "glycerolipid"),
    "POPC": ("CCCCCCCCCCCCCCCC(=O)OCC(COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCC=CCCCCCCCC", "glycerolipid"),
}


@rdkit_only
@pytest.mark.parametrize("ccd", list(DETERGENTS_AND_LIPIDS))
def test_detergents_and_phospholipids_are_excluded_by_structure(ccd):
    smiles, family = DETERGENTS_AND_LIPIDS[ccd]
    v = dc.classify_substructure(smiles)
    assert v.matched and family in v.terms, (ccd, v.terms)


STAY_IN_SCOPE = {
    "decylubiquinone (DCQ): one tail, no surfactant head": "CCCCCCCCCCC1=C(C)C(=O)C(OC)=C(OC)C1=O",
    "PROTAC with a C10 alkyl linker": "O=C1CCC(N2C(=O)c3ccc(NCCCCCCCCCCNC(=O)c4ccccc4)cc3C2=O)C(=O)N1",
    "PROTAC with a PEG4 linker": "O=C1CCC(N2C(=O)c3ccc(NCCOCCOCCOCCNC(=O)c4ccccc4)cc3C2=O)C(=O)N1",
    "a hexyl amide beyond a PEG linker": "CCCCCCNC(=O)COCCOCCOc1ccc2c(c1)C(=O)N(C1CCC(=O)NC1=O)C2=O",
    "glycerol-3-phosphate": "OCC(O)COP(=O)(O)O",
    "octyl gallate: an aryl ester is no surfactant head": "CCCCCCCCOC(=O)c1cc(O)c(O)c(O)c1",
    "butyl glucoside: tail too short": "CCCCOC1OC(CO)C(O)C(O)C1O",
    "choline": "C[N+](C)(C)CCO",
}


@rdkit_only
@pytest.mark.parametrize("label", list(STAY_IN_SCOPE))
def test_one_tail_without_a_head_and_linkers_stay_in_scope(label):
    v = dc.classify_substructure(STAY_IN_SCOPE[label])
    assert not v.matched, (label, v.terms)


@rdkit_only
def test_a_double_bond_does_not_cut_a_tail_and_a_branch_does_not_merge_two():
    oleoyl_pair = "CCCCCCCCC=CCCCCCCCC(=O)OCC(O)COC(=O)CCCCCCCC=CCCCCCCCC"   # 1,3-diolein
    assert dc._acyl_chain_score(dc.Chem.MolFromSmiles(oleoyl_pair)) == 2
    didecyl = "CCCCCCCCCCC(CCCCCCCCCC)(CO)CO"                                 # the LMNG core
    assert dc._acyl_chain_score(dc.Chem.MolFromSmiles(didecyl)) == 2


@rdkit_only
def test_an_iso_branched_tail_counts_once_and_an_internal_linker_not_at_all():
    iso = "CC(C)CCCCCCCCCCCCC(=O)O"                                         # isopalmitic acid
    assert dc._acyl_chain_score(dc.Chem.MolFromSmiles(iso)) == 1
    linker = "c1ccccc1NCCCCCCCCCCCCNc1ccccc1"                               # C12 linker, no free end
    # an internal chain counts once, as in v1.2.0 - one is never enough to exclude
    assert dc._acyl_chain_score(dc.Chem.MolFromSmiles(linker)) == 1
    assert not dc.classify_substructure(linker).matched


@rdkit_only
def test_the_detergent_tail_must_be_a_pure_hydrocarbon():
    # the same maltoside head on a tail that reaches a second heteroatom is not a detergent
    assert dc.classify_substructure("O(CCCCCCCCN)C1OC(CO)C(O)C(O)C1O").terms == ()
    # an aromatic tail is not a detergent tail either (the Triton pattern is separate)
    assert dc.classify_substructure("O(CCCCCCc1ccccc1)C1OC(CO)C(O)C(O)C1O").terms == ()


CHAPS = "[O-]S(=O)(=O)CCC[N+](C)(C)CCCNC(=O)CCC(C3CCC2C1C(O)CC4CC(O)CCC4(C)C1CC(O)C23C)C"


@rdkit_only
def test_steroidal_detergents_escape_the_structure_and_are_caught_by_the_list():
    assert not dc.classify_substructure(CHAPS).matched
    frame, rule = dc.apply_scope_rule(["CPS", "ZZZ"], {"CPS": "unclassified", "ZZZ": "unclassified"},
                                      {"CPS": 5, "ZZZ": 5}, {"CPS": CHAPS, "ZZZ": "O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1"})
    assert frame.at["CPS", "exclusion_reason"] == "list:detergent"
    assert not frame.at["CPS", "is_designed_chemistry"] and frame.at["ZZZ", "is_designed_chemistry"]
    assert rule["list_term_applied"] and rule["n_excluded_by_list_only"] == 1
    assert "CPS" in rule["named_detergents"] and "named steroidal detergent" in rule["rule"]


def test_the_named_list_works_without_rdkit_or_smiles_and_can_be_switched_off():
    frame, rule = dc.apply_scope_rule(["DXC"], {"DXC": "unclassified"}, {"DXC": 5}, smiles=None)
    assert frame.at["DXC", "excluded_by_list"] and not frame.at["DXC", "is_designed_chemistry"]
    frame, rule = dc.apply_scope_rule(["DXC"], {"DXC": "unclassified"}, {"DXC": 5}, smiles=None,
                                      named_detergents=None)
    assert frame.at["DXC", "is_designed_chemistry"] and not rule["list_term_applied"]
    assert "named steroidal detergent" not in rule["rule"]


def test_every_named_detergent_is_a_ccd_code():
    assert all(len(c) == 3 and c.isalnum() and c.isupper() for c in dc.NAMED_DETERGENTS)



# The audit of 2026-11-25: every compound the v1.2.1 rule excludes that v1.2.0 kept was read by
# name (78, all lipids, detergents or alkanes), and the two compounds an earlier draft of the
# rule let back in were put out again. SMILES from the build's compound_summary (wwPDB CCD).
AUDIT_2026_11_25 = {
    # an annonaceous acetogenin: one free decyl tail and a C12 alkylene inside - v1.2.0 excluded it
    "88I": ('CCCCCCCCCC[C@H]([C@H]1CC[C@@H](O1)[C@H]2CC[C@@H](O2)[C@@H](CCCCCCCCCCCC[C@H]3C[C@@H](OC3=O)C)O)O', True),
    # an alpha-galactosylceramide analogue whose acyl chain ends in an aryl ring
    "7DW": ('CCCCCCCCCCCCCC[C@H]([C@H]([C@H](CO[C@@H]1[C@@H]([C@H]([C@H]([C@H](O1)CO)O)O)O)NC(=O)CCCCCCCCCCc2ccc(cc2)F)O)O', True),
    # an alpha-galactosylceramide analogue with an unsaturated acyl chain (newly excluded)
    "DB3": ('CCCCCCCCCCCCCC[C@H]([C@H]([C@H](CO[C@@H]1[C@@H]([C@H]([C@H]([C@H](O1)CO)O)O)O)NC(=O)CCCCCCCCC/C=C\\C/C=C/CCCCC)O)O', True),
    # a 1-O-tetradecyl ADP-ribose: a nucleotide analogue, not a detergent
    "YDD": ('CCCCCCCCCCCCCCO[C@@H]1[C@@H]([C@@H]([C@H](O1)COP(=O)(O)OP(=O)(O)OC[C@@H]2[C@H]([C@H]([C@@H](O2)n3cnc4c3ncnc4N)O)O)O)O', False),
}


@rdkit_only
@pytest.mark.parametrize("ccd", list(AUDIT_2026_11_25))
def test_the_audit_of_the_2026_11_25_build(ccd):
    smiles, excluded = AUDIT_2026_11_25[ccd]
    assert dc.classify_substructure(smiles).matched is excluded, (ccd, dc.classify_substructure(smiles).terms)


# ---------------------------------------------------------------------------
# Step 5.6b: steroid hormones are not lipids
# ---------------------------------------------------------------------------

_STEROIDS = "Steroids and steroid derivatives"


@pytest.mark.parametrize("subclass", [
    "Androstane steroids",      # testosterone (TES), 5beta-androstanedione (ANO)
    "Estrane steroids",         # estradiol (EST)
    "Pregnane steroids",        # progesterone, allopregnanolone (Y4B), pregnenolone sulfate (A8W)
    "androstane steroids",      # case-insensitive
    "  Estrane steroids ",      # whitespace
])
def test_steroid_hormone_skeletons_are_hormones(subclass):
    assert dc.is_steroid_hormone(_STEROIDS, subclass)


@pytest.mark.parametrize("subclass", [
    "Cholestane steroids",                     # cholesterol, cholesteryl hemisuccinate
    "Ergostane steroids",                      # ergosterol
    "Stigmastanes and derivatives",            # plant sterols
    "Bile acids, alcohols and derivatives",    # cholate, deoxycholate: detergent-like
    "Steroidal glycosides",                    # digitonin, digitoxin
    "Steroid lactones",
    None,
    "",
])
def test_sterols_bile_acids_and_glycosides_stay_lipids(subclass):
    assert not dc.is_steroid_hormone(_STEROIDS, subclass)


@pytest.mark.parametrize("cf_class", ["Fatty Acyls", "Prenol lipids", None, ""])
def test_hormone_subclass_needs_the_steroid_class(cf_class):
    assert not dc.is_steroid_hormone(cf_class, "Androstane steroids")


def test_skeletons_are_the_three_hormone_families():
    assert set(dc.STEROID_HORMONE_SKELETONS) == {"androstane", "estrane", "pregnane"}


# ---------------------------------------------------------------------------
# 2026-11-27: three refinements so that real drugs are not lost to the scope rule
# ---------------------------------------------------------------------------
# CCD SMILES as deposited (wwPDB CCD via PDBe compound_summary, 2026-11-18 build).

_SMI_2027 = {
    'F9R': 'C[C@@H]1[C@H]([C@H](C[C@@H](O1)O[C@@H]2[C@H](O[C@H](C[C@@H]2O)O[C@@H]3[C@H](O[C@H](C[C@@H]3O)O[C@H]4CC[C@]5([C@@H](C4)CC[C@@H]6[C@@H]5CC[C@]7([C@@]6(CC[C@@H]7C8=CC(=O)OC8)O)C)C)C)C)O)O',
    'WJR': 'CCCCCCCCCCCC(=O)O[C@@H](CCCCCCCCC)CC(=O)O[C@@H]1[C@H]([C@@H](O[C@@H]([C@H]1OP(=O)(O)O)CO[C@@]2(C[C@H]([C@H]([C@H](O2)[C@@H](CO)O)O[C@@]3(C[C@H]([C@H]([C@H](O3)[C@@H](CO)O)O)O[C@H]4[C@@H]([C@H]([C@@H]([C@H](O4)C(=O)O)O)O)NC(=O)C)C(=O)O)O[C@@]5(C[C@H]([C@H]([C@H](O5)[C@@H](CO)O)O)O)C(=O)O)C(=O)O)OC[C@@H]6[C@H]([C@@H]([C@H]([C@H](O6)OP(=O)(O)O)NC(=O)C[C@@H](CCCCCCCC)OC(=O)CCCCCC)OC(=O)C[C@@H](CCCCC)O)O)NC(=O)C[C@H](CCCCCCC)OC(=O)C[C@@H](CCCCCCC)O',
    '6O1': 'Cc1cc(cc(c1C(=O)O[C@@H]2CO[C@]3([C@H]4[C@H]2OCO4)O[C@H]5CO[C@H]([C@@H]([C@@H]5O3)O)O[C@H]6[C@H]([C@H]([C@@H]([C@H](O6)COC)O[C@H]7[C@@H]([C@H]([C@H]([C@H](O7)C)OC)O[C@H]8[C@H]([C@@]9([C@@H]([C@H](O8)C)O[C@@]1(O9)C[C@H]([C@@H]([C@H](O1)C)O[C@H]1C[C@H]([C@@H]([C@H](O1)C)OC(=O)c1c(c(c(c(c1OC)Cl)O)Cl)C)O[C@@H]1C[C@@](C(C(O1)C)OC)(C)[N+](=O)[O-])O)C)O)O)O)OC)O)O',
    'AJP': 'C[C@@H]1CC[C@@]2([C@H]([C@H]3[C@@H](O2)[C@H]([C@@H]4[C@@]3(CC[C@H]5[C@H]4CC[C@@H]6[C@@]5(C[C@H]([C@@H](C6)O[C@H]7[C@@H]([C@H]([C@H]([C@H](O7)CO)O[C@H]8[C@@H]([C@H]([C@@H]([C@H](O8)CO)O)O[C@H]9[C@@H]([C@H]([C@@H](CO9)O)O)O)O[C@H]2[C@@H]([C@H]([C@H]([C@H](O2)CO)O)O[C@H]2[C@@H]([C@H]([C@@H]([C@H](O2)CO)O)O)O)O)O)O)O)C)C)O)C)OC1',
    'CBO': 'CC1([C@@H]2CC[C@@]3([C@@H]([C@]2(CC[C@@H]1OC(=O)CCC(=O)O)C)C(=O)C=C4[C@]3(CC[C@@]5([C@H]4C[C@@](CC5)(C)C(=O)O)C)C)C)C',
    'CX7': 'C[C@@H]1[C@@H]\\2CC[C@@](/C2=C/[C@]3(CCC(=C3[C@H]([C@@H]1O)O)C(C)C)C)(COC)O',
    'MTX': 'CN(Cc1cnc2c(n1)c(nc(n2)N)N)c3ccc(cc3)C(=O)N[C@@H](CCC(=O)O)C(=O)O',
    'PNP3': 'OC[C@H]1O[C@H](O[C@H]2[C@H](O)[C@@H](O)[C@H](O[C@H]3[C@H](O)[C@@H](O)[C@H](Oc4ccc(cc4)[N+](=O)[O-])O[C@@H]3CO)O[C@@H]2CO)[C@H](O)[C@@H](O)[C@@H]1O',
}


needs_rdkit = pytest.mark.skipif(not dc.HAVE_RDKIT, reason="RDKit not installed")


# ── 1. Frequency exemption: named approved drugs ─────────────────────────────

def test_frequency_exempt_drugs_are_the_three_reviewed():
    assert set(dc.FREQUENCY_EXEMPT_DRUGS) == {"MTX", "CFF", "PAR"}


def test_exempt_drug_above_threshold_is_in_scope():
    v, rule = dc.apply_scope_rule(["MTX", "ATP"], frequency={"MTX": 90, "ATP": 3874})
    assert v.at["MTX", "is_designed_chemistry"] and v.at["MTX", "frequency_exempted"]
    assert not v.at["MTX", "excluded_by_frequency"]
    assert not v.at["ATP", "is_designed_chemistry"] and not v.at["ATP", "frequency_exempted"]
    assert rule["n_frequency_exempted"] == 1 and "named approved drug" in rule["rule"]


def test_exemption_is_for_the_frequency_term_only():
    # a class, substructure or list verdict still excludes an exempt code
    v, _ = dc.apply_scope_rule(["MTX"], ligand_class={"MTX": "cofactor"}, frequency={"MTX": 90})
    assert not v.at["MTX", "is_designed_chemistry"] and v.at["MTX", "exclusion_reason"] == "class:cofactor"


def test_exempt_drug_below_threshold_is_not_flagged():
    v, _ = dc.apply_scope_rule(["MTX"], frequency={"MTX": 12})
    assert v.at["MTX", "is_designed_chemistry"] and not v.at["MTX", "frequency_exempted"]


def test_exemption_can_be_disabled():
    v, rule = dc.apply_scope_rule(["MTX"], frequency={"MTX": 90}, frequency_exempt=None)
    assert not v.at["MTX", "is_designed_chemistry"] and not rule["frequency_exemption_applied"]


# ── 2. Glycan family: glycosides of a drug-sized aglycone are not glycans ────

@needs_rdkit
def test_digitoxin_is_a_glycoside_not_a_glycan():
    v = dc.classify_substructure(_SMI_2027["F9R"])
    assert v.counts["glycan"] >= 3                       # three digitoxoses joined
    assert "glycan" not in v.terms and v.glycoside_spared and not v.matched


@needs_rdkit
@pytest.mark.parametrize("code", ["WJR", "6O1", "PNP3"])
def test_glycans_without_a_drug_sized_ring_aglycone_stay_excluded(code):
    # lipid A-Kdo: the non-sugar part is acyl chains, no ring; evernimicin: aromatic ester of 14
    # heavy atoms; 4-nitrophenyl maltotrioside: a 9-atom chromogenic tag
    v = dc.classify_substructure(_SMI_2027[code])
    assert "glycan" in v.terms and not v.glycoside_spared


@needs_rdkit
def test_digitonin_is_kept_by_the_glycan_family_and_caught_by_the_list():
    v = dc.classify_substructure(_SMI_2027["AJP"])
    assert v.glycoside_spared and "glycan" not in v.terms
    assert "AJP" in dc.NAMED_DETERGENTS
    verdict, _ = dc.apply_scope_rule(["AJP"], smiles={"AJP": _SMI_2027["AJP"]})
    assert not verdict.at["AJP", "is_designed_chemistry"]
    assert verdict.at["AJP", "excluded_by_list"] and verdict.at["AJP", "glycoside_spared"]


@needs_rdkit
def test_digitoxin_in_scope_through_the_full_rule():
    v, rule = dc.apply_scope_rule(["F9R"], ligand_class={"F9R": "unclassified"},
                                  frequency={"F9R": 1}, smiles={"F9R": _SMI_2027["F9R"]})
    assert v.at["F9R", "is_designed_chemistry"] and rule["n_glycoside_spared"] == 1


def test_glycoside_threshold_has_margins():
    # tags reach 13 heavy atoms, the smallest drug aglycone in the build has 26
    assert 13 < dc.GLYCOSIDE_MIN_AGLYCONE < 26


# ── 3. Cyclic terpenoids are not lipids (Step 5.6b) ──────────────────────────

_PRENOL = "Prenol lipids"


@pytest.mark.parametrize("subclass", [
    "Triterpenoids",          # carbenoxolone (CBO)
    "Diterpenoids",           # cotylenol (CX7), cotylenin A (CW1), fusicoccin
    "Sesquiterpenoids", "Monoterpenoids", "Sesterterpenoids",
    "Terpene glycosides", "Terpene lactones", " triterpenoids ",
])
def test_ring_bearing_terpenoids_are_carved_out(subclass):
    assert dc.is_cyclic_terpenoid(_PRENOL, subclass, True)


@pytest.mark.parametrize("subclass", [
    "Tetraterpenoids",                      # carotenoids
    "Polyterpenoids", "Polyprenols",
    "Retinoids", "Quinone and hydroquinone lipids", "Isoprenoids", None, "",
])
def test_carotenoids_prenols_retinoids_quinones_stay_lipids(subclass):
    assert not dc.is_cyclic_terpenoid(_PRENOL, subclass, True)


@pytest.mark.parametrize("ring", [False, None])
def test_acyclic_or_unchecked_terpenoids_stay_lipids(ring):
    # geraniol, farnesol, squalene, prenyl phosphates have no ring; None = not checked
    assert not dc.is_cyclic_terpenoid(_PRENOL, "Diterpenoids", ring)


@pytest.mark.parametrize("cf_class", ["Steroids and steroid derivatives", "Fatty Acyls", None])
def test_terpenoid_carve_out_needs_the_prenol_class(cf_class):
    assert not dc.is_cyclic_terpenoid(cf_class, "Triterpenoids", True)


@needs_rdkit
def test_has_ring():
    assert dc.has_ring(_SMI_2027["CBO"]) is True
    assert dc.has_ring(_SMI_2027["CX7"]) is True
    assert dc.has_ring("CC(C)=CCOP(=O)(O)OP(=O)(O)O") is False     # dimethylallyl diphosphate
    assert dc.has_ring(None) is None and dc.has_ring("not smiles") is None


@needs_rdkit
def test_carved_out_terpenoids_are_not_caught_by_a_family():
    # once the class label no longer excludes them, nothing else should
    for code in ("CBO", "CX7"):
        assert not dc.classify_substructure(_SMI_2027[code]).matched, code
