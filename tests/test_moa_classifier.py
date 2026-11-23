"""
Tests for scripts/moa_classifier.py: the glue-vs-bivalent call.

What matters most:

1. **Synthetic ground truth.** Idealised molecules on a chain graph, where the
   right answer is known: two separated ends with a free linker are bivalent;
   nested or neighbouring contacts are glue-like; overlap *inside the linker*
   does not stop a molecule being bivalent, overlap anywhere else does.

2. **Abstention.** A missing descriptor must make a rule abstain, never vote.
   If an absent atom set scored as "no overlap", every entry with incomplete
   contacts would be called bivalent; if as "overlapping", glue-like.

3. **Rule hygiene.** The geometry rules must not contradict each other, the
   size prior must decide on its own, and above it mass must carry no weight.
"""

from __future__ import annotations

import json
import random
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import moa_classifier as mc  # noqa: E402

NOTEBOOK = (Path(__file__).resolve().parents[1] / "notebooks"
            / "ProxiPDB_pipeline.ipynb")


# ---------------------------------------------------------------------------
# CCD bond graph
# ---------------------------------------------------------------------------

def _linear_ccd(n=12, with_h=True):
    """A linear heavy-atom chain C1-C2-...-Cn, optionally with hydrogens."""
    atoms = [{"atom_id": f"C{i}", "element": "C"} for i in range(1, n + 1)]
    bonds = [{"atom_id_1": f"C{i}", "atom_id_2": f"C{i+1}"}
             for i in range(1, n)]
    if with_h:
        atoms += [{"atom_id": f"H{i}", "element": "H"} for i in range(1, n + 1)]
        bonds += [{"atom_id_1": f"C{i}", "atom_id_2": f"H{i}"}
                  for i in range(1, n + 1)]
    return {"LIG": atoms}, {"LIG": bonds}


def test_build_ccd_graph_drops_hydrogens():
    """
    Contact records name heavy atoms. Keeping hydrogens would add nothing and
    inflate nothing useful, but a hydrogen left in the graph as a dead end is
    harmless — a hydrogen left in as a *bridge* would shorten paths.
    """
    atoms, bonds = _linear_ccd(5)
    g = mc.build_ccd_graph(atoms, bonds, "LIG")
    assert set(g) == {"C1", "C2", "C3", "C4", "C5"}
    assert g["C1"] == {"C2"}
    assert g["C3"] == {"C2", "C4"}


def test_build_ccd_graph_is_case_insensitive_on_ccd():
    atoms, bonds = _linear_ccd(3)
    assert mc.build_ccd_graph(atoms, bonds, "lig")
    assert mc.build_ccd_graph(atoms, bonds, "LIG")


@pytest.mark.parametrize("atoms,bonds", [
    (None, None),
    ({}, {}),
    ({"LIG": []}, {"LIG": []}),
    ({"LIG": [{"atom_id": "C1", "element": "C"}]}, {"LIG": []}),   # no bonds
    ({"OTHER": [{"atom_id": "C1", "element": "C"}]}, {"OTHER": []}),
    ("error", "error"),
])
def test_build_ccd_graph_returns_empty_for_unusable_payload(atoms, bonds):
    assert mc.build_ccd_graph(atoms, bonds, "LIG") == {}


def test_graph_distance():
    atoms, bonds = _linear_ccd(12)
    g = mc.build_ccd_graph(atoms, bonds, "LIG")
    d, path = mc.graph_distance(g, ["C1"], ["C12"])
    assert d == 11
    assert path[0] == "C1" and path[-1] == "C12"
    assert len(path) == 12
    d2, _ = mc.graph_distance(g, ["C1", "C2"], ["C4", "C5"])
    assert d2 == 2                      # C2 -> C3 -> C4


def test_graph_distance_zero_when_sets_intersect():
    atoms, bonds = _linear_ccd(5)
    g = mc.build_ccd_graph(atoms, bonds, "LIG")
    assert mc.graph_distance(g, ["C1", "C2"], ["C2", "C3"])[0] == 0


@pytest.mark.parametrize("src,tgt", [
    ([], ["C1"]),
    (["C1"], []),
    (["ZZ9"], ["C1"]),              # atom name not in the graph
    (["C1"], ["ZZ9"]),
])
def test_graph_distance_none_when_undeterminable(src, tgt):
    atoms, bonds = _linear_ccd(5)
    g = mc.build_ccd_graph(atoms, bonds, "LIG")
    assert mc.graph_distance(g, src, tgt) == (None, None)


def test_graph_distance_none_across_disconnected_components():
    """
    A multi-component bound molecule is a real case (a metal, a cofactor, two
    chemically separate ligands under one bm_id), not an error. It must yield
    None so the criterion abstains rather than scoring an infinite separation
    as strong bivalent evidence.
    """
    atoms = {"LIG": [{"atom_id": n, "element": "C"}
                     for n in ("C1", "C2", "D1", "D2")]}
    bonds = {"LIG": [{"atom_id_1": "C1", "atom_id_2": "C2"},
                     {"atom_id_1": "D1", "atom_id_2": "D2"}]}
    g = mc.build_ccd_graph(atoms, bonds, "LIG")
    assert mc.graph_distance(g, ["C1"], ["D1"]) == (None, None)


def test_graph_cache_round_trip(tmp_path):
    path = tmp_path / "ccd.pkl"
    cache = {"LIG": mc.GraphCacheEntry(graph={"C1": {"C2"}, "C2": {"C1"}},
                                       status="ok", build_id="v1.2.0")}
    mc.save_graph_cache(cache, path)
    back = mc.load_graph_cache(path)
    assert back["LIG"].status == "ok"
    assert back["LIG"].graph == {"C1": {"C2"}, "C2": {"C1"}}
    assert mc.load_graph_cache(tmp_path / "absent.pkl") == {}



# ---------------------------------------------------------------------------
# Synthetic molecules
# ---------------------------------------------------------------------------

def _graph(n=12):
    atoms, bonds = _linear_ccd(n)
    return mc.build_ccd_graph(atoms, bonds, "LIG")


def _c(*idx):
    """Atom names C<i> for the given indices or (lo, hi) ranges."""
    out = []
    for i in idx:
        out += ([f"C{k}" for k in range(i[0], i[1] + 1)]
                if isinstance(i, tuple) else [f"C{i}"])
    return out


def _profile(a, b, *, hbond=(4, 5), n_res=(10, 12)):
    """A bound-molecule profile in which entity 1 touches `a`, entity 2 `b`."""
    res = ("LEU", "VAL", "PHE", "TYR", "ASN", "SER", "ALA", "ILE", "TRP",
           "GLY", "ASP", "LYS", "THR", "MET")
    return {
        "by_entity_ligand_atoms": {"1": list(a), "2": list(b)},
        "by_entity": {"1": {"hbond": hbond[0], "hydrophobic": 9},
                      "2": {"hbond": hbond[1], "hydrophobic": 11}},
        "by_entity_residues": {
            "1": [{"chem_comp_id": res[i % len(res)]} for i in range(n_res[0])],
            "2": [{"chem_comp_id": res[i % len(res)]} for i in range(n_res[1])],
        },
    }


def _call(profile, graph=None, heavy=12, weight=950):
    d = mc.bm_descriptors(profile, heavy_atoms=heavy, ccd_graph=graph,
                          bm_id="bm1")
    return d, mc.classify_descriptors(d, compound_weight=weight)


def _bivalent_profile():
    """Idealised PROTAC: C1-C3 in one protein, C9-C12 in the other, and the
    linker C4-C8 touched by neither."""
    return _profile(_c((1, 3)), _c((9, 12)))


def _glue_profile():
    """Idealised glue: a 9-atom pocket on one protein; the second protein
    touches only two of those same atoms."""
    return _profile(_c((1, 9)), _c(8, 9), hbond=(7, 1), n_res=(12, 3))


# --- the user-facing picture -------------------------------------------------

def test_two_separated_ends_with_a_free_linker_are_bivalent():
    d, v = _call(_bivalent_profile(), _graph(12))
    assert d["n_shared"] == 0
    assert d["end_separation"] == 6                 # C3 -> C9
    assert d["linker_free_frac"] == pytest.approx(1.0)
    assert v["moa_call"] == "bivalent_like"
    assert v["moa_basis"] == "atom_geometry"
    assert v["rule"] == "B1"


def test_nested_contacts_are_glue_like():
    """The second protein touches nothing the first does not touch."""
    d, v = _call(_glue_profile(), _graph(12), weight=780)
    assert d["n_excl_b"] == 0
    assert (v["moa_call"], v["moa_basis"], v["rule"]) == (
        "glue_like", "atom_geometry", "G1")


def test_the_same_atoms_touched_by_both_is_glue_like():
    # C4-C8 touched by both: 5 of the smaller patch's 8 atoms (62%)
    _, v = _call(_profile(_c((1, 8)), _c((4, 11))), _graph(12))
    assert (v["moa_call"], v["rule"]) == ("glue_like", "G2")


def test_neighbouring_patches_are_glue_like():
    # A = C1-C4, B = C5-C8: directly bonded, nothing shared
    d, v = _call(_profile(_c((1, 4)), _c((5, 8))), _graph(12))
    assert d["end_separation"] == 1
    assert (v["moa_call"], v["rule"]) == ("glue_like", "G3")


def test_patches_one_atom_apart_are_still_neighbours():
    d, v = _call(_profile(_c((1, 4)), _c((6, 9))), _graph(12))
    assert d["end_separation"] == 2
    assert (v["moa_call"], v["rule"]) == ("glue_like", "G3")


def test_overlap_inside_the_linker_does_not_stop_it_being_bivalent():
    """
    A linker atom touched by both proteins is the expected incidental contact.
    One shared atom in the middle of a 20-atom chain, both ends separate:
    still bivalent.
    """
    prof = _profile(_c((1, 6), 10), _c(10, (15, 20)))
    d, v = _call(prof, _graph(20), heavy=20)
    assert d["n_shared"] == 1
    assert d["shared_frac"] == pytest.approx(1 / 7)
    assert d["shared_on_connection"] is True
    assert (v["moa_call"], v["rule"]) == ("bivalent_like", "B1")


def _branched_graph():
    """C1-C16 chain with a side branch C6-X1-X2."""
    atoms = [{"atom_id": f"C{i}", "element": "C"} for i in range(1, 17)]
    atoms += [{"atom_id": "X1", "element": "C"}, {"atom_id": "X2", "element": "C"}]
    bonds = [{"atom_id_1": f"C{i}", "atom_id_2": f"C{i+1}"} for i in range(1, 16)]
    bonds += [{"atom_id_1": "C6", "atom_id_2": "X1"},
              {"atom_id_1": "X1", "atom_id_2": "X2"}]
    return mc.build_ccd_graph({"LIG": atoms}, {"LIG": bonds}, "LIG")


def test_overlap_away_from_the_linker_is_not_a_linker_contact():
    """
    The same small overlap, but on a side branch that is not between the two
    ends. It is no longer 'incidental contact in the linker', so B1 must not
    fire; the single shared atom is a stray contact, so B2 decides instead.
    """
    prof = _profile(_c((1, 5)) + ["X2"], _c((12, 16)) + ["X2"])
    d, v = _call(prof, _branched_graph(), heavy=18)
    assert d["end_separation"] == 7
    assert d["shared_on_connection"] is False
    assert v["rule"] == "B2"


def test_large_overlap_is_not_a_minor_linker_overlap():
    """Two ends, but 3 of the smaller patch's 7 atoms are shared (43%)."""
    prof = _profile(_c((1, 8)), _c((6, 12)))
    d, v = _call(prof, _graph(12))
    assert d["shared_frac"] == pytest.approx(3 / 7)
    assert d["end_separation"] == 4
    assert v["rule"] != "B1"


def test_a_graze_is_not_a_second_binding_moiety():
    """Two own atoms is a contact, not a moiety: G1 even though they differ."""
    d, v = _call(_profile(_c((1, 9)), _c(8, 9, 10, 11)), _graph(12))
    assert d["n_excl_b"] == 2
    assert v["rule"] == "G1"


def test_the_ends_must_be_four_bonds_apart_to_be_separated():
    """Three bonds apart is neither neighbouring nor separated: geometry does
    not decide, and the call falls to the secondary criteria."""
    prof = _profile(_c((1, 4)), _c((7, 10)), n_res=(5, 5))
    d, v = _call(prof, _graph(12))
    assert d["end_separation"] == 3
    assert v["moa_basis"] in ("secondary_evidence", "inconclusive")
    assert v["rule"] is None


# --- descriptors -------------------------------------------------------------

def test_descriptors_of_the_idealised_cases():
    d = mc.bm_descriptors(_bivalent_profile(), heavy_atoms=12,
                          ccd_graph=_graph(12), bm_id="bm1")
    assert d["jaccard"] == 0.0
    assert d["engaged_frac_min"] == pytest.approx(3 / 12)
    assert d["hbond_asymmetry"] == pytest.approx(1 / 9)

    g = mc.bm_descriptors(_glue_profile(), heavy_atoms=12,
                          ccd_graph=_graph(12), bm_id="bm1")
    assert g["jaccard"] == pytest.approx(2 / 9)
    assert g["shared_frac"] == pytest.approx(1.0)
    assert g["engaged_frac_min"] == pytest.approx(2 / 12)
    assert g["hbond_asymmetry"] == pytest.approx(6 / 8)


def test_higher_order_complexes_keep_the_two_largest_sides():
    prof = _bivalent_profile()
    prof["by_entity_ligand_atoms"]["3"] = ["C5"]
    d = mc.bm_descriptors(prof, heavy_atoms=12, ccd_graph=_graph(12))
    assert {d["entity_a"], d["entity_b"]} == {"1", "2"}
    assert d["n_sides"] == 3


def test_side_choice_is_deterministic_on_ties():
    prof = _profile(_c((1, 3)), _c((9, 11)))
    prof["by_entity_ligand_atoms"]["3"] = _c((5, 7))
    runs = {(mc.bm_descriptors(prof)["entity_a"],
             mc.bm_descriptors(prof)["entity_b"]) for _ in range(5)}
    assert len(runs) == 1


# --- rule hygiene ------------------------------------------------------------

def test_bivalent_and_glue_rules_never_fire_together():
    """
    The geometry rules are meant to exclude each other. Checked on random atom
    sets over a branched molecule rather than argued from the thresholds.
    """
    g = _branched_graph()
    names = sorted(g)
    rng = random.Random(7)
    n_b1 = 0
    seen = set()
    chain = [f"C{i}" for i in range(1, 17)]
    for k in range(6000):
        if k % 5 == 0:                          # two ends with a short gap between
            p, gap = rng.randint(6, 9), rng.randint(1, 3)
            a = chain[0:p] + rng.sample(names, rng.randint(0, 3))
            b = chain[min(p + gap, 15):16] + rng.sample(names, rng.randint(0, 3))
        elif k % 2:                             # scattered atoms
            a = rng.sample(names, rng.randint(1, 9))
            b = rng.sample(names, rng.randint(1, 9))
        else:                                   # two stretches of the chain, a few strays
            i, j = sorted(rng.sample(range(0, 17), 2))
            m, n = sorted(rng.sample(range(0, 17), 2))
            a = chain[i:j] + rng.sample(names, rng.randint(0, 3))
            b = chain[m:n] + rng.sample(names, rng.randint(0, 3))
            if not a or not b:
                continue
        d = mc.bm_descriptors(_profile(a, b), heavy_atoms=len(names),
                              ccd_graph=g)
        fired = [r.code for r in mc.GEOMETRY_RULES if r.test(d)]
        seen.update(fired)
        if {"B1", "B2", "B3"} & set(fired):       # glue rules may overlap each
            n_b1 += 1                             # other (same call); B rules may not
            assert len(fired) == 1, (a, b, fired)
    assert n_b1 > 0          # the property was actually exercised
    assert {"B1", "B2", "B3"} <= seen, seen


def test_every_geometry_rule_is_reachable():
    cases = {
        "G1": _glue_profile(),
        "G2": _profile(_c((1, 8)), _c((4, 11))),
        "G3": _profile(_c((1, 4)), _c((5, 8))),
        "B1": _bivalent_profile(),
        "B2": _profile(_c((1, 5)), _c((10, 14), 2)),
        "B3": _profile(_c((1, 8)), _c((10, 17))),
    }
    for code, prof in cases.items():
        _, v = _call(prof, _graph(17))
        assert v["rule"] == code, code


# --- abstention --------------------------------------------------------------

def test_missing_graph_does_not_score_as_separated_or_adjacent():
    """
    Without a bond graph the distance rules cannot be evaluated. The ends must
    not be treated as separated (bivalent) or as adjacent (glue): the entry
    falls through to the secondary criteria and, with so little to go on, is
    reported as inconclusive.
    """
    d, v = _call(_bivalent_profile(), graph=None)
    assert d["end_separation"] is None
    assert v["moa_call"] == "ambiguous"
    assert v["moa_basis"] == "inconclusive"


def test_missing_graph_still_allows_the_set_based_glue_rules():
    """G1 and G2 need only the atom sets, not the graph."""
    _, v = _call(_glue_profile(), graph=None, weight=780)
    assert (v["moa_call"], v["rule"]) == ("glue_like", "G1")


def test_no_ligand_atoms_is_missing_data_not_a_mechanism():
    d, v = _call({"by_entity": {"1": {"hbond": 3}, "2": {"hbond": 1}},
                  "by_entity_residues": {}}, _graph(12))
    assert d["has_two_sides"] is False
    assert (v["moa_call"], v["moa_basis"]) == ("ambiguous", "no_ligand_atoms")


def test_a_single_protein_side_is_not_enough():
    prof = {"by_entity_ligand_atoms": {"1": _c((1, 5))}, "by_entity": {},
            "by_entity_residues": {}}
    _, v = _call(prof, _graph(12))
    assert (v["moa_call"], v["moa_basis"]) == ("ambiguous", "no_ligand_atoms")


def test_atoms_missing_from_the_graph_make_distance_rules_abstain():
    prof = _profile(["Z1", "Z2", "Z3"], ["Z7", "Z8", "Z9"])
    d, v = _call(prof, _graph(12))
    assert d["end_separation"] is None
    assert v["rule"] is None


# --- secondary evidence ------------------------------------------------------

def test_secondary_criteria_decide_when_geometry_cannot_and_they_agree():
    """Three bonds apart (geometry silent); engagement, an unengaged linker
    and enclosed ends all point to bivalent."""
    prof = _profile(_c((1, 4)), _c((7, 10)), n_res=(5, 5), hbond=(4, 4))
    d, v = _call(prof, _graph(12))
    assert v["rule"] is None
    assert v["moa_basis"] == "secondary_evidence"
    assert v["moa_call"] == "bivalent_like"
    assert v["votes_bivalent"] - v["votes_glue"] >= 2


def test_secondary_criteria_need_a_lead_of_two():
    d, v = _call(_bivalent_profile(), graph=None, heavy=12)
    assert abs(v["votes_bivalent"] - v["votes_glue"]) < mc.DECISION_MARGIN
    assert v["moa_call"] == "ambiguous"


# --- the size flag -----------------------------------------------------------

def test_below_the_ceiling_the_contacts_are_still_classified_and_the_flag_is_set():
    """The size label is beside the call, not instead of it."""
    d, v = _call(_bivalent_profile(), _graph(12), weight=420)
    assert v["size_excluded"] is True
    assert (v["moa_call"], v["moa_basis"]) == ("bivalent_like", "atom_geometry")


def test_the_call_does_not_depend_on_the_weight():
    results = {(_call(_bivalent_profile(), _graph(12), weight=w)[1]["moa_call"],
                _call(_glue_profile(), _graph(12), weight=w)[1]["moa_call"])
               for w in (150, 420, 610, 950, 1650, None)}
    assert results == {("bivalent_like", "glue_like")}


def test_the_flag_follows_the_weight():
    flags = {w: _call(_bivalent_profile(), _graph(12), weight=w)[1]["size_excluded"]
             for w in (150, 420, 599, 600, 610, 1650)}
    assert flags == {150: True, 420: True, 599: True, 600: False, 610: False,
                     1650: False}


def test_unknown_weight_is_not_small():
    d = mc.bm_descriptors(_bivalent_profile(), heavy_atoms=12,
                          ccd_graph=_graph(12))
    v = mc.classify_descriptors(d, compound_weight=None)
    assert v["moa_call"] == "bivalent_like" and v["size_excluded"] is False


def test_size_ceiling_matches_the_stated_reasoning():
    assert mc.SIZE_EXCLUSION_CEILING == 600


def test_the_ceiling_is_a_setting_and_the_boundary_itself_is_not_excluded():
    d = mc.bm_descriptors(_bivalent_profile(), heavy_atoms=12,
                          ccd_graph=_graph(12), bm_id="bm1")
    at = mc.classify_descriptors(d, compound_weight=600)
    assert at["size_excluded"] is False                           # 600 is not < 600
    assert mc.classify_descriptors(d, compound_weight=640,
                                   size_ceiling=650)["size_excluded"] is True
    assert mc.classify_descriptors(d, compound_weight=640,
                                   size_ceiling=600)["size_excluded"] is False


def test_describe_rules_prints_the_ceiling_in_use():
    assert "compound < 650 Da" in mc.describe_rules(size_ceiling=650)
    assert "compound < 600 Da" in mc.describe_rules()


def test_add_moa_calls_applies_the_ceiling_it_is_given():
    df = _entry_frame()
    default, rep = mc.add_moa_calls(df, **_KW)
    raised, rep_hi = mc.add_moa_calls(df, size_ceiling=1000, **_KW)
    lowered, _ = mc.add_moa_calls(df, size_ceiling=100, **_KW)
    flag = lambda o, i: bool(o.set_index("pdb_id").loc[i, mc.SIZE_FLAG])   # noqa: E731
    call = lambda o, i: o.set_index("pdb_id").loc[i, "moa_call"]           # noqa: E731
    assert flag(default, "6boy") is False and flag(raised, "6boy") is True   # 950 < 1000
    assert flag(default, "2p1n") is True                                     # 175 < 600
    assert flag(lowered, "2p1n") is False                                    # 175 > 100
    # the ceiling moves the label and nothing else
    for out in (default, raised, lowered):
        assert call(out, "6boy") == "bivalent_like" and call(out, "2p1n") == "glue_like"
    assert rep["size_ceiling_da"] == 600 and rep_hi["size_ceiling_da"] == 1000


# --- vocabulary and documentation --------------------------------------------

def test_every_verdict_uses_the_closed_vocabulary():
    g = _graph(12)
    for prof, w in ((_bivalent_profile(), 950), (_glue_profile(), 780),
                    (_bivalent_profile(), 300), ({}, 950), ({}, 300)):
        _, v = _call(prof, g, weight=w)
        assert v["moa_call"] in mc.MOA_CALLS
        assert v["moa_basis"] in mc.MOA_BASES


def test_call_and_basis_vocabularies():
    # the size label is a column beside the call, not a value of it
    assert set(mc.MOA_CALLS) == {"glue_like", "bivalent_like", "ambiguous"}
    assert set(mc.MOA_BASES) == {"atom_geometry", "secondary_evidence",
                                 "inconclusive", "no_ligand_atoms"}
    assert mc.SIZE_FLAG == "size_excluded_bivalency"
    assert mc.SIZE_FLAG in mc.MOA_COLUMNS


def test_every_criterion_is_documented_and_directed():
    for c in mc.SECONDARY_CRITERIA:
        assert c.votes_for in ("bivalent_like", "glue_like")
        assert c.description and c.rationale
    for r in mc.GEOMETRY_RULES:
        assert r.call in ("bivalent_like", "glue_like")
        assert r.statement


def test_secondary_criteria_can_reach_either_call():
    votes = {c.votes_for for c in mc.SECONDARY_CRITERIA}
    assert votes == {"bivalent_like", "glue_like"}


def test_describe_rules_lists_every_rule_with_its_declared_thresholds():
    text = mc.describe_rules()
    for r in mc.GEOMETRY_RULES:
        assert r.code in text
    for c in mc.SECONDARY_CRITERIA:
        assert c.name in text
    for value in (mc.SIZE_EXCLUSION_CEILING, mc.MIN_END_ATOMS,
                  mc.SEPARATED_MIN_BONDS, mc.NEIGHBOUR_MAX_BONDS):
        assert str(value) in text


@pytest.mark.skipif(not NOTEBOOK.exists(), reason="notebook not present")
def test_the_notebook_documents_every_rule():
    """
    The mechanism step's markdown must name every rule and criterion and state
    the declared thresholds, so the documentation cannot drift from the code.
    """
    nb = json.loads(NOTEBOOK.read_text())
    cells = [''.join(c["source"]) for c in nb["cells"]
             if c["cell_type"] == "markdown"]
    md = next(c for c in cells if "id='step-5-5b'" in c)
    for r in mc.GEOMETRY_RULES:
        assert r.code in md, r.code
    for c in mc.SECONDARY_CRITERIA:
        assert c.name in md, c.name
    for v in mc.MOA_CALLS:
        assert v in md, v
    for v in mc.MOA_BASES:
        assert v in md, v
    for number in (mc.SIZE_EXCLUSION_CEILING, mc.MIN_END_ATOMS, mc.MIN_CORE_ATOMS,
                   mc.MAX_STRAY_SHARED, mc.SEPARATED_MIN_BONDS, mc.NEIGHBOUR_MAX_BONDS):
        assert str(number) in md, number
    assert f"{mc.SAME_ATOMS_FRAC:.0%}" in md
    assert f"{mc.MINOR_OVERLAP_FRAC:.0%}" in md
    assert f"{mc.STRAY_SHARED_MAX_FRAC:.0%}" in md
    for name in ("moa_two_site_contact", "MIN_ANCHOR_ATOMS", "ANCHOR_FAR_BONDS", "MIN_ANCHOR_GAP"):
        assert name in md, name
    for number in (mc.MIN_ANCHOR_ATOMS, mc.ANCHOR_FAR_BONDS, mc.MIN_ANCHOR_GAP):
        assert str(number) in md, number


# ---------------------------------------------------------------------------
# Frame-level integration
# ---------------------------------------------------------------------------

def _entry_frame():
    return pd.DataFrame([
        {"pdb_id": "6boy", "system_pair": "Q04206|P03372",
         "bm_interaction_profile": {"bm1": _bivalent_profile()},
         "boundMoleculeIds_filtered": {"bm1": "LIG"},
         "residueCounts": {"1 - bm1": 10, "2 - bm1": 12}},
        {"pdb_id": "3e6y", "system_pair": "P31947|P04049",
         "bm_interaction_profile": {"bm1": _glue_profile()},
         "boundMoleculeIds_filtered": {"bm1": "LIG"},
         "residueCounts": {"1 - bm1": 12, "2 - bm1": 3}},
        {"pdb_id": "2p1n", "system_pair": "Q570C0|P49677",
         "bm_interaction_profile": {"bm1": _glue_profile()},
         "boundMoleculeIds_filtered": {"bm1": "SML"},
         "residueCounts": {}},
        {"pdb_id": "9zzz", "system_pair": "P1|P2",
         "bm_interaction_profile": {},
         "boundMoleculeIds_filtered": {},
         "residueCounts": {}},
    ])


_KW = dict(ccd_graphs={"LIG": _graph(12), "SML": _graph(12)},
           heavy_atom_lookup={"LIG": 12, "SML": 12},
           weight_lookup={"LIG": 950, "SML": 175}, progress=False)


def test_add_moa_calls_is_additive_and_complete():
    df = _entry_frame()
    out, rep = mc.add_moa_calls(df, **_KW)
    for col in df.columns:
        assert col in out.columns
    assert set(mc.MOA_COLUMNS) <= set(out.columns)
    assert len(out) == len(df)
    assert rep["n_entries"] == 4
    assert out.set_index("pdb_id")["moa_call"].to_dict() == {
        "6boy": "bivalent_like", "3e6y": "glue_like",
        "2p1n": "glue_like", "9zzz": "ambiguous"}
    assert out.set_index("pdb_id")[mc.SIZE_FLAG].astype(bool).to_dict() == {
        "6boy": False, "3e6y": False, "2p1n": True, "9zzz": False}


def test_add_moa_calls_leaves_the_weight_split_alone():
    df = _entry_frame()
    df["modality"] = ["protac", "mglue", "mglue", "protac"]
    out, _ = mc.add_moa_calls(df, **_KW)
    assert out["modality"].tolist() == df["modality"].tolist()


def test_entry_with_no_profile_is_missing_data():
    out, _ = mc.add_moa_calls(_entry_frame(), **_KW)
    row = out[out["pdb_id"] == "9zzz"].iloc[0]
    assert (row["moa_call"], row["moa_basis"]) == ("ambiguous", "no_ligand_atoms")
    assert row["moa_n_bm"] == 0


def test_per_bm_descriptors_are_retained_for_audit():
    out, _ = mc.add_moa_calls(_entry_frame(), **_KW)
    row = out[out["pdb_id"] == "6boy"].iloc[0]
    per_bm = row["moa_per_bm"]
    assert len(per_bm) == 1
    assert per_bm[0]["ccd_code"] == "LIG"
    assert per_bm[0]["n_shared"] == 0
    assert per_bm[0]["end_separation"] == 6
    assert per_bm[0]["rule"] == "B1"
    assert row["moa_bm_id"] == "bm1"
    assert row["moa_evidence"][0].startswith("B1 ")


def _two_bm_frame(second_profile, second_ccd):
    return pd.DataFrame([{
        "pdb_id": "xxxx", "system_pair": "A|B",
        "bm_interaction_profile": {"bm1": _bivalent_profile(),
                                   "bm2": second_profile},
        "boundMoleculeIds_filtered": {"bm1": "LIG", "bm2": second_ccd},
        "residueCounts": {},
    }])


def test_bound_molecule_disagreement_is_recorded():
    out, rep = mc.add_moa_calls(_two_bm_frame(_glue_profile(), "LIG"), **_KW)
    assert bool(out["moa_bm_disagreement"].iloc[0]) is True
    assert rep["n_disagreement"] == 1
    assert out["moa_n_bm"].iloc[0] == 2


def test_a_small_bound_molecule_does_not_outvote_a_decided_large_one():
    """
    An entry whose bridging molecules are a 950 Da bivalent compound and a small
    glue-like one rests on the large compound. Small molecules are classified
    now, but the entry call comes from the molecules that are big enough to be
    bivalent, so adding the small-molecule call did not change any such entry.
    """
    out, _ = mc.add_moa_calls(_two_bm_frame(_glue_profile(), "SML"), **_KW)
    row = out.iloc[0]
    assert row["moa_call"] == "bivalent_like"
    assert row["moa_bm_id"] == "bm1"
    assert bool(row[mc.SIZE_FLAG]) is False              # not every compound is small
    # the two bound molecules DID reach different calls, and that is recorded
    assert bool(row["moa_bm_disagreement"]) is True


def test_an_entry_of_small_compounds_only_gets_a_contact_call_and_the_label():
    for prof, expected in ((_glue_profile(), "glue_like"),
                           (_bivalent_profile(), "bivalent_like")):
        df = pd.DataFrame([{"pdb_id": "zzzz", "system_pair": "A|B",
                            "bm_interaction_profile": {"bm1": prof},
                            "boundMoleculeIds_filtered": {"bm1": "SML"},
                            "residueCounts": {}}])
        out, rep = mc.add_moa_calls(df, **_KW)
        assert out["moa_call"].iloc[0] == expected
        assert bool(out[mc.SIZE_FLAG].iloc[0]) is True
        assert rep["n_size_excluded"] == 1
        assert rep["calls_size_excluded"] == {expected: 1}


def test_the_flagged_entries_are_reported_for_the_validation_check():
    out, rep = mc.add_moa_calls(_entry_frame(), **_KW)
    text = mc.format_moa_report(rep)
    assert "size_excluded_bivalency = True" in text
    assert rep["n_size_excluded"] == 1 and rep["calls_size_excluded"] == {"glue_like": 1}
    assert rep["calls_not_size_excluded"]["bivalent_like"] == 1


def test_an_unresolved_large_molecule_keeps_the_entry_ambiguous():
    """A small molecule must not hide that a large one could not be decided."""
    df = pd.DataFrame([{
        "pdb_id": "yyyy", "system_pair": "A|B",
        "bm_interaction_profile": {"bm1": _glue_profile(), "bm2": {}},
        "boundMoleculeIds_filtered": {"bm1": "SML", "bm2": "LIG"},
        "residueCounts": {},
    }])
    out, _ = mc.add_moa_calls(df, **_KW)
    assert out["moa_call"].iloc[0] == "ambiguous"
    assert out["moa_bm_id"].iloc[0] == "bm2"


def test_geometry_outranks_secondary_evidence_within_an_entry():
    secondary = _profile(_c((1, 4)), _c((7, 10)), n_res=(5, 5), hbond=(4, 4))
    out, _ = mc.add_moa_calls(_two_bm_frame(secondary, "LIG"), **_KW)
    assert out["moa_basis"].iloc[0] == "atom_geometry"
    assert out["moa_bm_id"].iloc[0] == "bm1"


def test_report_shows_calls_and_bases():
    out, rep = mc.add_moa_calls(_entry_frame(), **_KW)
    text = mc.format_moa_report(rep)
    for call in mc.MOA_CALLS:
        assert call in text
    for basis in mc.MOA_BASES:
        assert basis in text
    assert rep["bases"]["atom_geometry"] == 3      # the small compound is classified too


def test_report_flags_missing_ligand_atoms():
    text = mc.format_moa_report({
        "n_entries": 100, "calls": {"ambiguous": 60, "glue_like": 40},
        "bases": {"no_ligand_atoms": 60, "atom_geometry": 40},
        "n_disagreement": 0})
    assert "by_entity_ligand_atoms" in text
    assert "**" in text


def test_report_is_quiet_when_data_is_present():
    text = mc.format_moa_report({
        "n_entries": 100, "calls": {"glue_like": 90, "ambiguous": 10},
        "bases": {"atom_geometry": 90, "inconclusive": 10},
        "n_disagreement": 0})
    assert "**" not in text


def test_report_explains_that_ambiguous_is_a_result():
    text = mc.format_moa_report({"n_entries": 10, "calls": {"ambiguous": 2},
                                 "bases": {"inconclusive": 2},
                                 "n_disagreement": 0})
    assert "not a failure" in text.lower()


# ---------------------------------------------------------------------------
# Validation against curated labels
# ---------------------------------------------------------------------------

def _labelled_frame():
    """
    Eight entries over three systems. System A holds four congeneric PROTAC
    structures; systems B and C hold two each. Entry-level agreement and
    system-level agreement must therefore differ.
    """
    rows = []
    for i in range(4):
        rows.append({"pdb_id": f"aaa{i}", "system_pair": "A",
                     "moa_call": "bivalent_like", "moa_basis": "atom_geometry",
                     "moa_evidence": [], "compound_weight": 950})
    rows += [
        {"pdb_id": "bbb0", "system_pair": "B", "moa_call": "glue_like",
         "moa_basis": "atom_geometry", "moa_evidence": [],
         "compound_weight": 780},
        {"pdb_id": "bbb1", "system_pair": "B", "moa_call": "glue_like",
         "moa_basis": "secondary_evidence", "moa_evidence": [],
         "compound_weight": 780},
        {"pdb_id": "ccc0", "system_pair": "C", "moa_call": "bivalent_like",
         "moa_basis": "atom_geometry", "moa_evidence": [],
         "compound_weight": 900},
        {"pdb_id": "ccc1", "system_pair": "C", "moa_call": "ambiguous",
         "moa_basis": "inconclusive", "moa_evidence": [],
         "compound_weight": 900},
    ]
    return pd.DataFrame(rows)


def _labels():
    d = {f"aaa{i}": "bivalent_like" for i in range(4)}
    d.update({"bbb0": "glue_like", "bbb1": "glue_like",
              "ccc0": "glue_like", "ccc1": "glue_like"})
    return d


def test_validation_scores_systems_not_entries():
    res = mc.validate_against_labels(_labelled_frame(), _labels(),
                                     weight_col="compound_weight")
    assert res["n_systems"] == 3
    assert res["n_decided"] == 7                 # the ambiguous one excluded
    assert res["entries_per_system"] > 2
    assert res["accuracy_entries"] == pytest.approx(6 / 7)
    assert res["accuracy_systems"] == pytest.approx(2 / 3)
    assert res["accuracy_systems"] != res["accuracy_entries"]


def test_validation_reports_agreement_per_basis():
    res = mc.validate_against_labels(_labelled_frame(), _labels(),
                                     weight_col="compound_weight")
    assert res["n_decided_by_basis"] == {"atom_geometry": 6,
                                         "secondary_evidence": 1}
    assert res["accuracy_entries_by_basis"]["secondary_evidence"] == 1.0
    assert res["accuracy_entries_by_basis"]["atom_geometry"] == pytest.approx(5 / 6)


def test_validation_counts_ambiguity_separately_from_disagreement():
    res = mc.validate_against_labels(_labelled_frame(), _labels(),
                                     weight_col="compound_weight")
    assert res["n_ambiguous"] == 1
    assert len(res["disagreements"]) == 1
    assert set(res["disagreements"]["pdb_id"]) == {"ccc0"}
    assert "moa_basis" in res["disagreements"].columns


def test_validation_restricts_to_the_overlap_zone():
    df = _labelled_frame()
    df.loc[df["pdb_id"] == "bbb0", "compound_weight"] = 300
    df.loc[df["pdb_id"] == "bbb0", "moa_call"] = "glue_like"
    res = mc.validate_against_labels(df, _labels(),
                                     weight_col="compound_weight")
    assert res["n_labelled_total"] == 8
    assert res["n_in_overlap_zone"] == 7
    assert "bbb0" not in set(res["disagreements"].get("pdb_id", []))
    # the small compound is not lost: it is reported on its own
    assert res["n_below_size_zone"] == 1
    assert res["below_size_zone"].to_numpy().sum() == 1


def test_validation_is_case_insensitive_on_pdb_id():
    df = _labelled_frame()
    df["pdb_id"] = df["pdb_id"].str.upper()
    res = mc.validate_against_labels(df, _labels(),
                                     weight_col="compound_weight")
    assert res["n_labelled_total"] == 8


def test_validation_survives_no_labels():
    res = mc.validate_against_labels(_labelled_frame(), {},
                                     weight_col="compound_weight")
    assert res["n_labelled_total"] == 0
    assert res["n_decided"] == 0
    assert pd.isna(res["accuracy_entries"])


def test_validation_tolerates_a_frame_without_the_evidence_column():
    """The disagreement table lists whichever descriptive columns exist."""
    df = pd.DataFrame({
        "pdb_id": ["1abc", "2abc"], "system_pair": ["a|b", "c|d"],
        "moa_call": ["glue_like", "glue_like"],
        "moa_basis": ["atom_geometry", "atom_geometry"],
        "compound_weight": [800.0, 900.0]})
    out = mc.validate_against_labels(
        df, {"1abc": "glue_like", "2abc": "bivalent_like"})
    assert list(out["disagreements"]["pdb_id"]) == ["2abc"]
    assert "moa_evidence" not in out["disagreements"].columns


# --- rule B2: a bivalent molecule with a stray contact -------------------------

def _stray_profile(extra_on_b=(2,), a=((1, 5),), b=((10, 14),)):
    """Entity 1 touches C1-C5; entity 2 touches C10-C14 and also a few atoms
    of entity 1's own patch (the contact the proximity induces)."""
    return _profile(_c(*a), _c(*b, *extra_on_b))


def test_one_stray_contact_on_the_partner_patch_does_not_stop_it_being_bivalent():
    """
    Two separate patches, but the second protein also grazes C2 of the first
    protein's patch. C2 is not on the stretch between the ends, so B1 abstains
    from calling it a linker contact; B2 recognises it as a stray contact.
    """
    prof = _stray_profile((2,))
    d, v = _call(prof, _graph(16), heavy=16)
    assert d["n_shared"] == 1
    assert d["shared_on_connection"] is False
    assert d["end_separation"] == 5
    assert (v["moa_call"], v["moa_basis"], v["rule"]) == (
        "bivalent_like", "atom_geometry", "B2")
    assert v["evidence"][0].startswith("B2 ")


def test_two_stray_contacts_are_still_tolerated():
    d, v = _call(_stray_profile((2, 3), a=((1, 7),), b=((11, 15),)),
                 _graph(16), heavy=16)
    assert d["n_shared"] == 2
    assert (v["moa_call"], v["rule"]) == ("bivalent_like", "B2")


def test_three_shared_atoms_are_no_longer_stray():
    d, v = _call(_stray_profile((2, 3, 4)), _graph(16), heavy=16)
    assert d["n_shared"] == 3
    assert v["rule"] != "B2"


def test_two_atoms_on_a_small_patch_are_too_large_a_share_to_be_a_graze():
    """A five-atom patch of which the second protein also touches two (40%):
    above the stray-share ceiling, so B2 stays silent and the call is left to
    the secondary evidence (it is not half of the patch either, so not G2)."""
    d, v = _call(_profile(_c((1, 5)), _c((9, 12), 1, 2)), _graph(12))
    assert d["shared_frac"] == pytest.approx(0.4)
    assert v["rule"] is None


def test_where_the_stray_atom_sits_does_not_matter():
    """A shared atom out on a limb (the branched molecule's X2, three bonds from
    the nearest patch) is tolerated like one next to a patch: B2 has no
    location test, only the count, the share and the separation."""
    prof = _profile(_c((1, 5)) + ["X2"], _c((12, 16)) + ["X2"])
    d, v = _call(prof, _branched_graph(), heavy=18)
    assert d["n_shared"] == 1 and d["shared_on_connection"] is False
    assert d["end_separation"] >= 4
    assert v["rule"] == "B2"


def test_b2_needs_the_bond_graph_and_abstains_without_one():
    prof = _stray_profile((2,))
    d, v = _call(prof, None, heavy=16)
    assert d["end_separation"] is None
    b2 = next(r for r in mc.GEOMETRY_RULES if r.code == "B2")
    assert b2.test(d) is None
    assert v["rule"] is None
    assert v["moa_basis"] in ("secondary_evidence", "inconclusive")


def test_b2_can_be_switched_off_to_restore_the_v120_rule(monkeypatch):
    monkeypatch.setattr(mc, "MAX_STRAY_SHARED", 0)
    _, v = _call(_stray_profile((2,)), _graph(16), heavy=16)
    assert v["rule"] != "B2"


def test_b2_never_fires_when_b1_does():
    # one atom inside the linker is B1's case
    prof = _profile(_c((1, 6), 10), _c(10, (15, 20)))
    d, v = _call(prof, _graph(20), heavy=20)
    assert mc.GEOMETRY_RULES[3].code == "B1" and mc.GEOMETRY_RULES[3].test(d)
    assert mc.GEOMETRY_RULES[4].test(d) is False
    assert v["rule"] == "B1"


def test_the_entry_report_counts_the_deciding_rule():
    row = {
        "bm_interaction_profile": {"bm1": _stray_profile((2,))},
        "boundMoleculeIds_filtered": {"bm1": "LIG"},
        "residueCounts": {},
    }
    df = pd.DataFrame([row])
    out, rep = mc.add_moa_calls(df, ccd_graphs={"LIG": _graph(16)},
                                heavy_atom_lookup={"LIG": 16},
                                weight_lookup={"LIG": 950}, progress=False)
    assert out["moa_call"].tolist() == ["bivalent_like"]
    assert rep["by_rule"] == {"B2": 1}
    assert "B2" in mc.format_moa_report(rep)


def test_an_inconclusive_call_shows_the_numbers_the_geometry_rules_saw():
    """Three bonds apart: neither neighbouring nor separated. The evidence says
    so, so an entry that misses a rule can be read without recomputing it."""
    prof = _profile(_c((1, 4)), _c((7, 10)), n_res=(5, 5))
    _, v = _call(prof, _graph(12))
    first = v["evidence"][0]
    assert first.startswith("geometry inconclusive (own atoms 4/4; shared 0 = 0.00")
    assert "bonds between own patches 3" in first


# --- rule B3 and the narrowed G3: one junction contact is not neighbourliness ------

def _junction_profile(a=(1, 8), b=(10, 17), shared=()):
    """Entity 1 touches C1-C8, entity 2 touches C10-C17 on a 17-atom chain:
    C9 between them, so the patches are 2 bonds apart (G3 under v1.2.0), but each
    side has six or more atoms at least four bonds from the other patch."""
    return _profile(_c(a), _c(b, *shared))


def test_a_single_junction_contact_no_longer_makes_large_patches_neighbours():
    d, v = _call(_junction_profile(), _graph(17), heavy=17)
    assert d["end_separation"] == 2
    assert d["n_core_a"] >= 6 and d["n_core_b"] >= 6
    assert (v["moa_call"], v["rule"]) == ("bivalent_like", "B3")
    assert mc.GEOMETRY_RULES[2].test(d) is False       # G3 does not fire
    assert "core atoms" in v["evidence"][0] or v["evidence"][0].startswith("B3 ")


def test_small_patches_two_bonds_apart_are_still_neighbours():
    """Four own atoms each: no side has six core atoms, so G3 decides as before."""
    d, v = _call(_profile(_c((1, 4)), _c((6, 9))), _graph(12))
    assert d["end_separation"] == 2
    assert (v["moa_call"], v["rule"]) == ("glue_like", "G3")


def test_one_side_without_a_core_keeps_g3():
    """Entity 2's patch lies next to entity 1's: only a few of its atoms are four
    or more bonds away, so there is no second moiety."""
    d, v = _call(_profile(_c((1, 12)), _c((14, 17))), _graph(17), heavy=17)
    assert d["end_separation"] == 2
    assert d["n_core_b"] < 6
    assert v["rule"] == "G3"


def test_b3_tolerates_three_shared_atoms_and_no_more():
    d3, v3 = _call(_junction_profile(a=(1, 12), b=(14, 24), shared=(2, 3, 4)),
                   _graph(24), heavy=24)
    assert d3["n_shared"] == 3 and d3["end_separation"] == 2
    assert v3["rule"] == "B3"
    d4, v4 = _call(_junction_profile(a=(1, 12), b=(14, 24), shared=(2, 3, 4, 5)),
                   _graph(24), heavy=24)
    assert d4["n_shared"] == 4
    assert v4["rule"] != "B3"


def test_b2_now_tolerates_three_stray_atoms():
    d, v = _call(_stray_profile((2, 3, 4), a=((1, 10),), b=((15, 22),)),
                 _graph(22), heavy=22)
    assert d["n_shared"] == 3
    assert (v["moa_call"], v["rule"]) == ("bivalent_like", "B2")


def test_b3_needs_the_bond_graph_and_abstains_without_one():
    d, v = _call(_junction_profile(), None, heavy=17)
    b3 = next(r for r in mc.GEOMETRY_RULES if r.code == "B3")
    assert b3.test(d) is None
    assert v["rule"] is None


def test_min_core_atoms_none_restores_the_v120_g3(monkeypatch):
    monkeypatch.setattr(mc, "MIN_CORE_ATOMS", None)
    _, v = _call(_junction_profile(), _graph(17), heavy=17)
    assert (v["moa_call"], v["rule"]) == ("glue_like", "G3")


def test_the_report_counts_entries_b3_took_from_g3():
    row = {
        "bm_interaction_profile": {"bm1": _junction_profile()},
        "boundMoleculeIds_filtered": {"bm1": "LIG"},
        "residueCounts": {},
    }
    out, rep = mc.add_moa_calls(pd.DataFrame([row]), ccd_graphs={"LIG": _graph(17)},
                                heavy_atom_lookup={"LIG": 17},
                                weight_lookup={"LIG": 950}, progress=False)
    assert out["moa_call"].tolist() == ["bivalent_like"]
    assert rep["by_rule"] == {"B3": 1} and rep["b3_formerly_g3"] == 1
    assert "B3" in mc.format_moa_report(rep)


# --- hydrogens in a graph whose payload names no element ----------------------------

def test_hydrogens_are_stripped_when_the_payload_has_no_element():
    """The live atom records gave no usable element: every hydrogen stayed in the
    graph and 'heavy_atoms' became the total atom count."""
    atoms = [{"atom_id": n} for n in ("C1", "C2", "O1", "H1", "HC1", "HO1", "HG")]
    bonds = [{"atom_id_1": a, "atom_id_2": b} for a, b in
             (("C1", "C2"), ("C2", "O1"), ("C1", "H1"), ("C1", "HC1"),
              ("O1", "HO1"), ("C2", "HG"), ("HG", "C1"))]
    g = mc.build_ccd_graph({"LIG": atoms}, {"LIG": bonds}, "LIG")
    assert set(g) == {"C1", "C2", "O1", "HG"}        # HG (mercury) stays, 2 bonds
    assert g["C1"] == {"C2", "HG"}


def test_cached_graphs_with_hydrogens_are_stripped_on_load():
    cached = {"A": {"C1": {"C2", "H1"}, "C2": {"C1", "H2"}, "H1": {"C1"}, "H2": {"C2"}}}
    entry = mc.GraphCacheEntry(graph=cached["A"], status="ok")
    graphs, _ = mc.fetch_ccd_graphs(["A"], cache={"A": entry}, progress=False)
    assert graphs["A"] == {"C1": {"C2"}, "C2": {"C1"}}
    assert len(graphs["A"]) == 2                     # the heavy-atom count


def test_a_hydrogen_is_not_a_bridge_for_the_geometry():
    """Distances between heavy atoms are the same with and without leaf hydrogens."""
    g = {"C1": {"C2", "H1"}, "C2": {"C1", "C3", "H2"}, "C3": {"C2", "H3"},
         "H1": {"C1"}, "H2": {"C2"}, "H3": {"C3"}}
    h = mc.strip_hydrogens(g)
    assert mc.graph_distance(g, {"C1"}, {"C3"})[0] == mc.graph_distance(h, {"C1"}, {"C3"})[0] == 2


# --- two_site_contact: a measurement beside the call -----------------------------------

def _two_site_profile(far=(1, 12), near=(21, 23), partner=(24, 30)):
    """On a 40-atom chain, entity 1 touches an anchor (`far`) and a junction stretch
    (`near`); entity 2 touches `partner`."""
    return _profile(_c(far, near), _c(partner))


def test_an_anchor_plus_a_junction_stretch_is_a_two_site_contact():
    d, _ = _call(_two_site_profile(), _graph(40), heavy=40)
    assert (d["anchor_side"], d["anchor_far_atoms"], d["anchor_near_atoms"],
            d["anchor_gap"]) == ("a", 12, 3, 9)
    assert d["two_site_contact"] is True


def test_the_flag_does_not_change_the_call():
    with_flag = _call(_two_site_profile(), _graph(40), heavy=40)[1]["moa_call"]
    old = mc.MIN_ANCHOR_ATOMS
    try:
        mc.MIN_ANCHOR_ATOMS = None
        d, v = _call(_two_site_profile(), _graph(40), heavy=40)
    finally:
        mc.MIN_ANCHOR_ATOMS = old
    assert v["moa_call"] == with_flag
    assert d["two_site_contact"] is None                 # switched off ...
    assert d["anchor_far_atoms"] == 12                    # ... descriptors remain


def test_a_contiguous_patch_is_not_two_places():
    """C1-C23 in one stretch: the far and near groups touch, gap 1."""
    d, _ = _call(_two_site_profile(far=(1, 20), near=(21, 23)), _graph(40), heavy=40)
    assert d["anchor_gap"] == 1 and d["two_site_contact"] is False


def test_separated_ends_have_no_near_group():
    """A PROTAC-like molecule with separated patches: every atom is far, nothing near."""
    d, _ = _call(_profile(_c((1, 8)), _c((20, 28))), _graph(40), heavy=40)
    assert d["anchor_near_atoms"] == 0 and d["anchor_gap"] is None
    assert d["two_site_contact"] is False


def test_the_far_group_must_reach_ten_atoms():
    d, _ = _call(_two_site_profile(far=(1, 9)), _graph(40), heavy=40)
    assert d["anchor_far_atoms"] == 9 and d["two_site_contact"] is False


def test_the_gap_must_reach_six_bonds():
    five = _call(_two_site_profile(far=(1, 16), near=(21, 22)), _graph(40), heavy=40)[0]
    six = _call(_two_site_profile(far=(1, 15), near=(21, 22)), _graph(40), heavy=40)[0]
    assert (five["anchor_gap"], five["two_site_contact"]) == (5, False)
    assert (six["anchor_gap"], six["two_site_contact"]) == (6, True)


def test_no_bond_graph_means_unknown_not_false():
    d, _ = _call(_two_site_profile(), None, heavy=40)
    assert d["two_site_contact"] is None and d["anchor_far_atoms"] is None


def test_the_side_that_meets_the_thresholds_is_reported():
    """Entity 2 is the anchored one: its descriptors, not entity 1's, are reported."""
    prof = _profile(_c((24, 30)), _c((1, 12), (21, 23)))
    d, _ = _call(prof, _graph(40), heavy=40)
    assert d["two_site_contact"] is True and d["anchor_side"] in ("a", "b")
    assert d["anchor_far_atoms"] == 12


def test_entry_level_columns_and_report():
    row = {"pdb_id": "9sv3", "bm_interaction_profile": {"bm1": _two_site_profile(),
                                                       "bm2": _profile(_c((1, 8)), _c((20, 28)))},
           "boundMoleculeIds_filtered": {"bm1": "LIG", "bm2": "LIG"}, "residueCounts": {}}
    out, rep = mc.add_moa_calls(pd.DataFrame([row]), ccd_graphs={"LIG": _graph(40)},
                                heavy_atom_lookup={"LIG": 40}, weight_lookup={"LIG": 950},
                                progress=False)
    r = out.iloc[0]
    assert bool(r["moa_two_site_contact"]) is True and r["moa_two_site_bm_id"] == "bm1"
    assert rep["n_two_site_contact"] == 1 and rep["n_two_site_unknown"] == 0
    assert "two_site_contact" in mc.format_moa_report(rep)
    assert {"moa_two_site_contact", "moa_two_site_bm_id"} <= set(mc.MOA_COLUMNS)


def test_an_entry_without_any_bond_graph_has_an_unknown_flag():
    row = {"pdb_id": "9x", "bm_interaction_profile": {"bm1": _two_site_profile()},
           "boundMoleculeIds_filtered": {"bm1": "LIG"}, "residueCounts": {}}
    out, rep = mc.add_moa_calls(pd.DataFrame([row]), progress=False)
    assert pd.isna(out.iloc[0]["moa_two_site_contact"]) and rep["n_two_site_unknown"] == 1
