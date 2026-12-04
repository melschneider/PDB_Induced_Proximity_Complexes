"""
Regression tests for the v1.1 miss-classifier correction (gold_standard.py).

Each test below pins a defect that actually occurred and was SILENT — it
produced a plausible-looking miss breakdown with no error raised. That is the
only situation where a test is the sole defence (assumptions.md §20).

The defect, in one sentence: `classify_miss` reported `failed_mutual_ppi` for
178 of 483 curated structures, and measurement showed relaxing that gate
recovers 1 of them. 170 were in fact rejected by Step 2's protein-weight floor,
which the classifier never tested.
"""

from __future__ import annotations

import pytest

from scripts.gold_standard import (
    MISS_CLASSES,
    PIPELINE_STAGE,
    PROTEIN_WEIGHT_FLOOR,
    classify_miss,
    entity_weight,
    has_weight_qualifying_pair,
    is_protein_entity,
    miss_class_summary,
    mutual_ppi_pairwise,
    shared_ligand_entities,
    step2_candidate_ligands,
    shared_ligand_weights,
)


# ---------------------------------------------------------------------------
# Fixtures shaped like the real failing cases
# ---------------------------------------------------------------------------

def _prot(entity_id, weight, lig_entities=(), acc=None, partners=()):
    """One Solr protein-entity document."""
    return {
        "entity_id": entity_id,
        "molecule_type": ["Protein"],          # list-valued, as Solr sends it
        "entity_weight": weight,
        "int_lig_entity": list(lig_entities),
        "uniprot_accession": [acc] if acc else [],
        "interacting_uniprot_id": list(partners),
    }


@pytest.fixture
def peptide_client_entry():
    """A 14-3-3 / peptide-client glue complex: the shape of 170 of the 178.

    One 26 kDa presenter, one ~0.5 kDa peptide, both contacting ligand entity
    "3". Mutual PPI IS annotated, so the pre-correction classifier could not
    have reached the weight floor even in principle.
    """
    return [
        _prot("1", 26201.566, ["3"], acc="P31947", partners=["P03372"]),
        _prot("2", 433.416, ["3"], acc="P03372", partners=["P31947"]),
    ]


@pytest.fixture
def full_diagnosis():
    """A diagnosis dict where every stage passes, for selective overriding."""
    return {
        "exists": True,
        "n_protein_entities": 2,
        "has_interacting_ligand": True,
        "shared_ligand_entity": True,
        "ligand_weights": [680.0],
        "has_weight_qualifying_pair": True,
        "min_protein_weight": 26201.0,
        "mutual_ppi_pairwise": True,
        "has_bridging_instance": True,
    }


# ---------------------------------------------------------------------------
# THE regression: the weight floor must win over mutual PPI
# ---------------------------------------------------------------------------

def test_weight_floor_attributed_not_mutual_ppi(full_diagnosis):
    """The defect that cost the project a wrong headline miss class.

    A structure failing BOTH the weight floor and mutual PPI must be attributed
    to the weight floor, because Step 2 applies the floor first and relaxing the
    PPI gate cannot recover it. Pre-correction this returned failed_mutual_ppi.
    """
    d = full_diagnosis | {"has_weight_qualifying_pair": False,
                          "min_protein_weight": 433.4,
                          "mutual_ppi_pairwise": False}
    cls, detail = classify_miss("3iqv", in_final=False, in_step1=True, diagnosis=d)
    assert cls == "protein_below_weight_floor"
    assert "433" in detail


def test_weight_floor_alone_is_attributed(full_diagnosis):
    """The commoner real case: the floor fails while mutual PPI is satisfied."""
    d = full_diagnosis | {"has_weight_qualifying_pair": False,
                          "min_protein_weight": 433.4}
    cls, _ = classify_miss("3iqv", in_final=False, in_step1=True, diagnosis=d)
    assert cls == "protein_below_weight_floor"


def test_entity_sharing_attributed_not_mutual_ppi(full_diagnosis):
    """The other untested Step 2 condition, same failure mode."""
    d = full_diagnosis | {"shared_ligand_entity": False,
                          "mutual_ppi_pairwise": False}
    cls, _ = classify_miss("xxxx", in_final=False, in_step1=True, diagnosis=d)
    assert cls == "ligand_entity_not_shared"


# ---------------------------------------------------------------------------
# Stage ordering — a structure is attributed to the FIRST stage that rejects it
# ---------------------------------------------------------------------------

def test_step1_beats_every_step2_condition(full_diagnosis):
    """Step 1 was tested second-to-last pre-correction, so a Step 1 rejection
    was reported as a Step 2 one."""
    d = full_diagnosis | {"shared_ligand_entity": False,
                          "has_weight_qualifying_pair": False,
                          "mutual_ppi_pairwise": False,
                          "has_bridging_instance": False}
    cls, _ = classify_miss("xxxx", in_final=False, in_step1=False, diagnosis=d)
    assert cls == "outside_structural_prefilter"


def test_step2_beats_step4(full_diagnosis):
    """Relaxing a Step 4 condition cannot recover a structure Step 2 dropped."""
    d = full_diagnosis | {"has_weight_qualifying_pair": False,
                          "has_bridging_instance": False}
    cls, _ = classify_miss("xxxx", in_final=False, in_step1=True, diagnosis=d)
    assert cls == "protein_below_weight_floor"


def test_bridging_instance_still_reachable(full_diagnosis):
    """The class the resource exists to produce must still fire when it is the
    only failing stage."""
    d = full_diagnosis | {"has_bridging_instance": False}
    cls, _ = classify_miss("xxxx", in_final=False, in_step1=True, diagnosis=d)
    assert cls == "no_bridging_instance"


@pytest.mark.parametrize("stage_order", [
    ["outside_structural_prefilter", "ligand_entity_not_shared",
     "shared_ligand_too_light", "outside_weight_window",
     "protein_below_weight_floor", "no_uniprot_accession", "failed_mutual_ppi",
     "binding_sites_unanswered", "no_bridging_instance"],
])
def test_miss_classes_are_declared_in_pipeline_order(stage_order):
    """MISS_CLASSES ordering is load-bearing: miss_class_summary and the
    Figure 8 panel both iterate it, so a reordering silently reorders a
    published figure."""
    declared = [c for c in MISS_CLASSES if c in stage_order]
    assert declared == stage_order


def test_every_class_has_a_stage():
    assert set(MISS_CLASSES) == set(PIPELINE_STAGE)


# ---------------------------------------------------------------------------
# "Could not tell" must not be absorbed by the next test down
# ---------------------------------------------------------------------------

def test_missing_step1_evidence_is_reported(full_diagnosis):
    cls, detail = classify_miss("xxxx", in_final=False, diagnosis=full_diagnosis)
    assert cls == "undiagnosed_step1"
    assert "in_step1" in detail


def test_missing_step2_evidence_is_reported():
    d = {"exists": True, "n_protein_entities": 2, "has_interacting_ligand": True}
    cls, _ = classify_miss("xxxx", in_final=False, in_step1=True, diagnosis=d)
    assert cls == "undiagnosed_step2"


def test_pooled_mutual_ppi_never_decides(full_diagnosis):
    """The legacy pooled `mutual_ppi` key is a different test from Step 2's and
    must not produce a verdict on its own."""
    d = full_diagnosis | {"mutual_ppi": False, "mutual_ppi_pairwise": None}
    cls, _ = classify_miss("xxxx", in_final=False, in_step1=True, diagnosis=d)
    assert cls != "failed_mutual_ppi"


def test_require_mutual_ppi_false_skips_the_gate(full_diagnosis):
    """A v1.2-scope build must be diagnosable through the same code path."""
    d = full_diagnosis | {"mutual_ppi_pairwise": False,
                          "has_bridging_instance": False}
    cls, _ = classify_miss("xxxx", in_final=False, in_step1=True,
                           diagnosis=d, require_mutual_ppi=False)
    assert cls == "no_bridging_instance"


def test_legacy_baseline_still_works_but_says_so(full_diagnosis):
    cls, detail = classify_miss("xxxx", in_final=False,
                                in_structural_baseline=False,
                                diagnosis=full_diagnosis)
    assert cls == "outside_structural_prefilter"
    assert "not the pipeline's Step 1" in detail


def test_recovered_short_circuits():
    assert classify_miss("8vl9", in_final=True)[0] == "recovered"


# ---------------------------------------------------------------------------
# The Solr helpers the new classes depend on
# ---------------------------------------------------------------------------

def test_entity_weight_coerces_the_unknown_sentinel():
    """`float("Unknown")` raises and `"Unknown" or 0` is truthy — §16 Gotcha 18."""
    assert entity_weight({"entity_weight": "Unknown"}) is None
    assert entity_weight({"entity_weight": None}) is None
    assert entity_weight({}) is None
    assert entity_weight({"entity_weight": "26201.566"}) == pytest.approx(26201.566)
    assert entity_weight({"entity_weight": [433.416]}) == pytest.approx(433.416)


def test_is_protein_entity_accepts_both_conventions_and_both_shapes():
    assert is_protein_entity({"molecule_type": ["Protein"]})
    assert is_protein_entity({"molecule_type": "Protein"})
    assert is_protein_entity({"molecule_type": ["polypeptide(L)"]})
    assert not is_protein_entity({"molecule_type": ["DNA"]})
    assert not is_protein_entity({})


def test_shared_ligand_entities(peptide_client_entry):
    sharing = shared_ligand_entities(peptide_client_entry)
    assert sharing == {"3": ["1", "2"]}


def test_v11_symmetric_floor_rejects_the_peptide_client_shape(
        peptide_client_entry):
    """
    The 14-3-3 case under V1.1 SCOPE: a 26 kDa presenter and a 433 Da client
    fail a floor applied to BOTH partners. This is the measured cause of 170
    of the 178 curated misses.

    Kept as an explicit v1.1-scope test rather than deleted. The diagnostic
    must still be able to explain the published v1.1 build, and this is the
    behaviour that explains it — so the scope is now passed explicitly instead
    of riding on a default that has since changed.
    """
    verdict, w_min = has_weight_qualifying_pair(peptide_client_entry,
                                                symmetric=True)
    assert verdict is False
    assert w_min == pytest.approx(433.416)


def test_v12_asymmetric_floor_admits_the_peptide_client_shape(
        peptide_client_entry):
    """
    The same entry under the V1.2 DEFAULT. This is the scope change: 26 kDa on
    one side clears the 2000 Da anchor floor, 433 Da on the other clears the
    300 Da partner floor, so the pair qualifies.
    """
    verdict, w_min = has_weight_qualifying_pair(peptide_client_entry)
    assert verdict is True
    assert w_min == pytest.approx(433.416)


def test_the_asymmetric_floor_is_not_a_running_minimum(peptide_client_entry):
    """
    Why the per-pair test replaced the `best_min > floor` shortcut.

    A 26 kDa + 433 Da pair (min 433) QUALIFIES under the asymmetric rule, and a
    1.5 kDa + 1.4 kDa pair (min 1400) does NOT — the pair with the lower
    minimum is the one that passes, so the two rank in the opposite order to
    how they qualify. Any implementation that reduces the pairs to a single
    extremal weight before testing gets this backwards.
    """
    ok_low_min, w_low = has_weight_qualifying_pair(peptide_client_entry)
    two_small = [_prot("1", 1500.0, ["3"]), _prot("2", 1400.0, ["3"])]
    bad_high_min, w_high = has_weight_qualifying_pair(two_small)

    assert ok_low_min is True and bad_high_min is False
    assert w_low < w_high        # the qualifying pair has the SMALLER minimum


def test_weight_floor_accepts_two_real_proteins():
    docs = [_prot("1", 26201.0, ["3"]), _prot("2", 18000.0, ["3"])]
    verdict, w_min = has_weight_qualifying_pair(docs)
    assert verdict is True
    assert w_min == pytest.approx(18000.0)


def test_weight_floor_picks_the_most_favourable_pair():
    """Step 2 keeps an entry if ANY pair qualifies, so the diagnostic must
    report the best pair, not the first or the worst."""
    docs = [
        _prot("1", 26201.0, ["3"]),
        _prot("2", 433.0, ["3"]),     # fails with entity 1
        _prot("3", 18000.0, ["3"]),   # qualifies with entity 1
    ]
    verdict, w_min = has_weight_qualifying_pair(docs)
    assert verdict is True
    assert w_min == pytest.approx(18000.0)


def test_weight_floor_returns_none_when_no_weights_readable():
    docs = [_prot("1", "Unknown", ["3"]), _prot("2", None, ["3"])]
    assert has_weight_qualifying_pair(docs) == (None, None)


def test_weight_floor_threshold_matches_the_pipeline():
    """If this drifts from pipeline cell 17 the diagnostic describes a filter
    that is not the one being applied."""
    assert PROTEIN_WEIGHT_FLOOR == 2000


def test_mutual_ppi_pairwise_is_per_pair_not_pooled():
    """Pooling gives a false positive here: entity 1 names P03372 and entity 3
    IS P03372, so a pooled intersection succeeds — but no SHARING pair
    mutually annotates, which is what Step 2 requires."""
    docs = [
        _prot("1", 26201.0, ["3"], acc="P31947", partners=["P03372"]),
        _prot("2", 26000.0, ["3"], acc="Q04206", partners=[]),
        _prot("3", 26000.0, ["9"], acc="P03372", partners=["P31947"]),
    ]
    assert mutual_ppi_pairwise(docs) is False


def test_mutual_ppi_pairwise_true_when_a_sharing_pair_annotates(peptide_client_entry):
    assert mutual_ppi_pairwise(peptide_client_entry) is True


def test_mutual_ppi_pairwise_none_without_evidence():
    docs = [_prot("1", 26201.0, ["3"]), _prot("2", 26000.0, ["3"])]
    assert mutual_ppi_pairwise(docs) is None


# ---------------------------------------------------------------------------
# The summary the figure cell reads
# ---------------------------------------------------------------------------

def test_miss_class_summary_shape_and_rollup():
    classes = (["recovered"] * 190 + ["protein_below_weight_floor"] * 170
               + ["no_bridging_instance"] * 46 + ["unexplained"] * 8)
    s = miss_class_summary(classes)
    assert list(s.columns) == ["classification", "stage", "n", "share",
                               "roll_up", "description"]
    assert s["n"].sum() == 414
    floor = s[s.classification == "protein_below_weight_floor"].iloc[0]
    assert floor["stage"] == "step2"
    assert floor["roll_up"] == "scope_choice"
    assert s[s.classification == "no_bridging_instance"].iloc[0]["roll_up"] == "correct"
    # pipeline order preserved, which Figure 8 panel C depends on
    assert list(s["classification"]) == [
        "recovered", "protein_below_weight_floor", "no_bridging_instance",
        "unexplained"]


def test_miss_class_summary_flags_unrecognised_classes():
    s = miss_class_summary(["recovered", "something_new"])
    row = s[s.classification == "something_new"].iloc[0]
    assert row["roll_up"] == "needs_attention"
    assert "drifted apart" in row["description"]


# ---------------------------------------------------------------------------
# 2026-11-28: the accession requirement, and Step 4 on the candidate ligands
# ---------------------------------------------------------------------------
#
# 19 curated structures were reported `unexplained` on the 2026-11-18 build.
# Opened by hand, six had a candidate ligand contacting one protein only (a
# Step 4 rejection the diagnostic missed, because it counted ANY bound molecule),
# and Step 2's accession requirement was not tested at all.

def _prot_lig(entity_id, weight, ligs, acc=None):
    """A protein entity with `interacting_ligands` aligned to `int_lig_entity`."""
    doc = _prot(entity_id, weight, [e for e, _ in ligs], acc=acc)
    doc["interacting_ligands"] = [f"{ccd} : some name" for _, ccd in ligs]
    return doc


@pytest.fixture
def glue_entry():
    """14-3-3 + peptide sharing ligand entity 3 (5SO); a glycerol (entity 4,
    GOL, 92 Da) is also on both."""
    return [
        _prot_lig("1", 26201.0, [("3", "5SO"), ("4", "GOL")], acc="P31947"),
        _prot_lig("2", 1200.0, [("3", "5SO"), ("4", "GOL")], acc="P03372"),
    ]


def test_candidate_ligands_are_the_qualifying_ccds(glue_entry):
    ok, ccds = step2_candidate_ligands(glue_entry)
    assert ok is True
    assert ccds == {"5SO", "GOL"}


def test_candidate_ligands_apply_the_ligand_weight_floor(glue_entry):
    """With compound weights, a ligand at or below 150 Da is not a candidate,
    and a ligand with no recorded weight counts as 0 Da, as in Step 2."""
    ok, ccds = step2_candidate_ligands(glue_entry, {"5SO": 712.8, "GOL": 92.1})
    assert ccds == {"5SO"}
    ok, ccds = step2_candidate_ligands(glue_entry, {"GOL": 92.1})
    assert ccds == set()


@pytest.mark.parametrize("acc", [None, "PRO_0000058606"])
def test_peptide_without_accession_fails_step2(glue_entry, acc):
    """No accession, or only a chain-feature identifier: Step 2 drops the pair."""
    entry = [glue_entry[0], _prot_lig("2", 1200.0, [("3", "5SO")], acc=acc)]
    ok, ccds = step2_candidate_ligands(entry)
    assert ok is False
    assert ccds == set()


def test_accession_test_defers_to_the_weight_floor():
    """No pair clears the weight floor: the verdict belongs to the floor."""
    entry = [_prot_lig("1", 1500.0, [("3", "5SO")], acc="P31947"),
             _prot_lig("2", 1200.0, [("3", "5SO")])]
    ok, _ = step2_candidate_ligands(entry)
    assert ok is None


def test_accession_relaxed_reproduces_the_old_scope(glue_entry):
    entry = [glue_entry[0], _prot_lig("2", 1200.0, [("3", "5SO")], acc=None)]
    ok, ccds = step2_candidate_ligands(entry, require_real_accession=False)
    assert ok is True and ccds == {"5SO"}


def test_same_entity_twice_is_not_a_pair():
    entry = [_prot_lig("1", 26201.0, [("3", "5SO"), ("3", "5SO")], acc="P31947")]
    ok, ccds = step2_candidate_ligands(entry)
    assert ok is None and ccds == set()


def test_no_uniprot_accession_is_attributed(full_diagnosis):
    d = full_diagnosis | {"has_accession_qualifying_pair": False,
                          "has_bridging_instance": False}
    cls, _ = classify_miss("xxxx", in_final=False, in_step1=True, diagnosis=d)
    assert cls == "no_uniprot_accession"
    assert PIPELINE_STAGE[cls] == "step2"


def test_weight_floor_beats_accession(full_diagnosis):
    """Step 2 tests the weight floor first, the accession second."""
    d = full_diagnosis | {"has_weight_qualifying_pair": False,
                          "has_accession_qualifying_pair": False}
    cls, _ = classify_miss("xxxx", in_final=False, in_step1=True, diagnosis=d)
    assert cls == "protein_below_weight_floor"


def test_accession_beats_mutual_ppi(full_diagnosis):
    d = full_diagnosis | {"has_accession_qualifying_pair": False,
                          "mutual_ppi_pairwise": False}
    cls, _ = classify_miss("xxxx", in_final=False, in_step1=True, diagnosis=d,
                           require_mutual_ppi=True)
    assert cls == "no_uniprot_accession"


def test_no_bridging_instance_names_the_ligands_tested(full_diagnosis):
    d = full_diagnosis | {"has_bridging_instance": False,
                          "step4_ligands": ["OGK"]}
    cls, detail = classify_miss("xxxx", in_final=False, in_step1=True,
                                diagnosis=d)
    assert cls == "no_bridging_instance"
    assert "OGK" in detail


def test_unanswered_entity_is_not_reported_as_no_bridging(full_diagnosis):
    """A 404 for one entity is an unanswered question, as in Step 4."""
    d = full_diagnosis | {"has_bridging_instance": False,
                          "binding_sites_unanswered": ["2"]}
    cls, detail = classify_miss("xxxx", in_final=False, in_step1=True,
                                diagnosis=d)
    assert cls == "binding_sites_unanswered"
    assert "entity 2" in detail


def test_untestable_step4_is_undiagnosed_not_unexplained(full_diagnosis):
    d = full_diagnosis | {"has_bridging_instance": None}
    cls, _ = classify_miss("xxxx", in_final=False, in_step1=True, diagnosis=d)
    assert cls == "undiagnosed_step4"


def test_new_classes_roll_up_as_intended():
    df = miss_class_summary(["no_uniprot_accession", "binding_sites_unanswered",
                             "undiagnosed_step4"])
    roll = dict(zip(df["classification"], df["roll_up"]))
    assert roll == {"no_uniprot_accession": "scope_choice",
                    "binding_sites_unanswered": "needs_attention",
                    "undiagnosed_step4": "needs_attention"}


# The re-run of 2026-11-28: the designed ligand annotated against one protein,
# a light molecule against two. Step 2 then has no candidate ligand.

@pytest.fixture
def one_sided_glue():
    return [
        _prot_lig("1", 60000.0, [("3", "OGK"), ("4", "SO4")], acc="O04197"),
        _prot_lig("2", 2100.0, [("4", "SO4")], acc="Q9LMA8"),
    ]


def test_only_a_light_ligand_is_shared(one_sided_glue):
    heavy, shared = shared_ligand_weights(one_sided_glue,
                                          {"OGK": 650.0, "SO4": 96.1})
    assert heavy is False
    assert shared == {"SO4": 96.1}
    ok, ccds = step2_candidate_ligands(one_sided_glue,
                                       {"OGK": 650.0, "SO4": 96.1})
    assert ccds == set()


def test_shared_ligand_without_weight_counts_as_light(one_sided_glue):
    heavy, shared = shared_ligand_weights(one_sided_glue, {"OGK": 650.0})
    assert heavy is False and shared == {"SO4": None}


def test_heavy_shared_ligand_passes(glue_entry):
    heavy, shared = shared_ligand_weights(glue_entry, {"5SO": 712.8, "GOL": 92.1})
    assert heavy is True and shared == {"5SO": 712.8, "GOL": 92.1}


def test_shared_ligand_weights_without_weights_is_undetermined(glue_entry):
    assert shared_ligand_weights(glue_entry, None) == (None, {})


def test_shared_ligand_too_light_is_a_step2_class_before_the_floor(full_diagnosis):
    d = full_diagnosis | {"shared_ligand_above_floor": False,
                          "shared_ligands": {"SO4": 96.1, "NA": None},
                          "has_weight_qualifying_pair": False,
                          "has_bridging_instance": None}
    cls, detail = classify_miss("xxxx", in_final=False, in_step1=True, diagnosis=d)
    assert cls == "shared_ligand_too_light"
    assert PIPELINE_STAGE[cls] == "step2"
    assert "SO4 96 Da" in detail and "NA (no weight)" in detail
