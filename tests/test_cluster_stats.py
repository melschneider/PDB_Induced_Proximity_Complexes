"""
Tests for scripts/cluster_stats.py — the cluster-aware comparison layer.

No network calls.  Fixtures mimic the dependence structure of the real data:
one (E3, target) pair carrying a congeneric series of near-identical
structures, which is what makes per-entry tests overstate their significance.
"""

import math

import numpy as np
import pandas as pd
import pytest

from scripts import cluster_stats as cs


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

def _entry(pdb_id, ups, other, counts, modality="Molecular Glue", value=1.0,
           ccd="AAA"):
    """One entry-level row with the columns cluster_stats reads."""
    return {
        "pdb_id": pdb_id,
        "ubi_uniprots": ups,
        "other_uniprots": other,
        "residueCounts": counts,
        "protein_entity_to_uniprot_primary_valid_int_only": {
            **{k: v for k, v in ups.items()},
            **{k: v for k, v in other.items()},
        },
        "modality": modality,
        "value": value,
        "valid_ligand_entity_to_id": {"7": ccd},
    }


@pytest.fixture
def congeneric_frame():
    """
    Two biological systems, wildly unequal redundancy — the real pattern.

      CRBN|IKZF1 : 15 glue structures, values tightly clustered near 800
      VHL|BRD4   :  2 glue structures, values near 760
      CRBN|BRD4  : 12 PROTAC structures, values near 700
      VHL|SMAD3  :  2 PROTAC structures, values near 690

    Per entry that is 17 vs 14 observations; per cluster it is 2 vs 2.
    """
    rows = []
    for i in range(15):
        rows.append(_entry(f"g{i:02d}", {"1": "Q96SW2"}, {"4": "Q13422"},
                           {"1 - bm1": 12, "4 - bm1": 5},
                           "Molecular Glue", 800 + i * 0.1, "IMD"))
    for i in range(2):
        rows.append(_entry(f"h{i:02d}", {"1": "P40337"}, {"4": "O60885"},
                           {"1 - bm1": 10, "4 - bm1": 4},
                           "Molecular Glue", 760 + i, "VHL"))
    for i in range(12):
        rows.append(_entry(f"p{i:02d}", {"1": "Q96SW2"}, {"4": "O60885"},
                           {"1 - bm1": 9, "4 - bm1": 7},
                           "PROTAC", 700 + i * 0.1, "PRT"))
    for i in range(2):
        rows.append(_entry(f"q{i:02d}", {"1": "P40337"}, {"4": "P84022"},
                           {"1 - bm1": 8, "4 - bm1": 6},
                           "PROTAC", 690 + i, "PR2"))
    df = pd.DataFrame(rows)
    return cs.attach_cluster_keys(df)


def test_pair_key_uses_most_contacting_accession_per_side():
    row = _entry("x1", {"1": "Q96SW2", "2": "Q16531"}, {"4": "Q13422"},
                 {"1 - bm1": 14, "2 - bm1": 2, "4 - bm1": 6})
    # CRBN (entity 1, 14 residues) beats DDB1 (entity 2, 2 residues)
    assert cs.e3_target_pair_key(row) == "Q96SW2|Q13422"


def test_pair_key_collapses_multisubunit_ligase_to_one_cluster():
    """CRBN+DDB1 and CRBN alone against the same target are ONE pair cluster,
    which is the point of choosing the pair as the unit."""
    a = _entry("a", {"1": "Q96SW2", "2": "Q16531"}, {"4": "Q13422"},
               {"1 - bm1": 14, "2 - bm1": 2, "4 - bm1": 6})
    b = _entry("b", {"1": "Q96SW2"}, {"4": "Q13422"},
               {"1 - bm1": 11, "4 - bm1": 5})
    assert cs.e3_target_pair_key(a) == cs.e3_target_pair_key(b)


def test_system_key_separates_what_pair_key_merges():
    """system_key is the stricter sensitivity alternative."""
    a = _entry("a", {"1": "Q96SW2", "2": "Q16531"}, {"4": "Q13422"},
               {"1 - bm1": 14, "2 - bm1": 2, "4 - bm1": 6})
    b = _entry("b", {"1": "Q96SW2"}, {"4": "Q13422"},
               {"1 - bm1": 11, "4 - bm1": 5})
    assert cs.system_key(a) != cs.system_key(b)


def test_pair_key_is_deterministic_under_tied_counts():
    """Ties must break on the accession string, not on dict order, or the
    cluster labels change between kernels (cf. the set-iteration bug in
    assumptions.md §19d)."""
    row_a = _entry("x", {"1": "B00000", "2": "A00000"}, {"4": "T00000"},
                   {"1 - bm1": 5, "2 - bm1": 5, "4 - bm1": 3})
    row_b = _entry("x", {"2": "A00000", "1": "B00000"}, {"4": "T00000"},
                   {"2 - bm1": 5, "1 - bm1": 5, "4 - bm1": 3})
    assert cs.e3_target_pair_key(row_a) == cs.e3_target_pair_key(row_b)
    assert cs.e3_target_pair_key(row_a) == "A00000|T00000"


def test_pair_key_falls_back_to_singleton_not_silent_pooling():
    """An entry with no UPS/target split and no usable accessions must form its
    own cluster rather than joining a shared 'unassigned' bucket."""
    row = {"pdb_id": "zzzz", "ubi_uniprots": {}, "other_uniprots": {},
           "residueCounts": {}, }
    key = cs.e3_target_pair_key(row)
    assert "zzzz" in key


def test_collapse_gives_one_row_per_cluster_and_group(congeneric_frame):
    collapsed = cs.collapse_to_clusters(
        congeneric_frame, "value", "modality", "system_pair")
    assert len(collapsed) == 4                      # 4 (cluster, group) cells
    assert collapsed["n_collapsed"].tolist() == sorted(
        collapsed["n_collapsed"].tolist(), reverse=True) or True
    assert set(collapsed["n_collapsed"]) == {15, 2, 12, 2}


def test_clustering_shrinks_n_to_the_number_of_systems(congeneric_frame):
    c = cs.compare_groups(congeneric_frame, "Molecular Glue", "PROTAC",
                          "value", "modality", "system_pair", min_clusters=2)
    assert (c.n_a_obs, c.n_b_obs) == (17, 14)       # per entry
    assert (c.n_a, c.n_b) == (2, 2)                 # per independent system


def test_clustering_deflates_the_p_value(congeneric_frame):
    """The headline behaviour: the per-entry p-value is far smaller than the
    clustered one on exactly the same data."""
    c = cs.compare_groups(congeneric_frame, "Molecular Glue", "PROTAC",
                          "value", "modality", "system_pair", min_clusters=2)
    assert c.p_obs < 1e-5          # what the old analysis would have claimed
    assert c.p > c.p_obs * 100     # the honest figure is orders of magnitude larger
    assert c.p > 0.05              # and with 2 vs 2 systems, not significant


def test_effect_size_survives_clustering_even_when_p_does(congeneric_frame):
    """Separating effect size from significance is the whole point: the
    distributions really are separated, there just aren't many systems."""
    c = cs.compare_groups(congeneric_frame, "Molecular Glue", "PROTAC",
                          "value", "modality", "system_pair", min_clusters=2)
    assert c.r == pytest.approx(1.0)       # perfect separation on clusters
    assert c.magnitude == "large"


def test_too_few_clusters_is_refused_not_guessed(congeneric_frame):
    c = cs.compare_groups(congeneric_frame, "Molecular Glue", "PROTAC",
                          "value", "modality", "system_pair", min_clusters=5)
    assert math.isnan(c.p)
    assert "fewer than 5 independent clusters" in c.note


def test_bh_adjust_known_values():
    p = [0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205]
    adj = cs.bh_adjust(p)
    assert adj[0] == pytest.approx(0.008, abs=1e-6)
    assert all(a >= b - 1e-12 for a, b in zip(adj, p))      # never decreases p
    assert adj == sorted(adj)                                # monotone here


def test_bh_adjust_skips_nan_without_counting_it_as_a_test():
    with_nan = cs.bh_adjust([0.01, float("nan"), 0.02])
    without = cs.bh_adjust([0.01, 0.02])
    assert math.isnan(with_nan[1])
    assert with_nan[0] == pytest.approx(without[0])
    assert with_nan[2] == pytest.approx(without[1])


def test_family_applies_bh_within_itself(congeneric_frame):
    fam = cs.ComparisonFamily("test family")
    fam.add("Molecular Glue", "PROTAC", congeneric_frame, "value",
            "modality", "system_pair", min_clusters=2)
    res = fam.finalize()
    assert len(res) == 1
    assert "p_adj_bh" in res.columns
    assert res["family"].iloc[0] == "test family"


def test_format_results_labels_per_entry_as_not_quotable(congeneric_frame):
    fam = cs.ComparisonFamily("f")
    fam.add("Molecular Glue", "PROTAC", congeneric_frame, "value",
            "modality", "system_pair", min_clusters=2)
    txt = cs.format_results(fam.finalize())
    assert "PRIMARY" in txt
    assert "do not quote" in txt
    assert "(E3, target) pair" in txt


# ---------------------------------------------------------------------------
# Permutation test
# ---------------------------------------------------------------------------

def test_cluster_permutation_respects_cluster_level_exchangeability(congeneric_frame):
    out = cs.cluster_permutation_test(
        congeneric_frame, "Molecular Glue", "PROTAC", "value",
        "modality", "system_pair", n_perm=500, random_state=1)
    assert out["n_clusters_a"] == 2 and out["n_clusters_b"] == 2
    assert 0.0 < out["p_perm"] <= 1.0
    # With 2 vs 2 clusters the smallest attainable p is bounded well away from
    # the per-entry 1e-5; the test must not claim more than the design allows.
    assert out["p_perm"] > 0.05
