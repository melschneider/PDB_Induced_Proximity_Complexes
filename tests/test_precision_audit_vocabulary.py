"""Adjudication vocabulary of 2026-12-03: bridge_class, the narrowed
cofactor_ride_along, the new role reasons and unsure_reason
(assumptions.md §29c, §29h)."""

import math

import pandas as pd
import pytest

from scripts import precision_audit as pa


def _wl(rows):
    """rows: (stratum, size, verdict, bridge_class, fp_reason, unsure_reason)."""
    return pd.DataFrame(
        [{"audit_id": f"A{i:03d}", "stratum": s, "stratum_size": n,
          "verdict": v, "bridge_class": b, "fp_reason": f, "unsure_reason": u}
         for i, (s, n, v, b, f, u) in enumerate(rows, 1)])


def _old_wl(rows):
    """A worklist of the earlier vocabulary: no bridge_class, no unsure_reason."""
    return pd.DataFrame(
        [{"audit_id": f"A{i:03d}", "stratum": s, "stratum_size": n,
          "verdict": v, "fp_reason": f}
         for i, (s, n, v, f) in enumerate(rows, 1)])


def _prec(scored, stratum):
    ps = scored["per_stratum"].set_index("stratum")
    return ps.loc[stratum, "precision"]


def test_vocabulary_terms_present():
    assert set(pa.BRIDGE_CLASSES) == {"designed", "natural_glue"}
    for k in ("cofactor_ride_along", "constitutive_complex_ligand",
              "crystallisation_additive",
              "catalytic_cosubstrate", "single_protein_pocket",
              "peptide_additive", "homodimer_only", "other"):
        assert k in pa.FP_REASONS
    assert "partner_not_resolved" in pa.UNSURE_REASONS
    assert pa.STRUCTURAL_TP_REASONS == {
        "cofactor_ride_along", "constitutive_complex_ligand",
        "crystallisation_additive", "catalytic_cosubstrate"}
    assert pa.STRUCTURAL_TP_REASONS <= set(pa.FP_REASONS)
    assert set(pa.SCOPES) == {"structural", "induced_proximity", "designed"}
    for c in ("bridge_class", "unsure_reason"):
        assert c in pa.ADJUDICATION_COLUMNS


def test_old_worklist_scores_as_before():
    wl = _old_wl([("broad_only", 1000, "true_positive", ""),
                  ("broad_only", 1000, "false_positive", "cofactor_ride_along"),
                  ("broad_only", 1000, "false_positive", "single_protein_pocket"),
                  ("broad_only", 1000, "unsure", "")])
    st = pa.score_precision(wl, scope="structural")
    ip = pa.score_precision(wl, scope="induced_proximity")
    assert _prec(st, "broad_only") == pytest.approx(2 / 3)
    assert _prec(ip, "broad_only") == pytest.approx(1 / 3)
    assert st["n_reclassified_by_scope"] == 1


def test_natural_glue_is_true_positive_for_induced_proximity_only_not_designed():
    wl = _wl([("broad_only", 500, "true_positive", "natural_glue", "", ""),
              ("broad_only", 500, "true_positive", "designed", "", ""),
              ("broad_only", 500, "false_positive", "", "cofactor_ride_along", "")])
    ip = pa.score_precision(wl, scope="induced_proximity")
    de = pa.score_precision(wl, scope="designed")
    st = pa.score_precision(wl, scope="structural")
    assert _prec(ip, "broad_only") == pytest.approx(2 / 3)
    assert _prec(de, "broad_only") == pytest.approx(1 / 3)
    assert _prec(st, "broad_only") == pytest.approx(1.0)
    assert de["fp_reasons"].get("natural_glue") == 1
    assert ip["bridge_classes"] == {"natural_glue": 1, "designed": 1}


@pytest.mark.parametrize("reason", ["crystallisation_additive", "catalytic_cosubstrate",
                                    "cofactor_ride_along", "constitutive_complex_ligand"])
def test_role_reasons_are_structural_true_positives(reason):
    wl = _wl([("glue", 200, "false_positive", "", reason, "")])
    assert _prec(pa.score_precision(wl, scope="structural"), "glue") == 1.0
    assert _prec(pa.score_precision(wl, scope="induced_proximity"), "glue") == 0.0


@pytest.mark.parametrize("reason", ["single_protein_pocket", "crystal_packing",
                                    "homodimer_only", "peptide_additive",
                                    "annotation_error"])
def test_structural_reasons_stay_false_positive_under_every_scope(reason):
    wl = _wl([("hook", 80, "false_positive", "", reason, "")])
    for scope in pa.SCOPES:
        assert _prec(pa.score_precision(wl, scope=scope), "hook") == 0.0


def test_unspecified_bridge_class_counts_as_designed_and_is_reported():
    wl = _wl([("protac", 100, "true_positive", "", "", "")])
    de = pa.score_precision(wl, scope="designed")
    assert _prec(de, "protac") == 1.0
    assert de["n_unspecified_counted_as_designed"] == 1
    assert de["checks"]["true_positive_without_bridge_class"] == ["A001"]


def test_checks_flag_inconsistent_rows_without_correcting_them():
    wl = _wl([("glue", 200, "false_positive", "natural_glue", "", ""),
              ("glue", 200, "true_positive", "designed", "single_protein_pocket", ""),
              ("glue", 200, "true_positive", "drug", "", ""),
              ("glue", 200, "unsure", "", "", "partner_missing"),
              ("glue", 200, "true_positive", "designed", "", "partner_not_resolved")])
    ch = pa.check_vocabulary(wl)
    assert ch["bridge_class_on_non_true_positive"] == ["A001"]
    assert ch["false_positive_without_fp_reason"] == ["A001"]
    assert ch["fp_reason_on_non_false_positive"] == ["A002"]
    assert ch["unrecognised_bridge_class"] == ["drug"]
    assert ch["unrecognised_unsure_reason"] == ["partner_missing"]
    assert ch["unsure_reason_on_decided_row"] == ["A005"]
    text = pa.format_precision(pa.score_precision(wl))
    assert "vocabulary checks" in text


def test_unsure_reasons_are_counted():
    wl = _wl([("hook", 80, "unsure", "", "", "partner_not_resolved"),
              ("hook", 80, "unsure", "", "", "partner_not_resolved"),
              ("hook", 80, "true_positive", "designed", "", "")])
    sc = pa.score_precision(wl)
    assert sc["unsure_reasons"] == {"partner_not_resolved": 2}
    assert "partner_not_resolved" in pa.format_precision(sc)
    assert sc["per_stratum"].iloc[0]["precision_worst_case"] == pytest.approx(1 / 3)


def test_scoring_never_mutates_the_input_frame():
    wl = _wl([("glue", 200, "true_positive", "natural_glue", "", ""),
              ("glue", 200, "false_positive", "", "cofactor_ride_along", "")])
    before = wl.copy()
    for scope in pa.SCOPES:
        pa.score_precision(wl, scope=scope)
    pd.testing.assert_frame_equal(wl, before)


def test_results_carry_scope_and_vocabulary():
    wl = _wl([("glue", 200, "true_positive", "designed", "", "")])
    ps = pa.score_precision(wl, scope="designed")["per_stratum"]
    assert ps["scope"].tolist() == ["designed"]
    assert ps["vocabulary"].tolist() == [pa.VOCABULARY_VERSION]


def test_unknown_scope_raises():
    with pytest.raises(ValueError):
        pa.score_precision(_wl([("glue", 1, "true_positive", "designed", "", "")]),
                           scope="degrader")


def test_ensure_adjudication_columns_adds_empty_columns_only():
    wl = _old_wl([("glue", 200, "true_positive", "")])
    added = pa.ensure_adjudication_columns(wl)
    assert set(added) >= {"bridge_class", "unsure_reason"}
    assert wl.loc[0, "verdict"] == "true_positive"
    assert wl.loc[0, "bridge_class"] == ""
    assert pa.ensure_adjudication_columns(wl) == []


def test_instructions_describe_both_questions(tmp_path):
    wl = _wl([("glue", 200, "", "", "", ""), ("broad_only", 9000, "", "", "", "")])
    path = tmp_path / "precision_audit_worklist.csv"
    readme = pa.write_instructions(wl, path, random_state=20261019, allocation="equal")
    assert readme == pa.instructions_path(path)
    text = readme.read_text(encoding="utf-8")
    for term in ("natural_glue", "crystallisation_additive", "catalytic_cosubstrate",
                 "partner_not_resolved", "Two questions per row",
                 pa.VOCABULARY_VERSION, "seed 20261019", "| broad_only | 9,000 | 1 |"):
        assert term in text
    assert not path.exists()      # the worklist itself is never written


def test_empty_worklist_reports_nothing_adjudicated():
    wl = _wl([("glue", 200, "", "", "", "")])
    sc = pa.score_precision(wl)
    assert sc["n_blank"] == 1
    assert math.isnan(sc["overall"]["precision"])
    assert "Nothing adjudicated yet" in pa.format_precision(sc)


def test_designed_ligand_in_a_constitutive_complex_does_not_inflate_the_designed_reading():
    """An inhibitor at the tubulin or RabGGTase interface is designed chemistry
    that does not induce proximity: it counts for the structural reading only."""
    wl = _wl([("glue", 200, "true_positive", "designed", "", ""),
              ("glue", 200, "false_positive", "", "constitutive_complex_ligand", "")])
    assert _prec(pa.score_precision(wl, scope="structural"), "glue") == 1.0
    assert _prec(pa.score_precision(wl, scope="induced_proximity"), "glue") == 0.5
    assert _prec(pa.score_precision(wl, scope="designed"), "glue") == 0.5


def test_instructions_state_the_origin_independent_role_test(tmp_path):
    wl = _wl([("glue", 200, "", "", "", "")])
    text = pa.write_instructions(wl, tmp_path / "w.csv", random_state=1,
                                 allocation="equal").read_text(encoding="utf-8")
    assert "constitutive_complex_ligand" in text
    assert "same test applies to designed and natural ligands" in text
