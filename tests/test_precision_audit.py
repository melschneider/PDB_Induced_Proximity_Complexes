"""Tests for scripts/precision_audit.py — hand-adjudicated precision."""

import pandas as pd
import pytest

from scripts import precision_audit as pa


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------
def make_df(n=120):
    rows = []
    for i in range(n):
        pid = f"p{i:03d}"
        rows.append({
            "pdb_id": pid,
            "title": f"Structure {i}",
            "deposition_year": 2020 + i % 6,
            "experimental_method": ["X-ray diffraction"],
            "resolution": 2.0 + (i % 10) / 10,
            "valid_ligand_entity_to_id": {"7": f"L{i % 7:02d}"},
            "frequency_in_pdb": {f"L{i % 7:02d}": 10 + i},
            "bridging_topology": {"bm1": "ternary_3body"},
            "interacting_protein_entities_all": ["1", "2"],
            "residueCounts": {"1 - bm1": 12, "2 - bm1": 9},
            "uniprot_names_valid_int_only": {"P1": "CRBN_HUMAN",
                                             "P2": "GSPT1_HUMAN"},
            "primary_uniprot_accessions_valid_int_only_list": ["P1", "P2"],
            "ubi_uniprots": {"1": "Q96SW2"},
            "assembly_type": "hetero",
        })
    return pd.DataFrame(rows)


MODALITY_IDS = {
    "glue":   {f"p{i:03d}" for i in range(0, 40)},
    "protac": {f"p{i:03d}" for i in range(40, 60)},
    "hook":   {f"p{i:03d}" for i in range(60, 66)},
}


# ---------------------------------------------------------------------------
# Strata
# ---------------------------------------------------------------------------


def test_overlapping_membership_goes_to_the_smallest_stratum():
    """Otherwise the rare strata are starved by the common ones."""
    overlap = {"glue": {"p000", "p001"}, "hook": {"p000"}}
    s = pa.assign_strata(make_df(5), overlap)
    df = make_df(5)
    assert s[df["pdb_id"] == "p000"].iloc[0] == "hook"
    assert s[df["pdb_id"] == "p001"].iloc[0] == "glue"


def test_sample_is_reproducible_under_the_same_seed():
    a = pa.draw_sample(make_df(), MODALITY_IDS, n=40, random_state=7)
    b = pa.draw_sample(make_df(), MODALITY_IDS, n=40, random_state=7)
    assert list(a["pdb_id"]) == list(b["pdb_id"])


def test_allocation_never_exceeds_a_stratum_population():
    s = pa.draw_sample(make_df(), MODALITY_IDS, n=100, random_state=1)
    for stratum, g in s.groupby("stratum"):
        assert len(g) <= int(g["stratum_size"].iloc[0])


def test_stratum_size_is_the_population_not_the_sample():
    s = pa.draw_sample(make_df(), MODALITY_IDS, n=40, random_state=1)
    glue = s[s["stratum"] == "glue"]
    assert int(glue["stratum_size"].iloc[0]) == 40      # population
    assert len(glue) < 40                              # sample


def test_wilson_handles_a_perfect_sample():
    """The normal approximation gives [1.0, 1.0] here, which is nonsense."""
    lo, hi = pa.wilson_interval(25, 25)
    assert hi == pytest.approx(1.0, abs=1e-9)
    assert 0.80 < lo < 0.90


def scored_frame(verdicts, strata=None, sizes=None, reasons=None):
    n = len(verdicts)
    strata = strata or ["broad_only"] * n
    sizes = sizes or [1000] * n
    return pd.DataFrame({
        "audit_id": [f"A{i:03d}" for i in range(n)],
        "pdb_id": [f"p{i:03d}" for i in range(n)],
        "stratum": strata,
        "stratum_size": sizes,
        "verdict": verdicts,
        "fp_reason": reasons or [""] * n,
    })


def test_overall_is_weighted_by_population_not_by_sample():
    """Equal allocation oversamples the small strata; an unweighted mean of
    0.8 and 0.5 would be 0.65, which is wrong for the population."""
    df = scored_frame(
        ["true_positive"] * 8 + ["false_positive"] * 2
        + ["true_positive"] * 5 + ["false_positive"] * 5,
        strata=["broad_only"] * 10 + ["hook"] * 10,
        sizes=[8000] * 10 + [46] * 10,
    )
    out = pa.score_precision(df)
    assert out["overall"]["precision"] > 0.79      # dominated by broad_only
    assert out["overall"]["precision"] < 0.80


def test_unsure_is_a_bound_not_a_discard():
    df = scored_frame(["true_positive"] * 8 + ["unsure"] * 2)
    out = pa.score_precision(df)
    r = out["per_stratum"].iloc[0]
    assert r["precision"] == pytest.approx(1.0)              # of the decided
    assert r["precision_worst_case"] == pytest.approx(0.8)   # unsure as FP


def test_unrecognised_verdicts_are_reported_not_silently_dropped():
    df = scored_frame(["true_positive", "probably fine", "false_positive"])
    out = pa.score_precision(df)
    assert "probably fine" in out["unrecognised_verdicts"]
    assert "unrecognised" in pa.format_precision(out)


def _write(tmp_path, text, encoding):
    p = tmp_path / "wl.csv"
    p.write_bytes(text.encode(encoding))
    return p


HEADER = "audit_id,pdb_id,stratum,stratum_size,verdict,fp_reason,verdict_note\n"


def test_plain_utf8_worklist_reads(tmp_path):
    p = _write(tmp_path, HEADER + "A001,8vl9,glue,160,true_positive,,\n", "utf-8")
    df, enc = pa.read_worklist(p, verbose=False)
    assert enc == "utf-8"
    assert len(df) == 1


def test_cp1252_smart_quotes_read(tmp_path):
    """The exact failure: Excel turned \"Covalent\" into curly quotes."""
    row = 'A001,8vl9,hook,46,false_positive,other,Hook not glue “Covalent”\n'
    p = _write(tmp_path, HEADER + row, "cp1252")
    df, enc = pa.read_worklist(p, verbose=False)
    assert enc in ("cp1252", "latin-1")
    assert "Covalent" in df.loc[0, "verdict_note"]


def _scoped(verdicts, reasons, strata=None, sizes=None):
    n = len(verdicts)
    return pd.DataFrame({
        "audit_id": [f"A{i:03d}" for i in range(n)],
        "pdb_id": [f"p{i:03d}" for i in range(n)],
        "stratum": strata or ["broad_only"] * n,
        "stratum_size": sizes or [8000] * n,
        "verdict": verdicts,
        "fp_reason": reasons,
    })


def test_structural_scope_counts_cofactor_ride_along_as_true():
    """A promiscuous cofactor that bridges two proteins IS a bridged pair."""
    df = _scoped(["true_positive"] + ["false_positive"] * 4,
                 [""] + ["cofactor_ride_along"] * 4)
    ip = pa.score_precision(df, scope="induced_proximity")
    st = pa.score_precision(df, scope="structural")
    assert ip["per_stratum"].iloc[0]["precision"] == pytest.approx(0.2)
    assert st["per_stratum"].iloc[0]["precision"] == pytest.approx(1.0)
    assert st["n_reclassified_by_scope"] == 4


def test_reclassification_does_not_alter_the_caller_frame():
    """Re-scoring under the other scope must need no re-adjudication."""
    df = _scoped(["false_positive"], ["cofactor_ride_along"])
    pa.score_precision(df, scope="structural")
    assert df.loc[0, "verdict"] == "false_positive"
