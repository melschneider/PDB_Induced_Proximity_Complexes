"""Tests for the PISA threshold-sensitivity analysis.

The published mechanism call rests on two thresholds that do most of the
classification work, so the question "is this a property of the structures or
of the cut?" has to be answerable. These tests cover the machinery that
answers it.
"""

import numpy as np
import pandas as pd
import pytest

from scripts import pdbe_pisa_data_retrieval as pisa


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------
def _flat(text: str) -> str:
    """Collapse the report's own line wrapping.

    The report wraps prose to a fixed width, so a phrase it states can span a
    newline plus indentation. Asserting on the wrapped form makes a test fail
    when the wording is reflowed rather than changed.
    """
    return " ".join(text.split())


def frame(specs):
    """specs: list of (status, has_contact, area, p, modality)."""
    rows = []
    for i, (status, contact, area, p, mod) in enumerate(specs):
        rows.append({
            "pdb_id": f"p{i:04d}",
            "pisa_fetch_status": status,
            "pisa_has_pp_contact": contact,
            "pisa_data": {"ip_area": area, "ip_p_value": p},
            "modality": mod,
        })
    return pd.DataFrame(rows)


BIG_CLEAN = ("ok", True, 1200.0, 0.02)     # large and convincing: survives
                                           # every threshold in the grid,
                                           # including area >= 1000
SMALL_WEAK = ("ok", True, 250.0, 0.40)     # only survives the default
NO_CONTACT = ("no_interface", False, 0.0, 1.0)
NO_DATA = ("not_found", False, 0.0, 1.0)


# ---------------------------------------------------------------------------
# The grid itself
# ---------------------------------------------------------------------------


def test_tightening_p_can_only_reduce_direct_calls():
    df = frame([(*BIG_CLEAN, "Molecular Glue"), (*SMALL_WEAK, "PROTAC")])
    s = pisa.mechanism_sensitivity(df, grid=[(200.0, 0.5), (200.0, 0.05)])
    direct = s.set_index("max_p_value")["n_direct"]
    assert direct[0.5] >= direct[0.05]


def test_frac_of_contacting_excludes_entries_no_threshold_can_touch():
    """frac_direct is diluted by no-data entries; frac_of_contacting is not.

    This is the distinction that decides which number the paper quotes.
    """
    df = frame([(*BIG_CLEAN, "Molecular Glue"), (*NO_DATA, "PROTAC"),
                (*NO_CONTACT, "Molecular Hook")])
    s = pisa.mechanism_sensitivity(df, grid=[(200.0, 0.5)]).iloc[0]
    assert s["frac_direct"] == pytest.approx(1 / 3)
    assert s["frac_direct_of_contacting"] == pytest.approx(1.0)


def test_grouping_adds_an_all_row_and_one_per_group():
    df = frame([(*BIG_CLEAN, "Molecular Glue"), (*BIG_CLEAN, "PROTAC")])
    s = pisa.mechanism_sensitivity(df, grid=[(200.0, 0.5)],
                                   group_col="modality")
    assert set(s["group"]) == {"ALL", "Molecular Glue", "PROTAC"}


def test_missing_pisa_data_raises_a_named_error():
    """Better than silently classifying everything as 'no PISA data'."""
    with pytest.raises(KeyError, match="pisa_data"):
        pisa.mechanism_sensitivity(pd.DataFrame({"pdb_id": ["8vl9"]}))


def test_no_network_calls_are_made(monkeypatch):
    """The whole point: this re-reads pisa_data, it does not re-fetch."""
    def boom(*a, **k):                                  # pragma: no cover
        raise AssertionError("mechanism_sensitivity made a network call")
    monkeypatch.setattr(pisa, "fetch_pisa_interfaces", boom, raising=False)
    monkeypatch.setattr(pisa, "make_session", boom, raising=False)
    df = frame([(*BIG_CLEAN, "Molecular Glue")])
    pisa.mechanism_sensitivity(df)


def test_input_frame_is_not_mutated():
    df = frame([(*BIG_CLEAN, "Molecular Glue")])
    before = set(df.columns)
    pisa.mechanism_sensitivity(df)
    assert set(df.columns) == before


# ---------------------------------------------------------------------------
# The report, including its verdict
# ---------------------------------------------------------------------------


def grid_frame(points):
    """points: {(area, p): (n, direct, weak, none)} for one ALL group."""
    rows = []
    for (a, pv), (n, d, w, no) in points.items():
        cont = d + w
        rows.append(dict(min_area=a, max_p_value=pv, group="ALL", n=n,
                         n_direct=d, n_weak_ambiguous=w, n_no_contact=no,
                         n_no_data=n - d - w - no,
                         frac_direct=d / n,
                         frac_direct_of_contacting=(d / cont if cont else float("nan"))))
    return pd.DataFrame(rows)


def test_default_is_compared_against_the_strictest_point():
    """Sorting by (area, p) puts (200, 0.05) first and (1000, 0.05) last, so
    comparing the first and last rows compares two equally strict points and
    prints a meaningless '0.0% -> 0.0%'."""
    sens = grid_frame({
        (200.0, 0.50): (100, 60, 40, 0),
        (200.0, 0.05): (100, 0, 100, 0),
        (1000.0, 0.05): (100, 0, 100, 0),
    })
    txt = pisa.format_sensitivity(sens)
    assert "60.0%  ->  0.0%" in txt
    assert "Default (area >= 200, p <= 0.50)" in txt


def test_report_attributes_the_loss_to_the_right_threshold():
    """Tightening p alone and area alone, from the default, separates them."""
    sens = grid_frame({
        (200.0, 0.50): (100, 60, 40, 0),
        (200.0, 0.10): (100, 2, 98, 0),      # p costs ~58 points
        (500.0, 0.50): (100, 55, 45, 0),     # area costs ~5 points
    })
    txt = pisa.format_sensitivity(sens)
    flat = _flat(txt)
    assert "p-value cut is doing essentially all" in flat
    assert "threshold on PISA's p-value" in flat
    assert "Do NOT call it an area-based classification" in flat


def test_verdict_names_the_significant_interface_call_not_contact_presence():
    """Contact presence is threshold-free. An earlier wording said the grid
    put the contact-presence claim at risk, which it cannot."""
    specs = ([(*BIG_CLEAN, "Molecular Glue")] * 20
             + [(*SMALL_WEAK, "PROTAC")] * 20)
    s = pisa.mechanism_sensitivity(frame(specs), group_col="modality")
    txt = _flat(pisa.format_sensitivity(s, group_col="modality"))
    assert "threshold-free" in txt
    assert "contact-presence claim is unaffected" in txt
    assert "direct vs weak/ambiguous split" in txt
