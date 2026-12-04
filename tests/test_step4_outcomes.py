"""Tests for scripts/step4_outcomes.py — reading Step 4's binding-sites answers."""

import pytest

from scripts.step4_outcomes import (
    FAILED,
    NO_SITE_DATA,
    OK,
    classify_entry_outcome,
    needs_molecules_check,
)


def test_all_answered_is_ok():
    assert classify_entry_outcome([200, 200, 200], 3, None) == OK


def test_every_entity_404_with_molecules_answered_is_no_site_data():
    """The 53 entries of 2026-11-18 (e.g. 8jw0: 28 entities, all 404; molecules 200)."""
    assert classify_entry_outcome([404] * 28, 28, True) == NO_SITE_DATA


@pytest.mark.parametrize("molecules_ok", [False, None])
def test_every_entity_404_without_molecules_answer_stays_failed(molecules_ok):
    """If the entry itself cannot be confirmed, it is an unanswered request."""
    assert classify_entry_outcome([404, 404], 2, molecules_ok) == FAILED


def test_partial_404_stays_failed():
    """Some entities answered, some 404: the shape of the 2026-11-25 outage."""
    assert classify_entry_outcome([200, 404, 200], 3, True) == FAILED


@pytest.mark.parametrize("bad", [500, 503, "ConnectionError", "RetryError", "bad_json"])
def test_errors_stay_failed(bad):
    assert classify_entry_outcome([bad, bad], 2, True) == FAILED
    assert classify_entry_outcome([404, bad], 2, True) == FAILED


def test_missing_requests_are_failed():
    """Fewer outcomes than entities: some request never completed."""
    assert classify_entry_outcome([404], 2, True) == FAILED
    assert classify_entry_outcome([], 2, True) == FAILED


def test_no_entities_is_ok():
    assert classify_entry_outcome([], 0, None) == OK


def test_molecules_check_only_when_every_entity_is_404():
    assert needs_molecules_check([404, 404], 2)
    assert not needs_molecules_check([404, 200], 2)
    assert not needs_molecules_check([404], 2)
    assert not needs_molecules_check([], 0)
