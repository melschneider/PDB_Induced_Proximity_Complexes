"""
Tests for scripts/assembly_membership.py — the v1.2 compensating control that
replaces the mutual-PPI requirement.

The load-bearing tests are the failure-policy ones. Dropping the PPI gate
removes the only check that two proteins were actually together; co-membership
is what replaces it. If an undetermined verdict silently became "not together",
a bad API day would shrink the database and report it as a filter result — the
exact silent-failure pattern this project has now hit three times
(assumptions.md §27b).
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import assembly_membership as am  # noqa: E402


# ---------------------------------------------------------------------------
# Parsing
# ---------------------------------------------------------------------------

def _payload(pdb_id="6boy"):
    """Shaped like a real PDBe /entry/assembly response."""
    return {
        pdb_id: [
            {"assembly_id": "1", "form": "hetero", "preferred": True,
             "entities": [
                 {"entity_id": 1, "molecule_name": "VHL"},
                 {"entity_id": 2, "molecule_name": "BRD4"},
                 {"entity_id": 5, "molecule_name": "ligand"},
             ]},
            {"assembly_id": "2", "form": "homo", "preferred": False,
             "entities": [
                 {"entity_id": 1},
                 {"entity_id": 3},
             ]},
        ]
    }


def test_parse_assembly_response():
    mem = am.parse_assembly_response(_payload(), "6boy")
    assert mem == {"1": {"1", "2", "5"}, "2": {"1", "3"}}


def test_parse_normalises_entity_ids_to_strings():
    """
    Every entity-keyed dict in the pipeline is string-keyed (§5a). An int here
    would silently never match, making every pair undetermined.
    """
    mem = am.parse_assembly_response(_payload(), "6boy")
    assert all(isinstance(e, str) for ents in mem.values() for e in ents)


def test_parse_is_case_insensitive_on_pdb_id():
    assert am.parse_assembly_response(_payload("6boy"), "6BOY")
    assert am.parse_assembly_response({"6BOY": _payload()["6boy"]}, "6boy")


@pytest.mark.parametrize("payload", [
    None, {}, [], "error", {"6boy": None}, {"6boy": {}}, {"6boy": []},
    {"other": [{"assembly_id": "1", "entities": [{"entity_id": 1}]}]},
    {"6boy": [{"assembly_id": "1", "entities": []}]},
    {"6boy": [None, "junk"]},
])
def test_parse_returns_empty_for_unusable_payload(payload):
    assert am.parse_assembly_response(payload, "6boy") == {}


# ---------------------------------------------------------------------------
# The three-valued test
# ---------------------------------------------------------------------------

def test_co_resident_true_when_together():
    mem = am.parse_assembly_response(_payload(), "6boy")
    assert am.co_resident(mem, "1", "2") is True
    assert am.co_resident(mem, 1, 2) is True          # int tolerance
    assert am.co_resident(mem, "1", "3") is True      # together in assembly 2


def test_co_resident_false_only_when_both_seen_but_never_together():
    mem = am.parse_assembly_response(_payload(), "6boy")
    assert am.co_resident(mem, "2", "3") is False


def test_co_resident_none_when_undetermined():
    """
    None, not False. An entity absent from every assembly record is far more
    likely an entity the record does not enumerate than proof of separation.
    """
    mem = am.parse_assembly_response(_payload(), "6boy")
    assert am.co_resident(mem, "1", "99") is None     # entity not enumerated
    assert am.co_resident({}, "1", "2") is None       # fetch failed
    assert am.co_resident(None, "1", "2") is None     # no record at all
    assert am.co_resident(mem, "1", "2", assembly_ids=["7"]) is None


def test_co_resident_respects_assembly_restriction():
    mem = am.parse_assembly_response(_payload(), "6boy")
    assert am.co_resident(mem, "1", "3", assembly_ids=["2"]) is True
    assert am.co_resident(mem, "1", "3", assembly_ids=["1"]) is None
    assert am.co_resident(mem, "1", "2", assembly_ids=["1"]) is True


def test_any_assembly_is_the_default():
    """
    The default is ANY deposited assembly. An entry may deposit several, and a
    pair genuinely together in assembly 2 is genuinely together — restricting
    to assembly 1 would reject real complexes on a deposition convention.
    """
    mem = am.parse_assembly_response(_payload(), "6boy")
    assert am.co_resident(mem, "1", "3") is True
    assert am.co_resident(mem, "1", "3", assembly_ids=["1"]) is None


# ---------------------------------------------------------------------------
# Cache
# ---------------------------------------------------------------------------

def test_cache_round_trip(tmp_path):
    path = tmp_path / "asm_cache.pkl"
    cache = {
        "6boy": am.CacheEntry(membership={"1": {"1", "2"}}, status="ok",
                              build_id="v1.2.0", fetched_at=1.0),
        "9zzz": am.CacheEntry(membership={}, status="not_found",
                              build_id="v1.2.0", fetched_at=2.0),
    }
    am.save_cache(cache, path)
    back = am.load_cache(path)
    assert set(back) == {"6BOY", "9ZZZ"} or set(back) == {"6boy", "9zzz"}
    entry = back.get("6BOY") or back.get("6boy")
    assert entry.status == "ok"
    assert entry.membership == {"1": {"1", "2"}}


def test_load_cache_tolerates_missing_or_corrupt_file(tmp_path):
    assert am.load_cache(tmp_path / "absent.pkl") == {}
    bad = tmp_path / "bad.pkl"
    bad.write_bytes(b"not a pickle")
    assert am.load_cache(bad) == {}


def test_save_cache_is_atomic(tmp_path):
    """A half-written cache must never replace a good one."""
    path = tmp_path / "nested" / "c.pkl"
    am.save_cache({"6boy": am.CacheEntry({}, "ok")}, path)
    assert path.exists()
    assert not list(path.parent.glob("*.tmp"))


# ---------------------------------------------------------------------------
# THE failure policy
# ---------------------------------------------------------------------------

def _frame():
    return pd.DataFrame([
        {"pdb_id": "6boy",
         "interacting_protein_entities": [{"1": "2"}, {"2": "3"}],
         "pair_provenance": [
             {"pair": ("1", "2"), "require_mutual_ppi": False},
             {"pair": ("2", "3"), "require_mutual_ppi": False},
         ]},
        {"pdb_id": "9zzz",                   # fetch failed: nothing known
         "interacting_protein_entities": [{"1": "2"}],
         "pair_provenance": [{"pair": ("1", "2"), "require_mutual_ppi": False}]},
    ])


def _membership():
    return {"6boy": am.parse_assembly_response(_payload(), "6boy")}


def test_undetermined_pairs_are_kept_not_dropped():
    """
    THE failure policy. 9zzz has no assembly record, so its pair is
    undetermined — it must survive, and be counted. The alternative lets an
    API outage masquerade as a scientific filter.
    """
    out, rep = am.filter_pairs_by_assembly(_frame(), _membership(), verbose=False)
    assert "9zzz" in set(out["pdb_id"])
    assert rep["n_pairs_undetermined"] == 1
    assert len(out.loc[out["pdb_id"] == "9zzz",
                       "interacting_protein_entities"].iloc[0]) == 1


def test_non_co_resident_pairs_are_dropped():
    out, rep = am.filter_pairs_by_assembly(_frame(), _membership(), verbose=False)
    kept = out.loc[out["pdb_id"] == "6boy", "interacting_protein_entities"].iloc[0]
    assert kept == [{"1": "2"}]              # {"2": "3"} is never co-resident
    assert rep["n_pairs_co_resident"] == 1
    assert rep["n_pairs_dropped"] == 1


def test_total_empty_membership_drops_nothing():
    """
    The catastrophic case: every fetch failed. The result must be the input,
    not an empty database. A filter that silently returns nothing when its
    evidence is missing is the §27b pattern in its purest form.
    """
    df = _frame()
    out, rep = am.filter_pairs_by_assembly(df, {}, verbose=False)
    assert len(out) == len(df)
    assert rep["n_pairs_dropped"] == 0
    assert rep["n_pairs_undetermined"] == 3
    assert rep["n_entries_dropped"] == 0


def test_provenance_records_the_verdict():
    """
    The verdict is data, not control flow (§25d): a stricter or looser scope is
    recoverable afterwards by filtering on the provenance rather than rebuilding.
    """
    out, _ = am.filter_pairs_by_assembly(_frame(), _membership(), verbose=False)
    prov = out.loc[out["pdb_id"] == "6boy", "pair_provenance"].iloc[0]
    assert len(prov) == 1
    assert prov[0]["pair"] == ("1", "2")
    assert prov[0]["assembly_co_membership"] is True
    prov9 = out.loc[out["pdb_id"] == "9zzz", "pair_provenance"].iloc[0]
    assert prov9[0]["assembly_co_membership"] is None


def test_entry_losing_every_pair_is_dropped():
    df = pd.DataFrame([{
        "pdb_id": "6boy",
        "interacting_protein_entities": [{"2": "3"}],
        "pair_provenance": [{"pair": ("2", "3")}],
    }])
    out, rep = am.filter_pairs_by_assembly(df, _membership(), verbose=False)
    assert len(out) == 0
    assert rep["n_entries_dropped"] == 1


def test_drop_entries_without_pairs_can_be_turned_off():
    df = pd.DataFrame([{
        "pdb_id": "6boy",
        "interacting_protein_entities": [{"2": "3"}],
        "pair_provenance": [{"pair": ("2", "3")}],
    }])
    out, _ = am.filter_pairs_by_assembly(df, _membership(),
                                         drop_entries_without_pairs=False,
                                         verbose=False)
    assert len(out) == 1
    assert out["interacting_protein_entities"].iloc[0] == []


def test_filter_does_not_mutate_input():
    df = _frame()
    original = [list(p) for p in df["interacting_protein_entities"]]
    am.filter_pairs_by_assembly(df, _membership(), copy=True, verbose=False)
    assert [list(p) for p in df["interacting_protein_entities"]] == original


def test_filter_works_without_a_provenance_column():
    df = _frame().drop(columns=["pair_provenance"])
    out, rep = am.filter_pairs_by_assembly(df, _membership(), verbose=False)
    assert rep["n_pairs_dropped"] == 1
    assert "pair_provenance" not in out.columns


def test_report_warns_when_undetermined_share_is_large():
    rep = {"n_entries_before": 10, "n_entries_after": 10, "n_entries_dropped": 0,
           "n_pairs_co_resident": 10, "n_pairs_dropped": 1,
           "n_pairs_undetermined": 40}
    text = am.format_assembly_report(rep)
    assert "undetermined" in text.lower()
    assert "⚠" in text or "**" in text or "WARN" in text.upper()


def test_report_mentions_the_keep_policy():
    """
    Anyone reading the build log must be able to see that undetermined pairs
    were kept, without reading the source.
    """
    rep = {"n_entries_before": 10, "n_entries_after": 9, "n_entries_dropped": 1,
           "n_pairs_co_resident": 10, "n_pairs_dropped": 2,
           "n_pairs_undetermined": 1}
    text = am.format_assembly_report(rep).lower()
    assert "kept" in text or "retain" in text
