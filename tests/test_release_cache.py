"""Tests for scripts/release_cache.py: one release setting for every PDB cache."""
import datetime as dt
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from scripts import release_cache as rc          # noqa: E402


# --- the release date -------------------------------------------------------

def test_a_valid_iso_date_parses():
    assert rc.parse_release_date("2026-11-04") == dt.date(2026, 11, 4)


@pytest.mark.parametrize("bad", ["04/11/2026", "2026-13-01", "", "last week"])
def test_a_malformed_date_is_refused_with_the_expected_format(bad):
    with pytest.raises(ValueError, match="ISO date"):
        rc.parse_release_date(bad)


def test_latest_release_is_the_most_recent_wednesday_today_included():
    assert rc.latest_release_date(dt.date(2026, 11, 4)) == dt.date(2026, 11, 4)   # Wed
    assert rc.latest_release_date(dt.date(2026, 11, 8)) == dt.date(2026, 11, 4)   # Sun
    assert rc.latest_release_date(dt.date(2026, 11, 3)) == dt.date(2026, 10, 28)  # Tue


def test_current_release_with_or_without_cache_raises_no_warning():
    for exists in (True, False):
        assert rc.release_warnings("2026-11-04", cache_exists=exists,
                                   today=dt.date(2026, 11, 8)) == []


def test_old_release_without_cache_warns_that_data_would_be_mislabelled():
    w = rc.release_warnings("2026-10-14", cache_exists=False,
                            today=dt.date(2026, 11, 8))
    assert len(w) == 1 and "labelled with an older date" in w[0]


def test_old_release_with_its_cache_is_fine():
    assert rc.release_warnings("2026-10-14", cache_exists=True,
                               today=dt.date(2026, 11, 8)) == []


def test_non_wednesday_and_future_dates_warn():
    w = rc.release_warnings("2026-11-05", cache_exists=True,
                            today=dt.date(2026, 11, 8))
    assert any("Thursday" in m for m in w)
    w = rc.release_warnings("2026-11-11", cache_exists=True,
                            today=dt.date(2026, 11, 8))
    assert any("after the latest release" in m for m in w)


def test_cache_file_name_carries_the_release():
    p = rc.cache_path("out", "step4_binding_sites", "2026-11-04")
    assert p == Path("out/step4_binding_sites_2026-11-04.pkl")


# --- fingerprints -----------------------------------------------------------

def test_fingerprint_ignores_dict_and_set_order_but_not_list_order():
    a = rc.fingerprint({"b": 1, "a": 2}, {3, 1, 2})
    b = rc.fingerprint({"a": 2, "b": 1}, {1, 2, 3})
    assert a == b
    assert rc.fingerprint([1, 2]) != rc.fingerprint([2, 1])


def test_fingerprint_changes_with_any_input():
    assert rc.fingerprint(1, {"4": "NAG"}) != rc.fingerprint(2, {"4": "NAG"})
    assert rc.fingerprint(1, {"4": "NAG"}) != rc.fingerprint(1, {"4": "BMA"})


def test_fingerprint_handles_nan_and_nested_values():
    assert rc.fingerprint(float("nan")) == rc.fingerprint(float("nan"))
    assert rc.fingerprint({"a": [{"b": {1, 2}}]})


# --- the cache --------------------------------------------------------------

def test_values_survive_a_save_and_reload(tmp_path):
    p = rc.cache_path(tmp_path, "x", "2026-11-04")
    c = rc.ReleaseCache(p, "2026-11-04")
    c.put("8vl9", {"a": 1}, "fp")
    c.save()
    c2 = rc.ReleaseCache(p, "2026-11-04")
    assert c2.n_loaded == 1
    assert c2.get("8vl9", "fp") == {"a": 1}


def test_changed_inputs_are_a_miss_not_a_stale_hit(tmp_path):
    c = rc.ReleaseCache(tmp_path / "c.pkl", "2026-11-04")
    c.put("8vl9", "old", "fp1")
    assert c.get("8vl9", "fp2") is None
    assert c.get("8vl9", "fp1") == "old"


def test_a_cache_written_for_another_release_is_not_read(tmp_path):
    p = tmp_path / "c.pkl"
    old = rc.ReleaseCache(p, "2026-10-14")
    old.put("k", "v")
    old.save()
    new = rc.ReleaseCache(p, "2026-11-04")          # same file, other release
    assert len(new) == 0 and "other release" in new.summary()


def test_force_ignores_the_cache_and_replaces_it_on_save(tmp_path):
    p = tmp_path / "c.pkl"
    c = rc.ReleaseCache(p, "2026-11-04")
    c.put("k", "stale")
    c.save()
    f = rc.ReleaseCache(p, "2026-11-04", force=True)
    assert f.get("k") is None and "FORCE_REFETCH" in f.summary()
    f.put("k", "fresh")
    f.save()
    assert rc.ReleaseCache(p, "2026-11-04").get("k") == "fresh"


def test_a_corrupt_cache_is_a_refetch_not_a_crash(tmp_path):
    p = tmp_path / "c.pkl"
    p.write_bytes(b"not a pickle")
    assert len(rc.ReleaseCache(p, "2026-11-04")) == 0


def test_save_leaves_no_partial_file(tmp_path):
    p = tmp_path / "sub" / "c.pkl"
    c = rc.ReleaseCache(p, "2026-11-04")
    c.put("k", 1)
    c.save()
    assert p.exists() and not list(p.parent.glob("*.tmp"))


def test_unfingerprinted_dict_round_trip(tmp_path):
    c = rc.ReleaseCache(tmp_path / "f.pkl", "2026-11-04")
    c.update({"ATP": 1200, "NAG": 9000})
    assert c.as_dict() == {"ATP": 1200, "NAG": 9000}
    assert "ATP" in c


# --- row-wise retrieval -----------------------------------------------------

def _frame():
    return pd.DataFrame({"pdb_id": ["1abc", "2def", "3ghi"],
                         "x": [1, 2, 3]}, index=[10, 11, 12])


class _Fetch:
    """Records which rows it was asked for."""
    def __init__(self):
        self.calls = []

    def __call__(self, d):
        self.calls.append(list(d["pdb_id"]))
        return d.assign(y=d["x"] * 10, ok=True)


def test_second_run_retrieves_nothing_and_gives_the_same_frame(tmp_path):
    cache = rc.ReleaseCache(tmp_path / "r.pkl", "2026-11-04")
    f = _Fetch()
    first, rep1 = rc.retrieve_rows_cached(_frame(), f, cache)
    assert rep1["n_retrieved"] == 3 and f.calls == [["1abc", "2def", "3ghi"]]
    cache.save()

    cache2 = rc.ReleaseCache(tmp_path / "r.pkl", "2026-11-04")
    f2 = _Fetch()
    second, rep2 = rc.retrieve_rows_cached(_frame(), f2, cache2)
    assert f2.calls == [] and rep2["n_cached"] == 3
    pd.testing.assert_frame_equal(first, second)


def test_only_new_rows_are_retrieved_and_order_and_index_are_kept(tmp_path):
    cache = rc.ReleaseCache(tmp_path / "r.pkl", "2026-11-04")
    rc.retrieve_rows_cached(_frame().iloc[[0, 2]], _Fetch(), cache)
    f = _Fetch()
    out, rep = rc.retrieve_rows_cached(_frame(), f, cache)
    assert f.calls == [["2def"]] and rep["n_cached"] == 2
    assert list(out.index) == [10, 11, 12]
    assert list(out["y"]) == [10, 20, 30]


def test_changed_row_inputs_are_retrieved_again(tmp_path):
    cache = rc.ReleaseCache(tmp_path / "r.pkl", "2026-11-04")
    fp = lambda row: rc.fingerprint(row["x"])               # noqa: E731
    rc.retrieve_rows_cached(_frame(), _Fetch(), cache, fingerprint_of=fp)
    changed = _frame()
    changed.loc[11, "x"] = 99
    f = _Fetch()
    out, _ = rc.retrieve_rows_cached(changed, f, cache, fingerprint_of=fp)
    assert f.calls == [["2def"]]
    assert out.loc[11, "y"] == 990


def test_a_record_that_may_be_a_failure_is_not_stored(tmp_path):
    cache = rc.ReleaseCache(tmp_path / "r.pkl", "2026-11-04")
    out, rep = rc.retrieve_rows_cached(
        _frame(), _Fetch(), cache, cacheable=lambda key, rec: key != "2def")
    assert rep["n_not_stored"] == 1 and len(cache) == 2
    f = _Fetch()
    rc.retrieve_rows_cached(_frame(), f, cache, cacheable=lambda k, r: True)
    assert f.calls == [["2def"]]          # the unstored one is tried again


def test_the_added_columns_are_exactly_what_fetch_adds(tmp_path):
    cache = rc.ReleaseCache(tmp_path / "r.pkl", "2026-11-04")
    out, _ = rc.retrieve_rows_cached(_frame(), _Fetch(), cache)
    assert list(out.columns) == ["pdb_id", "x", "y", "ok"]


def test_duplicate_keys_are_refused(tmp_path):
    cache = rc.ReleaseCache(tmp_path / "r.pkl", "2026-11-04")
    dup = pd.concat([_frame(), _frame().iloc[[0]]], ignore_index=True)
    with pytest.raises(ValueError, match="unique"):
        rc.retrieve_rows_cached(dup, _Fetch(), cache)


def test_the_input_frame_is_not_modified(tmp_path):
    cache = rc.ReleaseCache(tmp_path / "r.pkl", "2026-11-04")
    d = _frame()
    rc.retrieve_rows_cached(d, _Fetch(), cache)
    assert list(d.columns) == ["pdb_id", "x"]


def test_empty_frame_returns_empty(tmp_path):
    cache = rc.ReleaseCache(tmp_path / "r.pkl", "2026-11-04")
    out, rep = rc.retrieve_rows_cached(_frame().iloc[0:0], _Fetch(), cache)
    assert out.empty and rep["n_rows"] == 0


def test_inplace_adds_the_columns_to_the_frame_itself(tmp_path):
    cache = rc.ReleaseCache(tmp_path / "r.pkl", "2026-11-04")
    d = _frame()
    out, _ = rc.retrieve_rows_cached(d, _Fetch(), cache, inplace=True)
    assert out is d and list(d.columns) == ["pdb_id", "x", "y", "ok"]


# ---------------------------------------------------------------------------
# Why a cache was not used, and what survives an interrupted run
# ---------------------------------------------------------------------------

def test_load_status_names_the_reason(tmp_path):
    import pickle
    rel = "2026-11-11"
    path = rc.cache_path(tmp_path, "step4_x", rel)
    c0 = rc.ReleaseCache(path, rel)
    assert c0.status == "absent" and "no file yet" in c0.describe()

    # a file for another release exists next to it
    other = rc.cache_path(tmp_path, "step4_x", "2026-11-04")
    c_old = rc.ReleaseCache(other, "2026-11-04"); c_old.put("a", 1); c_old.save()
    assert "step4_x_2026-11-04.pkl" in rc.ReleaseCache(path, rel).describe()

    # the same file renamed to this release: the stamp inside says otherwise
    other.replace(path)
    c1 = rc.ReleaseCache(path, rel)
    assert c1.status == "other_release" and "2026-11-04" in c1.describe() and len(c1) == 0

    path.write_bytes(b"garbage")
    assert rc.ReleaseCache(path, rel).status == "unreadable"
    with open(path, "wb") as fh:
        pickle.dump({"some": "dict"}, fh)
    assert rc.ReleaseCache(path, rel).status == "wrong_format"

    good = rc.ReleaseCache(path, rel); good.put("k", 1); good.save()
    c2 = rc.ReleaseCache(path, rel)
    assert c2.status == "loaded" and "1 entries loaded" in c2.describe()
    assert rc.ReleaseCache(path, rel, force=True).status == "forced"


def test_changed_inputs_are_counted_apart_from_new_entries(tmp_path):
    import pandas as pd
    df = pd.DataFrame({"pdb_id": ["a", "b", "c"], "x": [1, 2, 3]})
    cache = rc.ReleaseCache(rc.cache_path(tmp_path, "s", "2026-11-11"), "2026-11-11")
    fetch = lambda d: d.assign(y=d["x"] * 10)
    fp = lambda row: rc.fingerprint(row["x"])
    rc.retrieve_rows_cached(df.iloc[:2], fetch, cache, fingerprint_of=fp)
    df2 = df.copy(); df2.loc[0, "x"] = 99                      # 'a' changed, 'c' is new
    _, rep = rc.retrieve_rows_cached(df2, fetch, cache, fingerprint_of=fp)
    assert rep["n_retrieved"] == 2 and rep["n_changed"] == 1 and rep["n_cached"] == 1


def test_chunked_retrieval_keeps_what_finished_before_an_interruption(tmp_path):
    import pandas as pd
    import pytest
    path = rc.cache_path(tmp_path, "s", "2026-11-11")
    df = pd.DataFrame({"pdb_id": list("abcdef"), "x": range(6)})
    seen = []

    def fetch(d):
        if "e" in set(d["pdb_id"]):                             # the third chunk dies
            raise KeyboardInterrupt
        seen.extend(d["pdb_id"]); return d.assign(y=d["x"] + 100)

    with pytest.raises(KeyboardInterrupt):
        rc.retrieve_rows_cached(df, fetch, rc.ReleaseCache(path, "2026-11-11"), chunk_size=2)
    assert seen == list("abcd")
    reloaded = rc.ReleaseCache(path, "2026-11-11")
    assert len(reloaded) == 4                                   # two chunks were written

    calls = []
    out, rep = rc.retrieve_rows_cached(df, lambda d: (calls.extend(d["pdb_id"]), d.assign(y=d["x"] + 100))[1],
                                       reloaded, chunk_size=2)
    assert calls == ["e", "f"] and rep["n_cached"] == 4
    assert out["y"].tolist() == [100, 101, 102, 103, 104, 105]
