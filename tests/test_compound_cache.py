"""Tests for scripts/compound_cache.py — stable compound-endpoint retrieval."""

import pickle
import time

import pytest

from scripts import compound_cache as cc


# ---------------------------------------------------------------------------
# A fake session, so nothing here touches the network
# ---------------------------------------------------------------------------
class FakeResponse:
    def __init__(self, status_code=200, payload=None, raise_json=False):
        self.status_code = status_code
        self._payload = payload if payload is not None else {}
        self._raise_json = raise_json

    def raise_for_status(self):
        if self.status_code >= 400:
            raise RuntimeError(f"HTTP {self.status_code}")

    def json(self):
        if self._raise_json:
            raise ValueError("not json")
        return self._payload


class FakeSession:
    """Scripted responses keyed by a substring of the URL."""

    def __init__(self, script):
        self.script = script
        self.calls = []

    def get(self, url, timeout=None):
        self.calls.append(url)
        for needle, resp in self.script.items():
            if needle in url:
                if isinstance(resp, Exception):
                    raise resp
                if callable(resp):
                    return resp(url, len(self.calls))
                return resp
        return FakeResponse(404)

    def close(self):
        pass


# ---------------------------------------------------------------------------
# fetch_one — the status distinction is the whole point
# ---------------------------------------------------------------------------
def test_ok_returns_payload_and_ok():
    s = FakeSession({"summary": FakeResponse(200, {"EF2": [{"a": 1}]})})
    payload, status = cc.fetch_one(s, "…/summary/EF2", "ef2")
    assert status == "ok"
    assert payload == [{"a": 1}]


def test_404_is_not_found_not_error():
    s = FakeSession({"summary": FakeResponse(404)})
    payload, status = cc.fetch_one(s, "…/summary/ZZZ", "zzz")
    assert (payload, status) == (None, "not_found")


def test_timeout_is_error_not_not_found():
    """The original fetcher conflated these two, which is the whole bug."""
    s = FakeSession({"summary": TimeoutError("timed out")})
    payload, status = cc.fetch_one(s, "…/summary/EF2", "EF2")
    assert (payload, status) == (None, "error")


def test_unparsable_json_is_error():
    s = FakeSession({"summary": FakeResponse(200, raise_json=True)})
    assert cc.fetch_one(s, "…/summary/EF2", "EF2")[1] == "error"


ONE_EP = {"summary": "https://x/summary/{ccd}"}


def fetch(ccds, **kw):
    kw.setdefault("endpoints", ONE_EP)
    kw.setdefault("progress", False)
    kw.setdefault("max_workers", 2)
    return cc.fetch_all_compound_annotations(ccds, **kw)


def test_retry_sweep_recovers_a_transient_failure():
    """First call fails, second succeeds — exactly the real failure mode."""
    state = {"n": 0}

    def flaky(url, _call):
        state["n"] += 1
        if state["n"] == 1:
            raise TimeoutError("transient")
        return FakeResponse(200, {"AAA": "recovered"})

    s = FakeSession({"summary": flaky})
    results, report = fetch(["AAA"], session=s, retry_errors=True)
    assert results["AAA"]["summary"] == "recovered"
    assert report["n_errors_first_pass"] == 1
    assert report["n_recovered_on_retry"] == 1


def test_cache_fallback_preserves_an_annotation_through_a_failure():
    """The property that makes coverage monotonic."""
    cache = {("AAA", "summary"): cc.CacheEntry(payload="old", status="ok",
                                               build_id="v1.0")}
    s = FakeSession({"summary": TimeoutError("down")})
    results, report = fetch(["AAA"], session=s, cache=cache)
    assert results["AAA"]["summary"] == "old"
    assert report["n_from_cache"] == 1
    assert report["per_endpoint"]["summary"]["covered"] == 1


def test_cache_does_not_resurrect_a_genuine_404():
    """A compound PDBe now says it has no record for must not be back-filled.

    Otherwise a withdrawn compound would live in the cache forever.
    """
    cache = {("AAA", "summary"): cc.CacheEntry(payload="old", status="ok")}
    s = FakeSession({"summary": FakeResponse(404)})
    results, report = fetch(["AAA"], session=s, cache=cache)
    assert results["AAA"]["summary"] is None
    assert report["n_from_cache"] == 0
    assert cache[("AAA", "summary")].status == "not_found"


def test_coverage_separates_absence_from_failure():
    s = FakeSession({
        "summary/AAA": FakeResponse(200, {"AAA": 1}),
        "summary/BBB": FakeResponse(404),
        "summary/CCC": TimeoutError("x"),
    })
    _, report = fetch(["AAA", "BBB", "CCC"], session=s, retry_errors=False)
    d = report["per_endpoint"]["summary"]
    assert d["covered"] == 1
    assert d["not_found"] == 1
    assert d["error"] == 1
    # 1 of 3 overall, but 1 of 2 among those that answered
    assert d["frac_covered"] == pytest.approx(1 / 3)
    assert d["frac_covered_of_answered"] == pytest.approx(1 / 2)


def test_cache_round_trips(tmp_path):
    p = tmp_path / "cache.pkl"
    cache = {("AAA", "summary"): cc.CacheEntry(payload={"x": 1}, status="ok",
                                               build_id="v1.1")}
    cc.save_cache(cache, p)
    back = cc.load_cache(p)
    assert back[("AAA", "summary")].payload == {"x": 1}
    assert back[("AAA", "summary")].build_id == "v1.1"


def test_corrupt_cache_loads_empty_rather_than_raising(tmp_path):
    """A full re-fetch is a far better failure than a crashed pipeline."""
    p = tmp_path / "cache.pkl"
    p.write_bytes(b"not a pickle at all")
    assert cc.load_cache(p) == {}


def test_endpoint_urls_keep_the_two_different_prefixes():
    """substructures/summary carry pdb/; interaction/similarity do not.

    Getting this wrong returns 404 for everything, which the old fetcher
    would have reported as 'no record'.
    """
    assert "/pdb/compound/substructures/" in cc.PDBE_ENDPOINTS["substructures"]
    assert "/pdb/compound/summary/" in cc.PDBE_ENDPOINTS["summary"]
    assert "/pdb/compound/" not in cc.PDBE_ENDPOINTS["interactions"]
    assert "/pdb/compound/" not in cc.PDBE_ENDPOINTS["similarity"]
