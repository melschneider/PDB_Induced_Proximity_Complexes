"""scripts/keyword_search.py: the release-keyed, page-checkpointed PDBe retrieval."""
import json
import pickle

import pytest

from scripts import keyword_search as ks
from scripts import release_cache as rc

REL = "2026-11-11"
BASE_FQ = ["number_of_polymers:[1 TO *]", "interacting_ligands:*"]


class FakeSolr:
    """Answers the Solr calls of query_pdbe-style paging; records every request."""

    def __init__(self, n=5, fail_at=None):
        self.n = n
        self.fail_at = fail_at
        self.calls = []                    # (rows, start, fq, fl)

    def get(self, url, params=None, timeout=None):
        rows, start = params["rows"], params["start"]
        self.calls.append((rows, start, tuple(params["fq"]), params["fl"]))
        if self.fail_at is not None and start == self.fail_at and rows:
            raise ConnectionError("dropped")
        docs = [{"pdb_id": f"{i:04X}", "title": f"t{i}", "citation_title": f"c{i}"}
                for i in range(start, min(start + rows, self.n))]
        sess = self

        class R:
            def raise_for_status(self): pass
            def json(self): return {"response": {"numFound": sess.n, "docs": docs}}
        return R()

    def page_calls(self):
        return [c for c in self.calls if c[0]]


def _cache(tmp_path, force=False):
    return rc.ReleaseCache(rc.cache_path(tmp_path, "keyword_search_pdbe", REL), REL, force=force)


def test_all_pages_are_collected_in_order_with_reduced_fields(tmp_path):
    s = FakeSolr(n=5)
    hits = ks.fetch_query_cached(s, "glue", BASE_FQ, ["glue"], _cache(tmp_path),
                                 page_size=2, progress=False)
    assert [h["pdb_id"] for h in hits] == ["0000", "0001", "0002", "0003", "0004"]
    assert hits[3] == {"pdb_id": "0003", "title": "t3", "citation_title": "c3"}
    assert all(c[3] == "pdb_id,title,citation_title" for c in s.calls)       # fl is restricted


def test_baseline_asks_for_ids_only_and_still_returns_the_three_keys(tmp_path):
    s = FakeSolr(n=3)
    hits = ks.fetch_query_cached(s, ks.BASELINE, BASE_FQ, None, _cache(tmp_path),
                                 page_size=2, progress=False)
    assert hits == [{"pdb_id": p, "title": "", "citation_title": ""} for p in ("0000", "0001", "0002")]
    assert {c[3] for c in s.calls} == {"pdb_id"}


def test_second_run_makes_no_page_requests(tmp_path):
    ks.fetch_query_cached(FakeSolr(), "glue", BASE_FQ, ["glue"], _cache(tmp_path),
                          page_size=2, progress=False)
    s2 = FakeSolr()
    hits = ks.fetch_query_cached(s2, "glue", BASE_FQ, ["glue"], _cache(tmp_path),
                                 page_size=2, progress=False)
    assert len(hits) == 5
    assert s2.page_calls() == []                    # only the rows=0 numFound request remains


def test_an_interrupted_run_resumes_at_the_first_missing_page(tmp_path):
    with pytest.raises(ConnectionError):
        ks.fetch_query_cached(FakeSolr(n=8, fail_at=4), "glue", BASE_FQ, ["glue"],
                              _cache(tmp_path), page_size=2, save_every=1, progress=False)
    s2 = FakeSolr(n=8)
    hits = ks.fetch_query_cached(s2, "glue", BASE_FQ, ["glue"], _cache(tmp_path),
                                 page_size=2, progress=False)
    assert len(hits) == 8
    assert [c[1] for c in s2.page_calls()] == [4, 6]    # pages 0 and 2 (start 0, 2) were kept


def test_force_refetch_ignores_the_cache(tmp_path):
    ks.fetch_query_cached(FakeSolr(), "glue", BASE_FQ, ["glue"], _cache(tmp_path),
                          page_size=2, progress=False)
    s2 = FakeSolr()
    ks.fetch_query_cached(s2, "glue", BASE_FQ, ["glue"], _cache(tmp_path, force=True),
                          page_size=2, progress=False)
    assert len(s2.page_calls()) == 3


def test_changed_filters_do_not_reuse_stored_pages(tmp_path):
    ks.fetch_query_cached(FakeSolr(), "glue", BASE_FQ, ["glue"], _cache(tmp_path),
                          page_size=2, progress=False)
    s2 = FakeSolr()
    msgs = []
    ks.fetch_query_cached(s2, "glue", BASE_FQ + ["compound_weight:[150 TO 1700]"], ["glue"],
                          _cache(tmp_path), page_size=2, progress=False, say=msgs.append)
    assert len(s2.page_calls()) == 3
    assert any("other filters" in m for m in msgs)


def test_a_changed_numfound_discards_the_stored_pages_of_that_query(tmp_path):
    ks.fetch_query_cached(FakeSolr(n=5), "glue", BASE_FQ, ["glue"], _cache(tmp_path),
                          page_size=2, progress=False)
    s2 = FakeSolr(n=7)                               # the index grew: start offsets moved
    msgs = []
    hits = ks.fetch_query_cached(s2, "glue", BASE_FQ, ["glue"], _cache(tmp_path),
                                 page_size=2, progress=False, say=msgs.append)
    assert len(hits) == 7 and len(s2.page_calls()) == 4
    assert any("numFound changed" in m for m in msgs)


def test_queries_do_not_share_pages(tmp_path):
    c = _cache(tmp_path)
    ks.fetch_query_cached(FakeSolr(), "glue", BASE_FQ, ["glue"], c, page_size=2, progress=False)
    s2 = FakeSolr()
    ks.fetch_query_cached(s2, "protac", BASE_FQ, ["protac"], c, page_size=2, progress=False)
    assert len(s2.page_calls()) == 3


def test_an_empty_page_is_an_error_and_is_not_stored(tmp_path):
    class Short(FakeSolr):
        def get(self, url, params=None, timeout=None):
            r = super().get(url, params, timeout)
            if params["start"] == 2 and params["rows"]:
                class R:
                    def raise_for_status(self): pass
                    def json(self): return {"response": {"numFound": 5, "docs": []}}
                return R()
            return r
    c = _cache(tmp_path)
    with pytest.raises(RuntimeError, match="no documents"):
        ks.fetch_query_cached(Short(), "glue", BASE_FQ, ["glue"], c, page_size=2, progress=False)
    assert not c.has("glue|page|2")


def test_the_cache_file_carries_the_release(tmp_path):
    c = _cache(tmp_path)
    ks.fetch_query_cached(FakeSolr(), "glue", BASE_FQ, ["glue"], c, page_size=2, progress=False)
    assert c.path.name == "keyword_search_pdbe_2026-11-11.pkl" and c.path.exists()
    assert rc.ReleaseCache(c.path, "2026-11-04").status == "other_release"


def test_fetch_all_returns_the_four_keys_the_notebook_expects(tmp_path):
    hits = ks.fetch_all(FakeSolr(n=3), BASE_FQ, _cache(tmp_path), page_size=2, progress=False)
    assert list(hits) == ["glue", "protac", "degrad", "structural_baseline"]


def test_export_keeps_the_layout_external_validation_reads(tmp_path):
    hits = ks.fetch_all(FakeSolr(n=3), BASE_FQ, _cache(tmp_path), page_size=2, progress=False)
    p = ks.export_hits(hits, tmp_path, release=REL, base_fq=BASE_FQ)
    loaded = pickle.load(open(p, "rb"))
    assert {h["pdb_id"] for h in loaded["structural_baseline"]} == {"0000", "0001", "0002"}
    assert all({"pdb_id", "title", "citation_title"} <= set(h) for h in loaded["glue"])
    meta = json.load(open(str(p) + ".meta.json"))
    assert meta["pdb_release_date"] == REL and meta["base_fq"] == BASE_FQ
    assert meta["n_hits"]["glue"] == 3


def test_drop_prefix_removes_only_matching_keys(tmp_path):
    c = _cache(tmp_path)
    c.put("a|1", 1); c.put("a|2", 2); c.put("b|1", 3)
    assert c.drop_prefix("a|") == 2 and c.has("b|1") and not c.has("a|1")
