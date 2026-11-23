import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import compound_cache as cc


class R:
    def __init__(self, code, js=None): self.status_code, self._js = code, js
    def json(self): return self._js
    def raise_for_status(self):
        if self.status_code >= 400: raise RuntimeError(self.status_code)


class S:
    def __init__(self, fail=()): self.urls, self.fail = [], set(fail)
    def get(self, url, timeout=None):
        self.urls.append(url)
        ccd = url.rsplit("/", 1)[1]
        if ccd in self.fail: return R(503)
        return R(200, {ccd: {"x": 1}})


EPS = {"a": "https://h/a/{ccd}", "b": "https://h/b/{ccd}"}


def run(cache, build, sess, **kw):
    return cc.fetch_all_compound_annotations(
        ["AAA", "BBB"], cache=cache, build_id=build, endpoints=EPS, session=sess,
        progress=False, retry_errors=False, **kw)


def test_default_still_fetches_everything():
    cache = {}
    run(cache, "r1", S())
    s2 = S(); run(cache, "r1", s2)
    assert len(s2.urls) == 4


def test_reuse_skips_answered_requests_for_the_same_build():
    cache = {}
    run(cache, "r1", S())
    s2 = S(); res, rep = run(cache, "r1", s2, reuse_cached=True)
    assert s2.urls == []
    assert res["AAA"]["a"] == {"x": 1}
    assert rep["n_from_cache"] == 4
    assert rep["per_endpoint"]["a"]["covered"] == 2


def test_reuse_does_not_cross_builds():
    cache = {}
    run(cache, "r1", S())
    s2 = S(); run(cache, "r2", s2, reuse_cached=True)
    assert len(s2.urls) == 4


def test_reuse_still_requests_what_failed_before():
    cache = {}
    run(cache, "r1", S(fail={"AAA"}))                  # AAA errors on both endpoints
    s2 = S(); res, rep = run(cache, "r1", s2, reuse_cached=True)
    assert sorted(u.rsplit("/", 1)[1] for u in s2.urls) == ["AAA", "AAA"]
    assert res["AAA"]["a"] == {"x": 1} and res["BBB"]["b"] == {"x": 1}
