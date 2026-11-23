"""
Stable PDBe compound-endpoint retrieval for pipeline Step 5.6.

Why this module exists
----------------------
Step 5.6 fetches four PDBe compound endpoints for every unique bridging CCD.
Across two builds one week apart, with no code change, `compound/summary`
coverage went from 2,425/2,425 to 1,691/2,425 (70%). That was recorded as
"PDBe endpoint instability".

It almost certainly was not. The original fetcher had three properties that
together manufacture exactly this failure:

1. **A bare `requests.get` with no retry adapter.** A 429 or a 503 under rate
   limiting returned nothing and was never retried. Step 4 of the same
   pipeline mounts `Retry(total=7, backoff_factor=1)` on a Session; Step 5.6
   did not.
2. **`timeout=15`, with 4 x N tasks across 20 workers.** 2,425 compounds is
   9,700 requests. The compound endpoints are heavier than the entry
   endpoints, and 15 s is short enough that slow responses are abandoned.
3. **`except Exception: return None`, identical to the 404 return.** A
   timeout, a rate-limit rejection and a compound that genuinely has no
   record all produced `None`. Coverage could therefore fall without anything
   being reported as an error.

So the headline coverage number was partly a measure of network luck. This
module removes that:

- a Session with the same retry policy as Step 4,
- a longer timeout and lower concurrency on these specific endpoints,
- **a status per fetch** (`ok` / `not_found` / `error`), so a genuine absence
  is distinguishable from a failure,
- **a second sweep over the errors only**, at lower concurrency,
- **a persistent on-disk cache** keyed by (ccd, endpoint), so a build that
  fails to fetch something reuses the last good value instead of losing it,
- a coverage report that separates the two causes.

The cache is what makes coverage monotonic in practice: a compound once
successfully annotated stays annotated, and a later build can only improve
on it. That is a deliberate trade-off, and `cache_age_report()` exists so a
stale value is visible rather than silent.

Usage in the pipeline (Step 5.6)
--------------------------------
    from scripts import compound_cache as cc

    cache   = cc.load_cache("../outputs/compound_annotation_cache.pkl")
    results, report = cc.fetch_all_compound_annotations(
        unique_ccd_codes, cache=cache, build_id=BUILD_ID)
    cc.save_cache(cache, "../outputs/compound_annotation_cache.pkl")
    print(cc.format_coverage(report))

`results` has the same shape the old function returned —
`{ccd: {endpoint: payload_or_None}}` — so nothing downstream changes.
"""

from __future__ import annotations

import pickle
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Sequence

try:                                                   # pragma: no cover
    import requests
    from requests.adapters import HTTPAdapter
    from urllib3.util.retry import Retry
    _HAVE_REQUESTS = True
except ImportError:                                    # pragma: no cover
    _HAVE_REQUESTS = False


# --------------------------------------------------------------------------
# Endpoints
# --------------------------------------------------------------------------
# substructures and summary use the /v2/pdb/compound/ prefix;
# interaction and similarity use /v2/compound/ (no pdb/ segment).
PDBE_ENDPOINTS: dict[str, str] = {
    "substructures": "https://www.ebi.ac.uk/pdbe/api/v2/pdb/compound/substructures/{ccd}",
    "summary":       "https://www.ebi.ac.uk/pdbe/api/v2/pdb/compound/summary/{ccd}",
    "interactions":  "https://www.ebi.ac.uk/pdbe/api/v2/compound/interaction/{ccd}",
    "similarity":    "https://www.ebi.ac.uk/pdbe/api/v2/compound/similarity/{ccd}",
}

#: Fetch outcomes. Only ``not_found`` means the compound genuinely has no
#: record at that endpoint; ``error`` means we failed to find out.
STATUSES = ("ok", "not_found", "error")

#: Lower than Step 5.6's original 20. The compound endpoints return large
#: payloads (``interactions`` and ``similarity`` in particular) and are the
#: ones that were timing out.
DEFAULT_MAX_WORKERS = 8

#: Up from 15 s. A slow-but-successful response is worth waiting for; an
#: abandoned one costs a compound's annotation for the whole build.
DEFAULT_TIMEOUT = 60

#: Same policy as the Step 4 session (assumptions.md §7b).
DEFAULT_RETRY_TOTAL = 7
DEFAULT_BACKOFF = 1.0


# --------------------------------------------------------------------------
# Cache
# --------------------------------------------------------------------------
@dataclass
class CacheEntry:
    """One (ccd, endpoint) result, with the provenance to judge staleness."""
    payload: Any
    status: str
    build_id: str | None = None
    fetched_at: float = field(default_factory=time.time)


def load_cache(path: str | Path) -> dict[tuple[str, str], CacheEntry]:
    """Load the persistent annotation cache, or return an empty one.

    A corrupt or unreadable cache is treated as empty rather than fatal: the
    worst case is a full re-fetch, which is what would happen anyway.
    """
    p = Path(path)
    if not p.exists():
        return {}
    try:
        with open(p, "rb") as fh:
            data = pickle.load(fh)
    except Exception:
        return {}
    if not isinstance(data, dict):
        return {}
    # tolerate a cache written by an older version of this module
    out: dict[tuple[str, str], CacheEntry] = {}
    for k, v in data.items():
        if isinstance(v, CacheEntry):
            out[k] = v
        elif isinstance(v, dict) and "payload" in v:
            out[k] = CacheEntry(**v)
    return out


def save_cache(cache: dict[tuple[str, str], CacheEntry],
               path: str | Path) -> None:
    """Write the cache, creating the parent directory if needed."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(p.suffix + ".tmp")
    with open(tmp, "wb") as fh:
        pickle.dump(cache, fh)
    tmp.replace(p)                      # atomic, so a crash cannot truncate it


def cache_age_report(cache: dict[tuple[str, str], CacheEntry],
                     now: float | None = None) -> dict:
    """How old the cached values are, and which build last refreshed them.

    The cache makes coverage monotonic, which is desirable but hides age.
    Print this beside the coverage report so a value carried over from an
    older build is visible.
    """
    now = time.time() if now is None else now
    if not cache:
        return {"n_entries": 0, "builds": {}, "oldest_days": None,
                "newest_days": None, "median_days": None}
    ages = sorted((now - e.fetched_at) / 86400.0 for e in cache.values())
    builds: dict[str, int] = {}
    for e in cache.values():
        builds[str(e.build_id)] = builds.get(str(e.build_id), 0) + 1
    mid = len(ages) // 2
    median = ages[mid] if len(ages) % 2 else (ages[mid - 1] + ages[mid]) / 2
    return {
        "n_entries": len(cache),
        "builds": dict(sorted(builds.items(), key=lambda kv: -kv[1])),
        "oldest_days": ages[-1],
        "newest_days": ages[0],
        "median_days": median,
    }


# --------------------------------------------------------------------------
# Fetching
# --------------------------------------------------------------------------
def make_session(retry_total: int = DEFAULT_RETRY_TOTAL,
                 backoff: float = DEFAULT_BACKOFF):
    """A Session with the Step 4 retry policy mounted.

    This is the single most important difference from the original fetcher:
    a 429 or 503 is retried with backoff instead of silently becoming None.
    """
    if not _HAVE_REQUESTS:                             # pragma: no cover
        raise ImportError("compound_cache needs requests")
    s = requests.Session()
    retry = Retry(
        total=retry_total,
        backoff_factor=backoff,
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=frozenset(["GET"]),
        respect_retry_after_header=True,
    )
    adapter = HTTPAdapter(max_retries=retry, pool_maxsize=32)
    s.mount("https://", adapter)
    s.mount("http://", adapter)
    return s


def fetch_one(session, url: str, ccd: str,
              timeout: int = DEFAULT_TIMEOUT) -> tuple[Any, str]:
    """GET one compound endpoint.

    Returns ``(payload, status)``. The status is the point of this function:

    - ``ok``        — a payload was returned for this CCD
    - ``not_found`` — HTTP 404, or a 200 whose body has no key for this CCD.
      The compound genuinely has no record at this endpoint.
    - ``error``     — anything else: timeout, connection failure, a non-404
      HTTP status that survived the retries, or unparsable JSON. **We do not
      know whether a record exists**, and this is the class the original
      fetcher conflated with ``not_found``.
    """
    try:
        r = session.get(url, timeout=timeout)
        if r.status_code == 404:
            return None, "not_found"
        r.raise_for_status()
        payload = r.json().get(ccd.upper())
        if payload is None:
            return None, "not_found"
        return payload, "ok"
    except Exception:
        return None, "error"


def fetch_all_compound_annotations(
    ccd_codes: Sequence[str],
    cache: dict[tuple[str, str], CacheEntry] | None = None,
    build_id: str | None = None,
    endpoints: dict[str, str] | None = None,
    max_workers: int = DEFAULT_MAX_WORKERS,
    timeout: int = DEFAULT_TIMEOUT,
    retry_errors: bool = True,
    retry_workers: int = 3,
    session=None,
    progress: bool = True,
    reuse_cached: bool = False,
) -> tuple[dict[str, dict[str, Any]], dict]:
    """
    Fetch all compound endpoints for every CCD, stably.

    Drop-in replacement for the pipeline's own
    ``fetch_all_compound_annotations``: the first return value has the same
    ``{ccd: {endpoint: payload_or_None}}`` shape, so nothing downstream
    changes.

    What it adds
    ------------
    - retries, via :func:`make_session`
    - a second sweep over the ``error`` results only, at ``retry_workers``
      concurrency, because a failure under load often succeeds when the load
      is gone
    - cache fallback: an endpoint that still fails but has a previously
      cached ``ok`` value reuses it, rather than losing the annotation
    - a report separating genuine absences from fetch failures

    Parameters
    ----------
    cache
        Mutated in place with every ``ok`` and ``not_found`` result, so the
        caller can :func:`save_cache` it afterwards. Pass ``None`` to run
        without a cache (the old behaviour, minus the bugs).
    build_id
        Recorded on each cache entry. Use the pipeline's version or commit so
        :func:`cache_age_report` can say which build last refreshed a value.
    reuse_cached
        When True, a (ccd, endpoint) that the cache already holds as ``ok`` or
        ``not_found`` **for this same ``build_id``** is not requested again. PDBe's
        compound data does not change within a PDB release, so re-fetching all
        4 x N requests on every re-run of an unchanged release is pure cost (and
        the requests that fail every time, such as a handful of oversized
        ``interactions`` payloads, are the only ones worth retrying). Entries
        written for another build, and ``error`` results, are always requested.
        Default False keeps the original behaviour (fetch everything, cache as
        fallback only).
    """
    endpoints = endpoints or PDBE_ENDPOINTS
    ccd_codes = [c for c in dict.fromkeys(ccd_codes) if c]      # de-dup, keep order
    results: dict[str, dict[str, Any]] = {
        ccd: {ep: None for ep in endpoints} for ccd in ccd_codes
    }
    status: dict[tuple[str, str], str] = {}

    own_session = session is None
    session = session or make_session()

    def _sweep(tasks, workers):
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures = {
                pool.submit(fetch_one, session, url, ccd, timeout): (ccd, ep)
                for ccd, ep, url in tasks
            }
            for fut in as_completed(futures):
                ccd, ep = futures[fut]
                try:
                    payload, st = fut.result()
                except Exception:                      # pragma: no cover
                    payload, st = None, "error"
                results[ccd][ep] = payload
                status[(ccd, ep)] = st

    tasks = [(ccd, ep, url.format(ccd=ccd.upper()))
             for ccd in ccd_codes
             for ep, url in endpoints.items()]

    # --- reuse: skip what this build already answered ----------------------
    reused: set[tuple[str, str]] = set()
    if reuse_cached and cache:
        for ccd, ep, _ in tasks:
            e = cache.get((ccd.upper(), ep))
            if (e is not None and e.status in ("ok", "not_found")
                    and (build_id is None or e.build_id == build_id)):
                results[ccd][ep] = e.payload
                status[(ccd, ep)] = "ok_from_cache" if e.status == "ok" else "not_found"
                reused.add((ccd, ep))
        tasks = [t for t in tasks if (t[0], t[1]) not in reused]
        if progress:
            print(f"  reusing {len(reused):,} cached answers for this build; "
                  f"{len(tasks):,} request(s) left to make")
    if progress and tasks:
        print(f"  fetching {len(tasks):,} compound-endpoint requests "
              f"({len(ccd_codes):,} CCDs x {len(endpoints)} endpoints), "
              f"{max_workers} workers, {timeout}s timeout, retries on")
    if tasks:
        _sweep(tasks, max_workers)

    n_err_first = sum(1 for v in status.values() if v == "error")

    # --- second sweep: the errors only -------------------------------------
    n_recovered = 0
    if retry_errors and n_err_first:
        retry_tasks = [(ccd, ep, endpoints[ep].format(ccd=ccd.upper()))
                       for (ccd, ep), st in status.items() if st == "error"]
        if progress:
            print(f"  retrying {len(retry_tasks):,} failed request(s) at "
                  f"{retry_workers} workers")
        before = {k for k, v in status.items() if v == "error"}
        _sweep(retry_tasks, retry_workers)
        n_recovered = sum(1 for k in before if status.get(k) != "error")
        if progress:
            print(f"  recovered {n_recovered:,} of {len(retry_tasks):,} on retry")

    # --- cache reconciliation ---------------------------------------------
    n_from_cache = 0
    n_cached_new = 0
    if cache is not None:
        for (ccd, ep), st in list(status.items()):
            key = (ccd.upper(), ep)
            if (ccd, ep) in reused:
                n_from_cache += 1            # already in the cache; nothing to write
                continue
            if st in ("ok", "not_found"):
                cache[key] = CacheEntry(payload=results[ccd][ep], status=st,
                                        build_id=build_id)
                n_cached_new += 1
            else:
                prev = cache.get(key)
                if prev is not None and prev.status == "ok":
                    # A fetch failure must not lose an annotation we already
                    # have. This is what makes coverage monotonic.
                    results[ccd][ep] = prev.payload
                    status[(ccd, ep)] = "ok_from_cache"
                    n_from_cache += 1

    if own_session:
        try:
            session.close()
        except Exception:                              # pragma: no cover
            pass

    report = coverage_report(results, status, endpoints,
                             n_errors_first_pass=n_err_first,
                             n_recovered_on_retry=n_recovered,
                             n_from_cache=n_from_cache,
                             n_cache_writes=n_cached_new)
    return results, report


# --------------------------------------------------------------------------
# Reporting
# --------------------------------------------------------------------------
def coverage_report(results: dict[str, dict[str, Any]],
                    status: dict[tuple[str, str], str],
                    endpoints: dict[str, str] | None = None,
                    **extra) -> dict:
    """Per-endpoint coverage, with absence and failure counted separately."""
    endpoints = endpoints or PDBE_ENDPOINTS
    n_ccd = len(results)
    per_ep = {}
    for ep in endpoints:
        counts = {"ok": 0, "ok_from_cache": 0, "not_found": 0, "error": 0}
        for ccd in results:
            st = status.get((ccd, ep), "error")
            counts[st] = counts.get(st, 0) + 1
        covered = counts["ok"] + counts["ok_from_cache"]
        per_ep[ep] = {
            **counts,
            "covered": covered,
            "n_ccd": n_ccd,
            "frac_covered": covered / n_ccd if n_ccd else float("nan"),
            # coverage among the compounds we actually got an answer for;
            # this is the number that should be stable between builds
            "frac_covered_of_answered": (
                covered / (covered + counts["not_found"])
                if (covered + counts["not_found"]) else float("nan")
            ),
        }
    return {"n_ccd": n_ccd, "per_endpoint": per_ep, **extra}


def format_coverage(report: dict) -> str:
    """Printable coverage table.

    Reports **two** fractions per endpoint on purpose. `of all` is the number
    previous builds quoted and it moves with network conditions. `of answered`
    excludes the requests that failed, and is the number that reflects PDBe's
    actual content — the one to compare between builds.
    """
    n = report.get("n_ccd", 0)
    lines = [
        f"PDBe compound-endpoint coverage over {n:,} unique bridging CCDs",
        "",
        f"  {'endpoint':<16}{'covered':>9}{'of all':>9}{'absent':>9}"
        f"{'failed':>9}{'of answered':>13}",
    ]
    for ep, d in report.get("per_endpoint", {}).items():
        lines.append(
            f"  {ep:<16}{d['covered']:>9,}{d['frac_covered']:>8.1%}"
            f"{d['not_found']:>9,}{d['error']:>9,}"
            f"{d['frac_covered_of_answered']:>12.1%}"
        )
    err1 = report.get("n_errors_first_pass")
    if err1 is not None:
        lines += [
            "",
            f"  first pass failed       : {err1:,}",
            f"  recovered on retry      : {report.get('n_recovered_on_retry', 0):,}",
            f"  served from cache       : {report.get('n_from_cache', 0):,}",
            f"  written to cache        : {report.get('n_cache_writes', 0):,}",
        ]
    lines += [
        "",
        "  'absent' means PDBe has no record for that compound at that",
        "  endpoint (HTTP 404, or a 200 with no key). 'failed' means we could",
        "  not find out. The original fetcher reported both as absent, which",
        "  is why coverage appeared to fall 2,425 -> 1,691 between two builds",
        "  with no code change (assumptions.md §27).",
        "",
        "  Quote 'of answered' when comparing builds; quote 'of all' only",
        "  alongside the failure count.",
    ]
    if report.get("per_endpoint"):
        worst = max(report["per_endpoint"].values(), key=lambda d: d["error"])
        if worst["error"] > 0.02 * max(n, 1):
            lines += [
                "",
                "  ** WARNING ** more than 2% of requests still failed after",
                "     retries. Coverage this build is network-limited, not",
                "     content-limited. Re-run Step 5.6 before quoting any",
                "     per-compound figure.",
            ]
    return "\n".join(lines)


def reconcile_with_cache(results: dict[str, dict[str, Any]],
                         cache: dict[tuple[str, str], CacheEntry],
                         ) -> tuple[dict[str, dict[str, Any]], int]:
    """Fill ``None`` values in an existing result dict from the cache.

    For repairing a build whose Step 5.6 ran with the old fetcher: it cannot
    tell a failure from an absence, so every ``None`` is offered the cache.
    Returns the patched results and how many values were filled.
    """
    filled = 0
    for ccd, eps in results.items():
        for ep, val in eps.items():
            if val is None:
                prev = cache.get((ccd.upper(), ep))
                if prev is not None and prev.status == "ok":
                    eps[ep] = prev.payload
                    filled += 1
    return results, filled
