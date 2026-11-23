"""PDBe keyword retrieval for ``keyword_search_comparison.ipynb``, with a release-keyed cache.

The notebook compares what a keyword search finds with what ProxiPDB finds. Its four
queries (three keywords and the keyword-free structural baseline, 157,327 entries in the
2026-11 window) are paged from the PDBe Solr index. That is a long retrieval, so it is

* **cached per PDB release** like every retrieval step of the main pipeline: the cache
  file name carries ``PDB_RELEASE_DATE`` (see :mod:`scripts.release_cache`), and
  ``FORCE_REFETCH`` ignores it;
* **checkpointed per page**: the cache file is written every few pages, so a session that
  dies in the middle (the WSL abort this module was written for) resumes at the first page
  it had not stored instead of starting again;
* **consistent across a resume**: before a query is resumed its ``numFound`` is asked again
  (``rows=0``, one cheap request). If it differs from the one the stored pages were taken
  under, the index has changed, ``start`` offsets no longer line up and the stored pages
  of that query are dropped. A page is never taken from a different index state than its
  neighbours.

Nothing here stores a failed request: a page enters the cache only after the response was
parsed. Cache keys carry a fingerprint of the filter list, the requested fields and the
page size, so changing ``BASE_FQ`` (or the keyword) makes the stored pages a miss rather
than silently mixing two search spaces.

The notebook still writes ``outputs/keyword_search_pdbe_hits.pkl`` (a plain dict, one list
of ``{pdb_id, title, citation_title}`` per query) because ``external_validation.ipynb``
reads that layout; ``export_hits`` writes it together with a ``.meta.json`` that records
the release and the filter list.
"""
from __future__ import annotations

import json
import os
import pickle
from pathlib import Path
from typing import Any, Callable, Iterable, Sequence

from . import release_cache as rc

PDBE_SEARCH_URL = "https://www.ebi.ac.uk/pdbe/search/pdb/select"
KEYWORDS = ("glue", "protac", "degrad")
BASELINE = "structural_baseline"

_META = "meta"                                   # key suffix: {"numFound": int}


def extract_hit(doc: dict) -> dict:
    """The three fields the notebook uses; a Solr document carries several hundred."""
    return {
        "pdb_id":         str(doc["pdb_id"]).lower(),
        "title":          doc.get("title") or doc.get("q_title") or "",
        "citation_title": doc.get("citation_title") or doc.get("q_citation_title") or "",
    }


def build_fq(base_fq: Sequence[str], keywords: Sequence[str] | None) -> list[str]:
    """``base_fq`` alone, or with the keyword clause on title and citation title."""
    fq = list(base_fq)
    if keywords:
        clauses = " OR ".join(f"q_title:*{kw}* OR q_citation_title:*{kw}*" for kw in keywords)
        fq.append(f"({clauses})")
    return fq


def _fields(keywords: Sequence[str] | None) -> str:
    return "pdb_id,title,citation_title" if keywords else "pdb_id"


def _solr(session, fq: list[str], fl: str, rows: int, start: int, timeout: int = 120) -> dict:
    params = {"wt": "json", "q": "*:*", "rows": rows, "start": start, "fq": fq, "fl": fl}
    resp = session.get(PDBE_SEARCH_URL, params=params, timeout=timeout)
    resp.raise_for_status()
    return resp.json().get("response", {})


def fetch_query_cached(
    session,
    label: str,
    base_fq: Sequence[str],
    keywords: Sequence[str] | None,
    cache: rc.ReleaseCache,
    *,
    page_size: int = 2000,
    save_every: int = 10,
    progress: bool = True,
    say: Callable[[str], None] = print,
) -> list[dict]:
    """All hits of one query, from the cache where a page is stored, else from PDBe.

    ``label`` names the query in the cache (``"glue"``, ``"structural_baseline"`` ...).
    The cache is saved after every ``save_every`` retrieved pages and once at the end.
    Returns ``[{pdb_id, title, citation_title}, ...]``; ids only carry empty titles for the
    keyword-free baseline, which is retrieved with ``fl=pdb_id``.
    """
    fq = build_fq(base_fq, keywords)
    fl = _fields(keywords)
    fp = rc.fingerprint(fq, fl, page_size)

    # numFound now: one cheap request, and the consistency check of a resume.
    n_found = int(_solr(session, fq, fl, 0, 0).get("numFound") or 0)
    meta_key = f"{label}|{_META}"
    # the meta entry is read without get(), so the cache's hit/miss counts stay page counts
    prior = cache.as_dict().get(meta_key)
    if prior is not None and prior.get("fp") != fp:
        prior = None
    pages_prefix = f"{label}|page|"
    if prior is not None and prior.get("numFound") != n_found:
        n = cache.drop_prefix(pages_prefix)
        say(f"    {label}: numFound changed ({prior.get('numFound'):,} -> {n_found:,}); "
            f"{n} stored pages dropped, retrieving this query again")
    elif prior is None and any(k.startswith(pages_prefix) for k in cache.as_dict()):
        n = cache.drop_prefix(pages_prefix)          # pages of another filter list / page size
        say(f"    {label}: stored pages were retrieved with other filters; {n} dropped")
    cache.put(meta_key, {"numFound": n_found, "fp": fp})

    ids_only = not keywords
    hits: list[dict] = []
    n_new = n_old = 0
    since_save = 0
    for start in range(0, n_found, page_size):
        key = f"{pages_prefix}{start}"
        stored = cache.get(key, fp)
        if stored is not None:
            page = stored
            n_old += 1
        else:
            docs = _solr(session, fq, fl, page_size, start).get("docs", [])
            if not docs:                              # a hole would silently shorten the set
                raise RuntimeError(f"{label}: PDBe returned no documents at start={start} "
                                   f"although numFound={n_found:,}; nothing stored for this page")
            page = [str(d["pdb_id"]).lower() for d in docs] if ids_only \
                else [extract_hit(d) for d in docs]
            cache.put(key, page, fp)
            n_new += 1
            since_save += 1
            if since_save >= save_every:
                cache.save()
                since_save = 0
        hits.extend({"pdb_id": p, "title": "", "citation_title": ""} for p in page) \
            if ids_only else hits.extend(page)
        if progress and n_found > page_size and stored is None:
            say(f"    {label}: {len(hits):,}/{n_found:,}")
    cache.save()

    if len(hits) != n_found:
        say(f"  WARNING: {label}: collected {len(hits):,} documents but numFound={n_found:,}")
    if n_old and progress:
        say(f"    {label}: {n_old} of {n_old + n_new} pages came from the cache")
    return hits


def fetch_all(
    session,
    base_fq: Sequence[str],
    cache: rc.ReleaseCache,
    *,
    keywords: Iterable[str] = KEYWORDS,
    **kw: Any,
) -> dict[str, list[dict]]:
    """The notebook's ``pdbe_hits``: one list per keyword, then the structural baseline."""
    out: dict[str, list[dict]] = {}
    for word in keywords:
        out[word] = fetch_query_cached(session, word, base_fq, [word], cache, **kw)
    out[BASELINE] = fetch_query_cached(session, BASELINE, base_fq, None, cache, **kw)
    return out


def export_hits(hits: dict[str, list[dict]], out_dir: str | os.PathLike, *,
                release: str, base_fq: Sequence[str]) -> Path:
    """Write ``keyword_search_pdbe_hits.pkl`` (layout read by external_validation.ipynb)
    and ``keyword_search_pdbe_hits.pkl.meta.json`` (release, filter list, counts)."""
    out_dir = Path(out_dir)
    path = out_dir / "keyword_search_pdbe_hits.pkl"
    tmp = path.with_suffix(".pkl.tmp")
    with open(tmp, "wb") as fh:
        pickle.dump(hits, fh, protocol=pickle.HIGHEST_PROTOCOL)
    tmp.replace(path)
    with open(str(path) + ".meta.json", "w") as fh:
        json.dump({"pdb_release_date": rc.parse_release_date(release).isoformat(),
                   "base_fq": list(base_fq),
                   "n_hits": {k: len(v) for k, v in hits.items()}}, fh, indent=1)
    return path
