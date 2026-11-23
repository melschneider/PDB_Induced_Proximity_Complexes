"""
assembly_membership.py — the assembly co-membership test. New in v1.2.

WHY THIS EXISTS
---------------
v1.2 drops Step 2's mutual-PPI requirement, which measurement showed costs
+13.5% of Step 2 entries and recovers 1 of the 178 curated structures it was
supposed to explain (assumptions.md §26a). The conceptual case for dropping it
is sound: a bivalent degrader holds its two proteins apart by design, so
requiring a mutual-PPI annotation is structurally biased against the modality
the resource is named for.

**But that filter was incidentally doing a second job.** Two proteins annotated
as interaction partners are, almost always, two proteins in the same biological
assembly. Remove the requirement and nothing stops a "bridge" being formed
between a protein and a lattice neighbour that is not part of the same assembly
at all. `crystal_packing` is already a false-positive reason in the precision
audit's vocabulary (§29c), and the broad set's induced-proximity precision is
already only 8.3% (§29f), so this is not a hypothetical.

The right compensating control is **co-membership, not contact**: both bridged
entities must appear in the same deposited assembly. That tests what the PPI
filter was accidentally testing, without reintroducing the bias against
PROTACs — a PROTAC's two proteins are in one assembly precisely *because* the
compound holds them together, whether or not they touch each other.

THE ENDPOINT
------------
    https://www.ebi.ac.uk/pdbe/api/pdb/entry/assembly/{pdb_id}

    {"<pdb_id>": [{"assembly_id": "1", "form": "hetero", "preferred": true,
                   "name": "dimer",
                   "entities": [{"entity_id": "1", "in_chains": ["A"], ...}, ...]},
                  ...]}

One call per entry, so this belongs between Step 2 and Step 4: it reduces the
load on Step 4, which costs one call *per entity*.

FAILURE POLICY — THE POINT OF THIS MODULE'S DESIGN
--------------------------------------------------
A network failure must never look like a scope decision. `co_resident()`
returns `None` — not `False` — when membership could not be determined, and
`filter_pairs_by_assembly()` **keeps** such pairs while counting them. The
alternative, treating "we could not find out" as "not co-resident", would
silently shrink the database in proportion to how badly the API was behaving
that day, and report it as a filter result. That is precisely the §27b failure:
an error-handling path that collapses "it failed" into "there is nothing there"
produces a confident wrong number and removes the evidence that anything went
wrong.

Caching follows `compound_cache.py`: a status per fetch (`ok` / `not_found` /
`error`), a retry sweep over the errors only, and a persistent on-disk cache so
a transient failure cannot lose membership an earlier build retrieved.

Covered by tests/test_assembly_membership.py — response parsing, the pair test,
the failure policy, and the cache, all against fake sessions.
"""

from __future__ import annotations

import pickle
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

import pandas as pd

try:                                                   # pragma: no cover
    import requests
    from requests.adapters import HTTPAdapter
    from urllib3.util.retry import Retry
    _HAVE_REQUESTS = True
except ImportError:                                    # pragma: no cover
    _HAVE_REQUESTS = False


__all__ = [
    "ASSEMBLY_URL",
    "STATUSES",
    "AssemblyEntry",
    "parse_assembly_response",
    "co_resident",
    "make_session",
    "fetch_one",
    "fetch_assembly_membership",
    "filter_pairs_by_assembly",
    "format_assembly_report",
    "load_cache",
    "save_cache",
]

ASSEMBLY_URL = "https://www.ebi.ac.uk/pdbe/api/pdb/entry/assembly/{pdb_id}"

#: Only ``not_found`` means PDBe genuinely has no assembly record. ``error``
#: means we failed to find out, and the two must never be conflated (§27b).
STATUSES = ("ok", "not_found", "error")

DEFAULT_MAX_WORKERS = 8
DEFAULT_TIMEOUT = 60
DEFAULT_RETRY_TOTAL = 7
DEFAULT_BACKOFF = 1.0


# ---------------------------------------------------------------------------
# Parsing
# ---------------------------------------------------------------------------

def parse_assembly_response(payload: Any, pdb_id: str) -> dict[str, set[str]]:
    """
    ``{assembly_id: {entity_id, ...}}`` from one assembly response.

    Entity IDs are normalised to **strings**, matching every entity-keyed dict
    in the pipeline (assumptions.md §5a). Returns ``{}`` for an unusable
    payload, which the caller distinguishes from a genuine absence by the
    accompanying status.
    """
    if not isinstance(payload, dict):
        return {}
    want = str(pdb_id).strip().lower()
    assemblies = payload.get(want) or payload.get(str(pdb_id))
    if assemblies is None:
        # Case-insensitive fallback. PDBe keys responses by lowercase PDB ID,
        # but a cached or hand-assembled payload may not, and silently
        # returning {} would make every pair in the entry "undetermined" —
        # a parse miss wearing the costume of a fetch failure.
        for k, v in payload.items():
            if str(k).strip().lower() == want:
                assemblies = v
                break
    if not isinstance(assemblies, list):
        return {}

    out: dict[str, set[str]] = {}
    for asm in assemblies:
        if not isinstance(asm, dict):
            continue
        aid = str(asm.get("assembly_id", "")).strip() or str(len(out) + 1)
        ents: set[str] = set()
        for ent in asm.get("entities") or []:
            if not isinstance(ent, dict):
                continue
            eid = ent.get("entity_id")
            if eid is not None:
                ents.add(str(eid).strip())
        if ents:
            out[aid] = ents
    return out


def co_resident(
    membership: Mapping[str, set[str]] | None,
    entity_a: Any,
    entity_b: Any,
    *,
    assembly_ids: Sequence[str] | None = None,
) -> bool | None:
    """
    Do these two entities appear together in at least one assembly?

    Returns ``True`` / ``False``, or **``None`` when membership is unknown** —
    an empty or absent map, or neither entity appearing anywhere. The caller
    must decide what to do with ``None``; `filter_pairs_by_assembly` keeps the
    pair and counts it.

    ``assembly_ids`` restricts the test to specific assemblies (pass ``["1"]``
    to match the PISA step's default). The default is ANY deposited assembly,
    which is the right test: an entry may deposit several, and a pair genuinely
    together in assembly 2 is genuinely together.
    """
    if not membership:
        return None
    a, b = str(entity_a).strip(), str(entity_b).strip()
    keys = list(membership) if assembly_ids is None else [
        k for k in membership if k in set(assembly_ids)]
    if not keys:
        return None
    seen_a = any(a in membership[k] for k in keys)
    seen_b = any(b in membership[k] for k in keys)
    if not (seen_a and seen_b):
        # At least one entity is absent from every assembly we looked at. That
        # is not evidence of separation — it is more likely an entity the
        # assembly record does not enumerate — so report "unknown".
        return None
    return any(a in membership[k] and b in membership[k] for k in keys)


# ---------------------------------------------------------------------------
# Cache
# ---------------------------------------------------------------------------

@dataclass
class CacheEntry:
    """One pdb_id's parsed membership, with the provenance to judge staleness."""
    membership: dict[str, set[str]]
    status: str
    build_id: str | None = None
    fetched_at: float = field(default_factory=time.time)


def load_cache(path: str | Path) -> dict[str, CacheEntry]:
    """Load the membership cache, or return an empty one.

    A corrupt cache is treated as empty rather than fatal: the worst case is a
    re-fetch, which is what would happen anyway.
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
    out: dict[str, CacheEntry] = {}
    for k, v in data.items():
        if isinstance(v, CacheEntry):
            out[str(k)] = v
        elif isinstance(v, dict) and "membership" in v:
            out[str(k)] = CacheEntry(**v)
    return out


def save_cache(cache: Mapping[str, CacheEntry], path: str | Path) -> None:
    """Write the cache atomically, so a crash cannot truncate it."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(p.suffix + ".tmp")
    with open(tmp, "wb") as fh:
        pickle.dump(dict(cache), fh)
    tmp.replace(p)


# ---------------------------------------------------------------------------
# Network
# ---------------------------------------------------------------------------

def make_session(retry_total: int = DEFAULT_RETRY_TOTAL,
                 backoff: float = DEFAULT_BACKOFF):
    """A Session with the Step 4 retry policy mounted (assumptions.md §7b)."""
    if not _HAVE_REQUESTS:                             # pragma: no cover
        raise ImportError("assembly_membership needs requests")
    s = requests.Session()
    retry = Retry(total=retry_total, backoff_factor=backoff,
                  status_forcelist=[429, 500, 502, 503, 504],
                  allowed_methods=frozenset(["GET"]),
                  respect_retry_after_header=True)
    adapter = HTTPAdapter(max_retries=retry, pool_maxsize=32)
    s.mount("https://", adapter)
    s.mount("http://", adapter)
    return s


def fetch_one(session, pdb_id: str,
              timeout: int = DEFAULT_TIMEOUT
              ) -> tuple[dict[str, set[str]], str]:
    """
    Fetch and parse one entry's assembly membership.

    Returns ``(membership, status)``. The status is the point: ``not_found``
    means PDBe has no assembly record for this entry, ``error`` means we could
    not find out. Collapsing the two is the defect `compound_cache` was written
    to fix (§27b), and it would be worse here — it would turn a network blip
    into a scope decision.
    """
    url = ASSEMBLY_URL.format(pdb_id=str(pdb_id).lower())
    try:
        r = session.get(url, timeout=timeout)
        if r.status_code == 404:
            return {}, "not_found"
        r.raise_for_status()
        membership = parse_assembly_response(r.json(), pdb_id)
        if not membership:
            return {}, "not_found"
        return membership, "ok"
    except Exception:
        return {}, "error"


def fetch_assembly_membership(
    pdb_ids: Sequence[str],
    cache: dict[str, CacheEntry] | None = None,
    build_id: str | None = None,
    max_workers: int = DEFAULT_MAX_WORKERS,
    timeout: int = DEFAULT_TIMEOUT,
    retry_errors: bool = True,
    retry_workers: int = 3,
    session=None,
    progress: bool = True,
) -> tuple[dict[str, dict[str, set[str]]], dict]:
    """
    Fetch assembly membership for every entry, stably.

    One call per unique accession. Returns
    ``({pdb_id: {assembly_id: {entity_id}}}, report)``.

    Mirrors `compound_cache.fetch_all_compound_annotations`: retries via
    `make_session`, a second sweep over the errors at lower concurrency, and a
    cache fallback so a fetch failure reuses the last good membership rather
    than losing it.
    """
    ids = [str(p).lower() for p in dict.fromkeys(pdb_ids) if p]
    results: dict[str, dict[str, set[str]]] = {}
    status: dict[str, str] = {}

    # --- serve from cache --------------------------------------------------
    todo: list[str] = []
    n_from_cache = 0
    for pid in ids:
        prev = (cache or {}).get(pid)
        if prev is not None and prev.status in ("ok", "not_found"):
            results[pid] = prev.membership
            status[pid] = prev.status
            n_from_cache += 1
        else:
            todo.append(pid)

    own_session = session is None
    if todo:
        session = session or make_session()

    def _sweep(batch, workers):
        if not batch:
            return
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures = {pool.submit(fetch_one, session, pid, timeout): pid
                       for pid in batch}
            for fut in as_completed(futures):
                pid = futures[fut]
                try:
                    membership, st = fut.result()
                except Exception:                      # pragma: no cover
                    membership, st = {}, "error"
                results[pid] = membership
                status[pid] = st

    if progress:
        print(f"  assembly membership: {len(ids):,} accessions "
              f"({n_from_cache:,} from cache, {len(todo):,} to fetch), "
              f"{max_workers} workers")
    _sweep(todo, max_workers)

    n_err_first = sum(1 for p in todo if status.get(p) == "error")
    n_recovered = 0
    if retry_errors and n_err_first:
        errs = [p for p in todo if status.get(p) == "error"]
        if progress:
            print(f"  retrying {len(errs):,} failed request(s) at "
                  f"{retry_workers} workers")
        _sweep(errs, retry_workers)
        n_recovered = sum(1 for p in errs if status.get(p) != "error")
        if progress:
            print(f"  recovered {n_recovered:,} of {len(errs):,} on retry")

    # --- cache reconciliation ---------------------------------------------
    n_cache_writes = 0
    n_served_stale = 0
    if cache is not None:
        for pid in todo:
            st = status.get(pid, "error")
            if st in ("ok", "not_found"):
                cache[pid] = CacheEntry(membership=results.get(pid, {}),
                                        status=st, build_id=build_id)
                n_cache_writes += 1
            else:
                prev = cache.get(pid)
                if prev is not None and prev.status == "ok":
                    results[pid] = prev.membership
                    status[pid] = "ok_from_cache"
                    n_served_stale += 1

    if own_session and session is not None:
        try:
            session.close()
        except Exception:                              # pragma: no cover
            pass

    n_ok = sum(1 for s in status.values() if s in ("ok", "ok_from_cache"))
    report = {
        "n_accessions": len(ids),
        "n_ok": n_ok,
        "n_not_found": sum(1 for s in status.values() if s == "not_found"),
        "n_error": sum(1 for s in status.values() if s == "error"),
        "n_from_cache": n_from_cache,
        "n_served_from_stale_cache": n_served_stale,
        "n_cache_writes": n_cache_writes,
        "n_errors_first_pass": n_err_first,
        "n_recovered_on_retry": n_recovered,
        "frac_determined": n_ok / len(ids) if ids else float("nan"),
    }
    return results, report


# ---------------------------------------------------------------------------
# Application to the Step 2 frame
# ---------------------------------------------------------------------------

def filter_pairs_by_assembly(
    df: pd.DataFrame,
    membership: Mapping[str, dict[str, set[str]]],
    *,
    pairs_col: str = "interacting_protein_entities",
    provenance_col: str = "pair_provenance",
    assembly_ids: Sequence[str] | None = None,
    drop_entries_without_pairs: bool = True,
    copy: bool = True,
    verbose: bool = True,
) -> tuple[pd.DataFrame, dict]:
    """
    Keep only pairs whose two entities share a deposited assembly.

    **A pair whose membership could not be determined is KEPT**, and counted in
    ``n_pairs_undetermined``. Treating "unknown" as "not co-resident" would let
    a bad API day shrink the database and report it as a filter result (§27b).

    Adds ``assembly_co_membership`` to each `pair_provenance` record so the
    verdict is data rather than control flow, and the stricter scope is
    recoverable by filtering (§25d).

    Returns ``(frame, report)``. With ``drop_entries_without_pairs`` an entry
    that retains no pair is removed, since it has no candidate bridge left.
    """
    out = df.copy() if copy else df

    counts = {"kept": 0, "dropped": 0, "undetermined": 0}
    new_pairs, new_prov, keep_row = [], [], []

    has_prov = provenance_col in out.columns

    for _, row in out.iterrows():
        pid = str(row["pdb_id"]).lower()
        mem = membership.get(pid)
        pairs = row.get(pairs_col) or []
        prov = list(row.get(provenance_col) or []) if has_prov else []

        kept_pairs, kept_prov = [], []
        for idx, pair in enumerate(pairs):
            if not isinstance(pair, dict):
                continue
            verdicts = []
            for a, b in pair.items():
                verdicts.append(co_resident(mem, a, b,
                                            assembly_ids=assembly_ids))
            # A pair dict holds one {A: B} mapping in practice; be tolerant.
            verdict = (True if any(v is True for v in verdicts)
                       else None if any(v is None for v in verdicts)
                       else False)
            if verdict is False:
                counts["dropped"] += 1
                continue
            counts["kept" if verdict is True else "undetermined"] += 1
            kept_pairs.append(pair)

        if has_prov:
            for rec in prov:
                if not isinstance(rec, dict):
                    continue
                pr = dict(rec)
                a, b = (pr.get("pair") or (None, None))[:2] \
                    if isinstance(pr.get("pair"), (tuple, list)) else (None, None)
                pr["assembly_co_membership"] = (
                    co_resident(mem, a, b, assembly_ids=assembly_ids)
                    if a is not None and b is not None else None)
                if pr["assembly_co_membership"] is not False:
                    kept_prov.append(pr)

        new_pairs.append(kept_pairs)
        new_prov.append(kept_prov)
        keep_row.append(bool(kept_pairs))

    out[pairs_col] = new_pairs
    if has_prov:
        out[provenance_col] = new_prov

    n_before = len(out)
    if drop_entries_without_pairs:
        out = out[pd.Series(keep_row, index=out.index)].copy()

    report = {
        "n_entries_before": n_before,
        "n_entries_after": len(out),
        "n_entries_dropped": n_before - len(out),
        "n_pairs_co_resident": counts["kept"],
        "n_pairs_dropped": counts["dropped"],
        "n_pairs_undetermined": counts["undetermined"],
    }
    if verbose:
        print(format_assembly_report(report))
    return out, report


def format_assembly_report(report: Mapping[str, Any]) -> str:
    """Printable summary. Separates 'not co-resident' from 'could not tell'."""
    lines = [
        "  assembly co-membership filter:",
        f"    entries {report['n_entries_before']:,} -> "
        f"{report['n_entries_after']:,} "
        f"({report['n_entries_dropped']:,} dropped)",
        f"    pairs co-resident   : {report['n_pairs_co_resident']:,}",
        f"    pairs dropped       : {report['n_pairs_dropped']:,}",
        f"    pairs undetermined  : {report['n_pairs_undetermined']:,}  "
        f"(KEPT — see below)",
    ]
    und = report.get("n_pairs_undetermined", 0)
    tot = (report.get("n_pairs_co_resident", 0) + report.get("n_pairs_dropped", 0)
           + und)
    if tot and und / tot > 0.05:
        lines += [
            "",
            "  ** NOTE ** more than 5% of pairs could not be resolved against an",
            "     assembly record. Those pairs are KEPT, so this filter is",
            "     currently weaker than it looks. Check the fetch report's",
            "     n_error before quoting the drop count as a scope result —",
            "     an undetermined pair is a missing measurement, not a verdict.",
        ]
    return "\n".join(lines)
