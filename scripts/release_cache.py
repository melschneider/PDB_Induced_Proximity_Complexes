"""
release_cache.py - one release setting for every step that reads from the PDB.

WHY THIS EXISTS
---------------
Several pipeline steps retrieve data from PDBe: the Step 1 Solr crawl, the Step 2b
assembly records, the Step 4 binding-site records, ligand frequencies, bound-
molecule interactions, compound annotations, bond graphs, PISA interfaces and
conservation scores. A database is only coherent with a PDB release if all of
them were retrieved for the same release. Keeping a separate date and a separate
refetch switch per step makes that easy to get wrong: one stale cache is enough
for a build to mix releases silently.

This module is the single mechanism behind the two settings at the top of the
notebook:

``PDB_RELEASE_DATE``  the wwPDB weekly release the build is pinned to
``FORCE_REFETCH``     ignore every cache and retrieve everything again

Every cache file carries the release date in its name and inside the file. A
build for another release therefore cannot read it, and a release is never
overwritten by a later one.

WHAT A CACHE KEY MEANS
----------------------
A cached value is reused only when its **fingerprint** still matches. The
fingerprint is a hash of the inputs the value was computed from (a Step 4 record
depends on the entry's protein entities, its candidate ligands and the residue
threshold). Change an upstream filter and the affected entries are retrieved
again, rather than silently reusing records computed for different inputs.

A value is stored only if the retrieval **succeeded**. A request that failed, or
timed out, is never cached: a failed request looks exactly like an empty answer,
so caching it would turn a network blip into a permanent "no data".

THE RELEASE DATE IS A LABEL, NOT A TIME MACHINE
-----------------------------------------------
PDBe serves the current release; it cannot be asked for an older one. The date
names what the cache holds. A cache stamped ``2026-11-04`` keeps its data only
while it is reused. Retrieving *now* under an older date would label newer data
with an older date, which is why :func:`release_warnings` says so.
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import json
import pickle
from pathlib import Path
from typing import Any, Callable, Mapping

import pandas as pd

__all__ = [
    "parse_release_date", "latest_release_date", "release_warnings",
    "cache_path", "fingerprint", "ReleaseCache", "retrieve_rows_cached",
]

#: ``datetime.weekday()`` of a Wednesday. wwPDB releases weekly, Wednesday 00:00 UTC.
WEDNESDAY = 2

_MISSING = object()


# ---------------------------------------------------------------------------
# The release date
# ---------------------------------------------------------------------------

def parse_release_date(value: str | _dt.date) -> _dt.date:
    """The release date as a ``date``; a clear error if it is not ISO ``YYYY-MM-DD``."""
    if isinstance(value, _dt.datetime):
        return value.date()
    if isinstance(value, _dt.date):
        return value
    try:
        return _dt.date.fromisoformat(str(value).strip())
    except ValueError as exc:
        raise ValueError(
            f"PDB_RELEASE_DATE must be an ISO date such as '2026-11-04', "
            f"got {value!r}") from exc


def latest_release_date(today: _dt.date | None = None) -> _dt.date:
    """The most recent wwPDB release: the latest Wednesday (UTC), today included."""
    if today is None:
        today = _dt.datetime.now(_dt.timezone.utc).date()
    return today - _dt.timedelta(days=(today.weekday() - WEDNESDAY) % 7)


def release_warnings(release: str | _dt.date, *, cache_exists: bool,
                     today: _dt.date | None = None) -> list[str]:
    """Reasons to double-check the release setting; empty if there are none.

    ``cache_exists`` says whether the Step 1 cache for this release is already on
    disk. Only a *fresh* retrieval can mislabel data, so the "older than the
    current release" warning is raised only when no cache exists.
    """
    rel = parse_release_date(release)
    latest = latest_release_date(today)
    out: list[str] = []
    if rel.weekday() != WEDNESDAY:
        out.append(f"{rel.isoformat()} is a {rel.strftime('%A')}; wwPDB releases are "
                   "on Wednesdays, so this is probably not a release date.")
    if rel > latest:
        out.append(f"{rel.isoformat()} is after the latest release "
                   f"({latest.isoformat()}).")
    if rel < latest and not cache_exists:
        out.append(
            f"No cache exists for {rel.isoformat()}, so everything will be "
            f"retrieved now. PDBe serves the current release ({latest.isoformat()} "
            f"or later), not {rel.isoformat()}: the data would be labelled with "
            "an older date than it has. Set PDB_RELEASE_DATE to the current "
            "release to retrieve fresh data, or restore the cache files for "
            f"{rel.isoformat()} to rebuild that release.")
    return out


def cache_path(out_dir: str | Path, stem: str, release: str | _dt.date,
               suffix: str = ".pkl") -> Path:
    """``<out_dir>/<stem>_<release>.pkl``: the release is part of the file name."""
    return Path(out_dir) / f"{stem}_{parse_release_date(release).isoformat()}{suffix}"


# ---------------------------------------------------------------------------
# Fingerprints
# ---------------------------------------------------------------------------

def _canonical(obj: Any) -> Any:
    """A JSON-able form that does not depend on dict or set ordering."""
    if isinstance(obj, Mapping):
        return {str(k): _canonical(v) for k, v in sorted(obj.items(), key=lambda kv: str(kv[0]))}
    if isinstance(obj, (set, frozenset)):
        return sorted((_canonical(v) for v in obj), key=repr)
    if isinstance(obj, (list, tuple)):
        return [_canonical(v) for v in obj]
    if isinstance(obj, float) and obj != obj:          # NaN
        return "nan"
    if obj is None or isinstance(obj, (str, int, float, bool)):
        return obj
    return str(obj)


def fingerprint(*parts: Any) -> str:
    """Short hash of the inputs a cached value was computed from.

    Order of dict keys and set members does not matter; the order of list items
    does, because for a list it is part of the value.
    """
    blob = json.dumps(_canonical(parts), sort_keys=True, separators=(",", ":"))
    return hashlib.sha1(blob.encode("utf-8")).hexdigest()[:16]


# ---------------------------------------------------------------------------
# The cache
# ---------------------------------------------------------------------------

class ReleaseCache:
    """A key -> value store on disk, valid for one PDB release.

    Parameters
    ----------
    path
        Cache file; use :func:`cache_path` so the release is in the name.
    release
        The release date; stored in the file and checked on load.
    force
        True ignores whatever is on disk (it is replaced on the next ``save``).
        This is what ``FORCE_REFETCH`` sets.
    """

    def __init__(self, path: str | Path, release: str | _dt.date, *,
                 force: bool = False):
        self.path = Path(path)
        self.release = parse_release_date(release).isoformat()
        self.force = bool(force)
        self._entries: dict[str, tuple[str | None, Any]] = {}
        self.n_loaded = 0
        self.n_discarded = 0
        self.hits = 0
        self.misses = 0
        #: why nothing was loaded: "loaded", "absent", "forced", "unreadable",
        #: "wrong_format" or "other_release" (see :meth:`describe`)
        self.status = "absent"
        self.file_release: str | None = None
        self._load()

    # -- disk ---------------------------------------------------------------
    def _load(self) -> None:
        if not self.path.exists():
            self.status = "absent"
            return
        if self.force:
            self.n_discarded = -1          # unknown without reading; see summary()
            self.status = "forced"
            return
        try:
            with open(self.path, "rb") as fh:
                payload = pickle.load(fh)
        except Exception as exc:           # corrupt -> a re-fetch, nothing worse
            self.n_discarded = -1
            self.status = "unreadable"
            self._error = f"{type(exc).__name__}: {exc}"
            return
        if not isinstance(payload, dict) or not isinstance(payload.get("entries"), dict):
            self.n_discarded = -1
            self.status = "wrong_format"
            return
        self.file_release = str(payload.get("release"))
        if payload.get("release") != self.release:
            self.n_discarded = -1
            self.status = "other_release"
            return
        self._entries = dict(payload["entries"])
        self.n_loaded = len(self._entries)
        self.status = "loaded"

    def other_release_files(self) -> list[Path]:
        """Files of the same cache for other releases, e.g. ``step4_..._2026-11-04.pkl``.

        They are never read. Listing them is what lets the notebook say "a cache
        exists, but for another release", which is the usual reason for an empty one.
        """
        stem = self.path.name[: -len(self.path.suffix)].rsplit("_", 1)[0]
        return sorted(p for p in self.path.parent.glob(f"{stem}_*{self.path.suffix}")
                      if p != self.path)

    def describe(self) -> str:
        """One line saying what was found on disk. Empty when there is nothing to say."""
        name = self.path.name
        others = self.other_release_files()
        other_txt = ("; files for other releases exist and are not used: "
                     + ", ".join(p.name for p in others)) if others else ""
        if self.status == "loaded":
            return f"{name}: {self.n_loaded:,} entries loaded"
        if self.status == "forced":
            return f"{name}: FORCE_REFETCH, existing file ignored"
        if self.status == "unreadable":
            return (f"{name}: file exists but could not be read ({self._error}); "
                    "it is ignored and will be overwritten")
        if self.status == "wrong_format":
            return (f"{name}: file exists but is not a release cache (written by an earlier "
                    "version of the pipeline?); it is ignored and will be overwritten")
        if self.status == "other_release":
            return (f"{name}: file exists but holds release {self.file_release}, not "
                    f"{self.release} (renamed?); it is ignored and will be overwritten")
        return f"{name}: no file yet{other_txt}"

    def save(self) -> None:
        """Write atomically, so an interrupted run cannot truncate the cache."""
        self.path.parent.mkdir(parents=True, exist_ok=True)
        tmp = self.path.with_suffix(self.path.suffix + ".tmp")
        with open(tmp, "wb") as fh:
            pickle.dump({"release": self.release, "entries": self._entries}, fh,
                        protocol=pickle.HIGHEST_PROTOCOL)
        tmp.replace(self.path)

    # -- access -------------------------------------------------------------
    def get(self, key: str, fp: str | None = None, default: Any = None) -> Any:
        """The cached value, or ``default`` if absent or computed from other inputs."""
        entry = self._entries.get(str(key), _MISSING)
        if entry is _MISSING or entry[0] != fp:
            self.misses += 1
            return default
        self.hits += 1
        return entry[1]

    def put(self, key: str, value: Any, fp: str | None = None) -> None:
        self._entries[str(key)] = (fp, value)

    def update(self, mapping: Mapping[str, Any]) -> None:
        """Store many un-fingerprinted values at once."""
        for k, v in mapping.items():
            self.put(k, v)

    def as_dict(self) -> dict[str, Any]:
        """Un-fingerprinted view {key: value}, for caches whose key is the input."""
        return {k: v for k, (_, v) in self._entries.items()}

    def drop_prefix(self, prefix: str) -> int:
        """Remove every entry whose key starts with ``prefix``; returns how many."""
        gone = [k for k in self._entries if k.startswith(prefix)]
        for k in gone:
            del self._entries[k]
        return len(gone)

    def has(self, key: object) -> bool:
        """Whether an entry exists for ``key``, whatever its fingerprint."""
        return str(key) in self._entries

    def __len__(self) -> int:
        return len(self._entries)

    def __contains__(self, key: object) -> bool:
        return str(key) in self._entries

    def summary(self, label: str = "cache") -> str:
        if self.force:
            state = "FORCE_REFETCH: existing cache ignored"
        elif self.n_loaded:
            state = f"{self.n_loaded:,} cached"
        elif self.n_discarded:
            state = "existing file unreadable or for another release: ignored"
        else:
            state = "no cache yet"
        return (f"{label}: {state}; this run reused {self.hits:,}, "
                f"retrieved {self.misses:,}  [{self.path.name}]")


# ---------------------------------------------------------------------------
# Row-wise retrieval with a cache
# ---------------------------------------------------------------------------

def retrieve_rows_cached(
    df: pd.DataFrame,
    fetch: Callable[[pd.DataFrame], pd.DataFrame],
    cache: ReleaseCache,
    *,
    key_col: str = "pdb_id",
    fingerprint_of: Callable[[pd.Series], str] | None = None,
    cacheable: Callable[[str, dict], bool] | None = None,
    inplace: bool = False,
    chunk_size: int | None = None,
) -> tuple[pd.DataFrame, dict]:
    """
    ``fetch(df)`` with a per-row cache.

    ``fetch`` takes a frame and returns it with extra columns, which is the shape
    of every row-wise retrieval in the pipeline. Only rows without a valid cache
    entry are passed to it; the rest are filled from the cache. The result has
    the same rows, order and index as ``df`` and the same columns as ``fetch``
    would have added.

    ``fingerprint_of(row)`` hashes the inputs the row's result depends on; an
    entry whose fingerprint changed is retrieved again.

    ``cacheable(key, record)`` decides whether a freshly retrieved record is
    stored. Return False for a record that may be the product of a failed request.

    ``chunk_size`` retrieves the missing rows in chunks of that many rows and writes the
    cache file after every chunk, so a run that is interrupted keeps what it had
    retrieved. Without it the file is written only by the caller, after the last row.

    ``inplace=True`` adds the columns to ``df`` itself and returns it, for frames
    too large to copy; the default returns a new frame and leaves ``df`` alone.
    """
    if df.empty:
        return (df if inplace else df.copy()), {"n_rows": 0, "n_cached": 0, "n_retrieved": 0, "n_not_stored": 0, "n_changed": 0}

    keys = [str(k) for k in df[key_col]]
    if len(set(keys)) != len(keys):
        raise ValueError(f"{key_col} must be unique to cache rows by it")
    fps = [fingerprint_of(row) if fingerprint_of else None
           for _, row in df.iterrows()]

    records: dict[str, dict] = {}
    todo_pos: list[int] = []
    n_changed = 0                        # cached, but computed from other inputs
    for pos, (key, fp) in enumerate(zip(keys, fps)):
        rec = cache.get(key, fp)
        if rec is None:
            todo_pos.append(pos)
            if cache.has(key):
                n_changed += 1
        else:
            records[key] = rec

    new_cols: list[str] = []
    n_not_stored = 0
    if todo_pos:
        step = len(todo_pos) if not chunk_size else max(int(chunk_size), 1)
        for start in range(0, len(todo_pos), step):
            chunk = todo_pos[start:start + step]
            fetched = fetch(df.iloc[chunk])
            if not new_cols:
                new_cols = [c for c in fetched.columns if c not in df.columns]
            for pos, rec in zip(chunk, fetched[new_cols].to_dict("records")):
                key = keys[pos]
                records[key] = rec
                if cacheable is None or cacheable(key, rec):
                    cache.put(key, rec, fps[pos])
                else:
                    n_not_stored += 1
            if chunk_size:
                cache.save()
    else:
        first = next(iter(records.values()))
        new_cols = list(first)

    out = df if inplace else df.copy()
    block = pd.DataFrame([records[k] for k in keys], index=df.index)[new_cols]
    if new_cols:
        # one assignment: adding columns one by one fragments a wide frame
        out[new_cols] = block[new_cols]
    return out, {"n_rows": len(df), "n_cached": len(df) - len(todo_pos),
                 "n_retrieved": len(todo_pos), "n_not_stored": n_not_stored,
                 "n_changed": n_changed}
