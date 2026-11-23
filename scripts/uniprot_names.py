"""
UniProt entry names (Step 5.3), kept on disk.

``accession -> entry name`` (``P12345 -> UBE2N_HUMAN``) is looked up once per accession and
stored in ``outputs/uniprot_entry_names.pkl``. A later run asks UniProt only for accessions that
are not in the file.

This file is **not** tied to a PDB release: an entry name belongs to UniProt, not to a PDB
build, and it changes rarely. ``FORCE_REFETCH`` still ignores it, as it ignores every cache.
Only names UniProt actually returned are stored, so an accession that UniProt did not answer
for (a failed request, or an obsolete accession) is asked for again on the next run.
"""
from __future__ import annotations

import pickle
from pathlib import Path
from typing import Callable, Iterable

__all__ = ["NAMES_FILE", "load_names", "save_names", "fetch_entry_names", "get_entry_names"]

NAMES_FILE = "uniprot_entry_names.pkl"
UNIPROT_ACCESSIONS_URL = "https://rest.uniprot.org/uniprotkb/accessions"


def load_names(path: str | Path) -> dict[str, str]:
    """The stored mapping; empty if the file is absent, unreadable or not a mapping."""
    path = Path(path)
    if not path.exists():
        return {}
    try:
        with open(path, "rb") as fh:
            payload = pickle.load(fh)
    except Exception:
        return {}
    entries = payload.get("entries") if isinstance(payload, dict) else None
    if not isinstance(entries, dict):
        return {}
    return {str(k): str(v) for k, v in entries.items() if v}


def save_names(path: str | Path, names: dict[str, str]) -> None:
    """Write atomically, so an interrupted run cannot truncate the file."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "wb") as fh:
        pickle.dump({"source": "UniProt REST /uniprotkb/accessions (uniProtkbId)",
                     "entries": dict(names)}, fh, protocol=pickle.HIGHEST_PROTOCOL)
    tmp.replace(path)


def fetch_entry_names(accessions: Iterable[str], get: Callable, chunk_size: int = 200,
                      on_chunk: Callable[[dict], None] | None = None) -> tuple[dict[str, str], int]:
    """Ask UniProt for entry names, ``chunk_size`` accessions per request.

    ``get(url, params=...)`` is ``requests.get`` in the notebook; a fake in tests.
    ``on_chunk(names_so_far)`` is called after every answered chunk (used to checkpoint).
    Returns ``(names, n_failed_requests)``. A chunk whose request fails contributes nothing.
    """
    accessions = list(accessions)
    names: dict[str, str] = {}
    failed = 0
    for i in range(0, len(accessions), chunk_size):
        chunk = accessions[i:i + chunk_size]
        response = None
        try:
            response = get(UNIPROT_ACCESSIONS_URL, params={"accessions": ",".join(chunk)})
            ok = response.status_code == 200
        except Exception:
            ok = False
        if not ok:
            failed += 1
            print(f"Failed to fetch data for chunk {i // chunk_size + 1}"
                  + (f", status code: {response.status_code}" if response is not None else ""))
            continue
        names.update({e["primaryAccession"]: e["uniProtkbId"]
                      for e in response.json().get("results", [])})
        if on_chunk:
            on_chunk(names)
    return names, failed


def get_entry_names(accessions: Iterable[str], path: str | Path, get: Callable, *,
                    force: bool = False, chunk_size: int = 200) -> tuple[dict[str, str], dict]:
    """Entry names for ``accessions``: from the file where present, from UniProt otherwise.

    Returns ``(mapping, report)``; the mapping holds the requested accessions that have a
    name. ``report`` counts ``n_requested``, ``n_from_file``, ``n_fetched``, ``n_unanswered``
    and ``n_failed_requests``.
    """
    wanted = sorted(set(accessions))
    stored = {} if force else load_names(path)
    missing = [a for a in wanted if a not in stored]
    all_names = dict(stored)

    def _checkpoint(new):
        all_names.update(new)
        save_names(path, all_names)

    fetched, failed = fetch_entry_names(missing, get, chunk_size, on_chunk=_checkpoint)
    all_names.update(fetched)
    if fetched or force:
        save_names(path, all_names)
    mapping = {a: all_names[a] for a in wanted if a in all_names}
    return mapping, {"n_requested": len(wanted), "n_from_file": len(wanted) - len(missing),
                     "n_fetched": len(fetched), "n_unanswered": len(missing) - len(fetched),
                     "n_failed_requests": failed}
