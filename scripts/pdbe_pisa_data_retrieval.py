"""
pdbe_pisa_data_retrieval.py

Module for fetching PDBe PISA interface data and computing per-residue metrics.

Performance & memory notes
--------------------------
Speed
~~~~~
* All unique (pdb_id, assembly_id) pairs needed for each chunk are pre-fetched
  concurrently via a thread pool.  The main loop only reads the in-memory
  cache, so no HTTP latency accumulates per row.
* ``time.sleep(delay)`` still applies per worker (polite to the EBI API).

Memory
~~~~~~
* Raw PISA JSON is immediately converted to a **compact indexed structure**
  (``_CompactPisa``) and then discarded.  Each entry is ~10x smaller than the
  raw response because: only protein molecules are kept; per-residue values are
  pre-parsed into floats; positions where all three values are None are dropped.
* Rows are processed in **chunks** of size ``chunksize``.  Cache entries are
  evicted once the last chunk that needs them has been processed, so peak RAM
  is proportional to the number of *unique* PDB IDs in one chunk, not the
  whole dataset.
* Pass ``copy=False`` to skip the final ``df.copy()`` when RAM is tight.
"""

from __future__ import annotations

import gc
import logging
import math
import re
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import Any

import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

logger = logging.getLogger(__name__)

PISA_INTERFACE_URL = "https://www.ebi.ac.uk/pdbe/api/pisa/interfaces/{}/{}"

# ---------------------------------------------------------------------------
# Compact PISA type aliases
# ---------------------------------------------------------------------------
# One molecule: (normalised_chain_id, {seq_id: (asa, bsa, solv)})
_MolEntry = tuple[str, dict[int, tuple[float, float, float]]]
# Full assembly: list of interfaces, each a list of mol entries
# (only interfaces with >= 2 protein molecules are stored)
_CompactPisa = list[list[_MolEntry]]

# ---------------------------------------------------------------------------
# Fetch status constants
# ---------------------------------------------------------------------------
# Stored per (pdb_id, assembly_id) key in a separate registry dict so callers
# can distinguish why a row has no PISA data.
PISA_STATUS_OK        = "ok"           # data fetched and compacted successfully
PISA_STATUS_NOT_FOUND = "not_found"    # HTTP 404 — no PISA data for this entry (expected for many PDB IDs)
PISA_STATUS_ERROR     = "error"        # any other fetch failure (timeout, 5xx, …)
PISA_STATUS_NO_DATA   = "no_data"      # fetch succeeded but compact result is empty (no protein interfaces)
PISA_STATUS_PENDING   = "pending"      # not yet fetched (used as initialisation value)


# ---------------------------------------------------------------------------
# Session factory
# ---------------------------------------------------------------------------

def make_session_with_retries(
    total_retries: int = 3,
    backoff_factor: float = 0.3,
    status_forcelist: tuple[int, ...] = (500, 502, 503, 504),
) -> requests.Session:
    """Return a requests.Session with automatic retry / back-off."""
    sess = requests.Session()
    retries = Retry(
        total=total_retries,
        backoff_factor=backoff_factor,
        status_forcelist=status_forcelist,
        allowed_methods=frozenset(["GET", "POST"]),
    )
    adapter = HTTPAdapter(max_retries=retries)
    sess.mount("https://", adapter)
    sess.mount("http://", adapter)
    sess.headers.update({"User-Agent": "pdbe-pisa-client/1.0"})
    return sess


# ---------------------------------------------------------------------------
# Small utilities
# ---------------------------------------------------------------------------

def is_missing(cell: Any) -> bool:
    """Return True for None, NaN, or blank string."""
    if cell is None:
        return True
    if isinstance(cell, float) and math.isnan(cell):
        return True
    try:
        if pd.isna(cell):  # type: ignore[arg-type]
            return True
    except (TypeError, ValueError):
        pass
    if isinstance(cell, str) and not cell.strip():
        return True
    return False


def parse_residues_involvement_dict(
    cell: Any,
) -> list[tuple[str, str, list[str]]]:
    """Parse ``residues_involvement`` dict into ``[(entity, bm_id, [tokens])]``.

    Accepted shapes:

    * **Flat** — ``{"1 - bm1": ["18R", "25F"], ...}``
    * **Nested** — ``{"1": {"bm1": ["18R", "25F"], ...}, ...}``

    Returns ``[]`` for anything missing or not a dict.
    """
    if is_missing(cell) or not isinstance(cell, dict):
        return []

    parsed: list[tuple[str, str, list[str]]] = []
    for key, value in cell.items():
        if isinstance(key, str) and re.search(r"\s*[-:]\s*", key):
            # Flat key: "entity - bm"
            ent, bm = re.split(r"\s*[-:]\s*", key, maxsplit=1)
            residues = [str(r).strip() for r in value] if isinstance(value, (list, tuple)) else []
            parsed.append((ent.strip(), bm.strip(), residues))
        elif isinstance(value, dict):
            # Nested key: entity -> {bm: [residues]}
            for bm, residues in value.items():
                residues_list = [str(r).strip() for r in residues] if isinstance(residues, (list, tuple)) else []
                parsed.append((str(key), str(bm), residues_list))
        # Unsupported shape for this key -> skip explicitly.
    return parsed


def parse_entity_to_chains_dict(cell: Any) -> dict[str, list[str]]:
    """Normalise entity->chains mapping into ``{entity_str: [chain_strs]}``.

    Returns ``{}`` when *cell* is missing or not a dict.
    """
    if is_missing(cell) or not isinstance(cell, dict):
        return {}
    return {
        str(ent): [str(c).strip() for c in chains]
        for ent, chains in cell.items()
        if chains
    }


def token_to_int_resnum(tok: str) -> int:
    """Extract the leading integer from tokens like ``'18R'`` -> ``18``."""
    m = re.match(r"^\s*(\d+)", str(tok))
    if not m:
        raise ValueError(f"Cannot parse residue token: {tok!r}")
    return int(m.group(1))


def normalize_chain_id(chain_id: str | None) -> str:
    """Strip PISA's ``'-n'`` suffix and uppercase (``'C-2'`` -> ``'C'``)."""
    if not chain_id:
        return ""
    return str(chain_id).split("-")[0].strip().upper()


# ---------------------------------------------------------------------------
# Compact PISA conversion and fetch
# ---------------------------------------------------------------------------

def _raw_pisa_to_compact(pisa_json: dict) -> _CompactPisa:
    """Convert a raw PISA JSON response to a compact ``_CompactPisa`` structure.

    Only protein molecules are kept.  Per-residue values are parsed to floats
    up-front; positions with all-None values are omitted entirely.  The result
    is ~10x smaller than the raw JSON, so the caller can discard the raw dict
    immediately after this call.
    """
    if not pisa_json:
        return []

    pdb_key = next(iter(pisa_json))
    asm = pisa_json[pdb_key].get("assembly", {})
    raw_ifaces = asm.get("interfaces") or []

    compact: _CompactPisa = []
    for iface in raw_ifaces:
        mol_entries: list[_MolEntry] = []
        for mol in (iface.get("molecules") or []):
            if mol.get("molecule_class", "").lower() != "protein":
                continue
            chain = normalize_chain_id(mol.get("chain_id", ""))
            if not chain:
                continue

            # Parse seq_ids robustly
            seq_ids: list[int | None] = []
            for s in (mol.get("residue_label_seq_ids") or []):
                try:
                    seq_ids.append(int(s))
                except (TypeError, ValueError):
                    m_re = re.search(r"(\d+)", str(s))
                    seq_ids.append(int(m_re.group(1)) if m_re else None)

            n = len(seq_ids)

            def _pad(lst: list | None, length: int = n) -> list:
                if not lst:
                    return [None] * length
                lst = list(lst)
                if len(lst) < length:
                    lst.extend([None] * (length - len(lst)))
                return lst

            asa_raw  = _pad(mol.get("accessible_surface_areas") or [])
            bsa_raw  = _pad(mol.get("buried_surface_areas") or [])
            solv_raw = _pad(mol.get("solvation_energies") or [])

            # Build compact {seq_id: (asa, bsa, solv)} — drop all-None positions
            seq_map: dict[int, tuple[float, float, float]] = {}
            for i, sid in enumerate(seq_ids):
                if sid is None:
                    continue
                a, b, s = asa_raw[i], bsa_raw[i], solv_raw[i]
                if a is None and b is None and s is None:
                    continue  # no PISA data at all for this position
                seq_map[sid] = (_safe_float(a), _safe_float(b), _safe_float(s))

            mol_entries.append((chain, seq_map))

        if len(mol_entries) >= 2:
            compact.append(mol_entries)

    return compact


def _fetch_and_compact(
    pdb_id: str,
    assembly_id: str,
    session: requests.Session,
    cache: dict[tuple[str, str], _CompactPisa],
    status_registry: dict[tuple[str, str], str],
    delay: float,
) -> tuple[tuple[str, str], str, str | None]:
    """Fetch raw PISA JSON, compact it, store in *cache*, discard raw JSON.

    Returns ``(cache_key, status_constant, error_message_or_None)``.

    Status values
    -------------
    ``PISA_STATUS_OK``        — data stored in cache successfully.
    ``PISA_STATUS_NOT_FOUND`` — HTTP 404; no PISA data exists for this entry.
                                This is *expected* for many PDB IDs and is NOT
                                a bug.  It is logged at DEBUG, not WARNING.
    ``PISA_STATUS_NO_DATA``   — Fetch succeeded but no protein interfaces found.
    ``PISA_STATUS_ERROR``     — Any other failure (timeout, 5xx, …).
    """
    key = (pdb_id.lower(), str(assembly_id))
    if key in cache:
        return key, status_registry.get(key, PISA_STATUS_OK), None
    try:
        time.sleep(delay)
        url = PISA_INTERFACE_URL.format(*key)
        resp = session.get(url, timeout=60)
        resp.raise_for_status()
        raw = resp.json()
        compact = _raw_pisa_to_compact(raw)
        cache[key] = compact
        # `raw` goes out of scope here and is immediately eligible for GC
        status = PISA_STATUS_OK if compact else PISA_STATUS_NO_DATA
        status_registry[key] = status
        return key, status, None
    except requests.HTTPError as exc:
        cache[key] = []  # sentinel: prevents retry on every row for this PDB
        if exc.response is not None and exc.response.status_code == 404:
            status_registry[key] = PISA_STATUS_NOT_FOUND
            return key, PISA_STATUS_NOT_FOUND, str(exc)
        status_registry[key] = PISA_STATUS_ERROR
        return key, PISA_STATUS_ERROR, str(exc)
    except Exception as exc:  # noqa: BLE001
        cache[key] = []
        status_registry[key] = PISA_STATUS_ERROR
        return key, PISA_STATUS_ERROR, str(exc)


def prefetch_pisa_compact(
    pdb_assembly_pairs: list[tuple[str, str]],
    session: requests.Session,
    cache: dict[tuple[str, str], _CompactPisa],
    status_registry: dict[tuple[str, str], str],
    delay: float = 0.06,
    max_workers: int = 5,
) -> None:
    """Concurrently pre-populate *cache* with compact PISA data.

    Pairs already in *cache* are skipped.  Results are recorded in
    *status_registry* so callers can inspect outcomes per PDB ID.

    Log levels
    ----------
    ``DEBUG``   — 404 responses (no PISA data; expected for many PDB IDs).
    ``WARNING`` — all other errors (timeouts, 5xx, network failures).

    Keep ``max_workers`` <= 10 to stay within EBI's rate limits.
    """
    to_fetch = list(
        {(pdb.lower(), str(asm)) for pdb, asm in pdb_assembly_pairs} - cache.keys()
    )
    if not to_fetch:
        return

    with ThreadPoolExecutor(max_workers=max_workers) as pool:
        futures = {
            pool.submit(
                _fetch_and_compact, pdb, asm, session, cache, status_registry, delay
            ): (pdb, asm)
            for pdb, asm in to_fetch
        }
        for fut in as_completed(futures):
            key, status, err = fut.result()
            if status == PISA_STATUS_NOT_FOUND:
                logger.debug(
                    "No PISA data for %s asm %s (404 — this is expected for many PDB entries).",
                    *key,
                )
            elif status == PISA_STATUS_NO_DATA:
                logger.debug(
                    "PISA fetch succeeded for %s asm %s but found no protein interfaces.",
                    *key,
                )
            elif status == PISA_STATUS_ERROR:
                logger.warning(
                    "PISA fetch failed for %s asm %s: %s", *key, err
                )


# ---------------------------------------------------------------------------
# Main public function
# ---------------------------------------------------------------------------

def add_per_residue_values_and_sums(
    df: pd.DataFrame,
    assembly_id: str = "1",
    pdb_col: str = "pdb_id",
    residues_col: str = "residues_involvement",
    mapping_col: str = "protein_entity_to_chains_valid_int_only",
    session: requests.Session | None = None,
    cache: dict | None = None,
    status_registry: dict | None = None,
    delay: float = 0.06,
    max_workers: int = 5,
    chunksize: int = 200,
    copy: bool = True,
) -> pd.DataFrame:
    """Compute per-residue PISA metrics for every row and append result columns.

    Parameters
    ----------
    df : pd.DataFrame
        Input DataFrame.
    assembly_id : str
        PISA assembly ID (default ``"1"``).
    pdb_col, residues_col, mapping_col : str
        Column names for PDB ID, residue involvement dict, and entity->chain
        mapping dict respectively.
    session : requests.Session, optional
        Reusable session with retries.  Created automatically if not supplied.
    cache : dict, optional
        Shared cache storing compact ``_CompactPisa`` structures.  Pass an
        existing cache to share data across multiple calls.
    status_registry : dict, optional
        If provided, populated in-place with ``{(pdb_id, assembly_id): status}``
        entries.  Useful for inspecting why specific rows have no PISA data.
        Statuses: ``"ok"``, ``"not_found"``, ``"no_data"``, ``"error"``.
        Pass an empty dict ``{}`` to collect statuses for later inspection.
    delay : float
        Seconds to sleep before each HTTP request (per worker).
    max_workers : int
        Concurrent fetchers (default 5).  Lower = less peak memory during fetch.
    chunksize : int
        Rows per processing chunk (default 200).  Cache entries no longer needed
        after a chunk are evicted and ``gc.collect()`` is called.
        Lower = less peak RAM; no effect on speed.
    copy : bool
        Return a new DataFrame (default ``True``).  Set ``False`` to assign
        columns in-place and halve peak DataFrame memory.

    Output columns
    --------------
    ``asa_per_residue``, ``bsa_per_residue``, ``solv_energy_per_residue``
        ``{"ENT(CHAIN) - BM": [float, ...]}`` — per-residue values.
    ``asa_sum``, ``bsa_sum``, ``solv_energy_sum``
        ``{"ENT(CHAIN) - BM": float}`` — column sums.
    ``n_matched_residues_total``
        ``int`` — residues with at least one non-null PISA value.
    ``pisa_fetch_status``
        ``str`` — per-row fetch outcome.  One of:
        ``"ok"``        — data retrieved and used successfully.
        ``"not_found"`` — HTTP 404; no PISA data exists for this PDB/assembly.
        ``"no_data"``   — fetch succeeded but no protein interfaces were found.
        ``"error"``     — network or server error.
        ``"pending"``   — should not appear; indicates a logic error.

    Notes
    -----
    * **404 responses are expected** for many PDB entries that have no
      protein-protein interfaces.  Check the ``pisa_fetch_status`` column
      and the end-of-run summary logged at INFO level to understand the
      breakdown for your dataset.
    * When the same ``ENT(CHAIN) - BM`` key appears in multiple interfaces,
      values from all interfaces are accumulated (lists extended, sums added).
    """
    if cache is None:
        cache = {}
    if status_registry is None:
        status_registry = {}
    if session is None:
        session = make_session_with_retries()

    n_rows = len(df)
    chunk_starts = list(range(0, n_rows, chunksize))

    # ------------------------------------------------------------------
    # Pre-compute the last chunk index that needs each (pdb, asm) key so
    # we know exactly when it is safe to evict each cache entry.
    # ------------------------------------------------------------------
    last_chunk_for: dict[tuple[str, str], int] = {}
    for chunk_i, start in enumerate(chunk_starts):
        for row in df.iloc[start: start + chunksize].itertuples(index=False):
            key = (str(getattr(row, pdb_col)).lower(), str(assembly_id))
            last_chunk_for[key] = chunk_i  # overwrite -> last occurrence wins

    # ------------------------------------------------------------------
    # Pre-allocated output lists (avoids repeated list.append calls)
    # ------------------------------------------------------------------
    out_asa_per_res:  list[dict] = [{}] * n_rows
    out_bsa_per_res:  list[dict] = [{}] * n_rows
    out_solv_per_res: list[dict] = [{}] * n_rows
    out_asa_sum:      list[dict] = [{}] * n_rows
    out_bsa_sum:      list[dict] = [{}] * n_rows
    out_solv_sum:     list[dict] = [{}] * n_rows
    out_n_matched:    list[int]  = [0]  * n_rows
    out_status:       list[str]  = [PISA_STATUS_PENDING] * n_rows

    # ------------------------------------------------------------------
    # Chunk loop
    # ------------------------------------------------------------------
    n_chunks = len(chunk_starts)
    for chunk_i, start in enumerate(chunk_starts):
        chunk_rows = list(df.iloc[start: start + chunksize].itertuples(index=False))

        # 1. Prefetch compact PISA for this chunk (already-cached keys skipped)
        pairs = [(str(getattr(r, pdb_col)), assembly_id) for r in chunk_rows]
        prefetch_pisa_compact(
            pairs, session=session, cache=cache,
            status_registry=status_registry,
            delay=delay, max_workers=max_workers,
        )

        # 2. Process each row
        for local_i, row in enumerate(chunk_rows):
            global_i = start + local_i
            pdb = str(getattr(row, pdb_col)).lower()
            cache_key = (pdb, str(assembly_id))

            # Record the fetch status for this row immediately
            out_status[global_i] = status_registry.get(cache_key, PISA_STATUS_PENDING)

            parsed_pairs  = parse_residues_involvement_dict(getattr(row, residues_col, None))
            ent_to_chains = parse_entity_to_chains_dict(getattr(row, mapping_col, None))

            # chain_id -> entity for partner look-up
            chain_to_entity: dict[str, str] = {
                normalize_chain_id(c): ent
                for ent, chains in ent_to_chains.items()
                for c in chains
            }

            compact_ifaces: _CompactPisa = cache.get(cache_key, [])

            asa_per_res_map:  dict[str, list[float]] = {}
            bsa_per_res_map:  dict[str, list[float]] = {}
            solv_per_res_map: dict[str, list[float]] = {}
            asa_sum_map:  dict[str, float] = {}
            bsa_sum_map:  dict[str, float] = {}
            solv_sum_map: dict[str, float] = {}
            total_matched = 0

            for ent, bm, residue_tokens in parsed_pairs:
                chains_for_ent = ent_to_chains.get(str(ent), [])
                if not chains_for_ent:
                    continue

                normed_chains_for_ent = {normalize_chain_id(c) for c in chains_for_ent}
                residue_numbers = _tokens_to_resnums(residue_tokens)

                for iface_mols in compact_ifaces:
                    # iface_mols: list[_MolEntry] = [(chain_id, seq_map), ...]
                    chains_in_iface = {chain for chain, _ in iface_mols}

                    for chain_this, seq_map in iface_mols:
                        if chain_this not in normed_chains_for_ent:
                            continue
                        # Require >= 1 partner present in our chain->entity map
                        if not any(
                            c in chain_to_entity
                            for c in chains_in_iface
                            if c != chain_this
                        ):
                            continue

                        per_res_asa, per_res_bsa, per_res_solv, n_local = (
                            _build_per_residue_lists_compact(residue_numbers, seq_map)
                        )

                        if n_local == 0 and not any(
                            x != 0.0 for x in per_res_asa + per_res_bsa + per_res_solv
                        ):
                            continue  # no PISA data for these residues - skip

                        flat_key = f"{ent}({chain_this}) - {bm}"
                        _accumulate(
                            flat_key,
                            per_res_asa, per_res_bsa, per_res_solv,
                            asa_per_res_map, bsa_per_res_map, solv_per_res_map,
                            asa_sum_map, bsa_sum_map, solv_sum_map,
                        )
                        total_matched += n_local

            out_asa_per_res[global_i]  = asa_per_res_map
            out_bsa_per_res[global_i]  = bsa_per_res_map
            out_solv_per_res[global_i] = solv_per_res_map
            out_asa_sum[global_i]      = asa_sum_map
            out_bsa_sum[global_i]      = bsa_sum_map
            out_solv_sum[global_i]     = solv_sum_map
            out_n_matched[global_i]    = total_matched

        # 3. Evict cache entries whose last-needed chunk was this one
        stale_keys = [k for k, last in last_chunk_for.items() if last == chunk_i]
        for k in stale_keys:
            cache.pop(k, None)
        if stale_keys:
            gc.collect()
        logger.debug(
            "Chunk %d/%d complete — evicted %d cache entries.",
            chunk_i + 1, n_chunks, len(stale_keys),
        )

    # ------------------------------------------------------------------
    # Log a human-readable fetch summary at INFO level
    # ------------------------------------------------------------------
    _log_fetch_summary(status_registry)

    # ------------------------------------------------------------------
    # Attach result columns
    # ------------------------------------------------------------------
    df_out = df.copy() if copy else df
    df_out["asa_per_residue"]          = out_asa_per_res
    df_out["bsa_per_residue"]          = out_bsa_per_res
    df_out["solv_energy_per_residue"]  = out_solv_per_res
    df_out["asa_sum"]                  = out_asa_sum
    df_out["bsa_sum"]                  = out_bsa_sum
    df_out["solv_energy_sum"]          = out_solv_sum
    df_out["n_matched_residues_total"] = out_n_matched
    df_out["pisa_fetch_status"]        = out_status
    return df_out


# ---------------------------------------------------------------------------
# Private helpers
# ---------------------------------------------------------------------------

def _log_fetch_summary(status_registry: dict[tuple[str, str], str]) -> None:
    """Log a one-line summary of fetch outcomes at INFO level."""
    from collections import Counter
    counts = Counter(status_registry.values())
    total = sum(counts.values())
    parts = []
    if counts.get(PISA_STATUS_OK):
        parts.append(f"{counts[PISA_STATUS_OK]} ok")
    if counts.get(PISA_STATUS_NO_DATA):
        parts.append(f"{counts[PISA_STATUS_NO_DATA]} no_data (fetched but no protein interfaces)")
    if counts.get(PISA_STATUS_NOT_FOUND):
        parts.append(f"{counts[PISA_STATUS_NOT_FOUND]} not_found (404 — no PISA entry exists)")
    if counts.get(PISA_STATUS_ERROR):
        parts.append(f"{counts[PISA_STATUS_ERROR]} error (network/server failure)")
    logger.info("PISA fetch summary — %d unique PDB/assembly pairs: %s", total, "; ".join(parts) or "none")


# ---------------------------------------------------------------------------
# Public diagnostic helper
# ---------------------------------------------------------------------------

def inspect_pisa_row(
    df: pd.DataFrame,
    pdb_id: str,
    assembly_id: str = "1",
    pdb_col: str = "pdb_id",
    residues_col: str = "residues_involvement",
    mapping_col: str = "protein_entity_to_chains_valid_int_only",
    session: requests.Session | None = None,
) -> None:
    """Print a diagnostic report for a single PDB ID to help debug missing data.

    Call this from your notebook after a run to understand why a specific row
    produced empty PISA columns::

        from scripts.pdbe_pisa_data_retrieval import inspect_pisa_row
        inspect_pisa_row(df_final, "8vl9")

    The report shows: HTTP response status, number of interfaces in the
    compact structure, which chains/entities were found, and which residue
    tokens matched PISA positions.
    """
    if session is None:
        session = make_session_with_retries()

    pdb_lower = pdb_id.lower()
    print(f"\n{'='*60}")
    print(f"PISA diagnostic for {pdb_lower!r}  assembly={assembly_id!r}")
    print(f"{'='*60}")

    # -- 1. Check the row exists in df --
    mask = df[pdb_col].str.lower() == pdb_lower
    if not mask.any():
        print(f"  [ERROR] '{pdb_id}' not found in column '{pdb_col}'.")
        return
    row = df[mask].iloc[0]
    print(f"  Row index in df : {df[mask].index[0]}")

    # -- 2. Parse the row's residue/mapping data --
    parsed_pairs  = parse_residues_involvement_dict(row.get(residues_col) if hasattr(row, 'get') else getattr(row, residues_col, None))
    ent_to_chains = parse_entity_to_chains_dict(row.get(mapping_col) if hasattr(row, 'get') else getattr(row, mapping_col, None))
    print(f"  Parsed (entity, bm, #tokens) : {[(e, b, len(t)) for e, b, t in parsed_pairs]}")
    print(f"  Entity->chains mapping       : {ent_to_chains}")

    # -- 3. Live HTTP fetch --
    url = PISA_INTERFACE_URL.format(pdb_lower, assembly_id)
    print(f"\n  Fetching: {url}")
    try:
        resp = session.get(url, timeout=60)
        print(f"  HTTP status : {resp.status_code}")
        if resp.status_code == 404:
            print("  -> 404: No PISA data exists for this PDB ID / assembly combination.")
            print("     This is the expected reason for empty PISA columns.")
            print("     Try a different assembly_id (e.g. '0' or '2'), or check the")
            print("     PDBe PISA page: https://www.ebi.ac.uk/pdbe/pisa/")
            return
        resp.raise_for_status()
        raw = resp.json()
    except Exception as exc:
        print(f"  -> Fetch error: {exc}")
        return

    # -- 4. Inspect the compact structure --
    compact = _raw_pisa_to_compact(raw)
    print(f"  Interfaces after compaction : {len(compact)}")
    if not compact:
        print("  -> Compact result is empty: raw JSON had no protein-protein interfaces.")
        return

    for iface_i, iface_mols in enumerate(compact):
        chains = [(ch, len(sm)) for ch, sm in iface_mols]
        print(f"    Interface {iface_i}: {len(iface_mols)} protein mol(s) — {chains}")

    # -- 5. Simulate residue matching per entity --
    chain_to_entity: dict[str, str] = {
        normalize_chain_id(c): ent
        for ent, chains in ent_to_chains.items()
        for c in chains
    }
    print(f"\n  Chain->entity lookup : {chain_to_entity}")
    for ent, bm, residue_tokens in parsed_pairs:
        chains_for_ent = ent_to_chains.get(str(ent), [])
        normed = {normalize_chain_id(c) for c in chains_for_ent}
        residue_numbers = _tokens_to_resnums(residue_tokens)
        print(f"\n  Entity={ent!r} BM={bm!r}  chains={normed}  residues={residue_numbers[:10]}{'...' if len(residue_numbers)>10 else ''}")
        for iface_i, iface_mols in enumerate(compact):
            chains_in_iface = {ch for ch, _ in iface_mols}
            for chain_this, seq_map in iface_mols:
                if chain_this not in normed:
                    continue
                has_partner = any(c in chain_to_entity for c in chains_in_iface if c != chain_this)
                matched = [rn for rn in residue_numbers if rn is not None and rn in seq_map]
                print(f"    iface={iface_i} chain={chain_this!r}  has_partner={has_partner}  "
                      f"matched {len(matched)}/{len(residue_numbers)} residues")
                if not has_partner:
                    print(f"      -> No partner chain in chain->entity map {chain_to_entity}.")
                    print(f"         Chains present in this interface: {chains_in_iface}")
    print()



def _tokens_to_resnums(tokens: list[str]) -> list[int | None]:
    """Convert ``['18R', '25F']`` -> ``[18, 25]``; unparseable -> ``None``."""
    result: list[int | None] = []
    for tok in tokens:
        try:
            result.append(token_to_int_resnum(tok))
        except ValueError:
            result.append(None)
    return result


def _build_per_residue_lists_compact(
    residue_numbers: list[int | None],
    seq_map: dict[int, tuple[float, float, float]],
) -> tuple[list[float], list[float], list[float], int]:
    """Look up compact PISA values for each residue number.

    Returns ``(per_res_asa, per_res_bsa, per_res_solv, n_matched)``
    where *n_matched* counts residues found in *seq_map*.
    0.0 is used for residues not found in *seq_map*.
    """
    per_res_asa:  list[float] = []
    per_res_bsa:  list[float] = []
    per_res_solv: list[float] = []
    n_matched = 0

    for rn in residue_numbers:
        if rn is None or rn not in seq_map:
            per_res_asa.append(0.0)
            per_res_bsa.append(0.0)
            per_res_solv.append(0.0)
        else:
            a, b, s = seq_map[rn]
            per_res_asa.append(a)
            per_res_bsa.append(b)
            per_res_solv.append(s)
            n_matched += 1

    return per_res_asa, per_res_bsa, per_res_solv, n_matched


def _safe_float(val: Any) -> float:
    """Return ``float(val)`` or ``0.0`` on failure / None."""
    if val is None:
        return 0.0
    try:
        return float(val)
    except (TypeError, ValueError):
        return 0.0


def _accumulate(
    key: str,
    per_res_asa: list[float],
    per_res_bsa: list[float],
    per_res_solv: list[float],
    asa_map: dict[str, list[float]],
    bsa_map: dict[str, list[float]],
    solv_map: dict[str, list[float]],
    asa_sum: dict[str, float],
    bsa_sum: dict[str, float],
    solv_sum: dict[str, float],
) -> None:
    """Merge per-residue lists and sums into accumulator dicts in-place.

    If *key* already exists (same entity/chain/BM in multiple interfaces),
    new lists are appended and sums incremented.
    """
    if key in asa_map:
        asa_map[key].extend(per_res_asa)
        bsa_map[key].extend(per_res_bsa)
        solv_map[key].extend(per_res_solv)
        asa_sum[key]  += sum(per_res_asa)
        bsa_sum[key]  += sum(per_res_bsa)
        solv_sum[key] += sum(per_res_solv)
    else:
        asa_map[key]  = per_res_asa
        bsa_map[key]  = per_res_bsa
        solv_map[key] = per_res_solv
        asa_sum[key]  = sum(per_res_asa)
        bsa_sum[key]  = sum(per_res_bsa)
        solv_sum[key] = sum(per_res_solv)


# ---------------------------------------------------------------------------
# Example / smoke test
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    session = make_session_with_retries(total_retries=4, backoff_factor=0.5)
    cache: dict = {}
    status_registry: dict = {}

    # Replace df_final with your actual DataFrame
    df_small = df_final.head(10).copy()  # noqa: F821

    result = add_per_residue_values_and_sums(
        df_small,
        assembly_id="1",
        session=session,
        cache=cache,
        status_registry=status_registry,
        delay=0.06,
        max_workers=5,
        chunksize=200,
    )
    print(result[["pisa_fetch_status", "asa_sum", "bsa_sum", "solv_energy_sum", "n_matched_residues_total"]].head())

    # To debug a specific PDB ID that has no PISA data:
    # inspect_pisa_row(df_small, "8vl9")