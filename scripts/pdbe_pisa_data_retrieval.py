"""
pdbe_pisa_data_retrieval.py

Module for fetching PDBe PISA interface data and computing per-residue metrics.

"""

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
import time
import re
import pandas as pd
import numpy as np
import math
from typing import List, Tuple, Dict, Any

PISA_INTERFACE_URL = "https://www.ebi.ac.uk/pdbe/api/pisa/interfaces/{}/{}"  # pdb, assembly

def make_session_with_retries(total_retries=3, backoff_factor=0.3,
                              status_forcelist=(500,502,503,504)):
    """Create a requests.Session with retry/backoff and a friendly User-Agent."""
    sess = requests.Session()
    retries = Retry(total=total_retries, backoff_factor=backoff_factor,
                    status_forcelist=status_forcelist, allowed_methods=frozenset(["GET","POST"]))
    adapter = HTTPAdapter(max_retries=retries)
    sess.mount("https://", adapter)
    sess.mount("http://", adapter)
    sess.headers.update({"User-Agent": "pdbe-pisa-client/1.0 (+your_email@example.com)"})
    return sess


# ------------------ small utilities ------------------

def is_missing(cell) -> bool:
    """
    Return True for None, NaN, empty iterable (list/tuple/ndarray/Series), or blank string.
    This is intentionally strict but pragmatic for tabular inputs.
    """
    if cell is None:
        return True
    if isinstance(cell, float) and math.isnan(cell):
        return True
    try:
        if pd.isna(cell):
            return True
    except Exception:
        pass
    if isinstance(cell, (list, tuple, np.ndarray, pd.Series)) and len(cell) == 0:
        return True
    if isinstance(cell, str) and cell.strip() == "":
        return True
    return False


def parse_residues_involvement_dict(cell: dict) -> List[Tuple[str, str, List[str]]]:
    """
    Parse `residues_involvement` **dict** into a list of tuples:
      [(entity, bound_molecule_id, [residue_tokens]), ...].

    Accepted dict shapes (only these two are allowed):
    1) Flat mapping where key encodes entity and bound molecule:
         { "1 - bm1": ["18R","25F", ...], ... }
       - separator can be '-' or ':' (surrounded optionally by spaces).
    2) Nested mapping:
         { "1": {"bm1": ["18R","25F"], "bm2": [...]}, "2": {...} }

    If `cell` is missing or not a dict, returns [] (no parsing attempt).
    """
    if is_missing(cell) or not isinstance(cell, dict):
        return []

    parsed: List[Tuple[str, str, List[str]]] = []

    # First, handle "flat" keys like "1 - bm1" -> entity, bm, residues
    for key, value in cell.items():
        if isinstance(key, str) and re.search(r"\s*[-:]\s*", key):
            # split on first '-' or ':'
            ent, bm = re.split(r"\s*[-:]\s*", key, maxsplit=1)
            ent = ent.strip()
            bm = bm.strip()
            residues = []
            if isinstance(value, (list, tuple)):
                residues = [str(r).strip() for r in value]
            # If value is a dict here we'd ignore it intentionally (unexpected),
            # but we keep the entry if residues were list-like.
            parsed.append((ent, bm, residues))
            continue

        # Otherwise, key is likely an entity id (nested mapping)
        ent = str(key)
        if isinstance(value, dict):
            # value expected to be { bm: [residues], ... }
            for bm, residues in value.items():
                residues_list = []
                if isinstance(residues, (list, tuple)):
                    residues_list = [str(r).strip() for r in residues]
                parsed.append((ent, str(bm), residues_list))
            continue

        # If we reach here, the cell uses an unsupported format for this key -> skip it
        # (Prefer explicit skipping to silent, ambiguous parsing.)
        continue

    return parsed


def parse_entity_to_chains_dict(cell: dict) -> Dict[str, List[str]]:
    """
    Normalize mapping column `protein_entity_to_chains_valid_int_only` into:
      { "1": ["A"], "4": ["D"] }.

    Expects `cell` to be a dict mapping entity -> list_of_chains.
    If cell is missing or not a dict, returns empty dict.
    """
    if is_missing(cell) or not isinstance(cell, dict):
        return {}
    return {str(ent): [str(c).strip() for c in chains] for ent, chains in cell.items() if chains}


def token_to_int_resnum(tok: str) -> int:
    """Extract leading integer from tokens like '18R' -> 18. Raises ValueError if no integer."""
    m = re.match(r"^\s*(\d+)", str(tok))
    if not m:
        raise ValueError(f"Cannot parse residue token: {tok}")
    return int(m.group(1))


def normalize_chain_id(chain_id: str) -> str:
    """
    Normalize chain ID: split off any '-n' suffix from PISA (e.g., 'C-2' -> 'C') and uppercase.
    Returns empty string for None.
    """
    if chain_id is None:
        return ""
    return str(chain_id).split("-")[0].strip().upper()


# ------------------ PISA helpers ------------------

def fetch_pisa_interfaces(pdb_id: str, assembly_id: str, session: requests.Session = None,
                          cache: dict = None, delay: float = 0.06):
    """
    Retrieve PISA interfaces JSON for (pdb_id, assembly_id) with optional caching and delay.
    """
    key = (pdb_id.lower(), str(assembly_id))
    if cache is not None and key in cache:
        return cache[key]
    if session is None:
        session = requests
    url = PISA_INTERFACE_URL.format(pdb_id.lower(), assembly_id)
    time.sleep(delay)
    resp = session.get(url, timeout=60)
    resp.raise_for_status()
    data = resp.json()
    if cache is not None:
        cache[key] = data
    return data


def extract_molecule_arrays(mol: Dict[str, Any]) -> Dict[str, List[Any]]:
    """
    From PISA molecule dict, extract arrays aligned to `residue_label_seq_ids`.
    Returns dict with keys: seq_ids (list of ints or None), asa, bsa, solv.
    Values are padded to the length of seq_ids (None when missing).
    """
    seq_raw = mol.get("residue_label_seq_ids") or []
    seq_ids = []
    for s in seq_raw:
        try:
            seq_ids.append(int(s))
        except Exception:
            m = re.search(r"(\d+)", str(s))
            seq_ids.append(int(m.group(1)) if m else None)

    def pad(lst, L=len(seq_ids)):
        if not lst:
            return [None] * L
        lst = list(lst)
        if len(lst) < L:
            lst = lst + [None] * (L - len(lst))
        return lst

    asa = pad(mol.get("accessible_surface_areas") or [])
    bsa = pad(mol.get("buried_surface_areas") or [])
    solv = pad(mol.get("solvation_energies") or [])
    return {"seq_ids": seq_ids, "asa": asa, "bsa": bsa, "solv": solv}


# ------------------ main function ------------------

def add_per_residue_values_and_sums(
    df: pd.DataFrame,
    assembly_id: str = "1",
    pdb_col: str = "pdb_id",
    residues_col: str = "residues_involvement",            # expected to be a dict (flat or nested)
    mapping_col: str = "protein_entity_to_chains_valid_int_only",  # dict {entity: [chains]}
    session: requests.Session = None,
    cache: dict = None,
    delay: float = 0.06
) -> pd.DataFrame:
    """
    For each DataFrame row, compute per-residue PISA metrics and return machine-readable,
    flat-mapping outputs.

    Output columns:
      - asa_per_residue:  { "ENT(CHAIN) - BM": [per-residue ASA values] }
      - bsa_per_residue:  { "ENT(CHAIN) - BM": [per-residue BSA values] }
      - solv_energy_per_residue: { "ENT(CHAIN) - BM": [per-residue solv energies] }
      - asa_sum: { "ENT(CHAIN) - BM": float_sum_of_ASA }
      - bsa_sum: { "ENT(CHAIN) - BM": float_sum_of_BSA }
      - solv_energy_sum: { "ENT(CHAIN) - BM": float_sum_of_solv }
      - n_matched_residues_total: int (sum of residues with any non-null PISA values)
    """
    # Lists to collect one entry per row
    out_asa_per_res = []
    out_bsa_per_res = []
    out_solv_per_res = []
    out_asa_sum = []
    out_bsa_sum = []
    out_solv_sum = []
    out_n_matched = []

    for idx, row in df.iterrows():
        # --------- parse inputs (strict dict-only) ----------
        pdb = str(row[pdb_col]).lower()

        # residues_involvement must be a dict in the accepted shapes — else it's treated as missing.
        residues_cell = row.get(residues_col)
        parsed_pairs = parse_residues_involvement_dict(residues_cell)
        # mapping_col must be a dict mapping entity -> list_of_chain_ids
        ent_to_chains = parse_entity_to_chains_dict(row.get(mapping_col))

        # invert mapping chain -> entity for quick lookup of partners
        chain_to_entity: Dict[str, str] = {}
        for ent, chains in ent_to_chains.items():
            for c in chains:
                chain_to_entity[normalize_chain_id(c)] = ent

        # --------- fetch PISA data (with caching & polite delay) ----------
        try:
            pisa_json = fetch_pisa_interfaces(pdb, assembly_id, session=session, cache=cache, delay=delay)
        except Exception as e:
            # If PISA fetch fails, we continue with empty interfaces (row will produce empty dicts)
            pisa_json = {}
            # print(f"Warning: failed to fetch PISA for {pdb} asm {assembly_id}: {e}")

        interfaces = []
        if pisa_json:
            # extract interfaces list robustly
            pdb_key = next(iter(pisa_json.keys()))
            asm = pisa_json[pdb_key].get("assembly", {}) if pdb_key in pisa_json else pisa_json.get("assembly", {})
            interfaces = asm.get("interfaces", []) or []

        # ---------- prepare per-row flat maps ----------
        asa_per_res_map: Dict[str, List[float]] = {}
        bsa_per_res_map: Dict[str, List[float]] = {}
        solv_per_res_map: Dict[str, List[float]] = {}
        asa_sum_map: Dict[str, float] = {}
        bsa_sum_map: Dict[str, float] = {}
        solv_sum_map: Dict[str, float] = {}
        total_matched_res = 0

        # iterate normalized parsed pairs: (entity, bound_molecule_id, [residue_tokens])
        for ent, bm, residue_tokens in parsed_pairs:
            # chains mapped to this entity (may be empty list)
            chains_for_ent = ent_to_chains.get(str(ent), [])

            # If no chains mapped to this entity we skip processing it (no placeholders).
            if not chains_for_ent:
                continue

            # Convert tokens like '18R' -> integer residue numbers preserving order.
            residue_numbers_in_order: List[Any] = []
            for tok in (residue_tokens or []):
                try:
                    residue_numbers_in_order.append(token_to_int_resnum(tok))
                except Exception:
                    # preserve correspondence if token is malformed
                    residue_numbers_in_order.append(None)

            # Traverse interfaces and find protein molecules that correspond to any chain in chains_for_ent.
            for iface in interfaces:
                molecules = iface.get("molecules", []) or []

                # Collect protein molecules that have a chain id
                prot_mols = [m for m in molecules if m.get("molecule_class", "").lower() == "protein" and m.get("chain_id")]
                if len(prot_mols) < 2:
                    continue  # need at least two protein molecules to have an interface of interest

                for mol in prot_mols:
                    chain_this = normalize_chain_id(mol.get("chain_id"))
                    # skip molecules that are not mapped to the current entity
                    if chain_this not in [normalize_chain_id(x) for x in chains_for_ent]:
                        continue

                    # Ensure there exists a partner protein in the same interface that maps to any entity in our mapping
                    partner_found = None
                    for mol2 in prot_mols:
                        if mol2 is mol:
                            continue
                        chain_partner = normalize_chain_id(mol2.get("chain_id"))
                        if chain_partner in chain_to_entity:
                            partner_found = mol2
                            break
                    if partner_found is None:
                        continue

                    # Extract aligned arrays for this PISA molecule
                    mlists = extract_molecule_arrays(mol)
                    seq_ids = mlists["seq_ids"]
                    asa_list = mlists["asa"]
                    bsa_list = mlists["bsa"]
                    solv_list = mlists["solv"]
                    idx_by_seq = {s: i for i, s in enumerate(seq_ids) if s is not None}

                    # Build per-residue numeric lists (0.0 used for missing)
                    per_res_asa: List[float] = []
                    per_res_bsa: List[float] = []
                    per_res_solv: List[float] = []
                    matched_count_local = 0

                    for rn in residue_numbers_in_order:
                        if rn is None:
                            per_res_asa.append(0.0)
                            per_res_bsa.append(0.0)
                            per_res_solv.append(0.0)
                            continue
                        if rn in idx_by_seq:
                            i = idx_by_seq[rn]
                            try:
                                a = float(asa_list[i]) if asa_list[i] is not None else 0.0
                            except Exception:
                                a = 0.0
                            try:
                                b = float(bsa_list[i]) if bsa_list[i] is not None else 0.0
                            except Exception:
                                b = 0.0
                            try:
                                s = float(solv_list[i]) if solv_list[i] is not None else 0.0
                            except Exception:
                                s = 0.0
                            # count matched residue if any of the three arrays is non-null in PISA
                            matched_count_local += 1 if (asa_list[i] is not None or bsa_list[i] is not None or solv_list[i] is not None) else 0
                        else:
                            a = 0.0; b = 0.0; s = 0.0
                        per_res_asa.append(a)
                        per_res_bsa.append(b)
                        per_res_solv.append(s)

                    # Build flat key in requested format: "ENT(CHAIN) - BM"
                    key = f"{ent}({chain_this}) - {bm}"

                    # Only include keys with meaningful data: either matched_count_local > 0 or any non-zero values
                    if matched_count_local > 0 or any(x != 0.0 for x in per_res_asa + per_res_bsa + per_res_solv):
                        if key in asa_per_res_map:
                            # If we encounter the same key across multiple interfaces, extend lists and sum the values.
                            # This is a pragmatic choice; if you prefer storing per-interface separation, you can change this.
                            asa_per_res_map[key].extend(per_res_asa)
                            bsa_per_res_map[key].extend(per_res_bsa)
                            solv_per_res_map[key].extend(per_res_solv)
                            asa_sum_map[key] = asa_sum_map.get(key, 0.0) + sum(per_res_asa)
                            bsa_sum_map[key] = bsa_sum_map.get(key, 0.0) + sum(per_res_bsa)
                            solv_sum_map[key] = solv_sum_map.get(key, 0.0) + sum(per_res_solv)
                        else:
                            asa_per_res_map[key] = per_res_asa
                            bsa_per_res_map[key] = per_res_bsa
                            solv_per_res_map[key] = per_res_solv
                            asa_sum_map[key] = sum(per_res_asa)
                            bsa_sum_map[key] = sum(per_res_bsa)
                            solv_sum_map[key] = sum(per_res_solv)

                        total_matched_res += matched_count_local
                    # else: all zeros / no PISA data -> skip (keeps outputs compact)

        # Append per-row outputs (empty dicts if nothing found)
        out_asa_per_res.append(asa_per_res_map or {})
        out_bsa_per_res.append(bsa_per_res_map or {})
        out_solv_per_res.append(solv_per_res_map or {})
        out_asa_sum.append(asa_sum_map or {})
        out_bsa_sum.append(bsa_sum_map or {})
        out_solv_sum.append(solv_sum_map or {})
        out_n_matched.append(total_matched_res)

    # Attach columns and return a copy of the DataFrame (non-destructive)
    df_out = df.copy()
    df_out["asa_per_residue"] = out_asa_per_res
    df_out["bsa_per_residue"] = out_bsa_per_res
    df_out["solv_energy_per_residue"] = out_solv_per_res
    df_out["asa_sum"] = out_asa_sum
    df_out["bsa_sum"] = out_bsa_sum
    df_out["solv_energy_sum"] = out_solv_sum
    df_out["n_matched_residues_total"] = out_n_matched

    return df_out


# ------------------ example usage ------------------
if __name__ == "__main__":
    # create session and cache for PISA fetches
    session = make_session_with_retries(total_retries=4, backoff_factor=0.5)
    cache = {}

    # test on a small subset (ensure `df_final` exists in your notebook)
    df_small = df_final.head(10).copy()

    result_small = add_per_residue_values_and_sums(
        df_small,
        assembly_id="1",
        pdb_col="pdb_id",
        residues_col="residues_involvement",
        mapping_col="protein_entity_to_chains_valid_int_only",
        session=session,
        cache=cache,
        delay=0.06
    )

    # show results
    display(result_small.head())
