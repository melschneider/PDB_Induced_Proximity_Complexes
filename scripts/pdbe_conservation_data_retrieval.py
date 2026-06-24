import pandas as pd
import requests
import json
import time
import os
from typing import Dict, List, Tuple, Optional, Any
import ast
from concurrent.futures import ThreadPoolExecutor, as_completed
import logging
from requests.adapters import HTTPAdapter
from threading import Lock, Semaphore


logger = logging.getLogger(__name__)
# NOTE: configuration of handlers/levels is deliberately left to the caller
# (see the notebook cell). We do NOT call logging.basicConfig() here, because
# that would attach a StreamHandler that floods Jupyter cell output with tens
# of thousands of lines and can OOM-kill the kernel.


class PDBConservationRetriever:
    """
    Retrieve conservation data from the PDBe-KB sequence_conservation API and
    integrate it with existing PDB binding-site data.

    Memory-conscious design:
      - The cache stores a COMPACT {residue_position: score} map per
        (pdb_id, entity_id), or None, instead of the full JSON payload.
        Raw responses are discarded as soon as the score map is extracted.
      - There is no separate prefetch pass. The per-row ThreadPool fetches
        on demand and the (thread-safe) cache deduplicates shared entities.
    """

    def __init__(self, max_workers: int = 8, delay: float = 0.06):
        """
        Args:
            max_workers: Maximum number of concurrent API requests.
            delay: Minimum spacing (seconds) between request starts.
        """
        self.base_url = "https://www.ebi.ac.uk/pdbe/api/v2/pdb/sequence_conservation"
        self.max_workers = max_workers
        self.delay = delay

        # Cache now holds compact score maps, not raw JSON.
        self._cache: Dict[str, Optional[Dict[int, float]]] = {}
        self._cache_lock = Lock()

        self._rate_semaphore = Semaphore(max_workers)
        self._last_request_time = 0.0
        self._rate_lock = Lock()

        self.session = requests.Session()
        self.session.headers.update({
            'User-Agent': 'PDB-Conservation-Retriever/1.1',
            'Accept': 'application/json'
        })

        adapter = HTTPAdapter(
            pool_connections=max_workers,
            pool_maxsize=max_workers,
            max_retries=3,
        )
        self.session.mount("https://", adapter)
        self.session.mount("http://", adapter)

    # ---------------------------
    # Networking
    # ---------------------------
    def _rate_limited_get(self, url: str) -> requests.Response:
        with self._rate_semaphore:
            with self._rate_lock:
                elapsed = time.monotonic() - self._last_request_time
                wait = self.delay - elapsed
                if wait > 0:
                    time.sleep(wait)
                self._last_request_time = time.monotonic()
            return self.session.get(url, timeout=30)

    # ---------------------------
    # Parsing helpers
    # ---------------------------
    def parse_valid_entities(self, valid_entities_str) -> Dict[str, str]:
        """Parse valid_entity_sequences into a dict (handles dict or stringified dict)."""
        if isinstance(valid_entities_str, dict):
            return valid_entities_str
        try:
            if pd.isna(valid_entities_str) or valid_entities_str == '':
                return {}
            return ast.literal_eval(valid_entities_str)
        except (ValueError, SyntaxError) as e:
            logger.warning(f"Failed to parse valid entities: {valid_entities_str}. Error: {e}")
            return {}

    def parse_binding_sites(self, residues_involvement: Any) -> Dict[str, List[str]]:
        """
        Parse residues_involvement into {"<entity_id> - <bm_id>": [residues]}.
        Accepts a dict, a JSON string, or a Python-literal string.
        """
        if isinstance(residues_involvement, dict):
            return residues_involvement

        if isinstance(residues_involvement, str) and residues_involvement.strip():
            try:
                parsed = json.loads(residues_involvement)
                if isinstance(parsed, dict):
                    return parsed
            except json.JSONDecodeError:
                pass
            try:
                parsed = ast.literal_eval(residues_involvement)
                if isinstance(parsed, dict):
                    return parsed
            except (ValueError, SyntaxError):
                logger.warning(f"Failed to parse residues_involvement (dict expected): {residues_involvement}")
                return {}
        return {}

    def extract_residue_number(self, residue_str: str) -> Optional[int]:
        """Extract numeric position from a residue string (e.g., '99E' -> 99)."""
        try:
            numeric_part = ''.join(filter(str.isdigit, residue_str))
            return int(numeric_part) if numeric_part else None
        except ValueError:
            return None

    # ---------------------------
    # Retrieval (compact, cached)
    # ---------------------------
    def fetch_score_map(self, pdb_id: str, entity_id: str) -> Optional[Dict[int, float]]:
        """
        Return a compact {residue_position: conservation_score} map for one
        (pdb_id, entity_id), or None if no usable data. The raw JSON response
        is parsed and then discarded so it never accumulates in memory.
        Results are cached (thread-safe) so shared entities are fetched once.
        """
        cache_key = f"{pdb_id.lower()}:{entity_id}"

        with self._cache_lock:
            if cache_key in self._cache:
                return self._cache[cache_key]

        url = f"{self.base_url}/{pdb_id.lower()}/{entity_id}"
        score_map: Optional[Dict[int, float]] = None
        try:
            response = self._rate_limited_get(url)
            if response.status_code == 200:
                payload = response.json()
                data = payload.get('data') if isinstance(payload, dict) else None
                if data:
                    indices = data.get('index', [])
                    scores = data.get('conservation_score', [])
                    if indices and scores:
                        score_map = dict(zip(indices, scores))
                # drop payload/response refs explicitly
                del payload
            elif response.status_code == 404:
                logger.info(f"No conservation data found for {pdb_id}:{entity_id}")
            else:
                logger.warning(f"API request failed for {pdb_id}:{entity_id}. Status: {response.status_code}")
        except requests.exceptions.RequestException as e:
            logger.error(f"Request failed for {pdb_id}:{entity_id}. Error: {e}")
            score_map = None

        with self._cache_lock:
            self._cache[cache_key] = score_map
        return score_map

    def calculate_binding_site_conservation(self, score_map: Optional[Dict[int, float]],
                                            binding_residues: List[str]) -> Dict:
        """
        Compute conservation statistics for binding-site residues given a
        compact {position: score} map.
        """
        empty = {
            'binding_site_conservation_scores': [],
            'avg_binding_site_conservation': None,
            'max_binding_site_conservation': None,
            'min_binding_site_conservation': None,
            'highly_conserved_binding_residues': 0,
        }
        if not score_map:
            return empty

        binding_scores = []
        for residue in binding_residues:
            pos = self.extract_residue_number(residue)
            if pos is not None and pos in score_map:
                binding_scores.append(score_map[pos])

        if not binding_scores:
            return empty

        avg_score = sum(binding_scores) / len(binding_scores)
        return {
            'binding_site_conservation_scores': binding_scores,
            'avg_binding_site_conservation': round(avg_score, 3),
            'max_binding_site_conservation': max(binding_scores),
            'min_binding_site_conservation': min(binding_scores),
            'highly_conserved_binding_residues': sum(1 for s in binding_scores if s >= 2),
        }

    # ---------------------------
    # Row processing
    # ---------------------------
    def process_single_entry(self, row_data: Tuple) -> Dict:
        """
        Process a single row.
        row_data: (index, pdb_id, valid_entities_str, residues_involvement_val)
        """
        idx, pdb_id, valid_entities_str, residues_involvement_val = row_data

        result = {
            'index': idx,
            'pdb_id': pdb_id,
            'conservation_data_retrieved': False,
            'entities_processed': {},          # entity_id -> set/list of bm ids
            'binding_site_conservation': {},   # "<entity> - <bm>" -> detail dict
        }

        valid_entities = self.parse_valid_entities(valid_entities_str)
        if not valid_entities:
            return result

        binding_sites = self.parse_binding_sites(residues_involvement_val)
        if not binding_sites:
            return result

        for key, binding_residues in binding_sites.items():
            if not isinstance(binding_residues, list):
                continue
            try:
                entity_id, bound_mol_id = [part.strip() for part in key.split(' - ', 2)]
            except ValueError:
                logger.warning(f"Unexpected binding key format (expected '<entity> - <bm>'): {key}")
                continue

            if entity_id not in valid_entities:
                continue

            score_map = self.fetch_score_map(pdb_id, entity_id)
            if score_map:
                result['conservation_data_retrieved'] = True
                result['entities_processed'].setdefault(entity_id, set()).add(bound_mol_id)

                binding_conservation = self.calculate_binding_site_conservation(
                    score_map, binding_residues
                )

                result['binding_site_conservation'][f"{entity_id} - {bound_mol_id}"] = {
                    'entity_id': entity_id,
                    'bound_molecule_id': bound_mol_id,
                    'binding_residues': binding_residues,
                    'conservation_stats': binding_conservation,
                }

        result['entities_processed'] = {
            ent: sorted(list(bms)) for ent, bms in result['entities_processed'].items()
        }
        return result

    # ---------------------------
    # DataFrame enrichment
    # ---------------------------
    def enrich_dataframe_with_conservation(self, df: pd.DataFrame,
                                           progress_every: int = 1000) -> pd.DataFrame:
        """
        Enrich the input dataframe with conservation columns.

        Output columns:
            - conservation_data_available: bool
            - entities_with_conservation: {entity_id: [bm_ids]}
            - avg_binding_conservation_per_entity: {"<entity> - <bm>": float|None}
            - max_binding_conservation_per_entity: {"<entity> - <bm>": float|None}
            - highly_conserved_binding_residues_per_entity: {"<entity> - <bm>": int}
            - detailed_conservation_data: {"<entity> - <bm>": {...}}
        """
        logger.info(f"Processing {len(df)} entries for conservation data "
                    f"(max_workers={self.max_workers}, delay={self.delay}s)...")

        row_data = [
            (idx, row['pdb_id'], row['valid_entity_sequences'], row['residues_involvement'])
            for idx, row in df.iterrows()
        ]

        records: Dict[Any, Dict] = {}
        done = 0
        with ThreadPoolExecutor(max_workers=self.max_workers) as executor:
            future_to_idx = {
                executor.submit(self.process_single_entry, data): data[0]
                for data in row_data
            }
            for future in as_completed(future_to_idx):
                idx = future_to_idx[future]
                try:
                    r = future.result()
                    records[r['index']] = r
                except Exception as e:
                    logger.error(f"Error processing entry index={idx}: {e}")
                    # Keep a placeholder so column assembly never KeyErrors.
                    records[idx] = {
                        'index': idx, 'pdb_id': None,
                        'conservation_data_retrieved': False,
                        'entities_processed': {}, 'binding_site_conservation': {},
                    }
                done += 1
                if progress_every and done % progress_every == 0:
                    logger.info(f"  ...processed {done}/{len(row_data)} entries "
                                f"(cache size: {len(self._cache)})")

        df_enriched = df.copy()

        avail_col, ent_col, avg_col, max_col, high_col, detail_col = [], [], [], [], [], []
        for i in df_enriched.index:
            r = records.get(i)
            if r is None:
                avail_col.append(False); ent_col.append({})
                avg_col.append({}); max_col.append({}); high_col.append({}); detail_col.append({})
                continue
            bsc = r['binding_site_conservation']
            avail_col.append(r['conservation_data_retrieved'])
            ent_col.append(r['entities_processed'])
            avg_col.append({k: v['conservation_stats']['avg_binding_site_conservation'] for k, v in bsc.items()})
            max_col.append({k: v['conservation_stats']['max_binding_site_conservation'] for k, v in bsc.items()})
            high_col.append({k: v['conservation_stats']['highly_conserved_binding_residues'] for k, v in bsc.items()})
            detail_col.append(bsc)

        df_enriched['conservation_data_available'] = avail_col
        df_enriched['entities_with_conservation'] = ent_col
        df_enriched['avg_binding_conservation_per_entity'] = avg_col
        df_enriched['max_binding_conservation_per_entity'] = max_col
        df_enriched['highly_conserved_binding_residues_per_entity'] = high_col
        df_enriched['detailed_conservation_data'] = detail_col

        # ── Coverage audit ──
        _avg = df_enriched['avg_binding_conservation_per_entity']
        _non_null = lambda d: sum(v is not None for v in d.values()) if isinstance(d, dict) else 0
        _total = lambda d: len(d) if isinstance(d, dict) else 0

        n = len(df_enriched)
        entries_api_ok = int(df_enriched['conservation_data_available'].sum())
        entries_scored = int((_avg.apply(_non_null) > 0).sum())
        total_sites = int(_avg.apply(_total).sum())
        scored_sites = int(_avg.apply(_non_null).sum())

        if total_sites > 0:
            logger.info(
                f"Conservation coverage — API responded: {entries_api_ok}/{n} entries "
                f"({100*entries_api_ok/n:.1f}%); residue-position matches (non-null avg score): "
                f"{entries_scored}/{n} entries ({100*entries_scored/n:.1f}%), "
                f"{scored_sites}/{total_sites} binding sites ({100*scored_sites/total_sites:.1f}% of sites)"
            )
        else:
            logger.info(f"Conservation coverage — API responded: {entries_api_ok}/{n}; no binding sites to score.")

        return df_enriched

    # ---------------------------
    # Housekeeping
    # ---------------------------
    def clear_cache(self):
        """Free the score-map cache (useful between large runs)."""
        with self._cache_lock:
            self._cache.clear()
