import pandas as pd
import requests
import json
import time
from typing import Dict, List, Tuple, Optional, Any
import ast
from concurrent.futures import ThreadPoolExecutor, as_completed
import logging
from requests.adapters import HTTPAdapter
from threading import Lock, Semaphore


# Set up logging
logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

class PDBConservationRetriever:
    """
    A class to retrieve conservation data from PDBe graph database API
    and integrate it with existing PDB binding site data.
    """

    def __init__(self, max_workers: int = 20, delay: float = 0.1):
        """
        Initialize the conservation retriever.

        Args:
            max_workers: Maximum number of concurrent API requests
            delay: Delay between requests to avoid overwhelming the API
        """
        self.base_url = "https://www.ebi.ac.uk/pdbe/api/v2/pdb/sequence_conservation"
        self.max_workers = max_workers
        self.delay = delay
        self._cache: Dict[str, Optional[Dict]] = {}
        self._cache_lock = Lock()
        self._rate_semaphore = Semaphore(max_workers)
        self._last_request_time = 0.0
        self._rate_lock = Lock()
        self.session = requests.Session()
        self.session.headers.update({
            'User-Agent': 'PDB-Conservation-Retriever/1.0',
            'Accept': 'application/json'
        })
        
        # Match pool size to worker count to avoid "Connection pool is full" warnings
        adapter = HTTPAdapter(
            pool_connections=max_workers,
            pool_maxsize=max_workers,
            max_retries=3
        )
        self.session.mount("https://", adapter)
        self.session.mount("http://", adapter)

    def _rate_limited_get(self, url: str) -> requests.Response:
        with self._rate_semaphore:
            with self._rate_lock:
                elapsed = time.monotonic() - self._last_request_time
                wait = self.delay - elapsed
                if wait > 0:
                    time.sleep(wait)
                self._last_request_time = time.monotonic()
            return self.session.get(url, timeout=30)
        
    def _prefetch_unique_entities(self, df: pd.DataFrame):
        pairs = set()
        for _, row in df.iterrows():
            entities = self.parse_valid_entities(row['valid_entity_sequences'])
            binding_sites = self.parse_binding_sites(row['residues_involvement'])
            for key in binding_sites:
                try:
                    entity_id, _ = [p.strip() for p in key.split(' - ', 1)]
                    if entity_id in entities:
                        pairs.add((row['pdb_id'].lower(), entity_id))
                except ValueError:
                    continue

        logger.info(f"Pre-fetching {len(pairs)} unique (pdb_id, entity_id) pairs...")
        with ThreadPoolExecutor(max_workers=self.max_workers) as executor:
            futures = {
                executor.submit(self.fetch_conservation_data, pdb_id, entity_id): (pdb_id, entity_id)
                for pdb_id, entity_id in pairs
            }
            for future in as_completed(futures):
                future.result()
        logger.info("Pre-fetching complete.")

    # ---------------------------
    # Parsing helpers
    # ---------------------------
    def parse_valid_entities(self, valid_entities_str) -> Dict[str, str]:
        """
        Parse the valid_entity_sequences column into a dictionary.
        Handles both already-parsed dicts (in-memory DataFrames) and
        stringified dicts (DataFrames loaded from CSV).
        """
        # Already a dict (in-memory DataFrame — no CSV round-trip)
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
        Parse the residues_involvement column.

        NEW FORMAT (machine-readable dict):
            {'<entity_id> - <boundmoleculeid>': ['46H', '65H', ...], ...}

        Accepts:
        - dict (preferred, already parsed)
        - JSON string / Python-literal string of the same dict

        Returns:
            Dict mapping "<entity_id> - <boundmoleculeid>" -> list of residues
        """
        # Already a dict
        if isinstance(residues_involvement, dict):
            return residues_involvement

        # Try JSON first
        if isinstance(residues_involvement, str) and residues_involvement.strip():
            try:
                parsed = json.loads(residues_involvement)
                if isinstance(parsed, dict):
                    return parsed
            except json.JSONDecodeError:
                pass
            # Fallback to Python literal (e.g., single quotes)
            try:
                parsed = ast.literal_eval(residues_involvement)
                if isinstance(parsed, dict):
                    return parsed
            except (ValueError, SyntaxError):
                logger.warning(f"Failed to parse residues_involvement (dict expected): {residues_involvement}")
                return {}
        return {}

    # ---------------------------
    # Retrieval / computation
    # ---------------------------
    def extract_residue_number(self, residue_str: str) -> Optional[int]:
        """Extract numeric position from residue string (e.g., '99E' -> 99)."""
        try:
            numeric_part = ''.join(filter(str.isdigit, residue_str))
            return int(numeric_part) if numeric_part else None
        except ValueError:
            return None

    def fetch_conservation_data(self, pdb_id: str, entity_id: str) -> Optional[Dict]:
        """
        Fetch conservation data for a specific PDB entry and entity.
        """
        cache_key = f"{pdb_id.lower()}:{entity_id}"

        with self._cache_lock:
            if cache_key in self._cache:
                return self._cache[cache_key]

        url = f"{self.base_url}/{pdb_id.lower()}/{entity_id}"
        try:
            response = self._rate_limited_get(url)
            result = response.json() if response.status_code == 200 else None
            if response.status_code == 404:
                logger.info(f"No conservation data found for {pdb_id}:{entity_id}")
            elif response.status_code not in (200, 404):
                logger.warning(f"API request failed for {pdb_id}:{entity_id}. Status: {response.status_code}")
        except requests.exceptions.RequestException as e:
            logger.error(f"Request failed for {pdb_id}:{entity_id}. Error: {e}")
            result = None

        with self._cache_lock:
            self._cache[cache_key] = result
        return result

    def calculate_binding_site_conservation(self, conservation_data: Dict,
                                            binding_residues: List[str]) -> Dict:
        """
        Calculate conservation statistics for binding site residues.
        """
        if not conservation_data or 'data' not in conservation_data:
            return {
                'binding_site_conservation_scores': [],
                'avg_binding_site_conservation': None,
                'max_binding_site_conservation': None,
                'min_binding_site_conservation': None,
                'highly_conserved_binding_residues': 0
            }

        data = conservation_data['data']
        indices = data.get('index', [])
        scores = data.get('conservation_score', [])

        position_to_score = dict(zip(indices, scores))

        binding_scores = []
        for residue in binding_residues:
            pos = self.extract_residue_number(residue)
            if pos is not None and pos in position_to_score:
                binding_scores.append(position_to_score[pos])

        if not binding_scores:
            return {
                'binding_site_conservation_scores': [],
                'avg_binding_site_conservation': None,
                'max_binding_site_conservation': None,
                'min_binding_site_conservation': None,
                'highly_conserved_binding_residues': 0
            }

        avg_score = sum(binding_scores) / len(binding_scores)
        max_score = max(binding_scores)
        min_score = min(binding_scores)
        highly_conserved = sum(1 for score in binding_scores if score >= 2)

        return {
            'binding_site_conservation_scores': binding_scores,
            'avg_binding_site_conservation': round(avg_score, 3),
            'max_binding_site_conservation': max_score,
            'min_binding_site_conservation': min_score,
            'highly_conserved_binding_residues': highly_conserved
        }

    # ---------------------------
    # Row processing
    # ---------------------------
    def process_single_entry(self, row_data: Tuple) -> Dict:
        """
        Process a single DataFrame row to retrieve conservation data.

        row_data: (index, pdb_id, valid_entities_str, residues_involvement_val)
        """
        idx, pdb_id, valid_entities_str, residues_involvement_val = row_data

        result = {
            'index': idx,
            'pdb_id': pdb_id,
            'conservation_data_retrieved': False,
            'entities_processed': {},  # dict: entity_id -> list of bm ids
            'binding_site_conservation': {}  # dict: "<entity> - <bm>" -> detail dict
        }

        valid_entities = self.parse_valid_entities(valid_entities_str)
        if not valid_entities:
            return result

        binding_sites = self.parse_binding_sites(residues_involvement_val)
        if not binding_sites:
            return result

        # binding_sites: {"<entity> - <bm>": [residues]}
        for key, binding_residues in binding_sites.items():
            if not isinstance(binding_residues, list):
                continue
            # split "<entity> - <bm>"
            try:
                entity_id, bound_mol_id = [part.strip() for part in key.split(' - ', 2)]
            except ValueError:
                logger.warning(f"Unexpected binding key format (expected '<entity> - <bm>'): {key}")
                continue

            if entity_id not in valid_entities:
                # entity not in valid list
                continue

            conservation_data = self.fetch_conservation_data(pdb_id, entity_id)
            if conservation_data:
                result['conservation_data_retrieved'] = True
                result['entities_processed'].setdefault(entity_id, set()).add(bound_mol_id)

                binding_conservation = self.calculate_binding_site_conservation(
                    conservation_data, binding_residues
                )

                result['binding_site_conservation'][f"{entity_id} - {bound_mol_id}"] = {
                    'entity_id': entity_id,
                    'bound_molecule_id': bound_mol_id,
                    'binding_residues': binding_residues,
                    'conservation_stats': binding_conservation
                }

        # Convert entity bm-id sets to sorted lists for JSON/pickling friendliness
        result['entities_processed'] = {
            ent: sorted(list(bms)) for ent, bms in result['entities_processed'].items()
        }
        return result

    # ---------------------------
    # DataFrame enrichment
    # ---------------------------
    def enrich_dataframe_with_conservation(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        Enrich the input dataframe with conservation data.

        Input columns expected:
            - pdb_id
            - valid_entity_sequences  (stringified dict):
                {'<entity>': ['<sequence>'], ...}
            - residues_involvement    (DICT or stringified dict):
                {'<entity> - <bm>': ['46H', '65H'], ...}

        Output columns (all DICTIONARIES where applicable):
            - conservation_data_available: bool
            - entities_with_conservation: {entity_id: [bm_ids]}
            - avg_binding_conservation_per_entity: {"<entity> - <bm>": float|None}
            - max_binding_conservation_per_entity: {"<entity> - <bm>": float|None}
            - highly_conserved_binding_residues_per_entity: {"<entity> - <bm>": int}
            - detailed_conservation_data: {"<entity> - <bm>": {...}}
        """
        logger.info(f"Processing {len(df)} entries for conservation data...")
        self._prefetch_unique_entities(df)

        row_data = [
            (idx, row['pdb_id'], row['valid_entity_sequences'], row['residues_involvement'])
            for idx, row in df.iterrows()
        ]

        results = []
        with ThreadPoolExecutor(max_workers=self.max_workers) as executor:
            future_to_data = {
                executor.submit(self.process_single_entry, data): data
                for data in row_data
            }
            for future in as_completed(future_to_data):
                try:
                    results.append(future.result())
                except Exception as e:
                    logger.error(f"Error processing entry: {e}")

        df_enriched = df.copy()

        records = {r['index']: r for r in results}

        avail_col, ent_col, avg_col, max_col, high_col, detail_col = [], [], [], [], [], []
        for i in df_enriched.index:
            r = records[i]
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

# ── Coverage audit: distinguish API response from actual score matches ──
        _avg = df_enriched['avg_binding_conservation_per_entity']
        _non_null = lambda d: sum(v is not None for v in d.values()) if isinstance(d, dict) else 0
        _total    = lambda d: len(d) if isinstance(d, dict) else 0

        n                = len(df_enriched)
        entries_api_ok   = int(df_enriched['conservation_data_available'].sum())
        entries_scored   = int((_avg.apply(_non_null) > 0).sum())
        total_sites      = int(_avg.apply(_total).sum())
        scored_sites     = int(_avg.apply(_non_null).sum())

        logger.info(
            f"Conservation coverage — "
            f"API responded: {entries_api_ok}/{n} entries "
            f"({100*entries_api_ok/n:.1f}%); "
            f"residue-position matches (non-null avg score): {entries_scored}/{n} entries "
            f"({100*entries_scored/n:.1f}%), "
            f"{scored_sites}/{total_sites} binding sites "
            f"({100*scored_sites/total_sites:.1f}% of sites)"
            if total_sites > 0 else
            f"Conservation coverage — API responded: {entries_api_ok}/{n}; no binding sites to score."
        )
        
        return df_enriched
