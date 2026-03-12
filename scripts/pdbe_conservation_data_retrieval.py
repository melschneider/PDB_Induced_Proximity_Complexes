import pandas as pd
import requests
import json
import time
from typing import Dict, List, Tuple, Optional, Any
import ast
from concurrent.futures import ThreadPoolExecutor, as_completed
import logging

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
        self.session = requests.Session()
        self.session.headers.update({
            'User-Agent': 'PDB-Conservation-Retriever/1.0',
            'Accept': 'application/json'
        })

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
        url = f"{self.base_url}/{pdb_id.lower()}/{entity_id}"
        try:
            time.sleep(self.delay)  # Rate limiting
            response = self.session.get(url, timeout=30)
            if response.status_code == 200:
                return response.json()
            elif response.status_code == 404:
                logger.info(f"No conservation data found for {pdb_id}:{entity_id}")
                return None
            else:
                logger.warning(f"API request failed for {pdb_id}:{entity_id}. Status: {response.status_code}")
                return None
        except requests.exceptions.RequestException as e:
            logger.error(f"Request failed for {pdb_id}:{entity_id}. Error: {e}")
            return None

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

        results.sort(key=lambda x: x['index'])

        df_enriched = df.copy()
        df_enriched['conservation_data_available'] = False
        df_enriched['entities_with_conservation'] = None
        df_enriched['avg_binding_conservation_per_entity'] = None
        df_enriched['max_binding_conservation_per_entity'] = None
        df_enriched['highly_conserved_binding_residues_per_entity'] = None
        df_enriched['detailed_conservation_data'] = None

        for result in results:
            idx = result['index']
            df_enriched.at[idx, 'conservation_data_available'] = result['conservation_data_retrieved']

            # Build per-key dictionaries
            avg_dict: Dict[str, Optional[float]] = {}
            max_dict: Dict[str, Optional[float]] = {}
            high_dict: Dict[str, int] = {}
            detail_dict: Dict[str, Dict] = {}

            for binding_key, binding_data in result['binding_site_conservation'].items():
                stats = binding_data['conservation_stats']
                avg_dict[binding_key] = stats['avg_binding_site_conservation']
                max_dict[binding_key] = stats['max_binding_site_conservation']
                high_dict[binding_key] = stats['highly_conserved_binding_residues']
                detail_dict[binding_key] = binding_data  # full detail for this binding site

            df_enriched.at[idx, 'entities_with_conservation'] = result['entities_processed']
            df_enriched.at[idx, 'avg_binding_conservation_per_entity'] = avg_dict
            df_enriched.at[idx, 'max_binding_conservation_per_entity'] = max_dict
            df_enriched.at[idx, 'highly_conserved_binding_residues_per_entity'] = high_dict
            df_enriched.at[idx, 'detailed_conservation_data'] = detail_dict

        logger.info(f"Successfully processed {sum(df_enriched['conservation_data_available'])} entries with conservation data")
        return df_enriched
