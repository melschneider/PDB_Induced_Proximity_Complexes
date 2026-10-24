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
from collections import OrderedDict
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
      - The cache is a BOUNDED LRU. Cache keys are (pdb_id, entity_id) and
        pdb_id is the primary key of the frame, so an entry is only ever reused
        within the row that created it — by the protein–protein layer reusing
        the protein–ligand layer's score map for the same entity. Retaining
        entries beyond that window buys nothing and costs ~30 kB per entity
        (a dict of boxed ints and floats, one per residue), which across a
        full run is hundreds of MB of pure growth. `cache_size` only has to
        cover the rows in flight at once.
    """

    def __init__(self, max_workers: int = 5, delay: float = 0.06,
                 cache_size: Optional[int] = None):
        """
        Args:
            max_workers: Maximum number of concurrent API requests.
            delay: Minimum spacing (seconds) between request starts.
            cache_size: Maximum number of (pdb, entity) score maps held at once.
                Defaults to 32x max_workers -- far more than the rows in flight,
                so eviction never costs a refetch in practice, while still being
                a constant (~5 MB) rather than growing with the dataset. Pass
                None for the default; pass 0 to disable the cache entirely (the
                protein-protein layer then re-fetches each score map).
        """
        self.base_url = "https://www.ebi.ac.uk/pdbe/api/v2/pdb/sequence_conservation"
        self.max_workers = max_workers
        self.delay = delay

        # Bounded LRU of compact score maps (not raw JSON). See the class
        # docstring for why this does not need to grow with the dataset.
        self.cache_size = (32 * max_workers) if cache_size is None else int(cache_size)
        self._cache: "OrderedDict[str, Optional[Dict[int, float]]]" = OrderedDict()
        self._cache_lock = Lock()
        self._cache_hits = 0
        self._cache_misses = 0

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
        """Parse valid_entity_sequences_construct into a dict (handles dict or stringified dict)."""
        if isinstance(valid_entities_str, dict):
            return valid_entities_str
        try:
            if pd.isna(valid_entities_str) or valid_entities_str == '':
                return {}
            return ast.literal_eval(valid_entities_str)
        except (ValueError, SyntaxError) as e:
            logger.warning(f"Failed to parse valid entities: {valid_entities_str}. Error: {e}")
            return {}

    def parse_binding_sites(self, residues_involvement_entityseq: Any) -> Dict[str, List[str]]:
        """
        Parse residues_involvement_entityseq into {"<entity_id> - <bm_id>": [residues]}.
        Accepts a dict, a JSON string, or a Python-literal string.
        """
        if isinstance(residues_involvement_entityseq, dict):
            return residues_involvement_entityseq

        if isinstance(residues_involvement_entityseq, str) and residues_involvement_entityseq.strip():
            try:
                parsed = json.loads(residues_involvement_entityseq)
                if isinstance(parsed, dict):
                    return parsed
            except json.JSONDecodeError:
                pass
            try:
                parsed = ast.literal_eval(residues_involvement_entityseq)
                if isinstance(parsed, dict):
                    return parsed
            except (ValueError, SyntaxError):
                logger.warning(f"Failed to parse residues_involvement_entityseq (dict expected): {residues_involvement_entityseq}")
                return {}
        return {}

    def extract_residue_number(self, residue_str: str) -> Optional[int]:
        """Extract numeric position from a residue string (e.g., '99E' -> 99)."""
        try:
            numeric_part = ''.join(filter(str.isdigit, str(residue_str)))
            return int(numeric_part) if numeric_part else None
        except ValueError:
            return None

    def parse_pp_residues(self, pp_residues: Any) -> Dict[str, List]:
        """
        Parse the protein–protein interface residue mapping into
        {entity_id: [residue_positions]}.

        Accepts a dict, a JSON string, or a Python-literal string (the PISA
        `ip_residues_by_entity_entityseq` value, which may arrive as a real dict from a
        pickle or as a stringified dict from a CSV round-trip). Returns {} for
        anything unusable (e.g. when the PISA step was not run).
        """
        if pp_residues is None:
            return {}
        if isinstance(pp_residues, dict):
            return pp_residues
        if isinstance(pp_residues, str) and pp_residues.strip():
            for parser in (json.loads, ast.literal_eval):
                try:
                    parsed = parser(pp_residues)
                    if isinstance(parsed, dict):
                        return parsed
                except (ValueError, SyntaxError, json.JSONDecodeError):
                    continue
        return {}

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
                self._cache.move_to_end(cache_key)   # mark as recently used
                self._cache_hits += 1
                return self._cache[cache_key]
            self._cache_misses += 1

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

        if self.cache_size > 0:
            with self._cache_lock:
                self._cache[cache_key] = score_map
                self._cache.move_to_end(cache_key)
                while len(self._cache) > self.cache_size:
                    self._cache.popitem(last=False)   # evict least recently used
        return score_map

    def calculate_binding_site_conservation(self, score_map: Optional[Dict[int, float]],
                                            binding_residues: List[str],
                                            keep_scores: bool = True) -> Dict:
        """
        Compute conservation statistics for binding-site residues given a
        compact {position: score} map.

        `keep_scores=False` omits the per-residue score list, keeping only the
        four summary statistics. The list is the single largest contributor to
        detailed_conservation_data_entityseq and is debug detail; see
        enrich_dataframe_with_conservation(keep_residue_detail=...).
        """
        empty = {
            'binding_site_conservation_scores': [] if keep_scores else None,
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
            'binding_site_conservation_scores': binding_scores if keep_scores else None,
            'avg_binding_site_conservation': round(avg_score, 3),
            'max_binding_site_conservation': max(binding_scores),
            'min_binding_site_conservation': min(binding_scores),
            'highly_conserved_binding_residues': sum(1 for s in binding_scores if s >= 2),
        }

    # ---------------------------
    # Row processing
    # ---------------------------
    def process_single_entry(self, row_data: Tuple,
                            keep_residue_detail: bool = True) -> Dict:
        """
        Process a single row.
        row_data: (index, pdb_id, valid_entities_str, residues_involvement_val,
                   pp_residues_by_entity)

        `keep_residue_detail=False` drops the per-residue score lists and the
        copies of the residue labels (which already live in residues_involvement_entityseq
        and pisa_data["ip_residues_by_entity_entityseq"]) from the returned detail dicts,
        keeping the summary statistics.

        `pp_residues_by_entity` is an optional {entity_id: [label_seq_id, ...]}
        mapping of protein–protein interface residues (from the PISA step, Step
        5.7). When supplied, conservation is ALSO scored at those residues using
        the very same per-(pdb, entity) score map fetched for the protein–ligand
        binding site — so the second layer costs no extra API calls.
        """
        (idx, pdb_id, valid_entities_str,
         residues_involvement_val, pp_residues_by_entity) = row_data

        result = {
            'index': idx,
            'pdb_id': pdb_id,
            'conservation_data_retrieved': False,
            'entities_processed': {},          # entity_id -> set/list of bm ids
            'binding_site_conservation': {},   # "<entity> - <bm>" -> detail dict (protein–ligand)
            'pp_conservation': {},             # entity_id -> detail dict (protein–protein)
        }

        valid_entities = self.parse_valid_entities(valid_entities_str)
        if not valid_entities:
            return result

        binding_sites = self.parse_binding_sites(residues_involvement_val)

        # ── Layer 1: protein–ligand binding-site conservation ───────────────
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
                    score_map, binding_residues, keep_scores=keep_residue_detail
                )

                detail = {
                    'entity_id': entity_id,
                    'bound_molecule_id': bound_mol_id,
                    'conservation_stats': binding_conservation,
                }
                if keep_residue_detail:
                    # Duplicate of residues_involvement_entityseq; only stored on request.
                    detail['binding_residues'] = binding_residues
                result['binding_site_conservation'][f"{entity_id} - {bound_mol_id}"] = detail

        # ── Layer 2: protein–protein interface conservation (optional) ──────
        # Reuses the cached score map per (pdb, entity); no additional requests.
        pp_residues_by_entity = self.parse_pp_residues(pp_residues_by_entity)
        for entity_id, pp_residues in pp_residues_by_entity.items():
            entity_id = str(entity_id).strip()
            if entity_id not in valid_entities:
                continue
            # Normalise residue positions to strings so the shared
            # calculate_binding_site_conservation() residue parser handles them.
            pp_residue_labels = [str(r) for r in (pp_residues or [])]
            if not pp_residue_labels:
                continue

            score_map = self.fetch_score_map(pdb_id, entity_id)   # cached
            if score_map:
                result['conservation_data_retrieved'] = True
                result['entities_processed'].setdefault(entity_id, set())

                pp_conservation = self.calculate_binding_site_conservation(
                    score_map, pp_residue_labels, keep_scores=keep_residue_detail
                )

                pp_detail = {
                    'entity_id': entity_id,
                    'conservation_stats': pp_conservation,
                }
                if keep_residue_detail:
                    # Duplicate of pisa_data["ip_residues_by_entity_entityseq"].
                    pp_detail['interface_residues'] = pp_residues
                result['pp_conservation'][entity_id] = pp_detail

        result['entities_processed'] = {
            ent: sorted(list(bms)) for ent, bms in result['entities_processed'].items()
        }
        return result

    # ---------------------------
    # DataFrame enrichment
    # ---------------------------
    def enrich_dataframe_with_conservation(self, df: pd.DataFrame,
                                           progress_every: int = 1000,
                                           pisa_residues: Optional[Dict[str, Any]] = None,
                                           keep_residue_detail: bool = False,
                                           copy: bool = True,
                                           ) -> pd.DataFrame:
        """
        Enrich the input dataframe with conservation columns.

        Protein–ligand binding-site conservation (always produced):
            - conservation_data_available: bool
            - entities_with_conservation: {entity_id: [bm_ids]}
            - avg_binding_conservation_per_entity: {"<entity> - <bm>": float|None}
            - max_binding_conservation_per_entity: {"<entity> - <bm>": float|None}
            - highly_conserved_binding_residues_per_entity: {"<entity> - <bm>": int}
            - detailed_conservation_data_entityseq: {"<entity> - <bm>": {...}}

        Protein–protein interface conservation (always produced; populated only
        when `pisa_residues` is supplied — otherwise empty dicts):
            - avg_pp_conservation_per_entity: {entity_id: float|None}
            - max_pp_conservation_per_entity: {entity_id: float|None}
            - highly_conserved_pp_residues_per_entity: {entity_id: int}
            - detailed_pp_conservation_data_entityseq: {entity_id: {...}}

        Parameters
        ----------
        pisa_residues
            OPTIONAL second-layer input. A mapping ``{pdb_id: {entity_id:
            [label_seq_id, ...]}}`` of protein–protein interface residues, taken
            from the PISA step's ``pisa_data["ip_residues_by_entity_entityseq"]`` (Step
            5.7). When provided, conservation is also scored at the P-P interface
            using the SAME per-(pdb, entity) score map already fetched for the
            protein–ligand site — no additional API calls are made. When omitted,
            only the protein–ligand layer is computed and the four ``*_pp_*``
            columns are present but empty. Keyed by ``pdb_id`` so it can be built
            from the separate ``df_final_with_pisa`` output without carrying any
            PISA columns into ``df_final_with_conservation``.
        keep_residue_detail
            Store the per-residue conservation score lists, and the copies of the
            residue labels, inside ``detailed_conservation_data_entityseq`` and
            ``detailed_pp_conservation_data_entityseq``. These are the largest contributors
            to those two columns and are redundant: the residue labels already
            live in ``residues_involvement_entityseq`` and ``pisa_data["ip_residues_by_
            entity"]``, and the per-residue scores are debug detail that the
            analysis notebooks do not read. Default False keeps the structure of
            both columns and all summary statistics, with
            ``binding_site_conservation_scores`` set to None and the residue-label
            copies omitted. Set True to restore the previous full payload.
        copy
            Copy the frame before adding the ten columns (default True). Pass
            False on large frames to add them in place and avoid duplicating a
            frame that is already the largest object in the session.
        """
        pp_enabled = bool(pisa_residues)
        pisa_residues = pisa_residues or {}
        logger.info(
            f"Processing {len(df)} entries for conservation data "
            f"(max_workers={self.max_workers}, delay={self.delay}s; "
            f"protein–protein layer: {'on' if pp_enabled else 'off'})..."
        )

        # zip over the four needed columns rather than iterrows(): on a wide
        # object-dtype frame iterrows() materialises a Series per row, which is
        # slow and allocates heavily for no benefit here.
        row_data = [
            (idx, pdb, seqs, involvement,
             pisa_residues.get(pdb, {}) if pp_enabled else {})
            for idx, pdb, seqs, involvement in zip(
                df.index, df['pdb_id'], df['valid_entity_sequences_construct'],
                df['residues_involvement_entityseq'],
            )
        ]

        records: Dict[Any, Dict] = {}
        done = 0
        with ThreadPoolExecutor(max_workers=self.max_workers) as executor:
            future_to_idx = {
                executor.submit(self.process_single_entry, data, keep_residue_detail): data[0]
                for data in row_data
            }
            for future in as_completed(future_to_idx):
                idx = future_to_idx[future]
                try:
                    r = future.result()
                    records[r['index']] = r
                    # A completed Future holds on to its result; drop it so the
                    # detail dicts are referenced once (by `records`), not twice.
                    del future_to_idx[future]
                except Exception as e:
                    logger.error(f"Error processing entry index={idx}: {e}")
                    # Keep a placeholder so column assembly never KeyErrors.
                    records[idx] = {
                        'index': idx, 'pdb_id': None,
                        'conservation_data_retrieved': False,
                        'entities_processed': {}, 'binding_site_conservation': {},
                        'pp_conservation': {},
                    }
                done += 1
                if progress_every and done % progress_every == 0:
                    logger.info(f"  ...processed {done}/{len(row_data)} entries "
                                f"(cache {len(self._cache)}/{self.cache_size}, "
                                f"hits {self._cache_hits})")

        del row_data
        df_enriched = df.copy() if copy else df

        avail_col, ent_col, avg_col, max_col, high_col, detail_col = [], [], [], [], [], []
        pp_avg_col, pp_max_col, pp_high_col, pp_detail_col = [], [], [], []
        for i in df_enriched.index:
            r = records.get(i)
            if r is None:
                avail_col.append(False); ent_col.append({})
                avg_col.append({}); max_col.append({}); high_col.append({}); detail_col.append({})
                pp_avg_col.append({}); pp_max_col.append({}); pp_high_col.append({}); pp_detail_col.append({})
                continue
            bsc = r['binding_site_conservation']
            avail_col.append(r['conservation_data_retrieved'])
            ent_col.append(r['entities_processed'])
            avg_col.append({k: v['conservation_stats']['avg_binding_site_conservation'] for k, v in bsc.items()})
            max_col.append({k: v['conservation_stats']['max_binding_site_conservation'] for k, v in bsc.items()})
            high_col.append({k: v['conservation_stats']['highly_conserved_binding_residues'] for k, v in bsc.items()})
            detail_col.append(bsc)

            ppc = r.get('pp_conservation', {})
            pp_avg_col.append({k: v['conservation_stats']['avg_binding_site_conservation'] for k, v in ppc.items()})
            pp_max_col.append({k: v['conservation_stats']['max_binding_site_conservation'] for k, v in ppc.items()})
            pp_high_col.append({k: v['conservation_stats']['highly_conserved_binding_residues'] for k, v in ppc.items()})
            pp_detail_col.append(ppc)

        df_enriched['conservation_data_available'] = avail_col
        df_enriched['entities_with_conservation'] = ent_col
        df_enriched['avg_binding_conservation_per_entity'] = avg_col
        df_enriched['max_binding_conservation_per_entity'] = max_col
        df_enriched['highly_conserved_binding_residues_per_entity'] = high_col
        df_enriched['detailed_conservation_data_entityseq'] = detail_col

        df_enriched['avg_pp_conservation_per_entity'] = pp_avg_col
        df_enriched['max_pp_conservation_per_entity'] = pp_max_col
        df_enriched['highly_conserved_pp_residues_per_entity'] = pp_high_col
        df_enriched['detailed_pp_conservation_data_entityseq'] = pp_detail_col

        del records

        # ── Coverage audit ──
        _non_null = lambda d: sum(v is not None for v in d.values()) if isinstance(d, dict) else 0
        _total = lambda d: len(d) if isinstance(d, dict) else 0

        _avg = df_enriched['avg_binding_conservation_per_entity']
        n = len(df_enriched)
        entries_api_ok = int(df_enriched['conservation_data_available'].sum())
        entries_scored = int((_avg.apply(_non_null) > 0).sum())
        total_sites = int(_avg.apply(_total).sum())
        scored_sites = int(_avg.apply(_non_null).sum())

        if total_sites > 0:
            logger.info(
                f"Conservation coverage (protein–ligand) — API responded: {entries_api_ok}/{n} entries "
                f"({100*entries_api_ok/n:.1f}%); residue-position matches (non-null avg score): "
                f"{entries_scored}/{n} entries ({100*entries_scored/n:.1f}%), "
                f"{scored_sites}/{total_sites} binding sites ({100*scored_sites/total_sites:.1f}% of sites)"
            )
        else:
            logger.info(f"Conservation coverage (protein–ligand) — API responded: {entries_api_ok}/{n}; no binding sites to score.")

        if pp_enabled:
            _pp_avg = df_enriched['avg_pp_conservation_per_entity']
            pp_total = int(_pp_avg.apply(_total).sum())
            pp_scored = int(_pp_avg.apply(_non_null).sum())
            pp_entries = int((_pp_avg.apply(_non_null) > 0).sum())
            if pp_total > 0:
                logger.info(
                    f"Conservation coverage (protein–protein) — "
                    f"{pp_entries}/{n} entries with ≥1 scored interface entity; "
                    f"{pp_scored}/{pp_total} interface entities scored "
                    f"({100*pp_scored/pp_total:.1f}%)"
                )
            else:
                logger.info("Conservation coverage (protein–protein) — no PISA interface residues to score.")

        return df_enriched

    # ---------------------------
    # Housekeeping
    # ---------------------------
    def clear_cache(self):
        """Free the score-map cache (useful between large runs)."""
        with self._cache_lock:
            self._cache.clear()
