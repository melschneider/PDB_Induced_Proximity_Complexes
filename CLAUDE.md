# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Purpose

This project builds a curated structural database of **induced proximity ternary complexes** from the Protein Data Bank (PDB). It identifies cases where a small-molecule ligand mediates proximity between two distinct proteins — the mechanism underlying **PROTACs** and **molecular glues** (targeted protein degradation). The main output is `outputs/df_final_all.csv` / `.pkl`.

Internal database name: **ProxiPDB** (used in assumptions.md and inside notebooks).

## Environment Setup

**Primary (uv):**
```bash
uv sync
uv run jupyter lab
```

**Alternative (Conda):**
```bash
conda env create -f environment.yml
conda activate induced-proximity-db
jupyter lab
```

## Repository Structure

```
( repo root )
├── notebooks/
│   ├── PDB_induced_proximity_ternary_complexes.ipynb      # Main pipeline
│   ├── dataset_analysis.ipynb                             # Dataset overview
│   ├── binding_site_analysis.ipynb                        # Binding site characterisation
│   ├── small_molecule_compound_analysis.ipynb             # Small molecule analysis
│   ├── ubiquitination_analysis.ipynb                      # Ubiquitination site analysis
│   ├── keyword_search_comparison.ipynb                    # Sensitivity/precision benchmark
│   ├── PDB_induced_proximity_ternary_complexes_old.ipynb  # Untracked backup
│   └── dataset_analysis_old.ipynb                         # Untracked backup
├── scripts/
│   ├── pdbe_conservation_data_retrieval.py                # Class: PDBConservationRetriever
│   ├── pdbe_pisa_data_retrieval.py                        # PISA data retrieval functions
│   ├── notebook_helpers.py                                # Pure-logic helpers extracted from notebook cells
│   ├── uniprot_numbering.py                               # Entity-sequence ⇄ UniProt residue numbering
│   └── plot_style.py                                      # Shared publication figure style
├── tests/                                                  # Unit test suite (pytest)
│   ├── test_pisa_logic.py
│   ├── test_conservation.py
│   ├── test_plot_style.py
│   ├── test_notebook_helpers.py
│   └── conftest.py
├── external_data/
│   ├── mUbiSiDa_data_2013_10_22.xlsx                      # Ubiquitination data (mUbiSiDa)
│   ├── PSP_Ubiquitination_site_dataset.tsv                # Ubiquitination data (PhosphoSitePlus)
│   └── ubiquitination_sites.csv                           # Ubiquitination data (UbiNet 2.0)
├── outputs/                                               # All pipeline outputs (gitignored)
│   ├── df_final_all.csv / .pkl                            # Master validated dataset
│   ├── df_mglue.csv / .pkl                                # Molecular glues subset (broad)
│   ├── df_mglue_ubipathway.csv / .pkl                     # Molecular glue degraders
│   ├── df_bivalent.csv / .pkl                             # Bivalent molecules subset (broad)
│   ├── df_protac_ubipathway.csv / .pkl                    # PROTACs (bivalent + UPS filter)
│   ├── df_mhook.csv / .pkl                                # Molecular hooks subset (broad)
│   ├── df_mhook_ubipathway.csv / .pkl                     # Hooks + UPS filter
│   ├── compound_fragments.csv / .pkl                      # Fragment → SMILES/InChI/InChIKey
│   ├── compound_scaffolds.csv / .pkl                      # CCD → Murcko scaffold
│   ├── compound_summary.csv / .pkl                        # CCD → ~25 physchem + cross-links
│   ├── compound_interactions.csv / .pkl                   # Long-format interaction fingerprints
│   ├── compound_similar_compounds.csv / .pkl              # Stereoisomers / scaffold / similarity
│   ├── compound_ligand_class.csv / .pkl                   # CCD → chemical class
│   ├── accessible_ubi_sites.csv                           # Per-target accessible ubiquitination sites
│   ├── ubi_uniprot_dict.json                              # UPS accession → protein name
│   ├── ubi_uniprot_accessions.pkl                         # Set of UPS accessions
│   ├── df_final_with_pisa.csv / .pkl                      # df_final + PISA columns
│   ├── df_final_with_conservation.csv / .pkl              # df_final + conservation columns
│   ├── uniprot_numbering_cache.pkl                        # Construct→UniProt maps (Step 5.6c)
│   ├── uniprot_numbering_audit.csv                        # Numbering validation panel (5.6c)
│   ├── compound_designed_chemistry.csv / .pkl             # Per-CCD designed-chem verdict (5.6d)
│   ├── compound_designed_chemistry_rule.json              # The scope rule, as a string (5.6d)
│   ├── exclusion_zone_validation_3d.csv                   # 3D Ca validation of EXCLUSION_BUFFER
│   ├── SNAPSHOT.json                                      # Build provenance + entry counts
│   └── figures/                                           # Publication figures (PDF + PNG)
├── environment.yml
├── uv.lock
├── pyproject.toml
├── LICENSE
└── README.md
```

**Path convention:** Notebooks live in `notebooks/`. All file I/O uses relative paths `../outputs/` and `../external_data/`. The `scripts/` directory is added to `sys.path` via `sys.path.append(str(Path().resolve().parent))` (adds repo root), so imports are `from scripts.pdbe_conservation_data_retrieval import ...`. **Before writing new code against the pipeline or its outputs, see `assumptions.md` for the full column schema, ID/key-format conventions, API details, and known edge cases.**

## Pipeline Architecture

The pipeline runs as a 6-step process inside the main notebook:

| Step | Description | Output |
|------|-------------|--------|
| 1 | **PDB search & metadata retrieval:** PDBe Solr search for entries with ≥2 proteins + non-polymer ligands. | `pdb_data` (dict) |
| 2 | **Coarse complex filtering:** Remove entries with incomplete metadata, single-protein entries, waters/ions only; enforce shared-ligand MW ≥150 Da, protein MW ≥2000 Da, mutual PPI annotation. | `df_pdbs_filtered__sharedligand_mw_ppi` |
| 3 | **Entity and ligand mapping:** Extract protein and ligand entity dictionaries, weights, chain assignments, and UniProt mappings. | Same df, 3 columns added/reformatted |
| 4 | **Binding-site validation** *(the decisive check)* — PDBe Graph API confirms the same ligand instance bridges 2+ distinct protein entities. **One** pass, at `min_residues=1` (the broadest threshold). Stricter residue-contact datasets are re-derived in Step 6.1 without further API calls. | `df_final` |
| 5 | **Enrichment** — UniProt mapping, ligand MW/properties, prevalence, role labels (anchored vs. recruited protein), bound-molecule interaction profiles, compound annotation, PISA, and conservation. | `df_final` (columns added in-place); optional `df_final_with_pisa`, `df_final_with_conservation` |
| 6 | **Final filtering & subsets:** Molecular glues (200–700 Da), bivalent/PROTACs (700–1700 Da), molecular hooks (200–1700 Da, covalent protein–ligand bond), plus UPS-pathway-filtered variants. | `df_mglue`, `df_bivalent`, `df_mhook` + `*_ubipathway` |

### Step 5 sub-step map

| Sub-step | What it does |
|----------|--------------|
| 5.1 | Ligand PDB frequency |
| 5.2 | P1/P2 role assignment, `interaction_type` |
| 5.3 | UniProt name mapping |
| 5.4 | UPS pathway protein set (`ubi_uniprots` / `other_uniprots`) |
| 5.5 | Bound-molecule interaction retrieval (`bm_interaction_profile`) + covalent-bond assessment |
| 5.6 | Small molecule compound annotation (5 lookup tables) |
| 5.6b | Ligand chemical class annotation (ClassyFire + PDBe cofactors + `compound_type`) |
| 5.6c | Residue-numbering bridge — construct→UniProt maps; the only place canonical sequences are fetched. Needed by two analysis notebooks, so it lives here (`assumptions.md` §24) |
| 5.6d | Designed-chemistry scope per bridging CCD — the `ligand_class` ∪ `frequency_in_pdb` rule, applied once so the compound and dataset notebooks cannot disagree |
| 5.7 | PDBe PISA protein–protein interface (optional, separate file) |
| 5.8 | Evolutionary conservation — protein–ligand and optional protein–protein layers |

**Critical — Step 5.5 is a hard dependency of Step 6.1.** Its cell defines `covalent_bm_ids()` and `row_has_covalent_bond()` at notebook scope, and Step 6.1 calls them directly. Running Step 6.1 in a fresh kernel without first executing Step 5.5 raises `NameError: row_has_covalent_bond is not defined`. The same functions are also importable from `scripts/notebook_helpers.py` for testing and external use.

## Modality Definitions

| Subset | MW | Definition |
|--------|----|------------|
| `df_mglue` / `df_mglue_ubipathway` | 200–700 Da | Small-molecule glues with ≥2 residue contacts per protein, or single-residue contacts with strong π/H-bond interactions, or higher-order (4-body+) complexes. |
| `df_bivalent` / `df_protac_ubipathway` | 700–1700 Da | Bifunctional degraders; same contact criteria as glues. Broad set is `df_bivalent`; only the UPS-filtered variant is called `protac`. |
| `df_mhook` / `df_mhook_ubipathway` | 200–1700 Da | Covalent glues/hooks, defined by a covalent protein–ligand bond flag in `bm_interaction_profile`. |

**Naming trap:** the in-memory variable is `df_protac` and the threshold is `protac_range`, but the on-disk broad output is `df_bivalent.csv` / `df_bivalent.pkl`. Use `df_bivalent.pkl` when loading from `outputs/`; the UPS-filtered variant keeps the `protac` name (`df_protac_ubipathway.pkl`).

## Key Files

| Path | Role |
|------|------|
| `notebooks/PDB_induced_proximity_ternary_complexes.ipynb` | Main pipeline — canonical, executable analysis |
| `notebooks/dataset_analysis.ipynb` | Statistical summaries and visualizations of the output dataset |
| `notebooks/small_molecule_compound_analysis.ipynb` | Drug-development-oriented analysis of bridging compounds |
| `notebooks/binding_site_analysis.ipynb` | Structural/chemical characterization of binding sites |
| `notebooks/ubiquitination_analysis.ipynb` | Ubiquitination site accessibility and E3 context analysis |
| `notebooks/keyword_search_comparison.ipynb` | Validates pipeline against naive PDB keyword search |
| `scripts/pdbe_pisa_data_retrieval.py` | Fetches PISA interface data (compact dict-based schema; no per-residue ASA/BSA) |
| `scripts/pdbe_conservation_data_retrieval.py` | Fetches evolutionary conservation from PDBe (class `PDBConservationRetriever`, multi-threaded) |
| `scripts/plot_style.py` | Shared publication figure style (BMC/JCheminform palette, mm-based sizing, PDF/SVG output) |
| `external_data/` | Reference ubiquitination datasets (PhosphoSitePlus, mUbiSiDa, UbiNet 2.0) |
| `outputs/df_final_all.csv` | Primary output — curated ternary complex dataset |
| `outputs/SNAPSHOT.json` | Build provenance (dataset version, PDB release, validated entry counts) |

## External APIs Used

| API | Base URL | Step | Note |
| --- | --- | --- | --- |
| PDBe Solr | `https://www.ebi.ac.uk/pdbe/search/pdb/select` | 1 | GET with `fq` filter queries |
| PDBe Graph binding sites | `/api/v2/pdb/entry/binding_sites/{pdb_id}/{entity_id}` | 4 | Retry strategy via persistent `session` |
| PDBe bound molecule interactions | `/api/v2/pdb/bound_molecule_interactions/{pdb_id}/{bm_id}` | 5.5 | Same `session` as Step 4 |
| PDBe compound frequency | `/api/v2/pdb/compound/in_pdb/{ccd}` | 5.1 | Returns list of PDB IDs |
| PDBe compound — substructures | `/v2/pdb/compound/substructures/{ccd}` | 5.6 | Base path includes `pdb/` |
| PDBe compound — summary | `/v2/pdb/compound/summary/{ccd}` | 5.6 | Base path includes `pdb/` |
| PDBe compound — interactions | `/v2/compound/interaction/{ccd}` | 5.6 | Base path **does not** include `pdb/` |
| PDBe compound — similarity | `/v2/compound/similarity/{ccd}` | 5.6 | Base path **does not** include `pdb/` |
| PDBe cofactors | `/v2/pdb/compound/cofactors` | 5.6b | One unparameterised call, 27 CoFactor classes |
| PDBe PISA-lite | `/api/v2/pisa/interfaces/{pdb_id}/{assembly_id}` | 5.7 | Legacy `/api/pisa/interfaces/` deliberately not called |
| PDBe conservation | `/api/v2/pdb/sequence_conservation/{pdb_id}/{entity_id}` | 5.8 | Class `PDBConservationRetriever` |
| UniProt | `https://rest.uniprot.org/uniprotkb/accessions` | 5.3 | Chunks of 200 accessions |
| UniProt search | `https://rest.uniprot.org/uniprotkb/search` | 5.4 | Paginated via `Link` header, page size 500 |
| UniProt FASTA | `https://rest.uniprot.org/uniprotkb/{acc}.fasta` | 5.6c | One request per accession, cached to `uniprot_numbering_cache.pkl`; the **only** place canonical sequences are fetched |

**Concurrency:** Steps use `ThreadPoolExecutor` — Step 4 `max_workers=5`, 5.5 `=10`, 5.6 `=20`, 5.7 `=5`, 5.8 `=10` (with `delay=0.06` s enforced by semaphore + rate-lock). A global `requests.Session` with `Retry(total=7, backoff_factor=1)` is created in Step 4 and **reused** by Step 5.5 — new PDBe code should reuse it.

## Scripts Module

- **`scripts/pdbe_pisa_data_retrieval.py`** — Functions: `fetch_pisa_interfaces()`, `classify_mechanism()`, `make_session()`, `pisa_display()`, `inspect_pisa()`, and three role resolvers (`roles_from_p1_p2`, `roles_from_ubi_split`, `roles_from_ubi_with_p1p2_fallback`). Default is `roles_from_ubi_with_p1p2_fallback` which uses `ubi_uniprots`/`other_uniprots` first, falling back to residue-count heuristic.
- **`scripts/pdbe_conservation_data_retrieval.py`** — Class `PDBConservationRetriever`. Multi-threaded (`max_workers=10`, `delay=0.06`). Caches compact `{residue_position: score}` maps per `(pdb_id, entity_id)`; discards raw JSON. Does **not** call `logging.basicConfig()` (would flood Jupyter output).
- **`scripts/plot_style.py`** — Shared publication figure style (Journal of Cheminformatics / BMC). Exports: `apply_style()` (idempotent rcParams), `PROXI_COLORS`, `MODALITY_COLORS` (+ `_LIGHT`), `METHOD_COLORS`, `MECHANISM_COLORS` / `MECHANISM_ALPHA`, `cm()` (mm→ inches), `save_fig()`, `panel_label()`, `style_fig()`, `modality_key()`.
- **`scripts/uniprot_numbering.py`** — `NumberingBridge` (construct→UniProt residue-position maps by exact-block alignment, letter-validated, cached to `outputs/uniprot_numbering_cache.pkl`), plus `load_prebuilt()`, `numbering_audit()`, `summarise_audit()`, `mappability_report()`, `parse_residue_label()`. **The cache is built by pipeline Step 5.6c and nowhere else**; `ubiquitination_analysis.ipynb` §2b/§7/§14 and `binding_site_analysis.ipynb` §12 read it via `load_prebuilt()`. See `assumptions.md` §11m and §24.
- **`scripts/notebook_helpers.py`** — Pure-logic helpers extracted from notebook cells for testability and reuse. Exports constants (`mglue_range`, `protac_range`, `mhook_range`, `lig_freq_threshold_60`, `PI_ITYPES`, `HBOND_ITYPES`) and functions (`filter_by_residue_contacts`, `surviving_contacts`, `filter_by_ligand_frequency`, `row_has_ligand_in_weight_range`, `filter_by_weight`, `filter_by_uniprot_set`, `is_higher_order_row`, `filter_higher_order`, `row_has_strong_single_residue_interaction`, `covalent_bm_ids`, `row_has_covalent_bond`). Identical logic to the corresponding notebook cells but importable by `pytest`.

## Key Conventions

- **Analysis notebooks only read pipeline outputs, and never each other's.** Each must run on its own, from `outputs/` alone, in any order. So **any computation more than one analysis notebook needs belongs in the main pipeline** — Steps **5.6c** (numbering maps) and **5.6d** (designed-chemistry verdict) are there for that reason — and no analysis notebook reads a file another writes or shares a cache with another. A notebook may do its own local work and fetch data only it uses. See `assumptions.md` §24.
- **Every residue position the pipeline produces is an entity-sequence position (`label_seq_id`), never a UniProt position.** `residues_involvement` (`"99E"`), `residueCounts`, `pisa_data["ip_residues_by_entity"]`, the conservation `index` and the per-site `sequence` column all share that frame, so pipeline-internal analyses need no conversion. UniProt / PhosphoSitePlus / mUbiSiDa positions are UniProt-canonical — comparing them numerically is a frame error. Convert with `scripts/uniprot_numbering.py`; measured agreement on the deposition build is 100% against the construct and 6–12% against the canonical. A third frame, `author_residue_number`, appears in `bm_interaction_profile["by_entity_residues"]` and in mmCIF coordinates. See `assumptions.md` §11m.
- **Entity IDs are strings everywhere** — no `int()` casting anywhere. `interacting_protein_entities_all` contains strings; dict keys for entity-ID-indexed objects are all strings.
- **Two composite key formats coexist:** `"5 - bm1"` (space-dash-space) in `residueCounts` / `residues_involvement` / all protein–ligand conservation columns; `"5-bm1"` (no spaces) in `anchored_proteins_P1` / `recruited_proteins_P2`.
- **`boundMoleculeId` is unique only within one PDB entry** — `bm1` in `8vl9` is unrelated to `bm1` in `9efv`.
- **`interaction_type` means two unrelated things:** a per-bm *topology* dict (`ternary_3body` / `higher_order_Nbody`) on `df_final_all`, and an *atomic contact type* (hbond, hydrophobic, vdw, ...) in `df_compound_interactions` / `bm_interaction_profile`.
- **`pisa_data` is a nested dict, not flat columns** — use `row["pisa_data"]["ip_area"]`. The flat `pisa_ip_*` names only exist after `binding_site_analysis.ipynb`'s load-time expansion. PISA columns require a separate load + merge on `pdb_id`.
- **`pisa_ip_n_covalent` is not a hook indicator** — it counts protein–protein crosslinks, not the protein–ligand bond. Use `row_has_covalent_bond()` for hooks.
- **Paths are relative from `notebooks/`:** `../outputs/`, `../external_data/`. Figures go to `../outputs/figures/`, never `notebooks/figures/`.
- **CSV loses dict columns** — use `.pkl` / `pd.read_pickle()`, or `ast.literal_eval()` / `json.loads()` to recover structure.

## Testing

A minimal unit test suite using `pytest` ensures core logic correctness without network calls. Tests live in the `tests/` directory and focus on pure functions and extracted notebook helpers.

**Configuration:** `pyproject.toml` contains `[tool.pytest.ini_options]` with `pythonpath = ["."]` and `testpaths = ["tests"]`. Dependencies include `pytest` and `pytest-mock` for optional mocking.

**Running tests:**
```bash
uv run pytest tests/ -v
```

**Test files:**
- `tests/test_pisa_logic.py` — Pure helpers in `scripts/pdbe_pisa_data_retrieval.py` (no network calls)
- `tests/test_conservation.py` — Parsing methods in `PDBConservationRetriever` (pure parsing)
- `tests/test_plot_style.py` — Utility functions (`cm`, `modality_key`, `_lighten`)
- `tests/test_notebook_helpers.py` — Extracted notebook helpers (`filter_by_weight`, `row_has_covalent_bond`, etc.)
- `tests/conftest.py` — Shared fixtures (sample rows, mock data, weight ranges)

**Scope:** Tests target business logic in isolation:
- Notebook-scoped functions were extracted to `scripts/notebook_helpers.py` for testability
- The suite is 142 tests and runs in a few seconds with zero network calls (`uv run pytest tests/ -q` prints the authoritative count)
- Coverage focuses on edge cases, boundary conditions (200/700/1700 Da), and structural correctness
- An optional integration test (`test_integration.py`) may be added later to validate notebook execution with mocked APIs

## Output Files

All paths relative to repo root, under `outputs/`. See `assumptions.md` §12 for the complete inventory including lookup tables (`compound_*.pkl`) and intermediate files.

| File | Content |
| --- | --- |
| `df_final_all.csv` / `.pkl` | Master validated dataset (all Step 5 annotations) |
| `df_min2rescontact.csv` / `.pkl` | Min-2-residue subset (name templated on `MIN_RESIDUE_CONTACTS`) |
| `df_1rescontact.csv` | 1-residue-contact subset |
| `df_mglue.csv` / `.pkl` | Molecular glues (broad, 200–700 Da) |
| `df_mglue_ubipathway.csv` / `.pkl` | Molecular glue degraders |
| `df_bivalent.csv` / `.pkl` | Bivalent molecules (broad, 700–1700 Da) |
| `df_protac_ubipathway.csv` / `.pkl` | PROTACs (bivalent + UPS filter) |
| `df_mhook.csv` / `.pkl` | Molecular hooks (covalent-bond defined) |
| `df_mhook_ubipathway.csv` / `.pkl` | Hooks + UPS filter |
| `compound_*.csv` / `.pkl` | 5 compound lookup tables (fragments, scaffolds, summary, interactions, similar) |
| `compound_ligand_class.csv` / `.pkl` | CCD → chemical class |
| `df_final_with_pisa.csv` / `.pkl` | `df_final` + 5 PISA columns |
| `df_final_with_conservation.csv` / `.pkl` | `df_final` + up to 10 conservation columns |
| `ubi_uniprot_dict.json` / `.pkl` | UPS accession → protein name / set |
| `accessible_ubi_sites.csv` | Per-target accessible ubiquitination sites |
| `SNAPSHOT.json` | Build provenance — the authoritative entry counts for a build |
| `uniprot_numbering_cache.pkl` | UniProt sequences + construct→UniProt position maps (Step 5.6c; read-only downstream) |
| `uniprot_numbering_audit.csv` | Per-site numbering validation panel (Step 5.6c) |
| `compound_designed_chemistry.csv` / `.pkl` | Per-CCD designed-chemistry verdict + which criterion fired (Step 5.6d) |
| `compound_designed_chemistry_rule.json` | The scope rule as a quotable string, plus thresholds |
| `exclusion_zone_validation_3d.csv` | 3D Cα distances validating `EXCLUSION_BUFFER` |
| `keyword_search_pdbe_*.csv` / `.pkl` | Keyword-benchmark summary, false negatives, cached hits |
| `figures/` | Publication figures (PDF + PNG) |

## Common Gotchas

1. **Step 6.1 depends on Step 5.5** — `row_has_covalent_bond` and `covalent_bm_ids` are defined in the Step 5.5 cell at notebook scope. A fresh-kernel partial re-run raises `NameError`. The same functions are importable from `scripts/notebook_helpers.py` (extracted identically for testing).
2. **`df_final_minres` is a pruned frame, not a plain row-subset of `df_final`** — `filter_by_residue_contacts()` also rewrites the bound-molecule- and entity-keyed dict columns, so the same `pdb_id` can have fewer proteins, fewer bound molecules and a different `interaction_type` in the two frames. Never join per-entity or per-`boundMoleculeId` values across them. `df_below_minres` is returned unmodified.
3. **All Step 5 annotations are applied to `df_final` (min-1-residue)**, then pruned into `df_final_minres` by Step 6.1. Only ONE Step 4 API pass is run; the old `df_raw_min2res` frame no longer exists.
4. **`frequency_in_pdb` maps CCD codes**, not entity IDs. It is built from confirmed `valid_shared_ligands`.
5. **`valid_shared_ligands` (confirmed) ≠ `valid_shared_ligands_first_filter` (Step 2 candidates)** — only the former should be used for filtering and annotation.
6. **`ubi_uniprots` values are plain strings** (not lists). `protein_entity_to_uniprot_primary_valid_int_only` already unwrapped lists.
7. **`interaction_type` has two meanings** depending on which table you're in (see §Key Conventions). Check which frame before trusting a hit.
8. **`pisa_data` is a nested dict** — `row["pisa_data"].get("ip_area")`, never `row["pisa_ip_area"]`.
9. **The broad PROTAC/bivalent set** has two names: in-memory `df_protac` / `protac_range` vs. on-disk `df_bivalent.pkl`. See §Modality Definitions.
10. **Entity IDs are strings, always** — never `int()` cast.
11. **Residue positions are entity-sequence, not UniProt** — see §Key Conventions and `assumptions.md` §11m. Any comparison with UniProt/PSP/mUbiSiDa annotation must go through `scripts/uniprot_numbering.py`, via `load_prebuilt()` on the cache pipeline Step 5.6c built. Do not construct a fetching `NumberingBridge` in an analysis notebook.
12. **`NaN or 0` evaluates to `NaN`** — NaN is truthy, so `int(row.get("COL", 0) or 0)` raises for every missing value, and inside a bare `except ... : continue` it silently drops rows. This cost the PhosphoSitePlus parser 99.7% of its input until it was fixed. Use `pd.to_numeric(..., errors="coerce")`.
13. **`ubi_uniprots` membership is not "is degradation machinery"** — the UPS set is keyword-derived and includes ubiquitinated substrates (KRAS appears as an "E3"). See `assumptions.md` §11n.
14. **`ligand_class` alone is a weak filter** — ClassyFire has no record for ~59% of entries' bridging ligands, so a `ligand_class`-only "designed chemistry" scope removes under 10% of compounds and leaves adenosine, carotenoid and porphyrin chemistry inside it. The scope rule is the **union** of `ligand_class` and `frequency_in_pdb > 60`, applied **once, in pipeline Step 5.6d**: read `outputs/compound_designed_chemistry.pkl` — `is_designed_chemistry()` in dataset_analysis, `ccds_scope` in the compound notebook — instead of reimplementing it. See `assumptions.md` §19b and §24.
15. **`keyword_search_comparison.ipynb` fails by stalling, not by raising** — its Section 3 baseline Solr query twice left the notebook saved mid-run with later sections unexecuted. The queries are paginated now (`start`/`rows`, 5,000 per page), but still check `execution_count` continuity after a run, and delete `outputs/keyword_search_pdbe_hits.pkl` before a release run. See `assumptions.md` §22.
16. **Never key a persisted dict on `hash(str)`** — Python salts string hashing per process, so keys written in one kernel are unreachable in the next and the cache looks empty with no error at all. The numbering cache did exactly this; it now uses a SHA-1 content digest. See `assumptions.md` §23f.
17. **`ptms[].position` from the EBI proteomics-PTM endpoint is peptide-relative** — add `feature["begin"] - 1` for the protein position. Reading it raw yields positions of 1–30 for proteins of any length. See `assumptions.md` §7j.

## Notebook Presentation Convention

Analysis notebooks are written to read as *narrative + charts*. Every code cell longer than 20 lines has `metadata.jupyter.source_hidden = true` (+ `metadata.collapsed = true`). Because code is hidden, **every output must be self-documenting** via a descriptive figure `title` and/or a preceding markdown caption — never rely on in-code comments. A fully code-free copy can be exported with `jupyter nbconvert --to html --no-input <notebook>.ipynb`.

## Reference Documentation

`assumptions.md` is the canonical technical reference for this repository. It covers the full column schema (§6), ID/key-format conventions (§5), API inventory (§7), concurrency patterns (§9), filtering thresholds (§10), all known edge cases and design decisions (§11 — including residue numbering in §11m and the UPS-set caveat in §11n), the complete output file inventory (§12), downstream notebook contracts (§15), comprehensive gotchas (§16), build provenance (§21), the release run order (§22), the deposition-build verification — issues found, fixes applied, and which figures change on a re-run (§23) — and the notebook-independence rule that governs where a computation may live (§24). **Read it before writing any new code touching the pipeline or its outputs.**

## Running Notebooks

**Interactively:** Open `notebooks/PDB_induced_proximity_ternary_complexes.ipynb` in JupyterLab and execute cells in order.

**Programmatically (Papermill):**
```bash
papermill notebooks/PDB_induced_proximity_ternary_complexes.ipynb \
  outputs/PDB_induced_proximity_ternary_complexes.executed.ipynb

# Convert to HTML for sharing
jupyter nbconvert --to html outputs/PDB_induced_proximity_ternary_complexes.executed.ipynb
```

**Validation spot-check entries:** `8vl9` (canonical glue degrader), `9efv` / `9sv3` (higher-order 4-body), `5l6j` / `bm12` (covalent hook), `8bu9` / `8bum` (strong single-residue rescue via ARG928).
