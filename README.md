# PDB_Induced_Proximity_Complexes

## Overview

This repository focuses on building a structural database of induced proximity ternary complexes from the Protein Data Bank (PDB). Here's what the project aims to accomplish:

### Core Purpose

- The project systematically searches and filters PDB structures to identify valid **ternary complexes**: three-body protein interactions where two proteins are brought into proximity by a small molecule ligand (induced proximity)
- This is common in therapeutic approaches like **PROTACs** (Proteolysis Targeting Chimeras) and **Molecular Glues** (MGs)
- This workflow systematically identifies and characterises such complexes from PDB entries, enabling structural insights into ligand-mediated protein interactions relevant to drug discovery.

## Repository Structure

### Notebook independence (design rule)

**Every analysis notebook runs on its own, from `outputs/` alone, in any order.** A user who wants
only the compound analysis runs the pipeline and that one notebook — nothing else. No analysis
notebook reads a file another one writes, and none shares a cache with another: the analysis
notebooks analyse, and anything more than one of them needs is computed in the main pipeline and
written to `outputs/`.

Two computations live in the pipeline for that reason:

| Shared computation | Pipeline step | Output read by the notebooks |
|---|---|---|
| Construct → UniProt residue-numbering maps (needs UniProt) | **5.6c** | `uniprot_numbering_cache.pkl`, `uniprot_numbering_audit.csv` |
| The designed-chemistry verdict per bridging CCD | **5.6d** | `compound_designed_chemistry.pkl` / `.csv` / `_rule.json` |

### Notebooks (Analysis & Exploration)

| Notebook | Description |
|----------|-------------|
| `PDB_induced_proximity_ternary_complexes.ipynb` | **Main pipeline.** Constructs the canonical database: PDB search, filtering, interface validation, biological annotation, and small molecule compound annotation. Produces `df_final_all` and all companion lookup tables. |
| `dataset_analysis.ipynb` | **Dataset overview.** Statistical and visual summary of the validated ternary complex database: structural distributions, temporal growth, E3 ligase and target landscapes, residue contact asymmetry, protein–ligand network diagrams, and E3–target co-occurrence matrix. |
| `small_molecule_compound_analysis.ipynb` | **Small molecule analysis.** Drug development-oriented analysis of bridging compounds: physicochemical properties and drug-likeness, Murcko scaffold diversity, named fragment decomposition, cross-PDB binding interaction fingerprints, structural similarity and SAR landscape, and database connectivity. Consumes the companion lookup tables produced by the main pipeline. |
| `binding_site_analysis.ipynb` | **Binding site characterisation.** In-depth analysis of binding site geometry and chemistry within ternary complexes: key residues, interaction types, and structural determinants of complex stability. |
| `ubiquitination_analysis.ipynb` | **Ubiquitination site analysis.** Classification of known ubiquitination sites on recruited targets as accessible or excluded in the ternary complex context; E3-stratified grouping; evidence quality and cross-database confidence across PhosphoSitePlus, mUbiSiDa, and UniProt. Includes the residue-numbering validation panel (§2b) — recomputed for this notebook's sites from the pipeline's prebuilt maps (Step 5.6c), which the accessibility classification depends on — and a 3D Cα validation of the exclusion buffer (§14). |
| `keyword_search_comparison.ipynb` | **Recall benchmark.** Compares the induced-proximity-derived collection against a naive PDBe keyword search ("glue", "protac", "degrad"), scored against the targeted-degradation reference set (the union of the UPS-filtered subsets) rather than the whole database. Reports recall, agreement with the pipeline, and the keyword-only records needing manual adjudication. |

### Scripts (Data Retrieval)

| Script | Description |
|--------|-------------|
| `pdbe_pisa_data_retrieval.py` | Fetches protein-protein interface data from PDBe PISA-lite, including the per-entity interface residues (consumed by the conservation step). Pure parsing/classification helpers are covered by `tests/test_pisa_logic.py`. |
| `pdbe_conservation_data_retrieval.py` | Retrieves evolutionary conservation scores from PDBe for both protein–ligand and (optionally) protein–protein binding-site residues. Pure parsing methods are covered by `tests/test_conservation.py`. |
| `notebook_helpers.py` | Pure-logic filtering and validation helpers extracted from notebook cells (same behaviour as the notebook definitions) so they can be unit-tested. Covered by `tests/test_notebook_helpers.py`. |
| `uniprot_numbering.py` | Builds and validates construct (`label_seq_id`) → UniProt canonical residue-position maps, so structure-derived positions can be compared with UniProt/PhosphoSitePlus/mUbiSiDa annotation. **Built by the main pipeline (Step 5.6c)**, which is the only place that fetches canonical sequences; `ubiquitination_analysis.ipynb` and `binding_site_analysis.ipynb` open the result read-only with `load_prebuilt()`. See `assumptions.md` §11m. |
| `plot_style.py` | Shared publication figure style (Journal of Cheminformatics / BMC): colour-blind-safe palette, fixed per-modality colours, mm-based sizing, and vector (PDF/SVG) output with editable fonts. Imported at the top of each analysis notebook; used by the figure-generation cells. Covered by `tests/test_plot_style.py`. |

```
/ (repo root)
├─ notebooks/
│  ├─ PDB_induced_proximity_ternary_complexes.ipynb
│  ├─ dataset_analysis.ipynb
│  ├─ small_molecule_compound_analysis.ipynb
│  ├─ binding_site_analysis.ipynb
│  ├─ ubiquitination_analysis.ipynb
│  └─ keyword_search_comparison.ipynb
├─ scripts/
│  ├─ pdbe_conservation_data_retrieval.py
│  ├─ pdbe_pisa_data_retrieval.py
│  ├─ notebook_helpers.py                  # Pure-logic helpers extracted from notebook cells
│  ├─ uniprot_numbering.py                 # Entity-sequence ⇄ UniProt residue numbering
│  └─ plot_style.py                         # Shared publication figure style
├─ tests/
│  ├─ test_pisa_logic.py                   # PISA pure-logic helpers
│  ├─ test_conservation.py                 # Conservation parser methods
│  ├─ test_plot_style.py                   # Plot style utilities
│  ├─ test_notebook_helpers.py             # Extracted notebook filtering logic
│  └─ conftest.py                          # Shared fixtures
├─ external_data/
│  ├─ mUbiSiDa_data_2013_10_22.xlsx        # Ubiquitination data (mUbiSiDa)
│  ├─ PSP_Ubiquitination_site_dataset.tsv  # Ubiquitination data (PhosphoSitePlus)
│  └─ ubiquitination_sites.csv             # Ubiquitination data (UbiNet 2.0)
├─ outputs/
│  ├─ df_final_all.csv / .pkl              # Master validated ternary complex dataset
│  ├─ df_mglue*.pkl / df_bivalent/protac*.pkl / df_mhook*.pkl   # Modality subsets
│  ├─ compound_fragments.csv / .pkl        # Fragment name → SMILES, InChI, InChIKey
│  ├─ compound_scaffolds.csv / .pkl        # CCD code → Murcko scaffold descriptors
│  ├─ compound_summary.csv / .pkl          # CCD code → identity, ~25 physchem props, cross-links
│  ├─ compound_interactions.csv / .pkl     # Long-format: CCD × interaction type × atom × residue × count
│  ├─ compound_similar_compounds.csv / .pkl  # Stereoisomers, same-scaffold, and similar CCD compounds
│  ├─ compound_ligand_class.csv / .pkl     # CCD code → chemical class (ClassyFire + PDBe cofactors)
│  ├─ accessible_ubi_sites.csv             # Accessible ubiquitination sites per recruited target
│  ├─ SNAPSHOT.json                        # Build provenance: version, PDB release, entry counts
│  ├─ uniprot_numbering_cache.pkl          # Construct → UniProt residue-position maps (Step 5.6c)
│  ├─ uniprot_numbering_audit.csv          # Per-site numbering validation panel (Step 5.6c)
│  ├─ compound_designed_chemistry.csv/pkl  # Per-CCD designed-chemistry verdict (Step 5.6d)
│  ├─ compound_designed_chemistry_rule.json # The scope rule, as a quotable string
│  ├─ exclusion_zone_validation_3d.csv     # 3D Ca validation of the exclusion buffer
│  ├─ figures/                             # Publication figures (PDF + PNG), written by the figure cells
│  └─ ...                                  # Conservation, PISA, and other intermediate outputs
├─ environment.yml
├─ uv.lock
├─ assumptions.md                          # Technical reference: schema, naming conventions, gotchas
├─ LICENSE
└─ README.md
```

> **Note:** notebooks in `notebooks/` are the canonical, executable analyses. Use `outputs/` as the default I/O location (or adapt paths within the notebooks). Before writing new code against the pipeline or its outputs, see [`assumptions.md`](./assumptions.md) for the full column schema, ID/key-format conventions, API details, and known edge cases.

> **Publication figures:** each analysis notebook ends with a self-contained figure-generation cell that writes a vector PDF plus a PNG preview to `../outputs/figures/`, using the shared style in `scripts/plot_style.py`. Import `plot_style` and call `apply_style()` at the top of the notebook first. The cells derive all numbers from frames the notebook already builds, so run each notebook top-to-bottom from a clean kernel before regenerating figures. See `assumptions.md` §18.

## Quick Start: Run Locally

1. **Clone the repository:**
   ```bash
   git clone https://github.com/melschneider/PDB_Induced_Proximity_Complexes.git
   cd PDB_Induced_Proximity_Complexes
   ```

2. **Set up the environment:**

   A) using `uv`:
   ```bash
   uv sync
   uv run jupyter lab
   ```

   B) using Conda:
   ```bash
   conda env create -f environment.yml
   conda activate induced-proximity-db
   jupyter lab
   ```

3. **Run the main pipeline notebook** to build the database and all output files:
   ```
   notebooks/PDB_induced_proximity_ternary_complexes.ipynb
   ```
   Output files are written to `outputs/`.

4. **Explore the data** with the analysis notebooks (all load from `outputs/`):
   - `dataset_analysis.ipynb`: population-level statistics and visualisations
   - `small_molecule_compound_analysis.ipynb`: compound-centric, drug-development analysis
   - `binding_site_analysis.ipynb`: structural binding-site characterisation
   - `ubiquitination_analysis.ipynb`: ubiquitination site accessibility and E3 context analysis
   - `keyword_search_comparison.ipynb`: keyword-search recall benchmark

   **The analysis notebooks have no order between them** — each reads `outputs/` and nothing
   else, so run one, some, or all, in whatever order suits you (see **Notebook independence**
   above). Two caveats, neither of which is a dependency between notebooks:
   - The pipeline must have been run, including **Step 5.6c** (numbering maps, needed by
     `ubiquitination_analysis` and `binding_site_analysis`) and **Step 5.6d** (designed-chemistry
     scope, needed by `small_molecule_compound_analysis` and `dataset_analysis`). A notebook whose
     input is missing stops with an error naming the step rather than recomputing it.
   - `keyword_search_comparison.ipynb` needs `outputs/keyword_search_pdbe_hits.pkl` deleted before
     a release run, or it mixes a fresh hit count with cached downstream figures — its own cache,
     not another notebook's.

   The release run order and its known failure mode are in `assumptions.md` §22; the build's
   authoritative entry counts are in `outputs/SNAPSHOT.json` (§21).

**Optional:** Run notebooks programmatically:
```bash
papermill notebooks/PDB_induced_proximity_ternary_complexes.ipynb \
  outputs/PDB_induced_proximity_ternary_complexes.executed.ipynb

jupyter nbconvert --to html outputs/PDB_induced_proximity_ternary_complexes.executed.ipynb
```

**Troubleshooting: the kernel connection drops during Step 5.7 / 5.8**  

These are the longest-running cells in the notebook, and an idle JupyterLab websocket can time out before they finish — the error looks like a crash but the kernel is usually still computing. Launching with a keepalive avoids it:
```bash
jupyter lab --ServerApp.tornado_settings="{'websocket_ping_interval': 30}"
```
Confirmed on WSL2; the kernel itself was never the problem.


## Testing

The project ships a small, focused unit test suite (`pytest`) that targets the
pure logic behind the pipeline — not high coverage for its own sake. It has
three layers:

1. **Layer 1 — `scripts/` pure logic** (no mocks needed): tests for the PISA
   interface parsing/classification helpers, the conservation parser methods,
   and the plot style utilities (`tests/test_pisa_logic.py`,
   `tests/test_conservation.py`, `tests/test_plot_style.py`).
2. **Layer 2 — notebook-scoped helpers** (`tests/test_notebook_helpers.py`):
   the filtering and validation logic that lives inside notebook cells
   (`filter_by_residue_contacts`, `filter_by_weight`, `row_has_covalent_bond`,
   `filter_higher_order`, `row_has_strong_single_residue_interaction`, etc.) has
   been extracted into the importable `scripts/notebook_helpers.py` with
   identical behaviour. `filter_by_residue_contacts` carries the heaviest test
   weight: its results are checked against an independent implementation of the
   PDBe bridging rule over randomised contact topologies, and a structural
   invariant asserts that no pruned row still references a protein entity or
   bound molecule that was filtered out.
3. **Layer 3 — integration smoke test** (optional): a single test that executes
   the main notebook end-to-end with mocked network responses; currently
   omitted to keep the suite minimal, and can be added later if needed.

No tests make network calls. Network-dependent functions (PDBe/UniProt
fetchers) are intentionally not mocked in the unit suite — they are covered by
running the pipeline notebooks themselves.

**Run the tests:**
```bash
uv run pytest tests/ -v --tb=short
```

The suite currently contains **142 tests** and runs in a few seconds. `uv run pytest tests/ -q`
prints the authoritative count; `assumptions.md` §20 describes what each layer covers.

## Dependencies

All dependencies are specified in `environment.yml`. Key libraries:

| Library | Use |
|---------|-----|
| `pandas` | Data manipulation and lookup table joins |
| `requests` | PDB and PDBe API queries |
| `jupyter` | Interactive notebooks |
| `matplotlib`, `seaborn`, `plotly` | Visualisation |
| `biopython` | Protein feature calculation |
| `networkx` | Protein–ligand network diagrams |

## License

MIT License

---

## Notebook: `PDB_induced_proximity_ternary_complexes`

### Overview

The `PDB_induced_proximity_ternary_complexes` notebook is the primary execution script for constructing and annotating the induced proximity ternary complex database from PDB structural data.

### Pipeline Steps

| Step | Description |
|------|-------------|
| 1 | **PDB search & metadata retrieval:** Advanced PDB API queries to identify candidate ternary complex structures. |
| 2 | **Coarse complex filtering:** First round of inexpensive, metadata-only filtering to narrow down candidate ternary complex structures. |
| 3 | **Entity and ligand mapping:** Extract protein and ligand entity dictionaries, weights, chain assignments, and UniProt mappings. |
| 4 | **Interface validation:** Confirm that bridging ligands genuinely contact ≥ 2 distinct interacting protein entities using PDBe bound-molecule data. A single API pass at `min_residues=1`; stricter residue-contact thresholds are applied later, in Step 6.1, without re-querying. |
| 5 | **Biological annotation:** UniProt-based UPS (ubiquitination pathway) classification; P1/P2 role assignment; E3 ligase / target identification. |
| 5.1–5.4 | **Enrichment annotation:** Frequency in PDB, compound role assignment, UniProt name lookup, UPS accession classification. |
| 5.5 | **Bound-molecule interaction retrieval.** Queries the PDBe bound-molecule-interactions endpoint for every bridging ligand instance, storing per-entity interaction type counts (H-bonds, hydrophobics, π-contacts, van der Waals, ionic, covalent) and per-residue detail in `bm_interaction_profile`. Covalent protein–ligand bonds — the defining feature of molecular hooks — are detected here. |
| 5.6 | **Small molecule compound annotation.** Four PDBe compound endpoints queried in parallel for every unique bridging CCD code, producing five companion lookup tables (`compound_fragments`, `compound_scaffolds`, `compound_summary`, `compound_interactions`, `compound_similar_compounds`) and one new `df_final` column. |
| 5.6b | **Ligand chemical class annotation.** ClassyFire structural taxonomy (by InChIKey, already present in `compound_summary`) plus PDBe's curated cofactor list (single unparameterised API call, 27 CoFactor-database classes) plus `compound_type`, producing `compound_ligand_class`: an orthogonal, chemistry-based annotation (cofactor / lipid / saccharide / other) alongside the `frequency_in_pdb` popularity heuristic used for modality assignment. Annotates, does not filter — a lipid or cofactor label is not a "not a real ligand" verdict. |
| 5.6c | **Residue-numbering bridge.** Fetches one canonical sequence per UniProt accession in the dataset and aligns every crystallised construct against it, producing the construct (`label_seq_id`) → UniProt position maps that any comparison with UniProt / PhosphoSitePlus / mUbiSiDa annotation requires, plus the per-site validation panel that justifies them. Lives here, not in a notebook, because two analysis notebooks need it and this is the only networked part of the numbering work — see **Notebook independence**. Writes `uniprot_numbering_cache.pkl` and `uniprot_numbering_audit.csv`; both consumers open the cache read-only. |
| 5.6d | **Designed-chemistry scope.** Applies, once, the rule that decides whether a bridging CCD counts as designed induced-proximity chemistry: the **union** of "not a cofactor/lipid/saccharide by `ligand_class`" (Step 5.6b) and "`frequency_in_pdb` ≤ 60". Both `small_molecule_compound_analysis` and `dataset_analysis` read the verdict, so neither reimplements the rule and the two cannot disagree. Writes `compound_designed_chemistry.csv/pkl` with the reason per compound, and `compound_designed_chemistry_rule.json` with the rule as a quotable string. |
| 5.7 | **PISA protein–protein interface retrieval.** Fetches polymer–polymer interface data from the PISA-lite API. Interfaces are classified using UPS-membership annotation (`ubi_uniprots`/`other_uniprots`) as the primary role resolver, correctly handling multi-subunit E3s and 4-body complexes. Stores all numeric metrics in a compact `pisa_data` dict column plus four scalar discriminators: `pisa_fetch_status`, `pisa_has_pp_contact`, `pisa_interface_significant`, `pisa_mechanism_call`. Also records the protein–protein interface residues per entity (`pisa_data["ip_residues_by_entity"]`) for use by Step 5.8. |
| 5.8 | **Evolutionary conservation:** Per-residue conservation scores via PDBe at two binding surfaces: the protein–ligand binding-site residues, and — when Step 5.7 has been run — the protein–protein interface residues (a second conservation layer scored from the same cached per-entity data, at no extra API cost). |
| 6 | **Dataset subsetting.** Splits the dataset at a configurable residue-contact threshold (`MIN_RESIDUE_CONTACTS`, default 2) via `filter_by_residue_contacts()`, which prunes each row's contents as well as filtering rows. Molecular hooks defined by the covalent protein–ligand bond flag (from Step 5.5). Below-threshold entries are rescued into glues/PROTACs when they carry strong π-interactions or ≥ 2 H-bonds, or are higher-order (4-body+) complexes. Produces `df_mglue`, `df_bivalent`, `df_mhook` and UPS-filtered subsets (`df_mglue_ubipathway`, `df_protac_ubipathway`, `df_mhook_ubipathway`). |


### Step 5.6: Small Molecule Compound Annotation (detail)

Four PDBe endpoints are queried in a single parallel fetch (4 × N simultaneous requests for N unique CCD codes):

| Endpoint | Data retrieved |
|----------|----------------|
| `/v2/pdb/compound/substructures/{ccd}` | Murcko scaffold and named fragment ring systems / functional groups (name, SMILES, InChI, InChIKey) |
| `/v2/pdb/compound/summary/{ccd}` | Compound identity, formula, MW, canonical SMILES/InChI, ~25 pre-computed physicochemical properties (cLogP, TPSA, HBD/HBA, Lipinski parameters, Fsp³, ring counts, stereocentres), and cross-links to ChEBI, PubChem, BindingDB, ZINC, SureChEMBL |
| `/v2/compound/interaction/{ccd}` | Per-atom binding interaction fingerprint aggregated across all PDB entries containing the compound: interaction type × atom × residue type × occurrence count |
| `/v2/compound/similarity/{ccd}` | Stereoisomers, same-Murcko-scaffold compounds, and structurally similar CCD compounds with similarity scores |

**Output: five companion lookup tables** written to `outputs/`:

| File | Key | Content |
|------|-----|---------|
| `compound_fragments.csv/pkl` | `fragment_name` | SMILES, InChI, InChIKey for each unique named fragment across all bridging compounds |
| `compound_scaffolds.csv/pkl` | `ccd_code` | Murcko scaffold name, SMILES, InChI, InChIKey per CCD code |
| `compound_summary.csv/pkl` | `ccd_code` | Identity fields + ~25 `physchem_*` columns + JSON cross-links |
| `compound_interactions.csv/pkl` | long format | `ccd_code`, `interaction_type`, `atom`, `residue`, `count` |
| `compound_similar_compounds.csv/pkl` | long format | `source_ccd`, `relation`, `chem_comp_id`, `name`, `similarity_score` |

**One new column in `df_final_all`:** `compound_fragment_names`: sorted list of fragment names for the bridging compound; join key into `compound_fragments`.

### Step 5.6b: Ligand Chemical Class Annotation (detail)

Answers a question `frequency_in_pdb` cannot: *is this bridging ligand a designed molecule, or a
structural lipid/cofactor?* A common ligand and a rare one are separated by popularity; a
cofactor and a genuine natural glue (e.g. cardiolipin bridging respiratory-supercomplex subunits)
are not — both can be common. Three sources, combined into one lookup table, keyed by `ccd_code`:

| Source | Method | Coverage note |
|--------|--------|---------------|
| ClassyFire | Queried by InChIKey (from `compound_summary`) for structural taxonomy (kingdom/superclass/class/subclass); lipid rule follows the BioDolphin convention (superclass "Lipids and lipid-like molecules", or "Phenylpropanoids and polyketides" with lipid/prenol/terpene terms) | Rate-limited to ~10 GET/s; a 404 means "not yet classified", not a fetch failure |
| PDBe cofactors | `GET /v2/pdb/compound/cofactors` — **no parameters, one call** for the whole 27-class CoFactor-database mapping | Enzyme-cofactor scoped (may miss ATP/GTP); named biological classes (Heme, FAD, NAD, Coenzyme A, ...) rather than structural ones |
| `compound_type` | Already fetched in Step 5.6 (wwPDB `_chem_comp.type`) | Catches saccharides (e.g. NAG) neither of the above covers |

**Output:** `compound_ligand_class.csv/pkl`, one row per CCD, with a convenience `ligand_class`
label (`cofactor` > `lipid` > `saccharide` > `other (classified)` > `unclassified`, in priority
order) plus the underlying booleans and raw ClassyFire/cofactor-class fields. This is an
**annotation, not a filter** — see `assumptions.md` §19 for why, and the diagnostic
(`dataset_analysis.ipynb`) that motivated building it.

### Step 6.1: Residue-Contact Filtering (detail)

The residue-contact split in Step 6.1 is performed by `filter_by_residue_contacts()`, a
**content-level** filter rather than a row mask:

```python
MIN_RESIDUE_CONTACTS = 2   # top of the Step 6.1 cell; 3, 4, ... for stricter datasets

df_final_minres, df_below_minres = filter_by_residue_contacts(df_final, MIN_RESIDUE_CONTACTS)
```

Every protein still represented in a `df_final_minres` row contacts the bridging ligand with
at least `MIN_RESIDUE_CONTACTS` residues. Proteins and bound molecules below the threshold are
removed from the row's contents as well — from `residueCounts`, `residues_involvement`, the
P1/P2 dicts, `bm_interaction_profile`, the conservation and PISA per-entity maps and the
entity/ligand lookup tables — and `interaction_type` is recomputed, since dropping a
sub-threshold protein can turn a 4-body complex back into a classic 3-body one. Immutable
provenance columns (`boundMoleculeIds_all`, `valid_shared_ligands_first_filter` and the other
`*_all` columns) are left untouched.

**No API calls are made at any threshold.** Step 4 queries PDBe once, at `min_residues=1` —
the broadest setting and a strict superset of every stricter one — and `residueCounts` already
records the residue count of each (protein entity, bound molecule) pair, so a higher threshold
is a re-count of that column.

Set `MIN_RESIDUE_CONTACTS = 3` and the same cell produces the equivalent 3-residue dataset,
written to `df_min3rescontact.csv`/`.pkl`. At the default value of 2 the output file names are
the canonical ones the analysis notebooks load. Pass `require_all_entities=True` for the
stricter reading in which *any* sub-threshold contact discards the whole bound molecule,
rather than only removing that protein from the row. See `assumptions.md` §17a.

### Key Features

- **Automated PDB mining:** systematic, reproducible identification of ternary complex candidates
- **Validated interface detection:** structural confirmation at the level of individual bound-molecule instances
- **Rich biological annotation:** UPS classification, P1/P2 role assignment, E3/target identification
- **Pre-computed small molecule descriptors:** physicochemical properties, interaction fingerprints, scaffold/fragment decomposition, similarity, and cross-database links; no local cheminformatics installation required
- **Analysis-ready outputs:** `df_final_all` and modality subsets load directly into all downstream analysis notebooks
- **Customisable strictness:** the minimum residue-contact threshold is a single parameter; stricter datasets are re-derived locally, with no repeated API calls
- **Reproducible builds:** every run writes `outputs/SNAPSHOT.json` with the dataset version, pipeline git commit, PDB release date and validated entry counts — the one place a build's numbers should be quoted from
- **Explicit residue-numbering contract:** all structure-derived positions are entity-sequence (`label_seq_id`) positions, and `scripts/uniprot_numbering.py` converts them to UniProt canonical numbering with per-site validation before any comparison with external annotation. The maps are built once, in Step 5.6c, and consumed read-only
- **Independently runnable analysis notebooks:** every shared computation lives in the pipeline, so each analysis notebook reads `outputs/` and nothing else and can be run alone, in any order (see **Notebook independence**)

### Modality Definitions

| Subset | MW | Definition |
|--------|----|------------|
| `df_mglue` / `df_mglue_ubipathway` | 200–700 Da | Small-molecule glues meeting `MIN_RESIDUE_CONTACTS` (default ≥ 2) residue contacts per protein, or below-threshold contacts with strong π/H-bond interactions, or higher-order (4-body+) complexes. |
| `df_bivalent` / `df_protac_ubipathway` | 700–1700 Da | Bifunctional degraders; same contact criteria as glues. |
| `df_mhook` / `df_mhook_ubipathway` | 200–1700 Da | Covalent glues/hooks, defined by a covalent protein–ligand bond flag in `bm_interaction_profile`. |


---

## Notebook: `dataset_analysis`

**Objective:** Provide a comprehensive statistical and visual overview of the validated ternary complex database.

### Sections

| Section | Title | What it shows |
|---------|-------|---------------|
| 1 | Overview & Scientific Purpose | Scope, datasets loaded, and how to interpret each analysis |
| 2 | Loading the Datasets | Loads `df_final_all`, modality subsets, and UPS-filtered variants; **Key Numbers at a Glance** (one-screen KPI snapshot) and **Quick Composition Counts** (deposition year, assembly type, experimental method, UniProt accession coverage). **Protein-partner topology**: classifies every entry as exactly-two-partners vs. higher-order using `interaction_type`, corrected for cofactor false positives via `frequency_in_pdb` (a naive count is dominated by promiscuous lipids/cofactors — see `assumptions.md` §19). **Ligand chemical class** (`compound_ligand_class`, Step 5.6b) with the designed-chemistry verdict read from Step 5.6d: cross-tabulates chemical class against topology to surface natural-glue candidates — non-drug-like chemistry (lipid/cofactor) that nonetheless bridges >2 proteins. |
| 3 | Structural & Ligand Distributions | Deposition year, resolution, and ligand MW distributions across modalities |
| 4 | Temporal Growth of the Field | Cumulative deposition curves by modality and experimental method; cryo-EM vs. X-ray trends |
| 5 | E3 Ligase Landscape | E3 ligase frequency, target diversity per E3, and UPS protein role classification (P1/P2 structural view vs. biological identity) |
| 6 | Recruited Target (POI) Landscape | Target protein frequency, targets recruited by multiple E3 ligases, and E3–target bubble scatter |
| 7 | Bridging Compound Recurrence & Modality Coverage | CCD code frequency, first-deposition year per compound (novelty timeline), compound-level E3/target coverage |
| 8 | Residue Contact Asymmetry | P1/P2 and UPS/target contact count distributions, box plots, ratio histograms, scatter plots, and UniProt-coloured global scatter |
| 9 | Protein–Ligand Network Diagrams | Interactive bipartite networks (protein ↔ ligand) per modality, node-sized by structural frequency |
| 10 | E3–Target Pair Co-occurrence Matrix | Heatmap of all observed E3–target structural pairs; actionable "knowledge map" of the field |
| 11 | Key Takeaways | Auto-generated headline bullets (most-characterised E3, most versatile/recurrent compound, P1/P2 and UPS/other contact-ratio summary by modality, etc.), computed from the dataframes built earlier in the notebook |

Helper/plotting-function cells are collapsed by default (click to expand) so the notebook reads as narrative + charts; export a fully code-free version with `jupyter nbconvert --to html --no-input dataset_analysis.ipynb`.

---

## Notebook: `small_molecule_compound_analysis`

**Objective:** Drug-development-oriented characterisation of the bridging compounds in the ternary complex database, drawing on the five compound lookup tables generated by Step 5.5 of the main pipeline.

### Sections

| Section | Title | What it shows |
|---------|-------|---------------|
| 1 | Overview & Scientific Purpose | Scope, data sources, and drug-development framing |
| 2 | Loading the Datasets | Loads `df_final_all`, modality subsets, and all five compound lookup tables; prints coverage |
| 3 | Physicochemical Properties & Drug-likeness | Distributions of cLogP, TPSA, HBD/HBA, MW, Fsp³, rotatable bonds; Lipinski Ro5 and Veber compliance; property-space scatter (cLogP vs. TPSA, axis-clipped to the drug-like range); modality comparison (glue 82.9% Ro5-compliant vs PROTAC 2.4%). **States the analysis scope once** and applies it throughout §3–§8: designed bridging chemistry only, read from `compound_designed_chemistry.pkl` (pipeline Step 5.6d) rather than recomputed, so it matches `dataset_analysis` exactly. The rule is the union of "not a cofactor/lipid/saccharide `ligand_class`" and "PDB frequency ≤ 60", and the union is required, since ClassyFire leaves most CCDs unclassified (`assumptions.md` §19b) |
| 4 | Scaffold Analysis | Murcko scaffold frequency and top scaffolds. Diversity is reported as Hill numbers and a rarefied richness at a fixed sample size, not as unique/total — that ratio falls mechanically with n and is not comparable between groups (`assumptions.md` §19d) |
| 5 | Fragment & Substructure Decomposition | Most frequent named fragments across all bridging compounds; fragment co-occurrence; modality-level fragment enrichment |
| 6 | Binding Interaction Fingerprints | Interaction-type × residue-type heatmap; H-bond pharmacophore hotspots; hydrophobic contact landscape; vdw_clash analysis (substitution-intolerant atoms). Rankings are normalised **per compound** before being compared, since the PDBe endpoint aggregates across every entry containing a compound and a pooled sum lets one promiscuous compound set a modality's profile. The fingerprints are compound-level and PDB-wide, **not** specific to these ternary complexes — for that use `bm_interaction_profile` via `binding_site_analysis.ipynb` §6 |
| 7 | Structural Similarity & SAR Landscape | Same-scaffold cluster sizes; scaffold family network. (The raw similarity-score histogram is omitted: its shape is a property of the PDBe similarity service, not of this dataset) |
| 8 | Database Connectivity & Translational Coverage | Cross-link database coverage (ChEBI, PubChem, BindingDB, ZINC, SureChEMBL); compound novelty timeline (first-observed year) |

---

## Notebook: `binding_site_analysis`

**Objective:** In-depth structural and chemical characterisation of binding sites within the validated ternary complexes.

### Sections

| Section | Title | What it shows |
|---------|-------|---------------|
| 1 | Overview & Scientific Purpose | Scope and analysis approach |
| 2 | Site Descriptor Extraction | Per-site flat dataframe; hydrophobicity, charge, flexibility descriptors |
| 3 | Sequence-Based Descriptors | Descriptor distributions by biological role and modality |
| 4 | Residue Hotspot Analysis | Recurrent contact residues; amino acid over-representation |
| 5 | Interface Geometry from PISA | PISA-lite P1–P2 interface metrics: area, significance, bond composition, stabilisation energy; mechanism call vs modality. Direct P1–P2 contact is present in 97.5–100% of structures in *every* modality, so presence is reported as an integrity check and the modality comparison is made on interface area, with a Mann–Whitney U and a rank-biserial effect size |
| 6 | Ligand Interaction Profile | Per-entity interaction type profiles (P1/P2 and UPS/other views) from `bm_interaction_profile`; H-bond asymmetry index; water contacts; residue-level heatmap; summary statistics. The H-bond asymmetry index is the **strongest modality discriminator in the notebook** (glue/hook ≈ 0.57 vs PROTAC ≈ 0.13; rank-biserial 0.49–0.51 against interface area's 0.29) |
| 7 | Conservation at Binding Sites | PDBe conservation scores at contact residues; UPS/target comparison. **7.1** adds a protein–protein interface conservation layer (from the PISA interface residues), including a protein–ligand vs protein–protein conservation comparison |
| 8 | Per-E3-Ligase Binding Site Profile | Normalised descriptor profiles across E3 ligases |
| 9 | Druggability Proxy Scoring | Composite druggability score; distributions by role and modality |
| 10 | Binding Site Clustering (PCA/UMAP) | Dimensionality reduction coloured by role, E3, and modality |
| 11 | UniProt Binding Site Cross-Reference | Canonical UniProt binding site annotations joined to PDB contact data |
| 12 | PDB-Observed vs UniProt-Annotated Overlap | Structural novelty quantification, with PDB contact positions converted to UniProt numbering first (`assumptions.md` §11m) so the overlap is a real intersection rather than a lower bound. Deposition build: 27% of UPS sites and 16% of target sites show positional overlap with a UniProt binding-site annotation |

---

## Notebook: `ubiquitination_analysis`

**Objective:** Identify and characterise ubiquitination sites on recruited target proteins that are geometrically accessible to the E2~Ub conjugate in the ternary complex context.

**Inputs:** Loads directly from the modality pkl files produced by the main pipeline (`df_mglue_ubipathway.pkl`, `df_protac_ubipathway.pkl`, `df_mhook_ubipathway.pkl`); no dependency on `binding_site_analysis.ipynb`.

### Sections

| Section | Title | What it shows |
|---------|-------|---------------|
| 1 | Overview & Scientific Purpose | Conceptual framework: exclusion zone definition, why sequence distance is not used for ranking, and the E3 as the primary grouping variable (E2 identity would be better, but only 2 of 328 structures co-crystallise one) |
| 2 | Loading the Datasets & Retrieving UniProt Ubiquitination Data | Reconstructs the per-site flat dataframe via `extract_site_descriptors()`; fetches UniProt PTM annotations (`ub_sites_exp` / `ub_sites_pred`) via `add_ubi_sites()` |
| 3 | External Ubiquitination Databases | Parses PhosphoSitePlus, mUbiSiDa, and Kim et al. 2011; prints two comparison tables — full database contents, and coverage of this dataset's proteins (PSP, mUbiSiDa, and UniProt sites/proteins; Kim protein-level), plus a PSP parse-yield diagnostic (every eligible human `-ub` row should survive; 98,094 of 98,094 on the deposition build). UniProt counts give Gold/Silver as standard with the predicted-included total in parentheses |
| 2b | Residue Numbering: Entity Sequence vs UniProt | Measures which frame the pipeline's residue labels are in, using the amino acid carried in each label, and builds the construct → UniProt canonical position map that §7 and §14 depend on. On the deposition build the labels match the construct sequence for 100% of sites and the canonical for 6–12%, so the conversion is what makes the accessibility classification meaningful (`assumptions.md` §11m) |
| 4 | Sequence-Context QC: Isoform Mismatch Detection and Repair | Cross-checks every PSP (±7 aa) and mUbiSiDa (±6 aa) site context against the **UniProt canonical** sequence from the §2b bridge. A context that does not align at its recorded position is searched for in the canonical sequence: found exactly once, the position is **corrected** and the site kept; found more than once or not at all, it is flagged and excluded. mUbiSiDa failures additionally get the two-stage diagnosis against the database's own 2013 sequence (isoform/version divergence vs internal inconsistency) |
| 5 | Evidence Quality & Cross-Database Confidence | Assigns evidence tiers (High = LT biochemical / Medium = MS literature or UniProt Gold–Silver / Low = HTP database) and the cross-database confirmation count `n_sources` (1–3) across PhosphoSitePlus, mUbiSiDa, and UniProt as three equal residue-level sources; donut shows every source combination, restricted to this dataset's proteins. Also applies a residue-identity QC: every pooled position must be a lysine in the canonical sequence of the accession it is filed under — a last guard against isoform and off-by-offset numbering, after the §4 context check |
| 6 | UPS Protein Role Sub-classification | Classifies each UPS protein as E2, scaffold/RING, or E3/substrate receptor from the curated UPS dictionary; builds the per-PDB composition table; validates that every annotated E3 contacts the bridging compound; and reports the E2 scarcity (2 of 328 structures) as the reason no E2-stratified analysis follows |
| 7 | Accessible Ubi Site Classification | Classifies all known ubi sites as at-interface excluded, near-interface excluded (within `EXCLUSION_BUFFER` residues of any binding-surface residue), or accessible. The binding surface is the union of protein–ligand binding-site residues and — when `df_final_with_pisa.pkl` is available — the protein–protein interface residues from `pisa_data["ip_residues_by_entity"]` (falls back to protein–ligand only if absent) |
| 8 | Targets with No Ubiquitination Data | Identifies targets absent from all residue-level databases; distinguishes annotation gaps (Kim-positive) from unannotated proteins |
| 9 | Accessible Ubi Sites per Target | Accessible site counts per target coloured by best evidence tier; stacked bar of site classification breakdown |
| 10 | E3 Context Analysis | Targets recruited per E3 and the share with high-evidence accessible sites; E3 × target accessibility heatmap. E2 stratification is not possible — only 2 of 328 structures (0.6%) co-crystallise a conjugating enzyme, which §6 reports as a result about the field rather than building an analysis on |
| 11 | Modality Stratification | Exclusion burden per modality: the share of each target's known ubiquitination landscape that the ternary complex occludes, plus the at-interface / within-buffer / accessible composition. ("Has ≥1 accessible site" is ~100% in every modality and is stated rather than plotted) |
| 12 | Evidence Quality of Accessible Sites | Evidence tier distribution and cross-database confirmation rate for accessible sites; breakdown by modality and by recruiting E3 (accessible sites are on the targets, grouped by the E3 that recruits them — not sites on the E3s); per-target quality scatters on three axes — best PSP score, best combined cross-database tier, and best UniProt confidence |
| 13 | Accessible Ubi Sites Table | Full per-target listing of accessible sites with position, evidence tier, cross-database support, PSP sequence context, and E3 context; exported to `outputs/accessible_ubi_sites.csv` |
| 14 | 3D Exclusion Zone Validation | Downloads mmCIF coordinates and computes Cα distances for near-interface and accessible sites, converting positions back through the §2b map and the mmCIF `label_seq_id → auth_seq_id` lookup. **Enabled by default** on a 40-structure sample: on the deposition build the excluded sites sit at a median 3.8 Å from the binding surface (100% < 10 Å) and the accessible ones at 15.2 Å (36% > 20 Å), which turns `EXCLUSION_BUFFER = 3` from an assumption into a calibrated parameter |

---

## Notebook: `keyword_search_comparison`

**Objective:** Validate the pipeline by comparing it against naive keyword-based PDB searches.

**How:** Performs paginated PDBe Solr keyword searches ("glue", "protac", "degrad") plus a keyword-free structural baseline, and analyses the overlap with the curated dataset. Recall is scored against the **targeted-degradation reference set** — the union of the UPS-filtered subsets — with the whole-database recall kept as a labelled floor. Hits absent from the pipeline are reported as *agreement*, not precision: a keyword hit the pipeline excluded may be a genuine glue paper whose structure has no bridging ligand instance, so establishing precision needs a hand-adjudicated sample (the exported CSVs are the input for that).

> **Before a release run:** delete `outputs/keyword_search_pdbe_hits.pkl`, and check execution-count continuity afterwards — this notebook's Solr queries have twice stalled and left it saved half-run without raising. See `assumptions.md` §22.
