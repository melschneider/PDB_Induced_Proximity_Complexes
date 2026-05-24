# PDB_Induced_Proximity_Complexes

## Overview

This repository focuses on building a structural database of induced proximity ternary complexes from the Protein Data Bank (PDB). Here's what the project aims to accomplish:

### Core Purpose

- The project systematically searches and filters PDB structures to identify valid **ternary complexes** — three-body protein interactions where two proteins are brought into proximity by a small molecule ligand (induced proximity)
- This is common in therapeutic approaches like **PROTACs** (Proteolysis Targeting Chimeras) and **Molecular Glues** (MGs)
- This workflow systematically identifies and characterises such complexes from PDB entries, enabling structural insights into ligand-mediated protein interactions relevant to drug discovery.

## Repository Structure

### Notebooks (Analysis & Exploration)

| Notebook | Description |
|----------|-------------|
| `PDB_induced_proximity_ternary_complexes.ipynb` | **Main pipeline.** Constructs the canonical database: PDB search, filtering, interface validation, biological annotation, and small molecule compound annotation. Produces `df_final_all` and all companion lookup tables. |
| `dataset_analysis.ipynb` | **Dataset overview.** Statistical and visual summary of the validated ternary complex database: structural distributions, temporal growth, E3 ligase and target landscapes, residue contact asymmetry, protein–ligand network diagrams, and E3–target co-occurrence matrix. |
| `small_molecule_compound_analysis.ipynb` | **Small molecule analysis.** Drug development-oriented analysis of bridging compounds: physicochemical properties and drug-likeness, Murcko scaffold diversity, named fragment decomposition, cross-PDB binding interaction fingerprints, structural similarity and SAR landscape, and database connectivity. Consumes the companion lookup tables produced by the main pipeline. |
| `binding_site_analysis.ipynb` | **Binding site characterisation.** In-depth analysis of binding site geometry and chemistry within ternary complexes: key residues, interaction types, and structural determinants of complex stability. |
| `custom_subsetting_examples.ipynb` | **Subsetting recipes.** Recipe-style examples for filtering the database by ligand, resolution, organism, interface features, or custom criteria. |
| `keyword_search_comparison.ipynb` | **Sensitivity/precision benchmark.** Compares the induced-proximity-derived collection against a naive PDB keyword search ("glue", "PROTAC", "degrad") to establish sensitivity, precision, and edge-case coverage. |

### Scripts (Data Retrieval)

| Script | Description |
|--------|-------------|
| `pdbe_pisa_data_retrieval.py` | Fetches per-residue ASA, BSA, and solvation energy values from PDBe PISA for binding-site residues. |
| `pdbe_conservation_data_retrieval.py` | Retrieves evolutionary conservation scores from PDBe for binding-site residues. |

```
/ (repo root)
├─ notebooks/
│  ├─ PDB_induced_proximity_ternary_complexes.ipynb
│  ├─ dataset_analysis.ipynb
│  ├─ small_molecule_compound_analysis.ipynb
│  ├─ binding_site_analysis.ipynb
│  ├─ custom_subsetting_examples.ipynb
│  └─ keyword_search_comparison.ipynb
├─ src/
│  ├─ pdbe_conservation_data_retrieval.py
│  └─ pdbe_pisa_data_retrieval.py
├─ external_data/
│  ├─ mUbiSiDa_data_2013_10_22.xlsx        # Ubiquitination data — mUbiSiDa
│  ├─ PSP_Ubiquitination_site_dataset.tsv  # Ubiquitination data — PhosphoSitePlus
│  └─ ubiquitination_sites.csv             # Ubiquitination data — UbiNet 2.0
├─ outputs/
│  ├─ df_final_all.csv / .pkl              # Master validated ternary complex dataset
│  ├─ df_mglue*.pkl / df_protac*.pkl / df_mhook*.pkl   # Modality subsets
│  ├─ compound_fragments.csv / .pkl        # Fragment name → SMILES, InChI, InChIKey
│  ├─ compound_scaffolds.csv / .pkl        # CCD code → Murcko scaffold descriptors
│  ├─ compound_summary.csv / .pkl          # CCD code → identity, ~25 physchem props, cross-links
│  ├─ compound_interactions.csv / .pkl     # Long-format: CCD × interaction type × atom × residue × count
│  ├─ compound_similar_compounds.csv / .pkl  # Stereoisomers, same-scaffold, and similar CCD compounds
│  └─ ...                                  # Conservation, PISA, and other intermediate outputs
├─ environment.yml
├─ uv.lock
├─ LICENSE
└─ README.md
```

> **Note:** notebooks in `notebooks/` are the canonical, executable analyses. Use `outputs/` as the default I/O location (or adapt paths within the notebooks).

## Quick Start — Run Locally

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
   - `dataset_analysis.ipynb` — population-level statistics and visualisations
   - `small_molecule_compound_analysis.ipynb` — compound-centric, drug-development analysis
   - `binding_site_analysis.ipynb` — structural binding-site characterisation

**Optional:** Run notebooks programmatically:
```bash
papermill notebooks/PDB_induced_proximity_ternary_complexes.ipynb \
  outputs/PDB_induced_proximity_ternary_complexes.executed.ipynb

jupyter nbconvert --to html outputs/PDB_induced_proximity_ternary_complexes.executed.ipynb
```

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
| 1 | **PDB search & metadata retrieval** — Advanced PDB API queries to identify candidate ternary complex structures. |
| 2 | **Entity and ligand mapping** — Extract protein and ligand entity dictionaries, weights, chain assignments, and UniProt mappings. |
| 3 | **Interface validation** — Confirm that bridging ligands genuinely contact ≥ 2 distinct interacting protein entities using PDBe bound-molecule data. |
| 4 | **Biological annotation** — UniProt-based UPS (ubiquitination pathway) classification; P1/P2 role assignment; E3 ligase / target identification. |
| 5.1–5.4 | **Enrichment annotation** — Frequency in PDB, compound role assignment, UniProt name lookup, UPS accession classification. |
| 5.5 | **Small molecule compound annotation** — Four PDBe compound endpoints queried in parallel for every unique bridging CCD code (see below). Produces five companion lookup tables and one new `df_final` column. |
| 5.6 | **Evolutionary conservation** — Per-residue conservation scores at binding-site residues via PDBe. |
| 5.7 | **PDBe PISA interface data** — Per-residue ASA, BSA, and solvation energy for binding-site residues. |
| 6 | **Dataset subsetting** — Modality-specific exports (`df_mglue`, `df_protac`, `df_mhook`) and UPS-filtered variants. |

### Step 5.5 — Small Molecule Compound Annotation (detail)

Four PDBe endpoints are queried in a single parallel fetch (4 × N simultaneous requests for N unique CCD codes):

| Endpoint | Data retrieved |
|----------|----------------|
| `/v2/pdb/compound/substructures/{ccd}` | Murcko scaffold and named fragment ring systems / functional groups (name, SMILES, InChI, InChIKey) |
| `/v2/pdb/compound/summary/{ccd}` | Compound identity, formula, MW, canonical SMILES/InChI, ~25 pre-computed physicochemical properties (cLogP, TPSA, HBD/HBA, Lipinski parameters, Fsp³, ring counts, stereocentres), and cross-links to ChEBI, PubChem, BindingDB, ZINC, SureChEMBL |
| `/v2/compound/interaction/{ccd}` | Per-atom binding interaction fingerprint aggregated across all PDB entries containing the compound: interaction type × atom × residue type × occurrence count |
| `/v2/compound/similarity/{ccd}` | Stereoisomers, same-Murcko-scaffold compounds, and structurally similar CCD compounds with similarity scores |

**Output — five companion lookup tables** written to `outputs/`:

| File | Key | Content |
|------|-----|---------|
| `compound_fragments.csv/pkl` | `fragment_name` | SMILES, InChI, InChIKey for each unique named fragment across all bridging compounds |
| `compound_scaffolds.csv/pkl` | `ccd_code` | Murcko scaffold name, SMILES, InChI, InChIKey per CCD code |
| `compound_summary.csv/pkl` | `ccd_code` | Identity fields + ~25 `physchem_*` columns + JSON cross-links |
| `compound_interactions.csv/pkl` | long format | `ccd_code`, `interaction_type`, `atom`, `residue`, `count` |
| `compound_similar_compounds.csv/pkl` | long format | `source_ccd`, `relation`, `chem_comp_id`, `name`, `similarity_score` |

**One new column in `df_final_all`:** `compound_fragment_names` — sorted list of fragment names for the bridging compound; join key into `compound_fragments`.

### Key Features

- **Automated PDB mining** — systematic, reproducible identification of ternary complex candidates
- **Validated interface detection** — structural confirmation at the level of individual bound-molecule instances
- **Rich biological annotation** — UPS classification, P1/P2 role assignment, E3/target identification
- **Pre-computed small molecule descriptors** — physicochemical properties, interaction fingerprints, scaffold/fragment decomposition, similarity, and cross-database links — no local cheminformatics installation required
- **Analysis-ready outputs** — `df_final_all` and modality subsets load directly into all downstream analysis notebooks

---

## Notebook: `dataset_analysis`

**Objective:** Provide a comprehensive statistical and visual overview of the validated ternary complex database.

### Sections

| Section | Title | What it shows |
|---------|-------|---------------|
| 1 | Overview & Scientific Purpose | Scope, datasets loaded, and how to interpret each analysis |
| 2 | Loading the Datasets | Loads `df_final_all`, modality subsets, and UPS-filtered variants; prints coverage summary |
| 3 | Structural & Ligand Distributions | Deposition year, resolution, and ligand MW distributions across modalities |
| 4 | Temporal Growth of the Field | Cumulative deposition curves by modality and experimental method; cryo-EM vs. X-ray trends |
| 5 | E3 Ligase Landscape | E3 ligase frequency, target diversity per E3, and UPS protein role classification (P1/P2 structural view vs. biological identity) |
| 6 | Recruited Target (POI) Landscape | Target protein frequency, targets recruited by multiple E3 ligases, and E3–target bubble scatter |
| 7 | Bridging Compound Recurrence & Modality Coverage | CCD code frequency, first-deposition year per compound (novelty timeline), compound-level E3/target coverage |
| 8 | Residue Contact Asymmetry | P1/P2 and UPS/target contact count distributions, box plots, ratio histograms, scatter plots, and UniProt-coloured global scatter |
| 9 | Protein–Ligand Network Diagrams | Interactive bipartite networks (protein ↔ ligand) per modality, node-sized by structural frequency |
| 10 | E3–Target Pair Co-occurrence Matrix | Heatmap of all observed E3–target structural pairs; actionable "knowledge map" of the field |

---

## Notebook: `small_molecule_compound_analysis`

**Objective:** Drug-development-oriented characterisation of the bridging compounds in the ternary complex database, drawing on the five compound lookup tables generated by Step 5.5 of the main pipeline.

### Sections

| Section | Title | What it shows |
|---------|-------|---------------|
| 1 | Overview & Scientific Purpose | Scope, data sources, and drug-development framing |
| 2 | Loading the Datasets | Loads `df_final_all`, modality subsets, and all five compound lookup tables; prints coverage |
| 3 | Physicochemical Properties & Drug-likeness | Distributions of cLogP, TPSA, HBD/HBA, MW, Fsp³, rotatable bonds; Lipinski Ro5 and Veber compliance; property-space scatter (cLogP vs. TPSA); modality comparison |
| 4 | Scaffold Analysis | Murcko scaffold frequency, scaffold diversity vs. compound count, top scaffolds and their associated proteins |
| 5 | Fragment & Substructure Decomposition | Most frequent named fragments across all bridging compounds; fragment co-occurrence; modality-level fragment enrichment |
| 6 | Binding Interaction Fingerprints | Interaction-type × residue-type heatmap (aggregated counts); H-bond pharmacophore hotspots; hydrophobic contact landscape; vdw_clash analysis (substitution-intolerant atoms) |
| 7 | Structural Similarity & SAR Landscape | Similarity score distribution; same-scaffold cluster sizes; scaffold family network |
| 8 | Database Connectivity & Translational Coverage | Cross-link database coverage (ChEBI, PubChem, BindingDB, ZINC, SureChEMBL); compound novelty timeline (first-observed year) |

---

## Notebook: `binding_site_analysis`

**Objective:** In-depth structural and chemical characterisation of binding sites within the validated ternary complexes.

**How:** Analyses the geometric and chemical properties of binding sites, identifies key residues and interaction types contributing to ligand binding and complex stability, and generates plots illustrating the distribution of binding-site properties across the dataset.

---

## Notebook: `custom_subsetting_examples`

**Objective:** Demonstrate flexible subsetting and filtering of the database for specific research designs.

**How:** Recipe-style examples for filtering by UniProt identity, ligand CCD code, resolution threshold, experimental method, fragment presence, or E3 ligase identity. Designed to be adapted directly into new analyses.

---

## Notebook: `keyword_search_comparison`

**Objective:** Validate the pipeline by comparing it against naive keyword-based PDB searches.

**How:** Performs PDB API keyword searches (e.g. "glue", "PROTAC", "degrad") and analyses the overlap with the curated ternary complex dataset. Quantifies sensitivity (entries captured by the pipeline but not by keyword search) and false-positive rate (keyword hits that fail validation), demonstrating the added value of the structural interface-based approach.