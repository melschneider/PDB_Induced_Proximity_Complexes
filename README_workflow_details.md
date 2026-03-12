# Workflow — PDB_induced_proximity_ternary_complexes

This document describes the exact, step-by-step workflow implemented in the Jupyter notebook `PDB_induced_proximity_ternary_complexes.ipynb`. 
The workflow produces a curated dataset of induced-proximity ternary complexes (examples: molecular glues and 
PROTAC-like assemblies) derived exclusively from PDBe resources.

---

## Quick summary

1. **Broad retrieval using PDBe** to assemble a superset of candidate PDB entries that contain multiple protein entities and non-polymer ligands.  
2. **Coarse filtering** to remove obviously irrelevant entries (e.g., monomers, entries with only waters/ions).  
3. **Per-entry binding-site retrieval and validation using PDBe Graph API** to ensure the same ligand instance bridges two distinct protein entities (the decisive check).  
4. **Annotation/enrichment** (UniProt mapping, ligand properties, ligand prevalence).  
5. **Final filtering and example subsets** (ligand-weight buckets, ubiquitylation-system subset, glue vs PROTAC examples).  
6. **Analysis & visualisations** and export of final data to `output/`.

> Important: the executed workflow uses **PDBe tools/resources** (search/Solr + PDBe Graph API) and the UniProt API. 
> The notebook also contains an RCSB Advanced Search example as a commented note only; the RCSB query is **not** used 
> in the pipeline because it produced inconsistent results for this purpose.

---

## Requirements & where results are written

- Run the notebook in a Python environment with the dependencies declared in the repository (e.g., `environment.yml` / `uv` installation).  
- Outputs (processed dataframes and figure files) are written to the repository `outputs/` directory.

---

## Step-by-step workflow (detailed)

### Step 0 — Setup & utilities
- The notebook defines reusable helper functions and dataframes to standardise API responses and downstream processing.  
- Key utilities include parsers for PDBe search responses, PDBe Graph API wrappers (binding-site and compound endpoints), UniProt mapping helpers, and ligand property calculators.

### Step 1 — Broad candidate retrieval (PDBe)
- The notebook uses a single primary retrieval function to assemble an initial candidate list: `query_pdbe_degrader()`.
- This function queries PDBe’s Solr/index endpoints to find PDB entries whose metadata indicate the presence of **multiple polymer entities** (distinct protein entities) and **non-polymer ligands**.
- Rationale: the initial query is intentionally permissive so that downstream structural checks can rule out false positives — this maximises recall while keeping the pipeline manageable.

**Objective:** Retrieve the main dataset of potentially relevant protein-ligand complexes from the Protein Data Bank (PDB).
**How:** A query is sent to the PDB API to fetch entries that meet specific criteria, such as:
 - At least two unique protein entities (heteromeric complexes).
 - Presence of at least one bound molecule (ligand).
 - Ligand molecular weight above a threshold (to exclude small ions or additives).

**Why:** This step ensures that the dataset contains only entries that are likely to represent biologically relevant protein-ligand interactions.


### Step 2 — First filtering (coarse content filters)
- Rapid, inexpensive checks are applied to the PDBe search results to remove entries that clearly cannot represent ligand-mediated induced proximity. Typical filters include:
  - Requiring **≥ 2 distinct protein entities** in the entry.
  - Confirming presence of non-polymer ligands (excluding entries that contain only waters/ions).
  - Ensuring necessary entity metadata fields exist (e.g., chem_comp IDs, molecule-type tags) to avoid treating spurious objects as ligands.
  - Excluding evidently incomplete or low-quality entries where critical metadata is missing.
- Effect: reduces the candidate set size so that subsequent per-entry PDBe Graph API calls are efficient.

**Objective:** Reduce the dataset size by removing entries that are clearly irrelevant.
**How:** The retrieved dataset is filtered based on additional criteria, such as:
 - Removing entries with incomplete or ambiguous data.
 - Ensuring that the ligand interacts with multiple protein entities.

**Why:** This step reduces the computational load for subsequent processing and ensures that only high-confidence entries are retained.


### Step 3 — Binding-site retrieval & interface ligand validation (PDBe Graph API)
- For each candidate that passes Step 2, the notebook fetches binding-site and compound information from PDBe Graph API endpoints. The notebook uses endpoint patterns like:
  - `https://www.ebi.ac.uk/pdbe/graph-api/pdbe_pages/binding_sites/{pdb_id}/{entity_id}`
  - `https://www.ebi.ac.uk/pdbe/graph-api/compound/in_pdb/{ligand_id}`
- These Graph API responses include structured fields such as `boundMoleculeIds`, the lists of residues in contact with each bound molecule, and mappings that specify which protein entity contacts which bound molecule instances.

**Key validation rule (decisive):**
- The workflow requires that **the same ligand instance (same `boundMoleculeId`)** is found in contact with **two different protein entities** in the same PDB entry. This verifies that a ligand bridges the two proteins (i.e., it mediates induced proximity) rather than simply appearing as two independent copies.
- Technically, the code builds a mapping `boundMoleculeId → set(protein entities contacted)` and **retains only ligand instances associated with at least two distinct protein entities** in the same PDB entry.
- Entries where separate copies of an identical ligand each contact a protein but no single ligand instance contacts both proteins are excluded.

- The notebook also collects residue-contact lists and counts per (protein entity, boundMoleculeId) pair to enable downstream quality thresholds (for example, discarding ligand–protein contacts with very few contacting residues).

**Objective:** Refine the dataset by verifying ligand binding details.
**How:**
 - For each entry in the filtered dataset, binding site details are retrieved using the PDB Graph API.
 - The boundMoleculeIds are analyzed to ensure that the ligand interacts with two distinct protein entities, not two copies of the same molecule.

**Why:** This step ensures that the dataset contains only entries where the ligand bridges two different proteins, which is critical for the study of protein-protein interactions mediated by ligands.


### Step 4 — Annotation & enrichment (Integration of additional data)
**Objective:** Enrich the dataset with supplementary information from external resources.

**How:**
- For validated PDB entries, the notebook enriches structural data with biological and computed annotations:
  - **UniProt mapping**: maps protein entities to UniProt accessions and names for biological context and grouping.  
  - **Ligand properties**: molecular weight is computed or annotated and used in example filters.  
  - **Ligand prevalence**: PDBe compound endpoints report how frequently each ligand appears across the PDB (useful to flag common additives).
  - **Role labels** (dataset-specific): the notebook demonstrates “anchored” vs “recruited” labels in example subsets to indicate roles within the ternary assembly.

**Why:** This step provides additional context for the entries, enabling more detailed analysis and filtering.


### Step 5 — Final filtering & example subsets
- The notebook demonstrates several example subsets created from the enriched dataset. These are **illustrative** and configurable:
  - **Ligand molecular-weight buckets** (examples shown in the notebook):
    - 200–600 Da (smaller small-molecule glues)
    - 700–1700 Da (larger, PROTAC-like molecules)
  - **Ubiquitylation/ubiquitin-system subset**: select complexes involving UniProt accessions matching a curated ubiquitylation-system list.
  - **Glue vs PROTAC** examples: combine ligand-weight ranges, UniProt filters, and the bridging-ligand evidence to form `df_final_glue` and other named subsets.
- These subsets show practical ways to focus the curated dataset for downstream biological questions.

**Objective:** Create subsets of the dataset based on specific criteria.
**How:**
 - Entries are filtered based on ligand molecular weight ranges (e.g., 200–600 Da for molecular glues, 700–1700 Da for PROTACs).
 - Additional filters are applied to identify entries involving specific pathways (e.g., ubiquitination) or proteins of interest.

**Why:** This step tailors the dataset to specific research questions, such as identifying molecular glue degraders (MGDs) or PROTAC complexes.


### Analysis & visualisation
- The notebook creates descriptive statistics and plots to summarise the dataset:
  - Counts of unique PDB entries, unique UniProt accessions, ligand counts, and residue-contact distributions.
  - Visualisations (pandas / matplotlib / seaborn) illustrating ligand molecular-weight distributions, UniProt frequency, etc.
  - Comparative checks demonstrating the limitations of naive keyword-based retrieval versus the PDBe-graph validated set.

### Outputs
- The notebook writes intermediate and final results (dataframes and figures) to the `outputs/` directory for reuse and further analysis. Typical outputs include:
  - The final curated dataframe(s) and example subsets (CSV / pickle).  
  - Saved figures from in the analysis.

---

## Implementation notes & reminders
- **PDBe and UniProt resources are used in the executed pipeline**: PDBe Solr/search and PDBe Graph API (binding site and compound endpoints) are the sources of truth for retrieval and validation.  
- Example ligand-weight ranges used in the notebook are 200–600 Da and 700–1700 Da; these are illustrative and can be adjusted by the user.
- The decisive rule for retaining an entry is **ligand instance bridging** (same `boundMoleculeId` contacting at least two distinct protein entities in the same PDB entry).
- Run PDBe Graph API queries only on the filtered candidate set to save time and API usage.

---

## How to customise
- Adjust the PDBe Solr query parameters in `query_pdbe_degrader()` to change the initial recall/precision tradeoff.  
- Change residue-contact thresholds or the minimum number of contacting residues required for a protein–ligand contact to be considered valid.  
- Modify ligand-weight ranges or replace the UniProt lists to extract domain-specific subsets.  

---

