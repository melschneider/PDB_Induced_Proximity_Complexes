# PDB_Induced_Proximity_Complexes

## Description
This repository generates, analyses and validates an induced proximity ternary-structure database derived from Protein Data Bank (PDB) entries. 
This includes ternary complexes of molecular glues and PROTACs. 
The main generation is performed in the notebook `PDB_induced_proximity_ternary_complexes.ipynb`. 
Downstream analysis and examples are provided in: `dataset_analysis.ipynb`, `custom_subsetting_examples.ipynb`, `binding_site_analysis.ipynb`, and `keyword_search_comparison.ipynb.

## Repository structure
```
/ (repo root)
├─ notebooks/
│ ├─ PDB_induced_proximity_ternary_complexes.ipynb
│ ├─ dataset_analysis.ipynb
│ ├─ custom_subsetting_examples.ipynb
│ ├─ binding_site_analysis.ipynb
│ └─ keyword_search_comparison.ipynb
├─ src/
│ ├─ pdbe_conservation_data_retrieval.py # helper script for retrieving conservation data
│ └─ pdbe_pisa_data_retrieval.py # helper script for retrieving PISA data
├─ external_data/
│ ├─ mUbiSiDa_data_2013_10_22.xlsx # Ubiquitination data from mUbiSiDa
│ ├─ PSP_Ubiquitination_site_dataset.tsv # Ubiquitination data from PhosphoSitePlus
│ └─ ubiquitination_sites.csv # Ubiquitination data from (UbiNet 2.0)
├─ outputs/
│ ├─ ... # generated output files
│ └─ ...
├─ environment.yml # conda environment
├─ uv.lock # uv environment lock file
├─ LICENSE
└─ README.md
```
Note: the notebooks supplied in notebooks/ are the canonical, executable analyses. 
Use data/ and outputs/ as the default I/O locations (or adapt paths in the notebooks).


## Notebooks (what each one does)
- `PDB_induced_proximity_ternary_complexes.ipynb` — The main data-generation notebook. Searches/filters PDB entries, loads structures, applies the induced-proximity/ternary complex detection logic, produces the canonical database file(s) and metadata. 
- `dataset_analysis.ipynb` — Summary analysis of the generated database: counts, distributions, simple visualisations and quality-control checks. 
- `custom_subsetting_examples.ipynb` — Recipe-style examples that show how to filter/subset the database for particular study designs (e.g. by ligand, resolution, organism, interface features). 
- `binding_site_analysis.ipynb` — Focused analysis of binding sites recovered in the data (alignment, pocket geometry, residue-frequency heatmaps, etc.). 
- `keyword_search_comparison.ipynb` — Compares the induced-proximity-derived collection to a naive PDB keyword search; useful for establishing sensitivity/precision and edge cases.


## Quickstart — run locally
1. Clone the repo.
2. Create the environment (using `uv` or Conda):  
   A) using `uv`:
   ```bash
   uv install
   ```
   B) using `Conda`:
   ```bash
   conda install environment.yml
   ```
3. Open the main notebook and run cells in order (start with PDB_induced_proximity_ternary_complexes.ipynb).
   Follow the instructions in the notebook to construct and analyze the database.
   The final database will be saved in the `outputs/` directory.
   You can adjust the parameters in the notebook to customize the database construction and analysis.
   For more details, refer to the comments and explanations within the notebook.
4. For additional analysis run the notebooks `dataset_analysis.ipynb` and `binding_site_analysis.ipynb` 
   and use the other notebooks for downstream checks and examples.

Optional: run notebooks programmatically (headless) using papermill or jupyter nbconvert:
```bash
# execute and write a new executed notebook
papermill notebooks/PDB_induced_proximity_ternary_complexes.ipynb outputs/PDB_induced_proximity_ternary_complexes.executed.ipynb

# convert to HTML for sharing
jupyter nbconvert --to html outputs/PDB_induced_proximity_ternary_complexes.executed.ipynb
```


## License
MIT License


---

## Notebook: `PDB_induced_proximity_ternary_complexes`

### Overview
The `PDB_induced_proximity_ternary_complexes` notebook serves as the primary execution script for constructing and 
analyzing a database of induced proximity complexes derived from the Protein Data Bank (PDB). It focuses on identifying 
and characterizing ternary complexes, including molecular glues and PROTACs, which are of significant interest in drug 
discovery and structural biology.

### Key Features
1. **Data Retrieval**:
   - Queries the PDB database using advanced search criteria to identify candidate structures.
   - Filters structures based on specific attributes such as polymer composition and bound ligands.

2. **Data Processing**:
   - Extracts and cleans relevant data, including protein and ligand entities, binding site information, and molecular properties.
   - Ensures high-quality data by applying additional filtering criteria (e.g., ligand molecular weight thresholds).

3. **Visualization**:
   - Generates plots to visualize the distribution of UniProt names, ligand counts, and other key metrics.
   - Provides insights into the diversity and characteristics of the identified complexes.

4. **Analysis**:
   - Analyzes binding site properties and interactions between proteins and ligands.
   - Counts and categorizes protein and ligand entities to summarize the dataset.

5. **Output**:
   - Saves the constructed database and analysis results to the `output/` directory for further use.
   - Outputs include processed data files and visualizations.

### Usage
This notebook is designed to be run interactively in a Jupyter environment, such as JupyterLab. 
Users can adjust parameters such as search criteria and filtering thresholds to customize the database construction and analysis. 
Detailed comments and explanations are provided throughout the notebook to guide users through each step.

### Dependencies
Ensure that all dependencies are installed as specified in the `environment.yml` file or using the `uv` installation method. 
The notebook relies on libraries such as `requests`, `pandas`, `seaborn`, and `matplotlib` for data retrieval, processing, and visualization.

### Purpose
The notebook is a valuable tool for researchers aiming to study induced proximity complexes, providing a streamlined 
workflow for data collection, processing, and analysis. It enables the exploration of structural and functional 
properties of ternary complexes, facilitating insights into their potential applications in therapeutic development.


---

## Notebook: `dataset_analysis`

**Objective:** Analyze the final datasets to extract meaningful insights.  
**How:**
 - Analyze the distribution of experimental methods, deposition years, and assembly types.
 - Plots ligand frequency vs. molecular weight.
 - Investigates interacting residues of anchored_protein_P1 and recruited_protein_P2 (histograms, scatter plots, with UniProt annotations)
 - Provides protein-ligand network diagrams.

**Why:** This step provides a comprehensive overview of the dataset and highlights key trends and patterns.

### Overview
The `dataset_analysis` notebook provides a comprehensive analysis of the induced proximity ternary complex database
constructed in the `PDB_induced_proximity_ternary_complexes` notebook.

### Key Features
1. **Statistical Summaries**:
   - Computes and displays key statistics about the dataset, including counts of unique proteins, ligands, and complexes.
2. **Distribution Analysis**:
   - Analyzes the distribution of various properties such as ligand molecular weight, protein types, and binding site characteristics.
3. **Visualization**:
   - Generates plots to visualize the distributions and relationships within the dataset, aiding in the interpretation of the data.

---

## Notebook: `binding_site_analysis`

### Overview
The `binding_site_analysis` notebook is designed to perform an in-depth analysis of binding sites 
within ternary complexes, particularly those involving induced proximity mechanisms such as molecular glues and PROTACs. 
This notebook builds upon the database constructed in the `PDB_induced_proximity_ternary_complexes` notebook, focusing 
on the structural and functional characteristics of the binding sites.

### Key Features
1. **Binding Site Characterization**:
   - Analyzes the geometric and chemical properties of binding sites within the ternary complexes.
   - Identifies key residues and interactions that contribute to ligand binding and complex stability.

2. **Interaction Analysis**:
   - Examines the interactions between proteins and ligands, including hydrogen bonds, hydrophobic contacts, and electrostatic interactions.

3. **Visualization**:
   - Generates plots to illustrate the distribution of binding site properties across the dataset.


---

## Notebook: `custom_subsetting_examples`

**Objective:** Demonstrate how to create custom subsets of the dataset.  
**How:**
Examples include filtering by specific UniProt names or creating subsets based on ligand frequency in the PDB.  
**Why:** This step showcases the flexibility of the workflow and provides examples for users to adapt to their own research needs.

---

## Notebook: `keyword_search_comparison`

**Objective:** Compare the curated dataset with results from keyword-based searches in the PDB.  
**How:**
 - Keyword searches (e.g., "glue", "PROTAC", "degrad") are performed using the PDB API.
 - The overlap between the keyword search results and the curated dataset is analyzed.  

**Why:** This step validates the workflow by demonstrating its ability to capture relevant entries that might be missed 
by simple keyword searches or result in false positives.