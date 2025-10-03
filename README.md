# PDB_Induced_Proximity_Complexes

## Description
This repo provides the code to construct your own database of induced proximity complexes (based on public PDB data) and analyse diverse properties. This includes ternary complexes of molecular glues and PROTACs.

## Installation
A) using `uv`:
```bash
uv install
```
B) using `Conda`:
```bash
conda install environment.yml
```

## Usage
1. Activate the environment.
2. Run the Jupyter notebook `src/PDB_induced_proximity_complexes.ipynb`.  
   Follow the instructions in the notebook to construct and analyze the database.
   The final database will be saved in the `output/` directory.
   You can adjust the parameters in the notebook to customize the database construction and analysis.
   For more details, refer to the comments and explanations within the notebook.
3. For additional analysis run the notebook `src/ternary_complexes_binding_site_analysis.ipynb`.


## License
MIT License