# Assumptions — PDB Induced Proximity Ternary Complexes

This file captures every structural, naming, API, and design assumption in the project. Read it before writing any new code touching the pipeline or its outputs.

---

## 1. Project Purpose in One Paragraph

A Jupyter-based pipeline that mines the PDB for **induced-proximity ternary complexes** — structures where a single small-molecule ligand physically bridges two distinct protein chains (the core mechanism of molecular glue degraders and PROTACs). The pipeline runs through six sequential steps: broad PDB retrieval → metadata filtering → data wrangling → structural interface validation (the decisive step) → biological annotation & enrichment (eight sub-steps, 5.1–5.8) → dataset subsetting. The master output is `df_final_all` (serialised as both CSV and pickle), from which modality-specific subsets (`df_mglue`, `df_bivalent`, `df_mhook`) and UPS-pathway-filtered variants (`df_mglue_ubipathway`, `df_protac_ubipathway`, `df_mhook_ubipathway`) are derived. `df_bivalent` — not `df_protac` — is the broad (non-pathway-filtered) name for the 700–1700 Da modality, since "PROTAC" already encodes a degradation aim in its name; see §11h.

---

## 2. Repository Layout

```
/ (repo root)
├── notebooks/
│   └── PDB_induced_proximity_ternary_complexes.ipynb   ← main pipeline
│   └── dataset_analysis.ipynb
│   └── small_molecule_compound_analysis.ipynb
│   └── binding_site_analysis.ipynb
│   └── ubiquitination_analysis.ipynb
│   └── custom_subsetting_examples.ipynb
│   └── keyword_search_comparison.ipynb
├── scripts/
│   ├── pdbe_conservation_data_retrieval.py   (class: PDBConservationRetriever)
│   ├── pdbe_pisa_data_retrieval.py           (functions: fetch_pisa_interfaces, classify_mechanism,
│   │                                            make_session, pisa_display, inspect_pisa,
│   │                                            roles_from_ubi_with_p1p2_fallback [default],
│   │                                            roles_from_p1_p2, roles_from_ubi_split)
│   └── plot_style.py                         (shared publication figure style — full export list
│                                                and rationale in §18, not duplicated here since it
│                                                has grown; includes apply_style, PROXI_COLORS,
│                                                MODALITY_COLORS(+_LIGHT), METHOD_COLORS,
│                                                MECHANISM_COLORS/_ALPHA, cm, save_fig, panel_label,
│                                                modality_key, style_fig)
├── external_data/
│   ├── mUbiSiDa_data_2013_10_22.xlsx
│   ├── PSP_Ubiquitination_site_dataset.tsv
│   └── ubiquitination_sites.csv
├── outputs/                    ← all pipeline outputs written here
├── environment.yml
└── uv.lock
```

**Path convention:** Notebooks live in `notebooks/`. All file I/O uses relative paths `../outputs/` and `../external_data/`. The scripts directory is added to `sys.path` via `sys.path.append(str(Path().resolve().parent))` (adds repo root), so imports are `from scripts.pdbe_conservation_data_retrieval import ...` and `from scripts.pdbe_pisa_data_retrieval import ...`. README.md is consistent with this (`scripts/`, not `src/`).

---

## 3. Pipeline Overview — Six Steps

| Step | Notebook cell range | Input | Output dataframe | Entries |
|------|--------------------|----|------|-----|
| 1 — Broad retrieval | cells 8–15 | PDBe Solr API | `pdb_data` (dict) | run-dependent (last observed ~28,000+ PDB IDs) |
| 2 — First filtering | cells 16–21 | `pdb_data` | `df_pdbs_filtered__sharedligand_mw_ppi` | run-dependent (last observed ~10,200–10,300) |
| 3 — Data wrangling | cells 22–34 | above | same df (3 columns added/reformatted) | no change |
| 4 — Interface validation | cells 35–50 | above | `df_final` (single API pass at `min_residues=1`) | run-dependent |
| 5 — Annotation (8 sub-steps, 5.1–5.8) | cells 49–104 | `df_final` | `df_final` (columns added in-place); `df_final_with_conservation`, `df_final_with_pisa` (separate, Steps 5.7/5.8) | no change to `df_final` row count |
| 6 — Subsetting | cells 105–117 | `df_final` | `df_mglue`, `df_bivalent` (saved name; in-memory var is `df_protac`), `df_mhook` + UPS-pathway-filtered variants | varies |

> Entry counts above are illustrative from a prior run and will drift as the PDB grows; treat as approximate and re-derive from the notebook's own printed output, not from this table.

**Step 5 sub-step map** (cell anchors):

| Sub-step | Cell | What it does | Required for Step 6.1? |
|---|---|---|---|
| 5.1 | 49 | Ligand PDB frequency | Yes |
| 5.2 | 54 | P1/P2 role assignment, `interaction_type` | Yes |
| 5.3 | 55 | UniProt name mapping | No (informational) |
| 5.4 | (header mid-cell, at cell 62) | UPS pathway protein set (`ubi_uniprots`/`other_uniprots`) | Yes |
| 5.5 | 72 | Bound-molecule interaction retrieval (`bm_interaction_profile`) + covalent-bond assessment | **Yes — see critical note below** |
| 5.6 | 76 | Small molecule compound annotation (5 lookup tables) | No |
| 5.7 | 83 | PDBePISA protein–protein interface (optional, separate file) — also stores per-entity interface residues for 5.8 | No |
| 5.8 | 92 | Evolutionary conservation — protein–ligand and (optional) protein–protein layers (optional, separate file) | No |

**Critical — Step 5.5 is a hard dependency of Step 6.1, unlike 5.6/5.7/5.8.** Steps 5.7 (PISA) and 5.8 (conservation) are genuinely optional, computationally expensive, and produce separate output files (`df_final_with_pisa.pkl`, `df_final_with_conservation.pkl`) that do **not** feed back into `df_final` or Step 6. Step 5.5 is different: it writes `bm_interaction_profile` directly onto `df_final`, and its cell also defines `covalent_bm_ids()` / `row_has_covalent_bond()`, which Step 6.1 calls directly (`df_final[df_final.apply(row_has_covalent_bond, axis=1)]`). **Running Step 6.1 in a fresh kernel without first executing Step 5.5 raises `NameError: row_has_covalent_bond is not defined`.**

---

## 4. Key DataFrames and Their Lineage

```
pdb_data (dict)
  └─ df_pdbs_filtered__sharedligand_mw_ppi   (Step 2+3)
       └─ df_final          (Step 4, ONE API pass at min_residues=1; gains all Step 5 annotations)
            │
            │ [Step 6.1] filter_by_residue_contacts(df_final, MIN_RESIDUE_CONTACTS)
            ├──→ df_final_minres     (rows passing the threshold, CONTENTS pruned to the surviving contacts)
            │       └─ df_freq500, df_freq60  (ligand-frequency filtered)
            │            └─ df_freq60, minus covalent_pdb_ids
            │                 ├──→ df_mglue   (filter_by_weight, mglue_range)
            │                 └──→ df_protac  (filter_by_weight, protac_range) — saved as df_bivalent.csv/.pkl
            │
            └──→ df_below_minres     (remaining rows, returned UNMODIFIED)
                    └─ df_freq500_below, df_freq60_below
                         └─ df_below_noncov = df_freq60_below, minus covalent_pdb_ids
                              ├──→ df_higher_order_rescued (filter_higher_order, mglue_range)  → merged into df_mglue
                              └──→ df_below_strong (row_has_strong_single_residue_interaction)
                                       ├──→ df_strong_glue_rescued   (mglue_range)   → merged into df_mglue
                                       └──→ df_strong_protac_rescued (protac_range)  → merged into df_protac/df_bivalent

df_final  ──[row_has_covalent_bond, from Step 5.5]──→ df_covalent (in-memory only, never saved)
    └─ df_freq60_covalent (ligand-frequency filtered)
         └──→ df_mhook (filter_by_weight, mhook_range)

df_mglue, df_protac (df_bivalent), df_mhook
    └─[Step 6.1, filter_by_uniprot_set]──→ df_mglue_ubipathway, df_protac_ubipathway, df_mhook_ubipathway
```

**Important:** there is only ONE Step 4 API pass, at `min_residues=1` — the broadest threshold. Every stricter residue-contact dataset is re-derived in Step 6.1 from the `residueCounts` column, which already records the residue count of each (protein entity, `boundMoleculeId`) pair. `df_final_minres` is therefore fully annotated, and the old undecorated `df_raw_min2res` frame no longer exists.

All Step 5 annotations (`frequency_in_pdb`, `anchored_proteins_P1`, `interaction_type`, `ubi_uniprots`, `bm_interaction_profile`, etc.) are applied to **`df_final`** (the min-1-residue dataset). `filter_by_residue_contacts()` then prunes them to the surviving contacts, so `df_final_minres` carries all of them, consistently filtered.

**Molecular hooks are no longer derived from the below-threshold stream.** `df_mhook` is built from `df_covalent` — entries with at least one detected protein–ligand covalent bond, identified by `row_has_covalent_bond()` from `bm_interaction_profile` — independent of residue contact count. See §11i.

---

## 5. ID and Key Format Conventions — Read This First

These are the most common source of bugs when writing new code against this dataset.

### 5a. `entity_id` — integer or string depending on context

| Context | Type | Notes |
|---------|------|-------|
| PDBe API response | int (e.g. `4`) | Raw from Solr |
| Stored in `interacting_protein_entities_all` | **string** (`"4"`) | Explicitly cast via `str()` in `extract_unique_items()` |
| Keys in `protein_entity_to_uniprot_primary_valid_int_only` | **string** | |
| Keys in `residueCounts` / `residues_involvement` before the ` - ` delimiter | **string** | e.g. `"5 - bm1"` |
| `anchored_proteins_P1[key]['protein_entity']` value | **string** | `protein_entity_str.strip()` in `annotate_anchored_recruited_with_counts`. Consistent with every other entity-keyed dict in the pipeline. |
| Keys in `ubi_uniprots`, `other_uniprots` | string | |
| Keys inside `bm_interaction_profile[bm_id]["by_entity"]` and `["by_entity_residues"]` | string | |

**Rule of thumb:** Entity IDs are strings throughout — no `int()` casting anywhere. When reading entity IDs from `residueCounts` keys the code splits on `' - '` and strips the left part, keeping it as a string. The composite key for P1/P2 dicts uses that string entity ID directly.

### 5b. `boundMoleculeId` format

A `boundMoleculeId` looks like `bm1`, `bm2`, `bm3` — short sequential identifiers assigned by the PDBe Graph API to each physically distinct molecular instance in a structure. They carry **no information about the compound's CCD code** and are **only unique within a single PDB entry**: `bm1` in entry `8vl9` is completely unrelated to `bm1` in entry `9efv`. This per-entry uniqueness is why the composite key formats in section 5c are always required when storing or cross-referencing `boundMoleculeId` data.

### 5c. Composite key formats — two different formats are in use

| Key pattern | Separator | Example | Used in |
|-------------|-----------|---------|---------|
| `"entity_id - boundMoleculeId"` | ` - ` (space-dash-space) | `"5 - bm1"` | `residueCounts`, `residues_involvement`, `avg_binding_conservation_per_entity`, `max_binding_conservation_per_entity`, `highly_conserved_binding_residues_per_entity`, `detailed_conservation_data` (all Step 5.8 protein–ligand conservation columns) |
| `"protein_entity-boundMoleculeId"` | `-` (no spaces) | `"5-bm1"` | Keys in `anchored_proteins_P1` and `recruited_proteins_P2` dicts |

**PISA no longer produces a composite-key column.** The old `"entity(chain) - boundMoleculeId"` format (used by retired per-residue ASA/BSA columns) does not exist anymore — PISA-lite (Step 5.7) reports one representative protein–protein interface per structure, stored as scalar fields inside the `pisa_data` dict (keyed by metric name: `ip_area`, `ip_n_hbonds`, etc.), not per-residue or per-bm. The one per-residue structure PISA now does carry, `pisa_data["ip_residues_by_entity"]`, is keyed by **entity_id only** (not the composite key), since it lists the protein–protein interface residues of each entity in the single representative interface. See §6.

`bm_interaction_profile` (Step 5.5) uses its own two-level dict nesting instead of a composite string key: `{bm_id: {"by_entity": {entity_id: {...}}, "by_entity_residues": {entity_id: [...]},  ...}}`.

### 5d. `ligand_entity` vs `ccd_code` vs `boundMoleculeId`

| Term | Example | Level | Description |
|------|---------|-------|-------------|
| `ligand_entity` (or `ligand_entity_id`) | `"7"` | Entry-level entity | Integer-as-string. One per chemically unique ligand type in the entry. Key in `valid_shared_ligands` (confirmed) and `valid_shared_ligands_first_filter` (Step 2 candidates), `ligand_entity_to_id`. |
| `ccd_code` (or `ligand_id`) | `"EF2"` | Compound type | Three-letter Chemical Component ID. Shared across all PDB entries. Key in `frequency_in_pdb`, `valid_ligand_id_to_weight`. |
| `boundMoleculeId` | `"bm1"`, `"bm2"` | Instance | PDBe-assigned sequential ID per physical molecule copy in a structure. Contains no CCD information. **Unique only within one PDB entry** — the same label recurs across unrelated entries. Used in `residueCounts`, P1/P2 dicts, `bm_interaction_profile`. |

`valid_shared_ligands` (confirmed, post-Step 4) and `valid_shared_ligands_first_filter` (Step 2 candidates) both map `ligand_entity → ccd_code`. `boundMoleculeIds_filtered` maps `boundMoleculeId → ccd_code`. These operate at different levels — do not mix them as keys.

---

## 6. Complete Column Schema for `df_final_all`

### Provenance (Step 1)
| Column | Type | Notes |
|--------|------|-------|
| `pdb_id` | str | Four-letter PDB accession. Primary key. |
| `deposition_year` | int or "Unknown" | |
| `title` | str | |
| `citation_title` | str | |
| `citation_doi` | str | |
| `experimental_method` | list[str] | e.g. `["X-ray diffraction"]`. Stored as a list because some entries use multiple methods. |
| `resolution` | float or "Unknown" | Converted to float (with NaN for "Unknown") in Step 6.0, but only for `df_final_filtered_resolution` — `df_final` itself may still have "Unknown" strings at Step 6.1. |
| `assembly_num_component` | int | |
| `assembly_type` | list[str] or str | |

### Interaction topology (Steps 2–3)
| Column | Type | Notes |
|--------|------|-------|
| `interacting_protein_entities` | list[dict] | List of `{entity_id_A: entity_id_B}` dicts. One dict per validated protein–protein pair. |
| `interacting_protein_entities_all` | list[str] | Flat deduplicated list of all entity IDs as strings. First-seen order. |
| `protein_entity_to_chains_all` | dict | `{entity_id_str: struct_asym_id}` for ALL protein entities. |
| `protein_entity_to_chains_valid_int_only` | dict | Same, only interacting entities. Used by the PISA script (`fetch_pisa_interfaces`, `entity_chains_col` param) to resolve chain IDs. |
| `protein_entity_to_uniprot_all` | dict | `{entity_id_str: [accession, ...]}` — values are lists. |
| `protein_entity_to_uniprot_valid_int_only` | dict | Same, only interacting entities. Values are lists. |
| `protein_entity_to_uniprot_primary_valid_int_only` | dict | `{entity_id_str: accession_str}` — flattened to first accession only (Step 3). This is the canonical lookup used throughout Step 5. |
| `protein_entity_to_weight_all` | dict | `{entity_id_str: weight_Da}` |
| `protein_entity_to_weight_valid_int_only` | dict | Same, only interacting entities. |
| `ligand_entity_to_proteins_all` | dict | `{ligand_entity_id: [protein_entity_id, ...]}` |
| `ligand_entity_to_proteins_valid_int_only` | dict | Same, only ligands contacting ≥2 interacting proteins. |
| `valid_shared_ligands_first_filter` | dict | `{ligand_entity_id: ccd_code}` — Step 2 entity-level candidates (MW + PPI). Passed into Step 4 for CCD validation; preserved as immutable reference. |
| `valid_shared_ligands` | dict | `{ligand_entity_id: ccd_code}` — **confirmed** bridging ligands: subset of `valid_shared_ligands_first_filter` whose CCD appears in `boundMoleculeIds_filtered`. Set in Step 4 post-processing. Used by `frequency_in_pdb`, `valid_ligand_id_to_weight`, and Step 5.2. |
| `ligand_entity_to_id` | dict | `{ligand_entity_id: ccd_code}` for ALL ligands in entry. |
| `ligand_id_to_weight` | dict | `{ccd_code: weight_Da}` for ALL ligands in entry. |
| `annotated_ligand_of_interest` | dict | `{ligand_entity_id: ccd_code}` — reformatted from PDBe's "ligand of interest" flag (Step 3). |

### Interface validation (Step 4)
| Column | Type | Notes |
|--------|------|-------|
| `ligand_at_interface` | bool | True = at least one bridging `boundMoleculeId` confirmed. |
| `boundMoleculeIds_all` | dict | `{boundMoleculeId: ccd_code}` — all bm IDs, unfiltered. |
| `boundMoleculeIds_filtered` | dict | `{boundMoleculeId: ccd_code}` — only confirmed bridging instances. Iterated directly by Step 5.5's `fetch_bm_interactions_for_row`. |
| `residues_involvement` | dict | `{"entity_id - boundMoleculeId": [residue_labels]}`. Residue labels like `"99E"` = position 99, amino acid E. |
| `residueCounts` | dict | `{"entity_id - boundMoleculeId": int}` — count of residues that bound molecule contacts on that entity (per-bm, matches `len(residues_involvement[key])` after the cell-34 fix; see §16 Gotcha 8). |
| `valid_entity_sequences` | dict | `{entity_id_str: aa_sequence_str}` |
| `interacting_protein_entity_to_bm` | dict | `{entity_id_str: [boundMoleculeId, ...]}` — all contacts, before filtering. |
| `valid_interacting_protein_entity_to_bm` | dict | `{entity_id_str: [boundMoleculeId, ...]}` — only bridging contacts. |
| `valid_ligand_entity_to_id` | dict | `{ligand_entity_id: ccd_code}` — filtered subset. Added in Step 3/4 post-processing. |
| `valid_ligand_id_to_weight` | dict | `{ccd_code: weight_Da}` — filtered subset. |

### Biological annotation (Step 5)
| Column | Type | Notes |
|--------|------|-------|
| `primary_uniprot_accessions_valid_int_only_list` | list[str] | Flat list of primary UniProt accessions. Derived from `protein_entity_to_uniprot_primary_valid_int_only`. |
| `frequency_in_pdb` | dict | `{ccd_code: int}` — number of PDB entries per compound. `None` if API call failed. |
| `anchored_proteins_P1` | dict | Keyed `"{protein_entity_str}-{boundMoleculeId}"`. Values: `{protein_entity: str, boundMoleculeId: str, ligand_id: str, ligand_frequency: int|None, residue_count: int, uniprot: str|None}`. Represents the protein making more residue contacts with the bridging ligand — typically the E3 ligase adaptor. `protein_entity` is a **string** (see §5a). |
| `recruited_proteins_P2` | dict | Same structure as P1. For higher-order (4-body+) complexes this dict holds one entry per recruited protein. |
| `interaction_type` | dict | `{boundMoleculeId: label}`. Labels: `"ternary_3body"` (2 proteins) or `"higher_order_Nbody"` (e.g. `"higher_order_4body"` = 3 proteins + ligand). Used in Step 6.1 to rescue genuine higher-order glues into `df_mglue`. |
| `uniprot_names_valid_int_only` | dict | `{uniprot_accession: entry_name}` e.g. `"UBE2N_HUMAN"`. Falls back to accession if no mapping found. |
| `ubi_uniprots` | dict | `{entity_id_str: uniprot_accession}` for entities in UPS. Empty dict if none. |
| `other_uniprots` | dict | `{entity_id_str: uniprot_accession}` for non-UPS entities. |
| `bm_interaction_profile` | dict | `{bm_id: profile}` per confirmed bridging bound molecule (Step 5.5). Each **profile**: `by_entity` (`{entity_id_str: {interaction_type: count}}`); `by_entity_residues` (`{entity_id_str: [{author_residue_number, chem_comp_id, chain_id, interaction_types}]}`, interaction types deduplicated per residue); `water_contact_count` (int, HOH-mediated contacts); `unmapped_chains` (list, author chain IDs not resolved to a validated protein entity). `interaction_type` values come from five raw API sub-categories (`atom_atom`, `atom_plane`, `plane_plane`, `group_group`, `group_plane`) flattened together — includes `"covalent"` when a covalent protein–ligand bond is present (see §11i). |
| `compound_fragment_names` | list[str] or dict or None | Sorted fragment names for bridging compound (Step 5.6). `list[str]` for single-CCD rows, `{ccd_code: list[str]}` for multi-CCD. `None` if no data. |

### PISA protein–protein interface columns (Step 5.7 — optional, separate file `df_final_with_pisa.pkl`)

`fetch_pisa_interfaces()` + `classify_mechanism()` produce **five** columns. No full per-residue ASA/BSA tables are surfaced — PISA-lite does not expose ASA/BSA/solvation values per residue; see §11k. However, the **interface residue positions** are extracted (from the PISA-lite `molecules` array, residues with buried surface area > 0) and stored inside `pisa_data` as `ip_residues_by_entity` for the conservation step (5.8) to consume. Four scalars are kept flat for fast filtering; everything numeric lives in one dict:

| Column | Type | Notes |
|--------|------|-------|
| `pisa_fetch_status` | str | `"ok"` (interface found & classified), `"no_interface"` (fetched fine, no P1–P2 contact), `"not_found"` (HTTP 404), `"error"`, or `"pending"`. |
| `pisa_has_pp_contact` | bool | `True` ⇒ direct P1↔P2 interface exists; `False` ⇒ no direct contact. Primary structural discriminator. |
| `pisa_interface_significant` | bool | Added by `classify_mechanism`. `True` when interface area ≥ 200 Å² **and** p-value ≤ 0.5 (both tunable parameters). |
| `pisa_mechanism_call` | str | `"direct contact"`, `"weak/ambiguous contact"`, `"no contact"`, or `"no PISA data"`. |
| `pisa_data` | dict | `ip_area` (Å²), `ip_delta_g` (kcal/mol), `ip_solv_energy` (kcal/mol), `ip_p_value`, `ip_n_residues`, `ip_n_hbonds`, `ip_n_salt_bridges`, `ip_n_covalent`, `ip_n_disulfide`, `ip_n_vdw`, `ip_chains` (e.g. `"B / C"`), `ip_area_total`, `n_ip_interfaces`, `ip_residues_by_entity` (`{entity_id: [label_seq_id]}` — protein–protein interface residues per entity, consumed by Step 5.8), `assembly_n_interfaces`, `assembly_bsa_total`, `assembly_diss_energy`. Access as `row["pisa_data"]["ip_area"]` — there is no flat `pisa_ip_area` column on `df_final_with_pisa` itself; `binding_site_analysis.ipynb` expands the dict into flat columns at load time as a notebook-local convenience (see §15). |

`pisa_ip_n_covalent` / `pisa_ip_n_disulfide` count **protein–protein** crosslink bonds at the P1–P2 interface — they are unrelated to the protein–ligand covalent bond that defines a molecular hook (§11i). Do not use them as a hook indicator.

### Evolutionary conservation columns (Step 5.8 — optional, separate file `df_final_with_conservation.pkl`)

`PDBConservationRetriever.enrich_dataframe_with_conservation()` produces **up to ten** columns — six for the protein–ligand binding site (always produced) and four for the protein–protein interface (always present, but populated only when the PISA step 5.7 output is supplied via the `pisa_residues` argument; otherwise empty dicts). The protein–protein layer reuses the same per-(pdb, entity) conservation score map already fetched for the protein–ligand site, so it adds **no** extra API calls.

Protein–ligand binding-site columns:

| Column | Type | Notes |
|--------|------|-------|
| `conservation_data_available` | bool | True if conservation data was retrieved for at least one entity. |
| `entities_with_conservation` | dict | `{entity_id: [bm_ids]}` — entities for which conservation was successfully fetched. |
| `avg_binding_conservation_per_entity` | dict | `{"entity_id - bm_id": float \| None}` — mean conservation score across protein–ligand binding site residues. |
| `max_binding_conservation_per_entity` | dict | `{"entity_id - bm_id": float \| None}` — max conservation score. |
| `highly_conserved_binding_residues_per_entity` | dict | `{"entity_id - bm_id": int}` — count of protein–ligand binding site residues with conservation score ≥ 2. |
| `detailed_conservation_data` | dict | `{"entity_id - bm_id": {...full per-residue detail...}}`. |

Protein–protein interface columns (keyed by **entity_id only** — PISA reports one representative interface per structure):

| Column | Type | Notes |
|--------|------|-------|
| `avg_pp_conservation_per_entity` | dict | `{entity_id: float \| None}` — mean conservation score across the protein–protein interface residues of each entity. |
| `max_pp_conservation_per_entity` | dict | `{entity_id: float \| None}` — max conservation score across protein–protein interface residues. |
| `highly_conserved_pp_residues_per_entity` | dict | `{entity_id: int}` — count of protein–protein interface residues with conservation score ≥ 2. |
| `detailed_pp_conservation_data` | dict | `{entity_id: {...full per-residue detail...}}` for the protein–protein interface. |

---

## 7. External API Inventory

### 7a. PDBe Search (Solr) — Step 1
- **URL:** `https://www.ebi.ac.uk/pdbe/search/pdb/select`
- **Method:** GET with `fq` (filter query) list
- **Pagination:** `start` / `rows` parameters; stops when `docs` is empty
- **Compression:** `Accept-Encoding: gzip` header enabled
- **Filters in `FILTERS` constant:** 6 compound conditions
- **Fields in `FIELDS` constant:** 30+ fields
- **Data shape:** One Solr document = one entity within a PDB entry. Entry-level fields repeat across all entity documents for the same PDB ID.

### 7b. PDBe Graph API — binding sites (Step 4)
- **URL:** `https://www.ebi.ac.uk/pdbe/api/v2/pdb/entry/binding_sites/{pdb_id}/{entity_id}`
- **Method:** GET via persistent `session` with retry strategy
- **Response shape:** `{pdb_id: {sequence: str, data: [{accession, additionalData: {residueCount}, residues: [{additionalData: {boundMoleculeId}, startIndex, endIndex}]}]}}`. The API's `residueCount` is the accession-level total (summed over every copy of the CCD); the pipeline does **not** store it verbatim — it accumulates `len(residue_info)` per `boundMoleculeId` so the stored `residueCounts` is per bound molecule (§16 Gotcha 8).
- **Retry:** `urllib3.util.retry.Retry(total=7, backoff_factor=1, status_forcelist=[429,500,502,503,504], respect_retry_after_header=True)`
- **Threading:** `parallel_binding_site_filter(df, min_residues, max_workers=10)` — called explicitly with `max_workers=5`.
- **Called once,** at `min_residues=1` (→ `df_min1res`/`df_final`). This is the broadest threshold and a strict superset of every stricter one: a bound molecule bridging two entities with ≥ N residues each necessarily bridges them with ≥ 1. Stricter datasets are re-derived offline by Step 6.1's `filter_by_residue_contacts()` — see §17a.

### 7c. PDBe bound molecule interactions — Step 5.5
- **URL:** `https://www.ebi.ac.uk/pdbe/api/v2/pdb/bound_molecule_interactions/{pdb_id}/{bm_id}`
- **Method:** GET via the **same global `session`** created in Step 4 (no new session object)
- **Called for:** each `boundMoleculeId` in `boundMoleculeIds_filtered`
- **Response shape:** `{pdb_id: [{bm_id, composition: {ligands, connections}, interactions: [{begin, end, interactions: {atom_atom, atom_plane, plane_plane, group_group, group_plane}}]}]}`
- **Protein residue filter:** `AMINO_ACIDS` frozenset (20 standard + ~25 common modified residues, e.g. `MSE`, `SEP`, `TPO`, `PTR`)
- **HOH handling:** counted in `water_contact_count`, not stored as a per-entity interaction
- **Non-protein, non-water `chem_comp_id`:** silently skipped (ions, cofactors, other small molecules)
- **Chain→entity mapping:** built by reversing `protein_entity_to_chains_valid_int_only`; handles list-valued or comma-separated chain values for multi-chain entities (e.g. homodimers)
- **Threading:** `parallel_bm_interaction_fetch(df, max_workers=10)`, one task per row (not per bm_id); failures silently return `{}`
- **Covalent bond detection:** a `"covalent"` value appears under `atom_atom` for covalently bonded contacts (verified example: `5l6j` / `bm12`). `covalent_bm_ids()` and `row_has_covalent_bond()` are defined in this same cell and scan `bm_interaction_profile["by_entity"][entity]["covalent"] > 0`. **These two functions are a hard dependency of Step 6.1** (see §3 critical note).

### 7d. PDBe compound endpoints — Step 5.6
Four endpoints queried in parallel (4×N tasks for N unique CCD codes):

| Name | URL | Base path note |
|------|-----|---------------|
| `substructures` | `/v2/pdb/compound/substructures/{ccd}` | includes `pdb/` |
| `summary` | `/v2/pdb/compound/summary/{ccd}` | includes `pdb/` |
| `interactions` | `/v2/compound/interaction/{ccd}` | **no** `pdb/` |
| `similarity` | `/v2/compound/similarity/{ccd}` | **no** `pdb/` |

- **Threading:** `ThreadPoolExecutor(max_workers=20)`
- **Results dict:** `{ccd_code: {endpoint_name: data_or_None}}`
- **404 → `None`** (not an error); other exceptions → `None` silently

### 7e. PDBe compound frequency — Step 5.1
- **URL:** `https://www.ebi.ac.uk/pdbe/api/v2/pdb/compound/in_pdb/{ccd_code}`
- **Returns:** list of PDB IDs containing the compound; `len()` gives frequency
- **Caching:** `ligand_frequency_cache` dict (module-level, survives across runs in same kernel)

### 7f. UniProt REST API — Step 5.3 (name mapping)
- **URL:** `https://rest.uniprot.org/uniprotkb/accessions`
- **Method:** GET, `params={"accessions": ",".join(chunk)}`
- **Chunk size:** 200 accessions per request
- **Response:** `{results: [{primaryAccession, uniProtkbId}]}`

### 7g. UniProt REST API — Step 5.4 (UPS protein set)
- **URL:** `https://rest.uniprot.org/uniprotkb/search`
- **Pagination:** via `Link` header (`rel="next"` pattern), page size 500
- **Query:** `reviewed:true AND (keyword:"Ubl conjugation pathway" OR protein_name:"E3 ..." OR ...)`
- **Returns:** `ubi_uniprot_dict = {accession: recommended_full_name}` (~6,000 entries for all organisms; ~868 for human-only)

### 7h. PDBe PISA API (PISA-lite) — Step 5.7 (optional)
- **URL:** `https://www.ebi.ac.uk/pdbe/api/v2/pisa/interfaces/{pdb_id}/{assembly_id}` (default `assembly_id="1"`). **Note the `/v2/` and plural `interfaces`** — this is the current, only-supported PISA-lite endpoint. The legacy unversioned `/api/pisa/interfaces/...` endpoint returns byte-identical data and is deliberately not called (no dual-fetch).
- **Wrapped in:** `fetch_pisa_interfaces()` + `classify_mechanism()` (`scripts/pdbe_pisa_data_retrieval.py`)
- **Input columns used:** `pdb_id`, `protein_entity_to_chains_valid_int_only`; optionally `anchored_proteins_P1`/`recruited_proteins_P2` or `ubi_uniprots`/`other_uniprots` (via the role resolver — see §11l)
- **Default role resolver:** `roles_from_ubi_with_p1p2_fallback` — uses `ubi_uniprots`/`other_uniprots` when populated (handles multi-subunit E3s correctly), falls back to the residue-count P1/P2 heuristic otherwise. Two alternative resolvers (`roles_from_p1_p2`, `roles_from_ubi_split`) are available but not the default.
- **Output:** see §6 PISA table. No per-residue ASA/BSA tables, but the interface residue positions per entity are extracted into `pisa_data["ip_residues_by_entity"]` (from the `molecules` array, residues with buried surface area > 0); no chunked/cached execution (see §9).

### 7i. PDBe conservation API — Step 5.8 (optional)
- **URL:** `https://www.ebi.ac.uk/pdbe/api/v2/pdb/sequence_conservation/{pdb_id}/{entity_id}`
- **Wrapped in:** `PDBConservationRetriever` class (`scripts/pdbe_conservation_data_retrieval.py`)
- **Init params:** `max_workers=10, delay=0.06` (notebook call site uses these exact values)
- **Input columns used:** `pdb_id`, `valid_entity_sequences`, `residues_involvement`; plus an **optional** `pisa_residues` argument (`{pdb_id: {entity_id: [label_seq_id]}}`, built from the Step 5.7 PISA `ip_residues_by_entity`) that enables the protein–protein conservation layer. The protein–protein layer reuses the same fetched score map — no extra API calls.
- **Internal:** uses a `Semaphore(max_workers)` + a global rate-lock to enforce `delay` between *starts* of requests across all worker threads, on top of `ThreadPoolExecutor(max_workers)`; pre-fetches unique `(pdb_id, entity_id)` pairs before per-row processing to avoid duplicate calls for entities shared across rows.

---

## 8. Global State and Persistent Objects

These objects are created once and reused; new code must not re-create them blindly.

| Object | Created in | Type | Purpose |
|--------|-----------|------|---------|
| `session` | Step 4 (cell 38) | `requests.Session` | Shared across all binding-site API calls with retry adapter mounted. **Also reused directly (not re-created) by Step 5.5's `fetch_bm_interaction_profile`.** A *separate* session is created inside the PISA script via `make_session()` when Step 5.7 is run — it does not reuse the Step 4 `session` object by default, though one can be passed in explicitly. |
| `ligand_frequency_cache` | Step 5.1 (cell 54) | dict | `{ccd_code: int}`. Survives kernel restarts implicitly only if notebook is not re-run from scratch. |
| `ubi_uniprot_accessions` | Step 5.4 (cell ~74) | set | All UPS UniProt accessions. Used in Step 5.4 annotations and Step 6 pathway filtering (`filter_by_uniprot_set`). |
| `ubi_uniprot_dict` | Step 5.4 (cell ~69) | dict | `{accession: protein_full_name}`. Saved to `../outputs/ubi_uniprot_dict.json`. |
| `accession_to_entry_name` | Step 5.3 (cell 66) | dict | `{uniprot_accession: entry_name}`. Not saved to disk; re-fetched on re-run. |
| `compound_lookup` | Step 5.6 (cell 84) | dict | `{ccd_code: {endpoint: data}}`. Not saved to disk. |
| `covalent_bm_ids`, `row_has_covalent_bond` | Step 5.5 (cell 82) **and** `scripts/notebook_helpers.py` | functions | Defined in a notebook cell and also exported from the importable `scripts/notebook_helpers.py` with identical behaviour. Step 6.1 calls `row_has_covalent_bond` directly; importing from `scripts/notebook_helpers` avoids the fresh-kernel `NameError` (see §12, gotcha 12). |

---

## 9. Concurrency and Performance Patterns

- **Step 4** (binding site validation): `ThreadPoolExecutor(max_workers=5)` (explicit call-site override of the function's `max_workers=10` default), result ordering preserved via `results = [None] * len(df)` + `results[idx] = ...`
- **Step 5.5** (bound molecule interactions): `ThreadPoolExecutor(max_workers=10)`, one task per row (`parallel_bm_interaction_fetch`); reuses the global Step 4 `session`; failures silently return `{}`
- **Step 5.6** (compound annotation): `ThreadPoolExecutor(max_workers=20)` for 4×N tasks; failures silently become `None`
- **Step 5.7** (PISA): single-pass `ThreadPoolExecutor(max_workers=5)` inside `fetch_pisa_interfaces`. **No chunking and no persistent cache** (this differs from an earlier pipeline version that used `chunksize=100` + cache eviction). Each worker fetches one structure, parses it to a compact summary immediately, and discards the raw JSON — peak memory is bounded by `max_workers` concurrent raw responses, not by dataset size. An optional `max_response_mb` parameter (default 250 MB) skips pathologically large single responses.
- **Step 5.8** (conservation): internal threading inside `PDBConservationRetriever` (`max_workers=10`); `delay=0.06` s enforced via a semaphore + rate-lock across all worker threads, not a per-thread sleep

The global `session` (Step 4) uses `HTTPAdapter` with `Retry(total=7, backoff_factor=1, respect_retry_after_header=True)`. When extending code that makes PDBe calls outside the PISA script, reuse this session rather than calling `requests.get` directly. The PISA script's own `make_session()` uses `Retry(total=5, backoff_factor=0.5)` by default at its own call site in the notebook — a different, independently configured session.

---

## 10. Filtering Thresholds and Parameters (Current State)

| Parameter | Value | Variable name | Where used |
|-----------|-------|---------------|-----------|
| Min ligand MW for candidate selection | 150 Da | hardcoded in Step 2 | `filter_by_sharedligand_mw_ppi_loi` |
| Min protein weight | 2000 Da | hardcoded in Step 2 | `filter_by_sharedligand_mw_ppi_loi` |
| Min residue contacts (API pass) | 1 | `min_residues=1` | Step 4, → `df_final` |
| Min residue contacts (strict dataset) | 2 | `MIN_RESIDUE_CONTACTS` | Step 6.1, → `df_final_minres` (no API call) |
| Ligand PDB frequency — less restrictive | 500 | `lig_freq_threshold_500` | Step 6.1 |
| Ligand PDB frequency — more restrictive | 60 | `lig_freq_threshold_60` | Step 6.1, used for `df_mglue`/`df_protac` (`df_bivalent`)/`df_mhook` |
| Molecular glue MW range | 200–700 Da | `mglue_range = (200, 700)` | Step 6.1, → `df_mglue` |
| Bivalent molecule MW range | 700–1700 Da | `protac_range = (700, 1700)` | Step 6.1, → `df_protac` (saved as `df_bivalent`); UPS-filtered subset is `df_protac_ubipathway`. Variable name kept as `protac_range` internally — see §11h. |
| Molecular hook MW range | 200–1700 Da | `mhook_range = (200, 1700)` | Step 6.1, → `df_mhook` (applied to `df_freq60_covalent`, not the below-threshold stream — see §11i) |
| Strong single-residue rescue: π-type interaction types | `{"aromatic","FT","ET","OT","CARBONPI","DONORPI","AMIDERING"}` | `PI_ITYPES` | Step 6.1, `row_has_strong_single_residue_interaction` |
| Strong single-residue rescue: H-bond interaction types | `{"hbond","weak_hbond"}` | `HBOND_ITYPES` | Step 6.1, same function |
| Strong single-residue rescue: min H-bond count | 2 | `MIN_STRONG_HBONDS` | Step 6.1, same function |
| PISA significance: min interface area | 200 Å² | `min_area` param of `classify_mechanism` | Step 5.7 |
| PISA significance: max p-value | 0.5 | `max_p_value` param of `classify_mechanism` | Step 5.7 |

---

## 11. Known Edge Cases and Design Decisions

### 11a. Higher-order (4-body+) complexes
Some `boundMoleculeId` instances contact 3 proteins simultaneously (e.g. `9efv`, `9sv3`). These are correctly handled as follows:

- **Step 5.2 (`annotate_anchored_recruited_with_counts`):** The guard is `len(entity_counts) >= 2` (not `== 2`). P1 = protein with highest residue count; P2 = all remaining proteins. `interaction_type` is set to `"higher_order_4body"` (or `"higher_order_5body"` etc., via `f"higher_order_{n_proteins + 1}body"`).
- **Step 6.1 (rescue logic):** Higher-order entries that land in the below-threshold stream (because a P2 has only 1 residue contact) are detected by `filter_higher_order()` (checks `interaction_type` values starting with `"higher_order_"`) on `df_below_noncov` (the covalent-excluded below-threshold pool — see §11i), filtered by `mglue_range`, and merged into `df_mglue` via `pd.concat(...).drop_duplicates(subset="pdb_id")`.

### 11b. Multiple bridging ligands in one entry
An entry can have multiple `boundMoleculeId` instances, each bridging a different pair of proteins. Both `anchored_proteins_P1` and `recruited_proteins_P2` use composite keys `"{protein_entity}-{boundMoleculeId}"` to handle this; `bm_interaction_profile` is keyed directly by `bm_id` for the same reason. Never assume one entry = one bridging molecule.

### 11c. The Step 2 ambiguity — entity vs. instance
Step 2 works at the **ligand entity** level (same CCD code shared by two proteins). The decisive validation in Step 4 works at the **bound molecule instance** level (same physical copy contacts two proteins). Many Step 2 candidates fail Step 4 because they have separate copies of the same compound on each protein.

### 11d. `interacting_uniprot_ids` mutual check
Step 2 requires **mutual** PPI annotation: entity A's `interacting_uniprot_ids` must contain a UniProt ID from entity B, AND entity B's `interacting_uniprot_ids` must contain a UniProt ID from entity A. One-directional annotations are rejected. This is enforced in `filter_by_sharedligand_mw_ppi_loi`.

### 11e. `valid_shared_ligands` key direction
`valid_shared_ligands` maps `ligand_entity_id → ccd_code`. The Step 4 validation then re-validates these by checking the CCD code of each `boundMoleculeId` against `valid_shared_ligands.values()`. Do not accidentally invert this mapping.

### 11f. `residueCounts` values are the API's total per binding-site record, not per-residue
`residueCounts` is pulled from `binding_site["additionalData"]["residueCount"]` — this is a count for the entire binding site record, applied uniformly to all residues in that record. It is not computed by counting the `residue_info` list items.

### 11g. Entity IDs are strings everywhere, including inside P1/P2 dicts
`annotate_anchored_recruited_with_counts` strips (but does not cast) the entity ID from the `residueCounts` key, keeping it as a string. This is consistent with every other entity-keyed dict in the pipeline, which is why `uniprot_mapping.get(p1_entity)` (looking up `protein_entity_to_uniprot_primary_valid_int_only`, string-keyed) resolves correctly — string entity IDs throughout means no `int()`/`str()` mismatch at any lookup boundary.

### 11h. `df_bivalent` vs. `df_protac_ubipathway` naming
"PROTAC" (**P**roteolysis **T**argeting **C**himera) already encodes a degradation aim in its name, so a *broad* (non-UPS-filtered) dataset cannot accurately be called `df_protac` — at the broad stage, presence of a UPS-pathway protein hasn't yet been confirmed, so the complex may not be degradation-related at all. The broad 700–1700 Da modality is therefore named `df_bivalent` (a molecule-focused term — large bivalent/bifunctional molecules — that carries no functional claim). Only after UPS-pathway filtering, once a degradation-pathway protein is confirmed present, is the `protac` name used: `df_protac_ubipathway`. The same logic applies to `df_mglue` vs. `df_mglue_ubipathway` ("molecular glue" vs. "molecular glue degrader" — these terms are frequently conflated in the literature, but a glue does not necessarily target the UPS) and to `df_mhook` vs. `df_mhook_ubipathway`.

**Implementation note:** the underlying threshold variable `protac_range = (700, 1700)` and the in-memory DataFrame variable `df_protac` both keep their original names internally throughout Step 6.1's code (§10) — **only the saved `.csv`/`.pkl` files** produced from them were renamed (`df_protac.to_csv("../outputs/df_bivalent.csv")`, etc.). Do not assume `protac_range` or a variable literally named `df_protac` implies a degradation-pathway filter has been applied; check whether the downstream dataframe is the broad (saved as `df_bivalent`) or `_ubipathway` variant. **This split-naming (in-memory `df_protac` ↔ on-disk `df_bivalent`) is the single most common point of confusion when extending Step 6.1 or writing new notebooks that load from `outputs/` — see §16, gotcha 11.**

### 11i. Molecular hooks are defined by a covalent protein–ligand bond, not by residue count
Earlier pipeline versions approximated molecular hooks as the 1-residue-contact stream. This produced false positives: entries like `8bu9` (`bm5`) and `8bum` (`bm8`) each contact a single residue (ARG928, chain A) through strong, specific cation-π / donor-π interactions, but have no covalent bond — they are genuine glues/PROTACs that happen to bind through one high-quality residue, not hooks.

The current definition uses `row_has_covalent_bond()` (Step 5.5, §7c), which checks for a `"covalent"` count > 0 anywhere in `bm_interaction_profile[bm_id]["by_entity"][entity_id]`. `df_covalent = df_final[df_final.apply(row_has_covalent_bond, axis=1)]` is built directly from `df_final` (independent of residue count), then frequency- and weight-filtered into `df_mhook`. Covalent entries are explicitly excluded from the glue/PROTAC core sets (`df_mglue[~df_mglue["pdb_id"].isin(covalent_pdb_ids)]`) and from the 1-residue rescue pool, so they cannot be double-counted into both `df_mhook` and `df_mglue`/`df_protac`.

Verified example: `5l6j` / `bm12` has a `"covalent"` interaction type recorded under `atom_atom`.

### 11j. Strong single-residue rescue (1-residue entries with high-confidence contacts)
After covalent entries are routed to `df_mhook` (§11i), the remaining below-threshold stream (`df_below_noncov`) still contains genuine glues/PROTACs that bind through one residue via a strong, specific interaction rather than a covalent bond. `row_has_strong_single_residue_interaction()` flags any entry where a contacted entity shows at least one π-type interaction (`PI_ITYPES`, §10) or ≥ `MIN_STRONG_HBONDS` (2) hydrogen bonds (`HBOND_ITYPES`). Flagged entries are routed by molecular weight into `df_strong_glue_rescued` / `df_strong_protac_rescued` and merged into `df_mglue`/`df_protac`.

Verified examples: `8bu9` (`bm5`) and `8bum` (`bm8`), both ARG928/chain A, cation-π + donor-π. Both must land in `df_mglue` or `df_protac` (by weight), never `df_mhook`.

Below-threshold entries that are neither covalent, higher-order, nor strongly interacting (`df_below_excluded`) are left out of all three modality sets as low-confidence tangential contacts.

### 11k. PISA-lite exposes no per-residue ASA/BSA tables (but interface residue positions are extracted)
PDBe migrated PISA to "PISA-lite" (`/api/v2/pisa/interfaces/`). The legacy `/api/pisa/interfaces/` endpoint still resolves but now returns byte-identical PISA-lite data — there is no separate legacy schema anymore, and no per-residue **ASA/BSA/solvation-energy** values are surfaced as columns. Code or documentation referencing `asa_per_residue`, `bsa_per_residue`, `bsa_sum`, `solv_energy_sum`, or `n_matched_residues_total` describes a retired schema; these columns are not produced by the current pipeline. See §6 PISA table for the current (compact, dict-based) schema.

**What *is* available per residue:** the PISA-lite response does include a per-interface `molecules` array carrying, for each chain, the interface residue list (`residue_label_seq_ids` / `residue_seq_ids`) with per-residue `buried_surface_areas`. Step 5.7 uses this to record only the interface **residue positions** of each protein entity (those with buried surface area > 0) as `pisa_data["ip_residues_by_entity"]` (`{entity_id: [label_seq_id]}`). This is a list of positions, not the full ASA/BSA numeric tables — it exists specifically so Step 5.8 can score protein–protein interface conservation against the same residue numbering used by `residues_involvement` and the conservation API `index`. The numbering aligns because all three use 1-based entity-sequence positions (`label_seq_id`).

### 11l. PISA role resolver and why the default changed
The straightforward residue-count P1/P2 heuristic (`roles_from_p1_p2`) agrees with the biologically curated UPS membership (`ubi_uniprots`/`other_uniprots`) in only ~60% of entries — for multi-subunit E3s (e.g. CRBN + DDB1), whichever subunit happens to make more ligand contacts gets mislabelled P1, causing PISA to evaluate the wrong protein pair as the induced-proximity interface. The current default, `roles_from_ubi_with_p1p2_fallback`, uses `ubi_uniprots`/`other_uniprots` first (correctly grouping all UPS-system entities as anchor-side, regardless of contact count) and only falls back to the residue-count heuristic for entries with no UPS annotation at all.

---

## 12. Output File Inventory

All paths relative to repo root. Files in `outputs/`:

| File | Content | Produced by |
|------|---------|-------------|
| `df_final_all.csv` / `.pkl` | Master validated dataset | Step 5.6 |
| `df_min2rescontact.csv` / `.pkl` | Min-2-residue subset. File name is templated on `MIN_RESIDUE_CONTACTS` (`df_min{N}rescontact`); at the default `N=2` it is the canonical name the analysis notebooks load. | Step 6.1 |
| `df_1rescontact.csv` | Below-threshold subset. Named `df_1rescontact` at the default `N=2`; `df_below{N}rescontact` at any other threshold. | Step 6.1 |
| `df_min2rescontact_pdbfreqmax500.csv` | freq≤500, min2res (same name templating) | Step 6.1 |
| `df_min2rescontact_pdbfreqmax60.csv` | freq≤60, min2res (same name templating) | Step 6.1 |
| `df_1rescontact_pdbfreqmax500.csv` | freq≤500, below threshold | Step 6.1 |
| `df_1rescontact_pdbfreqmax60.csv` | freq≤60, below threshold | Step 6.1 |
| `df_mglue.csv` / `.pkl` | Molecular glues subset (broad) | Step 6.1 |
| `df_mglue_ubipathway.csv` / `.pkl` | Molecular glue degraders (glues + UPS filter) | Step 6.1 |
| `df_bivalent.csv` / `.pkl` | Bivalent molecules subset (broad; written from the in-memory `df_protac` variable / `protac_range` MW window, no degradation-aim claim — see §11h) | Step 6.1 |
| `df_protac_ubipathway.csv` / `.pkl` | PROTACs (bivalent + UPS filter) | Step 6.1 |
| `df_mhook.csv` / `.pkl` | Molecular hooks subset (broad; covalent-bond defined, §11i) | Step 6.1 |
| `df_mhook_ubipathway.csv` / `.pkl` | Hooks + UPS filter | Step 6.1 |
| `compound_fragments.csv` / `.pkl` | Fragment → SMILES/InChI/InChIKey | Step 5.6 |
| `compound_scaffolds.csv` / `.pkl` | CCD → Murcko scaffold | Step 5.6 |
| `compound_summary.csv` / `.pkl` | CCD → ~25 physchem + cross-links | Step 5.6 |
| `compound_interactions.csv` / `.pkl` | Long-format interaction fingerprints | Step 5.6 |
| `compound_similar_compounds.csv` / `.pkl` | Stereoisomers / scaffold / similarity | Step 5.6 |
| `compound_ligand_class.csv` / `.pkl` | CCD → chemical class (ClassyFire + PDBe cofactors + `compound_type`) | Step 5.6b |
| `ubi_uniprot_dict.json` | Accession → protein name for UPS | Step 5.4 |
| `ubi_uniprot_accessions.pkl` | Set of UPS accessions | Step 5.4 |
| `df_final_with_pisa.csv` / `.pkl` | df_final + 5 PISA columns | Step 5.7 |
| `df_final_with_conservation.csv` / `.pkl` | df_final + up to 10 conservation columns (6 protein–ligand + 4 protein–protein) | Step 5.8 |
| `accessible_ubi_sites.csv` | Per-target accessible ubi sites | `ubiquitination_analysis.ipynb` |

`df_covalent` (§11i) is an **in-memory-only intermediate** — it is never written to disk; if you need it, recompute via `df_final[df_final.apply(row_has_covalent_bond, axis=1)]` after Step 5.5 has run.

### Compound lookup table join patterns
```python
# Join compound_summary onto df_final by CCD code
ccd = df_final.loc[idx, "valid_ligand_entity_to_id"]  # {entity: ccd_code}
df_compound_summary.loc[list(ccd.values())]

# H-bond interactions for a specific compound
df_compound_interactions.query("ccd_code == 'EF2' and interaction_type == 'hbond'")

# Fragment descriptors for a row's fragment names
frag_names = df_final.loc[idx, "compound_fragment_names"] or []
df_fragments.loc[df_fragments.index.isin(frag_names)]

# Compounds sharing the same scaffold
df_similar_compounds.query("source_ccd == 'EF2' and relation == 'same_scaffold'")

# Chemical class of a row's bridging ligand(s) (Step 5.6b; keyed by ccd_code, not pdb_id)
ccd = df_final.loc[idx, "valid_ligand_entity_to_id"]  # {entity: ccd_code}
df_ligand_class.loc[list(ccd.values()), "ligand_class"]  # 'cofactor'/'lipid'/'saccharide'/...

# PISA interface area for a row, after loading df_final_with_pisa.pkl
row["pisa_data"].get("ip_area")   # not row["pisa_ip_area"] — that flat name only
                                   # exists after binding_site_analysis.ipynb's
                                   # load-time expansion, see §15

# Covalent bond check for a row (after Step 5.5 has populated bm_interaction_profile)
row_has_covalent_bond(row)        # bool
```

---

## 13. Python Environment

**Package manager:** `uv` (primary), Conda alternative (`environment.yml`)

**Key libraries and their roles:**

| Library | Role in pipeline |
|---------|-----------------|
| `pandas` | All DataFrames; dict columns stored as Python objects (not JSON) in pkl |
| `requests` | All HTTP calls; persistent `session` with retry in Step 4 |
| `urllib3` | Retry strategy via `urllib3.util.retry.Retry` |
| `concurrent.futures` | `ThreadPoolExecutor` in Steps 4, 5.5, 5.6, 5.7, and 5.8 |
| `numpy` | `np.nan` for missing resolution values |
| `matplotlib`, `seaborn` | In-notebook plots (frequency histogram in Step 5.1) |
| `ipywidgets` | Interactive subsetting widget in Step 6 |
| `pickle` | `.pkl` serialisation for all DataFrames and sets |
| `json` | `ubi_uniprot_dict.json`; `cross_links` field in `df_compound_summary` serialised as JSON string |
| `biopython` | Used in downstream analysis notebooks, not in the main pipeline |
| `networkx` | Used in `dataset_analysis.ipynb` only |
| `ipython` (`%autoreload`) | Used for hot-reloading scripts during development in Steps 5.7/5.8 |
| `plotly` | Used across all analysis notebooks (`dataset_analysis`, `binding_site_analysis`, `small_molecule_compound_analysis`, `ubiquitination_analysis`, `keyword_search_comparison`) for interactive visualisation |
| `sklearn` | `PCA`, `StandardScaler`, `MinMaxScaler` in `binding_site_analysis.ipynb` (Section 10 clustering) |

**Pickle format for DataFrames with dict columns:** All nested dict/list columns are stored as Python objects. Loading with `pd.read_pickle()` preserves them. Loading with `pd.read_csv()` turns them into strings — callers must `import ast; ast.literal_eval()` or `json.loads()` to recover the structure.

---

## 14. Validation Test Entries

**Primary — `8vl9`**: a classic ternary Molecular Glue Degrader complex, referenced throughout the main pipeline notebook (provenance, P1/P2 assignment, bound-molecule interaction profile spot-check) and as the canonical spot-check structure in `binding_site_analysis.ipynb`. Spot-check any new pipeline code with `df_final.loc[df_final["pdb_id"] == "8vl9"]`. P1 = E3 ligase adaptor (CRBN or VHL); P2 = recruited substrate.

**Higher-order edge cases — `9efv` and `9sv3`** (§11a): both contain a single `bm1` bridging three protein entities, producing a 4-body complex (`interaction_type = "higher_order_4body"`). Use these to validate the higher-order rescue logic and the P1/P2 assignment for entries with more than two proteins.

| Entry | `residueCounts` | Expected `interaction_type` | Routing |
|-------|----------------|-----------------------------|---------|
| `9efv` | `{"5 - bm1": 13, "9 - bm1": 1, "10 - bm1": 1}` | `{"bm1": "higher_order_4body"}` | rescued into `df_mglue` |
| `9sv3` | `{"3 - bm1": 1, "4 - bm1": 19, "5 - bm1": 14}` | `{"bm1": "higher_order_4body"}` | rescued into `df_mglue` |

**Covalent molecular hook edge case — `5l6j`** (§11i): `bm12` carries a `"covalent"` value under `atom_atom`. Use to validate `covalent_bm_ids()` / `row_has_covalent_bond()` and confirm routing into `df_mhook`, not `df_mglue`/`df_protac`.

**Strong single-residue rescue edge cases — `8bu9` and `8bum`** (§11j): both contact only ARG928/chain A on one protein side, via cation-π / donor-π interactions, no covalent bond. Use to validate that `row_has_strong_single_residue_interaction()` correctly rescues these into `df_mglue`/`df_protac` (by molecular weight) rather than leaving them excluded or misrouting them to `df_mhook`. The Step 6.1 cell itself prints a routing check for these two PDB IDs at the end of its output.

---

## 15. Downstream Notebook Contracts

| Notebook | Loads from `outputs/` | Assumes these columns present |
|----------|-----------------------|------------------------------|
| `dataset_analysis.ipynb` | `df_final_all.pkl`, `df_min2rescontact.pkl` (written by Step 6.1 at the default `MIN_RESIDUE_CONTACTS = 2`), `ubi_uniprot_accessions.pkl`, `df_mglue.pkl`, and the three `*_ubipathway.pkl` files. **Does not currently load `df_bivalent.pkl` or `df_mhook.pkl`** — those two `read_pickle` lines are commented out in the load cell (harmless; nothing downstream references the uncommented broad-set variables, but if re-enabled the path must be `df_bivalent.pkl`, not `df_protac.pkl`, for the broad set). | All Step 1–5 columns. P1/P2/`interaction_type` from Step 5.2. |
| `small_molecule_compound_analysis.ipynb` | `df_final_all.pkl`, the three `*_ubipathway.pkl` files, all five `compound_*.pkl` lookup tables | `valid_ligand_entity_to_id`, `compound_fragment_names`; compound tables indexed by `ccd_code` or `fragment_name` |
| `binding_site_analysis.ipynb` | The three `*_ubipathway.pkl` files (concatenated with a `modality` label into `df_ubi_labelled`); separately fetches or loads `df_final_with_pisa.pkl` for PISA columns (Section 5) and expands `pisa_data` into flat `pisa_ip_*` columns at load time — this flat-column convenience is local to this notebook, not a property of the saved file itself; optionally loads `df_final_with_conservation.pkl` for Section 7 | `residues_involvement`, `valid_entity_sequences`, `anchored_proteins_P1`, `recruited_proteins_P2`, `bm_interaction_profile`, `ubi_uniprots`/`other_uniprots` (Section 6 UPS/other grouping), `pisa_has_pp_contact`/`pisa_data` (Section 5, after the PISA merge), `avg_binding_conservation_per_entity` (Section 7, after the conservation merge); `avg_pp_conservation_per_entity`/`highly_conserved_pp_residues_per_entity` (Section 7.1 protein–protein interface conservation, joined on `pdb_id`+`entity_id`). **Does not use `bsa_sum`** — that column is retired; all interface-size references use `pisa_data["ip_area"]` / the locally expanded `pisa_ip_area`. Builds its per-site frame via `extract_site_descriptors` + `keep_only_bridging_sites` + `keep_low_frequency_sites` (§17); every per-site figure (e.g. Fig 4D) reads the cleaned frame. |
| `ubiquitination_analysis.ipynb` | `df_mglue_ubipathway.pkl`, `df_protac_ubipathway.pkl`, `df_mhook_ubipathway.pkl`; **optionally** `df_final_with_pisa.pkl` for the protein–protein interface residues used in the Section 7 accessibility exclusion (falls back to protein–ligand residues only if absent) | `ubi_uniprots`, `other_uniprots`, `protein_entity_to_uniprot_primary_valid_int_only`, `valid_entity_sequences`; `pisa_data["ip_residues_by_entity"]` (from `df_final_with_pisa.pkl`, matched on `pdb_id`+`entity_id`). Reconstructs its per-site frame via `extract_site_descriptors` + `keep_only_bridging_sites` + `keep_low_frequency_sites` (§17); the Section 7 accessibility classification and Fig 7's `tgt_data` depend on the cleaned frame, and `residue_count` is `len(residues)` (§16 Gotcha 8). |
| `keyword_search_comparison.ipynb` | `df_final_all.pkl` plus all six modality files (`df_mglue`, `df_mglue_ubipathway`, `df_bivalent`, `df_protac_ubipathway`, `df_mhook`, `df_mhook_ubipathway`), loaded defensively via a `load_pickle_if_exists()` helper that prints and skips any missing file rather than raising | `pdb_id` only at the comparison-logic level; treats the broad/`_ubipathway` split as two independent comparison targets (see its own §1, which mirrors the main notebook's Output File Reference framing of `df_bivalent` verbatim) |
| `custom_subsetting_examples.ipynb` | `df_final_all.pkl` | Any column; recipes are illustrative |

### 15a. Notebook presentation conventions

The analysis notebooks are written to read as *narrative + charts*, with the implementation kept out of the way:

- **Long code cells are collapsed by default.** Every code cell longer than 20 lines has its input hidden via cell metadata `metadata.jupyter.source_hidden = true` (JupyterLab's standard input-hiding flag; `metadata.collapsed = true` is also set for nbclassic compatibility). The cell still executes normally — only the source is folded away — and the reader expands it on demand. Short cells (≤ 20 lines) are left visible. When adding a new code cell that exceeds 20 lines, set the same metadata so the notebook stays consistent.
- **Because most code is hidden, every output must be self-documenting.** Each output-producing cell carries its explanation somewhere visible without expanding the code: a descriptive figure `title` (preferred for plots), and/or a short markdown caption immediately before a text/table output. Do not rely on an in-code comment to explain an output — comments are hidden along with the source. A fully code-free reading copy can be exported with `jupyter nbconvert --to html --no-input <notebook>.ipynb`.

---

## 16. Common Gotchas for New Code

1. **Never filter by `entity_id == 4` (int) against `interacting_protein_entities_all`** — that list contains strings. Use `str(entity_id)`.

2. **`frequency_in_pdb` maps CCD codes, not entity IDs.** It is built from confirmed `valid_shared_ligands` (post-Step 4), so it only contains frequencies for bridging ligands.

3. **`filter_by_weight` iterates over `frequency_in_pdb.items()` to get ligand IDs, then looks up weight in `valid_ligand_id_to_weight`.** This means it implicitly ignores ligands not in `valid_ligand_id_to_weight` — intended.

4. **`bm_interaction_profile` and `residues_involvement` use different residue numbering systems within their respective values** — `residues_involvement` labels are sequence-position-derived (`"99E"`), while `bm_interaction_profile["by_entity_residues"]` entries carry `author_residue_number` directly from the PDB author numbering. Don't assume these two numbers always agree for the same physical residue without checking.

5. **`df_final_minres` is a pruned frame, not a plain row-subset of `df_final`.** `filter_by_residue_contacts()` rewrites the bound-molecule- and entity-keyed dict columns, so a row in `df_final_minres` can have fewer bound molecules, fewer proteins and a different `interaction_type` label than the same `pdb_id` in `df_final`. Compare like with like: never join per-entity or per-`boundMoleculeId` values across the two frames. The companion `df_below_minres` is returned unmodified. (The old undecorated `df_raw_min2res` frame has been removed — see §17a.)

6. **`ubi_uniprots` values are plain strings (not lists).** `protein_entity_to_uniprot_primary_valid_int_only` already unwrapped lists in Step 3.

7. **`compound_summary` cross-links are stored as a JSON string** (`json.dumps(...)`) for CSV compatibility. Deserialise with `json.loads(row["cross_links"])` before use.

8. **`residueCounts` values are now per bound molecule (fixed), not the raw accession-level total.** The PDBe binding-site API reports `residueCount` grouped by ligand *accession* (CCD), i.e. summed over every physical copy of that CCD in the entity. The old pipeline stored that single inflated number against every `boundMoleculeId` sharing the CCD, so `residueCounts["<entity> - <bm>"]` did not match `len(residues_involvement["<entity> - <bm>"])`. Step 4 (pipeline cell 34) now accumulates `len(residue_info)` for the specific `boundMoleculeId`, so each stored count equals the number of residues that bound molecule actually contacts on that entity. Downstream site frames take the per-site residue count as `len(residues)` directly (see §17). When reading older pickles built before this fix, treat `residueCounts` as accession-level and recompute from `residues_involvement` if you need a per-bm count.

9. **`valid_shared_ligands` (confirmed) ≠ `valid_shared_ligands_first_filter` (Step 2).** `valid_shared_ligands_first_filter` is the raw Step 2 candidate set and may include non-bridging ligands. `valid_shared_ligands` is updated in Step 4 post-processing to only retain entities whose CCD was confirmed by `boundMoleculeIds_filtered`. Always use `valid_shared_ligands` for filtering and annotation.

10. **Multiple interacting pairs per entry.** `interacting_protein_entities` is a list of dicts, not a single dict. Entries with 3+ interacting proteins will have multiple pairs listed. `interacting_protein_entities_all` is the flat union of all entities across all pairs.

11. **The broad PROTAC/bivalent set has two different names depending on whether you're reading code or reading disk.** In Step 6.1's own code, the in-memory variable is `df_protac` and the threshold is `protac_range` — but it is saved to disk as `df_bivalent.csv`/`df_bivalent.pkl`. `pd.read_pickle("../outputs/df_protac.pkl")` will fail (no such file); use `df_bivalent.pkl`. The UPS-filtered variant keeps the `protac` name on both sides: `df_protac_ubipathway.pkl`. See §11h.

12. **Step 6.1 depends on Step 5.5 having already run in the kernel.** `row_has_covalent_bond` and `covalent_bm_ids` are defined in the Step 5.5 cell, not in an importable script. A fresh-kernel partial re-run that skips Step 5.5 and jumps to Step 6.1 raises `NameError`. Both functions are also exported from `scripts/notebook_helpers.py` with identical behaviour — importing from there avoids the fresh-kernel issue entirely.

13. **`pisa_data` is a nested dict, not flat columns.** On `df_final_with_pisa` itself there is no `pisa_ip_area` column — use `row["pisa_data"].get("ip_area")`. The flat `pisa_ip_*` names only exist inside `binding_site_analysis.ipynb`, which expands the dict at load time as a notebook-local convenience; don't assume that expansion has happened on a freshly loaded `df_final_with_pisa.pkl` in a new script.

14. **`pisa_ip_n_covalent` is not a molecular-hook indicator.** It counts protein–protein crosslink bonds at the PISA-detected P1–P2 interface, which is conceptually unrelated to the protein–ligand covalent bond that defines a hook. Use `row_has_covalent_bond()` (from `bm_interaction_profile`, §11i) for hook detection, not any PISA column.

15. **PISA columns require a separate load + merge.** `df_mglue`/`df_protac`/`df_mhook` loaded from the `*_ubipathway.pkl` files do not carry `pisa_data` or any other PISA column — those live only in `df_final_with_pisa.pkl` (Step 5.7, a separate file). Load it and `merge` on `pdb_id` before accessing PISA fields, as the Application Guide §C and `binding_site_analysis.ipynb` both do.

16. **`interaction_type` means two unrelated things depending on which table you're in.** On `df_final_all` (and everything derived from it), `interaction_type` is a per-boundMoleculeId **topology** dict, `{bm_id: "ternary_3body" | "higher_order_Nbody"}`, built in Step 5.2. On `df_compound_interactions` (the Step 5.6 companion table) and in `itype_long` / `bm_interaction_profile` (Figure 4's source), `interaction_type` is an **atomic contact type** (hydrophobic, hbond, vdw, ...). Same column name, two different levels, no relationship between them. Grepping for "interaction_type" across the project will surface both; check which frame you're in before trusting a hit. See §19 for the topology one's own gotcha (cofactor contamination).

---

## 17. Per-Site Frame Construction and the Ride-Along Ligand Filters

Two analysis notebooks (`binding_site_analysis.ipynb` and `ubiquitination_analysis.ipynb`) flatten the entry-level dataframes into a **per-site frame** with `extract_site_descriptors(df, modality_label=...)`, producing one row per `(protein entity, bound molecule)` contact surface. The columns are `pdb_id, entity_id, uniprot_id, protein_name, role, bound_molecule_id, ligand_id, residues, residue_count, sequence, chain_ids, modality`. `role` is UPS-membership-derived (§not P1/P2 rank), and `residue_count` is now `len(residues)` for that bound molecule (not the accession-level total — see §16 Gotcha 8).

### 17a. Why a residual ligand filter is needed

The entry-level frequency filter (pipeline cell 104) works at the **entry** level: an entry is kept if *any* of its ligands is rare. So an entry retained for a genuine bridging ligand (e.g. a glue) still carries its common cofactors (ADP, ATP, HEM, …) in `residues_involvement` / `boundMoleculeIds_filtered`. When `extract_site_descriptors` explodes the entry into per-site rows it emits those cofactor sites too, and they inherit the entry's modality label. Left unfiltered, the site frame mixes true bridging ligands with incidental single-pocket cofactors, which distorts any per-site statistic (Fig 4D ligand-site size, Fig 6B conservation-by-modality, and the ubiquitination accessibility classification behind Fig 7).

### 17b. Two independent filters clean the site frame

The per-site frame is cleaned by **two independent filters** applied to the combined frame (then re-split by modality). They catch different failure modes, so both are run; order does not affect the result (bridging-first by convention):

1. **`keep_only_bridging_sites(site_df, key="entity_id")`** — the structural correctness guard. Retains sites whose bound molecule contacts ≥ 2 distinct proteins *within the same PDB entry*, re-applying ProxiPDB's instance-level bridging test at the per-site level. On clean current data it removes nothing, but it protects against non-bridging rows if upstream data changes (a re-run with different `min_residues`, a future PDBe change). **The default key is `entity_id`, which keeps homodimers** — two chains of the same protein modelled as two entities count as bridging two proteins and are retained. Pass `key="uniprot_id"` to switch to biological identity instead, which treats two chains of the same protein as one and so *excludes* homodimer-only bridges. Homodimers are kept by default.

2. **`keep_low_frequency_sites(site_df, freq_lookup, threshold=60)`** — the chemical-relevance filter, and the one that actually removes the residual ADP contamination. The bridging test cannot remove promiscuous cofactors, because a cofactor like ADP can genuinely bridge two proteins in an entry and so passes the bridging test. This filter instead drops sites whose `ligand_id` is a high-frequency PDB compound, using the **same per-ligand PDB-frequency criterion the pipeline uses for modality assignment** (`lig_freq_threshold = 60`). Sites whose ligand has no frequency record are kept (conservative) but printed for inspection.

`freq_lookup` is built once via `build_ligand_frequency_lookup(entry_df)` from the entry-level frame(s) that carry `frequency_in_pdb` (each value is `{ccd: freq}`), collapsed to a global max per CCD:

```python
freq_lookup = {}
for d in entry_df["frequency_in_pdb"].dropna():
    for ccd, f in (d or {}).items():
        if f is not None:
            freq_lookup[ccd] = max(freq_lookup.get(ccd, 0), f)
```

In `binding_site_analysis.ipynb` the entry frame is `df_ubi_labelled` (already in scope). In `ubiquitination_analysis.ipynb` there is no `df_ubi_labelled`, so the lookup is built from `pd.concat([df_mglue_ubi, df_protac_ubi, df_mhook_ubi])`, which carries the same `frequency_in_pdb` column. After both filters, the common-cofactor sanity check (`ligand_id` in ADP/ATP/GTP/GDP/NAD/FAD/HEM/…) should print none; any common cofactor that still survives is a genuine rare bridging case and should be inspected individually rather than blanket-dropped.

### 17c. Which notebooks apply the filters, which are safe

- **`binding_site_analysis.ipynb`** and **`ubiquitination_analysis.ipynb`** build from `extract_site_descriptors` and explode `residues_involvement`, so both apply `keep_only_bridging_sites` + `keep_low_frequency_sites`. Figure 4D and Figure 7 depend on the cleaned frames. In the ubiquitination notebook `extract_site_descriptors` and both filters are defined inline (cell 5), not imported.
- **`dataset_analysis.ipynb`** and **`small_molecule_compound_analysis.ipynb`** are **safe**: they build from `valid_ligand_entity_to_id` / `e3_df` at the entry/pair level and do not explode `residues_involvement`. (Still worth confirming ADP is not in `ccds_all` in the compound notebook.)

### 17d. Effect on manuscript numbers

Only the per-site tick-label counts (`n` on Fig 4D / Fig 6B) and the site-size / accessibility distributions change. The funnel, mechanism, E3, and compound counts come from entry-level frames and are unaffected.

---

## 17a. `filter_by_residue_contacts()` — Residue-Contact Filtering

Defined in the Step 6.1 parameter/function cell, alongside the other subsetting helpers.

```python
df_pass, df_below = filter_by_residue_contacts(df, min_residues, require_all_entities=False)
```

**What it does.** Splits `df` at a minimum residue-contact threshold and, for the passing
rows, rewrites the *contents* of the bound-molecule- and entity-keyed dict columns so that
every protein still represented contacts the bridging ligand with at least `min_residues`
residues. It is a content-level filter, not a row mask.

**Why no API call.** Step 4 runs one pass at `min_residues=1`, the broadest threshold and a
strict superset of every stricter one. `residueCounts` records the residue count of each
`"<entity_id> - <bmID>"` pair, so any higher threshold is a re-count of that column. The
function reproduces the output of a real `check_binding_sites_get_info(min_residues=N)` pass
exactly, for the Step 4 columns, at any `N`.

**Retention rule.** A bound molecule is kept when **at least two** protein entities each
contact it with ≥ `min_residues` residues. Entities below the threshold are *removed from the
row's contents* but do not disqualify the bound molecule — this matches the original two-pass
behaviour and preserves the higher-order rescue path in sub-step 3. Pass
`require_all_entities=True` for the stricter reading, in which any sub-threshold contact
discards the whole bound molecule.

**Columns rewritten**, grouped by the rule applied (the groups are module-level tuples in the
same cell, so a customised schema can be accommodated by editing them; absent columns are
skipped):

| Group | Columns |
|---|---|
| `PAIR_KEYED_COLUMNS` — `{"<entity> - <bm>": ...}` | `residues_involvement`, `residueCounts`, `avg_binding_conservation_per_entity`, `max_binding_conservation_per_entity`, `highly_conserved_binding_residues_per_entity`, `detailed_conservation_data` |
| `BM_KEYED_COLUMNS` — `{"<bm>": ...}` | `boundMoleculeIds_filtered`, `bm_interaction_profile` |
| `ENTITY_KEYED_COLUMNS` — `{"<entity>": ...}` | `valid_entity_sequences`, `protein_entity_to_chains_valid_int_only`, `protein_entity_to_uniprot_valid_int_only`, `protein_entity_to_uniprot_primary_valid_int_only`, `protein_entity_to_weight_valid_int_only`, `ubi_uniprots`, `other_uniprots`, and the four `*_pp_conservation*` columns |
| `ENTITY_TO_BM_COLUMNS` — `{"<entity>": [bm, ...]}` | `valid_interacting_protein_entity_to_bm`, `entities_with_conservation` |
| `CCD_KEYED_COLUMNS` — `{"<ccd>": ...}` | `frequency_in_pdb`, `valid_ligand_id_to_weight` |
| `LIGAND_ENTITY_KEYED_COLUMNS` — `{"<ligand_entity>": ccd}` | `valid_shared_ligands`, `valid_ligand_entity_to_id` |

Handled by dedicated rules rather than a group:

- `anchored_proteins_P1` / `recruited_proteins_P2` — filtered on the stored `boundMoleculeId`
  and `protein_entity` fields, so the `"<entity>-<bm>"` key format is never parsed. **P1 is
  always retained** whenever its bound molecule survives, because P1 is the highest-count
  entity and at least two entities clear the threshold.
- `interaction_type` — **recomputed**, not filtered. Dropping a sub-threshold protein can turn
  a `higher_order_4body` complex back into a `ternary_3body` one; leaving the Step 5.2 label in
  place would make it stale.
- `bm_interaction_profile` — inner `by_entity` and `by_entity_residues` maps are restricted to
  surviving entities; scalars such as `water_contact_count` are untouched.
- `pisa_data["ip_residues_by_entity"]` — restricted to surviving entities; all other
  `pisa_data` fields are untouched.
- `interacting_protein_entities` (pairs are kept only when both entities survive),
  `interacting_protein_entities_all`, `primary_uniprot_accessions_valid_int_only_list`
  (rebuilt from the pruned primary-accession map) and `uniprot_names_valid_int_only`.

**Deliberately untouched:** `boundMoleculeIds_all`, `interacting_protein_entity_to_bm`,
`valid_shared_ligands_first_filter`, `ligand_entity_to_id`, `ligand_id_to_weight`,
`annotated_ligand_of_interest` and every `*_all` column — these are immutable provenance
references.

**`df_below` is returned unmodified.** Sub-step 3's rescue paths read its original
annotations, in particular the pre-filter `interaction_type` used by `filter_higher_order()`.

**Customising the threshold.** `MIN_RESIDUE_CONTACTS` at the top of the Step 6.1 cell drives
the split and the output file names (`df_min{N}rescontact*`). At the default `N=2` the names
are exactly those the analysis notebooks load; at any other value the notebook writes
differently-named files and the downstream notebooks must be pointed at them.

---

## 18. Publication Figure System

Publication figures for the manuscript are generated by self-contained cells added at the **end** of the four analysis notebooks, using one shared style module.

- **`scripts/plot_style.py`** defines the shared publication style, imported once at the top of each analysis notebook. Key exports: `apply_style()` (sets matplotlib rcParams — safe to call repeatedly, non-destructive), `PROXI_COLORS` (Okabe–Ito-derived colour-blind-safe palette, plus `darkviolet` for mechanism classification), `MODALITY_COLORS` (fixed per-modality colours — the same colour for a modality in every figure: glue = blue, PROTAC = orange, hook = green), `MODALITY_COLORS_LIGHT` (a lighter tint of each, derived from `MODALITY_COLORS` via the `_lighten()` helper so the two can never drift out of sync — used for a second "shade" within one modality, e.g. P1 vs P2), `METHOD_COLORS` (experimental-method palette, deliberately disjoint from `MODALITY_COLORS` so a colour never means two different things across figures), `modality_key(label)` (normalises a plural/display label like `"Molecular Glues"` to its dict key), `MECHANISM_COLORS` + `MECHANISM_ALPHA` (PISA mechanism-call colours — `"direct contact"` and `"weak/ambiguous contact"` deliberately share one base colour, `darkviolet`, distinguished only by alpha, since the two differ by where a tunable significance cutoff falls, not by an unrelated hue), `cm(width_mm, height_mm)` (mm → inches figsize helper; JCheminform single column 85 mm, double column 170 mm), `save_fig(fig, path_stem, formats=("pdf","png"))` (multi-format save, `pdf.fonttype = 42` so text stays editable), `panel_label(ax, "A")` (bold panel labels above the top-left corner), and `style_fig(fig, height=None)` (Plotly layout styling for the notebooks' own interactive exploratory charts, not the static publication figures). The import cell adds `scripts/` to `sys.path` regardless of the notebook's working directory.
- **`MODALITY_COLORS_LIGHT` / `METHOD_COLORS` / `modality_key()` / `style_fig()` used to live in a separate top-of-notebook cell in `dataset_analysis.ipynb`** (a "shared modality palette & figure styling" cell, used by its own interactive Plotly charts). That cell defined its own, different colour palette (teal-green/orange/purple), which silently shadowed `plot_style.py`'s `MODALITY_COLORS` for every chart in that notebook and was the root cause of a colour-mismatch bug in Figure 2 panel B. The cell has been deleted and all four names migrated into `plot_style.py` itself, so there is now exactly one definition of the modality palette for the whole project, executable or exploratory.
- **Figure output location: `../outputs/figures/`, not `figures/` inside `notebooks/`.** Each analysis notebook's import cell no longer calls `os.makedirs("figures", exist_ok=True)` — `save_fig()` already creates its own target directory from the path it's given, so the notebook-local `figures/` folder some earlier drafts produced was both redundant and in the wrong place. All `save_fig(...)` calls and their `print("wrote ...")` confirmations use `"../outputs/figures/fig*_*"`.
- **Figure placement:** the import cell goes at the top of all four analysis notebooks; Figure 2 → `dataset_analysis`; Figures 3, 4, 6 → `binding_site_analysis` (in that order); Figure 5 → `small_molecule_compound_analysis`; Figure 7 → `ubiquitination_analysis`. Figure 1 (funnel) is drawn by hand. Figure 4's panels C and D are swapped relative to their original build order (population-level residue-count violin now C, the single-example 8vl9 residue-level profile now D), so a per-site/entry-level view precedes the illustrative worked example.
- **No hardcoded statistics.** Each figure cell derives its numbers from a frame the notebook already builds (e.g. Fig 4 from `itype_long`; Fig 5B from `df_compliance_mod`; Fig 6C from `full_df_final`). The cells find these frames in scope only after a full top-to-bottom run; running out of order can leave a source frame undefined. Every cell degrades gracefully — a missing column prints a placeholder rather than crashing.
- **Bugfix dependency (§17):** Fig 4D (ligand-site size) and Fig 7 (ubiquitination accessibility) read the per-site frame, so they depend on `keep_only_bridging_sites` + `keep_low_frequency_sites` having cleaned the ride-along cofactor sites and on the per-bm `residue_count` fix.

---

## 19. Protein-Partner Topology and Ligand Chemical Classification

Two related, initially-surprising findings came out of trying to answer a simple-sounding
manuscript question — "how many entries involve exactly two protein partners, and how many
involve more" — using `df_all["interaction_type"]` (the topology dict, §16 Gotcha; not the
atomic-contact-type column of the same name elsewhere).

### 19a. The naive topology count is dominated by cofactor false positives

`interaction_type`'s bmIds are restricted to `valid_shared_ligands`, which only enforces the
**bridging test** (contacts ≥2 protein entities) — it is built at Step 5.2, before any
ligand-frequency filtering. A promiscuous cofactor (ADP, ATP, a membrane lipid) can genuinely
touch 3+ protein chains in a symmetric oligomer or crystal packing without being a designed
higher-order induced-proximity event. A first, naive per-entry classification (any bridging
molecule higher-order ⇒ entry is higher-order, mirroring Step 6's own `is_higher_order_row`
convention) gave, across the full validated dataset (n=8,899):

```
exactly two protein partners          7,305  (82.1%)
higher-order (>2 protein partners)    1,594  (17.9%)
```

Restricting to bridging molecules whose ligand has `frequency_in_pdb <= 60` (the same threshold
used for modality assignment) — i.e. dropping bmIds whose ligand is a common cofactor — gives a
completely different picture:

```
exactly two protein partners                3,296  (37.0%)
higher-order (>2 protein partners)             549  ( 6.2%)
no low-frequency bridging molecule           5,054  (56.8%)
```

**56.8% of the full validated dataset has no bridging ligand at all once common
lipids/cofactors are excluded** — its sole basis for ProxiPDB membership is a promiscuous
cofactor, most often a structural membrane lipid (CLA, BCR, CDL, SPH, MYR, 3PE, PC1, PLM, LHG,
LMG, LMT dominate the dropped-ligand list) rather than a nucleotide cofactor (ATP, GTP also
present but smaller contributors). This makes sense given the database's scope: it validates any
entry where a single ligand bridges ≥2 proteins anywhere in the PDB, not just designed
degraders/glues, and cryo-EM membrane-protein structures are lipid-rich by nature. It is a real
property of casting a wide net, not a pipeline bug, but a naive two-vs-more statistic reported
without this correction is materially misleading.

### 19b. `frequency_in_pdb` answers "is this drug-like", not "is this a natural glue"

The frequency correction is a defensible proxy for filtering toward drug-like glue candidates,
but it cannot distinguish "this is a boring crystallization additive" from "this is a genuine
natural glue" (e.g. cardiolipin bridging respiratory-supercomplex subunits) — both are common,
non-drug-like ligands by the same metric. That distinction needs a **chemical**, not a
popularity-based, classification: hence `compound_ligand_class` (Step 5.6b, §12), built from
ClassyFire (structural taxonomy, queried by InChIKey — already present in `compound_summary`)
and PDBe's curated cofactor list (a single, unparameterised API call: 27 CoFactor-database
classes; enzyme-cofactor scoped, so ATP/GTP may be absent — covered by ClassyFire instead), plus
`compound_type` for saccharides. `ligand_class` is an **annotation, not a filter**: cross-tabulate
it against the topology classification (dataset_analysis.ipynb, after the topology diagnostic)
to find natural-glue candidates directly — non-drug-like chemistry (lipid/cofactor) that
nonetheless bridges >2 proteins.

### 19c. Where the diagnostic and annotation code live

- **Topology diagnostic + frequency correction:** `dataset_analysis.ipynb`, inserted after the
  "Key Numbers at a Glance" cell. Classifies each entry via `interaction_type` +
  `boundMoleculeIds_filtered` + `frequency_in_pdb`, reporting the naive count, the
  cofactor-corrected count, which ligands drove the correction (with per-ligand instance count,
  distinct-entry count, and `frequency_in_pdb` value shown together, not just one number), and
  the corrected higher-order entries' N-body sub-breakdown.
- **`compound_ligand_class` fetch:** main pipeline notebook, Step 5.6b (after Step 5.6, before
  Step 5.7's markdown) — depends only on `compound_summary`'s `inchikey` column, so it belongs in
  the compound-annotation block, not appended after PISA. ClassyFire is rate-limited to ~10 GET/s
  (`max_workers=5`, deliberately lower than Step 5.6's PDBe fetches); a 404 means "not yet
  classified", not a fetch error.
- **`compound_ligand_class` analysis + cross-tab:** `dataset_analysis.ipynb`, immediately after
  the topology diagnostic.

### 19d. Murcko-scaffold count tie-break (unrelated bug, found the same week)

`small_molecule_compound_analysis.ipynb`'s scaffold-assignment cell picked one representative
CCD per entry via `list(set(valid_lig_dict.values()))` — Python's `set` iteration order for
strings is randomized per-process, so which CCD "won" the tie-break when an entry had several
candidates (only some with scaffold data) varied between kernel restarts (1,059 vs. 1,079
distinct scaffolds observed from identical underlying data before the fix). Changed to
`sorted(set(valid_lig_dict.values()))` for a deterministic tie-break; confirmed fixed (single
stable output block across re-execution, versus 2–4 divergent blocks before). Current confirmed
count: 1,100 distinct Murcko scaffolds.

---

## 20. Unit Test Suite

**Added:** a focused pytest suite targeting the pure-logic layer of the pipeline.

### Structure

```
tests/
  conftest.py              # Shared fixtures (sample DataFrames, mock profiles)
  test_pisa_logic.py       # 50 tests for pdbe_pisa_data_retrieval.py helpers
  test_conservation.py     # 25 tests for PDBConservationRetriever parsing
  test_plot_style.py       # 12 tests for plot_style.py utilities
  test_notebook_helpers.py # 28 tests for extracted notebook filtering logic
```

**Total: 115 tests, < 1 second runtime, zero network calls.**

### What is tested

Layer 1 — deterministic pure-logic functions in `scripts/`:
- `_norm_chain`, `parse_entity_to_chains`, `_interface_sides`, `_classify_interface`, `_interface_metrics`, `_seq_ids_from_molecules`, `_seq_ids_from_bonds`, `_build_chain_maps`, `_empty_summary`, `roles_from_p1_p2`, `roles_from_ubi_split`, `roles_from_ubi_with_p1p2_fallback`
- `PDBConservationRetriever.parse_valid_entities`, `parse_binding_sites`, `extract_residue_number`, `parse_pp_residues`, `calculate_binding_site_conservation`
- `cm`, `modality_key`, `_lighten`

Layer 2 — notebook filtering/validation logic, extracted to `scripts/notebook_helpers.py`:
- `filter_by_weight`, `filter_by_ligand_frequency`, `filter_by_uniprot_set`, `filter_by_residue_contacts`, `surviving_contacts`, `is_higher_order_row`, `filter_higher_order`, `row_has_strong_single_residue_interaction`, `covalent_bm_ids`, `row_has_covalent_bond`
- Boundary conditions at MW cutoffs (200/700/1700 Da) and residue-count thresholds

### What is NOT tested (deliberate)

- Network-dependent functions (`fetch_pisa_interfaces`, `fetch_score_map`, `fetch_bm_interaction_profile`, UniProt API callers)
- Plotting side effects (`apply_style`, `save_fig`)
- Dataframe row counts or specific data values
- Notebook orchestration cells

### Dependencies added

`pytest>=7.0` and `pytest-mock>=3.10` added to `[project.dependencies]` and `[dependency-groups].dev` in `pyproject.toml`. No new runtime dependencies.

### Mocking strategy

**No HTTP-level mocking is used.** Tests exercise pure functions directly with plain `assert` statements and `pytest` fixtures. Network-dependent code is tested by running the pipeline notebooks themselves. This keeps the test suite minimal and avoids fixture bloat.

### Extraction note

The notebook-scoped functions (`filter_by_weight`, `row_has_covalent_bond`, etc.) were extracted into `scripts/notebook_helpers.py`. This is **additive** — the notebook cells still define the same names at runtime, so existing notebook code continues to work unchanged. The extraction makes the logic unit-testable without modifying the pipeline behaviour.
