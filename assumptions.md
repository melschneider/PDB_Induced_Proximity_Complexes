# Assumptions — ProxiPDB (PDB Induced Proximity Ternary Complexes)

This file captures every structural, naming, API, and design assumption in the project. Read it before writing any new code touching the pipeline or its outputs.

**Schema version 1.1.** Two renames landed in v1.1 and change how every frame is read:
`interaction_type` → `bridging_topology` on `df_final_all`, and every position-bearing column
carries an explicit numbering-frame suffix. §25 is the authoritative description; §5c, §6, §11m
and §17a have been updated to match. A v1.0 build cannot be read with v1.1
code and raises if a frame carries both generations.

**v1.2 is additive.** It changes what the database *contains* (§32) and adds columns —
`pair_provenance` (Step 2/2b), `by_entity_ligand_atoms` inside `bm_interaction_profile` (Step 5.5)
and the `moa_*` mechanism columns (Step 5.5b) — but renames nothing at first. A later v1.2 revision
re-split the weight-defined glue and bivalent frames by the mechanism call (§11h box, §33e). The
`df_mglue*` frames became `df_small_glues` / `df_large_glues`; the bivalent frames kept their
names (§33b).

---

## 1. Project Purpose in One Paragraph

A Jupyter-based pipeline that mines the PDB for **induced-proximity ternary complexes** — structures where a single small-molecule ligand physically bridges two distinct protein chains (the core mechanism of molecular glue degraders and PROTACs). The pipeline runs through six sequential steps: broad PDB retrieval → metadata filtering → data wrangling → structural interface validation (the decisive step) → biological annotation & enrichment (eight sub-steps, 5.1–5.8) → dataset subsetting. The master output is `df_final_all` (serialised as both CSV and pickle), from which modality-specific subsets (`df_small_glues`, `df_large_glues`, `df_bivalent`, `df_mhook`) and UPS-pathway-filtered variants (`df_small_glues_ubipathway`, `df_large_glues_ubipathway`, `df_protac_ubipathway`, `df_mhook_ubipathway`) are derived. `df_bivalent` — not a `protac` name — is the broad (non-pathway-filtered) name for the bivalent / ambiguous set above 600 Da, since "PROTAC" already encodes a degradation aim in its name; see §11h.

---

## 2. Repository Layout

```
/ (repo root)
├── notebooks/
│   └── ProxiPDB_pipeline.ipynb               ← main pipeline (renamed in v1.1)
│   └── dataset_analysis.ipynb
│   └── small_molecule_compound_analysis.ipynb
│   └── binding_site_analysis.ipynb
│   └── ubiquitination_analysis.ipynb
│   └── keyword_search_comparison.ipynb
│   └── external_validation.ipynb             ← new in v1.1 (§26)
├── scripts/
│   ├── pdbe_conservation_data_retrieval.py   (class: PDBConservationRetriever)
│   ├── pdbe_pisa_data_retrieval.py           (functions: fetch_pisa_interfaces, classify_mechanism,
│   │                                            make_session, pisa_display, inspect_pisa,
│   │                                            roles_from_ubi_with_p1p2_fallback [default],
│   │                                            roles_from_p1_p2, roles_from_ubi_split)
│   ├── notebook_helpers.py                   (pure-logic filtering/validation helpers extracted
│   │                                            from notebook cells for pytest — §20)
│   ├── uniprot_numbering.py                  (NumberingBridge, numbering_audit, summarise_audit,
│   │                                            mappability_report — entity-sequence ⇄ UniProt
│   │                                            residue numbering; see §11m)
│   ├── cluster_stats.py                      (the independent unit of observation and every
│   │                                            statistical test in the project — §25b)
│   ├── designed_chemistry.py                 (the three-term designed-chemistry scope rule,
│   │                                            including the RDKit SMARTS term — §19b)
│   ├── partner_scope.py                      (the Step 2 weight floor, UniProt-accession filter and
│   │                                            partner classification — §32a)
│   ├── assembly_membership.py                (Step 2b assembly co-membership, keep-on-unknown — §32)
│   ├── release_cache.py                      (the one release setting and the per-step PDB
│   │                                            caches — §33)
│   ├── moa_classifier.py                     (glue-vs-bivalent call from the ligand atoms each
│   │                                            protein touches, for every bridging compound — §11h, §33e)
│   ├── modality_sets.py                      (the modality frames the analysis notebooks load:
│   │                                            glues = small ∪ large, bivalent, hooks — §15b)
│   ├── moa_analysis.py                       (checks of the mechanism call: size label against
│   │                                            call, one CCD under different calls — §15b)
│   ├── uniprot_names.py                      (Step 5.3 entry names kept in
│   │                                            outputs/uniprot_entry_names.pkl — §33d)
│   ├── gold_standard.py                      (external gold-standard loading, recall scoring and
│   │                                            miss classification — §26)
│   ├── compound_cache.py                     (stable PDBe compound-endpoint retrieval
│   │                                            with a persistent cache — §7d, §27b)
│   ├── precision_audit.py                    (stratified sampling and scoring for the
│   │                                            hand-adjudicated precision estimate — §29)
│   └── plot_style.py                         (shared publication figure style — full export list
│                                                and rationale in §18, not duplicated here since it
│                                                has grown; includes apply_style, PROXI_COLORS,
│                                                MODALITY_COLORS(+_LIGHT), METHOD_COLORS,
│                                                MECHANISM_COLORS/_ALPHA, cm, save_fig, panel_label,
│                                                modality_key, style_fig)
├── tests/                      ← pytest suite, no network calls (§20) — 148 tests
├── external_data/
│   ├── mUbiSiDa_data_2013_10_22.xlsx
│   ├── PSP_Ubiquitination_site_dataset.tsv
│   ├── ubiquitination_sites.csv
│   ├── TPD_PDB.txt                           ← gold standard: TPDdb (§26)
│   ├── PROTAC-DB_protac_2026-06-06.xlsx      ← gold standard: PROTAC-DB 3.0, PROTAC set (§26)
│   └── PROTAC-DB_mg_2026-09-09.xlsx          ← gold standard: PROTAC-DB 3.0, glue set (§26)
├── outputs/                    ← all pipeline outputs written here
├── environment.yml
├── pyproject.toml
└── uv.lock
```

**Path convention:** Notebooks live in `notebooks/`. All file I/O uses relative paths `../outputs/` and `../external_data/`. Each notebook's import cell adds the repo root to `sys.path` via `sys.path.append(str(Path().resolve().parent))`, so imports are `from scripts.pdbe_conservation_data_retrieval import ...` and `from scripts.pdbe_pisa_data_retrieval import ...`. The pipeline notebook's import cell also runs `Path("../outputs").mkdir(parents=True, exist_ok=True)`, so a fresh clone does not fail on the first write. README.md is consistent with this (`scripts/`, not `src/`).

---

## 3. Pipeline Overview — Six Steps

| Step | Notebook cell range | Input | Output dataframe | Entries |
|------|--------------------|----|------|-----|
| 1 — Broad retrieval | cells 8–15 | PDBe Solr API | `pdb_data` (dict) | run-dependent (last observed ~30,160 PDB IDs) |
| 2 — First filtering | cells 16–21 | `pdb_data` | `df_pdbs_filtered__sharedligand_mw_ppi` | run-dependent (last observed ~10,467) |
| 3 — Data wrangling | cells 22–34 | above | same df (3 columns added/reformatted) | no change |
| 4 — Interface validation | cells 35–50 | above | `df_final` (single API pass at `min_residues=1`) | run-dependent |
| 5 — Annotation (8 sub-steps, 5.1–5.8) | cells 49–104 | `df_final` | `df_final` (columns added in-place); `df_final_with_conservation`, `df_final_with_pisa` (separate, Steps 5.7/5.8) | no change to `df_final` row count |
| 6 — Subsetting | cells 105–117 | `df_final` | `df_small_glues`, `df_large_glues`, `df_bivalent` (saved name; in-memory var is `df_protac`), `df_mhook` + UPS-pathway-filtered variants | varies |

> Entry counts above are illustrative from a prior run and will drift as the PDB grows; treat as approximate and re-derive from the notebook's own printed output, not from this table.

**The authoritative counts for any given build are in `outputs/SNAPSHOT.json`** (§21), written by
the last cell of the pipeline. For the v1.1 build (PDB release 2026-10-14):
`n_validated_min1res = 8,234`, `n_validated_minres = 5,953` at `MIN_RESIDUE_CONTACTS = 2`,
newest deposition year 2026. Quote SNAPSHOT.json, never this table.

> **The build is not monotonic in PDB growth — see §27.** The 2026-10-07 build had 9,265 validated
> entries and the 2026-10-14 build has 8,234, an 11% fall across one weekly release, with
> byte-identical Step 1 and Step 2 code. This is a property of PDBe recomputing the annotations
> Step 2 reads, not a pipeline regression, and it must be disclosed wherever the dataset size is
> quoted.

**Step 5 sub-step map** (cell anchors):

| Sub-step | Cell | What it does | Required for Step 6.1? |
|---|---|---|---|
| 5.1 | 49 | Ligand PDB frequency | Yes |
| 5.2 | 54 | P1/P2 role assignment, `bridging_topology` (v1.0: `interaction_type` — §25a) | Yes |
| 5.3 | 55 | UniProt name mapping | No (informational) |
| 5.4 | (header mid-cell, at cell 62) | UPS pathway protein set (`ubi_uniprots`/`other_uniprots`) | Yes |
| 5.5 | 72 | Bound-molecule interaction retrieval (`bm_interaction_profile`, including `by_entity_ligand_atoms`) + covalent-bond assessment | **Yes — see critical note below** |
| 5.5b | — | Mechanism-of-action call: `moa_call` (glue_like / bivalent_like / ambiguous) and its companion columns for **every** bridging compound, from the ligand atoms each protein touches (§11h, §33e); the separate boolean `size_excluded_bivalency` is checked against it. Placed directly after 5.5 because it consumes that step's output and nothing later; it saves `df_final_all`, so every later frame (`df_final_with_pisa`, `df_final_with_conservation`) inherits the columns | No (but Step 6.1 splits the >600 Da set by it) |
| 5.6 | 76 | Small molecule compound annotation (5 lookup tables) | No |
| 5.6b | 85 | Ligand chemical class annotation (ClassyFire + PDBe cofactors + `compound_type`) | No |
| 5.6c | 88 | Residue-numbering bridge: construct → UniProt maps + validation panel, **and the UniProt-numbered twin of every position column, written onto `df_final`** (§11m, §25d) | No |
| 5.6d | 90 | Designed-chemistry scope per bridging CCD — **three terms** in v1.1 (§19b, §24) | No |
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
            │                 ├──→ df_small_glues   (filter_by_weight, small_glue_range; every moa_call)
            │                 └──→ df_large         (filter_by_weight, large_compound_range)
            │                         ├──→ df_large_glues       (moa_call = glue_like, not size-excluded)
            │                         └──→ df_protac  (moa_call = bivalent_like / ambiguous, not size-excluded) — saved as df_bivalent.csv/.pkl
            │
            └──→ df_below_minres     (remaining rows, returned UNMODIFIED)
                    └─ df_freq500_below, df_freq60_below
                         └─ df_below_noncov = df_freq60_below, minus covalent_pdb_ids
                              ├──→ df_higher_order_rescued (filter_higher_order, small_glue_range)  → merged into df_small_glues
                              └──→ df_below_strong (row_has_strong_single_residue_interaction)
                                       ├──→ df_strong_glue_rescued   (small_glue_range)   → merged into df_small_glues
                                       └──→ df_strong_large_rescued (large_compound_range)  → merged into df_large, before the moa split

df_final  ──[row_has_covalent_bond, from Step 5.5]──→ df_covalent (in-memory only, never saved)
    └─ df_freq60_covalent (ligand-frequency filtered)
         └──→ df_mhook (filter_by_weight, mhook_range)

df_small_glues, df_large_glues, df_protac (saved as df_bivalent), df_mhook
    └─[Step 6.1, filter_by_uniprot_set]──→ df_small_glues_ubipathway, df_large_glues_ubipathway, df_protac_ubipathway, df_mhook_ubipathway
```

**Important:** there is only ONE Step 4 API pass, at `min_residues=1` — the broadest threshold. Every stricter residue-contact dataset is re-derived in Step 6.1 from the `residueCounts` column, which already records the residue count of each (protein entity, `boundMoleculeId`) pair. `df_final_minres` is therefore fully annotated, and the old undecorated `df_raw_min2res` frame no longer exists.

All Step 5 annotations (`frequency_in_pdb`, `anchored_proteins_P1`, `bridging_topology`, `ubi_uniprots`, `bm_interaction_profile`, etc.) are applied to **`df_final`** (the min-1-residue dataset). `filter_by_residue_contacts()` then prunes them to the surviving contacts, so `df_final_minres` carries all of them, consistently filtered.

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
| Keys in `residueCounts` / `residues_involvement_entityseq` before the ` - ` delimiter | **string** | e.g. `"5 - bm1"` |
| `anchored_proteins_P1[key]['protein_entity']` value | **string** | `protein_entity_str.strip()` in `annotate_anchored_recruited_with_counts`. Consistent with every other entity-keyed dict in the pipeline. |
| Keys in `ubi_uniprots`, `other_uniprots` | string | |
| Keys inside `bm_interaction_profile[bm_id]["by_entity"]` and `["by_entity_residues"]` | string | |

**Rule of thumb:** Entity IDs are strings throughout — no `int()` casting anywhere. When reading entity IDs from `residueCounts` keys the code splits on `' - '` and strips the left part, keeping it as a string. The composite key for P1/P2 dicts uses that string entity ID directly.

### 5b. `boundMoleculeId` format

A `boundMoleculeId` looks like `bm1`, `bm2`, `bm3` — short sequential identifiers assigned by the PDBe Graph API to each physically distinct molecular instance in a structure. They carry **no information about the compound's CCD code** and are **only unique within a single PDB entry**: `bm1` in entry `8vl9` is completely unrelated to `bm1` in entry `9efv`. This per-entry uniqueness is why the composite key formats in section 5c are always required when storing or cross-referencing `boundMoleculeId` data.

### 5c. Composite key formats — two different formats are in use

| Key pattern | Separator | Example | Used in |
|-------------|-----------|---------|---------|
| `"entity_id - boundMoleculeId"` | ` - ` (space-dash-space) | `"5 - bm1"` | `residueCounts`, `residues_involvement_entityseq`, `avg_binding_conservation_per_entity`, `max_binding_conservation_per_entity`, `highly_conserved_binding_residues_per_entity`, `detailed_conservation_data_entityseq` (all Step 5.8 protein–ligand conservation columns) |
| `"protein_entity-boundMoleculeId"` | `-` (no spaces) | `"5-bm1"` | Keys in `anchored_proteins_P1` and `recruited_proteins_P2` dicts |

**PISA no longer produces a composite-key column.** The old `"entity(chain) - boundMoleculeId"` format (used by retired per-residue ASA/BSA columns) does not exist anymore — PISA-lite (Step 5.7) reports one representative protein–protein interface per structure, stored as scalar fields inside the `pisa_data` dict (keyed by metric name: `ip_area`, `ip_n_hbonds`, etc.), not per-residue or per-bm. The one per-residue structure PISA now does carry, `pisa_data["ip_residues_by_entity_entityseq"]`, is keyed by **entity_id only** (not the composite key), since it lists the protein–protein interface residues of each entity in the single representative interface. See §6.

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

> **v1.1 renames.** `interaction_type` → `bridging_topology`; `residues_involvement` →
> `residues_involvement_entityseq`; `valid_entity_sequences` → `valid_entity_sequences_construct`;
> `detailed_conservation_data` → `detailed_conservation_data_entityseq`;
> `detailed_pp_conservation_data` → `detailed_pp_conservation_data_entityseq`; and inside
> `pisa_data`, `ip_residues_by_entity` → `ip_residues_by_entity_entityseq`. On the per-site frames,
> `residues` → `residues_entityseq` and `sequence` → `sequence_construct`. A count is not a
> position, so `residue_count` keeps its name. See §25.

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
| `protein_entity_to_struct_chains_all` | dict | `{entity_id_str: [struct_asym_id, ...]}` for ALL protein entities. **Label** chain IDs (mmCIF `label_asym_id`). |
| `protein_entity_to_struct_chains_valid_int_only` | dict | Same, only interacting entities. Used by the PISA script (`fetch_pisa_interfaces`, `entity_chains_col` param), because PISA reports label IDs. |
| `protein_entity_to_author_chains_all` | dict | `{entity_id_str: [auth_asym_id, ...]}` for ALL protein entities. **Author** chain IDs (mmCIF `auth_asym_id`; Step 1 retrieves them from the index field `chain_id`). Same entity keys and list order as the struct map. |
| `protein_entity_to_author_chains_valid_int_only` | dict | Same, only interacting entities. Used by Step 5.5 to attach `bound_molecule_interactions` contacts to their entity, because that endpoint reports author IDs. |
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
| `residues_involvement_entityseq` | dict | `{"entity_id - boundMoleculeId": [residue_labels]}`. Residue labels like `"99E"` = **entity-sequence** position 99, amino acid E. The `_entityseq` suffix is the frame contract (§25). |
| `residues_involvement_uniprot` | dict | `{"entity_id - boundMoleculeId": [int]}` — the same contacts in **UniProt canonical** numbering, written by Step 5.6c (§25d). Sorted ints, not labels. **An unconvertible site is an empty list, never an approximate position** — read the provenance column before treating empty as "no residues here". |
| `residues_involvement_uniprot_provenance` | dict | `{"entity_id - boundMoleculeId": str}` — one of `alignment`, `identity`, `sifts`, `unvalidated`, `unavailable`. The last two are failures, kept distinct because they need different responses: `unvalidated` means a map exists but its residue letters disagree; `unavailable` means no canonical sequence or no map at all. |
| `residues_involvement_uniprot_unmapped` | dict | `{"entity_id - boundMoleculeId": int}` — entity positions with no canonical counterpart: tags, engineered mutations, non-canonical isoform stretches. |
| `residueCounts` | dict | `{"entity_id - boundMoleculeId": int}` — count of residues that bound molecule contacts on that entity (per-bm, matches `len(residues_involvement_entityseq[key])` after the cell-34 fix; see §16 Gotcha 8). |
| `valid_entity_sequences_construct` | dict | `{entity_id_str: aa_sequence_str}` — the **crystallised construct** sequence, tags included, not the UniProt canonical. |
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
| `bridging_topology` | dict | `{boundMoleculeId: label}`. Labels: `"ternary_3body"` (2 proteins) or `"higher_order_Nbody"` (e.g. `"higher_order_4body"` = 3 proteins + ligand). Used in Step 6.1 to rescue genuine higher-order glues into `df_mglue`. **Named `interaction_type` in v1.0** — renamed in v1.1 because the atomic contact type on `df_compound_interactions` carried the same name (§25a). |
| `uniprot_names_valid_int_only` | dict | `{uniprot_accession: entry_name}` e.g. `"UBE2N_HUMAN"`. Falls back to accession if no mapping found. |
| `ubi_uniprots` | dict | `{entity_id_str: uniprot_accession}` for entities in UPS. Empty dict if none. |
| `other_uniprots` | dict | `{entity_id_str: uniprot_accession}` for non-UPS entities. |
| `bm_interaction_profile` | dict | `{bm_id: profile}` per confirmed bridging bound molecule (Step 5.5). Each **profile**: `by_entity` (`{entity_id_str: {interaction_type: count}}`); `by_entity_residues` (`{entity_id_str: [{author_residue_number, chem_comp_id, chain_id, interaction_types}]}`, interaction types deduplicated per residue); `water_contact_count` (int, HOH-mediated contacts); `unmapped_chains` (list, author chain IDs not resolved to a validated protein entity). `interaction_type` values come from five raw API sub-categories (`atom_atom`, `atom_plane`, `plane_plane`, `group_group`, `group_plane`) flattened together — includes `"covalent"` when a covalent protein–ligand bond is present (see §11i). **`interaction_type` here is an atomic contact type and keeps its name**; `author_residue_number` is the author frame (§25). |
| `by_entity_ligand_atoms` *(inside each `bm_interaction_profile` profile)* | dict | `{entity_id_str: [ligand_atom_name, ...]}` — the CCD atom names of the bound molecule that this protein's residues touch, read from `begin["atom_names"]`. Water contacts and the ligand's contacts with itself are skipped. The input of `moa_call` (Step 5.5). |
| `moa_call` | str | `glue_like`, `bivalent_like` or `ambiguous` — made for **every** entry, whatever the weight (Step 5.5b, §11h, §33e). Entry level: decided on the pool of bound molecules that are not size-excluded (all of them if every one is). |
| `size_excluded_bivalency` | bool | `True` only if every bridging compound of the entry weighs less than `MOA_SIZE_EXCLUSION_DA` (default 600 Da; unknown weight counts as not small). A label beside the call, **not an input to it, and not a value of `moa_call`** (earlier v1.2 builds had it as a call value). A size-excluded entry is expected to be `glue_like`; the others are exceptions (`dataset_analysis.ipynb` §2b). |
| `moa_basis` | str | Why: `atom_geometry` (rule G1/G2/G3/B1/B2/B3 fired), `secondary_evidence` (five-criterion vote), `inconclusive` (contacts known, question unsettled) or `no_ligand_atoms` (missing data — **not** the same as `inconclusive`). There is no `size_prior` basis any more. |
| `moa_bm_id` | str | The bound molecule on which the entry-level call rests. |
| `moa_evidence` | list[str] | The rule that fired and its numbers. |
| `moa_per_bm` | list[dict] | One record per bridging bound molecule: descriptors, rule or votes, verdict. |
| `moa_n_bm` | int | Bound molecules classified. |
| `moa_bm_disagreement` | bool | The entry's bound molecules reached different decided calls. |
| `pair_provenance` | list[dict] | Step 2/2b: per qualifying (ligand entity, protein pair) — `mutual_ppi`, `min_partner_weight`, `partner_class_a/b`, `partner_is_peptide`, `accession_status_a/b`, `assembly_co_membership` (`True`, or `None` when undeterminable). Verdicts kept as data so a stricter scope is recoverable by filtering (§32). |
| `compound_fragment_names` | list[str] or dict or None | Sorted fragment names for bridging compound (Step 5.6). `list[str]` for single-CCD rows, `{ccd_code: list[str]}` for multi-CCD. `None` if no data. |

### PISA protein–protein interface columns (Step 5.7 — optional, separate file `df_final_with_pisa.pkl`)

`fetch_pisa_interfaces()` + `classify_mechanism()` produce **five** columns. No full per-residue ASA/BSA tables are surfaced — PISA-lite does not expose ASA/BSA/solvation values per residue; see §11k. However, the **interface residue positions** are extracted (from the PISA-lite `molecules` array, residues with buried surface area > 0) and stored inside `pisa_data` as `ip_residues_by_entity_entityseq` for the conservation step (5.8) to consume. Four scalars are kept flat for fast filtering; everything numeric lives in one dict:

| Column | Type | Notes |
|--------|------|-------|
| `pisa_fetch_status` | str | `"ok"` (interface found & classified), `"no_interface"` (fetched fine, no P1–P2 contact), `"not_found"` (HTTP 404), `"error"`, or `"pending"`. |
| `pisa_has_pp_contact` | bool | `True` ⇒ direct P1↔P2 interface exists; `False` ⇒ no direct contact. Primary structural discriminator. |
| `pisa_interface_significant` | bool | Added by `classify_mechanism`. `True` when interface area ≥ 200 Å² **and** p-value ≤ 0.5 (both tunable parameters). |
| `pisa_mechanism_call` | str | `"direct contact"`, `"weak/ambiguous contact"`, `"no contact"`, or `"no PISA data"`. |
| `pisa_data` | dict | `ip_area` (Å²), `ip_delta_g` (kcal/mol), `ip_solv_energy` (kcal/mol), `ip_p_value`, `ip_n_residues`, `ip_n_hbonds`, `ip_n_salt_bridges`, `ip_n_covalent`, `ip_n_disulfide`, `ip_n_vdw`, `ip_chains` (e.g. `"B / C"`), `ip_area_total`, `n_ip_interfaces`, `ip_residues_by_entity_entityseq` (`{entity_id: [label_seq_id]}` — protein–protein interface residues per entity, consumed by Step 5.8), `ip_residues_by_entity_uniprot` (the same residues in UniProt canonical numbering, added by Step 5.6c — §25d), `assembly_n_interfaces`, `assembly_bsa_total`, `assembly_diss_energy`. Access as `row["pisa_data"]["ip_area"]` — there is no flat `pisa_ip_area` column on `df_final_with_pisa` itself; `binding_site_analysis.ipynb` expands the dict into flat columns at load time as a notebook-local convenience (see §15). |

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
| `detailed_conservation_data_entityseq` | dict | `{"entity_id - bm_id": {...full per-residue detail...}}`, keyed by entity-sequence position. |

Protein–protein interface columns (keyed by **entity_id only** — PISA reports one representative interface per structure):

| Column | Type | Notes |
|--------|------|-------|
| `avg_pp_conservation_per_entity` | dict | `{entity_id: float \| None}` — mean conservation score across the protein–protein interface residues of each entity. |
| `max_pp_conservation_per_entity` | dict | `{entity_id: float \| None}` — max conservation score across protein–protein interface residues. |
| `highly_conserved_pp_residues_per_entity` | dict | `{entity_id: int}` — count of protein–protein interface residues with conservation score ≥ 2. |
| `detailed_pp_conservation_data_entityseq` | dict | `{entity_id: {...full per-residue detail...}}` for the protein–protein interface, keyed by entity-sequence position. |

On the v1.1 build the protein–ligand layer covered 8,234/8,234 entries (209,286 of 209,958 sites,
99.7%) and the protein–protein layer 5,224 entries (11,339 of 11,431 entities, 99.2%).
---

## 7. External API Inventory

### 7a. PDBe Search (Solr) — Step 1
- **URL:** `https://www.ebi.ac.uk/pdbe/search/pdb/select`
- **Method:** GET with `fq` (filter query) list
- **Pagination:** `start` / `rows` parameters; stops when `docs` is empty
- **Compression:** `Accept-Encoding: gzip` header enabled
- **Filters in `FILTERS` constant:** 6 compound conditions
- **Fields in `FIELDS` constant:** 30+ fields, including both chain IDs: `struct_asym_id` (label) and `chain_id` (author; stored as `auth_asym_id`, §33c)
- **Data shape:** One Solr document = one entity within a PDB entry. Entry-level fields repeat across all entity documents for the same PDB ID.
- **Most fields are arrays, not scalars.** `molecule_type` comes back as `["Polypeptide(L)"]`, not `"Polypeptide(L)"`, and so do `compound_weight`, `interacting_ligands`, `uniprot_accession` and `interacting_uniprot_id`. Normalise before testing a value — §16 Gotcha 22 records what happens when you do not. The mutual-PPI field is `interacting_uniprot_id`, **singular**.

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
- **Ligand side (`begin`):** its `atom_names` are collected per protein entity into `by_entity_ligand_atoms`. The fixed v2 endpoint returns `begin` = ligand and `end` = partner. Step 5.5's check cell reports how many profiles carry ligand atoms for two or more proteins, for one, and for none (and, for none, whether no protein contact was mapped at all or contacts were mapped without atom names) and stops the build if none do.
- **Chain→entity mapping:** built by reversing `protein_entity_to_author_chains_valid_int_only` (author chain IDs, the IDs `bound_molecule_interactions` uses); handles list-valued or comma-separated chain values for multi-chain entities (e.g. homodimers). The result cache is fingerprinted on this map, so a changed map is retrieved again. A symmetry-copy chain ID such as `B_2` (a lattice or assembly copy of chain `B`) is resolved to its chain's entity by `resolve_contact_chain`: the exact ID is tried first, then a trailing `_<digits>` is removed. `BM_PARSER_VERSION` is part of the cache fingerprint, so a change to the parsing retrieves profiles again instead of reusing stale ones.
- **Threading:** `parallel_bm_interaction_fetch(df, max_workers=10)`, one task per row (not per bm_id); failures silently return `{}`
- **Covalent bond detection:** a `"covalent"` value appears under `atom_atom` for covalently bonded contacts (verified example: `5l6j` / `bm12`). `covalent_bm_ids()` and `row_has_covalent_bond()` are defined in this same cell and test each label with `bm_subsets.is_covalent_itype()` against `COVALENT_ITYPES` (**§36a — read the set, never the literal string**). **These two functions are a hard dependency of Step 6.1** (see §3 critical note).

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
- **Coverage appeared to fluctuate between builds — and the cause was ours, not PDBe's.** On the
  v1.1.0 build (2,425 unique bridging CCDs): substructures 2,243, summary **1,691**, interactions
  2,376, similarity 1,757, against 2,425/2,425 summary coverage on the previous build. This was
  recorded as PDBe endpoint instability; that attribution did not survive reading the fetcher, and
  `scripts/compound_cache.py` fixed it. **Current build: substructures 2,269 (93.6%), summary
  2,425 (100.0%), interactions 2,376 (98.0%, 100.0% of answered), similarity 1,757 (72.5%)**, with
  a retry sweep recovering 0 of 49 unanswered — i.e. those 49 are genuine absences. See **§27b**. The original `_get_compound_json` had no retry adapter, a 15-second
  timeout across 9,700 requests at 20 workers, and returned `None` identically for a timeout and
  for a genuine 404 — so coverage could fall without anything being reported as an error, and a
  failure was indistinguishable from an absence.

  **Step 5.6 now uses `scripts/compound_cache.py`**, which mounts the Step 4 retry policy, raises
  the timeout, lowers concurrency, returns a **status** per fetch (`ok` / `not_found` / `error`),
  retries the errors once at low concurrency, and keeps a persistent cache at
  `outputs/compound_annotation_cache.pkl` so a transient failure cannot lose an annotation an
  earlier build already retrieved. It writes `outputs/compound_endpoint_coverage.json` per build.
  With `reuse_cached=True` (`COMPOUND_REUSE_CACHE`, on by default in Step 5.6) an `ok` or
  `not_found` already cached for the same `BUILD_ID` is **not requested again** — PDBe's compound
  data does not change within a release — so a re-run asks only for what never succeeded. The
  requests that fail every time (a handful of oversized `interactions` payloads, 9 in the
  2026-11-13 run) are therefore the only ones made, and stay visible in the coverage table.

  **Quote `frac_covered_of_answered`, not `frac_covered`**, when comparing builds: the first
  excludes requests that failed and therefore reflects PDBe's content; the second moves with
  network conditions. Quote the raw fraction only alongside the failure count.

### 7e. PDBe compound frequency — Step 5.1
- **URL:** `https://www.ebi.ac.uk/pdbe/api/v2/pdb/compound/in_pdb/{ccd_code}`
- **Returns:** list of PDB IDs containing the compound; `len()` gives frequency
- **Caching:** `outputs/ligand_frequency_<release>.pkl` (release-keyed, §33); `ligand_frequency_cache` is the in-memory dict loaded from it. Only counts that were retrieved successfully are stored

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
- **Input columns used:** `pdb_id`, `protein_entity_to_struct_chains_valid_int_only` (label IDs; PISA's chain IDs); optionally `anchored_proteins_P1`/`recruited_proteins_P2` or `ubi_uniprots`/`other_uniprots` (via the role resolver — see §11l)
- **Default role resolver:** `roles_from_ubi_with_p1p2_fallback` — uses `ubi_uniprots`/`other_uniprots` when populated (handles multi-subunit E3s correctly), falls back to the residue-count P1/P2 heuristic otherwise. Two alternative resolvers (`roles_from_p1_p2`, `roles_from_ubi_split`) are available but not the default.
- **Output:** see §6 PISA table. No per-residue ASA/BSA tables, but the interface residue positions per entity are extracted into `pisa_data["ip_residues_by_entity_entityseq"]` (from the `molecules` array, residues with buried surface area > 0); no chunked/cached execution (see §9).
- **v1.1 build outcome:** `ok` 5,676 / `no_interface` 1,989 / `not_found` 456 / too large 113. Mechanism calls: direct contact 4,466, no contact 1,989, weak/ambiguous 1,210, no PISA data 569.

### 7j. EMBL-EBI Proteins API — proteomics PTM (ubiquitination_analysis only)
- **URL:** `https://www.ebi.ac.uk/proteins/api/proteomics/ptm/{accession}`
- **Used by:** `ubiquitination_analysis.ipynb` §2 (`get_ubiquitination_sites`). Not part of the main pipeline.
- **Response shape:** `{features: [{begin, end, peptide?, ptms: [{name, position, dbReferences: [{properties: {"Confidence score"}}]}]}]}`
- **POSITION ARITHMETIC — the trap.** A `feature` on this endpoint is an observed **peptide**, carrying its own `begin`/`end` in protein coordinates, and `ptms[].position` is the index of the modified residue **within that peptide**, not in the protein. The absolute position is:

  ```python
  protein_position = int(feature["begin"]) + int(ptm["position"]) - 1
  ```

  Reading `position` as a protein position yields small numbers (typically 1–30) for proteins of any length. That is how it was caught: BRD4 (1,362 aa) came back with "ubiquitination sites" at 1, 3, 5, 6, 8, 9, 10, 13, 14, 15 and 17. Features with no usable `begin` are counted in `PTM_PARSE_STATS` and skipped rather than guessed at, and the cell's own check asserts that every returned position is a lysine in the canonical sequence — so dropping the offset again fails loudly instead of quietly.
- **Confidence:** `Gold`/`Silver` → `ub_sites_exp`; `Bronze` only → `ub_sites_pred`. Best score across all observations of a position wins.

### 7i. PDBe conservation API — Step 5.8 (optional)
- **URL:** `https://www.ebi.ac.uk/pdbe/api/v2/pdb/sequence_conservation/{pdb_id}/{entity_id}`
- **Wrapped in:** `PDBConservationRetriever` class (`scripts/pdbe_conservation_data_retrieval.py`)
- **Init params:** `max_workers=10, delay=0.06` (notebook call site uses these exact values)
- **Input columns used:** `pdb_id`, `valid_entity_sequences_construct`, `residues_involvement_entityseq`; plus an **optional** `pisa_residues` argument (`{pdb_id: {entity_id: [label_seq_id]}}`, built from the Step 5.7 PISA `ip_residues_by_entity_entityseq`) that enables the protein–protein conservation layer. The protein–protein layer reuses the same fetched score map — no extra API calls.
- **Internal:** uses a `Semaphore(max_workers)` + a global rate-lock to enforce `delay` between *starts* of requests across all worker threads, on top of `ThreadPoolExecutor(max_workers)`; pre-fetches unique `(pdb_id, entity_id)` pairs before per-row processing to avoid duplicate calls for entities shared across rows.

### 7k. ClassyFire — Step 5.6b
- **URL:** `http://classyfire.wishartlab.com/entities/{inchikey}.json`
- **Method:** one GET per InChIKey, `max_workers=5` (deliberately lower than Step 5.6's PDBe fetches; the service is rate-limited to roughly 10 GET/s)
- **A 404 means "not yet classified", not a fetch failure.** The service has not been updated since
  2023, and on the v1.1 build **more than 80% of bridging CCDs have no record**. This is the single
  reason the designed-chemistry scope rule needs three terms rather than one (§19b): a
  class-based filter cannot see the compounds it would most need to exclude.
- **Answers are cached** in `outputs/classyfire_cache.pkl`, keyed by InChIKey and **not** by PDB
  release: ClassyFire has not changed since 2023, so a new PDB release asks only for InChIKeys it
  has not seen. `ok` and `not_found` (404) answers are stored; a failed request (timeout, 429,
  5xx) is **never** stored and is retried on the next run. An empty cache is seeded from the
  previous `compound_ligand_class.pkl` (an unclassified row is taken as a 404, although the old
  table could not tell a 404 from a failed request — `CF_RETRY_NOT_FOUND = True` re-asks them
  once). `CF_REFRESH_ALL = True` ignores the cache. `FORCE_REFETCH` does not touch it.
- Alternatives were assessed and not adopted; see §28.

---

## 8. Global State and Persistent Objects

These objects are created once and reused; new code must not re-create them blindly.

| Object | Created in | Type | Purpose |
|--------|-----------|------|---------|
| `session` | Step 4 (cell 38) | `requests.Session` | Shared across all binding-site API calls with retry adapter mounted. **Also reused directly (not re-created) by Step 5.5's `fetch_bm_interaction_profile`.** A *separate* session is created inside the PISA script via `make_session()` when Step 5.7 is run — it does not reuse the Step 4 `session` object by default, though one can be passed in explicitly. |
| `ligand_frequency_cache` | Step 5.1 (cell 54) | dict | `{ccd_code: int}`, loaded from `outputs/ligand_frequency_<release>.pkl` and saved back after the step, so it survives kernel restarts (§33). |
| `PDB_RELEASE_DATE`, `FORCE_REFETCH`, `BUILD_ID` | Pipeline settings cell (top of the notebook) | str, bool, str | The one release the build is pinned to and the one switch that ignores every cache. `BUILD_ID` equals the release date. §33. |
| `step4_failed_ids` | Step 4 | set | PDB IDs whose binding-site request raised (`RetryError`/`ConnectionError`/`Timeout`). Their records are never cached. A 404 is a valid "no data" answer and is not a failure. |
| `ubi_uniprot_accessions` | Step 5.4 (cell ~74) | set | All UPS UniProt accessions. Used in Step 5.4 annotations and Step 6 pathway filtering (`filter_by_uniprot_set`). |
| `ubi_uniprot_dict` | Step 5.4 (cell ~69) | dict | `{accession: protein_full_name}`. Saved to `../outputs/ubi_uniprot_dict.json`. |
| `accession_to_entry_name` | Step 5.3 (cell 66) | dict | `{uniprot_accession: entry_name}`. Loaded from and saved to `outputs/uniprot_entry_names.pkl`; a rerun requests only the accessions missing from the file (§33d). |
| `compound_lookup` | Step 5.6 (cell 84) | dict | `{ccd_code: {endpoint: data}}`. Not saved to disk. |
| `covalent_bm_ids`, `row_has_covalent_bond` | Step 5.5 (cell 82) **and** `scripts/notebook_helpers.py` | functions | Defined in a notebook cell and also exported from the importable `scripts/notebook_helpers.py` with identical behaviour. Step 6.1 calls `row_has_covalent_bond` directly; importing from `scripts/notebook_helpers` avoids the fresh-kernel `NameError` (see §16, gotcha 12). |

---

## 9. Concurrency and Performance Patterns

- **Step 4** (binding site validation): `ThreadPoolExecutor(max_workers=5)` (explicit call-site override of the function's `max_workers=10` default), result ordering preserved via `results = [None] * len(df)` + `results[idx] = ...`
- **Step 5.5** (bound molecule interactions): `ThreadPoolExecutor(max_workers=10)`, one task per row (`parallel_bm_interaction_fetch`); reuses the global Step 4 `session`; failures silently return `{}`
- **Step 5.6** (compound annotation): `ThreadPoolExecutor(max_workers=20)` for 4×N tasks; failures silently become `None`
- **Step 5.6b** (ClassyFire): `ThreadPoolExecutor(max_workers=5)` — lower on purpose, the service is rate-limited (§7k)
- **Step 5.7** (PISA): single-pass `ThreadPoolExecutor(max_workers=5)` inside `fetch_pisa_interfaces`. **No chunking and no persistent cache** (this differs from an earlier pipeline version that used `chunksize=100` + cache eviction). Each worker fetches one structure, parses it to a compact summary immediately, and discards the raw JSON — peak memory is bounded by `max_workers` concurrent raw responses, not by dataset size. An optional `max_response_mb` parameter (default 250 MB) skips pathologically large single responses.
- **Step 5.8** (conservation): internal threading inside `PDBConservationRetriever` (`max_workers=10`); `delay=0.06` s enforced via a semaphore + rate-lock across all worker threads, not a per-thread sleep

The global `session` (Step 4) uses `HTTPAdapter` with `Retry(total=7, backoff_factor=1, respect_retry_after_header=True)`. When extending code that makes PDBe calls outside the PISA script, reuse this session rather than calling `requests.get` directly. The PISA script's own `make_session()` uses `Retry(total=5, backoff_factor=0.5)` by default at its own call site in the notebook — a different, independently configured session.

---

## 10. Filtering Thresholds and Parameters (Current State)

| Parameter | Value | Variable name | Where used |
|-----------|-------|---------------|-----------|
| Min ligand MW for candidate selection | 150 Da | hardcoded in Step 2 | `filter_by_sharedligand_mw_ppi_loi` |
| Min protein weight — anchor side | 2000 Da | `PROTEIN_ANCHOR_FLOOR` (`scripts/partner_scope.py`), `STEP2_SCOPE["min_weight_anchor"]` | Step 2. **v1.2: at least ONE partner must clear this.** v1.1 applied 2000 Da to *both*, which excluded every peptide-client glue — 170 of 178 curated misses, and both canonical natural glues (14-3-3/fusicoccin, auxin/TIR1) |
| Min protein weight — partner side | 300 Da | `PEPTIDE_PARTNER_FLOOR`, `STEP2_SCOPE["min_weight_partner"]` | Step 2. **New in v1.2.** 300, not 500: the smallest real partner observed is 433 Da (`3iqv`, a Raf1 6-mer). Short-peptide quality control belongs with Step 4's bridging test and `MIN_RESIDUE_CONTACTS`, not a mass threshold |
| v1.1 symmetric protein floor | 2000 Da | `STEP2_SCOPE["min_weight_both"]` | Step 2, **not the default**. Set it (and `min_weight_anchor=None`) to reproduce the v1.1 published scope. The asymmetric floor is a strict *superset*, so no v1.1 entry is lost — asserted over randomised weights in `tests/test_partner_scope.py` |
| Min residue contacts (API pass) | 1 | `min_residues=1` | Step 4, → `df_final` |
| Min residue contacts (strict dataset) | 2 | `MIN_RESIDUE_CONTACTS` | Step 6.1, → `df_final_minres` (no API call) |
| Ligand PDB frequency — less restrictive | 500 | `lig_freq_threshold_500` | Step 6.1 |
| Ligand PDB frequency — more restrictive | 60 | `lig_freq_threshold_60` | Step 6.1, used for `df_small_glues`/`df_large`/`df_mhook` (`df_large` is split into `df_large_glues` and `df_protac` = `df_bivalent`); also the frequency term of the scope rule (§19b) |
| Small-glue MW range | 150–600 Da | `small_glue_range = (150, 600)` | Step 6.1, → `df_small_glues` (every `moa_call`). Was `mglue_range`; **v1.2: floor was 200 Da, ceiling was 700 Da (now 600, §33b).** The old 200 Da floor contradicted Step 1's `compound_weight:[150 TO 1700]` retrieval and Step 2's `> 150` ligand floor, so entries in the 150–200 Da band were retrieved, validated and annotated, then dropped at subsetting with nothing reporting the loss. Auxin is 175.19 Da, so this line excluded auxin/TIR1 *independently* of the protein floor above. `mhook_range` moved with it (150–1700) or it would stop being the union it is documented as. Also mirrored in `scripts/notebook_helpers.py` — change both together |
| Large-compound MW range | 600–1700 Da | `large_compound_range = (600, 1700)` | Step 6.1, → `df_large`, split by the entry-level `moa_call` into `df_large_glues` (`glue_like`) and `df_protac` (saved as `df_bivalent`; `bivalent_like` or `ambiguous`); UPS-filtered subset is `df_protac_ubipathway`. Replaces `protac_range = (700, 1700)` of v1.1; a weight cannot show bivalency or a degradation aim — see §11h, §33b, §33e. Also mirrored in `scripts/notebook_helpers.py` — change both together |
| Mechanism-call size label | 600 Da | `MOA_SIZE_EXCLUSION_DA` | Step 5.5b. A bridging compound **below** this (strict `<`) sets the boolean `size_excluded_bivalency`; the label is not an input to `moa_call`. A setting; default equals `small_glue_range[1]`, and Step 6.1 warns if they differ. The smallest known bivalent PROTAC is about 650 Da, so 600 sits below it (§33b) |
| Molecular hook MW range | 150–1700 Da | `mhook_range = (150, 1700)` | Step 6.1, → `df_mhook` (applied to `df_freq60_covalent`, not the below-threshold stream — see §11i) |
| Strong single-residue rescue: π-type interaction types | `{"aromatic","FT","ET","OT","CARBONPI","DONORPI","AMIDERING"}` | `PI_ITYPES` | Step 6.1, `row_has_strong_single_residue_interaction` |
| Strong single-residue rescue: H-bond interaction types | `{"hbond","weak_hbond"}` | `HBOND_ITYPES` | Step 6.1, same function |
| Strong single-residue rescue: min H-bond count | 2 | `MIN_STRONG_HBONDS` | Step 6.1, same function |
| PISA significance: min interface area | 200 Å² | `min_area` param of `classify_mechanism` | Step 5.7 |
| PISA significance: max p-value | 0.5 | `max_p_value` param of `classify_mechanism` | Step 5.7 |
| PISA threshold sensitivity grid | 6 (area, p) pairs from (200, 0.5) to (1000, 0.05) | `DEFAULT_SENSITIVITY_GRID` | `binding_site_analysis` §5.6 (§30) |
| Scope rule: prenyl substructure | ≥ 2 isoprene units | `SUBSTRUCTURE_RULES["prenyl"]` | Step 5.6d (§19b) |
| Scope rule: polyene substructure | ≥ 4 conjugated acyclic C=C | `SUBSTRUCTURE_RULES["polyene"]` | Step 5.6d |
| Scope rule: tetrapyrrole substructure | ≥ 3 five-membered rings with exactly one N, ≥ 4 ring N, ≥ 20 heavy atoms | `SUBSTRUCTURE_RULES["tetrapyrrole"]` | Step 5.6d |
| Ubiquitination exclusion buffer | 3 residues | `EXCLUSION_BUFFER` | `ubiquitination_analysis.ipynb` §7; calibrated in §14 |
| Effect-size magnitude bounds | 0.10 / 0.30 / 0.50 | `cluster_stats.MAGNITUDE_BOUNDS` | all statistical reporting (§25b) |

---

## 11. Known Edge Cases and Design Decisions

### 11a. Higher-order (4-body+) complexes
Some `boundMoleculeId` instances contact 3 proteins simultaneously (e.g. `9efv`, `9sv3`). These are correctly handled as follows:

- **Step 5.2 (`annotate_anchored_recruited_with_counts`):** The guard is `len(entity_counts) >= 2` (not `== 2`). P1 = protein with highest residue count; P2 = all remaining proteins. `bridging_topology` is set to `"higher_order_4body"` (or `"higher_order_5body"` etc., via `f"higher_order_{n_proteins + 1}body"`).
- **Step 6.1 (rescue logic):** Higher-order entries that land in the below-threshold stream (because a P2 has only 1 residue contact) are detected by `filter_higher_order()` (checks `bridging_topology` values starting with `"higher_order_"`) on `df_below_noncov` (the covalent-excluded below-threshold pool — see §11i), filtered by `mglue_range`, and merged into `df_mglue` via `pd.concat(...).drop_duplicates(subset="pdb_id")`.

### 11b. Multiple bridging ligands in one entry
An entry can have multiple `boundMoleculeId` instances, each bridging a different pair of proteins. Both `anchored_proteins_P1` and `recruited_proteins_P2` use composite keys `"{protein_entity}-{boundMoleculeId}"` to handle this; `bm_interaction_profile` is keyed directly by `bm_id` for the same reason. Never assume one entry = one bridging molecule.

### 11c. The Step 2 ambiguity — entity vs. instance
Step 2 works at the **ligand entity** level (same CCD code shared by two proteins). The decisive validation in Step 4 works at the **bound molecule instance** level (same physical copy contacts two proteins). Many Step 2 candidates fail Step 4 because they have separate copies of the same compound on each protein.

### 11d. `interacting_uniprot_id` mutual check
Step 2 requires **mutual** PPI annotation: entity A's `interacting_uniprot_id` must contain a UniProt ID from entity B, AND entity B's must contain one from entity A. One-directional annotations are rejected. This is enforced in `filter_by_sharedligand_mw_ppi_loi`.

**This is the field PDBe recomputes between releases, and therefore the single reason the build is
not monotonic in PDB growth** — see §27. The field name is singular; the plural form does not
exist and silently matches nothing (§16 Gotcha 22).

### 11e. `valid_shared_ligands` key direction
`valid_shared_ligands` maps `ligand_entity_id → ccd_code`. The Step 4 validation then re-validates these by checking the CCD code of each `boundMoleculeId` against `valid_shared_ligands.values()`. Do not accidentally invert this mapping.

### 11f. `residueCounts` values are the API's total per binding-site record, not per-residue
`residueCounts` is pulled from `binding_site["additionalData"]["residueCount"]` — this is a count for the entire binding site record, applied uniformly to all residues in that record. It is not computed by counting the `residue_info` list items. (Superseded in practice by the cell-34 fix; see §16 Gotcha 8.)

### 11g. Entity IDs are strings everywhere, including inside P1/P2 dicts
`annotate_anchored_recruited_with_counts` strips (but does not cast) the entity ID from the `residueCounts` key, keeping it as a string. This is consistent with every other entity-keyed dict in the pipeline, which is why `uniprot_mapping.get(p1_entity)` (looking up `protein_entity_to_uniprot_primary_valid_int_only`, string-keyed) resolves correctly — string entity IDs throughout means no `int()`/`str()` mismatch at any lookup boundary.

### 11h. `df_bivalent` vs. `df_protac_ubipathway` naming
*(v1.2: the frames keep these names but hold a different set — 600 Da boundary and `moa_call`, §33b. The reasoning below is unchanged.)*

> **Revised in v1.2 (mechanism split, §33e).** The weight-only `df_mglue` no longer exists. Step 6.1 builds
> `df_small_glues` (150–600 Da, every `moa_call`), `df_large_glues` (above 600 Da, `moa_call == glue_like`,
> not size-excluded) and `df_bivalent` (above 600 Da, `moa_call` `bivalent_like` or `ambiguous`,
> not size-excluded); `df_protac_ubipathway` is the UPS-filtered variant of the last. The
> paragraphs below that say the glue and bivalent frames are "separated by molecular weight alone"
> describe the earlier design and are kept for the reasoning; above 600 Da the split now follows the
> contact-based call, and below 600 Da the frame keeps every call. The rule text further down is
> current except for two points: there is no size-prior step in the call (weight sets the boolean
> `size_excluded_bivalency` only) and no `size_prior` basis.
"PROTAC" (**P**roteolysis **T**argeting **C**himera) already encodes a degradation aim in its name, so a *broad* (non-UPS-filtered) dataset cannot accurately be called a PROTAC set — at the broad stage, presence of a UPS-pathway protein hasn't yet been confirmed, so the complex may not be degradation-related at all. The broad 600–1700 Da modality is therefore saved as `df_bivalent` (a molecule-focused term — large bivalent/bifunctional molecules — that carries no functional claim; a weight cannot show bivalency either — `moa_call` is the contact-based evidence). Only after UPS-pathway filtering, once a degradation-pathway protein is confirmed present, is the `protac` name used: `df_protac_ubipathway`. The same logic applies to `df_mglue` vs. `df_mglue_ubipathway` ("molecular glue" vs. "molecular glue degrader" — these terms are frequently conflated in the literature, but a glue does not necessarily target the UPS) and to `df_mhook` vs. `df_mhook_ubipathway`.

**Implementation note:** the in-memory DataFrame variable `df_protac` keeps the `protac` stem internally throughout Step 6.1's code (§10; its threshold is `large_compound_range`, v1.1 had `protac_range`) — **only the saved `.csv`/`.pkl` files** produced from them are named differently (`df_protac.to_csv("../outputs/df_bivalent.csv")`, etc.). Do not assume a variable literally named `df_protac` implies a degradation-pathway filter has been applied; check whether the downstream dataframe is the broad (saved as `df_bivalent`) or `_ubipathway` variant. **This split-naming (in-memory `df_protac` ↔ on-disk `df_bivalent`) is the single most common point of confusion when extending Step 6.1 or writing new notebooks that load from `outputs/` — see §16, gotcha 11.**

**The split carries no mechanistic content, and that is the bigger caveat.** The naming above hedges
the *degradation* claim; it does not hedge the *bivalency* claim, and nothing in the pipeline
supports one. `df_mglue` and `df_bivalent` are separated by molecular weight alone (600 Da). No mode of
action is assessed anywhere: there is no test of whether a compound is bifunctional, no detection of
two separable target-binding moieties, and **no linker detection** — a linker being the one feature
that actually distinguishes a bivalent degrader from a large glue. A heavy glue therefore lands in
`df_bivalent` and a compact bifunctional degrader in `df_mglue`, and the frequency of either is
unknown.

Consequences for anyone using these frames:

- **For a mechanistic question, concatenate `df_mglue` and `df_bivalent`** and treat them as one
  population of non-covalent bridging compounds. The split is a size stratification.
- **A per-modality drug-likeness contrast is partly definitional**, because molecular weight is
  itself a Lipinski criterion. Report it as a read-out of the cutoff, not as a discovered
  difference.
- `df_mhook` is on different ground — the covalent flag is an observed structural fact, not a
  threshold — so hook-vs-other comparisons are not exposed to this in the same way.

**Addressed in v1.2.** Step 5.5b adds a separate column, `moa_call` ∈ {`glue_like`, `bivalent_like`,
`ambiguous`} for every entry, with the size label in the separate boolean column `size_excluded_bivalency`, computed from which *ligand atoms* each protein contacts
(`scripts/moa_classifier.py`). The final subsets use it (Step 6.1, §33e), and Step 5.5b cross-tabulates the size
label against the call (`size_excluded_bivalency × moa_call`), so the off-diagonal cells price the 600 Da cutoff.

The missing evidence named in the paragraph above is exactly what was added: Step 5.5 had always
fetched both sides of each contact record and parsed only the protein side, discarding
`item["begin"]` — the ligand atom. v1.2 keeps it as `by_entity_ligand_atoms`, at no extra API
cost, which makes the linker test possible.

**The rule.** For the two proteins that touch the most ligand atoms (sides A and B), the
classifier compares the ligand atoms each touches. An atom is *own* to a side if only that side
touches it, and *shared* if both do. Distances are bond counts on the compound's bond graph
(PDBe chemical-component atoms and bonds, cached; a SMILES string carries no atom names and
cannot be used).

| Step | Condition | Call |
|---|---|---|
| Size label (not a step of the call) | compound < `MOA_SIZE_EXCLUSION_DA` (default 600 Da) | sets the boolean `size_excluded_bivalency`; the rules below are applied to every compound |
| G1 | one side has < 3 own atoms | `glue_like` |
| G2 | ≥ 50 % of the smaller patch is shared | `glue_like` |
| G3 | the own patches are ≤ 2 bonds apart **and** a side has fewer than `MIN_CORE_ATOMS` (6) core atoms (own atoms ≥ 4 bonds from the other patch) | `glue_like` |
| B1 | each side ≥ 3 own atoms, ≤ 20 % shared, own patches ≥ 4 bonds apart, and every shared atom lies on a shortest path between them | `bivalent_like` |
| B2 | as B1, but up to `MAX_STRAY_SHARED` (3) shared atoms, ≤ `STRAY_SHARED_MAX_FRAC` (35 %) of the smaller patch, wherever they lie on the molecule | `bivalent_like` |
| B3 | own patches ≤ 3 bonds apart, but both sides have ≥ `MIN_CORE_ATOMS` (6) core atoms; ≤ `MAX_STRAY_SHARED` (3) shared atoms, ≤ 35 % of the smaller patch | `bivalent_like` |
| Secondary | five weaker criteria vote (`both_ends_substantially_engaged`, `one_sided_engagement`, `unengaged_linker`, `both_ends_enclosed`, `asymmetric_hbonding`); ≥ 3 answerable and a lead of 2 | the leading call |
| Otherwise | | `ambiguous` |

B1, B2 and B3 cannot hold together with G1–G3 or with each other (G3 vs B3: the core test; B3 vs B1/B2: shortest path ≤ 3 vs ≥ 4), so the order of the geometry rules does not change a call.
Every call carries `moa_basis` ∈ {`atom_geometry`, `secondary_evidence`,
`inconclusive`, `no_ligand_atoms`} and `moa_evidence`, so the reason is data. A missing ligand-atom
set or bond graph makes a rule *abstain*; it is never scored as "no overlap" or "overlap". An
entry takes the best evidence-based call across its bound molecules (geometry over votes), and a
small bound molecule cannot outvote a decided large one; `moa_bm_disagreement` flags entries whose
bound molecules disagree.

Three things to know before using `moa_call`:

- **It measures the ligand, not the interface.** Two of this project's own results rule the
  interface out: `pisa_has_pp_contact` is 98.8%/100%/97.4% across the modalities and carries no
  information (§30), and interface *area* did not survive declustering (§25b). The one signal that
  did survive — H-bond asymmetry — is an *asymmetry*, which is the mechanistic prediction, and
  it is one of the secondary criteria.
- **It is a declared rule, not a fitted model.** There are 29 independent PROTAC systems in the
  whole UPS subset; thresholds fitted on 29 points would be overfitting dressed as validation.
  The thresholds are constants in `scripts/moa_classifier.py`, `describe_rules()` prints them, and
  `external_validation.ipynb` §7 scores them against curated labels per `moa_basis`.
- **`ambiguous` is a result.** A large glue and a compact bivalent degrader genuinely overlap, and
  a structure with one warhead unresolved cannot be called from coordinates. The size of the
  ambiguous class measures how much of the database the mechanism question can be settled for —
  but see §16 gotcha 28 before reading a large one as a finding.

For a mechanistic question, prefer `moa_call` over the weight split, and report the `ambiguous`
share (and the `no_ligand_atoms` share) alongside whatever you conclude.

### 11i. Molecular hooks are defined by a covalent protein–ligand bond, not by residue count
Earlier pipeline versions approximated molecular hooks as the 1-residue-contact stream. This produced false positives: entries like `8bu9` (`bm5`) and `8bum` (`bm8`) each contact a single residue (ARG928, chain A) through strong, specific cation-π / donor-π interactions, but have no covalent bond — they are genuine glues/PROTACs that happen to bind through one high-quality residue, not hooks.

The current definition uses `row_has_covalent_bond()` (Step 5.5, §7c), which checks for a count > 0 under any label admitted by `bm_subsets.COVALENT_ITYPES` (§36a) anywhere in `bm_interaction_profile[bm_id]["by_entity"][entity_id]`. `df_covalent = df_final[df_final.apply(row_has_covalent_bond, axis=1)]` is built directly from `df_final` (independent of residue count), then frequency- and weight-filtered into `df_mhook`. Covalent entries are explicitly excluded from the glue/PROTAC core sets (`df_mglue[~df_mglue["pdb_id"].isin(covalent_pdb_ids)]`) and from the 1-residue rescue pool, so they cannot be double-counted into both `df_mhook` and `df_mglue`/`df_protac`.

Verified example: `5l6j` / `bm12` has a `"covalent"` interaction type recorded under `atom_atom`. On the v1.1 build 2,437 entries carry a covalent protein–ligand bond before the weight/frequency filters.

### 11j. Strong single-residue rescue (1-residue entries with high-confidence contacts)
After covalent entries are routed to `df_mhook` (§11i), the remaining below-threshold stream (`df_below_noncov`) still contains genuine glues/PROTACs that bind through one residue via a strong, specific interaction rather than a covalent bond. `row_has_strong_single_residue_interaction()` flags any entry where a contacted entity shows at least one π-type interaction (`PI_ITYPES`, §10) or ≥ `MIN_STRONG_HBONDS` (2) hydrogen bonds (`HBOND_ITYPES`). Flagged entries are routed by molecular weight into `df_strong_glue_rescued` / `df_strong_protac_rescued` and merged into `df_mglue`/`df_protac`.

Verified examples: `8bu9` (`bm5`) and `8bum` (`bm8`), both ARG928/chain A, cation-π + donor-π. Both must land in the glue or bivalent sets (`df_small_glues`, `df_large_glues`, `df_bivalent`), never `df_mhook`.

Below-threshold entries that are neither covalent, higher-order, nor strongly interacting (`df_below_excluded`) are left out of all three modality sets as low-confidence tangential contacts.

### 11k. PISA-lite exposes no per-residue ASA/BSA tables (but interface residue positions are extracted)
PDBe migrated PISA to "PISA-lite" (`/api/v2/pisa/interfaces/`). The legacy `/api/pisa/interfaces/` endpoint still resolves but now returns byte-identical PISA-lite data — there is no separate legacy schema anymore, and no per-residue **ASA/BSA/solvation-energy** values are surfaced as columns. Code or documentation referencing `asa_per_residue`, `bsa_per_residue`, `bsa_sum`, `solv_energy_sum`, or `n_matched_residues_total` describes a retired schema; these columns are not produced by the current pipeline. See §6 PISA table for the current (compact, dict-based) schema.

**What *is* available per residue:** the PISA-lite response does include a per-interface `molecules` array carrying, for each chain, the interface residue list (`residue_label_seq_ids` / `residue_seq_ids`) with per-residue `buried_surface_areas`. Step 5.7 uses this to record only the interface **residue positions** of each protein entity (those with buried surface area > 0) as `pisa_data["ip_residues_by_entity_entityseq"]` (`{entity_id: [label_seq_id]}`). This is a list of positions, not the full ASA/BSA numeric tables — it exists specifically so Step 5.8 can score protein–protein interface conservation against the same residue numbering used by `residues_involvement_entityseq` and the conservation API `index`. The numbering aligns because all three use 1-based entity-sequence positions (`label_seq_id`) — **and for the same reason none of them is comparable with UniProt-numbered annotation without conversion; see §11m.** The `_entityseq` suffix on the key is there so that alignment is visible in the name (§25).

### 11l. PISA role resolver and why the default changed
The straightforward residue-count P1/P2 heuristic (`roles_from_p1_p2`) agrees with the biologically curated UPS membership (`ubi_uniprots`/`other_uniprots`) in only ~60% **of entries** — for multi-subunit E3s (e.g. CRBN + DDB1), whichever subunit happens to make more ligand contacts gets mislabelled P1, causing PISA to evaluate the wrong protein pair as the induced-proximity interface. The current default, `roles_from_ubi_with_p1p2_fallback`, uses `ubi_uniprots`/`other_uniprots` first (correctly grouping all UPS-system entities as anchor-side, regardless of contact count) and only falls back to the residue-count heuristic for entries with no UPS annotation at all.

> **Always quote this figure with its unit.** The same disagreement measured on a different unit
> is a different number, and three of them appear across the project. Each notebook prints its own
> unit beside the number — **re-derive these from the current build rather than quoting this
> table**, which records the deposition build:
>
> | Unit | Figure | Printed by |
> |------|--------|-----------|
> | per entry | ~60% | this section |
> | per (pdb_id, bound molecule, entity) | 45.1% | `binding_site_analysis.ipynb` §6.2 |
> | per UPS/target pair per bridging molecule | 40.1% | `dataset_analysis.ipynb` §8 |
>
> These are not inconsistent: an entry with several bridging molecules contributes once to the
> first and several times to the others.
>
> On the v1.1 build, the consequence for the E3 landscape is that **203 of 390 rows (52.1%) are
> re-ranked** when UPS membership rather than contact count decides which protein is the ligase.
> This is why `cluster_stats.e3_target_pair_key()` derives the cluster from UPS membership and not
> from P1/P2 rank (§25b).

### 11m. Residue positions carry their numbering frame in the column name

Every residue position the pipeline produces is a **1-based entity-sequence position**
(`label_seq_id`): position 1 is the first residue of the construct that was crystallised, not of
the canonical protein. Since v1.1 the column names say so (§25). This applies to:

- `residues_involvement_entityseq` labels (`"99E"` = entity position 99, residue E),
- `residueCounts` keys,
- `pisa_data["ip_residues_by_entity_entityseq"]`,
- the PDBe-KB conservation `index` and `detailed_conservation_data_entityseq`,
- and therefore every per-site frame built by `extract_site_descriptors` — including its
  `residues_entityseq` and `sequence_construct` columns, the latter being the **construct**
  sequence from `valid_entity_sequences_construct`.

Because all of them share one frame, analyses that stay inside the pipeline (conservation
scoring, interface overlap, residue counts, hotspot frequencies) are internally consistent and
need no conversion.

**External residue-level annotation is in a different frame.** UniProt PTM and binding-site
features, PhosphoSitePlus and mUbiSiDa all report UniProt canonical positions. Comparing them
with pipeline positions numerically is a frame error, not an approximation.

**Measured, not assumed.** Each residue label carries its amino acid, so the frame can be tested
directly: score how often that letter matches the construct sequence at that index versus the
canonical sequence at that index. Measured outcome (deposition build figures; the v1.1 build
reproduces the pattern, with §7 classifying 314 sites and §12 mapping 753 of 763):

| Role | sites | matches construct sequence | matches UniProt canonical | after conversion |
|------|-------|----------------------------|---------------------------|------------------|
| target | 314 | 100.0% | 6.4% | 99% |
| ubiquitin_system | 347 | 100.0% | 11.5% | 100% |

A wrong frame scores at the ~5–8% background of coincidental amino-acid agreement, which is what
the UniProt column shows. Construct offsets range from −202 to +5,924 and only 20.8% of proteins
need no shift, so **no single global shift corrects this** — the map is per construct.

**The conversion, and where it is built.** `scripts/uniprot_numbering.py` provides
`NumberingBridge`, which aligns each construct sequence (already in
`valid_entity_sequences_construct`) to the UniProt canonical sequence by exact matching blocks,
caching one UniProt FASTA request per accession to `outputs/uniprot_numbering_cache.pkl`. **The
cache is built by pipeline Step 5.6c and only there**: it is needed by two analysis notebooks and
it is the only networked part of the numbering work, so it is a pipeline artifact rather than
notebook code (§24). The notebooks read it with `load_prebuilt()`. Map keys are a SHA-1 digest of
the construct sequence, not `hash()` — see §23f for why that distinction is load-bearing.
Expression tags, truncations and internal deletions are absorbed; engineered point mutations and
tag residues fall outside a kept block and are reported as **unmapped** rather than mapped to a
wrong position (blocks shorter than 5 residues are discarded, because a short exact match inside a
His-tag passes the letter check while being structurally meaningless). Every map is validated
against the residue letters, and a site whose map fails validation is excluded from the comparison
rather than compared across frames.

```python
# In an analysis notebook — read-only, no requests:
from scripts.uniprot_numbering import load_prebuilt, numbering_audit, summarise_audit
bridge = load_prebuilt("../outputs/uniprot_numbering_cache.pkl")
summarise_audit(numbering_audit(combined_site_df, bridge))     # the validation panel
positions, n_unmapped, provenance = bridge.map_labels(uid, seq, labels)

# In the pipeline (Step 5.6c) — the one place that fetches:
bridge = NumberingBridge(cache_path="../outputs/uniprot_numbering_cache.pkl")
bridge.prefetch(accessions); bridge.save()
```

`numbering_audit()` resolves its label and sequence columns against whichever generation the frame
carries (`residues_entityseq` or `residues`; `sequence_construct` or `sequence`) and raises a
**named** `KeyError` if neither is present. It defaulted to the v1.0 names when the rename landed,
which emptied the panel silently — see §16 Gotcha 21 and §25c.

Building a map from a cached sequence is local CPU work, so a notebook still recomputes the
validation panel for its own subset — what it must not do is fetch.

Alignment rather than SIFTS is the default: the construct sequence is already in hand, it needs
no second web service, and the residue letters make the result self-checking.
`NumberingBridge(use_sifts=True)` cross-checks against the PDBe SIFTS mapping and prefers
whichever map its letters validate.

**Consumers.** `ubiquitination_analysis.ipynb` §2b (the validation panel) and §7 (the
accessibility classification, including its PISA exclusion layer and the §14 3D validation), and
`binding_site_analysis.ipynb` §12 (PDB-observed vs UniProt-annotated binding residues, which is
no longer a lower bound). **§12's overlap figures changed materially once the frames were
reconciled:** UPS sites 17% → 27%, target sites 4% → 16%. The previously reported ~4× novelty
contrast was substantially an artefact of the numbering error; the corrected contrast is ~1.7×.
On the v1.1 build §12 reports 113 of 419 UPS positions (27%) and 54 of 334 target positions (16%)
overlapping an annotation, and **378 of 478 annotated positions (79%) never contacted in any
structure, across 55 proteins**.

**Both frames are now stored upstream.** As of v1.1.3, Step 5.6c writes
`residues_involvement_uniprot` beside `residues_involvement_entityseq`, with a per-site provenance
and an unmapped count, and converts the PISA interface residues the same way. See §25d. The
conversion helpers in the analysis notebooks still work and are still correct — the difference is
that a consumer no longer has to *remember* to use them, which was the actual failure mode: a
consumer who forgets does not get an error, they get plausible-looking overlap statistics that
measure coincidence.

### 11n. The UPS protein set is keyword-derived, so it contains substrates as well as machinery

`ubi_uniprot_accessions` (Step 5.4, §7g) comes from a UniProt query on
`keyword:"Ubl conjugation pathway"` plus E3-related protein-name patterns. That keyword is
assigned to proteins **involved in** ubiquitin-like conjugation in either direction — including
well-studied *substrates*. Consequences visible in the build:

- KRAS (`P01116`, `RASK_HUMAN`) carries the keyword, so entries such as `8qu8` / `9rk8` resolve a
  `primary_e3_name` of `"RASK, VHL"`, and `ubiquitination_analysis.ipynb` §10 lists `RASK` among
  its E3/substrate receptors.
- Conversely, presenter proteins with no keyword land on the target side: PPIA (cyclophilin A)
  is the most frequent non-UPS partner although in cyclosporin/sanglifehrin complexes it is the
  *presenter*, not the neo-substrate. `dataset_analysis.ipynb` §6 therefore names the metric
  "most frequent non-UPS partner" and flags a curated presenter watchlist (PPIA, FKBP12, the
  14-3-3 isoforms) rather than calling these targets.

This is a property of the annotation source, not a bug, but it means **`ubi_uniprots` membership
is not the same thing as "is the degradation machinery"**. Treat an E3 label containing an
obvious substrate (RAS, a 14-3-3, a kinase) as a flag for manual inspection, and do not build a
"which E3 recruits what" claim on the raw labels without checking them.

It also constrains the clustering in §25b: an (E3, target) cluster key derived from this set
inherits its noise. The key is still derived from it rather than from contact rank, because
contact rank disagrees with curated membership for 52.1% of E3-landscape rows (§11l) — a
keyword-derived label with known failure modes is better than a structural heuristic with a
larger and less characterised error rate.
---

## 12. Output File Inventory

All paths relative to repo root. Files in `outputs/`:

| File | Content | Produced by |
|------|---------|-------------|
| `df_final_all.csv` / `.pkl` | Master validated dataset | Step 5.5b, re-saved by 5.6 and 5.6c so the file on disk always carries every column computed so far |
| `df_min2rescontact.csv` / `.pkl` | Min-2-residue subset. File name is templated on `MIN_RESIDUE_CONTACTS` (`df_min{N}rescontact`); at the default `N=2` it is the canonical name the analysis notebooks load. | Step 6.1 |
| `df_1rescontact.csv` | Below-threshold subset. Named `df_1rescontact` at the default `N=2`; `df_below{N}rescontact` at any other threshold. | Step 6.1 |
| `df_min2rescontact_pdbfreqmax500.csv` | freq≤500, min2res (same name templating) | Step 6.1 |
| `df_min2rescontact_pdbfreqmax60.csv` | freq≤60, min2res (same name templating) | Step 6.1 |
| `df_1rescontact_pdbfreqmax500.csv` | freq≤500, below threshold | Step 6.1 |
| `df_1rescontact_pdbfreqmax60.csv` | freq≤60, below threshold | Step 6.1 |
| `df_small_glues.csv` / `.pkl` | Small glues, 150–600 Da, every `moa_call` (broad) | Step 6.1 |
| `df_small_glues_ubipathway.csv` / `.pkl` | Small glues + UPS filter | Step 6.1 |
| `df_large_glues.csv` / `.pkl` | Large glues, 600–1700 Da, `moa_call == glue_like`, not size-excluded (broad) | Step 6.1 |
| `df_large_glues_ubipathway.csv` / `.pkl` | Large glues + UPS filter | Step 6.1 |
| `df_bivalent.csv` / `.pkl` | PROTACs / bivalent molecules: 600–1700 Da, `moa_call` `bivalent_like` or `ambiguous`, not size-excluded (broad; written from the in-memory `df_protac` variable, no degradation-aim claim — see §11h) | Step 6.1 |
| `df_protac_ubipathway.csv` / `.pkl` | PROTACs (bivalent + UPS filter) | Step 6.1 |
| `df_mhook.csv` / `.pkl` | Molecular hooks subset (broad; covalent-bond defined, §11i) | Step 6.1 |
| `df_mhook_ubipathway.csv` / `.pkl` | Hooks + UPS filter | Step 6.1 |
| `df_peptide.csv` / `.pkl` | Entries with a peptide bridging compound (`peptide_ligand` True), cut from the same frame as the glue/bivalent sets (frequency ≤ 60, ≥ `MIN_RESIDUE_CONTACTS`, no weight band); the union of the core, rescued and covalent streams; **these entries are removed from `df_small_glues`, `df_large_glues`, `df_bivalent`, `df_mhook` and their `_ubipathway` variants** (§19b) | Step 6.1 |
| `df_peptide_ubipathway.csv` / `.pkl` | Peptide entries + UPS filter | Step 6.1 |
| `compound_fragments.csv` / `.pkl` | Fragment → SMILES/InChI/InChIKey | Step 5.6 |
| `compound_scaffolds.csv` / `.pkl` | CCD → Murcko scaffold | Step 5.6 |
| `compound_summary.csv` / `.pkl` | CCD → ~25 physchem + cross-links | Step 5.6 |
| `compound_interactions.csv` / `.pkl` | Long-format interaction fingerprints | Step 5.6 |
| `compound_similar_compounds.csv` / `.pkl` | Stereoisomers / scaffold / similarity | Step 5.6 |
| `compound_ligand_class.csv` / `.pkl` | CCD → chemical class (ClassyFire + PDBe cofactors + `compound_type`) | Step 5.6b |
| `classyfire_cache.pkl` | `{InChIKey: {status, payload, fetched}}` — ClassyFire answers (`ok` / `not_found`), not tied to a PDB release; failures are never stored (§7k) | Step 5.6b |
| `ubi_uniprot_dict.json` | Accession → protein name for UPS | Step 5.4 |
| `ubi_uniprot_accessions.pkl` | Set of UPS accessions | Step 5.4 |
| `uniprot_entry_names.pkl` | `{accession: entry_name}` for every accession seen so far; only names UniProt returned are stored. Not tied to a PDB release (§33d) | Step 5.3, via `scripts/uniprot_names.py` |
| `df_final_with_pisa.csv` / `.pkl` | df_final + 5 PISA columns | Step 5.7 |
| `df_final_with_conservation.csv` / `.pkl` | df_final + up to 10 conservation columns (6 protein–ligand + 4 protein–protein) | Step 5.8 |
| `accessible_ubi_sites.csv` | Per-target accessible ubi sites | `ubiquitination_analysis.ipynb` |
| `SNAPSHOT.json` | Build provenance: `proxipdb_version`, `pipeline_git_commit`, `pdb_release_date` (the `PDB_RELEASE_DATE` setting), `build_datetime_utc`, `n_validated_min1res`, `min_residue_contacts`, `n_validated_minres`, `newest_deposition_year`, `weight_bands_da` (the glue / potential-PROTAC / hook bands in force) and `moa_size_exclusion_da`. **The authoritative entry counts for a build** — §21. | Pipeline, final cell |
| `uniprot_numbering_cache.pkl` | UniProt canonical sequences + construct→UniProt position maps (§11m) | Written by **pipeline Step 5.6c**; read read-only by `ubiquitination_analysis.ipynb` §2b and `binding_site_analysis.ipynb` §12, in any order (§24) |
| `uniprot_numbering_audit.csv` | Per-site numbering validation panel over the whole dataset — provenance for the manuscript's numbering claim | Written by **pipeline Step 5.6c**; the notebooks recompute their own subset panels from the cache |
| `compound_designed_chemistry.csv` / `.pkl` | Per bridging CCD: `ligand_class`, `frequency_in_pdb`, `excluded_by_class`, `excluded_by_frequency`, **`excluded_by_substructure`**, `substructure_terms`, `is_designed_chemistry`, `n_peptide_bonds`, `is_peptide` (a label beside the verdict, §19b) | Written by **pipeline Step 5.6d**; read by `small_molecule_compound_analysis.ipynb` §2–§8 and `dataset_analysis.ipynb` §2/§11 |
| `compound_designed_chemistry_rule.json` | The scope rule as a string, plus thresholds, `class_term_applied` and **`substructure_term_applied`** — so every caption quotes the rule that was actually applied | Both scope-consuming notebooks |
| `binding_site_clustered_statistics.csv` | Every clustered comparison in `binding_site_analysis` (§3, §5.3, §6.3), with n, medians, effect size, magnitude, raw and BH-adjusted p, and the per-entry figures alongside — the source for the manuscript's statistics table | `binding_site_analysis.ipynb` (§25b) |
| `pisa_threshold_sensitivity.csv` | The mechanism call re-classified across a grid of (min_area, max_p_value), for the whole database and per modality — the supplementary table for §30 | `binding_site_analysis.ipynb` §5.6 |
| `compound_annotation_cache_<release>.pkl` | Persistent (ccd, endpoint) → payload cache with a status and build stamp, so a transient fetch failure cannot lose an annotation an earlier build retrieved (§7d, §27b) | Step 5.6, via `compound_cache` |
| `ccd_bond_graph_cache_<release>.pkl` | Per-compound bond graph (atom names and bonds from the PDBe chemical-component endpoints), fetched once and cached; a SMILES string carries no atom names and cannot replace it (§11h) | Step 5.5b, via `moa_classifier.fetch_ccd_graphs` |
| `compound_endpoint_coverage.json` | Per-build coverage with absences and failures counted separately — the provenance for any per-compound figure | Step 5.6 |
| `precision_audit_worklist.csv` + `_INSTRUCTIONS.md` | The stratified sample to hand-adjudicate, with the evidence and links needed to judge each entry (§29) | `external_validation.ipynb` §9 |
| `precision_audit_results.csv` | Per-stratum precision with Wilson intervals, one row per stratum and reading (`structural`, `induced_proximity`, `designed`), with `scope` and `vocabulary` columns (§29) | `external_validation.ipynb` §9 |
| `external_validation_miss_summary.csv` | Outcome counts by class and pipeline stage over all curated structures (§26); `recovered` is the recall numerator. No separate recall file is written; per-source recall follows from the `sources` column of the miss analysis | `external_validation.ipynb` |
| `external_validation_miss_analysis.csv` | Per-miss diagnosis: protein-entity count, interacting-ligand flag, mutual-PPI status, assembly composition (§26) | `external_validation.ipynb` |
| `exclusion_zone_validation_3d.csv` | 3D Cα distances for near-interface and accessible ubi sites, on a sample of structures (§11m consumers) | `ubiquitination_analysis.ipynb` §14 |
| `mmcif_cache/` | Cached mmCIF coordinate files downloaded by the §14 validation | `ubiquitination_analysis.ipynb` §14 |
| `keyword_search_pdbe_<release>.pkl` | Release-keyed, page-checkpointed retrieval cache of the keyword notebook (§34i). Keep. `keyword_search_pdbe_hits.pkl` (+ `.meta.json` with the release and `BASE_FQ`) is the plain-dict export that `external_validation.ipynb` reads; it is rewritten on every run. | `keyword_search_comparison.ipynb` §3 |
| `keyword_search_pdbe_summary.csv` | Per-keyword recall / agreement / F1 against the targeted-degradation reference set | `keyword_search_comparison.ipynb` §9 |
| `keyword_search_pdbe_false_negatives.csv` | Validated entries no keyword retrieved, split by whether a different keyword could reach them | `keyword_search_comparison.ipynb` §7 |
| `keyword_degrad_exclusive_hits.csv` | The `"degrad"`-exclusive keyword-only records, for manual adjudication | `keyword_search_comparison.ipynb` §6 |
| `figures/` | Publication figures (PDF + PNG), written by the figure cells (§18) | The four figure-producing analysis notebooks |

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

# The independent unit of observation, before any statistical comparison (§25b)
from scripts import cluster_stats as cs
df = cs.attach_cluster_keys(df)   # adds system_pair, system_full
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
| `concurrent.futures` | `ThreadPoolExecutor` in Steps 4, 5.5, 5.6, 5.6b, 5.7, and 5.8 |
| `numpy` | `np.nan` for missing resolution values |
| `scipy` | `mannwhitneyu`, `wilcoxon` and the permutation machinery in `cluster_stats` (§25b) |
| `rdkit` | SMARTS substructure matching for the scope rule's third term (Step 5.6d, §19b). **Optional** — the rule degrades to two terms and records `substructure_term_applied: false` |
| `openpyxl` | Reading the PROTAC-DB gold-standard spreadsheets (§26) |
| `matplotlib`, `seaborn` | In-notebook plots and all publication figures |
| `ipywidgets` | Interactive subsetting widget in Step 6 |
| `pickle` | `.pkl` serialisation for all DataFrames and sets |
| `json` | `ubi_uniprot_dict.json`; `cross_links` field in `df_compound_summary` serialised as JSON string |
| `biopython` | Used in downstream analysis notebooks, not in the main pipeline |
| `networkx` | Used in `dataset_analysis.ipynb` only |
| `ipython` (`%autoreload`) | Used for hot-reloading scripts during development in Steps 5.7/5.8 |
| `plotly` | Used across all analysis notebooks for interactive exploration |
| `sklearn` | `PCA`, `StandardScaler`, `MinMaxScaler`, UMAP input in `binding_site_analysis.ipynb` §10 |

**Pickle format for DataFrames with dict columns:** All nested dict/list columns are stored as Python objects. Loading with `pd.read_pickle()` preserves them. Loading with `pd.read_csv()` turns them into strings — callers must `import ast; ast.literal_eval()` or `json.loads()` to recover the structure.

---

## 14. Validation Test Entries

**Primary — `8vl9`**: a classic ternary Molecular Glue Degrader complex, referenced throughout the main pipeline notebook (provenance, P1/P2 assignment, bound-molecule interaction profile spot-check) and as the canonical spot-check structure in `binding_site_analysis.ipynb` (Figure 4D). Spot-check any new pipeline code with `df_final.loc[df_final["pdb_id"] == "8vl9"]`. P1 = E3 ligase adaptor (CRBN or VHL); P2 = recruited substrate.

**Higher-order edge cases — `9efv` and `9sv3`** (§11a): both contain a single `bm1` bridging three protein entities, producing a 4-body complex (`bridging_topology = "higher_order_4body"`). Use these to validate the higher-order rescue logic and the P1/P2 assignment for entries with more than two proteins.

| Entry | `residueCounts` | Expected `bridging_topology` | Routing |
|-------|----------------|------------------------------|---------|
| `9efv` | `{"5 - bm1": 13, "9 - bm1": 1, "10 - bm1": 1}` | `{"bm1": "higher_order_4body"}` | rescued into a glue / bivalent set (v1.1: `df_mglue`) |
| `9sv3` | `{"3 - bm1": 1, "4 - bm1": 19, "5 - bm1": 14}` | `{"bm1": "higher_order_4body"}` | rescued into a glue / bivalent set (v1.1: `df_mglue`) |

**Covalent molecular hook edge case — `5l6j`** (§11i): `bm12` carries a `"covalent"` value under `atom_atom`. Use to validate `covalent_bm_ids()` / `row_has_covalent_bond()` and confirm routing into `df_mhook`, not `df_mglue`/`df_protac`.

**Strong single-residue rescue edge cases — `8bu9` and `8bum`** (§11j): both contact only ARG928/chain A on one protein side, via cation-π / donor-π interactions, no covalent bond. Use to validate that `row_has_strong_single_residue_interaction()` correctly rescues these into `df_mglue`/`df_protac` (by molecular weight) rather than leaving them excluded or misrouting them to `df_mhook`. The Step 6.1 cell itself prints a routing check for these two PDB IDs at the end of its output.

**Scope-rule edge case — `FAR` (farnesyl, 206 Da)** (§19b): `ligand_class = unclassified` *and*
`frequency_in_pdb` below the threshold, so neither of the original two terms excludes it, and it
ranked as the most versatile "designed" bridging compound until the substructure term was added.
Use it to validate the prenyl SMARTS: `designed_chemistry.apply_scope_rule()` must report
`excluded_by_substructure = True`, `substructure_terms = ["prenyl"]`,
`is_designed_chemistry = False`. `tests/test_designed_chemistry.py` asserts this on a 25-compound
panel that also covers a carotenoid, heme, and in-scope controls.

**Numbering-regression edge case — a site frame carrying only v1.0 column names** (§25c): calling
`numbering_audit()` on a frame with `residues` but not `residues_entityseq` must still produce
rows, and a frame with neither must raise a `KeyError` naming `residues_entityseq`. Guarded by
`tests/test_gold_standard.py`.

---

## 15. Downstream Notebook Contracts

| Notebook | Loads from `outputs/` | Assumes these columns present |
|----------|-----------------------|------------------------------|
| `dataset_analysis.ipynb` | `df_final_all.pkl`, `df_min2rescontact.pkl` (written by Step 6.1 at the default `MIN_RESIDUE_CONTACTS = 2`), `ubi_uniprot_accessions.pkl`, the modality frames (broad and `*_ubipathway`) through `scripts/modality_sets.load_modality_frames` (§15b), and `compound_designed_chemistry.pkl` + `_rule.json` (Step 5.6d — the designed-chemistry verdict, read not recomputed; §19b). | All Step 1–5 columns. P1/P2/`bridging_topology` from Step 5.2; `moa_call`, `size_excluded_bivalency`, `moa_per_bm`, `valid_shared_ligands` for §2b. |
| `small_molecule_compound_analysis.ipynb` | `df_final_all.pkl`, the three `*_ubipathway.pkl` files, all five `compound_*.pkl` lookup tables, `compound_designed_chemistry.pkl` + `_rule.json` (Step 5.6d — the analysis scope, read not recomputed; §19b) | `valid_ligand_entity_to_id`, `compound_fragment_names`; compound tables indexed by `ccd_code` or `fragment_name` |
| `binding_site_analysis.ipynb` | The three `*_ubipathway.pkl` files (concatenated with a `modality` label into `df_ubi_labelled`); separately loads `df_final_with_pisa.pkl` for PISA columns (§5) and expands `pisa_data` into flat `pisa_ip_*` columns at load time — this flat-column convenience is local to this notebook, not a property of the saved file; optionally loads `df_final_with_conservation.pkl` for §7 | `residues_involvement_entityseq`, `valid_entity_sequences_construct`, `anchored_proteins_P1`, `recruited_proteins_P2`, `bm_interaction_profile`, `ubi_uniprots`/`other_uniprots` (§6 UPS/other grouping), `pisa_has_pp_contact`/`pisa_data` (§5, after the PISA merge), `avg_binding_conservation_per_entity` (§7), `avg_pp_conservation_per_entity`/`highly_conserved_pp_residues_per_entity` (§7.1, joined on `pdb_id`+`entity_id`). **Does not use `bsa_sum`** — retired. Builds its per-site frame via `extract_site_descriptors` + `keep_only_bridging_sites` + `keep_low_frequency_sites` (§17). Calls `cluster_stats.attach_cluster_keys()` on `df_ubi_labelled` immediately after the load cell and exposes `PDB_TO_CLUSTER` / `with_cluster()` for every later statistical cell (§25b). §12 converts PDB-observed positions to UniProt numbering through the pipeline's prebuilt bridge, opened read-only (§11m, §24). |
| `ubiquitination_analysis.ipynb` | the three UPS-filtered modalities through `load_modality_frames` (`df_small_glues_ubipathway.pkl` + `df_large_glues_ubipathway.pkl`, `df_protac_ubipathway.pkl`, `df_mhook_ubipathway.pkl`; §15b); **optionally** `df_final_with_pisa.pkl` for the protein–protein interface residues used in the §7 accessibility exclusion (falls back to protein–ligand residues only if absent) | `ubi_uniprots`, `other_uniprots`, `protein_entity_to_uniprot_primary_valid_int_only`, `valid_entity_sequences_construct`; `pisa_data["ip_residues_by_entity_entityseq"]` (matched on `pdb_id`+`entity_id`). Reconstructs its per-site frame via `extract_site_descriptors` + `keep_only_bridging_sites` + `keep_low_frequency_sites` (§17); `residue_count` is `len(residues_entityseq)` (§16 Gotcha 8). Reads `outputs/uniprot_numbering_cache.pkl` **read-only** via `load_prebuilt()` — built by Step 5.6c, never written here (§11m, §24). §14 (`COMPUTE_3D_VALIDATION`) is **enabled by default** and downloads mmCIF files to `outputs/mmcif_cache/`. |
| `keyword_search_comparison.ipynb` | `df_final_all.pkl` plus all six modality files, loaded defensively via a `load_pickle_if_exists()` helper that prints and skips any missing file rather than raising | `pdb_id` only at the comparison-logic level |
| `external_validation.ipynb` | `df_final_all.pkl` plus the three `*_ubipathway.pkl` files, and the three gold-standard files from `../external_data/` named in its own `GOLD_FILES` cell (§26) | `pdb_id`, `primary_uniprot_accessions_valid_int_only_list` |

**A note on the numbering columns, for every consumer.** Since v1.1.3 `df_final_all` carries both
numbering frames (§25d), so an analysis comparing against UniProt, PhosphoSitePlus or mUbiSiDa
positions can read `residues_involvement_uniprot` directly instead of converting. The existing
`load_prebuilt()` + `map_labels()` route still works and still gives the same answer; it is now a
convenience rather than an obligation. **Check `residues_involvement_uniprot_provenance` before
treating an empty list as an absence of contacts.**

### 15a. Notebook presentation conventions

The analysis notebooks are written to read as *narrative + charts*, with the implementation kept out of the way:

- **Long code cells are collapsed by default.** Every code cell longer than 20 lines has its input hidden via cell metadata `metadata.jupyter.source_hidden = true` (JupyterLab's standard input-hiding flag; `metadata.collapsed = true` is also set for nbclassic compatibility). The cell still executes normally — only the source is folded away. Short cells (≤ 20 lines) are left visible. When adding a new code cell that exceeds 20 lines, set the same metadata.
- **Because most code is hidden, every output must be self-documenting.** Each output-producing cell carries its explanation somewhere visible without expanding the code: a descriptive figure `title` (preferred for plots), and/or a short markdown caption immediately before a text/table output. Do not rely on an in-code comment to explain an output — comments are hidden along with the source. A fully code-free reading copy can be exported with `jupyter nbconvert --to html --no-input <notebook>.ipynb`.
- **A figure's title is a claim, and it gets checked like one.** Because the code is hidden, the title and caption are the only description a reader gets, so they must describe what the cell actually computed — not what it was meant to compute. Four defects of exactly this kind have been found and fixed in review: a panel titled "which UPS proteins are the habitual offenders" that plotted recruited targets; a donut subtitled "best classification per position" that summed per-protein maxima; a scope stated as "all bridging compounds" whose content was the PDB's cofactor inventory; and §5.3 described as "the headline modality comparison" for a difference that does not survive the move to the independent unit (§25b). When you change what a cell computes — or when a statistical re-analysis changes what it supports — change its title and caption in the same edit.
- **A tick label stating *n* must state which *n*.** Where a panel shows a distribution over structures but any comparison is made over independent systems, the label carries both (Fig 3C: "56 str.; 29 syst."). Figure 4E, which plots one point per system, says "systems" and nothing else. §25b is why.
- **Numbers quoted in one notebook's prose about another notebook's output go stale.** Where a cross-reference is unavoidable, name the unit and the source notebook rather than hard-coding the value.
- **A median or percentage printed in prose is read from the frame, not typed in.** A hard-coded `0.57` for the H-bond asymmetry median survived three builds before being caught; it is now an f-string over `hbond_by_role.groupby("modality").median()`.

### 15b. The modality frames and the mechanism sections (v1.2)

Four of the six analysis notebooks (`dataset_analysis`, `small_molecule_compound_analysis`,
`binding_site_analysis`, `ubiquitination_analysis`) build their modality frames with
`scripts/modality_sets.load_modality_frames(out_dir, ups)`; `external_validation` and
`keyword_search_comparison` read the same files through their `MODALITY_FILES` lists. The three
analysis modalities are:

| Label | Built from | Note |
|---|---|---|
| `Molecular Glue` | `df_small_glues` ∪ `df_large_glues` (one row per `pdb_id`) | column `glue_size_class` = `small` / `large` / `both`, so any figure can split the glues by size |
| `PROTAC` | `df_bivalent` (broad) or `df_protac_ubipathway` | `moa_call` `bivalent_like` or `ambiguous`, above 600 Da |
| `Molecular Hook` | `df_mhook` / `df_mhook_ubipathway` | unchanged |

`load_modality_frames` raises a `FileNotFoundError` that tells the user to re-run from Step 5.5b when a
file is missing (an `outputs/` folder from a v1.1 or early-v1.2 build holds `df_mglue*` instead).
`overlap_report(frames)` prints how many entries sit in more than one set.

**Consequence for every per-modality number.** The `PROTAC` modality no longer contains large
compounds that the contacts call `glue_like` (they are in `Molecular Glue`, `glue_size_class = large`),
and it now contains `ambiguous` entries. Counts, medians and the clustered statistics of
`binding_site_analysis` change accordingly. The saved outputs of the analysis notebooks are stale until
they are re-run; their opening banner says so, and numbers typed into markdown text were flagged
rather than edited.

`dataset_analysis.ipynb` §2b is the mechanism-call section. It uses `scripts/moa_analysis.py`:

| Function | What it gives |
|---|---|
| `bm_call_table(df)` | one row per bridging bound molecule: `pdb_id`, `bm_id`, `ccd_code`, `moa_call`, `moa_basis`, its own `size_excluded` flag |
| `size_flag_validation(df)` | `size_excluded_bivalency × moa_call` and `× moa_basis` for entries and bound molecules, and the **exceptions** (size-excluded but not `glue_like`) with CCD code and PDB ID; `passed` is true when there are none |
| `ccd_label_conflicts(bm, decided_only, min_structures)` | CCD codes that appear under more than one `moa_call`, with the structure count per label and the PDB IDs per label (`pdb_ids_<label>`); `n_structures_internal_conflict` counts structures where one entry holds the same CCD under two calls |
| `ccd_label_summary(bm, min_structures)` | the headline numbers of the above |

Run the conflicts twice: over all three labels, and `decided_only=True` (`glue_like` against
`bivalent_like`). An `ambiguous` label next to a decided one is often missing data, not a mechanistic
difference. Where one CCD is `glue_like` in one structure and `bivalent_like` in another, the
compound is used differently, which is a finding about the compound; where it differs within one
structure it is a finding about the copies, and `moa_bm_disagreement` flags it.

---

## 16. Common Gotchas for New Code

1. **Never filter by `entity_id == 4` (int) against `interacting_protein_entities_all`** — that list contains strings. Use `str(entity_id)`.

2. **`frequency_in_pdb` maps CCD codes, not entity IDs.** It is built from confirmed `valid_shared_ligands` (post-Step 4), so it only contains frequencies for bridging ligands.

3. **`filter_by_weight` iterates over `frequency_in_pdb.items()` to get ligand IDs, then looks up weight in `valid_ligand_id_to_weight`.** This means it implicitly ignores ligands not in `valid_ligand_id_to_weight` — intended.

4. **`bm_interaction_profile` and `residues_involvement_entityseq` use different residue numbering systems.** The suffix says which: `residues_involvement_entityseq` is entity-sequence (`"99E"`), while `bm_interaction_profile["by_entity_residues"]` entries carry `author_residue_number`, straight from the PDB author numbering. Don't assume these two numbers agree for the same physical residue.

5. **`df_final_minres` is a pruned frame, not a plain row-subset of `df_final`.** `filter_by_residue_contacts()` rewrites the bound-molecule- and entity-keyed dict columns, so a row in `df_final_minres` can have fewer bound molecules, fewer proteins and a different `bridging_topology` label than the same `pdb_id` in `df_final`. Compare like with like: never join per-entity or per-`boundMoleculeId` values across the two frames. The companion `df_below_minres` is returned unmodified.

6. **`ubi_uniprots` values are plain strings (not lists).** `protein_entity_to_uniprot_primary_valid_int_only` already unwrapped lists in Step 3.

7. **`compound_summary` cross-links are stored as a JSON string** (`json.dumps(...)`) for CSV compatibility. Deserialise with `json.loads(row["cross_links"])` before use.

8. **`residueCounts` values are now per bound molecule (fixed), not the raw accession-level total.** The PDBe binding-site API reports `residueCount` grouped by ligand *accession* (CCD), i.e. summed over every physical copy of that CCD in the entity. The old pipeline stored that single inflated number against every `boundMoleculeId` sharing the CCD, so `residueCounts["<entity> - <bm>"]` did not match `len(residues_involvement_entityseq["<entity> - <bm>"])`. Step 4 (pipeline cell 34) now accumulates `len(residue_info)` for the specific `boundMoleculeId`. Downstream site frames take the per-site residue count as `len(residues_entityseq)` directly (§17). When reading older pickles built before this fix, treat `residueCounts` as accession-level and recompute.

9. **`valid_shared_ligands` (confirmed) ≠ `valid_shared_ligands_first_filter` (Step 2).** Always use `valid_shared_ligands` for filtering and annotation.

10. **Multiple interacting pairs per entry.** `interacting_protein_entities` is a list of dicts, not a single dict. `interacting_protein_entities_all` is the flat union.

11. **The broad PROTAC / bivalent set has two different names depending on whether you're reading code or reading disk.** In Step 6.1's own code the in-memory variable is `df_protac` and the threshold is `large_compound_range` — but it is saved as `df_bivalent.csv`/`.pkl`. `pd.read_pickle("../outputs/df_protac.pkl")` will fail. The UPS-filtered variant keeps the `protac` name: `df_protac_ubipathway.pkl`. A `df_bivalent.*` / `df_protac_ubipathway.*` left over from a v1.1 build has the same name but a different content (700 Da boundary, no `moa_call`); `load_modality_frames` refuses it. See §11h, §33b.

12. **Step 6.1 depends on Step 5.5 having already run in the kernel.** `row_has_covalent_bond` and `covalent_bm_ids` are defined in the Step 5.5 cell. A fresh-kernel partial re-run that skips Step 5.5 raises `NameError`. Both are also exported from `scripts/notebook_helpers.py`.

13. **`pisa_data` is a nested dict, not flat columns.** On `df_final_with_pisa` itself there is no `pisa_ip_area` column — use `row["pisa_data"].get("ip_area")`. The flat names exist only inside `binding_site_analysis.ipynb`.

14. **`pisa_ip_n_covalent` is not a molecular-hook indicator.** It counts protein–protein crosslink bonds at the PISA-detected P1–P2 interface. Use `row_has_covalent_bond()` for hooks.

15. **PISA columns require a separate load + merge.** The `*_ubipathway.pkl` files do not carry `pisa_data` — it lives only in `df_final_with_pisa.pkl`. Load and `merge` on `pdb_id`.

16. **`interaction_type` meant two unrelated things, which is why one of them was renamed.** On `df_final_all` the per-boundMoleculeId **topology** dict is now **`bridging_topology`** (§25a). `interaction_type` survives only where it genuinely means an **atomic contact type**: on `df_compound_interactions` and inside `bm_interaction_profile` / `itype_long`. If a frame has both `interaction_type` and `bridging_topology` at the top level, two builds have been mixed, and no rename would fix that. See §19a for the topology column's own gotcha (cofactor contamination).

17. **Three residue-numbering systems coexist; since v1.1 the column names say which.** `_entityseq` = entity-sequence (`label_seq_id`); `_author` = author numbering (`bm_interaction_profile["by_entity_residues"]`, mmCIF coordinates); `_uniprot` = UniProt canonical (UniProt, PhosphoSitePlus, mUbiSiDa). Convert entity → UniProt with `scripts/uniprot_numbering.py` (§11m); convert entity → author with the mmCIF `_atom_site` records (`label_seq_id` → `auth_seq_id`, which is what Bio.PDB keys residues by — the §14 3D validation does this). An unsuffixed position column in new code is a bug: name the frame.

18. **`NaN or 0` is `NaN`, not `0`.** A missing numeric value in pandas is `float("nan")`, which is **truthy**, so `int(row.get("COL", 0) or 0)` returns `int(nan)` and raises `ValueError` for every missing value. Inside a `try/except (ValueError, IndexError): continue` that silently discards rows. This cost the PhosphoSitePlus parser almost all of its input: of 98,094 eligible human `-ub` rows only 285 survived, because only rows with **all three** citation-count columns populated got through. Use `pd.to_numeric(value, errors="coerce")` and fill, outside the `try`. On the v1.1 build the parser retains 98,094 of 98,094 (100.0%), 1,497 with LT_LIT evidence.

19. **A ubiquitination site must be a lysine in the canonical sequence it is filed under.** mUbiSiDa files some isoform positions under the canonical accession, producing duplicate records for one physical site: HBS1L (`Q9Y450`) carries the identical ±6 aa context `LISVLNKSTGEVT` at positions 391 and 622, and `IALELYKDFKELG` at 426 and 657 — 231 residues apart. Two layers catch this: §4 verifies each site's sequence context against the canonical sequence (repairing the position where it can be located unambiguously, excluding it otherwise), and §5 step 6b checks the canonical residue at every pooled position. Both use sequences the §11m bridge already fetched. On the v1.1 build the check passes 1,685 of 1,692 positions (99.6%) — down from a 48.7% failure rate before the peptide-offset fix (gotcha 21), which is what that fix was expected to achieve.

20. **`ubi_uniprots` membership ≠ "is degradation machinery."** The UPS set is keyword-derived and includes ubiquitinated substrates such as KRAS. See §11n before building any claim on E3 labels — including a cluster key (§25b).

21. **A column rename can empty a panel without raising, and the error surfaces far from the cause.** The v1.1 rename made `numbering_audit()` default to `label_col="residues"` and `getattr(row, "sequence")`, which the rename had turned into `residues_entityseq` / `sequence_construct`. Every row was skipped, the audit returned no rows, `mappability_report()` returned a partial dict, and the failure appeared several cells later as `KeyError: 'frac_usable'`. §7 and §12 were unaffected because they call `resolve_site_map()` with explicit arguments. Two rules, both now enforced by tests: a function that resolves a column name should **accept every generation it may meet and raise a named error when none is present**, and a report's empty case must carry **every key** its populated case does. See §25c.

22. **PDBe Solr fields differ from the entry API in BOTH shape and value, and this has gone wrong twice in the same cell.**

    - **Shape.** Most Solr fields are arrays. `str(doc["molecule_type"]).lower().startswith("polypeptide")` is `False` for `["Polypeptide(L)"]`, because that string starts with `['`. Normalise with `external_validation.ipynb`'s `_as_list()` helper.
    - **Value.** On the Solr **search index** `molecule_type` is `Protein` / `DNA` / `RNA` / `Sugar` — the pipeline's own Step 1 field table says so, and Step 3 tests `molecule_type == "Protein"`. `polypeptide(L)` is the **entry/Graph API** convention, a different service. Testing for `polypeptide` against the search index matches nothing.
    - **Name.** The mutual-PPI field is `interacting_uniprot_id` (**singular**), as the pipeline's `FIELDS` list has it; the plural matches nothing and raises nothing.

    The first fix corrected the shape and asserted the cause. The re-run showed `0/293 diagnosed accessions have >= 2 protein entities` — still broken, now for the second reason. Both are now handled by a named `is_protein_entity()` accepting `PROTEIN_MOLECULE_TYPES = ("protein", "polypeptide")`, so one function covers either service.

    **The lesson is about the fix, not the field.** A bug was diagnosed, patched, and declared fixed without the fix being exercised against live data. What caught it was the loud sanity check added *beside* the fix — which now also prints the `molecule_type` values Solr actually returned, so a third round cannot be guesswork. When a bug cannot be verified from here, ship the check with the fix.

23. **A per-entry *p*-value in this dataset is not evidence.** The database is redundant by construction — 322 UPS structures reduce to 90 independent (E3, target) systems. A Mann–Whitney U over entries treats a congeneric CRBN series as 20 independent observations, and that inflation is what carried the project's former headline result into a draft manuscript. Every comparison goes through `scripts/cluster_stats.py`; §25b is the contract.

24. **The build is not monotonic in PDB growth.** A later PDB release can yield *fewer* validated entries, with no code change: 9,265 → 8,234 across one week. Never quote "the current PDB" — quote `SNAPSHOT.json`. §27a.

25. **A printed header is not a column name.** `cluster_stats.format_results()` prints the Benjamini-Hochberg column under the header `p_adj`, but `ComparisonFamily.finalize()` names it **`p_adj_bh`**. Two figure cells read `res_area["p_adj"]` and `res_asym["p_adj"]`, copied from the printed output, and Figure 4 died on `KeyError: 'p_adj'` — in an *annotation*, after every panel had already been drawn. The full column set is `n_a_clusters`, `n_b_clusters`, `median_a`, `median_b`, `rank_biserial_r`, `magnitude`, `p_raw`, **`p_adj_bh`**, `significant_adj`, `n_shared_clusters`, `p_paired_shared`, `n_a_entries`, `n_b_entries`, `r_per_entry`, `p_per_entry`. Both figure sites now wrap the lookup in `try/except`, because **a figure cell should never be the thing that stops a run**: losing an annotation is a far better failure than losing the figure.

26. **A string sentinel defeats an `or 0` guard, and `float()` on it raises.** Step 2 stores
    `protein_entity_to_weight[entity_id] = entity.get("entity_weight", "Unknown")` and then calls
    `float(...)` on it. `float("Unknown")` raises `ValueError`, and the obvious guard
    `float(x or 0)` does **not** help, because a non-empty string is truthy — `"Unknown" or 0` is
    `"Unknown"`. This is Gotcha 18's problem with a different sentinel: `NaN` is truthy, and so is
    `"Unknown"`. It has never fired because every entry reaching the comparison happens to carry a
    numeric weight — measured on the v1.1 build, all 355 protein entities across the 170
    weight-floor misses are `float` — which is luck rather than design, and becomes less likely if
    peptide entities are ever admitted. Use `pd.to_numeric(value, errors="coerce")` and decide the
    fallback explicitly: `0.0`, so that an unknown weight cannot be *shown* to clear a floor and
    the pair is rejected rather than admitted on missing evidence. Fixed in v1.1.1 (pipeline cell
    17, `_entity_weight`).

27. **A miss classifier that tests conditions out of pipeline order produces a confident wrong
    answer.** `classify_miss` reported `failed_mutual_ppi` for 178 of 483 curated structures, the
    largest miss class; relaxing that gate recovers **1** of them. It tested neither of Step 2's
    two remaining conditions, so structures failing either fell through to the mutual-PPI check,
    and it tested Step 1 second-to-last and Step 4 before Step 2. A structure must be attributed to
    the **first** stage that rejects it, because relaxing a late condition cannot recover something
    an early one already discarded. Fixed in v1.1.1; see §26a.
---

## 17. Per-Site Frame Construction and the Ride-Along Ligand Filters

> **Numbering note.** This section's subsections are §17.1 and §17b–§17d. **"§17a" means the
> separate `filter_by_residue_contacts()` reference section further down** — that is what every
> cross-reference to §17a in this file, in README.md and in the notebooks points at. The two were
> numbered independently and the labels have been left alone rather than invalidating references
> in already-published notebooks.

Two analysis notebooks (`binding_site_analysis.ipynb` and `ubiquitination_analysis.ipynb`) flatten the entry-level dataframes into a **per-site frame** with `extract_site_descriptors(df, modality_label=...)`, producing one row per `(protein entity, bound molecule)` contact surface. The columns are `pdb_id, entity_id, uniprot_id, protein_name, role, bound_molecule_id, ligand_id, residues_entityseq, residue_count, sequence_construct, chain_ids, modality`. `role` is UPS-membership-derived (not P1/P2 rank), and `residue_count` is `len(residues_entityseq)` for that bound molecule (not the accession-level total — see §16 Gotcha 8). The two position-bearing columns carry their frame in the name (§25); `residue_count` is a count, not a position, so it does not.

### 17.1 Why the per-site frame needs a residual ligand filter

The entry-level frequency filter (pipeline cell 104) works at the **entry** level: an entry is kept if *any* of its ligands is rare. So an entry retained for a genuine bridging ligand (e.g. a glue) still carries its common cofactors (ADP, ATP, HEM, …) in `residues_involvement_entityseq` / `boundMoleculeIds_filtered`. When `extract_site_descriptors` explodes the entry into per-site rows it emits those cofactor sites too, and they inherit the entry's modality label. Left unfiltered, the site frame mixes true bridging ligands with incidental single-pocket cofactors, which distorts any per-site statistic (Fig 4C ligand-site size, Fig 6B conservation-by-modality, and the ubiquitination accessibility classification behind Fig 7).

### 17b. Two independent filters clean the site frame

The per-site frame is cleaned by **two independent filters** applied to the combined frame (then re-split by modality). They catch different failure modes, so both are run; order does not affect the result (bridging-first by convention):

1. **`keep_only_bridging_sites(site_df, key="entity_id")`** — the structural correctness guard. Retains sites whose bound molecule contacts ≥ 2 distinct proteins *within the same PDB entry*, re-applying ProxiPDB's instance-level bridging test at the per-site level. On clean current data it removes nothing, but it protects against non-bridging rows if upstream data changes (a re-run with different `min_residues`, a future PDBe change). **The default key is `entity_id`, which keeps homodimers** — two chains of the same protein modelled as two entities count as bridging two proteins and are retained. Pass `key="uniprot_id"` to switch to biological identity instead, which treats two chains of the same protein as one and so *excludes* homodimer-only bridges. Homodimers are kept by default.

   **Both notebooks now use `entity_id`.** `ubiquitination_analysis.ipynb` previously defined the function inline with `key="uniprot_id"`, which excluded homodimer-only bridges and left its site counts incomparable with `binding_site_analysis.ipynb`'s. Both now flatten to the same frame and report the same per-site counts. Any figure quoting a per-site `n` from the ubiquitination notebook changed accordingly.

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

**Why this is not the same filter as the designed-chemistry scope rule (§19b).** Both use the
`frequency_in_pdb > 60` threshold, and they are deliberately not merged. This one cleans a
**per-site frame** of ride-along cofactor *sites* within retained entries; the scope rule decides
which **compounds** count as designed chemistry for the compound-level analyses, and carries two
further terms (chemical class and substructure) that have no meaning at site level. Merging them
would make a site-frame hygiene step depend on RDKit.

### 17c. Which notebooks apply the filters, which are safe

- **`binding_site_analysis.ipynb`** and **`ubiquitination_analysis.ipynb`** build from `extract_site_descriptors` and explode `residues_involvement_entityseq`, so both apply `keep_only_bridging_sites` + `keep_low_frequency_sites`. Figure 4C and Figure 7 depend on the cleaned frames. In the ubiquitination notebook `extract_site_descriptors` and both filters are defined inline (cell 5), not imported.
- **`dataset_analysis.ipynb`** and **`small_molecule_compound_analysis.ipynb`** are **safe**: they build from `valid_ligand_entity_to_id` / `e3_df` at the entry/pair level and do not explode `residues_involvement_entityseq`.
- **`external_validation.ipynb`** and **`keyword_search_comparison.ipynb`** work at `pdb_id` level only and build no site frame.

### 17d. Effect on manuscript numbers

Only the per-site tick-label counts (`n` on Fig 4C / Fig 6B) and the site-size / accessibility distributions change. The funnel, mechanism, E3, and compound counts come from entry-level frames and are unaffected.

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
| `PAIR_KEYED_COLUMNS` — `{"<entity> - <bm>": ...}` | `residues_involvement_entityseq`, `residueCounts`, `avg_binding_conservation_per_entity`, `max_binding_conservation_per_entity`, `highly_conserved_binding_residues_per_entity`, `detailed_conservation_data_entityseq` |
| `BM_KEYED_COLUMNS` — `{"<bm>": ...}` | `boundMoleculeIds_filtered`, `bm_interaction_profile` |
| `ENTITY_KEYED_COLUMNS` — `{"<entity>": ...}` | `valid_entity_sequences_construct`, `protein_entity_to_struct_chains_valid_int_only`, `protein_entity_to_author_chains_valid_int_only`, `protein_entity_to_uniprot_valid_int_only`, `protein_entity_to_uniprot_primary_valid_int_only`, `protein_entity_to_weight_valid_int_only`, `ubi_uniprots`, `other_uniprots`, and the four `*_pp_conservation*` columns |
| `ENTITY_TO_BM_COLUMNS` — `{"<entity>": [bm, ...]}` | `valid_interacting_protein_entity_to_bm`, `entities_with_conservation` |
| `CCD_KEYED_COLUMNS` — `{"<ccd>": ...}` | `frequency_in_pdb`, `valid_ligand_id_to_weight` |
| `LIGAND_ENTITY_KEYED_COLUMNS` — `{"<ligand_entity>": ccd}` | `valid_shared_ligands`, `valid_ligand_entity_to_id` |

Handled by dedicated rules rather than a group:

- `anchored_proteins_P1` / `recruited_proteins_P2` — filtered on the stored `boundMoleculeId`
  and `protein_entity` fields, so the `"<entity>-<bm>"` key format is never parsed. **P1 is
  always retained** whenever its bound molecule survives, because P1 is the highest-count
  entity and at least two entities clear the threshold.
- `bridging_topology` — **recomputed**, not filtered. Dropping a sub-threshold protein can turn
  a `higher_order_4body` complex back into a `ternary_3body` one; leaving the Step 5.2 label in
  place would make it stale. (Named `interaction_type` before v1.1.)
- `bm_interaction_profile` — inner `by_entity` and `by_entity_residues` maps are restricted to
  surviving entities; scalars such as `water_contact_count` are untouched.
- `pisa_data["ip_residues_by_entity_entityseq"]` — restricted to surviving entities; all other
  `pisa_data` fields are untouched.
- `interacting_protein_entities` (pairs are kept only when both entities survive),
  `interacting_protein_entities_all`, `primary_uniprot_accessions_valid_int_only_list`
  (rebuilt from the pruned primary-accession map) and `uniprot_names_valid_int_only`.

**Deliberately untouched:** `boundMoleculeIds_all`, `interacting_protein_entity_to_bm`,
`valid_shared_ligands_first_filter`, `ligand_entity_to_id`, `ligand_id_to_weight`,
`annotated_ligand_of_interest` and every `*_all` column — these are immutable provenance
references.

**`df_below` is returned unmodified.** Sub-step 3's rescue paths read its original
annotations, in particular the pre-filter `bridging_topology` used by `filter_higher_order()`.

**Customising the threshold.** `MIN_RESIDUE_CONTACTS` at the top of the Step 6.1 cell drives
the split and the output file names (`df_min{N}rescontact*`). At the default `N=2` the names
are exactly those the analysis notebooks load; at any other value the notebook writes
differently-named files and the downstream notebooks must be pointed at them.

---

## 18. Publication Figure System

Publication figures for the manuscript are generated by self-contained cells added at the **end** of four analysis notebooks, using one shared style module.

- **`scripts/plot_style.py`** defines the shared publication style, imported once at the top of each analysis notebook. Key exports: `apply_style()` (sets matplotlib rcParams — safe to call repeatedly, non-destructive), `PROXI_COLORS` (Okabe–Ito-derived colour-blind-safe palette, plus `darkviolet` for mechanism classification), `MODALITY_COLORS` (fixed per-modality colours — the same colour for a modality in every figure: glue = blue, PROTAC = orange, hook = green), `MODALITY_COLORS_LIGHT` (a lighter tint of each, derived from `MODALITY_COLORS` via the `_lighten()` helper so the two can never drift out of sync), `METHOD_COLORS` (experimental-method palette, deliberately disjoint from `MODALITY_COLORS` so a colour never means two different things across figures), `modality_key(label)` (normalises a plural/display label like `"Molecular Glues"` to its dict key), `MECHANISM_COLORS` + `MECHANISM_ALPHA` (PISA mechanism-call colours — `"direct contact"` and `"weak/ambiguous contact"` deliberately share one base colour, `darkviolet`, distinguished only by alpha, since the two differ by where a tunable significance cutoff falls, not by an unrelated hue), `cm(width_mm, height_mm)` (mm → inches figsize helper; JCheminform single column 85 mm, double column 170 mm), `save_fig(fig, path_stem, formats=("pdf","png"))` (multi-format save, `pdf.fonttype = 42` so text stays editable), `panel_label(ax, "A")` (bold panel labels above the top-left corner), and `style_fig(fig, height=None)` (Plotly layout styling for the notebooks' own interactive exploratory charts).
- **`MODALITY_COLORS_LIGHT` / `METHOD_COLORS` / `modality_key()` / `style_fig()` used to live in a separate top-of-notebook cell in `dataset_analysis.ipynb`.** That cell defined its own, different colour palette (teal-green/orange/purple), which silently shadowed `plot_style.py`'s `MODALITY_COLORS` for every chart in that notebook and was the root cause of a colour-mismatch bug in Figure 2 panel B. The cell has been deleted and all four names migrated into `plot_style.py`, so there is now exactly one definition of the modality palette for the whole project.
- **Figure output location: `../outputs/figures/`, not `figures/` inside `notebooks/`.** `save_fig()` creates its own target directory from the path it is given.
- **Figure placement:** the import cell goes at the top of each analysis notebook; Figure 2 → `dataset_analysis`; Figures 3, 4, 6 → `binding_site_analysis` (in that order); Figure 5 → `small_molecule_compound_analysis`; Figure 7 → `ubiquitination_analysis`. Figure 1 (the pipeline schematic and funnel) is drawn by hand from the Step 1–6 counts. Figure 4's panels C and D are swapped relative to their original build order (population-level residue-count violin now C, the single-example 8vl9 residue-level profile now D), so a population-level view precedes the illustrative worked example.

  **Figure 4 gained a panel E in v1.1**: H-bond asymmetry, one point per independent (E3, target)
  system. It exists because the cluster-aware re-analysis (§25b) left that the only surviving
  modality difference, while interface area — which does *not* survive — already had a panel (3C).
  A figure set that gives the null result a panel and the positive result none misrepresents the
  analysis. Panel 3C's title now states the null, read from `res_area` rather than typed in, and
  its tick labels carry both the structure count and the system count.
- **No hardcoded statistics.** Each figure cell derives its numbers from a frame the notebook already builds (e.g. Fig 4 from `itype_long`; Fig 4E from `hbond_by_role` + `PDB_TO_CLUSTER`; Fig 5B from `df_compliance_mod`; Fig 6C from `full_df_final`). The cells find these frames in scope only after a full top-to-bottom run; running out of order can leave a source frame undefined. Every cell degrades gracefully — a missing column prints a placeholder rather than crashing.
  **Figure S1 (supplementary), added in v1.1.2 and folded into Figure 4 as panels D and E on 2026-12-01**, plotted per-entry against per-system effect size
  for every comparison in the three families, plus the redundancy behind each. It is the
  methodological exhibit for §25b and needs no computation beyond what sections 3, 5.3 and 6.3
  already produce. Panel B labels every bar with its section, because "Glue vs PROTAC" names two
  different comparisons in two different families — a figure that looks fine and is ambiguous is
  worse than one that looks wrong.

- **The figures are descriptive; the inference lives in the text and in `binding_site_clustered_statistics.csv`.** No panel annotates a *p*-value except Fig 4E, which quotes the BH-adjusted figure for the one surviving claim, at the unit it was computed on. `pisa_ip_p_value` in Fig 3D is PISA's own per-structure interface-significance value, not a group comparison.
- **Bugfix dependency (§17):** Fig 4C (ligand-site size) and Fig 7 (ubiquitination accessibility) read the per-site frame, so they depend on `keep_only_bridging_sites` + `keep_low_frequency_sites` having cleaned the ride-along cofactor sites and on the per-bm `residue_count` fix.

---

## 19. Protein-Partner Topology and Ligand Chemical Classification

Two related, initially-surprising findings came out of trying to answer a simple-sounding
manuscript question — "how many entries involve exactly two protein partners, and how many
involve more" — using `df_all["bridging_topology"]` (the topology dict; see §16 Gotcha 16 for why
it was renamed).

### 19a. The naive topology count is dominated by cofactor false positives

`bridging_topology`'s bmIds are restricted to `valid_shared_ligands`, which only enforces the
**bridging test** (contacts ≥2 protein entities) — it is built at Step 5.2, before any
ligand-frequency filtering. A promiscuous cofactor (ADP, ATP, a membrane lipid) can genuinely
touch 3+ protein chains in a symmetric oligomer or crystal packing without being a designed
higher-order induced-proximity event. A first, naive per-entry classification (any bridging
molecule higher-order ⇒ entry is higher-order, mirroring Step 6's own `is_higher_order_row`
convention) gives, on the v1.1 build (n = 8,234):

```
exactly two protein partners          6,785  (82.4%)
higher-order (>2 protein partners)    1,449  (17.6%)
```

Restricting to bridging molecules whose ligand has `frequency_in_pdb <= 60` — i.e. dropping bmIds
whose ligand is a common cofactor — gives a completely different picture:

```
exactly two protein partners                3,176  (38.6%)
higher-order (>2 protein partners)            465  ( 5.6%)
no low-frequency bridging molecule          4,593  (55.8%)
```

**4,803 entries (58.3%) change classification under the correction.**

**55.8% of the full validated dataset has no bridging ligand at all once common
lipids/cofactors are excluded** — its sole basis for ProxiPDB membership is a promiscuous
cofactor, most often a structural membrane lipid (CLA, BCR, CDL, SPH, MYR, 3PE, PC1, PLM, LHG,
LMG, LMT dominate the dropped-ligand list) rather than a nucleotide cofactor. This makes sense
given the database's scope: it validates any entry where a single ligand bridges ≥2 proteins
anywhere in the PDB, not just designed degraders and glues, and cryo-EM membrane-protein
structures are lipid-rich by nature. It is a real property of casting a wide net, not a pipeline
bug, but a naive two-vs-more statistic reported without this correction is materially misleading.

### 19b. The designed-chemistry scope rule has three terms, and needs all three

`frequency_in_pdb` answers "is this drug-like", not "is this a natural glue". The frequency
correction is a defensible proxy for filtering toward drug-like glue candidates, but it cannot
distinguish "this is a boring crystallization additive" from "this is a genuine natural glue"
(e.g. cardiolipin bridging respiratory-supercomplex subunits) — both are common, non-drug-like
ligands by the same metric. That distinction needs a **chemical**, not a popularity-based,
classification: hence `compound_ligand_class` (Step 5.6b, §12), built from ClassyFire (structural
taxonomy, queried by InChIKey) and PDBe's curated cofactor list (one unparameterised call: 27
CoFactor-database classes; enzyme-cofactor scoped, so ATP/GTP may be absent), plus `compound_type`
for saccharides. `ligand_class` is an **annotation, not a filter**: cross-tabulate it against the
topology classification (`dataset_analysis.ipynb`, after the topology diagnostic) to find
natural-glue candidates directly — non-drug-like chemistry that nonetheless bridges >2 proteins.
On the v1.1 build that cross-tab yields **24 natural-glue candidates** (down from 92 on the
previous build, as the dataset itself shrank — §27).

**Coverage caveat — `ligand_class` cannot substitute for the frequency filter.** ClassyFire has no
record for the majority of PDB chemical components (a 404 means "not yet classified", and the
service has not been updated since 2023 — §7k), so **over 80% of bridging CCDs are
`unclassified`**. A `ligand_class`-only scope rule removes under 10% of compounds and leaves
adenosine/ATP, guanosine/GTP, carotenoid, steroid, porphyrin and Fe–S-cluster chemistry inside it.

**But the union of two terms was not enough either.** The v1.0 rule was
`ligand_class ∈ (cofactor, lipid, saccharide)` **or** `frequency_in_pdb > 60`. On the previous
build it left prenyl, polyene and porphyrin chemistry in the designed set, and FAR (farnesyl,
206 Da) was *still* reported as the most versatile designed bridging compound. The survivors are
simultaneously `unclassified` by ClassyFire **and** rare enough to pass the frequency term, so
neither term sees them. §23c records the measurement that established this.

**The v1.1 rule therefore has a third, structural term.** A bridging CCD is **excluded** if **any**
of three terms excludes it:

| Term | Test | Excludes, v1.1 build |
|---|---|---|
| chemical class | `ligand_class ∈ (cofactor, lipid, saccharide)` | 108 |
| frequency | `frequency_in_pdb > 60` | 215 |
| **substructure** | RDKit match for prenyl, polyene, tetrapyrrole, and (added 2026-11-17, below) glycan, polyether or peptide chemistry | 135, of which **98 are caught by this term and no other** |

2,425 bridging CCDs → **1,952 in scope (80.5%)**, 473 excluded. Families firing: polyene 52,
prenyl 49, tetrapyrrole 46. Every one of the 106 compounds caught only by the substructure term is
`ligand_class = unclassified` with low PDB frequency — exactly the hole the term was built to
close.

The SMARTS definitions live in `scripts/designed_chemistry.py` as `SUBSTRUCTURE_RULES`:

| Family | Test | Minimum |
|---|---|---|
| prenyl | `[CX4H3][CX3]([CX4H3])=[CX3H1][CX4H2]` (terminal isoprene) or `[CX4H3][CX3](=[CX3H1][CX4H2])[CX4H2]` (internal) | 2 units |
| polyene | `[CX3;!a]=;!@[CX3;!a]-;!@[CX3;!a]=;!@[CX3;!a]-;!@[CX3;!a]=;!@[CX3;!a]-;!@[CX3;!a]=;!@[CX3;!a]` (acyclic bonds only) | 1 match |
| tetrapyrrole | structural, not a single SMARTS: ≥ 3 five-membered rings each with exactly one N, ≥ 4 ring nitrogens, ≥ 20 heavy atoms | — |

| glycan | structural: sugar rings joined through a bridging oxygen; score = size of the largest joined group | 3 rings |

**Glycan family (added 2026-11-17).** Term 1 excludes `saccharide` only where ClassyFire has a record. JSG, a
lipopolysaccharide fragment (200 heavy atoms, five entries, `unclassified`, `frequency_in_pdb` 16), passed all three
terms and sat in the in-scope B3 and two-site tables. A survey of the in-scope compounds with at least 100 heavy atoms
found 11 compounds (21 entry-compound pairs); the 58 compounds whose class mentions carbohydrate were all already out of
scope. A *sugar ring* is a saturated five- or six-membered ring with one ring oxygen, otherwise sp3 carbon, and at least
three exocyclic O or N substituents on its carbons; two rings are *joined* by a two-connected oxygen bonded to a carbon of
each. Three or more joined rings exclude the compound. One sugar on an aglycone, a disaccharide and the ribose of a
nucleotide stay in scope (a deliberate threshold, like the prenyl one); natural-product trisaccharide glycosides do not.
Structural, not a SMARTS, for the same reason as tetrapyrrole. The orthoester oxygen of an orthosomycin (evernimicin) lies in a
second ring and also joins the sugar rings it bridges; the ring oxygen of a sugar joins nothing.

**Polyether family, and peptides as a label (same day).** The maintainer identified the 11 large in-scope compounds: JSG, WJR, WJW and L0W are
lipopolysaccharide fragments (glycan), LRM (an mRNA cap analogue, not a peptide as first thought) and IZL (a glycolipid with 1->6 linked sugars, likewise not a peptide), YF8, A1BAF and A1B0Y valid PROTACs, 6O1 evernimicin (an oligosaccharide
antibiotic) and DR6 a Triton X-305 fragment (a detergent). So the heavy-atom count cannot be the filter (PROTACs of 102-112 heavy
atoms are in scope; a ceiling would remove them). *Polyether* is a fifth exclusion family: the largest group of non-ring oxygens joined
through -CH2-CH2- links; 12 or more excludes (a PEG linker with 11 units passes, a 30-unit detergent does not); the threshold is
declared, not fitted. *Acyl lipid* is a sixth: two or more connected groups of at least ten acyclic sp3 carbons bonded only to carbons (lipid A analogues such as L0W, phospholipids, glycolipids); a PROTAC alkyl linker or a lysophospholipid has one chain. *Metal cluster* is a seventh (added 2026-11-17): two or more metal atoms joined directly or through one shared atom (mu-S, mu-O); a mononuclear compound never fires. The `acyl_lipid` family was kept after the maintainer reviewed its effect on the synthetic alpha-GalCer analogues (designed CD1d ligands, e.g. JTM, JUD, 07P), which it excludes. **Defect found and fixed on the 2026-11-17 run:** the *tetrapyrrole* test (three or more five-membered one-nitrogen rings, four ring nitrogens, 20 heavy atoms) did not ask whether the rings were linked, so a VHL-based degrader (YFH: thiazole, pyrrolidine and a bicyclic pyrrolidine on separate arms, plus piperazines) was excluded as a porphyrin; the rings must now be linked (shared atom, direct bond, or one meso carbon between them (it may carry a substituent: cobalamin has a methyl on two of its meso carbons); bridging atoms with a carbonyl or a heteroatom do not count, so a proline oligomer is not a tetrapyrrole). This rule is unchanged since v1.1, so **every earlier build, including the v1.1 scope counts and the figure of compounds caught only by the substructure term, may have excluded degraders it should have kept**; the size of the effect is not known until Step 5.6d is re-run and `check_56d_cell3.py` lists the released compounds. The glycan test also counts 1->6 links (ring-O-CH2-ring), which the first version missed (IZL). **Peptides are not excluded from the database or from the compound analysis** (the scope verdict keeps them in), but Step 6.1 takes their entries out of the modality subsets (below). A peptide can be a genuine induced-proximity compound (a cyclic peptide glue), so
the verdict frame carries a label beside the verdict: `n_peptide_bonds` (N-C(alpha)-C(=O)-N amide bonds, one per carbonyl) and
`is_peptide` (5 or more: a linear hexapeptide or a cyclic pentapeptide; a VHL ligand has 2, a linear pentapeptide 4; **or a macrocycle with `PEPTIDE_MIN_RING_AMIDES` = 5 amide bonds, any C(=O)-N, in one ring of 12 or more atoms: `n_ring_amides`**, added 2026-11-18 so that a cyclic peptide whose residue was replaced by a spacer is not split from its scaffold-mates; natural cyclopeptides have 4, macrolactams 3, macrocyclic degraders and glues 2 or fewer). The label never changes
`is_designed_chemistry`; it is empty (None), not False, when RDKit or the SMILES is missing, and the rule JSON records
`peptide_label_applied`, `peptide_min_bonds`, `n_peptide`, `n_peptide_in_scope`. `entry_peptide_flag(df, verdict)` gives the per-entry
label (any bridging compound a peptide) and raises on a verdict table written before the label existed.
**Macrocycle label (added 2026-11-17).** The verdict frame also carries `max_ring_size` (largest ring of the smallest set of smallest rings; 0 without a ring) and `is_macrocycle` (`max_ring_size >= MACROCYCLE_MIN_RING`, 12). A label, not a term: `is_designed_chemistry` is unchanged and no entry is removed from a subset (unlike the peptide label, which routes entries to `df_peptide`). Its purpose is the designed macrocyclic peptidomimetics (the cyclophilin-RAS tri-complex glues, macrocyclic degraders), which have three or four alpha-amino-acid amide bonds in a ring beside non-peptide units and so lie below `PEPTIDE_MIN_BONDS`; lowering that cut-off to four would also label a VHL-based degrader. A series is selected by combining `macrocycle_ligand` with `n_peptide_bonds`. Per-entry columns (`annotate_macrocycle_ligands`, `row_macrocycle_columns`): `macrocycle_ligand`, `max_ring_size` (Int64) and `macrocycle_ligand_ccds`, written by Step 5.6d into `df_final_all` and recomputed in `_prune_row` by Step 6.1; `n_peptide_bonds` and `max_ring_size` are maxima over the entry's compounds and can come from different compounds. A verdict table without the label raises `KeyError` (re-run Step 5.6d). The ring-size criterion uses the SSSR, so a macrocycle with a transannular bond can be split into smaller rings and missed. The rule JSON records `macrocycle_label_applied`, `macrocycle_min_ring`, `n_macrocycle`, `n_macrocycle_in_scope`.
**Per-entry columns** (`annotate_peptide_ligands`, `row_peptide_columns`): `peptide_ligand` (bool: at least one bridging compound is a peptide), `n_peptide_bonds` (Int64: the largest count over the entry's bridging compounds; `<NA>` when no compound has a label) and `peptide_ligand_ccds` (list of the peptide CCDs). Step 5.6d writes them into `df_final_all.pkl/.csv`; Step 6.1 re-annotates `df_final` and recomputes them inside `_prune_row`, so after the residue-contact pruning the label describes only the compounds that still bridge (an entry whose peptide CCD was pruned away stops being a peptide entry). An old verdict table without the label columns raises, it is never read as "no peptides". `peptide_ligand` is not `has_peptide_partner`: the former says the *bridging compound* is a peptide, the latter that a *protein partner* is peptide-sized (§2). `modality_sets.load_peptide_frame(out_dir, ups=False)` reads the subset. **Routing (Step 6.1, `route_peptide_entries`):** every entry with `peptide_ligand` True is removed from `df_small_glues`, `df_large_glues`, `df_bivalent`, `df_mhook` and their `_ubipathway` variants, and written to `df_peptide` (the core stream plus the rescued and covalent peptide entries, one row per `pdb_id`) and `df_peptide_ubipathway`. The label is per entry, so an entry that holds a peptide *and* a non-peptide labelled bridging compound leaves the modality subsets with its peptide; Step 6.1 prints how many such mixed entries there are. Without the label (no verdict table) nothing is routed and Step 6.1 says so. Required order after this change: re-run Step 5.6d, then Step 6.1. Consumers:
`small_molecule_compound_analysis` splits `ccds_scope` (small molecules) from `ccds_peptide` and analyses the peptides in a last
section (`outputs/compound_peptides.csv`: entries, mechanism calls, physicochemical columns); `dataset_analysis` has `is_peptide(ccd)`.
The label is also a persistent per-entry column (see above). Step 6.1 routes the peptide MOLECULE, not the entry (§33f): the other molecules of a peptide-holding entry stay in their subsets. Not yet measured: Step 5.6d must be re-run, and its report lists the compounds only
the substructure term catches (the names to check are JSG, WJR, WJW, L0W, 6O1 and DR6; LRM is a cap analogue and stays in scope, IZL must be excluded by the glycan term once 1->6 links count;
YF8, A1BAF and A1B0Y stay in as non-peptides). Step 5.6d on the 2026-11-11 build with a cut-off of 6 found one compound (7Q3, one entry); four more have five bonds (UZZ, A1LU4, A1LU7, 7QG: cyclic peptides, cilengitide-like and lysine-bridged macrocycles). Every compound with five or more bonds was a peptide on inspection, while at four the group is mixed (macrocyclic peptidomimetics, peptidic protease inhibitors and a VHL-based degrader), so `PEPTIDE_MIN_BONDS` was set to 5. The 4-bond macrocycles (about 15, the 7Q3 series) are not labelled; a macrocycle criterion would be needed for them. Everything downstream of the verdict changes.

Tetrapyrrole is deliberately structural rather than a porphyrin SMARTS, because the macrocycle
appears in too many oxidation and metalation states (heme, chlorophyll, cobalamin, bilin,
sirohaem) for one pattern to cover without also matching unrelated polypyrroles.

Two design rules in that module matter when extending it:

- **An unparsable SMILES is counted and reported, never treated as an exclusion.** A
  cheminformatics failure must not silently become a chemical verdict.
- **Without RDKit the rule degrades to its first two terms** and records
  `substructure_term_applied: false` in `compound_designed_chemistry_rule.json`, so a build made
  without RDKit is identifiable rather than quietly different. The same pattern already applied to
  the class term (`class_term_applied`).

**Where it is applied.** Once, in pipeline **Step 5.6d**, which writes
`compound_designed_chemistry.pkl` with the verdict and the reason per CCD plus the rule as a
quotable JSON string. `small_molecule_compound_analysis` (§2–§8, as `ccds_scope`) and
`dataset_analysis` (§2/§11, as `is_designed_chemistry()`) both read that table rather than
applying the rule themselves: two notebooks implementing one decision is how a figure in one comes
to contradict a figure in the other (§24, §23f). Neither carries a fallback implementation — a
missing table raises an error naming Step 5.6d, deliberately. Each consumer prints the split
between the three terms so the contribution of each stays visible.

### 19c. Where the diagnostic and annotation code live

- **Topology diagnostic + frequency correction:** `dataset_analysis.ipynb`, inserted after the
  "Key Numbers at a Glance" cell. Classifies each entry via `bridging_topology` +
  `boundMoleculeIds_filtered` + `frequency_in_pdb`, reporting the naive count, the
  cofactor-corrected count, which ligands drove the correction (with per-ligand instance count,
  distinct-entry count, and `frequency_in_pdb` value shown together), and the corrected
  higher-order entries' N-body sub-breakdown.
- **`compound_ligand_class` fetch:** main pipeline, Step 5.6b (after Step 5.6, before Step 5.7) —
  depends only on `compound_summary`'s `inchikey` column. ClassyFire is rate-limited (§7k).
- **`compound_ligand_class` analysis + cross-tab:** `dataset_analysis.ipynb`, immediately after
  the topology diagnostic.
- **The designed-chemistry verdict itself:** main pipeline, Step 5.6d (immediately after 5.6c),
  because both the compound and dataset notebooks need it and must agree (§24). The scope logic
  including the SMARTS terms is in `scripts/designed_chemistry.py`, unit-tested against a
  25-compound panel (§20).

### 19d. Murcko-scaffold count tie-break (unrelated bug, found the same week)

`small_molecule_compound_analysis.ipynb`'s scaffold-assignment cell picked one representative
CCD per entry via `list(set(valid_lig_dict.values()))` — Python's `set` iteration order for
strings is randomized per-process, so which CCD "won" the tie-break when an entry had several
candidates (only some with scaffold data) varied between kernel restarts (1,059 vs. 1,079
distinct scaffolds observed from identical underlying data before the fix). Changed to
`sorted(set(valid_lig_dict.values()))` for a deterministic tie-break; confirmed fixed.

**The count itself is run-dependent and must be re-derived, not quoted from here.** The v1.1 build
prints **1,189 scaffolds over 2,660 entries** within the designed-chemistry scope. (A scoped count
can exceed an unrestricted one because each entry contributes the scaffold of its first *in-scope*
CCD, so the two use different representative compounds — it is not a superset/subset
relationship.) Take the number from the notebook's own output.

**Related: do not compare `unique scaffolds / total entries` between groups.** That ratio falls
mechanically as the denominator grows, so it cannot support the "track the field's diversity over
time" use it was once proposed for. The notebook reports Hill numbers and a rarefied richness at a
fixed sample size instead, which are comparable across unequal *n* — current build: `hill_q1` 515.6
effective scaffolds, inverse-Simpson 100.5, top-scaffold share 8.3%, singleton share 73.5%,
rarefied richness at n=150 of 117.3, top scaffold benzene (208 entries).

The large rise in effective diversity relative to earlier builds is the third scope term working
as intended: the previous figures were dominated by nucleotide- and cofactor-bridged entries.
---

## 20. Unit Test Suite

A deliberately small pytest suite. It peaked at 477 tests during v1.1 development and was cut back
to **148** (216 cases with parametrisation), ~35 s, zero network calls. The cut was not
housekeeping: a suite that tests everything tells you nothing about what matters, and 477 tests
across eleven scripts meant the project could not see which of its tests were load-bearing.

### The criterion

A test earns its place by doing one of four things. If it does none of them, it is noise.

| Keep it when it… | Why |
|---|---|
| **guards an external contract** — a response shape, a status code, a field convention, a size cap, row alignment | these change underneath us, silently, and we cannot see it happen |
| **pins a defect that actually occurred** | the only proof that a specific past failure cannot recur |
| **encodes a non-obvious invariant** that could be violated without anything raising | e.g. the pruning contract, singleton-not-pooled, the empty-list-never-a-guess rule |
| **is a property or round-trip test over randomised input** | one test, many cases, and it finds what enumerated cases miss |

Cut it when it asserts on printed prose, tests a one-line function whose behaviour is obvious from
its name, is one of several near-identical variants of the same guard (keep the one with the
riskiest input — usually `NaN`, since `NaN or 0` is `NaN`), re-tests a branch already covered
through another entry point, or asserts that a declared constant equals itself.

**The strongest signal that the balance was wrong:** before this pass, `precision_audit` — a
once-per-release tool whose output a human reads — had 56 tests, while the PDBe Solr field
convention that broke the miss diagnostic *twice* had none, because its helpers lived in a notebook
where no test could reach them. Those helpers are now in `scripts/gold_standard.py` and tested; the
notebook imports them rather than keeping its own copy, so the tested code and the running code are
the same code.

### Structure

```
tests/
  conftest.py                      # shared fixtures (sample frames, mock profiles)
  test_gold_standard.py        # 21  external files, miss classes, Solr field conventions (§26)
  test_retrieval_scripts.py    # 18  response handling: size caps, statuses, row alignment, caching
  test_cluster_stats.py        # 15  independent unit, effect sizes, BH, permutation (§25b)
  test_designed_chemistry.py   # 14  the three-term scope rule + the 25-compound panel (§19b)
  test_pisa_logic.py           # 14  PISA response parsing and role resolution
  test_notebook_helpers.py     # 13  the pruning contract and its invariants
  test_precision_audit.py      # 12  stratification, Wilson at the extremes, scopes, encodings (§29)
  test_precision_audit_vocabulary.py # 23  bridge_class, role reasons, the three readings, checks (§29c, §29h)
  test_named_lipids.py         # 7   the named-lipid list of the scope rule, and its layer (§45)
  test_compound_cache.py       # 11  status vs absence, retry sweep, cache fallback (§7d, §27b)
  test_uniprot_frame_upstream.py # 11  the upstream UniProt frame and its contract (§25d)
  test_conservation.py         # 10  conservation response parsing and the computation
  test_pisa_sensitivity.py     #  9  threshold grid, the two fractions, the verdict (§30)
```

The authoritative count is whatever `uv run pytest tests/ -q` prints — re-derive it rather than
quoting this line.

`test_plot_style.py` was **deleted**. `cm()`, `modality_key()` and `_lighten()` are one-liners, and
the figure bug that actually happened (a cell reading `p_adj` when the column is `p_adj_bh`) is not
the kind of defect those tests could catch. A broken figure is visible in the figure.

### Where the weight sits

**A third of the suite is external-contract handling**, which is the right shape for a pipeline
whose inputs are five live services:

- `test_retrieval_scripts.py` — the PISA 25 MB size cap enforced on decompressed bytes and without
  a `content-length` header; 404 distinguished from a network error; per-entry status and row
  alignment; the conservation cache staying bounded over a long run without costing re-fetches.
- `test_compound_cache.py` — the defect that cost a build: a timeout and a genuine 404 must not
  both return `None`. Also that the cache never resurrects a real 404, and that a corrupt or
  wrong-type cache file loads empty rather than raising.
- `test_gold_standard.py` — the Solr `molecule_type` convention (`Protein` on the search index,
  `polypeptide(L)` on the entry API) and the singular `interacting_uniprot_id`, tested for **shape
  and value separately**, because the first fix corrected the shape, declared victory, and left the
  value wrong. Three tests also parse the real `external_data/` files through a module-scoped
  fixture, so an upstream file that changes column or ID format fails here.
- `test_pisa_logic.py`, `test_conservation.py` — the response-parsing helpers, including the
  shape-robustness guards (a non-dict where a dict is expected, `NaN` where a mapping is expected).

### Regression guards for silent defects

These cover bugs that produced a plausible number rather than an error, which is the only situation
where a test is the sole defence:

- **the 25-compound panel** in `test_designed_chemistry.py` — farnesyl (prenyl), a carotenoid
  (polyene), heme (tetrapyrrole), plus in-scope controls that must not be excluded. The two-term
  rule passed farnesyl as designed chemistry across three builds with nothing failing.
- **the v1.1 guards** in `test_uniprot_numbering.py` — both column generations accepted, a **named**
  `KeyError` when neither is present, and `mappability_report`'s empty case carrying every key its
  populated case does. The rename emptied the audit panel and surfaced as
  `KeyError: 'frac_usable'` several cells later (§25c).
- **the empty-list contract** in `test_uniprot_frame_upstream.py` — an unconvertible site is an
  empty list and never an approximate position, with provenance recorded. Several branches, because
  this is the contract the release makes to every downstream consumer (§25d).
- **the pruning invariants** in `test_notebook_helpers.py` — `filter_by_residue_contacts` is
  checked against an independent implementation of the PDBe bridging rule over randomised contact
  topologies, plus a structural invariant that no surviving row references a pruned entity or bound
  molecule. This is the heaviest-weight test in the suite and the reason `df_final_minres` can be
  trusted not to be a half-pruned frame (§16, gotcha 2).
- **the grid-point selection** in `test_pisa_sensitivity.py` — the default must be compared against
  the strictest point *by name*; sorting the grid by `(area, p)` put the strictest p first and last
  and printed a meaningless `0.0% -> 0.0%`.
- **the worklist encodings** in `test_precision_audit.py` — utf-8, utf-8-sig and cp1252, because a
  file adjudicated in Excel comes back in whatever that spreadsheet chose and one smart quote makes
  a plain read raise.

### What is NOT tested, deliberately

- Live network calls. Response *handling* is tested against fake sessions; the calls themselves are
  exercised by running the notebooks.
- Printed report wording. Report text is documentation, and asserting on it breaks on rewording
  rather than on behaviour. Where a printed label is itself the safeguard — `format_results`
  marking the per-entry column "inflated; do not quote" — exactly one test covers it.
- Plotting side effects (`apply_style`, `save_fig`), dataframe row counts, specific data values,
  notebook orchestration cells.

### Conventions

- **No HTTP-level mocking.** Fake session objects are passed in where response handling is under
  test; everything else is a pure function called directly.
- **A test asserting on formatted output flattens line wrapping first** (`_flat()` in
  `test_pisa_sensitivity.py`), or it fails on a reflowed paragraph.
- **Parametrise rather than copy.** Several near-identical cases belong in one
  `@pytest.mark.parametrize`, which is why 148 functions collect as 216 cases.
- `pytest>=7.0` and `pytest-mock>=3.10`. `scipy` and `openpyxl` are runtime dependencies of
  `cluster_stats` and `gold_standard`. `rdkit` is optional: the tests needing it skip cleanly, and
  one asserts the no-RDKit degradation path explicitly.

### Before adding a test

Name the failure it would catch, and say whether that failure would be silent. If you cannot, the
test is documentation of behaviour rather than a defence against breaking it, and this file is the
better place for it.

---

## 21. Build Provenance — `outputs/SNAPSHOT.json`

The pipeline's final cell writes a provenance stamp. It is the **only** place a build's entry
counts should be quoted from; every count in this file and in README.md is illustrative and
drifts between runs — **and not only upward; see §27.**

A v1.2 stamp adds `weight_bands_da` (`small_glues`, `large_compounds`, `mhook`) and `moa_size_exclusion_da`; its
`pdb_release_date` is the `PDB_RELEASE_DATE` setting, not a date read from the clock. The example below is
the v1.1.0 stamp, kept for orientation.

```json
{
  "proxipdb_version": "1.1.0",
  "pipeline_git_commit": "6e8459eadffc31e04543e261bf9cdb9ed1e43c3e",
  "pdb_release_date": "2026-10-14",
  "build_datetime_utc": "2026-10-17T00:00:00Z",
  "n_validated_min1res": 8234,
  "min_residue_contacts": 2,
  "n_validated_minres": 5953,
  "newest_deposition_year": 2026
}
```

v1.1-build subset sizes, for orientation only (re-derive from the notebook; the v1.1 bands were glue
200–700 Da and bivalent 700–1700 Da, v1.2 uses 150–600 Da and 600–1700 Da, so the counts do not carry over):

| Subset | Broad | UPS-filtered |
|--------|-------|--------------|
| Molecular glues (200–700 Da) | 2,002 | 160 |
| Bivalent / PROTACs (700–1700 Da) | 679 | 117 |
| Molecular hooks (covalent, 200–1700 Da) | 955 | 46 |

Funnel on that build: 30,160 unique candidate entries at Step 1 → 10,467 after Step 2 → **8,234**
validated at Step 4 (`min_residues=1`) → **5,953** at `MIN_RESIDUE_CONTACTS = 2`. Rescues from the
below-threshold stream: 6 higher-order, 519 strong single-residue (458 → glue, 39 → protac), 65
excluded as weak single contacts. 2,437 entries carry a covalent protein–ligand bond before the
weight and frequency filters.

Composition: 91 UPS and 6,186 non-UPS proteins; 2,425 unique bridging CCDs; deposition years
1975–2026; median resolution 2.74 Å; X-ray 4,801 (58%), cryo-EM 3,402 (41%), NMR 31.

**The UPS-filtered sets are the ones every statistical claim rests on, and they are small.** 322
structures across the three modalities, reducing to **90 independent (E3, target) systems** — glue
57, PROTAC 29, hook 13 (§25b). Any *n* quoted in the manuscript must be traceable to one of those
three units, and the unit must be named.

---

## 22. Running the Analysis Notebooks for a Release

**Only one ordering constraint exists: the pipeline first, then any analysis notebook.** The six
analysis notebooks have no order between them and no dependency on one another — that is a design
rule, not a coincidence (§24). The sequence below is a convenient release order, not a required
one.

1. **Pipeline** (`ProxiPDB_pipeline.ipynb`) — top to bottom, fresh kernel. Step 5.5 is a hard
   dependency of Step 6.1 (§3). Steps 5.6c and 5.6d must have run: they write the numbering maps
   and the designed-chemistry verdict that four of the analysis notebooks read (§24). Confirm
   `SNAPSHOT.json` was written, and **record its `n_validated_min1res` before and after** — a fall
   relative to the previous build is expected behaviour, not a failure (§27).
2. **`dataset_analysis.ipynb`**, **`small_molecule_compound_analysis.ipynb`** — independent of
   each other; both entry/pair-level (§17c). Both read `compound_designed_chemistry.pkl`
   (Step 5.6d) rather than applying the scope rule themselves, and both print the three-term split.
3. **`binding_site_analysis.ipynb`** and **`ubiquitination_analysis.ipynb`** — both open
   `uniprot_numbering_cache.pkl` read-only (Step 5.6c) and fetch no sequences, so either may run
   first, or alone. The ubiquitination notebook additionally downloads mmCIF files for §14.
   `binding_site_analysis` writes `binding_site_clustered_statistics.csv`, which is the source for
   the manuscript's statistics table — check it was written.
4. **`keyword_search_comparison.ipynb`** — set `PDB_RELEASE_DATE` to the pipeline's release. The hit
   sets are cached per release (`keyword_search_pdbe_<release>.pkl`), so every figure below Section 3
   comes from the hit set Section 3 prints; `FORCE_REFETCH = True` retrieves again.
5. **`external_validation.ipynb`** — confirm the `GOLD_FILES` cell resolves all three files (it
   prints the resolved name per key and flags `** NOT FOUND **`), and **read the §5 sanity line
   before quoting any miss breakdown** (§26). It has fired on every run to date; a plausible
   protein-entity count is the precondition for reporting that section at all.

   §8 draws the precision sample. It **refuses to overwrite an existing worklist**, so re-running
   the notebook after adjudication has started is safe. The scoring cell is safe to run at any
   time and reports how many rows are still blank (§29).

> **Section 3's queries in the keyword notebook are paginated, and must stay that way.** The cell
> issues four PDBe Solr queries, the last of which is the keyword-free structural baseline — tens
> of thousands of documents. Asking for them in one request (`rows=100000`) stalled two consecutive
> release attempts and left the notebook saved mid-run with Sections 4–9 unexecuted, execution
> counts stopping at 4. It fails by **stopping, not raising**, so there is no error output to
> notice. `query_pdbe()` now pages in 5,000-document chunks using `start`/`rows`, the same pattern
> as Step 1 of the main pipeline, and prints progress for any query above one page.
>
> **Still worth checking after the run:** `execution_count` continuity across the whole notebook.
> If the kernel's websocket times out mid-run for any other reason, the same silent half-run state
> results. Launching with `--ServerApp.tornado_settings="{'websocket_ping_interval': 30}"` avoids
> it (same note as Step 5.7/5.8 in README).

---

## 23. Build Verification — Issues Found and Resolved

Each build has been verified cell by cell against the notebooks' own outputs. This section records
the defects found, so they are not rediscovered, and what changed as a result.

### 23a. UniProt PTM positions were peptide-relative — **fixed**

`get_ubiquitination_sites()` read `features[n].ptms[m].position` as a protein position. It is an
index within the observed peptide. Fixed by adding `feature["begin"] - 1`; see §7j for the
arithmetic and §16 gotcha 21. The cell's self-check now asserts that every returned position is a
lysine in the canonical sequence, and `PTM_PARSE_STATS` reports how many PTMs were placed and how
many were skipped for want of a usable `begin`.

**Confirmed on the v1.1 build:** the §5 residue-identity check now passes 1,685 of 1,692 positions
(99.6%), against a 48.7% failure rate before the fix. PSP and mUbiSiDa were never affected.

### 23b. §4's isoform QC compared against the construct sequence — **fixed**

§4 compared PSP and mUbiSiDa sequence contexts against the per-site `sequence` column, which is
`valid_entity_sequences_construct` — the crystallised construct, expression tags included (§11m).
The printed `our_context` column carried visible tag remnants (`HHSSGLVPRGSH…` for `Q07817`,
`AMGSM…` for `P31947`) and 414 PSP sites were excluded on that basis, roughly 31% of the PSP sites
§4 examined.

Fixed to compare against the canonical sequence from the §11m bridge (already cached, so no extra
requests). The check also now **repairs rather than only excludes**: when a context does not align
at its recorded position, the canonical sequence is searched for it, and a context found exactly
once has its position corrected (verdict `repaired`). A context found more than once, or not at
all, is flagged and excluded — no single position can be justified for it. Set
`REPAIR_ISOFORM_POSITIONS = False` for flag-and-exclude behaviour.

**Confirmed on the v1.1 build:** 1,689 sites retained on 95 proteins, `n_sources` 1 = 536 (31.7%),
2 = 736 (43.6%).

### 23c. A `ligand_class`-only "designed chemistry" scope — **fixed in two stages**

**Stage 1 (v1.0).** The original scope rule excluded 233 of 2,517 CCDs (9.3%) and left adenosine,
guanosine, carotenoid, steroid, porphyrin and Fe–S-cluster chemistry inside the designed set.
Root cause: ClassyFire has no record for most bridging CCDs. Fixed by taking the union with the
frequency term.

**Stage 2 (v1.1) — because stage 1 was measurably insufficient.** The 14 Oct 2026 re-run measured
what the union rule actually achieved, and the honest answer was: less than predicted. The
scaffold **rankings** did change as hoped (adenosine/inosine nucleoside, steroid and Fe–S chemistry
left the top 20; carotenoid fell 335 → 44 entries and porphyrin 174 → 46; effective diversity rose
almost fivefold). But the physicochemical **extremes were identical** (MW max 2,973.46 Da, TPSA max
1,029.63 Å², rotatable bonds 144, cLogP 22.56, HBA 63, stereocentres 42), carotenoid and porphyrin
scaffolds remained in the top 20, and **FAR was still the most versatile "designed" bridging
compound**. The survivors are simultaneously `unclassified` by ClassyFire *and* rare enough to pass
`frequency_in_pdb ≤ 60`, so neither term of the union sees them.

That measurement is why v1.1 adds the **third, substructure-based term** (§19b), which excludes 98
compounds no other term catches. The lesson worth keeping: a fix was recorded as applied, its
predicted effect was written down, and the re-run falsified part of the prediction. **Measure the
effect of a fix; do not describe the fix and assume the effect.**

### 23d. Minor — all fixed

- **NaN convention in `uniprot_numbering.py`.** `numbering_audit()` counted a NaN letter-agreement
  as a failure while `resolve_site_map()` counted it as validated, so a site could be reported as
  unconvertible by the validation panel and as validated by `map_positions()` in the same output.
  Now distinguished: a site whose labels carry amino-acid letters but none of whose positions are
  in the map is **unvalidated**; a site with no letters at all is accepted, because there is
  nothing to check.
- **Solr pagination** in `keyword_search_comparison.ipynb` — see §22.
- **Hard-coded cross-reference** in `dataset_analysis.ipynb` §8 removed; it now names the source
  notebook and unit instead of copying a number that goes stale (§15a).
- **Scoped vs unrestricted scaffold counts** in `small_molecule_compound_analysis.ipynb` §4 now
  carry the one-line explanation of why either can be larger (§19d).
- **Mechanism colours in `binding_site_analysis.ipynb` §5.2 and §5.4.** Both Plotly figures passed
  `color_discrete_map=MECHANISM_COLORS`, but that dict gives "direct contact" and
  "weak/ambiguous contact" the *same* hex and `MECHANISM_ALPHA` is what separates them. The two
  classes therefore rendered in one indistinguishable colour. Plotly has no separate alpha channel
  for a discrete colour map, so the two dicts are now combined into `rgba()` strings once, next to
  `df_pisa` (`MECHANISM_COLORS_RGBA`, with a helper that strips the " (glue-like)" /
  " (PROTAC-like)" suffixes before keying). **Effect:** figures only; no number changes.
- **A hard-coded median in §6.3's commentary.** The printed summary quoted "asymmetry ~0.57" for
  glues and hooks, which had been true on an earlier build and was not re-checked. It is now an
  f-string over the frame's own `groupby("modality").median()`.

### 23e. What to re-derive after a re-run

Every figure below is run-dependent and changes. Re-derive from the notebooks, not from this file.

| Where | Figures that change |
|-------|---------------------|
| **All notebooks** | every entry, site, compound and system count — the build is not monotonic (§27) |
| `ubiquitination_analysis` §3 | PSP / mUbiSiDa / UniProt coverage of this dataset's proteins |
| `ubiquitination_analysis` §4 | QC verdict counts; number of repaired positions |
| `ubiquitination_analysis` §5 | residue-identity drop rate, `n_sources` distribution, evidence-tier split |
| `ubiquitination_analysis` §7–§13 | accessible/excluded site counts, per-E3 and per-modality summaries, the exported table |
| `ubiquitination_analysis` §14 | the calibrated 3D distances behind `EXCLUSION_BUFFER` |
| `small_molecule_compound_analysis` §2–§8 | scope counts (three terms now), physchem ranges, Ro5/Veber totals, scaffold and fragment rankings, diversity measures |
| `dataset_analysis` §2 | the topology diagnostic and the natural-glue candidate count |
| `dataset_analysis` §11 | the "most versatile designed bridging compound" takeaway |
| `binding_site_analysis` §3, §5.3, §6.3 | **every clustered comparison** — `binding_site_clustered_statistics.csv` must be regenerated and the manuscript's statistics table rebuilt from it (§25b) |
| `binding_site_analysis` §12 | the overlap fractions and the count of sites with a validated numbering map |
| `external_validation` | per-source recall, the union recall, and the miss breakdown (§26) |
| `keyword_search_comparison` | per-keyword recall against the reference set |

**v1.1 re-run completed 17 Oct 2026**, covering all seven notebooks including the keyword
comparison (which had not been re-run for the previous build) and the new external validation.
The outcomes are recorded in `dataset_numbers.md`.

### 23f. Architectural — cross-notebook coupling removed

The numbering fix as first implemented left two computations in the analysis notebooks that more
than one of them needed. Both have been moved into the pipeline (§24).

- **Shared numbering cache.** `ubiquitination_analysis` and `binding_site_analysis` each built the
  construct→UniProt maps and wrote them to the same `outputs/uniprot_numbering_cache.pkl`, with a
  comment in the second notebook that said so outright: *"whichever notebook runs first pays for
  the UniProt sequence fetches."* That made the second notebook depend on the first, and left the
  two free to disagree if fetched on different days. Now built once by **Step 5.6c** and read by
  both notebooks via `load_prebuilt()`.
- **Designed-chemistry rule applied twice.** `small_molecule_compound_analysis` and
  `dataset_analysis` each implemented the rule (§19b) over their own frames. Two implementations
  of one decision is how a figure in one notebook comes to contradict a figure in the other. Now
  applied once by **Step 5.6d**; both notebooks read the verdict.
- **A latent cache bug found while making the cache an artifact.** The map key was
  `(accession, hash(entity_sequence), min_block)`. Python salts string hashing per process
  (`PYTHONHASHSEED`), so keys written in one kernel are unreachable in the next: the maps in a
  saved cache were silently invisible to every later run, which was harmless while each notebook
  rebuilt them on demand and fatal once notebooks were forbidden to fetch. Replaced with a SHA-1
  content digest.
- **Statistical method implemented per notebook.** Each notebook had its own `mannwhitney_effect`
  helper and its own idea of what an observation was. v1.1 moves all of it into
  `scripts/cluster_stats.py`, so the unit of observation, the effect-size bounds and the
  multiplicity correction are defined once (§25b). The notebooks' original per-entry helpers are
  retained where they feed a figure, but every *reported* comparison goes through the module.

**Effect on figures:** none from the first three. The fourth changed which comparisons the project
reports as significant — see §25b.

---

## 24. Notebook Independence — Where a Computation Is Allowed to Live

**Rule: every analysis notebook must be runnable on its own, from `outputs/` alone, in any order.**
A user who wants only the compound analysis runs the pipeline and that one notebook.

The analysis notebooks analyse. They read `outputs/`, never each other's files, and never share a
cache with each other. Anything more than one of them needs is computed in the pipeline and written
to `outputs/`:

- Two implementations of one decision drift, and the notebooks then contradict each other in print.
- A shared cache is a run-order dependency in disguise — "whichever runs first pays for it" means
  the other one is not independent — and it stays invisible until someone runs the second notebook
  alone and gets different numbers (§23f).
- Shared data that needs the network belongs in the pipeline for the same reason: two notebooks
  fetching it on different days disagree silently.

A notebook may still do its own local work — filtering, aggregation, alignment over a cached
sequence, its own figures — and may fetch data only it uses. The line is the *decision*, not the
arithmetic: re-deriving a per-CCD frequency lookup from a column in a notebook's own pickle is
deterministic, local and carries no judgement; deciding *which compounds count as designed
chemistry* does.

**A shared module is not a violation of this rule — a shared file is.** `scripts/cluster_stats.py`
is imported by four notebooks and defines the unit of observation for all of them, which is exactly
the kind of decision that must not be duplicated. It qualifies because it is **deterministic, local
and needs no network**: each notebook derives the cluster key from columns already in the frame it
loaded, so no notebook depends on another having run, and all of them necessarily agree. The same
reasoning applies to `designed_chemistry.py` (the logic is shared as a module; the *verdict* is
computed once by the pipeline because it needs the ClassyFire annotation) and to
`gold_standard.py`.

### 24a. What lives in the pipeline because of it

| Shared computation | Step | Outputs | Read by |
|---|---|---|---|
| Construct → UniProt residue-numbering maps (needs UniProt) | **5.6c** | `uniprot_numbering_cache.pkl`, `uniprot_numbering_audit.csv` | `ubiquitination_analysis` §2b/§4/§5/§7/§14, `binding_site_analysis` §12 |
| Designed-chemistry verdict per bridging CCD (§19b) | **5.6d** | `compound_designed_chemistry.pkl` / `.csv`, `compound_designed_chemistry_rule.json` | `small_molecule_compound_analysis` §2–§8, `dataset_analysis` §2/§11 |

Both steps are **self-contained**: they read `../outputs/` rather than in-memory pipeline
variables, so either can be re-run alone in a fresh kernel against an existing build. That matters
when the dataset gains accessions or compounds and only the shared artifacts need refreshing.

### 24b. Adding a new analysis notebook or figure

Four questions, in order:

1. **Does anything else need this computation?** If yes and it needs the network or an external
   annotation, it belongs in the pipeline as a numbered sub-step with its own output file, and
   §24a gains a row. If yes and it is deterministic and local, it belongs in `scripts/` as an
   importable module with tests.
2. **Does it need the network?** If it is shared, the same answer. If it is unique to one notebook,
   it may stay — but cache it under `outputs/` with a name that identifies the owning notebook.
3. **Does it compare two groups?** Then it goes through `cluster_stats` and reports on the
   independent unit, with the family declared (§25b). A bare `scipy.stats.mannwhitneyu` over
   entries is not acceptable in new code.
4. **Would running this notebook alone, in a fresh kernel, on a fresh clone with only `outputs/`
   present, produce the published figures?** If not, something has leaked out of the pipeline.

---

## 25. Schema v1.1 — Column Names and the Unit of Observation

Two changes landed in v1.1. Both exist to make a silent error impossible to write.

### 25a. `interaction_type` → `bridging_topology`

One name meant two unrelated things (§16 Gotcha 16): a per-bound-molecule **topology** label on
`df_final_all` (`ternary_3body` / `higher_order_Nbody`), and an **atomic contact type** (hbond,
hydrophobic, vdw, …) on `df_compound_interactions` and inside `bm_interaction_profile`. Grepping
the project for `interaction_type` surfaced both, and nothing in a traceback distinguished them.

The topology column is now `bridging_topology`. The atomic contact type keeps `interaction_type`,
because there the name is correct. A frame carrying both at the top level means two builds have been
combined, which no rename would fix.

### 25b. The independent unit of observation

**This is the single most consequential change in v1.1.** It is implemented in
`scripts/cluster_stats.py` and it changed which results the project reports.

The database is redundant by construction. One (E3, target) system — CRBN with GSPT1, say — is
deposited many times with many ligands. On the v1.1 build the three UPS-filtered modality sets
hold 323 rows over 322 entries, which reduce to **90 independent (E3, target) systems**:

| Group | rows | entries | clusters | compounds | entries/cluster |
|---|---|---|---|---|---|
| ALL | 323 | 322 | **90** | 243 | 3.58 |
| Molecular Glue | 160 | 160 | 57 | 120 | 2.81 |
| Molecular Hook | 46 | 46 | 13 | 47 | 3.54 |
| PROTAC | 117 | 117 | 29 | 83 | 4.03 |

A Mann–Whitney U over entries treats those 3.58 congeneric depositions as 3.58 independent
observations. **Quote all three units wherever an *n* appears; never `n_entries` alone.**

**The cluster key.** `e3_target_pair_key(row)` derives the (E3, target) pair from `ubi_uniprots` /
`other_uniprots` plus per-entity residue counts, so a multi-subunit ligase (CRBN + DDB1) collapses
to the subunit that engages the bridging compound. Ties break deterministically on the accession
string. It is **not** derived from P1/P2 contact rank, which disagrees with curated UPS membership
for 52.1% of E3-landscape rows (§11l). A row whose key cannot be derived becomes a **singleton**
(`f"{missing}:{pdb_id}"`) rather than being pooled with other unresolved rows — pooling would
manufacture one large fake cluster and silently deflate the cluster count. `system_key()` is a
stricter alternative for sensitivity analysis; `attach_cluster_keys()` adds both as `system_pair`
and `system_full`.

**The reporting contract.**

| Rule | Rationale |
|---|---|
| `compare_groups()` returns the clustered result as **primary** and the per-entry result labelled **"inflated; do not quote"** | the inflation should be visible, not hidden |
| Effect size is rank-biserial *r*, with magnitude from `MAGNITUDE_BOUNDS = ((0.10, "negligible"), (0.30, "small"), (0.50, "moderate"))` | one set of bounds for the whole project |
| *p* comes from a declared `ComparisonFamily`, Benjamini–Hochberg adjusted within it | three pairwise modality tests is a family, not three independent questions |
| `p_adj > 0.05` → **report as null**, however small the raw *p* | this is what reclassified §5.3 |
| Where clusters appear in both groups, `p_paired_shared` (Wilcoxon signed-rank) is the correct inference | a UPS-vs-target comparison is paired within a structure |
| `cluster_permutation_test()` permutes the label **at cluster level** | a congeneric series is never split across the two groups |

**What it changed on the v1.1 build.** Both directions of change are confirmed by two independent
methods (BH-adjusted Mann–Whitney on cluster means, and a cluster-level permutation test):

| Comparison | n (clusters) | medians | r | p_adj | permutation | per-entry (not quoted) | Verdict |
|---|---|---|---|---|---|---|---|
| §5.3 interface area, glue vs PROTAC | 56 vs 29 | 793.4 vs 695.2 Å² | 0.182 | **0.257** | p = 0.174 | r = 0.280, p = 8.3e-5 | **null** |
| §5.3 glue vs hook | 56 vs 13 | 793.4 vs 913.7 | −0.135 | 0.457 | — | r = 0.185, p = 0.057 | null |
| §5.3 PROTAC vs hook | 29 vs 13 | 695.2 vs 913.7 | −0.326 | 0.257 | — | r = −0.055, p = 0.591 | null |
| §6.3 H-bond asymmetry, glue vs PROTAC | 55 vs 25 | 0.485 vs 0.133 | 0.329 | **0.0288** | **p = 0.0085** | r = 0.519, p = 4.8e-14 | **survives** |
| §6.3 hook vs PROTAC | 13 vs 25 | 0.667 vs 0.133 | 0.551 | **0.0185** | — | r = 0.520, p = 3.4e-7 | **survives** |
| §6.3 glue vs hook | 55 vs 13 | 0.485 vs 0.667 | −0.313 | 0.082 | — | r = −0.090, p = 0.361 | null |
| §3 hydrophobicity, UPS vs target | 90 vs 77 | −0.962 vs 0.138 | −0.429 | **1.79e-06** | paired **p = 4.82e-04** | r = −0.562, p = 1.2e-40 | **survives** |
| §11 exclusion burden, hook vs glue | 6 vs 36 | 0.280 vs 0.070 | 0.519 | 0.134 | — | — | **descriptive only** |
| §11 exclusion burden, hook vs PROTAC | 6 vs 18 | 0.280 vs 0.088 | 0.407 | 0.227 | — | — | descriptive only |

Three consequences for anything written about this dataset:

1. **The project's former headline claim — that interface area separates glues from PROTACs — does
   not survive.** It was pseudo-replication: the glue set contains congeneric CRBN series
   deposited many times over. §5.3 is reported as descriptive, and its figure panel (3C) says so.
2. **H-bond asymmetry is the one surviving modality difference**, and it gained a figure panel
   (4E) because it previously had none.
3. **The hook exclusion burden has a large effect size and is not significant** (6 clusters). Large
   *r* with *n* = 6 is a reason to report the medians and say the sample is too small, not to claim
   a difference.

For the §3 comparison the **paired** test is the one to quote: 77 of the 90 clusters contribute both
a UPS and a target site, so the groups are not independent and the unpaired figure is the wrong
inference even after clustering. `compare_groups()` prints a `NOTE` naming the number of shared
clusters whenever this applies.

`binding_site_analysis.ipynb` exports the whole table to
`outputs/binding_site_clustered_statistics.csv` (7 rows on this build), which is the source for the
manuscript's statistics table.

### 25c. Position columns name their numbering frame, and the regression the rename caused

Three residue-numbering frames coexist in this data and all three were stored as bare integers:

| Suffix | Frame | Origin |
|---|---|---|
| `_entityseq` | 1-based entity-sequence position (`label_seq_id`) | what the pipeline produces |
| `_uniprot` | UniProt canonical position | UniProt, PhosphoSitePlus, mUbiSiDa |
| `_author` | author numbering (`auth_seq_id`) | `bm_interaction_profile`, mmCIF coordinates |

The renames:

| v1.0 | v1.1 |
|---|---|
| `residues_involvement` | `residues_involvement_entityseq` |
| `residues` (per-site frame) | `residues_entityseq` |
| `valid_entity_sequences` | `valid_entity_sequences_construct` |
| `sequence` (per-site frame) | `sequence_construct` |
| `detailed_conservation_data` | `detailed_conservation_data_entityseq` |
| `detailed_pp_conservation_data` | `detailed_pp_conservation_data_entityseq` |
| `pisa_data["ip_residues_by_entity"]` | `pisa_data["ip_residues_by_entity_entityseq"]` |

`residue_count` and `residueCounts` keep their names: a count is not a position. The suffix is
applied **at the point the column is created**, not retro-fitted downstream, so there is no window
in which an unsuffixed position column exists.

The measured facts that motivate the suffix convention: construct offsets span −202 to +5,924, and
only 20.8% of proteins need no shift.

**Reading a v1.0 build: don't.** v1.1 shipped a `schema_migration.py` shim that renamed the legacy
columns in memory, and it was **removed before the v1.1.0 release**. It had no users: v1.0 was never
publicly deposited, so no v1.0 build exists outside a local working copy, and on a v1.1 build every
one of its functions was a no-op. Its mixed-build guard was never wired into any notebook either, so
the protection it nominally offered was theoretical.

A v1.0 output loaded by this code therefore fails rather than being translated, which is the correct
behaviour: a rename does not recompute, and every v1.1 result depends on recomputed annotation. If
you hold v1.0 outputs, re-run the pipeline. If you want the mixed-build check back, it is three
lines at the point of load:

```python
cols = set(df.columns)
if {"interaction_type", "bridging_topology"} <= cols:
    raise ValueError("frame carries both schema generations — two builds have been mixed")
```

**The rename caused one regression, and it is worth recording in full because of how it failed.**
`numbering_audit()` defaulted to `label_col="residues"` and read `getattr(row, "sequence")`. After
the rename those columns were `residues_entityseq` and `sequence_construct`. Every row was
therefore skipped; the audit printed "numbering_audit produced no rows"; `mappability_report()`
returned a dict missing `frac_usable`; and the run failed several cells later with
`KeyError: 'frac_usable'` — in a different section, with nothing pointing at the rename. §7 and
§12 were unaffected because they call `resolve_site_map()` with explicit arguments, so the bug
looked section-specific rather than systemic.

Both halves are now fixed and guarded by tests (§20):

```python
_LABEL_COLS    = ("residues_entityseq", "residues")
_SEQUENCE_COLS = ("sequence_construct", "sequence")
```

`numbering_audit(label_col=None)` resolves against the frame's actual columns and raises a
`KeyError` **naming `residues_entityseq`** if neither generation is present. `mappability_report()`
returns all six keys in its empty case, `frac_usable` as NaN and `unusable_proteins` as `[]`.

Two general rules follow, and they apply to any future rename:

1. A function that resolves a column name accepts every generation it may meet, and **raises a
   named error** when none is present. An empty result that looks like a finding is worse than a
   crash.
2. A report's empty case carries **every key** its populated case does. A partial dict moves the
   failure away from its cause.

### 25d. Both numbering frames ship on `df_final` (v1.1.3)

Step 5.6c writes the UniProt-numbered twin of every position column, via
`uniprot_numbering.add_uniprot_positions()`:

| Column | Content |
|---|---|
| `residues_involvement_uniprot` | sorted UniProt canonical positions, as ints |
| `residues_involvement_uniprot_provenance` | `alignment` / `identity` / `sifts` / `unvalidated` / `unavailable` |
| `residues_involvement_uniprot_unmapped` | entity positions with no canonical counterpart |
| `pisa_data["ip_residues_by_entity_uniprot"]` | the PISA interface residues, same treatment |

**Purely additive.** Nothing is renamed and nothing is dropped; the v1.1 suffix convention is what
made this possible without a second migration.

**The contract.** A site whose map cannot be validated gets an **empty list, never an approximate
position** — the same rule as `map_positions(require_validated=True)`. That is why the provenance
column exists: without it an empty list is ambiguous between "this protein has no contacts here"
and "we could not convert this site", and those need different responses. Pass
`require_validated=False` to let a suspect map through, which is a diagnostic setting and not a
reporting one.

**Why upstream at all,** given that the notebooks already converted correctly. The conversion was
never the hard part; remembering that it was necessary was. An analysis that compares
`residues_involvement_entityseq` with UniProt annotation directly does not raise — it produces
plausible overlap statistics that measure coincidence (§11m). Shipping both frames removes the
obligation from every present and future consumer, which is the only robust fix for a failure mode
that is silent by nature.

**Measured on the current build.** 210,024 sites across the database, **209,054 converted
(99.5%)**, with 8,800 entity positions carrying no canonical counterpart. Construct offsets run
from **−819 to +6,826**, median 0, and **57.2% of entities need no shift at all** (on the UPS
subset: −202 to +5,924, with only 20.8% needing none). That majority of zero offsets is precisely
why the bare-integer schema worked often enough to go unnoticed for a whole version — the failure
was concentrated in the minority of constructs, and silent in the rest.

**Cost.** About a second on a full build, since the alignment maps are already cached by Step
5.6c's own work. Both `df_final_all.pkl` and `.csv` are re-saved, because Step 5.6 wrote them
before this step ran and refreshing only the pickle would leave the canonical published format
without the new columns.

---

## 26. External Gold-Standard Benchmark

`external_validation.ipynb` and `scripts/gold_standard.py`, new in v1.1.

**Why it exists.** `keyword_search_comparison.ipynb` scores recall against the
targeted-degradation reference set — which is the union of the pipeline's *own* UPS-filtered
subsets. That measures how much better the structural approach is than keywords, but the reference
set is not independent of the method under test. This notebook scores against two externally
curated databases that the pipeline had no part in defining.

| Source | File | Key column |
|---|---|---|
| TPDdb | `TPD_PDB.txt` | `Complex_PDB_ID` (with `TPD_ID`) |
| PROTAC-DB 3.0, PROTAC set | `PROTAC-DB_protac_2026-06-06.xlsx` | `PDB ID` |
| PROTAC-DB 3.0, glue set | `PROTAC-DB_mg_2026-09-09.xlsx` | `PDB ID` |

**File names belong in the notebook, not the module.** `GOLD_FILES` in the notebook maps each
source key to a name or a glob; `resolve_source_file()` resolves it and, for a glob, takes the
**newest lexical match** (ISO dates sort correctly), so re-downloading a dated release needs no
code edit. The notebook prints the resolved file per key and flags `** NOT FOUND **`. Passing an
unknown key to `load_all_gold_sources(filenames=...)` raises `KeyError` rather than being ignored.

**Results on the v1.1 build:**

| Source | Recall |
|---|---|
| TPDdb | 78 / 188 = 0.415 |
| PROTAC-DB, PROTAC set | 27 / 37 = **0.730** |
| PROTAC-DB, glue set | 158 / 341 = 0.463 |
| **Union of all three** | **190 / 483 = 0.393** |
| Listed in ≥ 2 of the three sources | 73 / 83 = **0.880** |

For comparison, scored against the same union, a naive PDBe keyword search reaches 0.213 overall
("glue" 0.147, "degrad" 0.145, "protac" 0.050).

The shape of that result is the finding: **the pipeline recovers 88% of the complexes that two or
more independent curators agree on, and 39% of the long tail that only one lists.** A single-source
listing may be a structure with no bridging ligand instance, a non-ternary entry, or a genuine miss
— which is what the miss analysis is for.

**Miss analysis, and the sanity check it carries.** Every missed accession is diagnosed live
against PDBe Solr: protein-entity count, whether any ligand is reported as interacting, mutual-PPI
status, assembly composition. This cell is the only networked part of the notebook.

It carries a loud sanity check, and **the check has now fired twice**. On the 2026-10-19 re-run it
reported `0/293 diagnosed accessions have >= 2 protein entities`: the first fix had corrected the
field *shape* and the remaining fault was the field *value* (§16 Gotcha 22). The cell now prints
how many diagnosed accessions resolve to ≥ 2 protein entities **and which `molecule_type` values
Solr actually returned**, so a third round is evidence-based rather than another guess.

**Status: valid as of the 2026-10-21 re-run.** The sanity line reads `239/293 diagnosed accessions
have >= 2 protein entities; 291 report an interacting ligand`, which is a plausible number, so the
breakdown below is reportable. Shares are of the 483-structure union:

| Outcome | n | Share |
|---|---|---|
| recovered | 190 | 39.3% |
| **failed_mutual_ppi** | **178** | **36.9%** |
| not_a_ternary_candidate | 54 | 11.2% |
| no_bridging_instance | 46 | 9.5% |
| outside_weight_window | 6 | 1.2% |
| outside_structural_prefilter | 1 | 0.2% |
| **unexplained** | **8** | **1.7%** |

> **The table above is the PRE-CORRECTION attribution, retained for provenance only.**
> `failed_mutual_ppi = 178` is known to be wrong: 170 of those are
> `protein_below_weight_floor`, 5 are `outside_weight_window`, 1 is `not_a_ternary_candidate`, and
> 2 pass Step 2 entirely. Re-run `external_validation.ipynb` for the corrected breakdown, which is
> exported to `outputs/external_validation_miss_summary.csv`. See §26a.

Rolled up: 290 (60.0%) recovered or correctly excluded, 185 (38.3%) excluded by a documented scope
choice, 8 (1.7%) candidate pipeline gaps — `2ovm`, `6hmt`, `6hn2`, `6n4n`, `6vcb`, `7te8`, `8b2i`,
`8b5p`, all from the PROTAC-DB glue set. Exported to
`outputs/external_validation_miss_analysis.csv`.

### 26a. `failed_mutual_ppi` was a misattribution — corrected in v1.1.1

The paragraph that stood here read the dominance of `failed_mutual_ppi` as a substantive result and
named relaxing the mutual-PPI requirement as "the highest-value change available". **That was
tested on 2026-10-26 and it is wrong.** Measured offline against the Step 2 filter, with no API
calls:

| measurement | result |
|---|---|
| Step 2 entries, mutual PPI required | 11,637 |
| Step 2 entries, mutual PPI relaxed | 13,209 (+13.5%, 1,572 gained) |
| of the 178 `failed_mutual_ppi` structures, recovered by relaxing it | **1** |
| of the 178, present in Step 1 output | **178 — all of them** |
| of the 178, rejected by Step 2's **protein-weight floor** | **170** |
| of the 178, rejected by the ligand-weight floor | 5 |
| of the 178, fewer than two protein entities | 1 |
| of the 178, passing Step 2 entirely | 2 |

The cause was `classify_miss`, which tested **neither** of Step 2's two remaining conditions — the
entity-level ligand-sharing test, nor the 2000 Da protein-weight floor applied to both partners. A
structure failing either fell through to the `mutual_ppi` check and was labelled there. Three
further defects in the same classifier:

1. **Test order did not follow pipeline order.** `outside_structural_prefilter` (a Step 1
   condition) was tested second-to-last and `no_bridging_instance` (Step 4) before the Step 2
   conditions. A structure is now attributed to the **first** stage that rejects it, which is the
   only attribution that supports a decision: relaxing a Step 4 condition cannot recover a
   structure Step 2 already discarded.
2. **`in_structural_baseline` was never Step 1.** It was fed from `keyword_search_comparison`'s
   `BASE_FQ`, which differs from the pipeline's Step 1 `FILTERS` in at least two clauses
   (`compound_weight` 150–1700 vs 200–1700; `assembly_form` `hetero OR homo` vs `hetero` only), so
   Step 1 was never actually tested — only 1 of 483 structures was ever assigned to that class. The
   pipeline now exports `outputs/step1_pdb_ids.json` and the classifier takes `in_step1`.
3. **The mutual-PPI test was pooled, not per-pair.** It intersected accessions across every protein
   entity in the entry and read `uniprot_accession`, where Step 2 requires a specific pair to
   annotate each other and reads `uniprot_id`. `failed_mutual_ppi` is now returned only from
   `mutual_ppi_pairwise`.

**This is the third time this diagnostic has mislabelled a miss class**, and the symptom was
identical each time: a plausible-looking breakdown with no error raised. The classifier now declares
the pipeline stage of every class (`PIPELINE_STAGE`) and returns `undiagnosed_step1` /
`undiagnosed_step2` rather than guessing when the evidence for a stage is absent, so a missing
diagnostic field is visible instead of being absorbed by the next test down.
`tests/test_gold_standard_miss_classes.py` pins all of it (27 tests).

**What the corrected breakdown changes, and what it does not.** The roll-up is robust — the 178
redistribute almost entirely *within* the scope-choice bucket, so "≈60% recovered or correctly
excluded, ≈38% excluded by a documented scope choice" survives. What changes is *which* scope
choice, and that changes the conclusion completely: the adjustable threshold costing the most recall
is the peptide floor, not the PPI gate. **Quote the stage breakdown, not the roll-up alone** — a
reader who sees an unchanged percentage would otherwise reasonably conclude that nothing had
changed.

**The highest-value change available is therefore the protein-weight floor**, and it is an
*asymmetric* floor rather than a lower one: induced proximity needs one substantial protein, and the
other partner may legitimately be a peptide. The 170 excluded structures decluster to **14
independent systems, 12 of them 14-3-3 complexes** (14-3-3σ with ERα, RELA, TASK-3, RAF1, ESRRG,
FOXO1 …), plus auxin/TIR1. Two systems alone account for 132 of the 170 structures, so any statement
about what relaxing the floor would "add" must be made on the independent-system unit (§25b). The
design is scoped in `claude/v1.2_design_notes.md` §2.1.

**Scope disclosure.** Until that floor changes, the database contains **no 14-3-3 molecular glue
complex and no auxin/TIR1 structure** — the two canonical natural molecular glues. That belongs in
the manuscript's Limitations regardless of whether the threshold moves, and it is a cleaner
limitation to state than a recall percentage because it names a specific, well-characterised
chemistry.

**The mutual-PPI gate remains defensible on conceptual grounds** — a bivalent degrader holds its two
proteins apart by design, so requiring a mutual-PPI annotation is structurally biased against the
modality the resource is named for, and the field is the one PDBe recomputes between releases
(§27a). But it is a +13.5% scope change worth one curated structure, so it is no longer urgent.

**Always quote recall with this breakdown.** A bare 39.3% reads as "61% missed"; the unexplained
share is 1.7%.

> **The history is worth keeping.** Through v1.1.1 every run filed all 293 misses as
> `not_a_ternary_candidate` and reported "100% recovered or correctly excluded" — an artefact of
> the diagnostic, not a finding. The recall figures in §4 and the source-agreement figures in §3
> were never affected, being computed offline. The sanity check above is the only reason either
> fault was caught, which is the argument for shipping one with any cell whose output cannot be
> verified against an independent source.

---

## 27. Two Kinds of Instability, With Two Different Causes

Both were recorded as "PDBe instability". Only one of them is.

### 27a. The build is not monotonic in PDB growth — PDBe's doing

| Build | PDB release | Validated (min1res) |
|---|---|---|
| v1.0 | 2026-10-07 | 9,265 |
| v1.1 | 2026-10-14 | **8,234** |

The dataset **shrank by 11% as the PDB grew**, across one weekly release. This was investigated
rather than assumed, and it is not a pipeline regression:

- Step 1 **grew**: 30,120 → 30,160 unique candidate entries (77k → 78k Solr records).
- The loss is entirely at Step 2: 11,751 → 10,467.
- The Step 1 `FILTERS` constant and the Step 2 `filter_by_sharedligand_mw_ppi_loi` cell are
  **byte-identical** between the two builds.

Step 2 requires mutual PPI annotation (§11d), and **PDBe recomputes those annotations between
releases**. An entry whose `interacting_uniprot_id` no longer names its partner drops out, however
unchanged the deposited structure is.

Consequences, all of which belong in any publication:

1. **Quote a build, not "the PDB".** `SNAPSHOT.json` carries the version, release date, git commit
   and counts. Every number in a manuscript should be traceable to one.
2. **Re-running on a later release will not reproduce an earlier build's counts**, and a smaller
   result is not evidence of a bug. Record `n_validated_min1res` before and after every re-run.
3. **Archive the build, not just the code.** Reproducibility here means publishing the
   `outputs/` snapshot alongside the notebooks, because the code alone cannot reconstruct it.

### 27b. The compound-endpoint coverage collapse — ours, not PDBe's

`compound/summary` coverage was 2,425/2,425 on one build and **1,691/2,425 (70%)** on the next,
with no code change. This file previously attributed that to the same PDBe instability as §27a.
**That attribution does not survive reading the fetcher**, and the correction matters because it
turns an unfixable caveat into a fixed bug.

The original Step 5.6 `_get_compound_json` had three properties that together manufacture exactly
this failure:

| Property | Consequence |
|---|---|
| a bare `requests.get`, no retry adapter | a 429 or 503 under rate limiting returned nothing and was never retried — while Step 4 of the same pipeline mounts `Retry(total=7, backoff_factor=1)` |
| `timeout=15`, 4 × 2,425 = 9,700 requests at 20 workers | the compound endpoints are heavier than the entry endpoints; slow-but-valid responses were abandoned |
| `except Exception: return None`, identical to the 404 return | a timeout, a rate-limit rejection and a genuine absence were indistinguishable, so **coverage could fall without anything being reported as an error** |

So the headline coverage number was partly a measure of network luck, and the two endpoints with
*lower* coverage (summary 1,691, similarity 1,757) are the two that return the largest payloads.
That is the signature of timeouts, not of content.

**Confirmed fixed.** On the re-run, summary coverage returned to 2,425/2,425 (100.0%) with no
change to PDBe and no change to the query — which is the evidence that the fault was in the
fetcher. Quote `frac_covered_of_answered` when comparing builds; `frac_covered` still moves with
network conditions, and separating the two is the point of the status column.

`scripts/compound_cache.py` replaces it:

- the Step 4 retry policy, a 60 s timeout, 8 workers rather than 20;
- a **status** per fetch — `ok`, `not_found`, `error` — so an absence and a failure are separate;
- a second sweep over the errors only, at 3 workers;
- a persistent cache at `outputs/compound_annotation_cache.pkl`, so a build that fails to fetch
  something **reuses the last good value instead of losing it**. A genuine 404 is *not* back-filled
  from the cache, so a withdrawn compound does not live there forever;
- `outputs/compound_endpoint_coverage.json` per build, and a warning when more than 2% of requests
  still fail after retries, which means coverage that build is network-limited rather than
  content-limited.

**What to quote.** `frac_covered_of_answered` excludes the requests that failed and reflects
PDBe's actual content, so it is the figure to compare between builds. `frac_covered` is the number
earlier builds quoted and it moves with network conditions; quote it only beside the failure count.

**The general lesson, which is the reason this section exists:** an error-handling path that
collapses "it failed" into "there is nothing there" does not merely lose data, it produces a
confident wrong number and removes the evidence that anything went wrong. The symptom then looks
like an external problem. Two of the three bugs in this build's write-up had that shape — this one
and the Solr `molecule_type` test in §16 gotcha 22.

---

## 28. ClassyFire, ChEBI and Batch Classification — Assessed, Not Adopted

ClassyFire is the weakest external dependency in the pipeline: unmaintained since 2023, no record
for over 80% of bridging CCDs, and one GET per compound at ~10/s (§7k). Three alternatives were
considered for Step 5.6b.

| Option | Verdict | Reasoning |
|---|---|---|
| **ChEBI ontology** instead of ClassyFire | **No** — it answers a different question | ChEBI is a curated *role and biological-function* ontology ("cofactor", "lipid", "antibiotic"), not a structural taxonomy. For the cofactor/lipid question it is arguably a better fit than ClassyFire — but its coverage of PDB chemical components is also partial, and its role assignments are curated per entity rather than derived from structure, so an unclassified compound stays unclassified. It would replace one coverage gap with another, and would not have caught farnesyl. **What it is genuinely good for** is cross-checking the cofactor term: `compound_summary` already carries a ChEBI cross-link (§7d), so a ChEBI role lookup over the existing links is a cheap *additional* annotation, needing no new dependency. Worth doing as a diagnostic; not worth doing as a replacement. |
| **Batch ClassyFire submission** (`pybatchclassyfire`, `classyfire_cli`) | **No** | It fixes throughput, which is not the bottleneck — 2,425 compounds at 10/s is four minutes, run once per build. It does not fix coverage, which is the actual problem: a batch of 2,425 InChIKeys returns the same >80% not-classified. It adds a dependency, and a package wrapping an unmaintained service inherits that service's fate. |
| **A structural rule computed locally (RDKit SMARTS)** | **Adopted** — this is §19b's third term | It has no coverage gap by construction: every CCD with a parsable SMILES gets a verdict. It caught 106 compounds no other term could reach. RDKit is already a reasonable dependency for a cheminformatics project, and the rule degrades safely without it. |

**The general point.** The problem was never classification throughput; it was that a
classification *service* cannot answer a question about compounds it has never seen. A local
structural rule can. ClassyFire is kept as an annotation because where it does have a record the
taxonomy is useful and free, but **nothing in the pipeline's logic now depends on its coverage** —
the scope rule's other two terms cover what it misses, and `class_term_applied` records whether it
contributed at all.

If ClassyFire goes offline permanently, Step 5.6b degrades to PDBe cofactors + `compound_type`,
Step 5.6d records `class_term_applied: false`, and the scope rule still works on its frequency and
substructure terms. That is the intended failure mode and it needs no code change.

---

## 29. Precision — the Hand-Adjudicated Sample

`scripts/precision_audit.py` and `external_validation.ipynb` §9.

**Why it has to be by hand.** Every other benchmark in this project measures recall, and both can:
there are external lists of structures that *should* be found. There is no external list of
structures that are *not* ligand-bridged ternary complexes, so precision cannot be scored against
anything. It has to be sampled from the pipeline's own hits and judged.

### 29a. Two precision questions, not one

They have different denominators and will have different answers. Collapsing them into a single
number is the main way a precision figure misleads.

| Question | Population | Settled by |
|---|---|---|
| **Structural precision** — is this one ligand copy bridging two distinct proteins? | `df_final_all`, 8,234 entries | the deposited coordinates |
| **Degrader precision** — is this a targeted-degradation complex? | the UPS-filtered subsets, 322 entries | the literature, plus the §11n caveat that the UPS set is keyword-derived |

### 29b. Sampling

Stratified by modality, with **equal allocation by default**. The strata differ in size by two
orders of magnitude — 7,912 broad-only entries against 46 hooks — so a proportional sample of 100
would contain roughly zero hooks and could say nothing about the modality subsets. Equal
allocation gives each stratum a usable estimate, and `score_precision()` reweights by population
for the overall figure, so the headline number is still unbiased for the population.

An entry in more than one subset is assigned to the **smallest**, so the rare strata are not
starved by the common ones.

**The seed is fixed** (`random_state=20261019`) and recorded in the worklist's instructions file.
Changing it after seeing a result is the one thing that would invalidate the exercise; a larger
sample means drawing a *second* one with a new seed and reporting both. `draw_sample()` shuffles
the rows so the adjudicator does not work through one stratum at a time, because judging 25 hooks
in a row invites a consistent bias.

### 29c. The verdict vocabulary (vocabulary of 2026-12-03)

**A row is judged in two steps, and the answers are recorded separately.** The scope of the resource
includes natural glues (§43), so a promiscuous molecule can be a genuine bridge: a lipid, a cofactor or
a pigment is not disqualified by being common. Conversely, a designed drug can sit in a complex that
forms without it. What decides the verdict is whether the association of the two proteins depends on
the ligand, and the same test applies to designed and natural ligands; the qualifier records the origin.

1. **Structure.** Does one ligand copy contact two distinct proteins at a real interface? If not, the
   row is a `false_positive` with a structural reason.
2. **Role.** If it does, does the association depend on the ligand? A complex is *constitutive* when
   it forms stably under physiological conditions without the ligand; a ligand that stabilises a weak or
   transient interaction is a glue. A ligand the association depends on is a `true_positive`, qualified
   by `bridge_class`; any other bridging ligand is a `false_positive`, qualified by a role reason.

| | association depends on the ligand | constitutive complex |
|---|---|---|
| designed ligand | `true_positive`, `bridge_class` `designed` | `false_positive`, `fp_reason` `constitutive_complex_ligand` |
| endogenous or natural ligand | `true_positive`, `bridge_class` `natural_glue` | `false_positive`, `fp_reason` `cofactor_ride_along` |

| Verdict | Meaning | Qualifier |
|---|---|---|
| `true_positive` | one ligand copy bridges two distinct proteins at a real interface, and their association depends on the ligand | `bridge_class` |
| `false_positive` | not a ligand-bridged protein pair, or a bridge by a ligand the association does not depend on | `fp_reason` |
| `unsure` | the coordinates and the literature do not settle it; `verdict_note` names the candidate class | `unsure_reason` (optional) |

`bridge_class` (for a true positive):

| Value | Use when |
|---|---|
| `designed` | a designed or drug-like compound on which the association depends: a glue, a bivalent molecule (PROTAC) or a covalent hook |
| `natural_glue` | the association of the two proteins depends on the molecule, or the molecule is the physiological signal that brings them together: auxin or JA-Ile in their receptor complexes, fusicoccin on 14-3-3, a lipid antigen between CD1d and a T-cell receptor |

`fp_reason` (for a false positive):

| Reason | Kind | Meaning |
|---|---|---|
| `single_protein_pocket` | structure | the ligand sits in one protein's pocket and grazes the other |
| `crystal_packing` | structure | the two proteins are lattice neighbours, not a biological assembly |
| `homodimer_only` | structure | two copies of one protein; a documented scope choice (§17b), recorded so the choice has a price |
| `peptide_additive` | structure | the small partner is an additive, tag, linker or construct remnant, not a client peptide |
| `annotation_error` | structure | the PDBe annotation the pipeline relied on is wrong |
| `cofactor_ride_along` | role | an incidental endogenous molecule in a constitutive complex: a membrane lipid, pigment, glycan, metal cluster or nucleotide in the seam of a complex that assembles without it |
| `constitutive_complex_ligand` | role | a designed or drug-like ligand in a constitutive complex, binding at or across the existing interface without being required for it: an inhibitor at the α/β-tubulin interface, in the RabGGTase heterodimer or in HadAB. The designed counterpart of `cofactor_ride_along` |
| `crystallisation_additive` | role | a crystallisation or purification additive that is not a peptide (PEG, MES, glycerol, a detergent) |
| `catalytic_cosubstrate` | role | a substrate, co-substrate or product at a catalytic interface, typically touching the second protein at one or a few atoms (a nucleotide or flavin in transfer; §44) |
| `other` | — | explained in `verdict_note` |

The four role reasons describe a ligand-bridged pair (`STRUCTURAL_TP_REASONS`): the structural reading
counts them as true positives, the induced-proximity and designed readings as false positives (§29d).

**Why `constitutive_complex_ligand` is separate from `cofactor_ride_along`.** Without it, a designed
inhibitor in a constitutive heterodimer could only be recorded as `true_positive` / `designed`, which
inflates both the induced-proximity and the designed reading, or as `other`, which hides a systematic
class. Such complexes are not confined to the broad set: RabGGTase β (PGTB2) carries the UPS annotation
(§0c of `dataset_numbers.md`), colchicine (LOC) is among the compounds that put the most entries into the
drug tier, and prenyltransferase ligands sit in the bivalent set. Keeping the designed and the endogenous
case apart shows how much of the background is designed chemistry, and leaves the meaning of existing
`cofactor_ride_along` verdicts unchanged.

`unsure_reason` (optional): `partner_not_resolved` (most of the second protein is not modelled, §29f),
`role_unclear` (the bridge is real but whether the association depends on the ligand is not settled), `other`.

**The grey zone.** The line between `natural_glue` and `cofactor_ride_along` is a judgment about the
biology, and the same compound can fall on either side in different structures: cardiolipin between the
subunits of a respiratory supercomplex may be a natural glue (§19b), cardiolipin in the seam of a
constitutive membrane complex is not. Each row is decided from its own structure and literature, and the
note says what the decision rests on; a row that cannot be decided is `unsure` with `role_unclear`. The
same boundary runs through designed chemistry: a stabiliser of the 14-3-3–client interaction is a glue,
an inhibitor in the tubulin heterodimer is `constitutive_complex_ligand`.

`score_precision()` reports, without correcting anything, the rows whose qualifier does not fit their
verdict (a true positive without `bridge_class`, an `fp_reason` on a true positive, an unrecognised value;
`check_vocabulary()`). A figure is final only when that list is empty.

### 29d. Scoring

- **Wilson score intervals**, not the normal approximation. A stratum with 25 of 25 true positives
  has a normal interval of [1.00, 1.00], which is nonsense; its Wilson interval is [0.87, 1.00],
  which is not. Precision estimates land at the extremes, which is exactly where the normal
  approximation fails.
- **`unsure` is a bound, not a discard.** The report gives precision over the decided rows and
  again counting every `unsure` as a false positive. The truth is bracketed rather than assumed.
- **Partial adjudication is safe.** The report states how many rows are blank and does not pretend
  an incomplete audit is a result.
- An unrecognised verdict is **reported**, not silently dropped.

### 29e. What to put in the manuscript

The overall size-weighted figure, the worst-case bound, the per-stratum table with intervals, the
sample size, the allocation scheme and **the seed**. A precision figure without its sampling scheme
is not checkable, and a reviewer is entitled to redraw the sample.

### 29f. The measured result (seed 20261019, n = 100)

The adjudicated sample returned **61 TP / 25 FP / 14 unsure**.

| Stratum | pop | n | Structural | 95% CI | Induced-proximity | 95% CI |
|---|---|---|---|---|---|---|
| broad_only | 7,912 | 25 | 91.7% | [0.74, 0.98] | **8.3%** | [0.02, 0.26] |
| glue | 159 | 25 | 95.2% | [0.77, 0.99] | 95.2% | [0.77, 0.99] |
| protac | 117 | 25 | 100.0% | [0.87, 1.00] | 100.0% | [0.87, 1.00] |
| hook | 46 | 25 | 93.8% | [0.72, 0.99] | 87.5% | [0.64, 0.97] |
| **size-weighted** | | 100 | **91.9%** | | **11.8%** | |

Worst case (every `unsure` a false positive): structural **87.9%**, induced-proximity **11.0%**.

**The gap is one verdict category.** Of the 25 induced-proximity false positives, **21 are
`cofactor_ride_along`** — 20 in `broad_only`, 1 in `hook` — against 2 `other`, 1 `homodimer_only`
(a documented scope choice, §17b, not a defect) and 1 `single_protein_pocket`.

Three conclusions, all of which belong in a write-up:

1. The structural claim holds at 91.9%. The instance-level validation does what it claims.
2. The 8.3% on `broad_only` is the structural membership rule measured by hand, not a newly
   discovered defect — it is the same fact as the 55.8% of entries retaining no designed bridging
   molecule once cofactors are excluded.
3. The modality subsets are 87.5–100% under **either** reading, so the practical instruction is to
   use them rather than `df_final_all` for degrader work.

**For the next audit.** 9 of 25 hooks came back `unsure`, and **8 of those 9 carry the note
"majority of partner not resolved"** — a systematic property of the covalent-hook set, where the
partner is often only partly modelled, not curator hesitancy. Either over-sample hooks or add an
explicit `partner_not_resolved` verdict so the unresolved fraction is reported in its own right.
*Done in the vocabulary of 2026-12-03:* `partner_not_resolved` is an `unsure_reason` (§29c, §29h), so
the row stays a bound and the unresolved fraction is counted.

### 29g. Reading an adjudicated worklist back

Use `read_worklist()`, never a bare `pd.read_csv()`. The adjudicated file came back in **cp1252**
— Excel's default on Windows — and one smart quote in a free-text `verdict_note` is enough to raise
`UnicodeDecodeError: byte 0x93`. `read_worklist()` tries utf-8 → utf-8-sig → cp1252 → latin-1,
returns `(frame, encoding)` and prints which worked. **Any file a human edits outside the pipeline
needs this treatment**, and the reason to print the encoding rather than silently succeed is that a
file that decoded as latin-1 may still contain mojibake worth looking at.

`score_precision(worklist, scope=…)` selects the reading, always **on a copy**, so the caller's frame
is never mutated and the scorings can be taken in any order:

| `scope` | Question | True positives |
|---|---|---|
| `"structural"` | is this one ligand copy bridging two distinct proteins? | every `true_positive`, plus the false positives for a role reason (`cofactor_ride_along`, `constitutive_complex_ligand`, `crystallisation_additive`, `catalytic_cosubstrate`) |
| `"induced_proximity"` *(default)* | is this a designed bridge or a natural glue? | every `true_positive`, whatever its `bridge_class` |
| `"designed"` | is this a designed bridge? | `true_positive` with `bridge_class` `designed`; a `natural_glue` counts against it, as does a designed ligand in a constitutive complex. A true positive without `bridge_class` is counted as designed, and their number is printed |

`external_validation.ipynb` §9 prints all three and writes them to `precision_audit_results.csv`, one
row per stratum and reading, with the columns `scope` and `vocabulary`.

### 29h. Changing the vocabulary during an audit (2026-12-03)

The vocabulary used before 2026-12-03 had no `bridge_class`, and its `cofactor_ride_along` read "a
promiscuous cofactor or structural lipid, not designed or natural induced-proximity chemistry". That
definition was meant to exclude natural glues, but the default scoring could not tell a natural glue from
an incidental molecule: an adjudicator who judged the molecule recorded a natural lipid glue as
`cofactor_ride_along` (a false positive for induced proximity), and one who judged the interaction recorded
it as `true_positive`, with nothing to say which. The vocabulary of 2026-12-03 (`VOCABULARY_VERSION`):

- adds `bridge_class` (`designed`, `natural_glue`) for true positives, so natural-glue precision is
  reported apart from designed-chemistry precision, in line with the designed and endogenous layers of
  §43;
- narrows `cofactor_ride_along` to an incidental endogenous molecule in a constitutive complex;
- adds `constitutive_complex_ligand` (a designed ligand in a complex that forms without it, the designed
  counterpart of `cofactor_ride_along`), `crystallisation_additive` (non-peptide additives, which no
  earlier reason covered) and `catalytic_cosubstrate` (requested in §44 for transfer reactions), and
  states the role test as one question for designed and natural ligands alike;
- adds `unsure_reason`, with `partner_not_resolved` as §29f recommends;
- adds the `"designed"` reading, and counts the four role reasons as structural true positives.

**Why this is allowed mid-audit.** §29b fixes the seed and the sample; it does not fix the vocabulary.
Changing the vocabulary is legitimate provided it is documented and applied to every row of the worklist,
including those judged before the change. The §9 cell adds the new columns, empty, to a worklist of the
earlier vocabulary (keeping a copy of the file as it was, `…before_vocabulary_2026-12-03.csv`), and the
scoring cell lists every true positive without `bridge_class` until each row has been revisited. A row
recorded as `cofactor_ride_along` under the earlier vocabulary must be re-judged: under the new one it may
be a natural glue. So must a `true_positive` in a constitutive complex (tubulin, RabGGTase, HadAB): under
the new vocabulary a designed ligand there is `constitutive_complex_ligand`.

**Figures scored before 2026-12-03 are old-rule figures.** The v1.1 sample (§29f: 91.9% / 11.8%) and the
sample of the build of 2026-11-30 (73.7% / 42.8%) were scored under the earlier vocabulary. Quote them as such, or
re-score them after revisiting the rows. The first sample scored under the new vocabulary was drawn on the build of
2026-12-02 and adjudicated in full: structural 83.2%, induced-proximity 24.0%, designed 2.9%, population-weighted
(`dataset_numbers.md` §13c).

---

## 30. PISA Threshold Sensitivity

`pdbe_pisa_data_retrieval.mechanism_sensitivity()` and `binding_site_analysis.ipynb` §5.6.

**The problem.** `classify_mechanism` turns two continuous PISA quantities into a four-way label
using two thresholds (§10), and those thresholds do most of the classification work. The default
p-value cut of 0.5 is permissive: PISA's p-value asks whether an interface is more hydrophobic
than a random surface patch of the same size, so 0.5 admits anything no worse than chance. A
reader is entitled to ask which mechanism results are properties of the structures and which are
properties of the cut.

**The method.** Purely local. `pisa_data` already carries `ip_area` and `ip_p_value` for every
entry, so the whole grid is a re-classification with no network access — it runs on any saved
build, including an archived one. The default grid tightens each threshold separately before
tightening both, so the contribution of each is visible rather than confounded:

| min_area (Å²) | max_p | Role |
|---|---|---|
| 200 | 0.50 | published default |
| 200 | 0.10 | p only |
| 200 | 0.05 | p, hard |
| 500 | 0.50 | area only |
| 500 | 0.10 | both |
| 1000 | 0.05 | strictest |

**Which number to quote.** `frac_direct_of_contacting` — the share of entries *that have a detected
interface at all* which the thresholds call direct. The plain `frac_direct` is diluted by entries
with no PISA data, which no threshold choice can affect, so it understates how much work the cut
is doing.

**What it has to settle.** §5.2 of the analysis reports that a direct interface is present in ~98%
of complexes of *every* modality, and concludes that contact presence carries no modality
information. That conclusion is safe only if the modalities stay together as the cut tightens.
`format_sensitivity()` therefore states a verdict rather than leaving it to be read off the table:
if the largest between-modality spread at any threshold is under 10 percentage points, the claim
is a property of the structures; if not, it is threshold-dependent and must be reported with the
threshold it was measured at.

### 30a. The measured result — the p-value cut does all of the classification

| min_area (Å²) | max_p | `frac_direct_of_contacting` |
|---|---|---|
| 200 | 0.50 *(default)* | **59.3%** |
| 500 | 0.50 | 53.6% |
| 200 | 0.10 | 2.2% |
| 500 | 0.10 | 2.0% |
| 200 | 0.05 | **0.0%** |
| 1000 | 0.05 | 0.0% |

Tightening p from 0.50 to 0.05 costs **58.0 points**; tightening area from 200 to 1,000 Å² costs
**5.7**. Essentially nothing in the dataset reaches p ≤ 0.1, so the significance term admits almost
everything at 0.5 and almost nothing below it: **it is a near-constant, not a test.**

**How to report it.** The direct/weak split is an **area-based** classification. State the
significance cut and disclose that it is non-discriminating. Do not describe a *direct contact*
class as having passed a statistical test.

**What is unaffected.** The contact-presence claim (glue 98.8%, hook 100.0%, PROTAC 97.4%) reads
`pisa_has_pp_contact` directly and never passes through `classify_mechanism`, so no threshold
choice touches it. `format_sensitivity()`'s verdict now says this explicitly: it names the
direct/weak split as the threshold-dependent claim, not contact presence. An earlier version of the
report named the wrong one.

**Two implementation traps, both now covered by tests.** The "default vs strictest" comparison must
select those two grid points **by name**: sorting the grid by `(min_area, max_p_value)` puts
`(200, 0.05)` first and `(1000, 0.05)` last, so comparing row 0 with row −1 printed a meaningless
`0.0% -> 0.0%`. And a test asserting on the report's prose must flatten the line wrapping first
(`_flat()` in `test_pisa_sensitivity.py`), or it fails on rewording rather than on behaviour.

**What it cannot settle.** A structure with no detected interface, or with no PISA record, is
unaffected by any threshold — those populations are fixed by the retrieval, not the cut. The
sensitivity analysis is about the boundary between "direct" and "weak/ambiguous" only, and the
report says so.

Exported to `outputs/pisa_threshold_sensitivity.csv` for the supplementary table.

---

## 31. Where Documentation Lives (v1.1 restructure)

`README.md` had grown into a mixture of user instructions, version history, pipeline internals and
accumulated caveats — which meant the one file a new user reads was also the file least likely to
be read to the end. v1.1 splits it by audience, and the split is a contract, not a suggestion.

| File | Audience | Contains |
|---|---|---|
| `README.md` | someone about to use the data | install, notebook map, key outputs, modality definitions, the three things that change how a number should be read, troubleshooting. **Nothing historical.** |
| `CHANGELOG.md` | someone comparing two builds | what changed in each release and why |
| `PIPELINE_NOTES.md` | someone debugging, or about to rebuild | step detail, the scope rule, the mechanism-threshold result, the precision audit, build provenance, the known instabilities, the release-build procedure (§9) |
| `assumptions.md` *(this file)* | someone writing code | schema, keys, APIs, thresholds, edge cases, decisions |
| `CLAUDE.md` | an AI assistant | orientation and the gotcha list |

**Rules that keep it from re-collapsing:**

1. A new fact goes to `assumptions.md` (schema or decision), `CHANGELOG.md` (release change) or
   `PIPELINE_NOTES.md` (internal or instability). **Not to the README.**
2. The README quotes **no** dataset counts except the current build's headline figures, and says
   next to them that `SNAPSHOT.json` is authoritative.
3. Each doc links to the others rather than restating them. Where a fact genuinely has to appear
   twice — the precision result and the structural-scope caveat do, because a reuser may read only
   the README or only the deposit's `README_DATA.md` — the duplication is deliberate and both
   copies are updated together.
4. All four live in the repository root and all four are named in the README's documentation
   table, so nothing is orphaned. The manuscript, the dataset-numbers record, the deposit guide and
   the publication reassessment are working documents kept **outside** the repository; nothing in
   the repository links to them.


---

## 32. v1.2 scope change — what code has to know

v1.2 changes what the database *contains*, not just how it is computed. Three things follow for
anyone writing code against it. Full reasoning: `claude/v1.2_design_notes.md`; what was built and
verified: `claude/v1.2_implementation_record.md`.

### 32a. One module owns the weight and accession rules

`scripts/partner_scope.py` is the single source of the Step 2 weight floor, the UniProt accession
filter and the partner classification. Step 2, both analysis notebooks and
`scripts/gold_standard.py` all import it.

This replaces mirrored constants, and the reason is §26a. `gold_standard.py` used to copy the
pipeline's thresholds by hand under a comment saying they must match, "because a diagnostic that
silently used a different threshold from the pipeline it diagnoses would be worse than no
diagnostic at all". That is precisely what had happened: the diagnostic reimplemented a mutual-PPI
test that *looked* like Step 2's but pooled accessions across the entry instead of testing each
pair, and never implemented the weight test at all. Both copies parsed. They answered different
questions, and three successive miss classes were mislabelled as a result.

**Rule: do not restate a threshold that `partner_scope` already defines.** Import it.

### 32b. `partner_class` — a peptide side is not a protein side

The asymmetric floor admits a protein bound to a client peptide. Those entries are in scope, but
the peptide side is **not comparable to a protein side** and must never be pooled with one.

| Granularity | Column | Where it comes from |
|---|---|---|
| per site (one protein entity) | `partner_class` ∈ {`protein`, `peptide`, `below_floor`, `unknown`}, `entity_weight` | `extract_site_descriptors`, both analysis notebooks |
| per entry | `has_peptide_partner`, `peptide_partner_entities` | `partner_scope.annotate_peptide_partners`, Step 5.6d (`df_final_all`, from v1.3.0) and Step 6.1 (every subset) |
| per entry | `macrocycle_ligand`, `max_ring_size`, `macrocycle_ligand_ccds` | `designed_chemistry.annotate_macrocycle_ligands`, Step 5.6d (`df_final_all`) and Step 6.1 (recomputed per surviving contact) |
| per entry | `peptide_ligand`, `n_peptide_bonds`, `peptide_ligand_ccds` | `designed_chemistry.annotate_peptide_ligands`, Step 5.6d (`df_final_all`) and Step 6.1 (recomputed per surviving contact) |
| per pair | `partner_class_a/b`, `partner_is_peptide`, `accession_status_a/b` | `pair_provenance`, Step 2 |

**Use the right key for the frame's granularity.** `partner_class` is per-entity, so it cannot
apply to `df_pisa`, `area_df` or `hbond_by_role` — those have no entity column. Use
`stratify_by_peptide_partner` with the entry-level flag there. Applying `partner_class` to an
entry-level frame fails silently: `== "protein"` masks everything out, and `!= "peptide"` masks
nothing, so it looks like stratification and is not.

Why it matters, concretely: a peptide contributes fewer interface residues *by construction*, so
pooling biases residue counts, interface composition, hydrophobicity and conservation in a
direction unrelated to mechanism. And it does not bias both arms equally — a client phosphopeptide
is annotated as the **target**, so the stratum lands almost entirely in `role == "target"` and
skews the UPS-vs-target comparison specifically.

`unknown` and `below_floor` sites are withheld from **both** strata by
`split_by_partner_class`. Defaulting an unweighted site into one would make a missing value look
like a measurement — §25d's empty-list contract applied to the weight map.

**The stratum is more redundant than its size suggests.** In the gold-standard work 170 structures
reduced to 14 independent systems, two of which held 132 of them, and 12 of the 14 are 14-3-3. Use
`partner_class_report`, which prints the system count beside the site count, and never quote a site
count as evidence on its own.

### 32c. Additional gotchas

*These belong in §16's list; they are collected here for the v1.2 release and should be folded in
at the next pass over that section.*

**28. An all-`ambiguous` or mostly-`no_ligand_atoms` `moa_call` column is a bug report, not a
finding.** `moa_call` depends on `by_entity_ligand_atoms` from Step 5.5 (`begin["atom_names"]`). If a
build carries no ligand atoms, every rule abstains and the calls are `ambiguous` with
`moa_basis == "no_ligand_atoms"` — which is indistinguishable from a real result saying mechanisms
cannot be resolved unless you read the basis. The Step 5.5 check cell splits the profiles into
ligand atoms for two or more proteins / one / none (and, for none, "no protein contact mapped" vs
"contacts mapped but no atom names") and asserts that at least one profile has atoms;
`moa_classifier.format_moa_report` warns when the ambiguous share is high.

**29. `NaN or {}` is `NaN`, so `(row.get(col) or {})` is unsafe for a column that may be missing
from some rows.** The site frames are built by `pd.concat` over the three modality pickles, and
pandas fills a column absent from one of them with `NaN`. A float is truthy, so `or {}` does not
fire and `.items()` raises `AttributeError`, killing the whole extraction on one legacy row. Read
such a column with `isinstance(x, dict)`, not `or`. This is gotcha 18 in a new place, and it was
found by *executing* a patched extractor, not by parsing it.

**30. `pd.to_numeric` raises on a dict or set and returns an array for a multi-element list.**
Not every bad value coerces to `NaN`: `pd.to_numeric({})` raises `ValueError`, and a
multi-element list yields an array whose `pd.isna` is ambiguous in a boolean context. Any weight
coercion reading stored data should accept only scalars and single-element sequences and map
everything else to `None` — `partner_scope.entity_weight_numeric` does.

**31. An asymmetric floor cannot be evaluated against a running extremum.** `has_weight_qualifying_pair`
used to track the largest per-pair minimum weight and compare it to the floor at the end, which is
equivalent to a per-pair test only when the rule is symmetric. Under `max > 2000 and min > 300` a
26 kDa + 433 Da pair (min 433) *qualifies* while a 1.5 kDa + 1.4 kDa pair (min 1400) does not — the
two rank in the opposite order to how they qualify. Test each pair.

**32. `accessions[0]` can key an entity by a feature ID — and sorting the list is not the fix.**
A list that begins with `PRO_0000058606` makes a positional pick key a processed-peptide entity by
a UniProt chain-feature ID that no endpoint resolves — Step 5.3's name mapping and Step 5.6c's
FASTA fetch both 404 on it. Use `partner_scope.pick_primary_accession`, which skips feature IDs
and returns `None` rather than a plausible-looking one.

**It must NOT sort.** UniProt, and the PDB search index that carries its mapping, list an
entity's **primary accession first**, so the order of the list is the information. The accession
lists reach Step 3 exactly as Solr returned them (Step 1 `ensure_list` and Step 2 copy them
unchanged), and the pick is the **first real accession in that order**. An earlier v1.2 revision
sorted "for determinism", which keyed a multi-accession entity (a fusion construct, say) by
whichever accession sorted lowest rather than by its primary one. Solr lists are in a fixed order,
so the pick is deterministic without sorting; only a `set`, which has no order, is sorted. The
isoform handling follows from the same rule: an isoform listed first is returned as written
(`P40337-3`), and the numbering bridge strips the suffix itself.

**33. `size_excluded_bivalency` is a boolean column, not a `moa_call` value.** Earlier v1.2 builds
returned `moa_call == "size_excluded_bivalency"` and `moa_basis == "size_prior"`. Code that still
compares with either selects nothing and raises nothing, and a `.value_counts()` that used to show a
large `size_excluded_bivalency` bar now has none. Use the column.

**34. A cache that loads nothing must say why.** `0 entries from cache` was printed for Step 4 and for
the ligand frequencies on a run with files of the right name on disk, and the output could not show
whether the file was missing, written for another release, unreadable or fingerprinted differently.
`ReleaseCache.describe()` now answers that for every step (§33d). The general rule is the one of §27b:
a path that returns the same result for several different causes needs to report the cause.

**35. The glue and bivalent sets overlap.** `df_small_glues` is built per entry from compounds of
150–600 Da and `df_large` from compounds of 600–1700 Da, so an entry holding both can be in both
(`glue_size_class = both` after the union). Adding the set sizes counts it twice.

**36. `moa_call` is computed on the unpruned `df_final`.** `filter_by_residue_contacts` rewrites the
bound-molecule dicts afterwards (§16 gotcha 5) and the call is not recomputed. Join frames on `pdb_id`
and read the call from one frame; do not recompute it from a pruned `bm_interaction_profile`.

**37. The Step 6.1 file names did not change between v1.1 and v1.2, but their content did.**
`df_bivalent.pkl`, `df_protac_ubipathway.pkl` and `df_mhook*.pkl` from a v1.1 run are 700–1700 Da
frames without `moa_call`; read as v1.2 files they would silently give the wrong PROTAC set. The
loaders check for `moa_call` and `size_excluded_bivalency` for that reason. When you add a loader, do
the same, or read through `scripts/modality_sets.py`.

**38. HTTP 429 is not "no sequence".** Step 5.6c fetches one UniProt FASTA per accession and
UniProt rate-limits bursts. In the 2026-11-13 re-run 2,189 of 2,306 requests came back 429 and
`NumberingBridge` recorded every one as unavailable — it put the accession in `_failed_fetch`, and
`prefetch()` skips everything in `_failed_fetch`, so even a second call would have asked for
nothing. 98.9% of 255,994 sites came out unconvertible (a healthy build converts ~99.5%), and every
UniProt-frame result downstream — the ubiquitination accessibility classification, the PDB-observed
vs UniProt-annotated binding residues, the conservation overlap — was empty, without an error.

`scripts/uniprot_numbering.py` now separates the two outcomes. A real answer (404 and the like)
is permanent: `_failed_fetch`, not asked for again. No answer (429, 5xx, timeout, connection
error) is retried per accession with a pause that honours `Retry-After` and doubles each attempt,
slows the rest of the run after a 429, ends a pass after `circuit_breaker` unanswered requests in a
row (so a rate-limit storm costs a pause, not hours), and lands in `_refused`, which the next
`prefetch()` asks for again. `prefetch(accessions, retry_rounds=N)` repeats that with a longer pause
each round and returns `{requested, held, unavailable, pending, n_fetched}`; `pending` is what a
caller that needs complete coverage must treat as a failure.

Step 5.6c uses that: it **stops**, before the maps are built and before anything downstream is
written, if more than 1% of accessions are still unanswered
(`NUMBERING_MAX_UNANSWERED_FRACTION`), and **stops before re-saving `df_final_all`** if fewer than 50%
of sites have a validated map (`NUMBERING_MIN_CONVERTED`; `ALLOW_LOW_NUMBERING_COVERAGE` overrides).

**39. A numbering cache could hold thousands of sequences and still yield almost no maps.**
`entity_to_uniprot_map` stored an EMPTY map whenever the sequence was missing, and an empty map is
cached like any other. It was not rebuilt when the sequence arrived later, so the cache loaded
"5,028 sequences, 12,102 maps" and then reported "159 built, 11,943 empty". Two changes: an empty
map is no longer cached while its sequence is missing (that emptiness says nothing about the
construct), and a cache written by the old code is repaired on load — an empty map whose accession
now has a sequence is dropped and rebuilt locally (no requests; the load message says how many).
`summarise_audit` also printed an empty "worst proteins" table when `protein_name` was null (the
pipeline's dataset-wide audit), because `groupby` drops null keys; it now keeps them.

### 32d. §26's recommendation was tested and is superseded

§26 names relaxing Step 2's mutual-PPI requirement as "the first thing to test". It was tested.
Measured cost: **+13.5%** of Step 2 entries. Measured recall gain: **1** of the 178 curated
structures that the pre-v1.1.1 diagnostic had attributed to it (see §26a for that
misattribution). The requirement was not doing the work it was credited with.

v1.2 relaxes it anyway — `require_mutual_ppi=False` is now the default — but on the conceptual
ground that it is not the resource's claim: Step 4's instance-level `boundMoleculeId` test is.
**Step 2b replaces it with assembly co-membership**, a weaker and better-founded check that the two
proteins share a deposited biological assembly. A pair whose membership cannot be determined is
**kept and counted**, never dropped: treating "unknown" as "not co-resident" would let an API
outage shrink the database and report it as a filter result, which is the §27b pattern this project
has now hit three times.

The structures §26 was trying to explain were rejected by the **protein-weight floor** (§10, §32b),
not by mutual PPI.

---

## 33. The release setting, the PDB caches and the 600 Da boundary

Two things changed after the v1.2 mechanism call: how the pipeline decides which PDB release it
belongs to, and where the glue / PROTAC boundary sits.

### 33a. One release, one refetch switch, a cache per PDB-reading step

A database is coherent with a PDB release only if everything retrieved from the PDB was retrieved
for that release. Before v1.2 each step had its own date or its own switch (Step 1 had
`FORCE_STEP1_REFETCH`, Step 5.6 derived a date from the clock), so one stale cache was enough to
mix releases silently. Now two settings at the top of `ProxiPDB_pipeline.ipynb` govern everything:

| Setting | Meaning |
|---|---|
| `PDB_RELEASE_DATE` | The wwPDB Wednesday release the build belongs to (ISO date). It names every cache file, is stored inside each file, and is written to `SNAPSHOT.json`. `BUILD_ID` equals it |
| `FORCE_REFETCH` | `True` ignores every cache and retrieves everything again |

`scripts/release_cache.py` implements them. Caches, all in `outputs/` as `<stem>_<release>.pkl`:

| Step | Stem | Keyed by | Stored only if |
|---|---|---|---|
| 1 | `pdb_data` | the query | the crawl completed |
| 2b | `assembly_membership_cache` | PDB ID | the request returned an answer |
| 4 | `step4_binding_sites` | PDB ID + fingerprint of (`STEP4_MIN_RESIDUES`, protein entities, candidate ligands) | no request raised (`step4_failed_ids`) |
| 5.1 | `ligand_frequency` | CCD code | the count was retrieved |
| 5.5 | `bm_interactions` | PDB ID + fingerprint of (bridging bound molecules, author chain map, `BM_PARSER_VERSION`) | a profile came back for every bound molecule |
| 5.5b | `ccd_bond_graph_cache` | CCD code | the graph was retrieved |
| 5.6 | `compound_annotation_cache` | (CCD, endpoint) | the status is a real answer, not a timeout (§7d) |
| 5.7 | `pisa_interfaces` | PDB ID + fingerprint of the chain map | status ∈ {`ok`, `no_interface`, `not_found`, `too_large`} |
| 5.8 | `conservation` | PDB ID + fingerprint of sequences, residues and PISA residues | conservation data was available |

Rules that follow from this:

- **A changed input is a miss, not a stale hit.** Change an upstream filter and the affected entries
  are retrieved again; unchanged ones are reused.
- **A failed request is never cached.** A timeout looks identical to an empty answer (§27b), so
  caching it would turn a network blip into a permanent "no data".
- **A cache written for another release is not read.** A new release starts empty; the old files stay.
- **The date is a label, not a time machine.** PDBe serves only its current release. Retrieving fresh
  data under an older date would mislabel it, so the settings cell warns when the date is not a
  Wednesday, lies after the latest release, or is older than the latest release with no cache on disk.
- **Step 5.6c's numbering cache stays unversioned** (`uniprot_numbering_cache.pkl`) because the
  analysis notebooks read it by that name; it honours `FORCE_REFETCH`. UniProt requests (Step 5.3) are
  not covered by `PDB_RELEASE_DATE`.
- Step 4's worker is positional, so the frame it receives may be a subset (the entries without a
  valid cache entry).

Old unversioned caches (`compound_annotation_cache.pkl`, `assembly_membership_cache.pkl`,
`ccd_bond_graph_cache.pkl`) are no longer read. `pdb_data_<release>.pkl` is looked up under the date
you set: if the notebook last ran with a different date, the file for the new date is retrieved.

### 33b. The 600 Da boundary and the names of the Step 6.1 frames

| v1.1 | v1.2 |
|---|---|
| `df_mglue` 150–700 Da | `df_small_glues` 150–600 Da (every call) + `df_large_glues` (>600 Da, `glue_like`) |
| `df_protac` (saved `df_bivalent`) 700–1700 Da | `df_protac` (saved `df_bivalent`) >600 Da, `bivalent_like` / `ambiguous` — **same names, different content** |
| `df_protac_ubipathway` | `df_protac_ubipathway` — same name, different content |
| `df_strong_protac_rescued`, `protac_range` | `df_strong_protac_rescued`; `protac_range` → `large_compound_range` |

An intermediate v1.2 build called the bivalent frames `df_potential_*`. That was reverted: a weight
cannot show bivalency, but the content filter (`moa_call`) now does what the word was hedging.

Why 600: the smallest bivalent PROTAC known is about 650 Da, so a compound under 600 Da is not
bivalent on size grounds, and 700 Da sat inside the range where bivalent molecules exist. A molecular
weight cannot show bivalency; `moa_call` is the contact-based evidence (§11h).

Step 5.5b's size prior is a setting, `MOA_SIZE_EXCLUSION_DA` (default 600, strict `<`), so the rule
text, the classifier and the weight-band cross-tabulation always report the value in use. It is
deliberately the same number as `small_glue_range[1]`; Step 6.1 prints a warning if they differ. Change
both together, and `scripts/notebook_helpers.py` with them.

Compatibility: because the file names did not change, a v1.1 `outputs/` folder holds
`df_bivalent.*`, `df_protac_ubipathway.*` and `df_mhook*.*` that look like v1.2 files but have
no `moa_call` / `size_excluded_bivalency` column and a different weight band. They are recognised by
the missing column: `scripts/modality_sets.py` raises ("written by a pipeline older than v1.2"),
`external_validation` and `keyword_search_comparison` skip them with a message. Re-run Step 5.5b and
Step 6.1 (which overwrites them) or delete them. Analysis-notebook outputs stay as saved until the
notebooks are re-run.

### 33c. Chain IDs: label and author

A PDB chain has two IDs. The **label** ID (`struct_asym_id`, mmCIF `label_asym_id`) is assigned by
the PDB; the **author** ID (`auth_asym_id`, the Solr index field `chain_id`) is the depositor's
("A", "o7", "A-1"). They are often equal and often not. `bound_molecule_interactions` reports
author IDs (the ligand's own chain is named there too); PISA reports label IDs.

On the first full v1.2 build, Step 5.5 matched contacts to entities with the label IDs, so
48,369 of 106,153 profiles (46%) had no mapped contact, 48,357 of them with chain IDs that matched no
entity, and Step 5.5b called them `no_ligand_atoms`.

Fix: Step 1 now retrieves `chain_id` next to `struct_asym_id` and stores it as `auth_asym_id` on each
entity record (no further PDB request). Step 3 builds two entity maps from it, each as
`{entity_id: [chain, ...]}` with identical keys:

| Map | Columns | Used by |
|-----|---------|---------|
| label IDs | `protein_entity_to_struct_chains_all` / `_valid_int_only` | Step 5.7 PISA; the analysis notebooks' per-site `chain_ids` |
| author IDs | `protein_entity_to_author_chains_all` / `_valid_int_only` | Step 5.5 contact → entity matching |

The `_valid_int_only` columns are the `_all` columns restricted to the validated interacting
entities, as before. The former `protein_entity_to_chains_*` columns were renamed to
`protein_entity_to_struct_chains_*`; the analysis notebooks, `notebook_helpers.ENTITY_KEYED_COLUMNS`
and the patch scripts follow.

Consequences for a rerun: a cached `pdb_data_<release>.pkl` written before this change has no
`auth_asym_id`; the Step 1 cache cell stops with an error asking for one `FORCE_REFETCH = True` run.
Steps 2 to 5 then have to be re-run. The `bm_interactions` cache is fingerprinted on the author map,
so profiles whose label and author IDs are equal are reused and the rest are retrieved again. The
Step 5.5 check cell prints example unmatched chains next to the registered author chains, so a
remaining mismatch is visible. 
**First run after the fix.** Profiles with no mapped contact fell from 48,369 to 18,160 of 106,191
(18,148 with unmatched chain IDs); 87,892 now carry ligand atoms for two or more proteins. The
diagnostic examples showed the rest: the endpoint names a symmetry-related copy of a chain with a
suffix (`B_2`, `A_3`) while the entity map holds `B`, `A`. `resolve_contact_chain` matches the exact
ID first and then removes a trailing `_<digits>`, so a copy is attributed to the entity of its chain
and an author ID that itself contains an underscore still matches. `by_entity_residues` merges a
chain and its copies per entity by residue number, as it already merged the chains of a homodimer;
the `chain_id` stored is the first one seen. Cached profiles from the run before this change would
be reused (same chain map), which is why `BM_PARSER_VERSION` joined the cache fingerprint.

### 33d. Cache diagnostics, checkpointing and the UniProt names file

**Observed.** On the run of 2026-11-11 Step 4 reported `0 entries from cache, 13,331 retrieved
[step4_binding_sites_2026-11-11.pkl]` and the ligand frequencies `0 from cache, 2,940 retrieved
[ligand_frequency_2026-11-11.pkl]`, although files with those names were in `outputs/`. The output
does not show why, so the cause is not established. A cache is not read when its file is missing,
was written for another release (the release is stored inside the file, so a renamed file is
ignored), is not a release cache (an earlier version of the pipeline wrote another format), could
not be unpickled (for example a file cut short by an interrupted run), or when `FORCE_REFETCH` is
set; for Step 4 and Step 5.5 an entry is also retrieved again when its input fingerprint changed.

**What changed.**

- `release_cache(stem)` in the settings cell prints `cache <describe()>` for each step: entries
  loaded, `FORCE_REFETCH`, file unreadable (with the error), file not a release cache, file for
  release X while Y is set, or no file yet (listing the files for other releases that exist and are
  not used). `ReleaseCache.status`, `.describe()` and `.other_release_files()` are in
  `scripts/release_cache.py`.
- The summary of a retrieval has a fifth count, `n_changed`: entries that were cached but computed
  from other inputs and therefore retrieved again. `0 from cache` with a large `n_changed` is a
  fingerprint change, not a missing file.
- `retrieve_rows_cached(chunk_size=1000)` retrieves the missing rows in chunks and writes the cache
  file after each chunk (atomic write). Steps 4 and 5.5 use it, so an interrupted run resumes.
  The failed-request rule of §33a is unchanged: a record that may be the product of a failed request
  is never stored.
- Step 5.3 keeps `accession_to_entry_name` in `outputs/uniprot_entry_names.pkl`
  (`scripts/uniprot_names.py`: `load_names`, `save_names`, `fetch_entry_names`, `get_entry_names`).
  Only the accessions missing from the file are requested, in chunks of 200, with the file written
  after each answered chunk. Only names UniProt returned are stored, so an accession for which a
  request failed or that is obsolete is asked for again on the next run. The file has no release in
  its name: an entry name belongs to UniProt, not to a PDB build. `FORCE_REFETCH` ignores it, like
  every cache.

### 33e. The mechanism call for every molecule, and the final subsets

**Why.** In the first design every bridging compound below 600 Da was *called*
`size_excluded_bivalency`, so no small compound had a glue-or-bivalent assessment and the size
prior could not be tested. Now the contact rules (§11h) are applied to every compound, and the size
enters only as a true/false label next to the call. The label is then a check: a compound too small
to be bivalent should come out `glue_like`, and the ones that do not are listed in
`dataset_analysis.ipynb` §2b.

**Cost.** No additional API call: the contact records (Step 5.5) are fetched for every bridging bound
molecule, and the bond graph (PDBe chemical-component endpoints, cached per CCD) is now fetched for
all of them, which for the small compounds it already was for those present in the cache; the rule
evaluation is local, about 1.3 s per 20,000 bound molecules.

**Semantics.**

| Item | Rule |
|---|---|
| `moa_call` | `glue_like` / `bivalent_like` / `ambiguous`, for every entry; weight is not an input |
| `size_excluded_bivalency` | entry value `True` only if every bridging bound molecule is lighter than `MOA_SIZE_EXCLUSION_DA`; unknown weight counts as not small; each `moa_per_bm` record carries its own `size_excluded` flag |
| `moa_basis` | `atom_geometry`, `secondary_evidence`, `inconclusive`, `no_ligand_atoms` |
| entry pool | bound molecules that are not size-excluded; if all are, all of them |
| entry decision | within the pool, a decided call; `atom_geometry` over `secondary_evidence`, then more touched ligand atoms, then the lower `bm_id`; no decided call → `ambiguous` |
| `moa_bm_disagreement` | the whole entry's bound molecules reached different decided calls |

A large compound therefore decides an entry that also holds a small fragment, and the small fragment
cannot outvote it.

**Final subsets (Step 6.1).** *(From 2026-11-18 the selections below are applied per bound molecule: §33f; the entry-level wording describes what each frame means.)*

| Frame (file) | Weight | Selection |
|---|---|---|
| `df_small_glues` | 150–600 Da | all `moa_call` values (formerly `df_mglue`) |
| `df_large_glues` | 600–1700 Da | `moa_call == glue_like` and not `size_excluded_bivalency` |
| `df_bivalent` (in memory `df_protac`) | 600–1700 Da | `moa_call` `bivalent_like` or `ambiguous`, not size-excluded |
| `df_mhook` | 150–1700 Da | covalent bond — unchanged |

Every one has a `*_ubipathway` variant (`df_protac_ubipathway` for the bivalent set).
`ambiguous` stays on the bivalent side: a compound above 600 Da whose contacts do not show one shared
face is not called a glue. The step asserts that `df_large` is partitioned by the two selections
and prints a warning if an entry carries `size_excluded_bivalency = True` in the >600 Da set (weight
bands and label then disagree). The union of the large glues and the bivalent set is the old
600–1700 Da set; the small set is the old glue set. The rescue pools of §11j now feed `df_small_glues` and `df_large`
(by weight) and the large rescues are sorted by the call with the rest.

`notebook_helpers` exports `small_glue_range`, `large_compound_range` and `mhook_range` (the old
`mglue_range` and `protac_range` are gone); `SNAPSHOT.json` records them under
`weight_bands_da` as `small_glues`, `large_compounds` and `mhook`.

**Names.** The bivalent frames are `df_protac` (in memory) and `df_bivalent.pkl` /
`df_protac_ubipathway.pkl` (on disk), as in v1.1; an intermediate v1.2 build had `df_potential_*`
and was reverted (§33b). The content is the mechanism-restricted set, so a v1.1 file of the same name
is detected by its missing `moa_call` column, and `load_modality_frames` is the single place that
knows the file names.

**To adopt.** Re-run from Step 5.5b (the Step 5.5 profiles are reused from their cache), then Step
6.1; the later steps pick the `moa_*` columns up from `df_final`. Old `df_mglue*` files in
`outputs/` are stale. The analysis notebooks need a re-run for new numbers (§15b).

### 33f. Subsets are built per bound molecule (2026-11-18)

**Why.** The call, the weight, the frequency, the covalent flag, the peptide label and the contact
test belong to a bound molecule (CCD code + `boundMoleculeId`). Version 1.2's Step 6.1 decided them
for the entry, which fails for an entry with molecules of different kinds: the entry-level call
rested on one molecule chosen from a pool (§33e), an entry with a peptide left the glue, bivalent
and hook subsets with it (`route_peptide_entries`), and an entry with a covalent fragment lost its
non-covalent glue to the hook set. The maintainer asked that an entry stay in each frame it belongs
to, holding only the respective molecule, and that CCD code and `boundMoleculeId` always accompany
the call, so that a result can be checked and the molecule found afterwards.

**Rules** (`scripts/bm_subsets.py`; the weights, ranges and thresholds are those of §33b/§33e):

| Molecule | Subset |
|---|---|
| frequency > 60, or unknown | none (`reason_none` = `ligand_frequency` / `no_frequency`) |
| covalent, 150-1700 Da | `df_mhook`; never also small / large / bivalent |
| passes the contact test (>= `MIN_RESIDUE_CONTACTS` residues on >= 2 proteins) | 150-600 Da `df_small_glues` (every call); 600-1700 Da `df_large_glues` if its own `moa_call` is `glue_like`, else `df_bivalent`; a size-excluded molecule in the large band is in none and reported |
| fails the contact test, not covalent, higher-order topology (150-600 Da only) or strong single-residue contact, **in an entry in which no molecule passes** | as the core stream by weight and call; `RESCUE_IN_PASSING_ENTRIES = True` drops the last condition |
| peptide (Step 5.6d label) that passes the contact test | `df_peptide` (any weight); a rescued or covalent peptide goes there instead of the subset it would have been in |

A molecule is in one subset (a molecule of exactly 600 Da is the exception: both bands). An entry
is in as many subsets as it has molecule kinds, **one row per entry and subset**, and that row's
bound-molecule-, entity- and CCD-keyed columns are cut to the molecules of the subset
(`_prune_row(..., only_bms=...)`: proteins that touch only other molecules drop out; contact
residues are counted at `MIN_RESIDUE_CONTACTS` when every molecule of the row passes the test and
at 1 otherwise, as the rescue and hook paths did), the topology, peptide and macrocycle labels are
recomputed, and the `moa_*` columns are derived from the kept molecules' per-molecule results:
with one molecule the row's `moa_call` is that molecule's own call, so a row can no longer carry a
call that rests on a molecule it does not hold.

**Identification.** `moa_bm_id` + `moa_ccd_code` name the molecule the call rests on;
`subset_bm_ids`, `subset_ccd_codes` and `subset_moa_calls` list the molecules of a row in the same
order; `outputs/bound_molecule_moa.pkl` has one row per bound molecule of `df_final` with its
call, basis, rule, evidence, flags, the subsets it is in and the reason when it is in none. An
entry-level frame (`df_min2rescontact`, `df_final_all`) keeps the entry-level call and now also its
`moa_ccd_code`; its `moa_per_bm` still lists every molecule, including any the row's pruning removed.

**Consequences.** (1) Counts are molecule-level rows: an entry with a small glue and a PROTAC is
two rows (`pdb_id.nunique()` for entries), and `modality_sets.union_glues` keeps both rows of an
entry with a small and a large glue. (2) A peptide-mixed or covalent-mixed entry keeps its other
molecules in the glue and bivalent sets, so those sets are larger than the entry-level routing made
them. (3) Rescue is unchanged in scope (entries with no passing molecule), because widening it
admits any weak molecule that makes two hydrogen bonds; the number it would add is printed
(`rescue_candidate_in_passing_entry`). (4) `moa_bm_disagreement` of a subset row is computed over
the row's molecules only; the entry-level disagreement stays in `df_final`. (5) The Ubi-pathway
filter reads the UniProt list of the row, which follows its molecules: a row is in the pathway set
when a protein that contacts its own molecule is a UPS protein, not when any protein of the entry is.

## 34. The 2026-11-15 re-run — what code and prose have to know

**34a. Numbering cache.** `NumberingBridge._maps` is keyed `(accession, sha1, min_block)`. An empty
dict is never a valid map: `_load` drops every empty entry (message "dropped N empty maps (rebuilt on
demand, local CPU only)") and `save()` writes only non-empty maps. Rebuilding is local CPU; the
sequences are held. `resolve_site_map` provenance values are `identity`, `alignment`, `sifts`,
`unvalidated`, `unavailable`. Pipeline gate: `NUMBERING_MIN_CONVERTED = 0.90`.

**34b. Keyword baseline.** `BASE_FQ` in `keyword_search_comparison` is the Step 1 `FILTERS` polymer
clauses; the cache signature is the `BASE_FQ` list. `external_validation` §Keyword reads that cache.

**34c. Stage-conditional evidence.** In the miss diagnostics, `has_weight_qualifying_pair` returns
`None` unless a ligand-sharing protein pair exists. Callers distinguish `None` ("not reached") from
`False` ("reached, failed").

**34d. UPS annotation is not an E3 list.** `ubi_uniprot_dict` is built from the UniProt keyword
*Ubl conjugation pathway* plus free-text matches, so it admits proteins that merely touch the system
(KRAS, HRAS, NRAS, prenyltransferase subunits, PPIA, PIN1). Step 5.4 prints the watch-listed ones. Any
label "E3" on a UPS-derived table means "UPS-annotated protein" until the definition is tightened
(`dataset_numbers.md` §0c).

**34e. Statistical reading of the 2026-11-11 build (superseded by §35c for the 2026-11-18 build)** (clustered, BH within family): hydrophobicity
UPS vs target and H-bond asymmetry (all three pairs) are significant; interface area is significant
for the two hook comparisons and null for glue vs PROTAC; exclusion burden is null. These differ from
§25b (v1.1), where only hydrophobicity and two H-bond pairs survived, because the sets were redefined
(§32) — do not carry a v1.1 verdict into a v1.2 sentence.

**34f. Precision.** A worklist is bound to the build it was drawn from; `external_validation` §9 checks
the worklist's strata against the current build and says when they differ.

**34g. Rule B2 (stray shared atoms).** B1 demands that every shared atom lie on the connection between the
patches. A second protein that also grazes one or two atoms of the first protein's own patch (a contact
that exists only because the proteins are brought together) failed that test and fell to the secondary
vote, which could leave the entry `inconclusive` or even vote it `glue_like`. B2 tolerates up to
`MAX_STRAY_SHARED` shared atoms (3; 2 in the first measurement; ≤ `STRAY_SHARED_MAX_FRAC = 35%` of the smaller patch), wherever they lie
on the molecule. An earlier draft also required each to be on the connection or within 2 bonds of a patch
(descriptor `shared_placed`); it was removed at the maintainer's request (on the 2026-11-16 data it had excluded 17 entries that the final rule calls `bivalent_like`). It is
declared, not fitted; it needs the bond graph; `MAX_STRAY_SHARED = 0` switches it off. It changes calls only
for entries whose geometry was previously undecided, but geometry outranks the secondary vote, so entries
decided by the vote can change too: the Step 5.5b report lists the entries each rule decided.

**34j. G3 narrowed, rule B3 (cores).** `end_separation` is the shortest bond path between *any* atom of one
side's own patch and *any* atom of the other's, so one pair of atoms at a junction decided G3 however large
and well separated the rest of the patches were. A side's **core** is its own atoms at least
`SEPARATED_MIN_BONDS` (4) bonds from the other side's own patch (`n_core_a/b`; atoms in another component of
the molecule count as far). G3 now needs a side with fewer than `MIN_CORE_ATOMS` (6) core atoms; B3 calls
`bivalent_like` when both sides have at least that many, the patches are ≤ 3 bonds apart, and no more than
`MAX_STRAY_SHARED` (3) atoms / `STRAY_SHARED_MAX_FRAC` (35%) are shared. `MIN_CORE_ATOMS` is declared, not
fitted, and deliberately larger than `MIN_END_ATOMS` (3): the patches already touch, so the question is
whether the rest is a real moiety. `None` restores the v1.2.0 G3 and disables B3. A known risk is a
macrocyclic natural glue with contiguous patches (rapamycin, FK506, cyclosporin) being pulled out of G3:
inspect the "G3 → B3" count of the Step 5.5b report and the entries behind it before quoting a figure.

**34k. Bond graphs are heavy-atom graphs.** Hydrogens are stripped by `strip_hydrogens()` when a CCD graph is
built and each time a cached graph is read (the v1.2 caches held hydrogens: `heavy_atoms` was the total atom
count). `heavy_atoms` is the denominator of the engaged fractions of the secondary criteria; the geometry rules
do not use it. A graph read from the cache by any other code must go through `fetch_ccd_graphs` or
`strip_hydrogens`.

**34l. `two_site_contact`: a measurement beside the call.** A bivalent *glue* (a pocket-bound end, a linker, and
a stretch between the two proteins; 9sv3/A1JQT is the example) and a PROTAC overlap in everything the contacts
show, so the call stays three-valued and B3 still calls such molecules `bivalent_like`. What is recorded instead
is, per bound molecule and per protein side, the *far group* (the side's own-patch atoms at least
`ANCHOR_FAR_BONDS` = 4 bonds from the partner's patch; shared atoms are at distance 0, so never far), the *near group*
(the rest of its patch) and the *gap* (shortest bond path between the two), as `anchor_side`,
`anchor_far_atoms`, `anchor_near_atoms`, `anchor_gap` in `moa_per_bm` (side chosen: one meeting the thresholds, else the
larger far group). `two_site_contact` is True at far >= `MIN_ANCHOR_ATOMS` (10), near >= `MIN_ANCHOR_NEAR_ATOMS` (2) and
gap >= `MIN_ANCHOR_GAP` (6); the entry columns `moa_two_site_contact` (nullable boolean, `<NA>` without a bond graph)
and `moa_two_site_bm_id` take any bound molecule of the entry, not only the one the call rests on. The thresholds were
declared from the B3 survey (far group and gap distributions of 91 in-scope B3 bound molecules, 52 compounds), not fitted to
labels. **What it is not:** a glue/PROTAC classifier. On the 13 compounds that pass it, the maintainer's chemical
labels were 5 bivalent glues (gaps 12.5-15), 5 PROTACs (gaps 6-12), 1 in between (gap 7) and 1 lipopolysaccharide
(JSG); the gap ranges nearly touch (12 vs 12.5), so no threshold is hard-coded between the two. Those 11 labels are a
sanity set for the flag, not training data. Distinguishing the two chemically needs the induced protein-protein
interface (do the proteins contact each other next to the ligand), which the contacts alone cannot show.
`MIN_ANCHOR_ATOMS = None` switches the flag off and keeps the descriptors. Not yet run on a full build.

**34h. `external_validation.ipynb` layout.** §3 gold standards, §4 recall, §5 miss analysis, §6 keyword
baseline, §7 mechanism call against curated labels, §8 summary and conclusions, §9 precision.

**34i. `keyword_search_comparison.ipynb` memory and retrieval cache.** The structural baseline is 157,327
entries. Retrieve it with `fl=pdb_id` and reduce each page as it arrives; never hold full Solr documents.
Two further rules, after the first fix did not stop the WSL abort:
(1) *Load the pipeline pickles one at a time and keep only the columns used* (`pdb_id`; for `df_final_all`
also `title`, `citation_title`, `deposition_year`). The pickles carry large per-entry columns the notebook never reads,
and nine of them held at once was the largest object in the session. A pickle cannot be read in part, so the peak is the
largest single file (`df_final_all`), not the sum.
(2) *The retrieval is cached like every other PDB retrieval.* `scripts/keyword_search.py` stores each page under the
file `keyword_search_pdbe_<release>.pkl` (`ReleaseCache`; `PDB_RELEASE_DATE`, `FORCE_REFETCH` in the notebook's
first cell). The cache is written every 10 pages, so an aborted run resumes at the first missing page. A page key carries
a fingerprint of the filter list, the requested fields and the page size, so a changed `BASE_FQ` is a miss. Before a
query is resumed its `numFound` is asked again (`rows=0`); if it differs from the one the stored pages were taken under,
the stored pages of that query are dropped, because Solr `start` offsets no longer line up. A page with no documents is
an error and is never stored. `keyword_search_pdbe_hits.pkl` stays as the export read by `external_validation` (layout
unchanged), with `.meta.json` recording the release; `external_validation` warns when that release differs from Step 1's.

---

## 35. The 2026-11-18 re-run (per-molecule Step 6.1) — what code and prose have to know

All seven notebooks were re-run on the build of 2026-11-18 (PDB release 2026-11-11, 10,793 validated entries,
106,191 bound molecules). The numbers are in `dataset_numbers.md`; this section records what code and prose
have to know.

**35a. A count names its unit.** Rows, entries and bound molecules differ in every subset. `df_small_glues` has
2,733 rows = 2,733 entries and 9,170 molecules (symmetric complexes carry many copies of one ligand). The glue
modality is the union of the small and large rows: 3,586 rows over 3,409 entries. 414 entries are in more than one
subset. In the UPS reference set 407 rows = 401 entries, because six entries hold a glue molecule and a bivalent or
covalent molecule; modality assignment in the entry-level analyses (PISA, interface area, H-bond asymmetry) gives
each entry one label, glue first (215 + 104 + 82 = 401). Count entries with `pdb_id.nunique()`, and use
`modality_sets.overlap_report` for the overlaps.

**35b. `size_excluded_in_large_band` is a guard, not a category.** The molecule-level reason for no subset is one of
`ligand_frequency` (89,083), `below_min_residues_entry_has_passing_molecule` (1,137), `below_min_residues` (539),
`weight_outside_bands` (16). `size_excluded_in_large_band` (a 600–1,700 Da molecule whose size label would route a
glue-like molecule away) was 0; a non-zero value means the weight bands and `MOA_SIZE_EXCLUSION_DA` disagree
(gotcha 27).

**35c. Statistical reading of the 2026-11-18 build** (clustered, BH within family; `dataset_numbers.md` §7):
hydrophobicity UPS vs target (r −0.359) and the glue-vs-PROTAC and hook-vs-PROTAC H-bond asymmetries (r 0.642,
0.710) are significant; glue vs hook H-bond asymmetry and glue vs hook interface area are null (p_adj 0.058,
0.086); interface area is significant only for PROTAC vs hook (r −0.502, p_adj 0.0071); glue vs PROTAC area and
all exclusion-burden comparisons are null. The glue-vs-hook results moved between the 2026-11-15 and 2026-11-18
builds, so they sit near the 0.05 line and carry no argument. §34e is the 2026-11-15 reading.

**35d. The UPS annotation, quantified.** `dataset_analysis` §5 counts the entries whose only UPS-annotated protein is
a known non-E3: glue 65/215 (30.2%), hook 60/84 (71.4%), PROTAC 36/108 (33.3%). Non-E3 proteins that carry the
annotation: RASK_HUMAN (88 entries), PIN1 (24), R1AB_SARS2 (11), OGT1 (11), PGTB2_RAT (8), RASN (5), RASH (5),
PGTB2_HUMAN (2). The decision (curated E3 list, or relabel as ubiquitin-pathway-annotated) is open and must come
before any statistic is frozen. See §34d.

**35e. The mechanism call against curated labels (rules B1–B3, narrowed G3).** Entry-level calls: 10,097
`glue_like`, 562 `bivalent_like`, 134 `ambiguous`. B3 decided 278 entries (251 of them G3 under the v1.2.0 rule).
Against 293 curated structures (74 in the 600–1,700 Da zone) agreement is 77.1% over 34 independent systems
(72.9% per entry); curated PROTACs 22/24 entries correct, curated glues 29/46. The 19 disagreements are mostly B3
calls on curated glues (the 8tb* series, 9bhq, 9bi1, 9bi2) and one B1 (8voj). Quote both rates and the unit;
`external_validation` §7 is a check, not a tuning target (§34g, §34j). Open: macrocyclic natural glues (rapamycin,
FK506, cyclosporin) leaving G3, and the two-site flag over all rules (`moa_two_site_contact`: 652 entries, 6.0%).

**35f. Same-compound labels (`dataset_analysis` §2b).** 305 of 877 assessable CCDs (34.8%) carry more than one
label; 245 (27.9%) carry both `glue_like` and `bivalent_like`. The count is dominated by promiscuous, non-designed
compounds (NAG 1,260 structures, lipids, cofactors) and is not a statement about designed chemistry. The cell
now also prints the reading restricted to the designed scope (`moa_analysis.restrict_to_ccds(bm, scope)`;
`ccd_moa_label_conflicts_decided_designed_scope.csv`); it has not been run on a real build.

**35g. Notebook text guards (`tests/test_notebook_text_run6.py`).** Repeated TOC lines and sentences came from
non-idempotent patch scripts; a hard-coded count ("six targets") and a hard-coded reason ("frequency 27 > 60") were
true on the build they were written for and false on the next. Any number or reason in a notebook's prose or print
must be computed from the data in the same cell. Figure 5 of `small_molecule_compound_analysis` is drawn from the
designed scope (`df_compound_summary.loc[…isin(ccds_scope)]`), as is every other statistic in that notebook.

**35h. SNAPSHOT.** `pipeline_git_commit` is the last commit, not the code that ran; `pipeline_git_dirty`
(`git status --porcelain --untracked-files=no`) is non-empty when the working tree differs. New keys:
`subset_unit` (`bound_molecule`), `rescue_in_passing_entries`, `moa_max_stray_shared`, `moa_min_core_atoms`. Commit
before the release run, then re-run the snapshot cell.

**35i. Hook subset.** The hook set fell from 1,532 entries (2026-11-15) to 972 because the covalent bound molecule
itself must pass the frequency (≤ 60) and weight (150–1,700 Da) gates; before, an entry qualified when any of its
molecules did. This is an inference; verify with `bound_molecule_moa` (`covalent`, `reason_none`).

**35j. Ubiquitination peptide-target removal** is by `uniprot_id`, so it removes every row of a peptide-side target
protein, including a non-peptide row of the same protein (e.g. a KRAS row). Seven target rows were removed on this build.

**35k. Keyword comparison baseline.** The structural baseline from the live index holds 75,017 entries
(158,014 entities); Step 1 holds 74,856. The difference is index drift between the two retrievals, and every
validated entry is in the baseline (0 pre-filter false negatives). Quote the baseline size with the keyword recall.

**35l. Precision.** The v1.2 worklist (drawn 2026-11-16, strata 10,392 / 275 / 88 / 38) is unadjudicated and has
drifted against this build (glue 209, hook 84, PROTAC 108). Move it aside and re-draw (same seed) before
adjudicating (§34f).

---

## 36. v1.2.1 — the covalent rule, the snapshot's funnel counts, the figure style, the scope rule

**36a. A covalent protein–ligand bond is any interaction type in `bm_subsets.COVALENT_ITYPES`**, not the
literal string `"covalent"`. `is_covalent_itype()` applies the set after lower-casing a label and mapping
spaces and hyphens to underscores. Step 5.5's scan and Step 6.1's `covalent_bm_set()` both call it, so the two
cannot drift; `notebook_helpers.covalent_bm_ids()` imports the same function. Read the set, do not re-spell
the label in your own code.

On release 2026-11-18 the set is `{"covalent"}` and every covalent bond in the build (15,430 bound molecules
in 3,885 entries) is carried by that one type. **"covalent clash" is deliberately not in the set**: PDBe entry
pages show the phrase for some ligands (A1AUO in 9c5v), but the API returns `clash` / `vdw_clash` and no
covalent term for them, and a covalent clash is a steric clash between covalently bonded atoms — a geometry
problem in the deposited model, not a bond. The Step 5.5 scan prints every interaction type containing "coval"
that the set does not admit, together with the entries carrying it, so a genuinely new spelling in a later
release appears in the build instead of passing silently. `SNAPSHOT.json` records the set in use as
`covalent_itypes`.

**36b. `SNAPSHOT.json` records where each funnel count came from.** `n_step1_candidates` and
`n_after_metadata_filter` count objects (`pdb_data`, `df_pdbs_filtered__sharedligand_mw_ppi`) that the Step 3
and Step 4 cells release with `del` long before the snapshot cell runs, so a `len()` guarded by
`in globals()` can only write null. The Step 1 cache cell and the Step 2/2b count cell now record them as
`N_STEP1_CANDIDATES` and `N_AFTER_METADATA_FILTER`, and the snapshot cell resolves each count from the first
source that has it — the recorded int, the live object, `step1_pdb_ids.json` (Step 1 only), or the previous
`SNAPSHOT.json` of the same PDB release — writing the source into `funnel_count_sources`. A count taken from
an earlier stamp is listed in `funnel_counts_carried_over` and warned about: **a count listed there was not
measured in that run**, and Figure 1A repeats the warning. The stamp also warns when `pipeline_git_dirty` is
true.

**36c. `plot_style.apply_style()` themes seaborn first, then applies the ProxiPDB rcParams.** Until v1.2.1 the
order was reversed and `sns.set_theme(..., rc=mpl.rcParams)` was handed the live rcParams object, which
seaborn rewrites before applying `rc`: the seaborn paper context won, so figures were set in 9.6 / 8.8 pt
instead of 8 / 7 pt, the top and right spines came back, and seaborn's "deep" palette replaced the Okabe–Ito
cycle. Any figure drawn with the older file is in seaborn's theme, not this project's; redraw rather than mix
the two in one document.

**36d. The PISA direct/weak split is a p-value cut, not an area-based classification.** See
`PIPELINE_NOTES.md` §4 for the measurement. The wording matters because the earlier description inverted
which threshold does the work.

**36e. The designed-chemistry scope rule has four terms, and detergents and phospholipids are out of scope.**
On the 2026-11-18 build the designed-scope compounds that carry both mode-of-action labels were led by two
maltoside detergents (UMQ, LMN) and three phospholipids (EPH, T7X, 9PE) — none of them designed chemistry.
Three defects let them in, all in `scripts/designed_chemistry.py`:

- `acyl_lipid` counted connected groups of ten or more sp3 carbons. A cis double bond cuts an oleoyl tail into
  7 + 8 and an arachidonoyl tail into short pieces, so no unsaturated phospholipid scored two; and two tails joined
  at a branch carbon (the neopentyl core of LMNG) formed one group. Tails are now measured from their free methyl
  end along acyclic carbons bonded only to carbons, double bonds included (`ACYL_MIN_TAIL` = 10); two methyls
  within three bonds are one branched end. An internal chain with no free end (an alkylene between two groups)
  counts once when it has ten carbons, as every chain did in v1.2.0; one such chain never reaches two, so a
  PROTAC with one alkyl linker stays in scope.
- Nothing recognised a glycerolipid with one long tail. New family **`glycerolipid`**: an acyclic glycerol with
  an acyl or alkyl tail of eight or more carbons on one oxygen. This excludes lysophospholipids and monoolein too,
  which v1.2.0 kept on purpose ("a lysophospholipid has one chain"); that was a limit of the two-tail test, not a
  decision about scope, and the test that asserted it now asserts the opposite.
- Nothing recognised a single-tailed detergent: a maltoside head is two sugars (below `glycan`) and a dodecyl tail
  is one (below `acyl_lipid`). New family **`detergent`**: a surfactant head (alkyl glycoside or thioglycoside,
  short polyethoxylate, amine oxide, quaternary ammonium, sulfate, sulfonate or phosphate ester, N-acyl glucamide)
  carrying a *pure* hydrocarbon tail of seven or more carbons (`DETERGENT_MIN_TAIL`; heptyl thioglucoside is the
  shortest in use), plus the tert-octylphenyl ether of Triton X. Pure means no aromatic carbon and no second
  heteroatom — the property that keeps PROTAC linkers out. A carboxylate is not a head: fatty acids stay with term 1.
- Steroidal detergents have no hydrocarbon tail, and excluding steroids as such would take steroid-based ligands
  with them, so they are a **fourth term, a list by CCD code**: `NAMED_DETERGENTS` = CPS (CHAPS), CHD (cholic acid),
  DXC (deoxycholic acid), I7Y (a glyco-diosgenin fragment), each checked against the wwPDB CCD. The list needs
  neither RDKit nor a SMILES, so it applies in the two-term fallback as well; `apply_scope_rule(...,
  named_detergents=None)` switches it off. The verdict table gains `excluded_by_list`; the exclusion reason is
  `list:detergent`; the rule JSON gains `list_term_applied`, `named_detergents`, `n_excluded_by_list` and
  `n_excluded_by_list_only`. **Add a code to the list only after checking that no structural family catches it.**

Validated in `tests/test_designed_chemistry.py` (96 → 137 cases) on 23 detergents and lipids that must be excluded —
17 by their CCD descriptors, formula-checked: UMQ, LMN, EPH, T7X, BOG, BNG, HTG, SOG, DMU, LMT, CM5, MA4, LDA,
SDS, C8E, TRT; 9PE from its name — and on compounds that must stay: decylubiquinone (one tail, no head), palmitate,
PROTACs with C10-alkyl and PEG linkers, glycerol-3-phosphate, octyl gallate, butyl glucoside, choline, and every
degrader, glue and macrocycle of the existing panel (no verdict there changed). Known boundary: an alkylphosphocholine
drug such as miltefosine is excluded as a detergent, which it chemically is.

**Audit of the 2026-11-25 build.** Every compound the v1.2.1 rule excludes and v1.2.0 kept was read by its
wwPDB CCD name (`scope_audit_2026-11-25.csv`, 78 compounds): 50 glycero- and phospholipids, 21 detergents, three
n-alkanes, an archaeal isoprenoid lipid, a lipid A analogue, cholesteryl sulfate and one α-galactosylceramide
analogue (DB3, a CD1d glycolipid ligand — a lipid by structure, synthetic by origin; the one judgment call). The
audit changed the rule twice: an internal alkylene (no free end) counts once again, as in v1.2.0, because a draft
that ignored it let an acetogenin (88I) and a second galactosylceramide analogue (7DW) back into scope; and a
molecule holding a nucleoside is not tested for glycoside heads, because YDD (a 1-O-tetradecyl ADP-ribose, a
nucleotide analogue) was taken for a detergent. With both, the v1.2.1 scope is a strict narrowing of v1.2.0: nothing
that v1.2.0 excluded is let back in, and the build's tables give 2,281 compounds in scope.

**Only the designed-chemistry scope changes.** The modality subsets do not read it, so no entry moves between
subsets. Re-run Step 5.6d (local, no network) and then the notebooks that read the verdict —
`small_molecule_compound_analysis`, `dataset_analysis` and the open-checks cell of `external_validation` — and
re-read every designed-scope figure: the in-scope count, the family counts, the compound-level statistics and the
same-compound label figure.

---

## 37. Step 4 accounts for every request, because silence there shrinks the build

**The problem.** Step 4 is the decisive filter: an entry survives only if the binding-sites
endpoint reports one bound molecule contacting two or more protein entities. In the frame, an entry
the service never answered and an entry with no bridging ligand are **the same thing** — both carry
`ligand_at_interface = False`. Through v1.2.1 the step counted only connection errors and exhausted
retries (`RetryError`, `ConnectionError`, `Timeout`). Two other outcomes were silent:

* a response with a status other than 200, which `continue`d without a tally;
* an HTTP 200 whose payload held no `data` key for that entry, which `continue`d too.

Both were then **cacheable**, because `cacheable=lambda pdb_id, record: pdb_id not in
step4_failed_ids` only knew about the exceptions. An entry dropped for want of an answer was written
to `step4_binding_sites_<release>.pkl` as an entry without a bridging ligand, and a re-run reused
that verdict. The 2026-11-25 build lost 1,064 validated entries this way or for a reason
indistinguishable from it (`dataset_numbers.md` §0z).

**What the step records now.** Three tallies, written under a lock because the fetch runs in
threads:

| Name | Meaning | Cacheable? |
|---|---|---|
| `step4_failed_ids` | the request was not answered: non-200 status, bad JSON, exhausted retries, connection error or timeout | **No** |
| `step4_empty_ids` | answered 200, but no binding-site data for that entity | Yes, and counted |
| `step4_status_counts` | the HTTP status (or exception name) of every entity request | — |

The runner cell prints the status histogram, a warning per non-empty tally, and the **Step 4 pass
rate** with the instruction to compare it against the previous build: the candidate set moves by a
handful of entries per weekly release, so a pass rate that shifts by more than a point or two is a
change at the service, not PDB growth, and the two warnings say which kind.

**`scripts/step4_recheck.py`** settles the question for a named list of entries without a rebuild.
It re-queries the endpoint per protein entity and reports, per entry, the status of each request,
how many entities answered empty, the bound molecules returned, and whether any one of them bridges
two entities. Its verdicts separate the two causes: *bridging molecule present* means the entry was
lost to an unanswered or empty request and the build is short by it; *answered with data, no
bridging molecule* means PDBe's annotation changed and the build is right. Run it on the entries a
new build lost against the previous one (the difference of the two `df_final_all` `pdb_id` columns).

**The step refuses to build on a shortfall.** Reporting was not enough: the 2026-11-25 run printed
its 404s and still completed through all seven notebooks. Step 4 now computes
`STEP4_UNANSWERED_FRAC` and **raises** when it exceeds `STEP4_MAX_UNANSWERED_FRAC` (0.2% of the
candidate entries), with the request histogram, the retry cost and the three next steps in the
message. `STEP4_ACCEPT_UNANSWERED = True` builds anyway and is recorded. The threshold is set well
above a handful of genuinely absent entries and far below a service failure: the 2026-11-25 run sits
at 8.8%.

**The stamp carries the verdict, so no build can look clean in its own provenance.**
`SNAPSHOT.json` gains `step4_entries_from_cache`, `step4_entries_retrieved`, `step4_requests`,
`step4_unanswered_entries`, `step4_empty_payload_entries`, `step4_status_counts`,
`step4_retrieval_complete` and, when a shortfall was accepted, `step4_accepted_incomplete`.

What each field can say depends on where the records came from. An entry with an unanswered
request is never written to the Step 4 cache, so a record served from the cache was answered with
HTTP 200 by the run that wrote it. `step4_unanswered_entries` and `step4_retrieval_complete` are
therefore valid for a build served partly or wholly from cache: a fully cached Step 4 is complete by
construction. A cached record does not keep its request outcome, so `step4_empty_payload_entries`
and `step4_status_counts` cover only the entries retrieved in that run, and are `null` when Step 4
made no request. `step4_retrieval_complete` is `null`, never inherited, only when Step 4 did not run
in that kernel.

**`external_validation`'s `unexplained` class is the cheapest canary.** It holds curated structures
that pass every offline check and are still missing from the build, which is the signature of an
unanswered request rather than of a threshold. Classified the same way
(`REQUIRE_MUTUAL_PPI_IN_BUILD = False`), it went from 19 to 69 between the two builds, and recall from 0.743
to 0.640. The class is not empty on a complete build: 19 structures pass every check the diagnostic makes on
2026-11-18 (before the diagnostic fix of 2026-11-28, which resolves at least 7 of them; `dataset_numbers.md` §13a).
Read the change in the class, not its size, before anything else when a build's total moves.

**A lost-entry investigation therefore goes:** delete that release's `step4_binding_sites` cache
(it holds the suspect verdicts) → re-run Step 4 and read the new warnings → if entries are still
missing, run `step4_recheck.py` on a sample → quote the build only once the verdicts are explained.
Do **not** delete the compound cache or the PISA cache for this; they are keyed on their own inputs
(§33a, `PIPELINE_NOTES.md` §6).

---

## 38. The registry-linked subset: entries bridged by registered pharmacological chemistry

**What it is.** `dataset_analysis` §4b selects entries from the ligand side: an entry counts when at
least one of its bridging compounds (`valid_shared_ligands`) is in the designed-chemistry scope of
Step 5.6d **and** carries a `cross_links` entry, in `compound_summary`, to a resource of the tier.
Two tiers, from strict to broad: **drug** (DrugBank, ClinicalTrials, DrugCentral) and **registry**
(the drug tier plus SureChEMBL, Probes And Drugs and ChEMBL). Logic and tests:
`scripts/registry_links.py`, `tests/test_registry_links.py` (32 cases). It complements the UPS reference set, which selects from
the protein side, and is descriptive: it is not a reference set for the clustered statistics.

**It is a pipeline label, not a subset.** Step 5.6d writes `registry_tier` per compound into
`compound_designed_chemistry` and per entry into `df_final_all` (with `registry_ccds`): the strictest
tier reached, `"drug"`, else `"registry"`, else none. The value `"registry"` therefore means "registry
but not drug"; an entry is in the registry tier when the value is either. `SNAPSHOT.json` records
`registry_tier_entries` and `registry_tier_compounds` (each tier inclusive) and
`registry_tier_definition`, only when Step 5.6d ran in that kernel. The modality subsets do not carry
the label; join on `pdb_id`. `dataset_analysis` §4b reads the build's columns and reports, without
overriding them, any entries whose tier the current `registry_links.py` would assign differently.
A label rather than a subset because it says nothing about mechanism, and because its inputs are
external databases that move between builds.

**Why the scope condition is required.** Measured on the 2026-11-18 compound tables (2,936 bridging
CCDs, 2,282 in scope under the rule that ran on 2026-11-25), 1,885 compounds carry at least one of the
six links and **412 of them are outside the designed scope**: NAG, BMA, MAN, ADP, ATP, FAD, GDP, NAD,
GTP, citrate, MES, HEPES, PEG oligomers, cholesterol. They are the most frequent compounds in the
PDB, so on the link alone they would dominate any entry count.

**What still gets through.** Inside the scope the drug tier admits endogenous compounds (serotonin,
L-DOPA, progesterone, ergosterol), nucleotide analogues and reagents (the DTT isomer DTU, dithiane diol
DTD, EDTA, the PMSF adduct PMS), and drugs that bind at the interface of an obligate heteromer
(nocodazole and combretastatin A4 on tubulin, etravirine at HIV RT p66/p51). A registry link records
registration, not intent, and a bridging position does not by itself mean induced proximity. The
reagents also point at a gap in the Step 5.6d scope rule itself, which they pass because their PDB
frequency is at or below 60.

**What the drug tier misses.** The IMiD glues are deposited as single enantiomers (EF2, Y70, LVY)
with stereo-specific InChIKeys; the approved drugs are racemates, and none of the three CCDs has a
DrugBank, ClinicalTrials or DrugCentral link. They, and recent designed glues such as A1ACI (8vl9)
and T6X (8bum), reach only the registry tier, through SureChEMBL, Probes And Drugs or ChEMBL. **The registry
tier is therefore the one to quote for induced-proximity chemistry**, despite being the broader.

**Why ChEMBL is in the registry tier.** ChEMBL curates bioactivity from the medicinal-chemistry
literature. On the 2026-11-18 tables it adds **212 in-scope compounds** (peptides apart) that no other
tier resource links, taking the registry tier from 1,260 to **1,472 of 2,260** compounds, and they read
as designed chemistry (piperazine amides, diarylpyrimidine NNRTI analogues, the fusicoccin analogues
SIT and FC7), not as reagents. It would add only 9 compounds from outside the scope. It also softens
the recent-era drop (table below), though not for the newest compounds.

**Why PubChem is not a tier.** 2,040 of 2,282 in-scope compounds (89%) carry a PubChem link, and the
rate is 72–96% in every deposition era: it does not select. 598 in-scope compounds (peptides apart) have a PubChem link
and no link to the five tier resources or to ChEMBL.

**Coverage depends on age, which matters most for a growth curve.** Share of in-scope compounds
(peptides apart) linked, by the leading digit of the PDB ID of their first entry (a coarse proxy for
deposition era; `first_observed` holds a PDB ID, not a date):

| First entry | Compounds | Registry tier | without ChEMBL | Drug tier | ChEMBL | PubChem |
|---|---|---|---|---|---|---|
| 1xxx | 252 | 82.1% | 77.8% | 56.3% | 49.2% | 88.9% |
| 3xxx | 211 | 64.5% | 55.9% | 19.0% | 52.1% | 85.8% |
| 5xxx | 248 | 66.9% | 61.7% | 8.1% | 44.0% | 95.2% |
| 7xxx | 354 | 71.5% | 49.4% | 4.0% | 41.0% | 95.2% |
| 9xxx | 260 | 41.9% | 38.5% | 4.2% | 19.6% | 72.3% |

A registry-tier growth curve therefore understates recent growth, and a drug-tier curve would look
flat for reasons that have nothing to do with the field. §4b plots the linked share of designed-scope
entries per year beside the counts, so the lag is visible rather than mistaken for a trend.

**SureChEMBL alone still carries part of the registry tier.** 279 of its 1,472 in-scope compounds
(peptides apart) qualify through SureChEMBL and nothing else (492 of 1,260 before ChEMBL was added). SureChEMBL is extracted automatically from patent text, so
for those compounds the evidence is "named in a patent".

**The links are a snapshot** of UniChem-mediated cross-references at the time Step 5.6 retrieved
them, and move between builds with no change in the PDB; a number from §4b belongs to its build.

**Where the subset is useful beyond growth.** (1) Designed induced proximity outside the
ubiquitin pathway, which the UPS set excludes by construction: rapamycin and FK506 analogues on
FKBP12, fusicoccin on 14-3-3, auxin on TIR1. (2) The intersection with the UPS set, as a smaller
core of degrader chemistry with external registration. (3) Quality control of the scope rule in
both directions: reagents inside the scope with registry links (above), and approved drugs that the
rule excludes. On the 2026-11-18 tables the frequency term excludes methotrexate (90 entries),
paromomycin (107) and caffeine (96), the class term excluded testosterone and estradiol (corrected
by §39) and still excludes carbenoxolone, and the substructure term excludes digitoxin, retinoic
acid and retinol, all with DrugCentral links. Whether those exclusions are right is a decision the subset makes visible,
not one it makes.

**On the build (2026-11-27 run, after §39–§40).** The drug tier holds 833 entries and 362 compounds, the
registry tier 2,364 entries and 1,484 compounds, of 10,838 entries and 2,296 in-scope compounds; 33 drug-tier
and 249 registry-tier entries are in the UPS reference set (`dataset_numbers.md` §5a). The figures measured above
on the tables before the refinements (1,472 of 2,260 compounds in the registry tier) are the reasoning for the
tier definitions, not the build's numbers.

---

## 39. Steroid hormones are not lipids (Step 5.6b)

**The problem.** Step 5.6b labels a compound `lipid` by the BioDolphin rule: ClassyFire superclass
"Lipids and lipid-like molecules". ClassyFire files **every** steroid under that superclass
(testosterone: class "Steroids and steroid derivatives", subclass "Androstane steroids"), so
testosterone and estradiol were labelled lipid, and Step 5.6d's class term then took them out of the
designed-chemistry scope. They are steroid hormones and drug components, and the treatment was also
arbitrary: progesterone (STR), aldosterone (AS4) and DHEA sulfate (ZWY) were in scope only because
ClassyFire had no classification for them, so the class term never saw them.

**The rule.** `designed_chemistry.is_steroid_hormone(cf_class, cf_subclass)` is true when the class
is "Steroids and steroid derivatives" and the subclass names one of the three steroid-hormone
skeletons: **androstane** (C19: androgens), **estrane** (C18: estrogens, 19-nor progestogens) and
**pregnane** (C21: progestogens, corticosteroids, neurosteroids). Such a compound gets
`is_lipid = False`, `is_steroid_hormone = True` and `ligand_class = "other (classified)"`. A new label
value was avoided on purpose: `dataset_analysis` ranks the five existing values, and no downstream
code needs to change. Tests: 18 cases in `tests/test_designed_chemistry.py`.

**What stays lipid, and why.** Sterols (cholestane, ergostane, stigmastane: cholesterol, ergosterol,
cholesteryl hemisuccinate), bile acids and steroidal glycosides. Membrane sterols and detergent-like
bile acids are what the class term is for; the steroidal detergents are on `NAMED_DETERGENTS` anyway,
and digitonin is caught by the glycan family. Digitoxin (a cardiac glycoside drug) stays excluded by
the glycan family, which is a separate decision.

**What moves.** On the 2026-11-18 tables only nine bridging steroids carried the lipid label at all
(the other 28 steroid-nucleus compounds have no ClassyFire classification). Of the nine, the five
with hormone skeletons are excluded by the class term alone (no substructure family fires, all at or
below the frequency threshold, none on the named list): estradiol (EST), testosterone (TES),
5β-androstanedione (ANO), allopregnanolone (Y4B) and pregnenolone sulfate (A8W). Whether each moves
depends on the subclass ClassyFire gives it, which is verified for testosterone only. ClassyFire also
has generic steroid subclasses (sulfated steroids, oxosteroids), so pregnenolone sulfate in particular
may stay lipid. **Step 5.6b now prints both lists** — the steroids taken out of the lipid class and
the steroids that keep it, each with its subclass — so the next run settles it, and a hormone filed
under a generic subclass is visible as a candidate for `STEROID_HORMONE_SKELETONS`.

**Re-run cost.** None at ClassyFire: Step 5.6b rebuilds its table from the cached payloads. Re-run
Step 5.6b and Step 5.6d; the in-scope count rises by the number of hormones the first list shows (at
most five on the 2026-11-18 tables, so 2,281 → at most 2,286).

**Outcome (2026-11-27 run).** Step 5.6b moved four steroid hormones out of the lipid class: ANO
(5β-androstane-3,17-dione), EST (estradiol), TES (testosterone) and Y4B (allopregnanolone); all four entered the
scope. Pregnenolone sulfate (A8W) kept the lipid class, as predicted, because ClassyFire files it under
"Sulfated steroids". It is the one endogenous hormone still excluded by class; adding that subclass to
`STEROID_HORMONE_SKELETONS` would also take in sulfated sterols, which the substructure term would have to
catch: it does for cholesteryl sulfate (C3S, by the `detergent` family), and it would not for A8W, which
matches no family. Left as it is pending a decision.

---

## 40. Three refinements that keep real drugs in scope (decided and implemented 2026-11-27)

**The aim:** no designed or approved drug lost to the scope rule, and no background chemistry let in
by fixing it. Each refinement below was measured against the whole build before it went in, on the
2026-11-18 compound tables (2,936 bridging CCDs). Together with §39 they are the only places where
the rule makes an exception; each is recorded in the verdict tables, so any compound's status can be
traced to the term that decided it.

**Net effect on the 2026-11-18 tables:** the frequency exemption and the glycoside rule move exactly
four compounds into scope (methotrexate, caffeine, paromomycin, digitoxin: 2,281 → 2,285) and change
nothing else. The lipid carve-outs (§39 and c below) act in Step 5.6b on ClassyFire's subclass,
which only the next run reads; they are expected to add the steroid hormones (up to five) and
carbenoxolone, cotylenin A (CW1) and cotylenol, and Step 5.6b prints exactly what they moved.

**Outcome (2026-11-27 run): 2,281 → 2,296.** Step 5.6b took 11 ring-bearing terpenoids out of the lipid
class; seven entered the scope (9B0, A1JAX, CBO carbenoxolone, CW1 cotylenin A, CX7 cotylenol, ELJ, SJT
spliceostatin A) and four stay out by their substructure: A1AGD (`acyl_lipid`), ET4 (`polyene`), MQ7
menaquinone-7 (`prenyl`, `acyl_lipid`) and ZEX (`polyene`). So the carve-out let no isoprenoid chain back in.
With the four hormones of §39 and the four compounds of a and b: 2,281 + 7 + 4 + 4 = 2,296. Step 5.6d reports
CFF, MTX and PAR as exempted and AJP, F9R and IZL as glycosides kept by the glycan family; AJP stays out by the
named-detergent list and IZL by `acyl_lipid` and `glycerolipid`.

**a. Frequency threshold (60).** Methotrexate (MTX) sits at a `frequency_in_pdb` of 90, caffeine (CFF)
at 96 and paromomycin (PAR) at 107; each is excluded by the frequency term alone. 103 compounds are
excluded by frequency alone, and raising the threshold would readmit 12 of them at 80, 20 at 100, 42
at 150, 62 at 200 and 70 at 300. Between 60 and 300 they are almost all nucleotides and their
analogues (TMP, UTP, CTP, GSP, APC, AP5, cAMP, ADP-ribose), Good's buffers (MOPS, bicine, Tris,
bis-tris propane, CAPS-type CXS), PEG oligomers (PE4–PE8, 1PG, 2PE), amino acids (Tyr, His, Phe, Trp,
dimethylarginine), metal ions (Pb, W, Gd, Pt) and small anions (tartrate, pyrophosphate). **No
chemical family catches these classes, so the frequency term is still the only one excluding them**;
the families became better at lipids and detergents, not at these. A DrugCentral link cannot rescue
the drugs either: it also links tyrosine, phenylalanine, adenosine, AMP, ATP, UTP, citrate,
tartrate, phosphoserine and phytate. Two clean options: a reviewed list of named exceptions (the
mirror image of `NAMED_DETERGENTS`), or new families for nucleotides, amino acids, buffers and
inorganic ions, followed by a higher threshold and a new audit.

*Decision:* the threshold stays at 60, and the three approved drugs are exempt from the frequency term
only, through `designed_chemistry.FREQUENCY_EXEMPT_DRUGS` (each with its description and frequency).
Terms 1, 3 and 4 still apply to them. The verdict table marks them `frequency_exempted`, and the rule
JSON carries the list. A code is added only after the same reading: every compound the frequency
term alone excludes, by name, and only approved drugs.

**b. Glycan family (≥ 3 joined sugar rings).** It fires on 10 compounds and is the only exclusion for
5: lipid A–Kdo (WJR, WJW), evernimicin and an analogue (6O1, 6UQ; oligosaccharide antibiotics), and
digitoxin (F9R). Not counting an oligosaccharide whose non-sugar part (the aglycone) is a ring-bearing
fragment of at least 15 heavy atoms would release **digitoxin only**: the lipid A aglycone has 27
heavy atoms and no ring, and evernimicin's aromatic ester 14. Digitonin and the glycolipid IZL would
also be spared by the glycan family but stay excluded by other terms. Evernimicin is a separate call:
its oligosaccharide is the pharmacophore.

*Decision:* implemented with the threshold at **20** heavy atoms (`GLYCOSIDE_MIN_AGLYCONE`), not 15,
so that it sits with a margin between the tags on synthetic glycan substrates (4-nitrophenyl 9,
4-methylumbelliferyl 13 heavy atoms) and the smallest drug aglycone in the build (digitoxigenin, 26).
The aglycone is the largest fragment left once the sugar rings, their exocyclic O and N and their
hydroxymethyl carbons are removed. The verdict table marks a kept glycoside `glycoside_spared`.
**Digitonin** (AJP) is a detergent that only the glycan family caught structurally, so it is added to
`NAMED_DETERGENTS`, as that list's own policy requires once no family catches a detergent; it stays
excluded on three counts (class, frequency, list). **Evernimicin** stays excluded: an orthosomycin that
was never approved, with an aromatic aglycone below the threshold; it is the case to revisit if
oligosaccharide antibiotics become a focus.

**c. Lipid class (ClassyFire).** 23 compounds are excluded by the class term alone. Five are the
steroid hormones of §39. Nine are lipids or lipid metabolites and should stay excluded (linolenic
acid, a ceramide, a galactosylceramide analogue, dimethylallyl diphosphate, hexyl galactoside, a
decanoyl phosphopantetheine and three acyl-CoA analogues). The other nine read as designed,
drug-like or natural-product chemistry rather than lipids: carbenoxolone, **cotylenin A (CW1) and
cotylenol (CX7), 14-3-3 molecular glues**, spliceostatin A, an osmium–cymene complex, an oxime
glucoside and a C40 polyketide, plus two steroids outside the hormone skeletons (a spirostan, A1JAX,
and an oxysterol, A1EQ3) whose status is less clear. Cotylenin A is out of scope as CW1 and in scope as CW7, because ClassyFire classified one
CCD and not the other. ClassyFire files cyclic terpenoids as "Prenol lipids" (carbenoxolone's
glycyrrhetinic-acid scaffold: Triterpenoids), so a carve-out for ring-bearing prenol lipids, in the
same form as §39, would cover carbenoxolone and the fusicoccane glues; it would not cover
spliceostatin A or the polyketide, which need their ClassyFire class read first. A purely structural
alternative ("a ring-bearing compound is not a lipid unless a lipid family fires") would also release
the acyl-CoA analogues, because their adenine is a ring, so it is not clean.

*Decision:* implemented as `designed_chemistry.is_cyclic_terpenoid(cf_class, cf_subclass, ring)`:
ClassyFire class "Prenol lipids", a subclass containing "terpen" other than tetra- or polyterpenoids
(so mono-, sesqui-, di-, sester- and triterpenoids, terpene glycosides and terpene lactones), and at
least one ring (`has_ring`, RDKit). Step 5.6b labels such a compound "other (classified)" and flags
`is_cyclic_terpenoid`. Acyclic isoprenoids, carotenoids, polyprenols, retinoids and quinone lipids
keep the lipid label, and carotenoids and long prenyl chains are caught by the polyene and prenyl
families anyway. Without RDKit no terpenoid is carved out. Step 5.6b also prints every ring-bearing
compound that keeps the lipid label, with its ClassyFire class and subclass; spliceostatin A, the C40
polyketide, the osmium complex and the oxime glucoside will appear there if ClassyFire files them as
fatty acyls or other lipid classes, and each is then a decision with the name in front of you. None
of them has a DrugCentral (approved-drug) link.

---

## 41. Ligand weights the search index lacks (Step 2; implemented 2026-11-28)

**The defect.** Step 2 keeps a ligand entity only if it weighs more than 150 Da, and reads the weight from the
entry's `compound_id` / `compound_weight` lists in the Step 1 documents. A ligand absent from those lists counted
as 0 Da and was dropped, however heavy. The lists are never misaligned (on release 2026-11-18, 0 of 75,017
entries have lists of unequal length), but they are incomplete: **96 codes** that `interacting_ligands` names
against two protein entities are absent from them, in **1,699 entries**.

**What that cost.** Mostly cofactor chemistry that the designed scope excludes anyway (SF4 in 821 entries, the
chlorophylls BCL, CL0, CHL, the clusters CLF, F3S, OEY, the hemes HAS, HEB, factor F430, cobalamin). But also
designed and drug chemistry: the fusicoccin-A derivative 5SO (5exa, a curated 14-3-3 glue), the molecular
tweezers 9SZ (5m36, 5m37) and A1JXR, vinorelbine (GDF) and four vinblastine analogues (A1EPQ–A1EPT), DZ-2384
(71E), jerantinine B (EX5), strychnine (SY9), d-tubocurarine (TC9), mycobactin S, and several synthetic ligands.
Found through the external-validation miss diagnosis (`dataset_numbers.md` §13a).

**The fix** (`scripts/ligand_weights.py`, `tests/test_ligand_weights.py`). Before Step 2 runs, every shared
ligand with no index weight is looked up once in the PDBe compound record (`/pdb/compound/summary/{ccd}`, field
`weight`) through the per-release compound cache that Step 5.6 uses, and the weight is stored on the entry as
`compound_weight_fallback`. Step 2 reads `ligand_weight_lookup(doc)`: the index weight wins whenever it exists,
and the index lists are left exactly as retrieved. Step 4 then decides, as for every other ligand, whether a
bound molecule of it really contacts two proteins (5m36 and 5m37 will still fail there). `STEP2_WEIGHT_FALLBACK
= False` restores the index-only behaviour.

**Not filled, deliberately.**
* **BIRD codes (`PRD_*`)**: 33 of the 96, in 109 entry occurrences, including carfilzomib (PRD_001243, 20 entries), the
  PHQ-Leu-Leu-Leu proteasome inhibitors, teicoplanin and vancomycin. Step 4 matches the binding-sites record by
  CCD code: for carfilzomib in 4r67 it reports `3BV`, never `PRD_001243`, so a PRD weight would let Step 2 pass a
  ligand that Step 4 cannot find. Recovering them needs a PRD → component-CCD mapping in Step 2, a separate change.
  Carfilzomib is already in the build where the index names it as 3BV (28 structures in §3 of
  `dataset_numbers.md`).
* **Unknown-ligand placeholders** (`UNL`, `UNX`, `UNK`), which have no meaningful weight.

**Cost and record.** 62 summary requests per release (96 codes less 33 BIRD and UNL), once, then cached. Step 2 prints the codes filled
(with entry counts and weights), the codes the compound record could not resolve, and the BIRD codes left out;
`SNAPSHOT.json` records `step2_weight_fallback` (codes and entries missing, filled, unresolved, BIRD codes not
filled).

**Expected effect.** Up to 1,699 entries reach Step 4 that could not before; the validated count will rise, mostly
by metalloprotein and photosynthetic complexes whose bridging cofactor the designed scope then excludes. The
designed subsets and the UPS reference set should move little. Apply before completing the 2026-11-25 build, so
that the numbers are renumbered once.

---

## 42. Entries with no binding-site record at PDBe (Step 4; implemented 2026-11-30)

**What was seen.** After the weight fallback of §41, Step 4 on release 2026-11-18 stopped: 53 of 13,716 candidate
entries (0.4%) had unanswered requests, above the 0.2% limit of §37. A re-check (`scripts/step4_recheck.py`) showed
the same pattern for every one of them: **every protein entity answered 404, while the molecules endpoint answered
200 for the entry.** They are recent cryo-EM assemblies with 2 to 38 protein entities (8jw0, 8z9d, 9jj8, 9uen, the
8zo* series and others), mostly admitted by §41 through their chlorophylls and iron–sulfur clusters, and one older
entry, 3ksq. PDBe holds no binding-site record for them; it is not an outage, which on 2026-11-25 looked different
(1,181 entries, about 2.6 404s each, with the entry pages failing too).

**The rule** (`scripts/step4_outcomes.py`, `tests/test_step4_outcomes.py`). An entry is `no_site_data` only when
every protein-entity request answered 404 **and** the molecules endpoint answers 200 for the entry (asked only in
that case). Such an entry is answered: it does not count against `STEP4_MAX_UNANSWERED_FRAC`, and it cannot be in the
build, since Step 4 has no binding site to read. Everything else that is not 200 stays `failed`: exceptions, bad
JSON, server errors, and a 404 for only *some* entities, which is what the 2026-11-25 outage looked like.

**Two safeguards.** `no_site_data` entries are **not cached**, so they are asked again on every run (about ten
requests each) and an outage can never be stored as "no data". And their share has its own limit,
`STEP4_MAX_NO_SITE_DATA_FRAC = 0.01`: a binding-sites outage that kept the molecules endpoint up would otherwise pass
the first test. On 2026-11-18 the share is 0.4%; the 2026-11-25 outage would have been 8.8%.

**Record.** Step 4 prints the count with examples; `SNAPSHOT.json` gains `step4_no_site_data_entries`. These
entries are a fact about PDBe's annotation at that release, so a later release may hold binding sites for them.

---

## 43. Induced proximity outside the designed scope, and the figure renumbering (2026-12-01)

**Why.** The designed-chemistry scope (§36e, §39–§40) answers which bridging compounds a medicinal chemist would
recognise, and the analyses set the rest aside. That rest is not one thing. It holds the cell's own molecules —
cofactors, lipids, glycans, haems and chlorophylls, carotenoids and quinones, metal clusters — which hold proteins
together in nature, and the additives of structure determination, which hold them together only in the experiment.
The manuscript describes the first group as a layer of induced proximity (*Induced proximity beyond the ubiquitin
pathway*, Figure 7), so the two have to be told apart by a declared rule.

**The rule** (`scripts/proximity_layers.py`, `tests/test_proximity_layers.py`, 18 tests). It reads the Step 5.6d
verdict table and never changes a verdict. Per compound, first match:

| Layer | Condition |
|---|---|
| `designed` | `is_designed_chemistry` |
| `additive` | `excluded_by_list`, or a `substructure_terms` family in {detergent, polyether} |
| `endogenous` | `ligand_class` in {cofactor, lipid, saccharide}, or a family in {tetrapyrrole, metal_cluster, polyene, prenyl, acyl_lipid, glycerolipid, glycan} |
| `recurrent` | everything else out of scope: excluded for PDB frequency alone, with no class or family |

An endogenous compound gets one family, first match: metal cluster, tetrapyrrole, isoprenoid (polyene, prenyl),
lipid (acyl_lipid, glycerolipid, class lipid), glycan (glycan, class saccharide), cofactor (class cofactor). The
order resolves compounds several rules catch: chlorophyll is a tetrapyrrole before a prenyl lipid.

**What the rule cannot do, measured on the 2026-11-25 verdict table (2,936 compounds).** `recurrent` holds 103
compounds, and they are mixed: nucleotides that ClassyFire left unclassified (ADP, ATP, GDP, GTP, AMP, UDP),
cholesterol, palmitate and myristate, amino acids and modified residues (SEP, ARG, TRP), and buffers and short
polyethylene-glycol fragments (MES, HEPES, citrate, tartrate, PG4, PGE, 1PE, P6G) that the polyether family, which
needs twelve oxygens, does not catch. So the endogenous counts are a lower bound, and `recurrent` is reported with
its members and never interpreted. A declared CCD list could move the nucleotides and the PEG fragments; it was not
added, because it would need curating per release. The layer is defined by chemistry, not by origin: the synthetic
α-galactosylceramide analogues (JTM, JU4, DB3) fall in `endogenous/lipid`, and natural products that the scope
terms do not catch (rapamycin, fusicoccin, indole-3-acetic acid) are `designed`.

**The asymmetry comparison.** `moa_per_bm` (Step 5.5b) carries, per bound molecule, the hydrogen bonds to the two
proteins that contact most ligand atoms and the unsigned index `hbond_asymmetry` = |h_a − h_b| / (h_a + h_b)
(undefined without hydrogen bonds). It is not the signed, P1-anchored index of `binding_site_analysis` §6.3, which
needs the P1/P2 roles and is computed for the reference set only; an endogenous molecule has no anchor. The unit is
the compound (median over its molecules); `cluster_stats.compare_groups` with `cluster_col="ccd_code"` makes the one
test (designed against endogenous), and its per-molecule result is printed as the inflated contrast. Per-family
medians are descriptive.

**Where.** `dataset_analysis.ipynb` §2 (*Induced proximity by endogenous molecules*, after the chemical-class
cross-tab) writes `proximity_layer_compounds.csv`, `proximity_layer_entries.csv`, `endogenous_by_family.csv` and
`asymmetry_by_compound.csv`; the Figure 7 cell (after Figure 3) draws `fig7_beyond_ups` from those frames and from the
registry tiers of §4b (§38), so §4b must have run.

**Figure renumbering.** The new Figure 7 moves residue numbering to Figure 8 (`fig8_numbering`), ubiquitination-site
accessibility to Figure 9 (`fig9_ubi_accessibility`) and external validation to Figure 10
(`fig10_external_validation`). Figure S1 (redundancy) is now Figure 4E, drawn in a sub-figure of its own so that its
long row labels do not widen panels A–D; the supplementary figures become S1 interface chemistry
(`figS1_interface_chemistry`), S2 drug-likeness (`figS2_druglikeness`), S3 conservation (`figS3_conservation`) and
S4 precision. Figure files written under the old names stay in `outputs/figures/` until deleted.

**Statistics wording.** The cluster permutation test (`cluster_stats.cluster_permutation_test`) is a robustness check:
the notebook still prints it, the Methods name it in one sentence, and no table carries it. Table 3's last column
gives r and p per structure for every row.

**Measured on the build of 2026-12-02** (PDB release 2026-12-02; `dataset_numbers.md` §4a). Endogenous molecules of
533 compounds bridge proteins in 5,387 of 11,121 entries (48.4%), designed-scope compounds in 3,514 (31.6%),
additives in 772 and the recurrent remainder (100 compounds) in 3,734. In 1,588 entries an endogenous molecule
bridges more than two proteins. On the unsigned asymmetry, designed and endogenous compounds do not differ (2,278 vs
523 compounds, medians 0.667 vs 0.691, r = −0.034, p = 0.21); per molecule the same data give r = 0.130,
p = 2.2 × 10⁻¹⁰⁴. (Values after the named-lipid list of §45, re-run of 2026-12-03, 14:23 UTC.)

## 44. The peptide-partner label in `df_final_all`, and what adjudication showed about the broad set (2026-12-02)

**The label.** `has_peptide_partner` and `peptide_partner_entities` (§32b) were added only at the start of Step 6.1, so
the subsets carried them and `df_final_all` did not; a user filtering the whole table, and the endogenous-layer cell of
`dataset_analysis` (§43), had to recompute them. Step 5.6d now writes them into `df_final_all` beside
`peptide_ligand`, `macrocycle_ligand` and `registry_tier`, with the same function (`partner_scope.annotate_peptide_partners`,
from `protein_entity_to_weight_valid_int_only`; no API call), and Step 6.1 still recomputes them so that a subset run
on its own carries them. 614 of 11,121 entries are labelled on the build of 2026-12-02. The `dataset_analysis` cell
reads the column when present and computes it otherwise. The label is kept, not filtered: these entries include the
14-3-3 and auxin complexes, among the clearest natural glues, and the interface statistics already report them
separately.

**Peripheral lipids and catalytic transfer.** Hand adjudication of the precision sample (§13c of `dataset_numbers.md`)
found two kinds of broad-set entry that are ligand-bridged but not induced proximity: lipids at the periphery of
membrane complexes (6jy4 CDL, 8zgt Y01, 8zet A86, 6vpv BCR, 9qqs A1JAX, 7jrg 3PE, 8oyi HXG) and substrates or
cofactors in transit at a catalytic interface (4hpu ANP, 9exv FMN, 8g0l CMC). A diagnostic cell in
`dataset_analysis` §2b prints the Step 5.5b contact descriptors of these molecules against their layers. The share of
the molecule touched by the weaker side does not separate them from designed chemistry (median 0.07 in both layers);
the share touched by either protein does separate the layers (designed median 0.58, endogenous 0.23) but places the
flagged lipids inside the lipid distribution (median 0.18), not at its edge. The transfer cases are touched by the
second protein at one ligand atom through one residue. **No filter was added:** a cut on either descriptor would remove
the lipid family wholesale or real glues whose recruited protein touches a small part of the molecule, and whether a
molecule causes the association or rides in it is a functional question a structure does not settle. They are reported
as a limit of the structural definition; adjudication scores them as false positives under the induced-proximity
reading, with the reasons `cofactor_ride_along` (peripheral lipids) and `catalytic_cosubstrate` (transfer) of the
vocabulary of 2026-12-03 (§29c, §29h). Two of the flagged lipids were in the designed scope (A1JAX, spared by the
cyclic-terpenoid refinement of §39, and HXG); they are now excluded by name (§45).

## 45. A second named list in the scope rule: lipids identified by adjudication (2026-12-03)

**What.** Term 4 of the designed-chemistry scope rule (§36e, `scripts/designed_chemistry.py`) excluded by code only the
five steroidal detergents of `NAMED_DETERGENTS`. A second list, `NAMED_LIPIDS`, now excludes two lipids that hand
adjudication of the precision sample found at the periphery of membrane complexes and that were in the designed
scope (§44):

| Code | Identity (checked against the CCD, 2026-12-03) | Why no other term catches it |
|---|---|---|
| A1JAX | a steroidal lipid binding at the periphery of a membrane complex (9qqs; in the UPS glue set through the MEGF8–MOSMO structures) | ClassyFire files it as a triterpenoid, so the ring-bearing-terpenoid refinement of Step 5.6b (§40) keeps it out of the lipid class |
| HXG | 1,2-dihexanoyl-sn-glycero-3-phosphocholine, a short-chain phosphatidylcholine (8oyi) | its two hexanoyl tails are shorter than the 8 carbons the glycerolipid family requires (`GLYCEROLIPID_MIN_TAIL`) |

**Why a list and not a rule.** A structural test that caught A1JAX would also catch the ring-bearing terpenoids the
refinement of §40 keeps in scope on purpose (carbenoxolone, cotylenin A, cotylenol, the fusicoccin derivative 5SO).
Lowering the glycerolipid threshold to six carbons would reach compounds nobody has reviewed. A list of two reviewed
codes changes exactly the two verdicts that adjudication showed to be wrong, which is the same reasoning that put the
steroidal detergents on a list.

**How it is recorded.** The verdict table `compound_designed_chemistry` gains `excluded_by_named_lipid` (Step 5.6d
writes the column), `exclusion_reason` reads `list:lipid`, the rule string ends with "not a named lipid [Step 5.6d,
CCD list]", and the rule record carries `named_lipids` and `n_excluded_by_named_lipid`. `named_lipids=None` restores
the earlier verdicts. `scripts/proximity_layers.py` counts a compound on this list as an **endogenous lipid**, not
as an additive (the detergent list stays an additive), so A1JAX and HXG move from the designed to the endogenous layer.

**What it changes.** Two compounds leave the designed scope: 2,321 → 2,319 on the build of 2026-12-02, measured on
the re-run of 2026-12-03 (14:23 UTC). Every number that depends on the scope (§5–§6 and §4a of `dataset_numbers.md`,
the compound-level paragraphs, Figures 6 and 7, the per-modality compound tables) was read again from that run:
designed-scope entries 3,529 → 3,514, endogenous layer 531 → 533 compounds and 5,381 → 5,387 entries, UPS glue
compounds in scope 142 → 141. The modality subsets, the statistics and the
precision audit do not depend on the scope and do not change. Add a code to the list only after checking it by hand
against its CCD entry and its structures. Tests: `tests/test_named_lipids.py` (7).


## 46. The browse layer: a read-only view of a deposited build (2026-12-07)

**What.** `scripts/export_browser.py` turns a build's `outputs/` into `proxipdb_browse.db` (SQLite) plus one Parquet
file per table, for a static Datasette Lite browser on GitHub Pages (repository `melschneider/proxipdb-browser`).
It reads; it computes nothing that is not already in the build, and it changes no number. Run it on the **deposited**
build, not on a working tree:

```bash
uv run python -m scripts.export_browser --src <unpacked Zenodo deposit>/outputs --out browser_export
PROXIPDB_BUILD_DIR=<unpacked Zenodo deposit>/outputs uv run pytest tests/test_export_browser.py -q
```

| Table | Rows (v1.3.0) | Source | Unit |
|---|---|---|---|
| `entries` | 11,121 | `df_final_all`, `df_final_with_pisa`, the subset files, `bound_molecule_moa` | one PDB entry |
| `bound_molecules` | 114,054 | `bound_molecule_moa`, as deposited | one bridging bound molecule |
| `compounds` | 3,000 | `compound_summary`, `compound_designed_chemistry`, `compound_ligand_class` | one bridging CCD |
| `systems` | 3,443 | `cluster_stats.e3_target_pair_key` over `entries` | one cluster key |
| `subset_rows` | 5,711 | the ten subset files | one subset row (subset, entry) |
| `build` | 1 | `SNAPSHOT.json`, the DOIs, the SHA-256 of every input | the build |

**Decisions.**

- **Flat columns only.** Residues, PISA and conservation dicts, `compound_interactions` and
  `compound_similar_compounds` stay in the deposit. Lists become `"; "`-joined strings (`uniprot_accessions`,
  `bridging_ccds`); `export_browser.check_tables` refuses a nested cell.
- **Subset flags come from the deposited subset files**, one boolean per subset and per UPS-filtered subset;
  `in_glue` = small ∪ large, and `in_ups_reference` = glue ∪ PROTAC ∪ hook (UPS-filtered; peptide excluded, as in
  `modality_sets.load_modality_frames`). Because `entries` has one row per entry, a count over it is a count of
  distinct `pdb_id`; the subset row and molecule counts come from `bound_molecules`.
- **`subset_rows` is the deposited subset files, flat.** A subset row holds only its own molecules, with the call
  re-derived from them, which can differ from the entry-level call of `entries`; it is copied from the files, not
  reconstructed. The UPS filter keeps or drops whole rows (a protein contacting the row's molecule carries the
  annotation), so on v1.3.0 every UPS-filtered row holds the same molecules and call as the broad row of its entry
  (checked for all four subsets). `moa_rule` is read from `bound_molecules` for the row's deciding molecule. The six
  subset queries, which head the query list, read this table.
- **`system_pair` is computed on `df_final_all`.** On v1.3.0 it equals the key computed on the pruned subset rows for
  every UPS entry (0 mismatches), giving the same 115 systems. `systems` covers the whole database; the reference
  set is `n_ups_reference > 0`. `has_ups_target_split` marks keys that are a (UPS, target) pair rather than the
  two-most-contacting fallback.
- **Layer flags** (`layer_designed` = the designed-scope flag, `layer_endogenous`, `layer_additive`,
  `layer_recurrent`) come from `proximity_layers.layer_table` on the verdict table, so they equal §43 and
  `dataset_numbers.md` §4a. `endogenous_families` lists the families of an entry's endogenous bridging molecules
  (`"lipid; glycan"`), so the family links of the endogenous query can filter `entries`; per family it gives the
  same entry count as that query.
- **`n_protein_entities`** counts interacting protein entities, the definition of the "2 → 7,707; ≥ 3 → 3,414"
  line of `dataset_numbers.md` §2. Distinct accessions give 6,368 / 3,240 (1,513 entries with one accession).
- **Size.** 42.2 MB (41.1 MB before `subset_rows` and `endogenous_families`), of which 13.4 MB is `bound_molecules.moa_evidence`, kept in full by decision of
  2026-12-07. The fallback, if the browser loads too slowly, is to null the evidence of molecules that are in no
  subset and do not decide their entry's call (~28 MB). `MAX_DB_MB = 45`.
- **Never published:** `site_sequence` (PhosphoSitePlus licence) and anything from `external_data/`. The export
  raises on a `site_sequence` column, a duplicate key, or an entry count that differs from `SNAPSHOT.json`.
- **Datasette is pinned to 0.65.6** (`?ref=0.65.6`). In 0.65 `browser/metadata.yml` carries both the descriptions
  and the canned queries; the 1.0 alphas move queries to `datasette.yaml` and ship about weekly. 0.65 truncates a
  canned query at 1,000 rows by default; the Pages copy of `webworker.js` sets `max_returned_rows` to 5,000 (the
  largest query, the glues, returns 3,476) and `sql_time_limit_ms` to 5,000 (Pyodide runs SQLite several times
  slower than CPython; the heaviest queries take 120-160 ms in CPython). In 0.65 these settings can only be passed
  where Datasette Lite constructs Datasette. Every subset query also links to the same rows as a table view.
  Three queries reproduce the manuscript's Table 1, Table 2 and the layer counts of Figure 7 from the tables, and two
  show the checks of the call: the 190 size-excluded entries not called `glue_like` (`moa_analysis.size_flag_validation`)
  and compounds whose bound molecules carry different calls (`ccd_label_conflicts`, counted on `bound_molecules`: 62 of
  457 in the designed scope, 256 of 908 overall, both decided labels).
  Links in `metadata.yml` are relative, because Datasette Lite serves the app under a per-tab prefix.
  `entries` and `bound_molecules` open sorted by `pdb_id` descending (`sort_desc`), which puts recent depositions
  first; PDB IDs are only roughly chronological. The system query accepts a pair in either order.
- **Foreign keys** (`bound_molecules.pdb_id` → `entries`, `bound_molecules.ccd_code` → `compounds`,
  `entries.system_pair` → `systems`) give Datasette's row links; FTS5 tables `entries_fts` and `compounds_fts` give
  search. `PRAGMA foreign_key_check` is empty on v1.3.0.

**Tests.** `tests/test_export_browser.py` (9): three on fixtures (subset and layer flags, the singleton system key,
the refusals, an object column of Python bools stored as 0/1 rather than as text), and four on the build (skipped
when absent): every Table 1 count of the manuscript, the entry-level calls and G1 count, the layers, the 8vl9 example,
every canned query against `dataset_numbers.md` and Tables 1 and 2 of the manuscript, the order of the query list, every filter link on a query page against the count it stands for, and the landing text against the exported build stamp. The last
test fails when a new build is exported with the landing text of the old one.
