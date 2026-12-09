# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Purpose

This project builds a curated structural database of **induced proximity ternary complexes** from the Protein Data Bank (PDB). It identifies cases where a small-molecule ligand mediates proximity between two distinct proteins — the mechanism underlying **PROTACs** and **molecular glues** (targeted protein degradation). The main output is `outputs/df_final_all.csv` / `.pkl`.

Internal database name: **ProxiPDB** (used in assumptions.md and inside notebooks).

**Current schema version: 1.2** (additive: new columns `pair_provenance`, `moa_*`, new subsets; nothing of v1.1 is renamed — see `assumptions.md` §32–33). Two renames landed in v1.1 and change how you read every frame:
`interaction_type` → `bridging_topology` on `df_final_all`, and every position-bearing column
carries an explicit numbering-frame suffix (`_entityseq` / `_uniprot` / `_author`). See
§Key Conventions and `assumptions.md` §25. There is no migration shim: a v1.0 build cannot be read
by this code, and a frame carrying `interaction_type` where `bridging_topology` is expected means
you have loaded a v1.0 output. Rebuild rather than translate.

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

RDKit is needed for the substructure term of the designed-chemistry scope rule (Step 5.6d). Without
it the rule falls back to its two original terms and records `substructure_term_applied: false` in
`compound_designed_chemistry_rule.json`, so such a build is identifiable rather than silently
different.

## Repository Structure

```
( repo root )
├── notebooks/
│   ├── ProxiPDB_pipeline.ipynb                            # Main pipeline (renamed in v1.1)
│   ├── dataset_analysis.ipynb                             # Dataset overview
│   ├── binding_site_analysis.ipynb                        # Binding site characterisation
│   ├── small_molecule_compound_analysis.ipynb             # Small molecule analysis
│   ├── ubiquitination_analysis.ipynb                      # Ubiquitination site analysis
│   ├── keyword_search_comparison.ipynb                    # Keyword recall benchmark
│   └── external_validation.ipynb                          # External gold-standard benchmark (new)
├── browser/
│   └── metadata.yml                                       # Datasette 0.65.6 landing text + canned queries
├── scripts/
│   ├── pdbe_conservation_data_retrieval.py                # Class: PDBConservationRetriever
│   ├── pdbe_pisa_data_retrieval.py                        # PISA data retrieval functions
│   ├── notebook_helpers.py                                # Pure-logic helpers from notebook cells
│   ├── uniprot_numbering.py                               # Entity-sequence ⇄ UniProt numbering
│   ├── cluster_stats.py                                   # Independent unit + all statistics (new)
│   ├── designed_chemistry.py                              # Three-term scope rule (new)
│   ├── gold_standard.py                                   # External benchmark loading/scoring (new)
│   ├── compound_cache.py                                  # Stable compound-endpoint fetch (new)
│   ├── ligand_weights.py                                  # Step 2 weights for ligands the index omits
│   ├── step4_outcomes.py                                  # Step 4: unanswered vs no binding-site record
│   ├── proximity_layers.py                                # Designed / endogenous / additive / recurrent bridges
│   ├── release_cache.py                                   # One release setting + per-step PDB caches (v1.2)
│   ├── uniprot_names.py                                   # Step 5.3 entry names, kept in outputs/uniprot_entry_names.pkl (v1.2)
│   ├── modality_sets.py                                   # Modality frames for the analysis notebooks (v1.2)
│   ├── moa_analysis.py                                    # Checks of the mechanism call (v1.2)
│   ├── precision_audit.py                                 # Hand-adjudicated precision (new)
│   ├── export_browser.py                                  # Browse layer: deposit → SQLite + Parquet (assumptions §46)
│   └── plot_style.py                                      # Shared publication figure style
├── tests/                                                 # Unit test suite (pytest) — 148 tests in v1.1, +262 in v1.2
│   ├── test_pisa_logic.py
│   ├── test_conservation.py
│   ├── test_plot_style.py
│   ├── test_notebook_helpers.py
│   ├── test_uniprot_numbering.py
│   ├── test_cluster_stats.py                              # 48 tests
│   ├── test_designed_chemistry.py                         # 96 tests
│   ├── test_peptide_columns.py                            # 16 tests
│   ├── test_bm_subsets.py                                 # 13 tests
│   ├── test_gold_standard.py                              # 55 tests
│   ├── test_compound_cache.py                             # 35 tests
│   ├── test_precision_audit.py                            # 56 tests
│   ├── test_pisa_sensitivity.py                           # 28 tests
│   ├── test_uniprot_frame_upstream.py                     # 32 tests
│   └── conftest.py
├── external_data/                                          # see README_external_data.md
│   ├── mUbiSiDa_data_2013_10_22.xlsx                      # Ubiquitination data (mUbiSiDa)
│   ├── PSP_Ubiquitination_site_dataset.tsv                # Ubiquitination data (PhosphoSitePlus)
│   ├── ubiquitination_sites.csv                           # Ubiquitination data (Kim et al. 2011)
│   ├── TPD_PDB.txt                                        # Gold standard: TPDdb
│   ├── PROTAC-DB_protac_2026-06-06.xlsx                   # Gold standard: PROTAC-DB 3.0, PROTACs
│   └── PROTAC-DB_mg_2026-09-09.xlsx                       # Gold standard: PROTAC-DB 3.0, glues
├── outputs/                                               # All pipeline outputs (gitignored)
│   ├── df_final_all.csv / .pkl                            # Master validated dataset
│   ├── df_small_glues.csv / .pkl                          # Small compounds 150–600 Da, every moa_call (broad)
│   ├── df_small_glues_ubipathway.csv / .pkl              # + UPS filter
│   ├── df_large_glues.csv / .pkl                          # 600–1700 Da, moa_call = glue_like (broad)
│   ├── df_large_glues_ubipathway.csv / .pkl              # + UPS filter
│   ├── df_bivalent.csv / .pkl                             # 600–1700 Da, moa_call = bivalent_like / ambiguous (broad)
│   ├── df_protac_ubipathway.csv / .pkl                    # PROTACs (bivalent + UPS filter)
│   ├── df_mhook.csv / .pkl                                # Molecular hooks subset (broad)
│   ├── df_mhook_ubipathway.csv / .pkl                     # Hooks + UPS filter
│   ├── df_peptide.csv / .pkl                              # Peptide bound molecules; these molecules are NOT in the glue/bivalent/hook subsets
│   ├── df_peptide_ubipathway.csv / .pkl                   # + UPS filter
│   ├── bound_molecule_moa.csv / .pkl                      # one row per bound molecule: CCD code, bm id, own call, flags, subsets
│   ├── compound_fragments.csv / .pkl                      # Fragment → SMILES/InChI/InChIKey
│   ├── compound_scaffolds.csv / .pkl                      # CCD → Murcko scaffold
│   ├── compound_summary.csv / .pkl                        # CCD → ~25 physchem + cross-links
│   ├── compound_interactions.csv / .pkl                   # Long-format interaction fingerprints
│   ├── compound_similar_compounds.csv / .pkl              # Stereoisomers / scaffold / similarity
│   ├── compound_ligand_class.csv / .pkl                   # CCD → chemical class
│   ├── classyfire_cache.pkl                               # ClassyFire answers by InChIKey (Step 5.6b)
│   ├── compound_designed_chemistry.csv / .pkl             # Per-CCD designed-chem verdict (5.6d)
│   ├── compound_designed_chemistry_rule.json              # The scope rule, as a string (5.6d)
│   ├── accessible_ubi_sites.csv                           # Per-target accessible ubi sites
│   ├── ubi_uniprot_dict.json                              # UPS accession → protein name
│   ├── ubi_uniprot_accessions.pkl                         # Set of UPS accessions
│   ├── df_final_with_pisa.csv / .pkl                      # df_final + PISA columns
│   ├── df_final_with_conservation.csv / .pkl              # df_final + conservation columns
│   ├── uniprot_numbering_cache.pkl                        # Construct→UniProt maps (Step 5.6c)
│   ├── <step>_<release>.pkl                               # Release-keyed PDB caches (pdb_data, step4_binding_sites, ligand_frequency,
│   │                                                      #   bm_interactions, pisa_interfaces, conservation, assembly_membership_cache,
│   │                                                      #   compound_annotation_cache, ccd_bond_graph_cache) — see Pipeline settings
│   ├── uniprot_numbering_audit.csv                        # Numbering validation panel (5.6c)
│   ├── binding_site_clustered_statistics.csv              # Every clustered comparison (new)
│   ├── external_validation_miss_summary.csv               # Outcome counts by class and stage
│   ├── external_validation_miss_analysis.csv                     # Per-miss diagnosis (new)
│   ├── exclusion_zone_validation_3d.csv                   # 3D Cα validation of EXCLUSION_BUFFER
│   ├── SNAPSHOT.json                                      # Build provenance + entry counts
│   └── figures/                                           # Publication figures (PDF + PNG)
├── environment.yml
├── uv.lock
├── pyproject.toml
├── LICENSE
├── CITATION.cff
├── CHANGELOG.md                                           # Version history
├── PIPELINE_NOTES.md                                      # Pipeline internals + known instabilities
├── assumptions.md                                         # THE technical reference
└── README.md                                              # Deliberately concise — user-facing only
```

**Documentation layout (v1.1).** Four documents, all in the repository root. `README.md` is kept to
what a user needs to run the thing and read the data correctly; everything historical or internal
lives in one of the other three. When you add a fact, put it where it belongs: a schema or design
decision in `assumptions.md`, a release change in `CHANGELOG.md`, a pipeline internal or a known
instability in `PIPELINE_NOTES.md`. **Do not grow the README.**

The manuscript, the dataset-numbers record, the deposit guide and the publication reassessment are
working documents and are deliberately **not** in the repository. Do not add links to them.

**Path convention:** Notebooks live in `notebooks/`. All file I/O uses relative paths `../outputs/` and `../external_data/`. Each notebook's import cell adds the repo root to `sys.path`:

```python
import sys
from pathlib import Path
sys.path.append(str(Path().resolve().parent))
```

so imports are `from scripts.pdbe_conservation_data_retrieval import ...`. The pipeline notebook's import cell also creates its output directory, `Path("../outputs").mkdir(parents=True, exist_ok=True)`, so a fresh clone does not fail on the first write. **Before writing new code against the pipeline or its outputs, see `assumptions.md` for the full column schema, ID/key-format conventions, API details, and known edge cases.**

## Pipeline Architecture

The pipeline runs as a 6-step process inside the main notebook:

| Step | Description | Output |
|------|-------------|--------|
| 1 | **PDB search & metadata retrieval:** PDBe Solr search for entries with ≥2 proteins + non-polymer ligands. | `pdb_data` (dict) |
| 2 | **Coarse complex filtering:** Remove entries with incomplete metadata, single-protein entries, waters/ions only; enforce shared-ligand MW ≥150 Da, an asymmetric protein floor (one partner >2000 Da, the other >300 Da; `scripts/partner_scope.py`), real UniProt accessions only. Mutual PPI is recorded in `pair_provenance`, not required; Step 2b requires a shared deposited assembly instead (unknown membership is kept and counted). **Reads PDBe-recomputed annotations — the single reason the build is not monotonic in PDB growth** (see §Build instability). | `df_pdbs_filtered__sharedligand_mw_ppi` |
| 3 | **Entity and ligand mapping:** Extract protein and ligand entity dictionaries, weights, chain assignments, and UniProt mappings. | Same df, 3 columns added/reformatted |
| 4 | **Binding-site validation** *(the decisive check)* — PDBe Graph API confirms the same ligand instance bridges 2+ distinct protein entities. **One** pass, at `min_residues=1` (the broadest threshold). Stricter residue-contact datasets are re-derived in Step 6.1 without further API calls. Introduces `bridging_topology` and `residues_involvement_entityseq`. | `df_final` |
| 5 | **Enrichment** — UniProt mapping, ligand MW/properties, prevalence, role labels, bound-molecule interaction profiles, compound annotation, PISA, and conservation. | `df_final` (columns added in-place); optional `df_final_with_pisa`, `df_final_with_conservation` |
| 6 | **Final filtering & subsets:** Small glues (150–600 Da, every `moa_call`), large glues (600–1700 Da, `glue_like`), PROTACs / bivalent molecules (600–1700 Da, `bivalent_like` or `ambiguous`), molecular hooks (150–1700 Da, covalent protein–ligand bond), plus UPS-pathway-filtered variants. | `df_small_glues`, `df_large_glues`, `df_protac` (saved as `df_bivalent`), `df_mhook` + `*_ubipathway` |

### Step 5 sub-step map

| Sub-step | What it does |
|----------|--------------|
| 5.1 | Ligand PDB frequency |
| 5.2 | P1/P2 role assignment, `bridging_topology` |
| 5.3 | UniProt name mapping (kept in `outputs/uniprot_entry_names.pkl`; only missing accessions are requested) |
| 5.4 | UPS pathway protein set (`ubi_uniprots` / `other_uniprots`) |
| 5.5 | Bound-molecule interaction retrieval (`bm_interaction_profile`, including `by_entity_ligand_atoms`) + covalent-bond assessment |
| 5.5b | Mechanism-of-action call (`moa_call` ∈ glue_like / bivalent_like / ambiguous, `moa_basis`, …) for **every** bridging compound, from the ligand atoms each protein touches; weight does not enter it. `size_excluded_bivalency` (compound < 600 Da) is a separate true/false column that should go with `glue_like`. Saves `df_final_all` (`scripts/moa_classifier.py`, `assumptions.md` §11h, §33e) |
| 5.6 | Small molecule compound annotation (6 lookup tables), via `scripts/compound_cache.py` |
| 5.6b | Ligand chemical class annotation (ClassyFire + PDBe cofactors + `compound_type`) |
| 5.6c | Residue-numbering bridge — construct→UniProt maps; the only place canonical sequences are fetched. **Also writes `residues_involvement_uniprot` onto `df_final`** so both frames ship (`assumptions.md` §25d) |
| 5.6d | Designed-chemistry scope per bridging CCD — `ligand_class` ∪ `frequency_in_pdb > 60` ∪ substructure families ∪ named detergents ∪ named lipids (A1JAX, HXG; `assumptions.md` §45), with three refinements that keep real drugs (`assumptions.md` §40), applied once so the compound and dataset notebooks cannot disagree; also labels `registry_tier` per compound and per entry, and writes the entry labels `peptide_ligand`, `macrocycle_ligand` and `has_peptide_partner` (a partner of 300–2,000 Da) into `df_final_all` |
| 5.7 | PDBe PISA protein–protein interface (optional, separate file) |
| 5.8 | Evolutionary conservation — protein–ligand and optional protein–protein layers |

**Critical — Step 5.5 is a hard dependency of Step 6.1.** Its cell defines `covalent_bm_ids()` and `row_has_covalent_bond()` at notebook scope, and Step 6.1 calls them directly. Running Step 6.1 in a fresh kernel without first executing Step 5.5 raises `NameError: row_has_covalent_bond is not defined`. The same functions are also importable from `scripts/notebook_helpers.py`.

## Statistics: the independent unit of observation

**Never report a comparison per deposited structure.** This database is redundant by construction:
402 UPS structures reduce to **115 independent (E3, target) systems**, 3.50 entries per system (build of 2026-12-02, PDB release 2026-12-02; 322 → 90 and 3.58 on the v1.1 build). A
per-entry test treats a congeneric CRBN series as 20 independent observations.

Use `scripts/cluster_stats.py`:

```python
from scripts import cluster_stats as cs

df = cs.attach_cluster_keys(df)            # adds system_pair, system_full
print(cs.format_nonredundant(cs.nonredundant_counts(df, cluster_col="system_pair",
                                                    group_col="modality")))

fam = cs.ComparisonFamily("binding_site §6.3 — H-bond asymmetry by modality")
fam.add("Molecular Glue", "PROTAC", frame, value_col="hbond_asymmetry",
        group_col="modality", cluster_col="system_pair")
res = fam.finalize()                        # applies Benjamini-Hochberg within the family
print(cs.format_results(res))
```

| Rule | Why |
|---|---|
| Quote rows, entries **and** clusters wherever an *n* appears | `n_entries` alone is the inflated number |
| `p_adj` from a declared `ComparisonFamily`, never a raw *p* | three pairwise modality tests is a family |
| `p_adj > 0.05` → report as null, however small the raw *p* | this is what reclassified §5.3 |
| Use `p_paired_shared` when clusters appear in both groups | a UPS-vs-target comparison is paired within a structure |
| Check with `cluster_permutation_test()` | permutes the label at cluster level, so a congeneric series is never split |

The per-entry result is returned alongside the clustered one, labelled **"inflated; do not quote"**.
It is there so the size of the inflation is visible, not for reporting.

What this changed on the 2026-10-14 (v1.1) build — historical; the 2026-11-11 (v1.2) verdicts follow:

| Comparison | Per entry | Clustered | Verdict |
|---|---|---|---|
| §5.3 interface area, glue vs PROTAC | r = 0.28, p = 8.3e-5 | r = 0.18, p_adj = 0.26; perm p = 0.17 | **null** |
| §6.3 H-bond asymmetry, glue vs PROTAC | r = 0.52, p = 4.8e-14 | r = 0.33, p_adj = 0.029; perm p = 0.0085 | **survives** |
| §6.3 H-bond asymmetry, hook vs PROTAC | r = 0.52, p = 3.4e-7 | r = 0.55, p_adj = 0.019 | **survives** |
| §3 hydrophobicity, UPS vs target | r = −0.56, p = 1.2e-40 | r = −0.43, p_adj = 1.8e-6; **paired p = 4.8e-4** | **survives** |
| §11 exclusion burden, hook vs glue | — | r = 0.52, p_adj = 0.13 | **descriptive only** |

On the v1.2.1 build (PDB release 2026-11-18, per-molecule subsets), clustered, BH within family. Every verdict
is unchanged from the v1.2.0 build and the effect sizes moved in the third decimal; `dataset_numbers.md` §7 is
the current record:

| Comparison | n (systems) | r | p_adj | Verdict |
|---|---|---|---|---|
| hydrophobicity, UPS vs target | 108 vs 93 | −0.362 | 1.01e-5 (paired p 1.31e-3) | **survives** |
| H-bond asymmetry, glue vs PROTAC | 63 vs 31 | 0.620 | 3.4e-6 | **survives** |
| H-bond asymmetry, hook vs PROTAC | 21 vs 31 | 0.713 | 2.4e-5 | **survives** |
| H-bond asymmetry, glue vs hook | 63 vs 21 | −0.287 | 0.0501 | null |
| interface area, glue vs PROTAC | 61 vs 31 | 0.196 | 0.126 | **null** |
| interface area, glue vs hook | 61 vs 21 | −0.277 | 0.090 | null |
| interface area, PROTAC vs hook | 31 vs 21 | −0.499 | 0.0076 | **significant** |
| exclusion burden, all three pairs | 10–38 | −0.03 to 0.33 | ≥ 0.26 | descriptive only |

Only hydrophobicity and the two PROTAC H-bond comparisons are stable across builds; the glue-vs-hook results moved
with the subset definition. The UPS set includes non-E3 proteins (KRAS, PIN1, OGT, prenyltransferase): 67 of 217 glue, 60 of 84 hook and
33 of 106 PROTAC UPS entries rest only on such a protein (build of 2026-12-02), so the hook and PROTAC rows carry that caveat. Do not carry a v1.1 verdict into a v1.2 sentence.

## Build instability (not a bug — disclose it)

*The figures in this section are the v1.1 episode and are kept as history. The 2026-11-18 (v1.2.1) build has 10,838 validated entries, mostly because the scope changed (`dataset_numbers.md` §0a); the mutual-PPI requirement behind this instability no longer gates Step 2.*

The 2026-10-14 build has **8,234** validated entries; the 2026-10-07 build had **9,265**. The
dataset shrank 11% as the PDB grew. This was traced:

- Step 1 **grew** (30,120 → 30,160 unique candidate entries)
- the loss is at Step 2 (11,751 → 10,467)
- the Step 1 `FILTERS` and the Step 2 `filter_by_sharedligand_mw_ppi_loi` cell are
  **byte-identical** between the two builds

PDBe recomputes the mutual-PPI and interaction annotations Step 2 reads. So:

1. **Quote a build, not "the PDB".** `outputs/SNAPSHOT.json` is the only place a build's numbers
   should come from.
2. A smaller result on a later release is not a regression.
3. A **separate** problem looked like the same thing and was not. `compound/summary` coverage went
   2,425/2,425 → 1,691/2,425 with no code change, and this was recorded as PDBe instability — in
   five documents. It was our own fetcher: no retry adapter, a 15 s timeout over 9,700 requests, and
   `None` returned identically for a timeout and a 404. `scripts/compound_cache.py` fixes it, and
   coverage on the current build is back to **2,936/2,936 (100%)** for `summary` (interactions 99.6% of
   answered, substructures 94.3%, similarity 72.9%; v1.2.1 build). Quote `frac_covered_of_answered` when comparing builds.
   See `assumptions.md` §27b.

   The lesson is the one worth keeping: an external dependency is the most comfortable explanation
   available, and comfort is not evidence. The first instability was real and external; the second
   looked identical and was ours.

4. **The 2026-11-25 build is incomplete — do not quote its numbers.** It lost 1,064 validated
   entries (10,838 → 9,774) because PDBe answered **3,073 of its Step 4 requests with 404**,
   leaving 1,181 candidate entries unanswered; the PDBe entry pages were failing at the same time.
   Step 4 could not distinguish an unanswered request from an entry without a bridging ligand and
   cached either as the latter. It now tallies every request outcome, **raises** above a 0.2%
   shortfall, and records `step4_retrieval_complete` in the stamp (`assumptions.md` §37);
   `scripts/step4_recheck.py` resolves it per entry. The reference build stays **2026-11-18**
   (`dataset_numbers.md` §0z).

   Three lessons, in the order they were learned:
   - **Establish whether the question was answered before explaining the answer.** A build whose
     total moved is not quotable until its request outcomes are.
   - **A warning nobody is present to read is not a safeguard.** The instrumented run reported its
     404s and still produced seven notebooks of analysis. Where correctness depends on it, stop.
   - **A result that survives a broken build has not validated the build.** All seven clustered
     comparisons held on the 9,774-entry build; its counts, composition and recall were still wrong.

## Validation: what the numbers actually are

*Recall on the build of 2026-12-02 is 362/483 = 0.749 (`dataset_numbers.md` §13a). The precision worklist in `outputs/` was drawn on the build of 2026-12-02 and all 100 rows are adjudicated under the vocabulary of 2026-12-03: structural 83.2%, induced-proximity 24.0%, designed 2.9% overall (population-weighted); broad set 82.6% / 21.7% / 0%; glue 100% / 82.6% / 78.3%; PROTAC 100% / 100% / 100%; hook 91.3% / 65.2% / 65.2% (§13c). The table below is the earlier sample, drawn from a v1.1 build; it describes that build only.*

Two results constrain what may be claimed, and both are easy to state wrongly.

**Precision is scope-dependent, and both readings must be reported.** A hand-adjudicated stratified
sample of 100 hits (61 TP / 25 FP / 14 unsure) gives:

| Stratum | Structural | Induced-proximity |
|---|---|---|
| broad_only (pop. 7,912) | 91.7% | 8.3% |
| glue (pop. 159) | 95.2% | 95.2% |
| protac (pop. 117) | 100% | 100% |
| hook (pop. 46) | 93.8% | 87.5% |
| **Weighted** | **91.9%** | **11.8%** |

*Structural* asks whether the bridge is real; *induced-proximity* asks whether it is designed rather
than a promiscuous cofactor riding along. The whole gap is the cofactor background in the broad set
— **21 of the 25 false positives are `cofactor_ride_along`**, 20 of them in the broad set. The modality subsets are
87–100% under either reading, so this is a property of the master table, not of the validation step.
Select the reading with `precision_audit.score_precision(worklist, scope=…)`; it reclassifies on a
copy, never the caller's frame.

**Adjudication vocabulary of 2026-12-03 (`assumptions.md` §29c, §29h).** Judge the interaction first, then whether
the association depends on the ligand, the same test for designed and natural ligands: a promiscuous molecule can be a
natural glue, and a designed drug can sit in a complex that forms without it. `true_positive` carries `bridge_class`
(`designed`, `natural_glue`); `false_positive` carries `fp_reason`, where `cofactor_ride_along` (an endogenous molecule
in a constitutive complex), `constitutive_complex_ligand` (a designed ligand in one, e.g. at the tubulin or RabGGTase
interface), `crystallisation_additive` and `catalytic_cosubstrate` are role reasons that the structural reading counts
as true positives; `unsure` may carry `unsure_reason` (`partner_not_resolved`, `role_unclear`). Three
readings: `structural`, `induced_proximity` (default; every true positive), `designed` (a natural glue counts
against). The sample of the build of 2026-12-02 is the first scored under it; the earlier figures (73.7% / 42.8%,
91.9% / 11.8%) were scored under the earlier vocabulary. Read the worklist back with `read_worklist()` — Excel writes cp1252
and one smart quote makes the file undecodable as UTF-8.

**The PISA mechanism call is decided by the p-value cut, not by the area floor.** `mechanism_sensitivity()` showed the
direct share goes 59.3% at the default → 2.2% at p ≤ 0.10 → 0.0% at p ≤ 0.05. Tightening p costs
**58.0 points**, tightening area costs **5.7**; essentially nothing in the dataset reaches p ≤ 0.1.
So state the cut and call the direct/weak split non-discriminating; **never call it area-based**, since
the area floor is what almost nothing fails (`dataset_numbers.md` §8a). The **contact-presence** claim is
threshold-free and untouched. *(The figures above are from v1.1; §8a has this build's.)*

**Recall misses are classified by the first stage that rejects them** (`dataset_numbers.md` §13a). On the
2026-11-18 build: 54 not ternary candidates, 41 `ligand_entity_not_shared` (Step 2, the largest scope cost),
6 outside the Step 1 pre-filter, 4 `no_bridging_instance` (Step 4, by design) and **19 `unexplained`**. Classify
with `REQUIRE_MUTUAL_PPI_IN_BUILD = False`, the scope the build is made with; `True` files misses under
`failed_mutual_ppi` against a requirement the build does not apply.

## Modality Definitions

| Subset | MW | Definition |
|--------|----|------------|
| `df_small_glues` / `df_small_glues_ubipathway` | 150–600 Da | Small compounds with ≥2 residue contacts per protein, or single-residue contacts with strong π/H-bond interactions, or higher-order (4-body+) complexes. **Every `moa_call` is kept** (these are the `size_excluded_bivalency` compounds). |
| `df_large_glues` / `df_large_glues_ubipathway` | 600–1700 Da | Same contact criteria; `moa_call == glue_like` and not `size_excluded_bivalency`. |
| `df_bivalent` / `df_protac_ubipathway` | 600–1700 Da | Same contact criteria; `moa_call` `bivalent_like` or `ambiguous`, not size-excluded. The broad set is saved as `df_bivalent`; only the UPS-filtered variant is called `protac`. |
| `df_mhook` / `df_mhook_ubipathway` | 150–1700 Da | Covalent glues/hooks, defined by a covalent protein–ligand bond flag in `bm_interaction_profile`. Unchanged. |

In the analysis notebooks the modality **Molecular Glue** is the union of the small and the large glues (column `glue_size_class`: `small` / `large` / `both`), **PROTAC** is the bivalent set (`df_bivalent`) and **Molecular Hook** is the hook set (`scripts/modality_sets.py`). The three sets can overlap by entry (an entry with one small and one large compound), so never add the counts.

**Naming trap:** the in-memory variable is `df_protac` and its threshold is `large_compound_range` (v1.1: `protac_range`), but the on-disk broad output is `df_bivalent.csv` / `df_bivalent.pkl`. Use `df_bivalent.pkl` when loading from `outputs/`; the UPS-filtered variant keeps the `protac` name (`df_protac_ubipathway.pkl`). `df_mglue*` files belong to earlier builds and are stale. `df_bivalent.*`, `df_protac_ubipathway.*` and `df_mhook*.*` from a v1.1 build carry the same names but a different content (no `moa_call`); `load_modality_frames` refuses them.

## Key Files

| Path | Role |
|------|------|
| `notebooks/ProxiPDB_pipeline.ipynb` | Main pipeline — canonical, executable analysis |
| `notebooks/dataset_analysis.ipynb` | Statistical summaries and visualizations of the output dataset |
| `notebooks/small_molecule_compound_analysis.ipynb` | Drug-development-oriented analysis of bridging compounds |
| `notebooks/binding_site_analysis.ipynb` | Structural/chemical characterization of binding sites; carries the cluster-aware statistics |
| `notebooks/ubiquitination_analysis.ipynb` | Ubiquitination site accessibility and E3 context analysis |
| `notebooks/keyword_search_comparison.ipynb` | Validates pipeline against naive PDB keyword search |
| `notebooks/external_validation.ipynb` | Recall against TPDdb and PROTAC-DB 3.0, with a per-miss diagnosis |
| `scripts/pdbe_pisa_data_retrieval.py` | Fetches PISA interface data (compact dict-based schema) |
| `scripts/pdbe_conservation_data_retrieval.py` | Fetches evolutionary conservation from PDBe |
| `scripts/cluster_stats.py` | The independent unit and every statistical test in the project |
| `scripts/designed_chemistry.py` | The designed-chemistry scope rule: class, frequency, substructure, named detergents and named lipids |
| `scripts/gold_standard.py` | External benchmark loading, scoring and miss classification |
| `scripts/compound_cache.py` | Stable compound-endpoint retrieval with a persistent cache |
| `scripts/ligand_weights.py` | Step 2 weight fallback for shared ligands absent from the index's `compound_id` list (`assumptions.md` §41) |
| `scripts/step4_outcomes.py` | Step 4: tells an unanswered entry from one with no binding-site record (`assumptions.md` §42) |
| `scripts/proximity_layers.py` | Reads the scope verdict into layers of bridging chemistry (designed, endogenous, additive, recurrent) and endogenous families; per-molecule H-bond asymmetry; used by `dataset_analysis` §2 and Figure 7 (`assumptions.md` §43) |
| `scripts/precision_audit.py` | Stratified sampling and scoring for the precision estimate |
| `pdbe_pisa_data_retrieval.mechanism_sensitivity()` | Mechanism call across a threshold grid; local, no re-fetch |
| `uniprot_numbering.add_uniprot_positions()` | Writes the UniProt frame onto `df_final` (Step 5.6c) |
| `scripts/plot_style.py` | Shared publication figure style |
| `external_data/` | Reference ubiquitination datasets + the external gold standards |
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
| ClassyFire | `http://classyfire.wishartlab.com/entities/{inchikey}.json` | 5.6b | One GET per InChIKey, ~10/s. **Not updated since 2023**; >80% of CCDs return 404 ("not yet classified", not a fetch failure). This is why the scope rule needs three terms, not one. **Answers are cached** in `outputs/classyfire_cache.pkl` (keyed by InChIKey, not by release; failures never stored) |
| PDBe PISA-lite | `/api/v2/pisa/interfaces/{pdb_id}/{assembly_id}` | 5.7 | Legacy `/api/pisa/interfaces/` deliberately not called |
| PDBe conservation | `/api/v2/pdb/sequence_conservation/{pdb_id}/{entity_id}` | 5.8 | Class `PDBConservationRetriever` |
| UniProt | `https://rest.uniprot.org/uniprotkb/accessions` | 5.3 | Chunks of 200 accessions |
| UniProt search | `https://rest.uniprot.org/uniprotkb/search` | 5.4 | Paginated via `Link` header, page size 500 |
| UniProt FASTA | `https://rest.uniprot.org/uniprotkb/{acc}.fasta` | 5.6c | One request per accession, cached; the **only** place canonical sequences are fetched |
| PDBe Solr (miss diagnosis) | `https://www.ebi.ac.uk/pdbe/search/pdb/select` | `external_validation` | The notebook's only networked cell. Most Solr fields return **arrays**, not scalars — normalise with its `_as_list()` helper before testing a value |

**Concurrency:** Steps use `ThreadPoolExecutor` — Step 4 `max_workers=5`, 5.5 `=10`, 5.6 `=20`, 5.7 `=5`, 5.8 `=10` (with `delay=0.06` s enforced by semaphore + rate-lock). A global `requests.Session` with `Retry(total=7, backoff_factor=1)` is created in Step 4 and **reused** by Step 5.5 — new PDBe code should reuse it.

## Scripts Module

- **`scripts/pdbe_pisa_data_retrieval.py`** — `fetch_pisa_interfaces()`, `classify_mechanism()`, `make_session()`, `pisa_display()`, `inspect_pisa()`, and three role resolvers (`roles_from_p1_p2`, `roles_from_ubi_split`, `roles_from_ubi_with_p1p2_fallback`). Default is `roles_from_ubi_with_p1p2_fallback`.
- **`scripts/pdbe_conservation_data_retrieval.py`** — Class `PDBConservationRetriever`. Multi-threaded (`max_workers=10`, `delay=0.06`). Caches compact `{residue_position: score}` maps per `(pdb_id, entity_id)`. Does **not** call `logging.basicConfig()`.
- **`scripts/plot_style.py`** — Exports `apply_style()`, `PROXI_COLORS`, `MODALITY_COLORS` (+ `_LIGHT`), `METHOD_COLORS`, `MECHANISM_COLORS` / `MECHANISM_ALPHA`, `cm()`, `save_fig()`, `panel_label()`, `style_fig()`, `modality_key()`.
- **`scripts/uniprot_numbering.py`** — `NumberingBridge` (construct→UniProt maps by exact-block alignment, letter-validated, cached), plus `load_prebuilt()`, `numbering_audit()`, `summarise_audit()`, `mappability_report()`, `parse_residue_label()`. **The cache is built by pipeline Step 5.6c and nowhere else.** `numbering_audit()` accepts both column generations (`residues_entityseq` or `residues`; `sequence_construct` or `sequence`) and raises a **named** `KeyError` if neither is present — see Gotcha 18.
- **`scripts/notebook_helpers.py`** — Constants (`small_glue_range`, `large_compound_range`, `mhook_range`, `lig_freq_threshold_60`, `PI_ITYPES`, `HBOND_ITYPES`) and functions (`filter_by_residue_contacts`, `surviving_contacts`, `filter_by_ligand_frequency`, `row_has_ligand_in_weight_range`, `filter_by_weight`, `filter_by_uniprot_set`, `is_higher_order_row`, `filter_higher_order`, `row_has_strong_single_residue_interaction`, `covalent_bm_ids`, `row_has_covalent_bond`).
- **`scripts/cluster_stats.py`** — `e3_target_pair_key()`, `system_key()`, `attach_cluster_keys()`, `nonredundant_counts()` / `format_nonredundant()`, `compare_groups()` → `Comparison`, `ComparisonFamily` (+ `finalize()`, `bh_adjust()`), `cluster_permutation_test()`, `format_results()`, `MAGNITUDE_BOUNDS`. A row whose cluster cannot be derived becomes a **singleton** (`f"{missing}:{pdb_id}"`), never pooled with other unresolved rows — pooling would manufacture one huge fake cluster.
- **`scripts/designed_chemistry.py`** — `SUBSTRUCTURE_RULES` (prenyl, polyene, glycan, polyether, acyl_lipid, glycerolipid, detergent, metal_cluster, tetrapyrrole), `NAMED_DETERGENTS` (term 4, steroidal detergents by CCD code; `assumptions.md` §36e), `FREQUENCY_EXEMPT_DRUGS` (approved drugs exempt from term 2 only), `GLYCOSIDE_MIN_AGLYCONE` (a glycoside of a drug-sized aglycone is not a glycan), `is_steroid_hormone` / `is_cyclic_terpenoid` (used by Step 5.6b: not lipids; `assumptions.md` §39–§40); `is_peptide` / `entry_peptide_flag` label peptides and `is_macrocycle` / `annotate_macrocycle_ligands` label macrocycles (ring of 12 or more atoms), neither excluded, `apply_scope_rule()` → (verdict frame, rule dict). Degrades to two terms without RDKit and sets `substructure_term_applied: false`. An unparsable SMILES is counted, never treated as an exclusion.
- **`scripts/partner_scope.py`** — the single source of the Step 2 weight floor, the UniProt-accession filter (`PRO_*`/`VAR_*`/`VSP_*`/`CAR_*` rejected), `pick_primary_accession` (first real accession **in source order — never sorted**; UniProt lists the primary first) and the partner classification. Step 2, both analysis notebooks and `gold_standard.py` import it; **do not restate a threshold it defines.**
- **`scripts/assembly_membership.py`** — Step 2b co-membership, keep-on-unknown.
- **`scripts/release_cache.py`** — the module behind `PDB_RELEASE_DATE` / `FORCE_REFETCH`: `cache_path`, `ReleaseCache` (fingerprinted, atomic, release-checked), `retrieve_rows_cached`, `release_warnings`. Every step that reads from the PDB goes through it (§33).
- **`scripts/moa_classifier.py`** — the glue-vs-bivalent call (`add_moa_calls`, `describe_rules`, `fetch_ccd_graphs`, `validate_against_labels`). A declared rule hierarchy on the ligand atoms each protein touches (geometry rules G1–G3, B1–B3, five secondary criteria), applied to **every** bridging compound; thresholds are constants and `describe_rules()` prints them. A missing descriptor makes a rule **abstain**, never vote. `size_excluded_bivalency` is a boolean beside the call, not a value of it.
- **`scripts/modality_sets.py`** — `load_modality_frames(out_dir, ups)`, `union_glues`, `overlap_report`; the one definition of the three analysis modalities.
- **`scripts/moa_analysis.py`** — `bm_call_table`, `restrict_to_ccds` (rows of the given CCDs, for the designed-scope reading), `size_flag_validation`, `ccd_label_conflicts`, `ccd_label_summary`: the checks `dataset_analysis.ipynb` §2b prints.
- **`scripts/uniprot_names.py`** — `load_names`, `save_names`, `fetch_entry_names`, `get_entry_names`; the Step 5.3 name file.
- **`scripts/gold_standard.py`** — `GOLD_SOURCES`, `resolve_source_file()` (glob-aware; newest match wins), `load_gold_source(source, directory, filename=None)`, `load_all_gold_sources(directory, sources=None, filenames=None)`, `build_gold_standard()`, `score_recall()`, `classify_misses()`. **File names belong in the notebook's `GOLD_FILES` cell, not in this module** — passing an unknown key raises `KeyError`.

## Key Conventions

- **Analysis notebooks only read pipeline outputs, and never each other's.** Each must run on its own, from `outputs/` alone, in any order. So **any computation more than one analysis notebook needs belongs in the main pipeline** — Steps **5.6c** (numbering maps) and **5.6d** (designed-chemistry verdict) are there for that reason. See `assumptions.md` §24.
- **Every statistical comparison is reported on the independent unit** — one (E3, target) pair, not one structure. See §Statistics above. This is not a style preference: it changed the paper's headline result.
- **`bridging_topology`, not `interaction_type`, is the per-bm topology on `df_final_all`** (`ternary_3body` / `higher_order_Nbody`). `interaction_type` still exists on `df_compound_interactions` and inside `bm_interaction_profile`, where it genuinely means an atomic contact type (hbond, hydrophobic, vdw, …). The v1.1 rename exists precisely so these two can no longer be confused.
- **Both numbering frames ship on `df_final`.** Since v1.1.3 the release carries `residues_involvement_uniprot` beside `residues_involvement_entityseq`, plus a per-site provenance and an unmapped count (`assumptions.md` §25d). **An unconvertible site is an empty list, never an approximate position** — read the provenance column before treating empty as "no contacts here". Three frames coexist and all were bare integers before v1.1:

  | Suffix | Frame | Where |
  |---|---|---|
  | `_entityseq` | entity-sequence position (`label_seq_id`) — what the pipeline produces | `residues_involvement_entityseq`, `residues_entityseq`, `pisa_data["ip_residues_by_entity_entityseq"]`, `detailed_conservation_data_entityseq`, `detailed_pp_conservation_data_entityseq` |
  | `_uniprot` | UniProt canonical position | anything compared with UniProt / PhosphoSitePlus / mUbiSiDa |
  | `_author` | author numbering | `bm_interaction_profile["by_entity_residues"][…]["author_residue_number"]`, mmCIF coordinates |

  `sequence` → `sequence_construct` for the same reason: it is the crystallised construct, not the canonical sequence. A count is not a position, so `residue_count` keeps its name. Convert between frames with `scripts/uniprot_numbering.py` via `load_prebuilt()`; measured agreement is 100% against the construct and 6–12% against the canonical.
- **Entity IDs are strings everywhere** — no `int()` casting anywhere.
- **Two composite key formats coexist:** `"5 - bm1"` (space-dash-space) in `residueCounts` / `residues_involvement_entityseq` / all protein–ligand conservation columns; `"5-bm1"` (no spaces) in `anchored_proteins_P1` / `recruited_proteins_P2`.
- **`boundMoleculeId` is unique only within one PDB entry** — `bm1` in `8vl9` is unrelated to `bm1` in `9efv`.
- **`pisa_data` is a nested dict, not flat columns** — use `row["pisa_data"]["ip_area"]`. The flat `pisa_ip_*` names only exist after `binding_site_analysis.ipynb`'s load-time expansion.
- **`pisa_ip_n_covalent` is not a hook indicator** — it counts protein–protein crosslinks, not the protein–ligand bond. Use `row_has_covalent_bond()`.
- **Paths are relative from `notebooks/`:** `../outputs/`, `../external_data/`. Figures go to `../outputs/figures/`.
- **CSV loses dict columns** — use `.pkl` / `pd.read_pickle()`, or `ast.literal_eval()` / `json.loads()`.

## Testing

A unit test suite using `pytest` ensures core logic correctness without network calls. The per-file counts in the table below date from v1.1; v1.2 added tests for the release caches, the UniProt name file, the mechanism call and its analysis helpers, and `uv run pytest tests/ -q` prints the current count.

**Configuration:** `pyproject.toml` contains `[tool.pytest.ini_options]` with `pythonpath = ["."]` and `testpaths = ["tests"]`.

**Running tests:**
```bash
uv run pytest tests/ -v
```

**Test files:** 148 tests at the end of v1.1 (216 cases with parametrisation) plus the v1.2 files (suite: **518 tests** on release 2026-11-18, including the 14 covalent-rule and 41 scope-rule cases added in v1.2.1 and `test_notebook_text_run6.py`: 9 guards on notebook text and cells), zero network calls.

| File | Tests | Covers |
|---|---|---|
| `test_gold_standard.py` | 21 | External files, the eight miss classes, **the PDBe Solr field conventions** |
| `test_retrieval_scripts.py` | 18 | Response handling: size caps, statuses, row alignment, cache bounding |
| `test_cluster_stats.py` | 15 | Independent unit, effect sizes, BH within a family, permutation |
| `test_bm_subsets.py` | 27 | Step 6.1 per bound molecule: the assignment table, one row per entry and subset holding only its molecules, `moa_*` re-derived, the real Step 6.1 cell on synthetic entries, `union_glues`, and the covalent rule (`COVALENT_ITYPES`, `is_covalent_itype`, what must *not* count as a bond, Step 5.5 and Step 6.1 agreeing) |
| `test_peptide_columns.py` | 16 | Per-entry peptide and macrocycle labels (`peptide_ligand`, `n_peptide_bonds`, `macrocycle_ligand`, `max_ring_size`), pruning consistency, `load_peptide_frame`, the notebook hooks |
| `test_designed_chemistry.py` | 190 | The four-term scope rule + the reference panel (glycan, polyether, glycerolipid and detergent families, tails measured from their free end, the named-detergent list, the peptide label), and the refinements that keep real drugs: steroid hormones, cyclic terpenoids, the frequency exemption, glycosides (digitoxin in; lipid A, evernimicin, a tagged glycan, digitonin out) |
| `test_proximity_layers.py` | 18 | The layer rule: scope verdict first, additives before endogenous, one family per endogenous compound, frequency-only compounds left recurrent; entry and family counts; asymmetry read from `moa_per_bm`; one median per compound |
| `test_registry_links.py` | 32 | The registry tiers: a link alone never admits a compound; the pipeline label read back equals the label computed from the links |
| `test_pisa_logic.py` | 14 | PISA response parsing, role resolution |
| `test_notebook_helpers.py` | 13 | The pruning contract and its invariants |
| `test_precision_audit.py` | 12 | Stratification, Wilson at the extremes, both scopes, encodings |
| `test_named_lipids.py` | 7 | The named-lipid list (A1JAX, HXG): verdict, reason, rule string, report, disabling it, and the endogenous-lipid layer (`assumptions.md` §45) |
| `test_precision_audit_vocabulary.py` | 23 | The vocabulary of 2026-12-03: `bridge_class`, the role reasons as structural true positives, the three readings, the consistency checks, upgrading an old worklist, the instructions file |
| `test_compound_cache.py` | 11 | Status vs absence, retry sweep, cache fallback |
| `test_uniprot_frame_upstream.py` | 11 | The upstream UniProt frame and its empty-list contract |
| `test_conservation.py` | 10 | Conservation response parsing and the computation |
| `test_pisa_sensitivity.py` | 9 | Threshold grid, the two fractions, the verdict |
| `test_partner_scope.py` | 78 | v1.2 asymmetric protein floor, `pair_provenance` |
| `test_moa_classifier.py` | 104 | The mechanism call: rules G1–G3, B1–B3, secondary criteria, the size label, the two-site contact flag |
| `test_release_cache.py` | 33 | Release-keyed caches: status, fingerprints, chunked checkpointing |
| `test_keyword_search.py` | 13 | Keyword notebook retrieval: paging, release-keyed cache, resume after an abort, `numFound` drift, export layout |
| `test_assembly_membership.py` | 31 | Shared-assembly test of Step 2b |
| `test_gold_standard_miss_classes.py` | 29 | Miss classes of the external benchmark under the v1.2 scope |
| `test_notebook_text_run6.py` | 9 | Notebook text and cells: TOC and sentence de-duplication, stale-note removal, no hard-coded target counts, `_exclusion_reason`, SNAPSHOT keys, `restrict_to_ccds`, Figure 5 scope |
| `test_moa_analysis.py` | 12 | Modality loader (refuses v1.1 files), size-flag validation, CCD label conflicts |
| `test_uniprot_names.py` | 6 | The UniProt entry-names file |
| `test_export_browser.py` | 9 | The browse layer (`assumptions.md` §46): flags, subset rows, refusals (`site_sequence`, nested cells, count vs `SNAPSHOT.json`), SQLite types and FTS; on a build (skipped without one): Tables 1 and 2, the layers, every canned query and filter link, the landing text against the build stamp |

**Before adding a test, read `assumptions.md` §20.** The suite peaked at 477 during v1.1 and was
cut to 148 against an explicit criterion: a test earns its place by guarding an external contract,
pinning a defect that actually happened, encoding an invariant that could be violated without
anything raising, or being a property test over randomised input. Report-prose assertions, obvious
one-liners and near-identical variants of one guard were removed. `test_plot_style.py` was deleted
outright.

**A third of the suite is external-contract handling**, which is the point: the inputs are five
live services. The clearest lesson from the pruning is that `precision_audit` had 56 tests for a
tool a human reads once per release, while the Solr field convention that broke the miss diagnostic
*twice* had none — because its helpers lived in a notebook where no test could reach them. They are
now in `scripts/gold_standard.py` (`as_list`, `is_protein_entity`, `interacting_partners`,
`PROTEIN_MOLECULE_TYPES`, `INTERACTING_PARTNER_FIELD`) and the notebook imports them, so the tested
code and the running code are the same code.

## Output Files

See `assumptions.md` §12 for the complete inventory.

| File | Content |
| --- | --- |
| `df_final_all.csv` / `.pkl` | Master validated dataset (all Step 5 annotations) |
| `df_min2rescontact.csv` / `.pkl` | Min-2-residue subset (name templated on `MIN_RESIDUE_CONTACTS`) |
| `df_1rescontact.csv` | 1-residue-contact subset |
| `df_small_glues.csv` / `.pkl` | Small glues (broad, 150–600 Da, every `moa_call`) |
| `df_small_glues_ubipathway.csv` / `.pkl` | Small glues + UPS filter |
| `df_large_glues.csv` / `.pkl` | Large glues (broad, 600–1700 Da, `glue_like`) |
| `df_large_glues_ubipathway.csv` / `.pkl` | Large glues + UPS filter |
| `df_bivalent.csv` / `.pkl` | PROTACs / bivalent molecules (broad, 600–1700 Da, `bivalent_like` / `ambiguous`) |
| `df_protac_ubipathway.csv` / `.pkl` | PROTACs (bivalent + UPS filter) |
| `df_mhook.csv` / `.pkl` | Molecular hooks (covalent-bond defined) |
| `df_mhook_ubipathway.csv` / `.pkl` | Hooks + UPS filter |
| `compound_*.csv` / `.pkl` | 6 compound lookup tables |
| `compound_ligand_class.csv` / `.pkl` | CCD → chemical class |
| `classyfire_cache.pkl` | ClassyFire answers by InChIKey (`ok`/`not_found`); not tied to a PDB release |
| `compound_designed_chemistry.csv` / `.pkl` | Per-CCD designed-chemistry verdict + which term fired |
| `compound_designed_chemistry_rule.json` | The scope rule as a quotable string, plus thresholds and `substructure_term_applied` |
| `df_final_with_pisa.csv` / `.pkl` | `df_final` + 5 PISA columns |
| `df_final_with_conservation.csv` / `.pkl` | `df_final` + up to 10 conservation columns |
| `ubi_uniprot_dict.json` / `.pkl` | UPS accession → protein name / set |
| `uniprot_entry_names.pkl` | UniProt accession → entry name (Step 5.3); not tied to a PDB release |
| `accessible_ubi_sites.csv` | Per-target accessible ubiquitination sites |
| `binding_site_clustered_statistics.csv` | Every clustered comparison in `binding_site_analysis`, for the manuscript statistics table |
| `external_validation_miss_summary.csv` | Outcome counts by class and pipeline stage over all curated structures (`recovered` = recall numerator) |
| `external_validation_miss_analysis.csv` | Per-miss diagnosis (entity counts, interacting ligand, mutual PPI) |
| `precision_audit_worklist.csv` | The stratified sample, with the curator's verdicts — read back with `read_worklist()` |
| `precision_audit_results.csv` | Scored precision per stratum and reading (`structural`, `induced_proximity`, `designed`), with Wilson intervals and the vocabulary version |
| `pisa_threshold_sensitivity.csv` | Mechanism call across the threshold grid |
| `SNAPSHOT.json` | Build provenance — the authoritative entry counts for a build |
| `uniprot_numbering_cache.pkl` | UniProt sequences + construct→UniProt maps (Step 5.6c; read-only downstream) |
| `uniprot_numbering_audit.csv` | Per-site numbering validation panel (Step 5.6c) |
| `exclusion_zone_validation_3d.csv` | 3D Cα distances validating `EXCLUSION_BUFFER` |
| `keyword_search_pdbe_*.csv` / `.pkl` | Keyword-benchmark summary, false negatives, cached hits |
| `figures/` | Publication figures (PDF + PNG) |

## Common Gotchas

1. **Step 6.1 depends on Step 5.5** — `row_has_covalent_bond` and `covalent_bm_ids` are defined in the Step 5.5 cell at notebook scope. A fresh-kernel partial re-run raises `NameError`. Importable from `scripts/notebook_helpers.py`.
2. **`df_final_minres` is a pruned frame, not a plain row-subset of `df_final`** — `filter_by_residue_contacts()` also rewrites the bound-molecule- and entity-keyed dict columns, so the same `pdb_id` can have fewer proteins, fewer bound molecules and a different `bridging_topology` in the two frames. Never join per-entity or per-`boundMoleculeId` values across them.
3. **All Step 5 annotations are applied to `df_final` (min-1-residue)**, then pruned into `df_final_minres` by Step 6.1. Only ONE Step 4 API pass is run.
4. **`frequency_in_pdb` maps CCD codes**, not entity IDs.
5. **`valid_shared_ligands` (confirmed) ≠ `valid_shared_ligands_first_filter` (Step 2 candidates)** — only the former should be used for filtering and annotation.
6. **`ubi_uniprots` values are plain strings** (not lists).
7. **`interaction_type` vs `bridging_topology`** — v1.1 renamed the topology column so the two meanings are distinguishable. `interaction_type` surviving on a frame where you expect `bridging_topology` means you have loaded a v1.0 output; there is no shim, so rebuild. A frame carrying **both** means two builds have been mixed, and no rename would fix that anyway.
8. **`pisa_data` is a nested dict** — `row["pisa_data"].get("ip_area")`. In v1.1 the residue key is `ip_residues_by_entity_entityseq`; `migrate_pisa_data()` renames it in a legacy build.
9. **The broad PROTAC / bivalent set** has two names: in-memory `df_protac` (threshold `large_compound_range`) vs on-disk `df_bivalent.pkl`. The file names equal those of v1.1 but the content differs; `load_modality_frames` refuses a v1.1 file (no `moa_call`).
10. **Entity IDs are strings, always** — never `int()` cast.
11. **Residue positions carry their frame in the column name** — `_entityseq` / `_uniprot` / `_author`. Any comparison with UniProt/PSP/mUbiSiDa annotation must go through `scripts/uniprot_numbering.py` via `load_prebuilt()`. Do not construct a fetching `NumberingBridge` in an analysis notebook.
12. **`NaN or 0` evaluates to `NaN`** — NaN is truthy, so `int(row.get("COL", 0) or 0)` raises for every missing value, and inside a bare `except ...: continue` it silently drops rows. This cost the PhosphoSitePlus parser 99.7% of its input. Use `pd.to_numeric(..., errors="coerce")`.
13. **`ubi_uniprots` membership is not "is degradation machinery"** — the UPS set is keyword-derived and includes ubiquitinated substrates (KRAS appears as an "E3"). See `assumptions.md` §11n.
14. **`ligand_class` alone is a weak filter, and so are two terms** — ClassyFire has no record for most bridging CCDs (it has not been updated since 2023; >80% return 404). A `ligand_class`-only scope removes under 10% of compounds. Even `ligand_class ∪ frequency` left prenyl, polyene and porphyrin chemistry inside the designed set — farnesyl is unclassified *and* rare. v1.1 adds a SMARTS substructure term, which excludes **106 compounds that no other term catches**. Read `outputs/compound_designed_chemistry.pkl` instead of reimplementing the rule. See `assumptions.md` §19b and §24.
15. **`keyword_search_comparison.ipynb` fails by stalling, not by raising** — its Section 3 baseline Solr query twice left the notebook saved mid-run. Check `execution_count` continuity after a run. Its retrieval is cached per release (`keyword_search_pdbe_<release>.pkl`, page-checkpointed): set `PDB_RELEASE_DATE` to the pipeline's; nothing needs deleting.
16. **Never key a persisted dict on `hash(str)`** — Python salts string hashing per process, so keys written in one kernel are unreachable in the next and the cache looks empty with no error. The numbering cache did this; it now uses a SHA-1 content digest.
17. **`ptms[].position` from the EBI proteomics-PTM endpoint is peptide-relative** — add `feature["begin"] - 1` for the protein position.
18. **A column rename can empty a panel without raising.** The v1.1 rename made `numbering_audit` default to columns that no longer existed, so every row was skipped; the audit returned no rows, `mappability_report` returned a partial dict, and the failure appeared several cells later as `KeyError: 'frac_usable'`. Two lessons, both now enforced by tests: a function that resolves a column name should **accept both generations and raise a named error** when neither is present, and a report's empty case must carry **every key** its populated case does.
19. **PDBe Solr differs from the entry API in shape AND value, and this broke the same cell twice.** Most fields are arrays, so `str(doc["molecule_type"]).lower().startswith("polypeptide")` is `False` for `["Polypeptide(L)"]`. And on the Solr **search index** `molecule_type` is `Protein`/`DNA`/`RNA`/`Sugar` — `polypeptide(L)` is the **entry API** convention. The first fix corrected the shape and declared victory; the re-run reported `0/293 diagnosed accessions have >= 2 protein entities`. Use `is_protein_entity()` and `PROTEIN_MOLECULE_TYPES`, which accept both. The mutual-PPI field is `interacting_uniprot_id` (singular). **Ship the sanity check with the fix** when you cannot verify against live data — that check is the only reason this was caught.

20. **`format_results()` prints `p_adj`; the column is `p_adj_bh`.** Two figure cells copied the printed header and Figure 4 died on `KeyError: 'p_adj'` in an annotation, after every panel was drawn. Both sites now guard the lookup: a figure cell should never be what stops a run.
21. **The build is not monotonic in PDB growth** — see §Build instability. Quote `SNAPSHOT.json`, never "the current PDB".
22. **A hand-adjudicated CSV comes back in whatever encoding the spreadsheet chose.** Excel on Windows writes cp1252, and one smart quote in a free-text verdict note makes the file raise `UnicodeDecodeError: byte 0x93` on a plain `pd.read_csv`. Use `precision_audit.read_worklist()`, which tries utf-8 → utf-8-sig → cp1252 → latin-1 and prints which one worked. Any file a human edits outside the pipeline needs this treatment.
23. **A sorted grid's first and last rows are not its extremes in the dimension you care about.** `format_sensitivity()` sorted the threshold grid by `(min_area, max_p_value)` and then compared row 0 with row −1 to show the cost of tightening — which put `(200, 0.05)` first and `(1000, 0.05)` last and printed `0.0% -> 0.0%`. Select the grid points you mean by name, never by position.
24. **`df_scaffolds.iloc[:, 0]` is not the scaffold.** Column 0 is `scaffold_name`, a constant `"MurckoScaffold"`, and the structure is in `smiles`; the table has several rows per CCD. Taking column 0 silently yielded `n_scaffolds = 1`. Select Murcko rows by name, and raise if none are present rather than reporting a degenerate count.

25. **An all-`ambiguous` or mostly-`no_ligand_atoms` `moa_call` is a bug report, not a finding.** `moa_call` depends on `by_entity_ligand_atoms` from Step 5.5. Read `moa_basis`: `no_ligand_atoms` is missing data, `inconclusive` is a real "the contacts do not settle it". Step 5.5's check cell splits the profiles into ligand atoms for two or more proteins / one / none and stops the build if none have any. `assumptions.md` §32c.
26. **Never bump a release date or toggle a refetch per step.** `PDB_RELEASE_DATE` and `FORCE_REFETCH` are set once, in the *Pipeline settings* cell, and every PDB cache is keyed by them (`<step>_<release>.pkl`). A cache is reused only while its input fingerprint matches, and a failed request is never stored — a failure looks exactly like an empty answer. The date is a label: PDBe serves only the current release, so retrieving fresh data under an older date mislabels it (the notebook warns). Step 5.6c's numbering cache is the exception — it stays unversioned because the analysis notebooks read it — but it honours `FORCE_REFETCH`.
27. **The 600 Da boundary has two homes that must agree.** `MOA_SIZE_EXCLUSION_DA` (Step 5.5b, default 600) sets the `size_excluded_bivalency` label; `small_glue_range[1]` / `large_compound_range[0]` (Step 6.1 and `scripts/notebook_helpers.py`) set the subsets. Step 6.1 warns if they differ. Change them together.
28. **`size_excluded_bivalency` is a true/false column, not a `moa_call` value.** Earlier v1.2 builds had `moa_call == "size_excluded_bivalency"` and `moa_basis == "size_prior"`. Code that still compares against either selects nothing and raises nothing. `moa_call` is now `glue_like` / `bivalent_like` / `ambiguous` for every entry; a size-excluded entry that is not `glue_like` is an exception to look at (`dataset_analysis.ipynb` §2b).
29. **The subsets are per bound molecule, and an entry can be in several.** An entry that holds a small and a large compound (or a peptide beside a glue, or a covalent fragment beside a non-covalent glue) is one row in each subset one of its molecules belongs to, and each row holds only those molecules (`subset_bm_ids`, `subset_ccd_codes`; `moa_bm_id` + `moa_ccd_code` for the call). Do not add the set sizes and count entries with `pdb_id.nunique()`; use `scripts/modality_sets.py`. `outputs/bound_molecule_moa.pkl` has one row per bound molecule, with the subsets it is in and why it is in none.
30. **An empty cache is explained, not silent.** Each release cache prints what it found (loaded, no file, a file for another release, unreadable, `FORCE_REFETCH`). `0 entries from cache` with files on disk means one of those, or that the entry fingerprint changed (`n_changed` in the step summary). Read that line before re-running anything.
31. **`moa_call` is computed on the unpruned `df_final`, per bound molecule.** A subset row's entry-level `moa_*` columns are derived from the per-molecule results (`moa_per_bm`) of the molecules the row holds (`moa_classifier.restrict_moa`); the per-molecule results themselves are not recomputed. `df_final_minres` and the modality frames are pruned afterwards (`filter_by_residue_contacts`) and the call is not recomputed on the pruned contacts. Compare `moa_call` between frames only by `pdb_id`, never by recomputing it from a pruned `bm_interaction_profile`.

## Notebook Presentation Convention

Analysis notebooks are written to read as *narrative + charts*. Every code cell longer than 20 lines has `metadata.jupyter.source_hidden = true` (+ `metadata.collapsed = true`). Because code is hidden, **every output must be self-documenting** via a descriptive figure `title` and/or a preceding markdown caption. A fully code-free copy can be exported with `jupyter nbconvert --to html --no-input <notebook>.ipynb`.

## Reference Documentation

| Document | What it carries | When to read it |
|---|---|---|
| `assumptions.md` | Column schema, key formats, API inventory, thresholds, edge cases, output inventory, statistical policy, every design decision | **Before writing any code against the pipeline or its outputs** |
| `CHANGELOG.md` | Version history; what changed in each release and why | Before quoting a number from a different build |
| `PIPELINE_NOTES.md` | Step detail, the scope rule, the mechanism-threshold finding, the precision audit, build provenance, the known instabilities, and the release-build procedure (§9) | When something looks broken and may be known behaviour, or before a release run |
| `README.md` | What a user needs to run it and read the data correctly — nothing else | — |

**Keep the README small.** New facts go to `assumptions.md` (schema, decisions), `CHANGELOG.md`
(release changes) or `PIPELINE_NOTES.md` (internals, instabilities), not into the README.

`assumptions.md` covers the full column schema (§6), ID/key-format conventions (§5), API inventory (§7), concurrency patterns (§9), filtering thresholds (§10), known edge cases and design decisions (§11 — residue numbering in §11m, the UPS-set caveat in §11n), the output file inventory (§12), downstream notebook contracts (§15), gotchas (§16), build provenance (§21), the release run order (§22), the deposition-build verification (§23), the notebook-independence rule (§24), **the v1.1 schema and the independent unit of observation (§25)**, and **the external gold-standard benchmark (§26)**. **Read it before writing any new code touching the pipeline or its outputs.**

## Running Notebooks

**Interactively:** Open `notebooks/ProxiPDB_pipeline.ipynb` in JupyterLab and execute cells in order.

**Programmatically (Papermill):**
```bash
papermill notebooks/ProxiPDB_pipeline.ipynb outputs/ProxiPDB_pipeline.executed.ipynb
jupyter nbconvert --to html outputs/ProxiPDB_pipeline.executed.ipynb
```

**Validation spot-check entries:** `8vl9` (canonical glue degrader), `9efv` / `9sv3` (higher-order 4-body), `5l6j` / `bm12` (covalent hook), `8bu9` / `8bum` (strong single-residue rescue via ARG928).
