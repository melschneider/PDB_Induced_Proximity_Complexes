# Changelog

All notable changes to ProxiPDB. Dataset counts refer to a **build**, not to "the PDB" — a build
is identified by its PDB release date and its numbers live in `outputs/SNAPSHOT.json`.

Version numbers apply to the **code and schema**. A rebuild on a later PDB release with unchanged
code is a new build, not a new version.

---

## v1.2.0 — 2026-10-27

Scope and schema change. **The pipeline must be re-run from Step 1.** Every count in
`SNAPSHOT.json`, the funnel, the modality subsets and Figures 1–8 changes, and v1.1 figures must
not be quoted beside a v1.2 build. `dataset_numbers.md` describes the 2026-11-11 build (rewritten 2026-11-15).

The theme is that four different things had been conflated under "the protein–protein
requirement", and the one doing the work was not any of them. v1.1.1 corrected the diagnostic
that misattributed this; v1.2 changes the scope the diagnostic revealed. Full reasoning and all
measurements: `claude/v1.2_design_notes.md`.

### Changed — scope

- **The protein-weight floor is now asymmetric: > 2000 Da on one partner, > 300 Da on the other**
  (was > 2000 Da on *both*). Step 2, `STEP2_SCOPE`.

  This is the substantive change. Measured against the curated gold standard, the symmetric floor
  accounted for **170 of the 178** structures v1.1.1 re-attributed away from `failed_mutual_ppi`,
  and it excluded every canonical *natural* molecular glue by construction — 14-3-3 with a client
  phosphopeptide, and auxin/TIR1/Aux-IAA. A resource titled for induced proximity contained
  neither.

  300 Da, not 500, comes from the data: the smallest real partner observed is 433 Da (`3iqv`, a
  Raf1 6-mer). Quality control for short peptides belongs with Step 4's bridging test and
  `MIN_RESIDUE_CONTACTS`, not a mass threshold.

  **The new floor is a strict superset of the old one**, so no v1.1 entry is lost;
  `tests/test_partner_scope.py` asserts that over randomised weights rather than arguing it from
  the inequality.

  **What it does not buy.** This is scope correctness, not statistical power. The 170 structures
  decluster to **14 independent systems**, two of which hold 132 of them, and 12 of the 14 are
  14-3-3 — a presenter, not a ligase. They enrich broad `df_mglue`, not the UPS subsets, so §25b's
  comparisons and the declustered statistics are unaffected in power.

- **Peptide-band partners are labelled, and must be reported as a distinct group.** New
  `has_peptide_partner` and `peptide_partner_entities` on the entry frames; new `partner_class`
  and `entity_weight` per site in `binding_site_analysis` and `ubiquitination_analysis`.

  A peptide side contributes fewer interface residues *by construction*, so pooling it with
  protein sides biases residue counts, interface composition, hydrophobicity and conservation in
  a direction unrelated to mechanism. It does not even bias both arms equally: a client
  phosphopeptide is annotated as the *target*, so the stratum lands almost entirely in
  `role == "target"`. The inferential cells in both notebooks now state which stratum they test;
  `unknown` and `below_floor` sites are withheld from *both* strata rather than defaulted into
  one.

- **`require_mutual_ppi` now defaults to `False`**, and Step 1's `assembly_form` and
  `q_assembly_composition` clauses are gated off (`STEP1_REQUIRE_*`).

  Measured cost: +13.5% of Step 2 entries. Measured recall gain: **1** of the 178. It is relaxed
  because it is not the pipeline's claim — Step 4's instance-level `boundMoleculeId` test is —
  not because it was expensive. `assumptions.md` §26 called this "the first thing to test"; it
  was tested, and it was worth one structure.

- **New Step 2b — assembly co-membership**, the compensating control for the above. Two proteins
  must share a deposited biological assembly. A weaker claim than mutual PPI, which is the point:
  it is the claim the data supports. **A pair whose membership cannot be determined is kept and
  counted**, never silently dropped — treating "unknown" as "not co-resident" would let a bad API
  day shrink the database and report it as a filter result.

- **`mglue_range` lower bound 200 → 150 Da**, and `mhook_range` with it. Step 6.1,
  `scripts/notebook_helpers.py`.

  The 200 Da floor was inconsistent with Step 1's `compound_weight:[150 TO 1700]` retrieval and
  Step 2's `> 150` ligand floor. Entries in the 150–200 Da band were retrieved, validated,
  annotated — and then dropped at subsetting with nothing reporting the loss. Auxin is 175.19 Da,
  so this line excluded the auxin/TIR1 system *independently* of the protein floor above: fixing
  only one of the two would have left the founding example of a natural glue degrader out and
  made the other measurement look like a partial failure.

- **Entities carrying only UniProt chain-feature identifiers (`PRO_*`, `VAR_*`, `VSP_*`, `CAR_*`)
  and no real accession are rejected at Step 2**, and the count is reported.

  `PRO_*` is a chain/peptide feature ID, not an accession; nothing downstream can name-map,
  sequence-fetch or cluster it. **This pulls against the asymmetric floor** — a processed-peptide
  entity is exactly what §2.1 admits and also the likeliest to carry only a feature ID — so Step 2
  prints both counts together. If the rejected count is material, the fix is to map the feature ID
  to its parent accession, not to widen the filter.

- **The keyword-search comparison baseline now matches the pipeline's retrieval window**
  (`compound_weight:[150 TO 1700]`, no `assembly_form` requirement). The published v1.1 comparison
  figures were computed with the old window and are not comparable to a re-run.

### Added — mechanism of action

- **New Step 5.5b — `moa_call`: `glue_like` | `bivalent_like` | `size_excluded_bivalency` |
  `ambiguous`**, per bound molecule and per entry, from the ligand atoms each protein contacts.
  `scripts/moa_classifier.py`.

  The step sits directly after Step 5.5, whose data it uses, so `df_final_all`,
  `df_final_with_pisa` and `df_final_with_conservation` all carry the `moa_*` columns, and
  `df_final_all.pkl/.csv` is saved at the end of the step.

  This addresses `assumptions.md` §11h, which is candid that the 700 Da weight split "carries no
  mechanistic content": nothing tested bifunctionality, nothing detected two separable moieties,
  and nothing detected a linker — the one feature that actually distinguishes a bivalent degrader
  from a large glue.

  **The rule compares the ligand atoms the two proteins touch.** Take the two proteins that touch
  the most ligand atoms (sides A and B). If they touch the same atoms, or neighbouring ones, they
  share one face of the ligand: glue-like. If each has its own patch, the patches are far apart on
  the bond graph, and any atom both touch lies in the stretch between them, the ligand has two ends
  and a linker: bivalent-like. The rule is hierarchical and every threshold is declared in
  `moa_classifier.py` (`describe_rules()` prints them, and the notebook prints them when the step
  runs):

  | Stage | Rule | Call |
  |---|---|---|
  | 0 size prior | compound < 600 Da | `size_excluded_bivalency` |
  | 1 geometry | **G1** one side has < 3 atoms of its own | `glue_like` |
  | | **G2** ≥ 50% of the smaller patch is touched by both | `glue_like` |
  | | **G3** the two own patches are ≤ 2 bonds apart | `glue_like` |
  | | **B1** ≥ 3 own atoms each, ≤ 20% shared, own patches ≥ 4 bonds apart, every shared atom on the connection between them | `bivalent_like` |
  | | **B2** as B1, but up to 2 stray shared atoms (≤ 34% of the smaller patch) are tolerated if each is on the connection or within 2 bonds of a patch | `bivalent_like` |
  | 2 secondary | five weaker criteria vote; ≥ 3 answerable and a lead of 2 votes | `glue_like` / `bivalent_like` |
  | 3 otherwise | | `ambiguous` |

  B1 and B2 cannot fire together with G1–G3 or with each other (asserted by a randomised test). An entry takes the best
  evidence-based call among its bound molecules; geometry outranks secondary evidence.

  **`moa_basis` records why a call was made** — `atom_geometry`, `secondary_evidence`,
  `size_prior`, `inconclusive`, or `no_ligand_atoms`. The last is missing data, not a property of
  the structure, and is kept apart from `inconclusive` so that "the contacts do not settle it"
  and "the contacts were not recorded" cannot be confused. `moa_evidence` holds the rule that
  fired and its numbers; `moa_per_bm` holds every descriptor per bound molecule.

  **Measured on the ligand, not the interface**, because two of this project's own results rule
  the interface out: `pisa_has_pp_contact` is 98.8%/100%/97.4% across the modalities and carries
  no information, and interface *area* did not survive declustering (*r* = 0.182, p_adj = 0.257,
  permutation p = 0.174). The one signal that survived everything was **H-bond asymmetry**
  (p_adj = 0.0288, permutation p = 0.0085), which is the mechanistic prediction: a glue is
  asymmetric and a bivalent molecule symmetric. It is one of the five secondary criteria.

  **A declared rule, not a fitted model.** There are 29 independent PROTAC systems in the whole
  UPS subset; fitting thresholds on 29 points would be overfitting dressed as validation. The
  thresholds are meant to be scored against curated labels (`external_validation.ipynb` §7), not
  tuned on them.

  **`ambiguous` is a result, not a failure**: a large glue and a compact bivalent degrader
  genuinely overlap, and a structure with one warhead unresolved cannot be called from
  coordinates.

  **`df_mglue` / `df_bivalent` / `df_mhook` stay weight-defined** (but see the 600 Da change below), with the §11h
  caveat intact — because every notebook contract in §15 depends on them. `moa_call` is added
  beside them, and the step cross-tabulates it against weight bands.

- **Step 5.5 now keeps `item["begin"]`, the ligand side of every contact**, yielding
  `by_entity_ligand_atoms` — which ligand atoms each protein engages — at no extra API cost. This
  was fetched and discarded in every previous version.

  A check cell after Step 5.5 splits the bound-molecule profiles into those with ligand atoms for
  two or more proteins (the question can be asked), for one protein, and for none, and stops the
  build if no profile has any. A large "none" share is printed as a warning and reappears as
  `moa_basis == "no_ligand_atoms"`.

- **New `external_validation.ipynb` §7** scoring `moa_call` against the curated PROTAC-DB glue and
  PROTAC lists — per independent system as the primary figure, restricted to the 600–1700 Da
  overlap zone, with `ambiguous` counted separately from disagreement, and agreement reported per
  `moa_basis`. A falsification test, not a tuning loop.

- **CCD bond graphs** fetched once per compound and cached
  (`outputs/ccd_bond_graph_cache_<release>.pkl`), needed because topological separation requires a
  molecular graph whose atoms carry CCD atom *names* and a SMILES string has none.

- **`peptide_additive`** added to `precision_audit.FP_REASONS`, with `V12_SCOPE_FP_REASONS`
  tracking it separately: it is the false-positive population the asymmetric floor admits, and
  the price of the scope change. Distinguished from `single_protein_pocket`, which is a real
  protein the ligand grazes — the two have different remedies, so conflating them would hide
  which lever to pull.

### Changed — shared implementation instead of mirrored constants

- **`scripts/partner_scope.py` is now the single source of the weight and accession rules**, used
  by Step 2, both analysis notebooks and `gold_standard.py`.

  `gold_standard.py` previously *mirrored* the pipeline's thresholds by hand, with a comment
  saying they must match "because a diagnostic that silently used a different threshold from the
  pipeline it diagnoses would be worse than no diagnostic at all". That is exactly what happened
  in v1.1: the diagnostic reimplemented a mutual-PPI test that looked like Step 2's but pooled
  accessions across the entry instead of testing each pair, and never implemented the weight test
  at all. Both copies parsed; they answered different questions. A shared function cannot drift.

- **`gold_standard.classify_miss` takes `require_mutual_ppi` and `require_symmetric_floor`**, both
  defaulting to v1.2 scope, so one code path diagnoses either build. Both must match the build
  being diagnosed; the caller takes them from `STEP2_SCOPE` in `SNAPSHOT.json` rather than
  assuming.

- **`has_weight_qualifying_pair` evaluates the floor per pair**, not against a running minimum.
  The old shortcut compared the largest per-pair minimum weight to the floor, which is equivalent
  only for a symmetric rule: under `max > 2000 and min > 300` a 26 kDa + 433 Da pair qualifies
  while a 1.5 kDa + 1.4 kDa pair does not, so the two rank in the *opposite* order to how they
  qualify.

- **`pick_primary_accession` replaces `accessions[0]`** in Step 3. The old code could key an
  entity by a `PRO_*` chain-feature ID, which no UniProt endpoint resolves. The new function takes
  the **first real accession in the order the source gave** and skips feature IDs wherever they
  sit. (An earlier revision of this entry sorted first; that was wrong and is corrected under
  *Fixed — found in the 2026-11-13 re-run*.)

### Fixed

- **`entity_weight_numeric` returns `None`, not `0.0`, for an unreadable weight.** Under the
  symmetric floor the two were equivalent; under the asymmetric floor `0.0` would be reported as
  `below_floor`, asserting that a weight nobody could read is a weight below 300 Da.
- **The weight coercion no longer crashes on a dict, set or multi-element list.**
  `pd.to_numeric({})` *raises* `ValueError` rather than coercing, and returns an array for a
  multi-element list whose `pd.isna` is then ambiguous in a boolean context — either would have
  taken down Step 2 on one malformed entity.
- **The site extractors read the weight map with `isinstance`, not `or {}`.** These frames are
  built by `pd.concat` over the three modality pickles, and pandas fills a column absent from one
  of them with `NaN`; `NaN or {}` evaluates to `NaN`, so `.items()` raised and killed the whole
  extraction on one legacy row. This is §16 Gotcha 18, and it was caught by *executing* the
  patched extractor rather than parsing it.
- **`external_validation.ipynb` §7 derives the weight of the heaviest bridging compound from
  `valid_ligand_id_to_weight`** when the frame has no `compound_weight` column. The earlier
  fallback pointed at a column that does not exist, which left the 600–1700 Da overlap zone empty
  and the section reporting nothing — a silent zero rather than an error.
- **`moa_classifier.validate_against_labels` lists the disagreement columns that exist** instead
  of requiring `moa_evidence`.

### Changed — one release setting, a cache for every PDB-reading step

- **`PDB_RELEASE_DATE` and `FORCE_REFETCH` are set once**, in a *Pipeline settings* cell at the top
  of `ProxiPDB_pipeline.ipynb`. They replace `FORCE_STEP1_REFETCH`, the Step 1 date, and the
  release date Step 5.6 derived from the clock (which could disagree with `SNAPSHOT.json`).
  `SNAPSHOT.json` now records the setting.
- **Every step that reads from the PDB has a release-keyed cache**, `outputs/<stem>_<release>.pkl`:
  Step 1 (`pdb_data`), 2b (`assembly_membership_cache`), **4 (`step4_binding_sites`)**, 5.1
  (`ligand_frequency`), 5.5 (`bm_interactions`), 5.5b (`ccd_bond_graph_cache`), 5.6
  (`compound_annotation_cache`), 5.7 (`pisa_interfaces`) and 5.8 (`conservation`). A rerun reuses
  what is unchanged; `FORCE_REFETCH = True` retrieves everything.
- **A cached value is reused only while the inputs it was computed from are unchanged** (a
  fingerprint per entry), so changing an upstream filter retrieves the affected entries again.
  **A failed request is never cached**: a timeout looks like an empty answer, and storing it would
  make a network blip permanent. The settings cell warns for a date that is not a Wednesday, lies
  after the latest release, or is older than it with no cache on disk (PDBe serves only the
  current release, so fresh data under an older date would be mislabelled).
- New `scripts/release_cache.py`, `tests/test_release_cache.py`. Step 4's worker is now positional
  so it can run on the subset of entries without a cache entry.
- Step 5.6c's numbering cache stays unversioned because the analysis notebooks read it; it honours
  `FORCE_REFETCH`. UniProt requests are not covered by the release setting.

### Changed — the 600 Da boundary

- **The glue / potential-PROTAC boundary moves from 700 Da to 600 Da**: `df_mglue` 150–600 Da,
  `df_protac` 600–1700 Da. The smallest known bivalent PROTAC is about 650 Da, so
  700 Da sat inside the range where bivalent molecules exist.
- **Step 5.5b's size prior is a setting**, `MOA_SIZE_EXCLUSION_DA` (default 600, strict `<`). The
  rule text, the classifier and the weight-band cross-tabulation report the value in use, and
  Step 6.1 warns if it differs from the subset boundary.
- **Names**: the bivalent frames keep their v1.1 names (`df_protac` in memory, `df_bivalent` and
  `df_protac_ubipathway` on disk, `df_strong_protac_rescued`); the threshold `protac_range` is
  replaced by `large_compound_range`. An intermediate v1.2 build called them `df_potential_*`; that
  was reverted (next section). The six analysis notebooks were patched (`patch_analysis_v12b.py`).
- `SNAPSHOT.json` gains `weight_bands_da` and `moa_size_exclusion_da`.

### Changed — "potential" dropped from the Step 6.1 names

- `df_potential_bivalent.csv/.pkl` → `df_bivalent.csv/.pkl`, `df_potential_protac_ubipathway.csv/.pkl`
  → `df_protac_ubipathway.csv/.pkl`, in-memory `df_potential_protac` → `df_protac`,
  `df_strong_potential_protac_rescued` → `df_strong_protac_rescued`. These are the v1.1 names.
  The code, the six analysis notebooks, `scripts/modality_sets.py`, the tests and the
  documentation were changed (`rename_potential_v13.py`, `apply_doc_edits_v12e.py`).
- **Same names, different content.** Because the names are those of v1.1, a leftover v1.1 file is
  indistinguishable by name. `load_modality_frames` now requires the columns `moa_call` and
  `size_excluded_bivalency` in every frame and raises otherwise; `external_validation` and
  `keyword_search_comparison` skip a frame without `moa_call`.
- Old `df_potential_*` files from the intermediate build are no longer read; delete them.
- `keyword_search_comparison`: the helper `load_union_if_exists` had been inserted five times into
  one cell by a non-idempotent patch step; one definition remains, and the step is now idempotent.

### Changed — the mechanism call is made for every molecule

This supersedes the size-prior rows of the Step 5.5b table above.

- **`moa_call` is `glue_like` / `bivalent_like` / `ambiguous` for every entry**, small or large.
  Before, every compound under 600 Da was *called* `size_excluded_bivalency` and had no
  glue-or-bivalent assessment. Now the contact rules (G1–G3, B1, the secondary vote) are applied to
  all bridging compounds and the molecular weight does not enter the call.
- **`size_excluded_bivalency` is a true/false column** (entry `True` only if every bridging compound
  is lighter than `MOA_SIZE_EXCLUSION_DA`, default 600 Da; an unknown weight counts as not small).
  It is no longer a value of `moa_call`, and `moa_basis` no longer has `size_prior`. Code comparing
  with either old value now selects nothing.
- **The label is a validation check.** A size-excluded compound is expected to be `glue_like`. Step
  5.5b prints `size_excluded_bivalency × moa_call` and `× moa_basis`; the analysis notebook lists the
  exceptions (see below).
- **Entry call from a pool.** The entry call is decided among the bound molecules that are not
  size-excluded (all of them if every one is): decided calls only, `atom_geometry` over
  `secondary_evidence`, then more touched ligand atoms, then the lower `bm_id`.
  `moa_bm_disagreement` looks at the whole entry. A small fragment cannot outvote a decided large
  compound.
- **No additional API calls.** Contacts and bond graphs were already fetched for every bridging
  compound; the rule evaluation is local (about 1.3 s per 20,000 bound molecules).
- The Step 5.5b markdown now states exactly how each label is attributed, in the order the code
  applies the rules, with every threshold, the entry-level rule and the column meanings. A test
  checks that the cell names every rule, criterion, call, basis and threshold of the code.
- `moa_classifier.validate_against_labels` reports agreement for compounds below the size boundary
  separately (`below_size_zone`).

### Changed — final subsets of Step 6.1

| Before | Now |
|---|---|
| `df_mglue` (150–600 Da) | `df_small_glues` — same content, every `moa_call` kept |
| — | `df_large_glues` — 600–1700 Da, `moa_call == glue_like`, not size-excluded |
| `df_bivalent` (all 600–1700 Da) | `df_bivalent` — 600–1700 Da, `moa_call` `bivalent_like` or `ambiguous`, not size-excluded |
| `df_mhook` | unchanged (the covalent bond is the criterion) |

- Each has a `*_ubipathway` variant (`df_protac_ubipathway` for the bivalent set).
- `ambiguous` stays on the bivalent side. The sets can overlap (an entry with a small and a large
  compound); the union of the large glues and the bivalent set equals the former 600–1700 Da set.
- `mglue_range` / `protac_range` become `small_glue_range` / `large_compound_range`
  (`scripts/notebook_helpers.py`, Step 6.1); `df_strong_protac_rescued` becomes
  `df_strong_large_rescued`. `SNAPSHOT.json` `weight_bands_da` has `small_glues`, `large_compounds`
  and `mhook`.
- **File names:** `df_bivalent.pkl` and `df_protac_ubipathway.pkl` hold the mechanism-restricted
  set under the names they had in v1.1 (see the next section for the consequence).

### Changed — analysis notebooks

- New `scripts/modality_sets.py`: all four notebooks that work on modality frames load them with
  `load_modality_frames`, so *Molecular Glue* means the same thing everywhere (small ∪ large, with
  `glue_size_class`), *PROTAC* is the bivalent set, *Molecular Hook* is unchanged.
  `external_validation` and `keyword_search_comparison` read the same files through their file
  lists.
- **`dataset_analysis.ipynb` §2b (new)** — the mechanism call and the subsets: the call per set, the
  validation `size_excluded_bivalency × moa_call` with the exceptions listed per bound molecule (CCD
  code, PDB ID), and **the compounds (CCD codes) that act under different `moa_call` labels, with
  the PDB IDs per label**, over all three labels and over the two decided ones, and the structures in
  which one entry holds the same CCD under two calls. New `scripts/moa_analysis.py` and its tests.
- `binding_site_analysis`, `ubiquitination_analysis` and `small_molecule_compound_analysis` read the
  new frames; interpretation text that depended on the weight split was rewritten, and numbers
  typed into markdown text that will change on a re-run carry a notice rather than a new value.
  `external_validation` §7 and `keyword_search_comparison` use the new vocabulary.
- **The saved outputs of the six notebooks are stale** until they are re-run; each opens with a
  banner saying so. Per-modality counts, medians and the clustered statistics change, because the
  PROTAC modality no longer contains large `glue_like` compounds and now contains `ambiguous` ones.

### Added — cache diagnostics, checkpointing and the UniProt names file

- **Every release cache says what it found.** `ReleaseCache.describe()` reports entries loaded,
  `FORCE_REFETCH`, an unreadable file (with the error), a file that is not a release cache, a file
  written for another release, or no file (listing the files for other releases that exist). The
  retrieval summary gains `n_changed` (cached, but computed from other inputs). This was prompted by
  a run that reported `0 entries from cache` for Step 4 and for the ligand frequencies with files of
  the right name on disk; the output does not show which cause applied, and the new lines will.
- **Checkpointing.** Steps 4 and 5.5 retrieve in chunks of 1,000 entries and write the cache after
  each chunk, so an interrupted run resumes.
- **UniProt entry names are kept in `outputs/uniprot_entry_names.pkl`** (Step 5.3,
  `scripts/uniprot_names.py`). A rerun requests only the accessions missing from the file; only names
  UniProt returned are stored; the file is not tied to a PDB release.
- New tests: `test_uniprot_names.py`, additions to `test_release_cache.py`,
  `test_moa_classifier.py` (new semantics) and `test_moa_analysis.py`.

### Fixed — Step 5.5 contact mapping used the wrong chain IDs

On the first full v1.2 build 48,369 of 106,153 bound-molecule profiles (46%) had no protein
contact mapped to an entity. `bound_molecule_interactions` reports **author** chain IDs; Step 5.5
looked them up in a map of **label** IDs (`struct_asym_id`), so every chain whose two IDs differ
was lost, and Step 5.5b called those profiles `no_ligand_atoms`.

- **Step 1 retrieves the author chain ID.** The Solr field `chain_id` (mmCIF `auth_asym_id`) is
  requested next to `struct_asym_id` and stored as `auth_asym_id` on every entity record. No
  additional request is made. A Step 1 cache written earlier lacks the field and stops with an error
  asking for one `FORCE_REFETCH = True` run.
- **Two entity maps in Step 3.** `protein_entity_to_chains_all` and `…_valid_int_only` are renamed
  `protein_entity_to_struct_chains_*` (label IDs) and joined by `protein_entity_to_author_chains_*`
  (author IDs), with the same entities and filtering.
- **Step 5.5 matches author IDs.** The `bm_interactions` cache fingerprint uses the author map. The
  check cell prints example unmatched chains next to the registered author chains.
- **Step 5.7 PISA keeps label IDs** (`protein_entity_to_struct_chains_valid_int_only`), as PISA
  reports them. `scripts/pdbe_pisa_data_retrieval.py` still defaults `entity_chains_col` to the old
  name in three places; the notebook passes the new name explicitly, and the defaults should be
  changed to match.
- **Analysis notebooks, `notebook_helpers.ENTITY_KEYED_COLUMNS` and the patch scripts** read the
  renamed columns. Per-site `chain_ids` still come from the label map.
- **Symmetry-copy chain IDs.** After the author-ID change the profiles without a mapped contact fell
  from 48,369 to 18,160 (of 106,191). The rest named chains like `B_2`, a symmetry copy of chain
  `B`. `resolve_contact_chain` tries the exact ID, then removes a trailing `_<digits>`. The Step 5.5
  cache fingerprint now includes `BM_PARSER_VERSION`, so profiles parsed before this change are
  retrieved again.
- **To apply:** `FORCE_REFETCH = True` once, then re-run Steps 2 to 5. The Step 5.5 check cell shows
  whether any chain IDs are still unmatched.

### Changed — notebook documentation

- **The pipeline notebook's markdown and comments describe current behaviour only.** Version
  history, "new in" labels and references into `assumptions.md` were removed from the markdown
  cells, code comments and docstrings of `ProxiPDB_pipeline.ipynb`; that information lives in this
  file and in git history. Code logic is unchanged (checked by comparing the syntax trees of the
  old and new cells, ignoring string literals and docstrings).
- **Step 1, Step 2 and Step 2b documentation rewritten for the scope the code applies**: the
  optional `assembly_form` / protein–protein retrieval clauses, the asymmetric weight floor, the
  accession filter, mutual PPI as a recorded and optional condition, `pair_provenance`, and
  assembly co-membership with its keep-on-unknown policy.
- **The mechanism step is now Step 5.5b** (it was drafted as Step 5.9, after the PISA and
  conservation frames had been written, so those files and the first save of `df_final_all` did not
  contain the `moa_*` columns). Its markdown states the exact rules, thresholds and column
  semantics; a unit test checks that every rule, criterion, call, basis and threshold of the code
  is named in that cell, so the documentation cannot drift from the code.
- **"Output File Reference" and the Database Application Guide** now document `pair_provenance`,
  the `moa_*` columns, `by_entity_ligand_atoms`, the UniProt-numbered residue columns and the
  peptide-partner columns, give the step of origin for each, and correct two stale statements (the
  PISA and conservation frames were listed under each other's step numbers, and the compound
  tables were attributed to Step 5.5 instead of 5.6).

### Fixed — found in the 2026-11-13 re-run

- **`pick_primary_accession` no longer sorts.** UniProt and the PDB index list an entity's primary
  accession first; sorting before the pick keyed a multi-accession entity by the lowest-sorting
  accession instead. The pick is now the first real accession in source order (isoforms returned as
  written, feature IDs skipped, only a `set` is sorted). The accession lists reach Step 3 in Solr
  order — Steps 1 and 2 were checked and do not reorder. **Steps 3 onward must be re-run** to apply
  it; a build from the sorted revision can differ for entities with more than one real accession.
  `tests/test_partner_scope.py` replaces the order-independence test with order-preservation tests.
- New `tests/test_uniprot_numbering.py` (14 tests: 429 retry, refused vs unavailable, Retry-After, circuit
  breaker, retry rounds, no empty map cached, stale-map drop, atomic save) and `tests/test_compound_cache.py`
  (4 tests). Suite: 284 passed (285 after the 2026-11-15 empty-map tests).
- **Step 5.6b caches ClassyFire answers** in `outputs/classyfire_cache.pkl` (keyed by InChIKey, not
  by release; `ok` and 404 stored, failures never). A re-run asks only for unseen InChIKeys, and a
  first run is seeded from the previous `compound_ligand_class.pkl`.
- **Step 5.6c / `uniprot_numbering.py`: HTTP 429 is a refusal, not "no sequence".** The bridge put
  a 429'd accession into `_failed_fetch`, which `prefetch()` then skips, so the accession was never
  asked for again; in the re-run 2,189 of 2,306 requests ended that way, 98.9% of sites were
  unconvertible and every UniProt-frame result downstream was empty, with no error. Now: a real
  answer (404...) is permanent; no answer (429, 5xx, timeout) is retried with `Retry-After`-aware
  back-off, slows the run after a 429, ends a pass after `circuit_breaker` unanswered requests in a
  row, and is asked for again by `prefetch(..., retry_rounds=N)`, which returns
  `{requested, held, unavailable, pending, n_fetched}`. Step 5.6c stops, before the maps are built,
  if more than 1% of accessions are still unanswered, and stops before re-saving `df_final_all` if
  fewer than 50% of sites convert (`ALLOW_LOW_NUMBERING_COVERAGE` overrides).
- **`NumberingBridge` no longer caches an empty map while its sequence is missing**, and repairs a
  cache written by the old code on load (an empty map whose sequence is now held is dropped and
  rebuilt locally). That bug is why a cache of 5,028 sequences produced 159 usable maps. `save()` is
  atomic; `summarise_audit` no longer prints an empty worst-proteins table when `protein_name` is null.
- **Step 5.6 reuses this release's compound answers** (`compound_cache.fetch_all_compound_annotations(
  reuse_cached=True)`, enabled by `COMPOUND_REUSE_CACHE`). An `ok` or `not_found` already cached for the
  same `BUILD_ID` is not requested again; only errors and new compounds are. Previously the cache
  was a fallback only, and all 11,760 requests were repeated on every run.
- **Three analysis cells failed on an empty or partial frame** (all consequences of the numbering
  failure, but each should have degraded gracefully): `binding_site_analysis` §12
  (`KeyError: 'n_never_observed'`), `ubiquitination_analysis` stacked bar (`KeyError: 'target'`),
  `small_molecule_compound_analysis` interaction-type error bars (`KeyError: 'HALOGENPI'` — a type
  absent from one modality's detail table; a genuine, independent defect).
- `external_validation`: the evidence-count line described the floor as "> 2000 Da both partners";
  v1.2's floor is asymmetric.
- Step 6.1 print no longer says "potential bivalent / PROTAC" beside `df_bivalent`.

### Fixed — found in the 2026-11-15 re-run

Seven notebooks were re-run on the 2026-11-11 build (10,793 validated entries). Outputs were
re-checked line by line; the items below are what that check changed. Nothing was run against live
services in this review: the fixes are verified by the unit suite (285 passed) and by stand-in
harnesses, so the first real run is the test.

- **Numbering cache: empty maps are never kept.** The earlier repair dropped an empty map only when its
  sequence was now held; a sequence that arrives *after* the map was built (a retried accession)
  still left a stale `{}` that survived a reload and was returned instead of rebuilt. That is why
  Step 5.6c in the supplied run audited 174,288 sites with 27.4% unavailable and converted only 72.3%
  of `df_final_all` (185,140 / 255,994). `_load` now drops **every** empty map (rebuilt on demand,
  local CPU only) and `save()` never writes one. Two new tests; the suite is 285. **Overwrite
  `scripts/uniprot_numbering.py` and re-run Step 5.6c onward**; the whole-database UniProt figures in
  that run are invalid, the binding_site numbers (built from a correct UPS-subset map) are not.
- **Step 5.6c coverage gate raised to 0.90** (`NUMBERING_MIN_CONVERTED`; 0.50 had let a 72% build
  through). `ALLOW_LOW_NUMBERING_COVERAGE` still overrides.
- **keyword_search_comparison: the baseline did not match Step 1.** `BASE_FQ` used polymer clauses
  (`[2 TO *]`) that Step 1's `FILTERS` no longer use, so "recall of keyword X" was measured against a
  different universe than the pipeline. `BASE_FQ` now equals Step 1's clauses, and the hit cache stores
  the `BASE_FQ` it was fetched with; a cache with another or no signature is re-fetched. **Every keyword
  figure from the supplied run (hits, recall, F1, agreement) is provisional** and `external_validation`
  reads that cache, so run `keyword_search_comparison` first.
- **external_validation:** the Step 2 evidence check is judged per stage — `has_weight_qualifying_pair`
  is `None` unless a ligand-sharing protein pair exists, so a miss is no longer reported as
  "evidence absent" when the question was never reached; a duplicated "below the zone" block (five
  copies after a non-idempotent patch) was removed; the worklist is checked against the current build,
  and a worklist drawn from an older build is labelled as such (the supplied one is from v1.1:
  strata 7,912 / 159 / 117 / 46). **Precision figures describe that older build.**
- **binding_site_analysis: v1.1 statistical narrative removed.** Markdown and code comments still said
  interface area was null for every pair and that H-bond asymmetry was "the ONLY modality difference
  that survives". The v1.2 clustered output differs: interface area is significant for both hook
  comparisons (glue vs hook p_adj 0.017, PROTAC vs hook 0.014; glue vs PROTAC null), and H-bond
  asymmetry is significant for all three pairs. The text now points to the printed clustered tables;
  the Fig 3C title and the Fig 4E annotation are computed from `res_area` / `res_asym`; hard-coded
  contact rates (98.8 / 97.5%) are gone.
- **dataset_analysis:** stale hard-coded counts replaced; the Key Takeaways no longer call RASK / PIN1 /
  PPIA "E3 ligases". Step 5.4 now prints which watch-listed non-E3 proteins the UPS query admitted.
- **Open, not fixed** (decisions for the maintainer): the UPS set is a broad UniProt annotation, not an
  E3 list, and many UPS hooks rest on KRAS / prenyltransferase proteins (`dataset_numbers.md` §0c);
  the MoA rule has low sensitivity for curated PROTACs; the precision sample needs a re-draw and a new
  hand adjudication; eight PDBe `interactions` requests fail persistently; two accessions (I7MLU7,
  Q239R1) return HTTP 200 with no sequence; the PISA direct/weak call is dominated by the p-value cut.
- **`dataset_numbers.md` rewritten for the 2026-11-11 build** (v1.2.0), with the provisional items
  listed in its §14.

### Changed — found in the 2026-11-15 re-run (reviewed 2026-11-16)

- **New geometry rule B2 in the mechanism call.** Complexes in the PROTAC set were being called
  `ambiguous` / `inconclusive` although they showed two separable patches, because the second protein
  also touched one or two atoms of the first protein's patch (a contact that exists only because the
  proteins are brought together). B1 requires every shared atom to lie on the connection between the
  patches, so one graze elsewhere vetoed it. **B2** accepts up to `MAX_STRAY_SHARED = 2` shared atoms
  (at most `STRAY_SHARED_MAX_FRAC = 34%` of the smaller patch) provided each is on the connection or
  within `NEIGHBOUR_MAX_BONDS` (2) bonds of one own patch. Everything else B1 asks is unchanged (≥ 3
  own atoms each, patches ≥ 4 bonds apart). A shared atom out on a side branch, or three or more shared
  atoms, still blocks the call; B2 needs the bond graph and abstains without one; `MAX_STRAY_SHARED = 0`
  restores the v1.2.0 rule exactly. B2 never fires with B1 or G1–G3 (randomised test), and its calls
  carry `rule == "B2"`, counted in the Step 5.5b report ("Geometry rule that decided the entry call").
  **The numbers move on re-run:** entries that were `inconclusive` can become `bivalent_like`, and so
  can entries that secondary evidence had called `glue_like`, because geometry outranks the vote.
  Re-run from Step 5.5b (local, cached) and read the B2 count before quoting any PROTAC figure.
- **`moa_evidence` of an inconclusive entry now shows the numbers the geometry rules saw** (own atoms,
  shared atoms and share, bonds between the patches, shared on connection / placed), so a near miss can
  be read without recomputing it.
- **`keyword_search_comparison` no longer exhausts memory.** With the baseline now equal to Step 1's
  window the structural query returns 157,327 entries, and holding that many full Solr documents
  (several hundred fields each) ended the WSL session at 95,000. The query now requests only
  `pdb_id` (baseline) or `pdb_id,title,citation_title` (keywords), pages in 2,000, and reduces each
  page to those fields as it arrives. The cache layout read by `external_validation` is unchanged.
- **`external_validation`: the mechanism-of-action section moves to §7.** It had been appended after
  the precision section as a second "§8". It scores a pipeline output against external curation using
  the sources loaded in §3, so it now follows the keyword baseline and precedes the summary: §7
  mechanism call, §8 summary and conclusions, §9 precision. Documentation references are updated.
- **`external_validation`: the worklist-vs-build check used the raw subsets**, where one entry is in
  both the glue and the PROTAC set, and reported the glue stratum as 276 against the 275 the sample was
  drawn from, a false "different build" warning. It now uses the sample's own stratum assignment
  (`precision_audit.assign_strata`).
- **Confirmed by the re-run:** with the empty-map fix Step 5.6c converts 254,698 of 255,994 sites
  (99.5%) and the whole-database audit leaves 576 of 174,288 sites (0.3%) unconverted. Suite: 295.

### Compatibility

- **Re-run from Step 5.5b** to add the mechanism columns to a build whose Step 5.5 profiles
  already carry `by_entity_ligand_atoms`; Steps 5.6 onward then pick the columns up from
  `df_final`. A build without ligand atoms in its profiles must re-run Step 5.5 first.
- Every new column is **additive**. A v1.1-scope view is recoverable from a v1.2 build by
  filtering — `~has_peptide_partner`, or `pair_provenance` for the per-pair verdicts — without
  re-running.
- The analysis notebooks still run against a **pre-v1.2 pickle**: `partner_class` comes out
  `unknown`, `stratify_by_peptide_partner` passes everything through as protein–protein and warns
  that it is doing so. That is correct for a v1.1 build, where the symmetric floor made a peptide
  partner impossible, and it warns rather than passing silently because a *v1.2* build whose
  labelling step was skipped would look identical.
- **Files from a v1.1 `outputs/` folder are not read.** The unversioned caches
  (`compound_annotation_cache.pkl`, `assembly_membership_cache.pkl`, `ccd_bond_graph_cache.pkl`) are
  replaced by `<stem>_<release>.pkl`. Analysis-notebook outputs stay as saved until the notebooks are re-run.
- **`df_bivalent.*`, `df_protac_ubipathway.*` and `df_mhook*.*` of a v1.1 build have the same names as
  the v1.2 files but a different content** (700–1700 Da, no `moa_call`). They are refused by
  `scripts/modality_sets.py` and skipped, with a message, by `external_validation` and
  `keyword_search_comparison`. Step 6.1 overwrites them; otherwise delete them.
- **To adopt the mechanism call and the new subsets:** re-run from Step 5.5b (the Step 5.5 profiles
  are reused from their cache), then Step 6.1. `df_mglue*` files in `outputs/` are stale and are not
  read; `load_modality_frames` stops with a message pointing at Step 5.5b if the new files are
  absent. A `moa_call == "size_excluded_bivalency"` filter in your own code now selects nothing.
- If a `pdb_data_<release>.pkl` exists only for another date than `PDB_RELEASE_DATE`, Step 1
  retrieves again (or restore that file, or set the date to match it).

---

## v1.1.1 — 2026-10-26

Diagnostic correction and hardening. **No change to the dataset.** `SNAPSHOT.json`, the funnel, the
modality subsets and Figures 1–7 are unaffected: every change below is either downstream of the
build or a no-op on the current data. Figure 8 panel C and the §26 miss breakdown do change, because
the previous attribution was wrong.

Re-run `external_validation.ipynb` to adopt this. Re-running the pipeline is not required.

### Fixed — the miss classifier was misattributing

- **`classify_miss` reported `failed_mutual_ppi` for 177 of 178 structures that failed something
  else.** It was the largest miss class at 178/483 (36.9%). Measured offline against the Step 2
  filter: relaxing the mutual-PPI gate costs +13.5% of Step 2 entries and recovers **1** of the 178.
  **170 are rejected by Step 2's protein-weight floor**, 5 by the ligand-weight floor, 1 has fewer
  than two protein entities, and 2 pass Step 2 entirely.

  The classifier tested **neither** of Step 2's two remaining conditions — the entity-level
  ligand-sharing test, nor the 2000 Da protein-weight floor applied to both partners — so a
  structure failing either fell through to the mutual-PPI check. The two Solr fields needed to test
  them (`int_lig_entity`, `entity_weight`) were absent from `DIAG_FIELDS`.

  **Third occurrence of a mislabelled miss class from this diagnostic**, with the same symptom each
  time: a plausible-looking breakdown and no error raised. See `assumptions.md` §26a.

- **Misses are now attributed to the first pipeline stage that rejects a structure.** Step 1 had
  been tested second-to-last and Step 4 before Step 2, so an attribution supported no decision —
  relaxing a Step 4 condition cannot recover something Step 2 already discarded. New
  `PIPELINE_STAGE` declares the stage of every class, and the notebook reports grouped by stage.

- **`outside_structural_prefilter` now tests the pipeline's own Step 1 output.** It had been fed
  from `keyword_search_comparison`'s `BASE_FQ`, which differs from Step 1 `FILTERS` in at least two
  clauses (`compound_weight` 150–1700 vs 200–1700; `assembly_form` `hetero OR homo` vs `hetero`
  only). Step 1 was therefore never tested, and only 1 of 483 structures had ever been assigned to
  that class — while measurement shows all 178 `failed_mutual_ppi` structures are in fact present in
  Step 1 output. The pipeline now exports `outputs/step1_pdb_ids.json`.

- **`failed_mutual_ppi` is returned only from a per-pair test** matching Step 2. The diagnostic had
  pooled accessions across every protein entity in the entry and read `uniprot_accession`, where
  Step 2 requires a specific pair to annotate each other and reads `uniprot_id`. The pooled value is
  retained for comparison, reported as a disagreement count, and never decides a verdict.

- **A missing diagnostic field is reported, not absorbed.** New `undiagnosed_step1` /
  `undiagnosed_step2` classes, and a sanity check that warns when Step 2 evidence is absent for most
  accessions — the condition that silently produced the wrong breakdown.

### Fixed — two silent-failure paths in the pipeline

Neither had fired. Both are recorded because the failure would have been invisible.

- **`entity_weight` is coerced, not cast.** Step 2 stored
  `entity.get("entity_weight", "Unknown")` and called `float()` on it. `float("Unknown")` raises,
  and the obvious guard `float(x or 0)` does not help because a non-empty string is truthy. It had
  not fired only because every entry reaching the comparison carries a numeric weight — measured,
  all 355 protein entities across the 170 weight-floor misses are `float`. Now
  `pd.to_numeric(errors="coerce")` with an explicit `0.0` fallback, so an unknown weight cannot be
  *shown* to clear the floor. `assumptions.md` §16 Gotcha 26.

- **`molecule_type` is normalised at the point of creation.** Every other multi-valued Solr field in
  `entity_record` went through `ensure_list`; this one was stored raw, and Step 2 tests
  `== "Protein"`. The field currently arrives as a scalar string — confirmed by comparing a strict
  and a list-tolerant parse over 178 accessions, which agree exactly — but a list-valued response
  would make every protein entity vanish, drop the entry with no error, and look exactly like a real
  scope change. §16 Gotcha 22 records two prior occurrences in sibling code.

### Added

- `outputs/pdb_data_<release>.pkl` — Step 1 output cached with the PDB release stamped. Step 1 is a
  ~30k-entry Solr crawl and had no load-from-disk path, so every Step 2 experiment re-crawled and
  landed on a different release; two measurements days apart were not comparable. Also delivers
  §27a's "archive the build, not just the code".
- `outputs/step1_pdb_ids.json` — the Step 1 accession set, for the miss diagnostic.
- `outputs/external_validation_miss_summary.csv` — per-class counts with pipeline stage and roll-up.
  Figure 8 panel C now reads this instead of keeping its own class list, so the figure cannot drift
  from the module (§15a).
- **Figure S2** — the protein-entity weights of the excluded structures, with the 2 kDa floor drawn
  on. The distribution is sharply bimodal (a peptide client at a few hundred Da against a ~26 kDa
  protein), which is what makes the scope disclosure below concrete rather than abstract.
- `pair_provenance` on the Step 2 frame: per qualifying pair, the mutual-PPI verdict, the smaller
  partner's weight, and a `partner_is_peptide` flag. Verdicts kept as data rather than control flow,
  so a stricter scope is recoverable from a looser build by filtering (the v1.1.3 precedent, §25d).
  Replaces the `mutual_ppi_pairs` name, which described one of its three fields.
- Step 2 scope switches as **parameters**, defaulting to v1.1 published behaviour:
  `require_mutual_ppi`, `min_weight_both`, and the v1.2 asymmetric pair
  `min_weight_anchor` / `min_weight_partner`. They are parameters and not module globals because a
  global is read inside the function, so two calls in one process cannot compare two scopes — which
  cost two rounds of meaningless output during the assessment. The call site states the scope
  explicitly via `STEP2_SCOPE`.
- `gold_standard`: `PIPELINE_STAGE`, `NOT_A_PIPELINE_FAULT`, `SCOPE_CHOICE`,
  `miss_class_summary()`, `classify_miss(in_step1=…, require_mutual_ppi=…)`, the threshold
  constants `LIGAND_WEIGHT_FLOOR` / `LIGAND_WEIGHT_CEILING` / `PROTEIN_WEIGHT_FLOOR`, and the Solr
  helpers `entity_weight()`, `shared_ligand_entities()`, `has_weight_qualifying_pair()`,
  `mutual_ppi_pairwise()`.
- `tests/test_gold_standard_miss_classes.py` — 27 tests. Each pins a defect that was silent,
  including the load-bearing one: a structure failing both the weight floor and mutual PPI must be
  attributed to the weight floor.

### Disclosed — a scope boundary, not a detection failure

The database contains **no 14-3-3 molecular glue complex and no auxin/TIR1 structure**: the two
canonical natural molecular glues. Both are excluded by Step 2's 2 kDa protein-weight floor, which
applies to *both* partners and so rejects glue complexes whose client is a peptide — 14-3-3σ with a
client phosphopeptide stabilised by fusicoccin or cotylenin A, and auxin bridging SCF-TIR1 to an
Aux/IAA degron peptide.

The 170 affected curated structures decluster to **14 independent systems, 12 of them 14-3-3**, and
two systems account for 132 of the structures — so any statement about what relaxing the floor would
"add" must be made on the independent-system unit (§25b), not per structure. The instance-level
bridging validation that defines the resource is not involved.

Added to the manuscript Limitations. The fix — an *asymmetric* floor requiring one partner above
2 kDa rather than both — is scoped in `claude/v1.2_design_notes.md` §2.1, together with the
independent finding that `mglue_range`'s 200 Da lower bound would exclude auxin (175 Da) even if the
protein floor were relaxed.

### Documentation

- `assumptions.md` **§26a** replaces the recommendation that relaxing the mutual-PPI requirement was
  "the first thing to test", records the measurements and the four classifier defects, and states
  what the corrected breakdown does and does not change. The roll-up is robust — the 178
  redistribute almost entirely *within* the scope-choice bucket — so the stage breakdown must be
  quoted rather than the roll-up alone, or a reader sees an unchanged percentage and reasonably
  concludes nothing happened.
- §10 annotates the protein-weight floor as the largest single recall cost, and the `mglue_range`
  lower bound as inconsistent with the 150 Da floor used upstream.
- §16 gains Gotchas 26 (the string-sentinel `float()` trap) and 27 (out-of-order stage testing).
- The pre-correction miss table in §26 is flagged as retained for provenance only.

---

## v1.1.0 — 2026-10-21

The release that made the project's claims survive scrutiny. Four changes drove it: the unit of
statistical observation, the numbering frames, the scope of "designed chemistry", and the move from
recall-only to recall **and** precision validation.

### Breaking schema changes

**A v1.0 build cannot be read with this code, and there is no migration shim.** A rename would not
recompute, and every v1.1 result depends on recomputed annotation, so a v1.0 output should be
rebuilt rather than translated. If you hold one, re-run the pipeline.

- **`interaction_type` → `bridging_topology`** on `df_final_all` (`ternary_3body` /
  `higher_order_Nbody`). `interaction_type` still exists on `df_compound_interactions` and inside
  `bm_interaction_profile`, where it means an atomic contact type. The rename exists so the two can
  no longer be confused.
- **Every position-bearing column now names its numbering frame** with an explicit suffix:
  `_entityseq` (entity-sequence position, what the pipeline produces), `_uniprot` (UniProt
  canonical), `_author` (coordinate numbering). Previously all three were bare integers.
  `sequence` → `sequence_construct` for the same reason — it is the crystallised construct, not the
  canonical sequence. A count is not a position, so `residue_count` keeps its name.
- `pisa_data["ip_residues_by_entity"]` → `…_entityseq`.

### Statistics — the independent unit of observation

- **New `scripts/cluster_stats.py`.** The independent unit is one **(E3, target) system**, not one
  deposited structure. 322 UPS entries reduce to **90 systems** (3.58 entries per system), so a
  per-entry test treats a congeneric CRBN series as 20 independent observations.
- Mann–Whitney U with rank-biserial *r*, Benjamini–Hochberg **within a declared
  `ComparisonFamily`**, Wilcoxon signed-rank for paired designs, and a cluster-level permutation
  test as an independent check.
- Every reported comparison in `binding_site_analysis.ipynb` goes through it. The per-entry result
  is returned alongside, labelled *"inflated; do not quote"*, so the size of the inflation stays
  visible.
- **This reclassified a headline result.** Interface area, glue vs PROTAC, went from
  r = 0.28, p = 8.3 × 10⁻⁵ per entry to r = 0.18, p_adj = 0.26 (permutation p = 0.17) — **null**.
  The H-bond asymmetry results and the UPS-vs-target hydrophobicity difference survive.
- All comparisons are exported to `outputs/binding_site_clustered_statistics.csv`.

### Validation — precision as well as recall

- **New `scripts/precision_audit.py`** and a hand-adjudication workflow: stratified sampling with
  equal allocation across strata, population reweighting, Wilson score intervals, and a worklist
  the curator fills in by hand.
- The first audit (100 sampled hits, 61 TP / 25 FP / 14 unsure) is scored under **both** readings
  of what the database is for, because they give very different answers:

  | Stratum | Structural precision | Induced-proximity precision |
  |---|---|---|
  | Broad set | 91.7% | 8.3% |
  | Molecular glues | 95.2% | 95.2% |
  | PROTACs | 100% | 100% |
  | Covalent hooks | 93.8% | 87.5% |
  | **Weighted** | **91.9%** | **11.8%** |

  The gap is entirely the promiscuous-cofactor background in the broad set: 21 of the 25 false
  positives are `cofactor_ride_along`, 20 of them in the broad set. The modality subsets are 87–100% under either
  reading. `score_precision(worklist, scope=…)` selects the reading.
- **New `scripts/gold_standard.py`** and `notebooks/external_validation.ipynb`: recall against
  TPDdb and PROTAC-DB 3.0 with a **per-miss diagnosis**. Only 8 misses (1.7%) are unexplained.

  > **Superseded by v1.1.1.** This release reported `failed_mutual_ppi` as the dominant miss class
  > at 178/483 (36.9%), and read that as implicating the same Step 2 annotation behind the
  > non-monotonic build. **The attribution was wrong**: the classifier tested neither of Step 2's
  > two remaining conditions, and 170 of those 178 are protein-weight-floor failures. Relaxing the
  > mutual-PPI gate recovers 1 of them. See §26a of `assumptions.md`. The recall figures in §3 and
  > §4 of that notebook were never affected, being computed offline from the gold files.

### Designed-chemistry scope

- **New `scripts/designed_chemistry.py`.** The scope rule is now three terms —
  chemical class ∪ PDB frequency > 60 ∪ **SMARTS substructure** (prenyl, polyene, tetrapyrrole).
  The substructure term excludes **106 compounds no other term catches**: farnesyl is both
  unclassified by ClassyFire and rare in the PDB, so neither original term saw it.
- Applied once in pipeline **Step 5.6d** and written to
  `outputs/compound_designed_chemistry.{csv,pkl}` plus a quotable
  `compound_designed_chemistry_rule.json`, so the compound and dataset notebooks cannot disagree.
- Degrades to two terms without RDKit and records `substructure_term_applied: false`, so such a
  build is identifiable rather than silently different.

### Numbering frames shipped upstream

- Pipeline **Step 5.6c** now writes `residues_involvement_uniprot` onto `df_final` beside
  `residues_involvement_entityseq`, with a per-site provenance column and an unmapped count. No
  downstream conversion step is needed. 210,024 sites, **209,054 converted (99.5%)**; 8,800
  positions have no canonical counterpart.
- **An unconvertible site is an empty list, never an approximate position.** Read
  `residues_involvement_uniprot_provenance` before treating empty as "no contacts here".
- Construct offsets across the whole database run from −819 to +6,826 (median 0); 57.2% of entities
  need no shift at all, which is why the bare-integer schema went unnoticed for so long.

### PISA mechanism classification

- **New `mechanism_sensitivity()`** and `format_sensitivity()` in
  `scripts/pdbe_pisa_data_retrieval.py` — re-runs `classify_mechanism()` across a threshold grid
  locally, with no re-fetch.
- The result changed how the mechanism call is reported. At the default
  (`min_area=200, max_p_value=0.5`) 59.3% of interfaces are called *direct*; at p ≤ 0.10 this falls
  to 2.2%, and at p ≤ 0.05 to 0.0%. Tightening the p-value cut costs 58.0 points, tightening area
  costs 5.7. **The p-value cut does essentially all of the classification**, and essentially nothing
  in the dataset reaches p ≤ 0.1.
- So the direct/weak split is reported as **area-based**, with the significance cut disclosed as
  non-discriminating. The threshold-free **contact-presence** claim is unaffected: glue 98.8%,
  hook 100.0%, PROTAC 97.4%.

### Compound-endpoint stability

- **New `scripts/compound_cache.py`**: a retry adapter, a per-fetch status distinguishing a timeout
  from a 404, a retry sweep over failures, and a persistent cache.
- This fixed what had been recorded as PDBe instability and was not. `compound/summary` coverage had
  gone 2,425/2,425 → 1,691/2,425 with no code change; the cause was our own fetcher — no retry
  adapter, a 15 s timeout over ~9,700 requests, and `None` returned identically for a timeout and a
  404. Coverage is back to **2,425/2,425 (100%)**.
- Quote `frac_covered_of_answered` when comparing coverage across builds.

### Figures

- **New supplementary figure S1**: per-entry and per-system effect size side by side for each of the
  three families of comparisons — the pseudo-replication argument in one exhibit.
- New asymmetry panel on Figure 4; font sizes raised in Figures 4 and 6.
- Shared style in `scripts/plot_style.py` applied across all notebooks.

### Other

- Main notebook renamed to `notebooks/ProxiPDB_pipeline.ipynb`.
- Every notebook's import cell adds the repo root to `sys.path` and creates `outputs/`, so a fresh
  clone no longer fails on the first write.
- `scripts/notebook_helpers.py` extracts the pure-logic filtering helpers that were defined inside
  notebook cells, so Step 6.1 no longer depends on having executed Step 5.5 in the same kernel.
- Test suite rebuilt rather than grown: **157 tests** (225 cases with parametrisation), ~30 s,
  zero network calls. It peaked at 477 during development and was cut back to what earns its
  keep — see `assumptions.md` §20 for the criterion.
- Dependencies added: `scipy`, `rdkit` (optional), `openpyxl`.
- Documentation restructured into four root-level files: a concise user-facing `README.md`, this
  changelog, `PIPELINE_NOTES.md` for pipeline internals, the known instabilities and the
  release-build procedure, and `assumptions.md` as the technical reference. The manuscript, the
  dataset-numbers record and the deposit guide are working documents kept outside the repository.
- Removed `scripts/schema_migration.py` and its tests. The v1.0 → v1.1 shim had no users: v1.0 was
  never publicly deposited, on a v1.1 build every one of its functions was a no-op, and its
  mixed-build guard was never wired into any notebook.

---

## v1.0.0 — 2026-10-07

First complete build.

- Six-step pipeline: PDBe Solr search → coarse complex filtering → entity and ligand mapping →
  **instance-level binding-site validation** → enrichment → modality subsets.
- The decisive check is Step 4: the PDBe Graph API confirms that the *same bound-molecule instance*
  contacts two or more distinct protein entities. Metadata alone cannot make that call.
- Modality subsets by molecular weight (glues 200–700 Da, bivalent 700–1700 Da, hooks 200–1700 Da
  with a covalent protein–ligand bond), each with a UPS-pathway-filtered variant.
- Enrichment: UniProt mapping, ligand properties and PDB prevalence, P1/P2 role assignment,
  bound-molecule interaction profiles, six compound lookup tables, chemical class, PISA interfaces,
  evolutionary conservation.
- Analysis notebooks for dataset statistics, compound chemistry, binding sites, ubiquitination-site
  accessibility, and a keyword-search benchmark.
- 142 unit tests, no network calls.

---

## Known behaviour that is not a bug

**The build is not monotonic in PDB growth.** The 2026-10-14 build has 8,234 validated entries; the
2026-10-07 build had 9,265 — the dataset shrank 11% as the PDB grew. Step 1 *grew* (30,120 → 30,160
candidates); the loss is at Step 2, whose filter cell is byte-identical between the two builds. PDBe
recomputes the mutual-PPI and interaction annotations Step 2 reads. Quote a build from
`SNAPSHOT.json`; a smaller result on a later release is not a regression. Detail in
`PIPELINE_NOTES.md`.

> This remains the correct explanation for the **build-size** contraction, which is a Step 2
> *pass-rate* effect. It is a separate question from the gold-standard miss attribution corrected in
> v1.1.1: the mutual-PPI annotation does move the Step 2 pass rate between releases, but it is not
> what excludes the curated structures the miss analysis was pointing at. Caching Step 1 output
> (v1.1.1) makes the two separable, because a release can now be held fixed while a threshold is
> varied.
