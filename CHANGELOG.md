# Changelog

All notable changes to ProxiPDB. Dataset counts refer to a **build**, not to "the PDB" — a build
is identified by its PDB release date and its numbers live in `outputs/SNAPSHOT.json`.

Version numbers apply to the **code and schema**. A rebuild on a later PDB release with unchanged
code is a new build, not a new version.

---
## v1.4.0 — 2026-12-09 — browse layer

### Added — a read-only browser over the deposited build (2026-12-07)

`scripts/export_browser.py` exports a deposited build to `proxipdb_browse.db` (SQLite, FTS5 search, foreign keys)
and Parquet: tables `entries`, `bound_molecules`, `compounds`, `systems` and `build`, flat columns only.
`browser/metadata.yml` gives the Datasette (0.65.6) landing text, column descriptions and seven canned queries. The
browser is a view of the v1.3.0 data deposit and changes no number; the export run on the unpacked deposit matches
`outputs/` byte for byte on all 17 inputs. 9 new tests (`tests/test_export_browser.py`) check the database against
Table 1 of the manuscript and `dataset_numbers.md`, including every filter link on a query page. New dependency `pyarrow`; `pyyaml` as a dev dependency.
`assumptions.md` §46.

The browser lists the six modality subsets first (glues, bivalent molecules, hooks and their UPS-filtered sets,
read from the new table `subset_rows`, the deposited subset files as one table), then peptides and macrocycles as
bridging molecules, then queries that reproduce Table 1, Table 2 and the layer counts of Figure 7, and the two checks of the call (size-excluded
entries not called `glue_like`; same compound, different calls). The landing page
links each main result of the paper to the query that shows it and points to the full tables and the executed
notebooks of the deposit.

## v1.3.1 — 2026-12-04

Documentation only; no code change. The v1.3.0 release was tagged with the documentation of an earlier run.
This release carries the documentation of the stamped build: `dataset_numbers.md` with the named-lipid scope
(2,319 compounds in scope) and the adjudicated precision, the current `README.md`, `assumptions.md`,
`PIPELINE_NOTES.md`, `CLAUDE.md` and `CITATION.cff` with the author and DOIs. The build, its `SNAPSHOT.json` and
the data deposit are those of v1.3.0, whose commit the stamp records.

## v1.3.0 — 2026-12-04

### Changed — the scope rule excludes two lipids by name (2026-12-03)

`designed_chemistry.NAMED_LIPIDS` excludes A1JAX (a steroidal lipid at the periphery of a membrane complex, kept in
scope by the ring-bearing-terpenoid refinement) and HXG (1,2-dihexanoyl-sn-glycero-3-phosphocholine, whose tails are
below the glycerolipid family's 8 carbons), both identified in the hand adjudication of the precision sample and
checked against the CCD. New verdict column `excluded_by_named_lipid` (Step 5.6d writes it), reason `list:lipid`;
`proximity_layers` counts these compounds as endogenous lipids, not additives. 7 new tests. Three stale test files (`test_notebook_helpers.py`,
`test_gold_standard.py`, `test_pisa_sensitivity.py`) updated on 2026-12-04; the suite collects 847 tests.
`assumptions.md` §45.

**Measured** on the re-run of 2026-12-03 (stamp 14:23:35 UTC, all from cache): 2,319 of 3,000 compounds in scope
(77.3%), 681 excluded, the named-lipid list catching 2 compounds no other term catches. Designed-scope entries
3,514 (31.6%); registry tier 2,366 entries (drug tier 843, unchanged); endogenous layer 533 compounds in 5,387
entries (48.4%); designed vs endogenous unsigned H-bond asymmetry 2,278 vs 523 compounds, r = −0.034, p = 0.21;
same-compound conflicts in the scope 62 of 457 (13.6%); compound notebook 2,296 compounds, Ro5 78.6%, UPS glue
141 compounds (Ro5 77.3%). ClassyFire answered the last 2 open compounds (599 of 3,000 classified). Bound-molecule
calls 10,321 `bivalent_like` / 4,213 `ambiguous` (order-dependent, `dataset_numbers.md` §14). The funnel, the
subsets, the entry-level calls, the statistics of the modality comparisons and the precision did not change.
`dataset_numbers.md` carries every value.

### Numbers — re-run of 2026-12-03 on the build of 2026-12-02; precision adjudicated

All seven notebooks re-run from the release cache of the retrieval of 2026-12-02 (stamp 2026-12-03 09:24:58 UTC,
`pdb_release_date` 2026-12-02); every code cell ran and none raised. No count of the funnel, the subsets or the
statistics changed. ClassyFire answered 22 of the 24 compounds left open (598 of 3,000 classified; 2 without an
answer); the class tallies moved (by entry: unclassified 6,452, other 2,268) and 5SO joined the ring-bearing
terpenoids kept out of the lipid class, but the designed scope is unchanged (2,321). **Precision:** the worklist was
drawn on this build and all 100 rows adjudicated under the vocabulary of 2026-12-03 — structural 83.2% (worst case
76.6%), induced-proximity 24.0% (22.1%), designed 2.9% (2.8%), population-weighted; broad_only 82.6 / 21.7 / 0%, glue
100 / 82.6 / 78.3%, PROTAC 100% under all three, hook 91.3 / 65.2 / 65.2%. 58 designed and 6 natural-glue true
positives; 24 of the 30 induced-proximity false positives are role reasons (`dataset_numbers.md` §13c).

### Changed — precision-audit adjudication vocabulary (2026-12-03)

With natural glues in scope, a promiscuous molecule can be a genuine bridge, and the earlier vocabulary could not
record that: `cofactor_ride_along` covered both an incidental molecule and a natural glue of the same kind, so the
verdict depended on whether the adjudicator judged the molecule or the interaction. Each row is now judged in two
steps — the interaction, then whether the association depends on the ligand, one test for designed and natural
ligands — and the answers go into separate columns
(`scripts/precision_audit.py`, `VOCABULARY_VERSION = "2026-12-03"`; `assumptions.md` §29c, §29h):

- **`bridge_class`** for a true positive: `designed` or `natural_glue`.
- **`cofactor_ride_along` narrowed** to an incidental endogenous molecule in a constitutive complex. New role
  reasons **`constitutive_complex_ligand`** (its designed counterpart: an inhibitor at the tubulin, RabGGTase or HadAB
  interface, which would otherwise inflate the designed reading), **`crystallisation_additive`** (non-peptide
  additives) and **`catalytic_cosubstrate`** (co-substrates at a catalytic interface, §44). The four role reasons count
  as true positives under the structural reading (`STRUCTURAL_TP_REASONS`).
- **`unsure_reason`** (`partner_not_resolved`, `role_unclear`, `other`), as §29f recommended.
- **A third reading, `scope="designed"`**, in which a natural glue counts against designed chemistry (as does a designed
  ligand in a constitutive complex); a true positive
  without `bridge_class` is counted as designed and the number printed.
- **Consistency checks** (`check_vocabulary`): rows whose qualifier does not fit their verdict, and unrecognised
  values, are listed in the report; nothing is corrected.
- **`ensure_adjudication_columns`, `write_instructions`, `instructions_path`**: a worklist of the earlier vocabulary
  gets the new columns empty, and its instructions file is rewritten from the current vocabulary, without touching a
  verdict.

`external_validation` §9 explains the rule, adds the columns to an existing worklist (keeping a copy of it as
`precision_audit_worklist.before_vocabulary_2026-12-03.csv` and writing it back in the encoding it was read in),
rewrites the instructions, prints and saves the three readings with the vocabulary version in
`precision_audit_results.csv`, and tabulates true positives by stratum and `bridge_class`. The precision figures
quoted so far (v1.1 sample, sample of the build of 2026-11-30) are **old-rule figures**; the rows are to be revisited
under the new vocabulary before a figure is quoted. 23 new tests (`tests/test_precision_audit_vocabulary.py`; 685 in
all).

### Added — `has_peptide_partner` in `df_final_all`

Step 5.6d writes `has_peptide_partner` and `peptide_partner_entities` (an entry rests on a partner of 300–2,000 Da,
e.g. a 14-3-3 client peptide or an Aux/IAA degron) into `df_final_all`, beside `peptide_ligand`, `macrocycle_ligand`
and `registry_tier`; until now only the Step 6 subsets carried them. Same function as Step 6.1
(`partner_scope.annotate_peptide_partners`), no API call; Step 6.1 still recomputes them. The Step 5.6d and Step 6.1
documentation and the *Output File Reference* of the pipeline notebook are updated. `dataset_analysis` §2b reads the
column when present and computes it otherwise (it raised `KeyError: 'has_peptide_partner'` on 2026-12-01).
`assumptions.md` §44. **Re-run Step 5.6d** (or the pipeline from it) to add the columns to an existing build.

### Added — engagement diagnostic for adjudicated broad-set entries

A cell in `dataset_analysis` §2b prints the Step 5.5b contact descriptors (ligand atoms and residues per side, the
share of the molecule each side and either side touches) for the molecules adjudicated as peripheral lipids or as
catalytic transfer, against the same quantities per layer. On the build of 2026-12-02 no descriptor separates the
flagged lipids from the lipid family, so no filter was added (`assumptions.md` §44).

### Numbers — `dataset_numbers.md` rewritten from the build of 2026-12-02 (PDB release 2026-12-02)

All seven notebooks re-run on a fresh retrieval; every code cell ran and none raised. Step 1 **75,233**, Step 2 **13,757** (60 codes filled in 1,516
entries), Step 4 **11,121** (80.8%; 49,589 requests, all answered; 0 without a binding-site record), ≥ 2 contact
residues **7,822**. Bound molecules 114,054; bridging compounds 3,000; designed scope **2,321** (77.4%). UPS reference
set **402 entries, 115 systems** (glue 217 / 72, hook 84 / 29, PROTAC 106 / 31). Every statistic keeps its direction
and significance (H-bond asymmetry glue vs PROTAC r 0.620, p_adj 3.4 × 10⁻⁶; interface area PROTAC vs hook r −0.499,
p_adj 0.0076; glue vs hook H-bond asymmetry p_adj 0.0501, null). External recall unchanged (362 of 483). Endogenous
layer 5,381 entries (48.4%). Precision, from the sample drawn on the build of 2026-11-30 and adjudicated (98 of 100):
structural 73.7%, induced-proximity 42.8%, population-weighted.

### Added — induced proximity outside the designed scope (Figure 7)

New `scripts/proximity_layers.py` reads the Step 5.6d verdict into layers of bridging chemistry — `designed`,
`endogenous` (cofactor, lipid, glycan, tetrapyrrole, isoprenoid, metal-cluster families), `additive` (detergents,
polyethylene glycols) and `recurrent` (excluded for frequency alone; reported, not interpreted) — without changing any
verdict. `dataset_analysis.ipynb` gains §2 *Induced proximity by endogenous molecules*: entries per layer, the
endogenous layer by family and topology, the mode-of-action call per layer, the unsigned per-side H-bond asymmetry
with one median per compound and one test (designed against endogenous), the status of named natural-product glues,
and the protein–peptide entries. New Figure 7 (`fig7_beyond_ups`): designed chemistry and the registry tiers inside
and outside the UPS reference set, the same per deposition year, the endogenous families, and the asymmetry panel.
18 new tests (`tests/test_proximity_layers.py`; 662 in all). `assumptions.md` §43. **Run `dataset_analysis`** (after
§4b) to draw it; no pipeline step changes.

### Changed — Figure S1 folded into Figure 4; figures renumbered; statistics wording

Figure 4 gains panel E (observations per independent system behind each comparison of Table 3), drawn in its own
sub-figure; the Figure S1 cells are removed from `binding_site_analysis`. Renumbered: Figure 7 → 8 (numbering),
8 → 9 (ubiquitination), 9 → 10 (external validation); S2 → S1, S3 → S2, S4 → S3, S5 → S4, with the file names. The
cluster permutation test is printed as a robustness check only. **Run `binding_site_analysis`,
`small_molecule_compound_analysis`, `ubiquitination_analysis` and `external_validation`** to write the figures under
their new names; delete the old files from `outputs/figures/`.

### Numbers — `dataset_numbers.md` rewritten from the 2026-11-30 run of the 2026-11-18 build

All seven notebooks re-run with the Step 2 weight fallback and the Step 4 no-site-data rule; every code
cell ran and none raised. Step 2 passes **13,716** entries (+342; 62 codes filled in 1,524 entries),
Step 4 validates **11,055** (+217, 80.6%; 0 unanswered, 53 without a binding-site record) and **7,761**
hold ≥ 2 contact residues. Bound molecules 108,997; bridging compounds 2,980; designed scope **2,311 of
2,980** (77.6%), compound notebook 2,288. Entry calls: glue_like 10,319 (93.3%), bivalent_like 598,
ambiguous 138. Topology: 6,246 entries (56.5%) with no designed bridging molecule, natural-glue
candidates 125. Registry tier 838 / 2,374 entries. External recall **362 of 483 (74.9%)**, ≥ 2 sources
76 of 83; `shared_ligand_too_light` falls from 10 to 7. The UPS reference set is unchanged (401 entries,
115 systems), so §7 statistics and the UPS-level numbers are unchanged. Two items from this run:
ClassyFire did not answer for 31 compounds, and the small-glue subset lost 10 entries although the build
grew — neither is explained yet (`dataset_numbers.md` §14).

### Numbers — `dataset_numbers.md` rewritten from the 2026-11-27 run of the 2026-11-18 build

All seven notebooks re-run with the scope refinements and the registry tier. Structural numbers are
unchanged. Designed scope **2,296 of 2,936** CCDs (78.2%; 2,281 before the refinements); compound notebook
2,274; Ro5 78.8%, Veber 63.1%. The per-modality compound statistics now read the designed scope (glue 137,
PROTAC 83, hook 68 compounds). Registry tier: 833 entries in the drug tier, 2,364 in the registry tier.
Figures 1 and 3 redrawn from this run with unchanged counts; the Key Takeaways now count 6 of 288 recurrent
UPS compounds outside the designed scope (7 before the refinements).

### Fixed — Step 4 stopped on entries that PDBe holds no binding-site record for

After the Step 2 weight fallback, Step 4 raised on release 2026-11-18: 53 entries (0.4%) "unanswered". All 53 answer
404 for every protein entity while the molecules endpoint answers 200 — recent cryo-EM assemblies with no
binding-site record, not an outage. New `scripts/step4_outcomes.py`: an entry is `no_site_data` only when every
entity is 404 and the entry itself answers; it is not counted as missing, not cached (asked again each run), and has
its own limit (`STEP4_MAX_NO_SITE_DATA_FRAC`, 1%). A partial 404, an error or an exception stays unanswered.
`SNAPSHOT.json` gains `step4_no_site_data_entries`. 13 new tests (`assumptions.md` §42).

### Fixed — Step 2 dropped ligands whose weight the search index does not list

Step 2 read ligand weights only from the entry's `compound_id` / `compound_weight` lists and counted a ligand
absent from them as 0 Da. On release 2026-11-18, 96 codes shared by two proteins were absent in 1,699 entries,
including the curated glue of 5exa (5SO), molecular tweezers, vinorelbine and vinblastine analogues. New
`scripts/ligand_weights.py` takes the missing weights from the PDBe compound record (summary endpoint, per-release
compound cache); the index weight always wins. BIRD (`PRD_*`) codes and unknown-ligand placeholders are reported,
not filled. Step 2 prints what it filled; `SNAPSHOT.json` gains `step2_weight_fallback`. 10 new tests
(`tests/test_ligand_weights.py`). **Changes the build:** re-run from Step 2 (`assumptions.md` §41).

### Fixed — the miss diagnostic tested Step 4 on the wrong ligands, and skipped the accession test

Found by opening the re-attributed misses by hand (2026-11-28): in 3ogk, 3zvu, 4ds8, 5m36, 5m37 and 7jux the
ligand contacts one protein only, and 7qi1 has no bridging compound, yet all were `unexplained`.

- `external_validation.ipynb` `has_bridging_instance` counted **any** bound molecule contacting two protein
  entities. Step 4 counts only bound molecules of the Step 2 candidate ligands (`valid_shared_ligands`), so an
  ion or a buffer molecule could stand in for a designed ligand that touches one protein. It now takes the
  candidate ligands and tests only those, and reports the entities whose request was not answered.
- New `gold_standard.step2_candidate_ligands(entity_docs, ccd_weights)`: Step 2's per-pair loop (distinct
  entities, ligand > 150 Da, weight floor, real UniProt accession on both entities via
  `partner_scope.entity_accession_status`), returning `(accession_ok, ccds)`. `DIAG_FIELDS` gains `compound_id`.
- New miss classes, in pipeline order: `no_uniprot_accession` (Step 2, scope choice; after the weight floor,
  before mutual PPI, as in `_pair_qualifies`), `binding_sites_unanswered` (Step 4; needs attention) and
  `undiagnosed_step4` (Step 4 could not be tested). `no_bridging_instance` now names the ligands it tested.
- **Re-run of the same day:** the 11 long-standing `unexplained` structures (2ovm, 4tr9, 6hmt, 6hn2, 6n4n,
  6ob5, 6qtl, 6tz6, 7te8, 8b2i, 8b5p) are `no_uniprot_accession`. Eleven others (3jag, 3ogk, 3zvu, 4ds8, 5exa,
  5m36, 5m37, 6rwh, 6rwi, 7jux, 8scb) had no Step 2 candidate ligand at all and landed in `undiagnosed_step4`:
  the only ligand entities shared by two proteins were light. New `gold_standard.shared_ligand_weights` and
  class `shared_ligand_too_light` (Step 2, before the entry-wide weight window, which cannot see this case).
  7qi1 is the one `unexplained` left.
- **Final run (17:38):** `shared_ligand_too_light` 10, `no_uniprot_accession` 11, `undiagnosed_step4` 1 (7jux),
  `unexplained` 1 (7qi1); 68 misses (14.1%) are scope choices. Table 4 and the recall paragraph updated.
- 18 new tests in `tests/test_gold_standard_miss_classes.py`.

**Re-run `external_validation`** for the corrected breakdown; Table 4 and Figure 9C follow from it.

### Fixed — external-validation miss classes are now read with the build's own scope

The 2026-11-25 run of this build still classified with `REQUIRE_MUTUAL_PPI_IN_BUILD = True` and filed 12
structures as `failed_mutual_ppi`. Classified as the build is made, 4 of them fail Step 4 and 8 pass every
check the diagnostic makes, so `unexplained` is **19**, not 11; recall is unchanged at 0.743. The 8 (3ogk,
3zvu, 4ds8, 5exa, 5m36, 5m37, 7jux, 7qi1) were then thought to be Step 2 accession misses: Step 2 rejects a pair whose
entity has no UniProt accession, and the miss classifier has no class for that condition. `dataset_numbers.md`
§0z compared the 2026-11-25 build's 69 `unexplained` with 11 from the old setting and named 4ds8 and 3ogk as
new losses; the like-for-like comparison is 19 → 69, and both are missing from the 2026-11-18 build too.

### Fixed — the Step 4 stamp on a build served from cache

`SNAPSHOT.json` wrote `step4_empty_payload_entries: 0` and `step4_status_counts: {}` for a Step 4 served
wholly from cache, which reads as "measured, nothing wrong". A cached record keeps no request outcome, so
both are now `null` when Step 4 made no request, and the stamp gains `step4_entries_from_cache` and
`step4_entries_retrieved`. `step4_retrieval_complete: true` stays: an entry with a failed request is never
cached, so a fully cached Step 4 is complete by construction (`assumptions.md` §37). The snapshot cell prints
the cache split.

### Fixed — Step 4 treated an unanswered request as an entry without a bridging ligand

Step 4 keeps an entry only when one bound molecule contacts two or more protein entities. It counted
only connection errors and exhausted retries, so two other outcomes were silent: a response with a
status other than 200, and an HTTP 200 whose payload held no binding-site data. Both read as "no
bridging ligand", and both were **cacheable**, so the verdict was written to
`step4_binding_sites_<release>.pkl` and reused by the next run.

- Step 4 now tallies `step4_failed_ids` (not answered — non-200, bad JSON, exhausted retries,
  connection error, timeout; **never cached**), `step4_empty_ids` (answered 200 with an empty
  payload; cached but counted) and `step4_status_counts` (the status of every entity request), under
  a lock because the fetch is threaded.
- The runner cell prints the status histogram, one warning per non-empty tally, and the **Step 4
  pass rate**, with the instruction to compare it against the previous build.
- New `scripts/step4_recheck.py`: re-queries the binding-sites endpoint for a named list of entries
  and reports, per entry, every request status and whether a bridging bound molecule is still
  returned — which separates "lost to an unanswered request" from "PDBe removed the annotation"
  without a rebuild.
- `assumptions.md` §37, `PIPELINE_NOTES.md` §8b3 and the cache note in §6.

### Changed — the scope rule no longer loses real drugs (Steps 5.6b and 5.6d)

Each term of the designed-chemistry rule was read against the drugs it excluded, and narrowed where a drug
was lost and nothing else would be gained by the exclusion. Measured on the 2026-11-18 tables before it went
in (`assumptions.md` §40).

- **Cyclic terpenoids are not lipids** (Step 5.6b, `is_cyclic_terpenoid`): ClassyFire "Prenol lipids" with a
  terpenoid subclass and a ring, so carbenoxolone and the 14-3-3 glues cotylenin A and cotylenol are no longer
  excluded by the class term. Acyclic isoprenoids, carotenoids, polyprenols, retinoids and quinone lipids stay
  lipids. New columns `is_cyclic_terpenoid` and `has_ring` in `compound_ligand_class`.
- **Named approved drugs are exempt from the frequency term only** (`FREQUENCY_EXEMPT_DRUGS`: methotrexate 90,
  caffeine 96, paromomycin 107). The threshold stays at 60: between 60 and 300 the frequency term alone excludes
  nucleotides, buffers, PEGs, amino acids and ions, which no family catches, and a DrugCentral link would readmit
  ATP, AMP, adenosine, citrate and amino acids. New verdict column `frequency_exempted`.
- **A glycoside of a drug-sized aglycone is not a glycan** (`GLYCOSIDE_MIN_AGLYCONE = 20` heavy atoms with a
  ring), so digitoxin is in scope; lipid A, glycolipids, evernimicin and tagged glycan substrates stay out. New
  verdict column `glycoside_spared`. Digitonin, which only the glycan family caught structurally, is added to
  `NAMED_DETERGENTS`.
- Step 5.6b prints what each lipid carve-out moved and every ring-bearing compound that keeps the lipid label (a
  review list); Step 5.6d prints the exempted drugs and the kept glycosides. The rule string and rule JSON state
  the refinements.
- On the 2026-11-18 tables the frequency and glycoside changes move exactly four compounds into scope (2,281 →
  2,285); the lipid carve-outs add the steroid hormones and the cyclic terpenoids that Step 5.6b reports.
- 35 new tests in `test_designed_chemistry.py` (**603 tests** in all), built on the CCD SMILES of the compounds
  each rule was designed around.

### Added — `registry_tier` is a pipeline label (Step 5.6d), counted in the stamp

- Step 5.6d writes `registry_tier` per compound into `compound_designed_chemistry` and per entry into
  `df_final_all` (with `registry_ccds`): the strictest tier reached, `"drug"`, else `"registry"`,
  else none. A label: nothing is removed, and the modality subsets do not carry it.
- `SNAPSHOT.json` gains `registry_tier_definition`, `registry_tier_entries` and
  `registry_tier_compounds` (tiers inclusive), recorded only when Step 5.6d ran in that kernel.
- `dataset_analysis` §4b reads the build's columns, reports any drift from the current tier
  definitions, and falls back to computing the tiers (with a warning) on a build without them.
- New functions in `scripts/registry_links.py` (`compound_tier`, `compound_tiers`,
  `annotate_registry_tier`, `tier_entry_counts`, `flags_from_registry_columns`); 6 new tests, one of
  which checks that reading the columns gives exactly what computing from the cross-links gives
  (568 tests in all).
- `assumptions.md` §40 records the measurements behind three open scope decisions (the frequency
  threshold, the glycan family, the ClassyFire lipid class); none is implemented.

### Changed — steroid hormones are no longer labelled lipids (Step 5.6b)

ClassyFire files every steroid under "Lipids and lipid-like molecules", so the BioDolphin lipid rule
labelled testosterone and estradiol `lipid` and Step 5.6d excluded them from the designed scope, while
progesterone and aldosterone stayed in scope only because ClassyFire had not classified them.

- New `designed_chemistry.is_steroid_hormone()`: ClassyFire class "Steroids and steroid derivatives"
  with an androstane, estrane or pregnane subclass. Such compounds get `ligand_class = "other
  (classified)"`, `is_lipid = False` and a new `is_steroid_hormone` column. Sterols, bile acids and
  steroidal glycosides stay lipids. 18 new tests.
- Step 5.6b prints the steroids taken out of the lipid class and the steroids that keep it, each with
  its ClassyFire subclass.
- On the 2026-11-18 tables at most five compounds move into scope (EST, TES, ANO, Y4B, A8W):
  2,281 → at most 2,286. No ClassyFire requests are needed; re-run Steps 5.6b and 5.6d.
  `assumptions.md` §39.

### Added — growth of entries bridged by registered pharmacological chemistry (`dataset_analysis` §4b)

A ligand-side view beside the UPS reference set: an entry counts when a bridging compound is in the
designed-chemistry scope **and** carries a `cross_links` entry to a registry. Two tiers: *drug*
(DrugBank, ClinicalTrials, DrugCentral) and *registry* (+ SureChEMBL, Probes And Drugs, ChEMBL). PubChem is
reported as a reference rate only, because it links almost every compound. ChEMBL is in the registry
tier: it adds 212 in-scope compounds with published bioactivity and nothing else to show for them.

- New `scripts/registry_links.py` and `tests/test_registry_links.py` (26 cases; with the 18 steroid
  cases below, 562 tests in all).
  The load-bearing test: a registry link alone never admits an entry, because NAG, ATP, NAD, citrate,
  MES and HEPES all carry DrugBank, ClinicalTrials or SureChEMBL links.
- §4b prints the subset sizes, the compound-level link rates, the compounds that drive each tier, and
  the overlap with the UPS set, and plots entries per year (all, designed scope, both tiers) with the
  linked share of the designed-scope entries per year.
- Outputs: `registry_subset_by_year.csv`, `registry_subset_compounds_{drug,registry}.csv`.
- `assumptions.md` §38 records the definition and its limits: coverage falls steeply for recently
  deposited chemistry, so the registry curve understates recent growth; the drug tier misses the IMiD
  glues (deposited as single enantiomers, approved as racemates) and admits drugs at obligate-heteromer
  interfaces; links are a snapshot of external databases.

### Added — Step 4 refuses to build on an incomplete retrieval, and the stamp records it

Reporting the failures was not enough: the instrumented 2026-11-25 run printed its 404s and still
completed through all seven notebooks, producing a full analysis on a build missing 1,181 entries.

- Step 4 computes `STEP4_UNANSWERED_FRAC` and **raises** above `STEP4_MAX_UNANSWERED_FRAC` (0.2% of
  candidate entries), with the request histogram, the retry cost and the next steps in the message.
  `STEP4_ACCEPT_UNANSWERED = True` builds anyway.
- `SNAPSHOT.json` gains `step4_entries_from_cache`, `step4_entries_retrieved`, `step4_requests`,
  `step4_unanswered_entries`, `step4_empty_payload_entries`, `step4_status_counts`,
  `step4_retrieval_complete` and `step4_accepted_incomplete`. A failed entry is never cached, so
  `step4_retrieval_complete` holds for a cached build too; the empty-payload and status counts cover
  only entries retrieved in that run and are `null` when none was. `step4_retrieval_complete` is
  `null` — never inherited — only when Step 4 did not run in that kernel (`assumptions.md` §37).

### Held — the PDB release 2026-11-25 build is incomplete, cause confirmed

Step 1 candidates rose to 75,121 and Step 2 to 13,384, while Step 4 fell from 10,838 to 9,774 (pass
rate 73.0% against 81.0%) with the code unchanged apart from `PDB_RELEASE_DATE`. The instrumented
re-run (stamp 23:41:44 UTC) names the cause: **`200: 44,964, 404: 3,073` — 1,181 candidate entries
were never answered**, with the PDBe entry pages failing at the same time. External recall fell from
0.743 to 0.640 and the `unexplained` miss class from 19 to 69 (both classified with
`REQUIRE_MUTUAL_PPI_IN_BUILD = False`; an earlier version of this entry said 11, a figure from the old
setting), taking in rapamycin–mTOR structures and the three auxin–TIR1 structures that the 2026-11-18
build holds. All seven clustered statistical results kept their
direction and significance, which speaks for their robustness and not for the build. The numbers stay
out of `dataset_numbers.md` (§0z has the evidence and the way to finish the build) and the reference
build stays **2026-11-18**. The 1,181 entries were not cached, so completing it costs only their own
requests once PDBe answers.

### Changed — analysis-notebook documentation is written for the reader, not the diff

Markdown and code comments across the six analysis notebooks no longer carry version archaeology:
"v1.1 correction" blocks, "the previous version did X" explanations, cut-cell rationales, stale
hard-coded counts from earlier builds and `(v1.2)` section markers are gone, with the operative
instruction kept in each case. `external_validation.ipynb` also has
`REQUIRE_MUTUAL_PPI_IN_BUILD = False`, matching the scope the current build is actually made with
(it was `True`, which filed 62 misses as `failed_mutual_ppi` against a requirement the build does
not apply). No code behaviour and no cell outputs changed otherwise.

---

## v1.2.1 — 2026-11-24

Corrections, and one narrowing of the designed-chemistry scope. **The modality definitions are untouched**: a
v1.2.0 build and a v1.2.1 build of the same PDB release hold the same entries in the same subsets. The
designed-chemistry scope of Step 5.6d excludes detergents and glycerolipids it let through (below), so every
compound-level figure that reads it changes. The reference build is PDB release **2026-11-18** (10,838 validated entries), re-run from scratch;
`dataset_numbers.md` is rewritten from its printed output. Every statistical result of v1.2.0 keeps its
direction and its significance one release later (`dataset_numbers.md` §7.5).

### Fixed — `SNAPSHOT.json` wrote null for the two earlier funnel counts

`n_step1_candidates` and `n_after_metadata_filter` were added in v1.2.0 guarded by
`if "pdb_data" in globals()`. Both objects are deliberately released long before the stamp cell runs —
`del pdb_data, pdbs_filtered__sharedligand_mw_ppi` in the Step 3 cell and
`del df_min1res, df_pdbs_filtered__sharedligand_mw_ppi` at the end of Step 4 — so in a top-to-bottom run the
guard could only ever write null, and Figure 1A had no Step 1 or Step 2 bar.

- The **Step 1 cache cell** records `N_STEP1_CANDIDATES = len(pdb_data)` while the dict is alive, and the
  **Step 2/2b count cell** records `N_AFTER_METADATA_FILTER`; both still print what they printed before.
- The **snapshot cell** resolves each count from the first source that has it — the int recorded upstream, the
  live object, `step1_pdb_ids.json` (Step 1 only), or the previous `SNAPSHOT.json` of the same PDB release —
  and writes the source it used into the new `funnel_count_sources`. A count taken from an earlier stamp is
  listed in `funnel_counts_carried_over` and printed as a warning, so it cannot pass as measured. Figure 1A
  prints the same lines.
- The stamp also records **`covalent_itypes`** (which interaction types counted as a covalent bond) and warns
  when `pipeline_git_dirty` is true.
- On the 2026-11-18 build both counts are "recorded in this run": 75,017 and 13,374.

### Fixed — `plot_style.apply_style()` lost its own settings to the seaborn theme

`apply_style()` set the ProxiPDB rcParams and *then* called `sns.set_theme(context="paper", style="ticks",
rc=mpl.rcParams)`. seaborn rewrites the rcParams object before it applies `rc`, so the paper context won:
fonts came out 9.6 / 8.8 pt instead of 8 / 7, the top and right spines came back, and seaborn's "deep" palette
replaced the Okabe–Ito cycle. seaborn is now themed **first** and the ProxiPDB rcParams are applied on top.
Every figure changes appearance; this is the style the manuscript figures are drawn in.

### Changed — the covalent rule is one named set, and "covalent clash" is not in it

A molecular hook is defined by a covalent protein–ligand bond read from the `atom_atom` interaction types.
The literal string `"covalent"` was compared in two places (Step 5.5's scan and Step 6.1's
`covalent_bm_set`), so the two could drift. New **`bm_subsets.COVALENT_ITYPES`** is the single set and
**`is_covalent_itype()`** applies it, comparing after lower-casing and mapping spaces and hyphens to
underscores; `notebook_helpers.covalent_bm_ids` imports the same function.

PDBe entry pages show the phrase **"covalent clash"** for some ligands (A1AUO in 9c5v), and an intermediate
revision of this release admitted it. That was wrong and is reverted: the API returns `clash` / `vdw_clash`
for those contacts and no covalent term, and a covalent clash is a steric clash between covalently bonded
atoms — a geometry problem in the deposited model, not a bond. `COVALENT_ITYPES` is `{"covalent"}`.

**The data is unaffected either way.** On the 2026-11-18 build all 15,430 covalent bound molecules (3,885
entries) are carried by `covalent`, no bound molecule was carried only by a clash label, and no other
interaction type containing "coval" appears anywhere in the build. The Step 5.5 scan now prints the molecules
per covalent label and every unadmitted "coval*" type with the entries carrying it, so a genuinely new
spelling in a later release is visible in the build instead of silent. 14 new test cases
(`tests/test_bm_subsets.py`).

⚠ The `SNAPSHOT.json` of the 2026-11-18 build records `covalent_itypes: ["covalent", "covalent_clash"]`, from
that intermediate revision. Re-run the snapshot cell after taking this release.

### Changed — detergents and phospholipids are out of the designed-chemistry scope

On the 2026-11-18 build the designed-scope compounds carrying both mode-of-action labels were led by two maltoside
detergents (UMQ, LMN) and three phospholipids (EPH, T7X, 9PE). `scripts/designed_chemistry.py`:

- **`acyl_lipid` measures tails from their free methyl end, double bonds included.** The v1.2.0 count of connected
  sp3 groups cut every unsaturated tail (oleoyl 7 + 8) and merged two tails on a branch carbon (LMNG) into one, so no
  unsaturated phospholipid and no LMNG was excluded. An internal alkylene (no free end) counts once, as before, so
  one alkyl linker never excludes a PROTAC.
- **New `glycerolipid` family**: an acyclic glycerol with an acyl or alkyl tail of eight or more carbons. Excludes
  mono-, di- and triacylglycerols, all glycerophospholipids including lysophospholipids, and monoolein.
- **New `detergent` family**: a surfactant head (alkyl glycoside or thioglycoside, short polyethoxylate, amine oxide,
  quaternary ammonium, sulfate, sulfonate or phosphate ester, N-acyl glucamide; Triton X by its tert-octylphenyl
  ether) carrying a pure hydrocarbon tail of seven or more carbons. A carboxylate is not a head.
- **New fourth term, `NAMED_DETERGENTS`**: steroidal detergents no structural test can separate from designed
  chemistry — CPS (CHAPS), CHD, DXC, I7Y (GDN fragment) — excluded by CCD code, also without RDKit. New verdict
  column `excluded_by_list`, reason `list:detergent`, and rule-JSON fields `list_term_applied`, `named_detergents`,
  `n_excluded_by_list`, `n_excluded_by_list_only`.
- 41 new test cases (`tests/test_designed_chemistry.py`, 96 → 137): 23 detergents and lipids that must be excluded,
  17 of them by their formula-checked CCD descriptors, and compounds that must stay (decylubiquinone, palmitate,
  alkyl- and PEG-linked PROTACs, octyl gallate, butyl glucoside, choline). No verdict of the existing reference panel
  changed except the lysophospholipid, now excluded by `glycerolipid` — which v1.2.0 kept only because its test could
  not see one-tailed lipids. **Suite 518.**
- **Audited on the 2026-11-18 build** (`scope_audit_2026-11-25.csv`): the 78 compounds the rule newly excludes are
  50 glycero- and phospholipids, 21 detergents, 3 n-alkanes, an archaeal lipid, a lipid A analogue, cholesteryl
  sulfate and an α-galactosylceramide analogue. The audit restored the v1.2.0 count of internal alkylenes (a draft had
  let an acetogenin, 88I, and a galactosylceramide analogue, 7DW, back in) and keeps nucleotide analogues out of the
  detergent test (YDD, an alkyl ADP-ribose). Nothing v1.2.0 excluded is let back in; 2,281 of 2,936 compounds are in
  scope (v1.2.0 rule: 2,359).

**To adopt:** re-run Step 5.6d (local) and the notebooks that read its verdict (`small_molecule_compound_analysis`,
`dataset_analysis`, the open-checks cell of `external_validation`). The modality subsets do not change. See
`assumptions.md` §36e.

### Changed — figure cells

All 13 figure cells were revised after the 2026-11-18 re-run, and the corrected `plot_style` is what they are
drawn against.

- **Panel labels are placed by variable.** Each cell declares `_PL_DX, _PL_DY = -3.0, 1.9` and calls
  `_plabel()`, which lifts the label one further step for every extra title line, so a label cannot sit on a
  panel title or a y-axis label.
- Titles, axis labels and legends that collided at the corrected font size were shortened or moved.
- **Figure 8B** uses symmetric-log axes (linear to 2, logarithmic above), so the geometry-dependent sites
  crowded at the origin separate.
- **Figure 4D** is titled "Effect size per structure and per system". On this build several comparisons lie
  above the diagonal, so the earlier title ("Counting structures inflates effects") claimed more than the
  panel shows.
- **Figure 2A** draws `8vl9` (A1ACI, VHL and CDO1 — the worked example of the pipeline notebook) as the
  glue-like case and `6bn7` bm2 (RN3) as the bivalent-like one, both declared in `EXAMPLE_GLUE` /
  `EXAMPLE_BIVALENT`, with a printed note if an example's call is not the expected one.
- **Figure 1A** reports which source each funnel count came from.

### Changed — the PISA direct/weak split is not "area-based"

v1.1 decided to report the split as area-based with the significance cut disclosed as non-discriminating.
That is backwards, and the sensitivity grid says so on every build: tightening the p-value cut from 0.50 to
0.10 costs 58.1 points of the direct calls and tightening the area floor from 200 to 500 Å² costs 5.8, and of
the 158 weak calls in the UPS reference set **157 fail the p-value bar** and one fails on area alone. The
split is a p-value cut with an area floor that almost nothing fails. `format_sensitivity()` in
`scripts/pdbe_pisa_data_retrieval.py` no longer calls it area-based, and the manuscript and
`dataset_numbers.md` §8a state it as a p-value cut throughout. The same module also imports the `Sequence` its
`mechanism_sensitivity()` annotation names, and resolves its entity→chain column from the frame
(`resolve_entity_chains_col`: the v1.2 name first, the v1.1 name still accepted, a named `KeyError` when neither is
present) instead of defaulting to the v1.1 name — which on a v1.2 frame gave an empty chain map and an
`no_interface` verdict for every entry, indistinguishable from a real absence.

### Changed — the open-checks cell no longer exhausts memory

The cell added in v1.2.0 to answer the three open checks of the draft began with
`pd.read_pickle("../outputs/df_final_all.pkl")`. That frame carries the interaction profiles, the PISA
payloads and the per-residue conservation dictionaries; unpickling it needs several GB and ended the WSL
session, so the cell and the three after it never ran. It is rewritten to read `bound_molecule_moa.pkl` and
the two compound tables (all small), to compute the same-compound readings from that table instead of
rebuilding `bm_call_table` from the big frame, and to read the one column only the big frame has — the
UniProt names per entry — from `df_final_all.csv` in chunks, as text, without parsing the dicts.

### Measured — the 2026-11-18 build

Seven notebooks re-run from scratch. Six ran to the end without an error. The build is one PDB release after
v1.2.0's with unchanged code: Step 1 74,856 → **75,017**, Step 2 13,331 → **13,374**, validated 10,793 →
**10,838**, at ≥ 2 contacts 7,533 → **7,564**. Subsets (per bound molecule, entries): small glues 2,739, large
glues 856, bivalent 440, hooks 977, peptide 24; UPS 169 / 45 / 108 / 84 / 0; the UPS reference set is 401
entries, 406 rows and **115 independent systems**. Entry calls: `glue_like` 10,131, `bivalent_like` 572,
`ambiguous` 135; B3 decided 281 entries. Curated-label agreement **77.1%** over 34 systems (75.0% per entry);
external recall **359 / 483 = 0.743**, unchanged, with 11 unexplained misses. Every clustered statistic keeps
its direction and significance (interface area PROTAC vs hook r −0.502, p_adj 0.0071; H-bond asymmetry glue vs
PROTAC r 0.647, hook vs PROTAC r 0.710; hydrophobicity r −0.359; the two glue-vs-hook comparisons and the
exclusion burden null).

**The same-compound reading that was pending in v1.2.0 ran:** restricted to the designed-chemistry scope,
110 of 497 assessable compounds (22.1%) carry more than one label and 80 (16.1%) carry both decided labels —
against 311 (35.4%) and 245 (27.9%) over all 2,936 bridging compounds, which is the glycan, lipid and cofactor
background. Quote the scoped reading for designed chemistry.

**Still open:** precision is not measured on this build (the §9 output of the supplied run is from an earlier
kernel and the two scoring cells did not run); the macrocyclic-natural-glue and auxin/TIR1 checks need the
rewritten cell; `pipeline_git_dirty` is true in the stamp. `dataset_numbers.md` §14 is the list.

### Compatibility

- **No re-run is required to adopt this release.** The covalent change is a no-op on any build whose
  interaction types come from the PDBe API, the funnel counts are written by the snapshot cell alone, and the
  figure and style changes only affect what is drawn. Re-run the snapshot cell to refresh
  `covalent_itypes` and the funnel sources, and the figure cells to redraw.
- `scripts/plot_style.py` changes the appearance of every figure. A figure drawn with the old file is set in
  seaborn's paper theme, not the ProxiPDB style; redraw rather than mix the two in one manuscript.
- `COVALENT_ITYPES` and `is_covalent_itype()` are additive. Code that compared `== "covalent"` still works.

---

---

## v1.2.0 — 2026-10-27

Scope and schema change. **The pipeline must be re-run from Step 1.** Every count in
`SNAPSHOT.json`, the funnel, the modality subsets and Figures 1–8 changes, and v1.1 figures must
not be quoted beside a v1.2 build. `dataset_numbers.md` now describes the v1.2.1 build (PDB release 2026-11-18); the v1.2.0 figures for release 2026-11-11 are in this entry and in git history.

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
  | | **G3** the two own patches are ≤ 2 bonds apart **and** one side has < 6 core atoms (own atoms ≥ 4 bonds from the other patch) | `glue_like` |
  | | **B1** ≥ 3 own atoms each, ≤ 20% shared, own patches ≥ 4 bonds apart, every shared atom on the connection between them | `bivalent_like` |
  | | **B2** as B1, but up to 3 stray shared atoms (≤ 35% of the smaller patch) are tolerated wherever they lie on the molecule | `bivalent_like` |
  | | **B3** patches ≤ 3 bonds apart at a junction, but both sides have ≥ 6 core atoms; ≤ 3 shared atoms, ≤ 35% | `bivalent_like` |
  | 2 secondary | five weaker criteria vote; ≥ 3 answerable and a lead of 2 votes | `glue_like` / `bivalent_like` |
  | 3 otherwise | | `ambiguous` |

  B1, B2 and B3 cannot fire together with G1–G3 or with each other (asserted by a randomised test). An entry takes the best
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

- **Fixed: hydrogens were in the compound bond graphs.** `build_ccd_graph` removed hydrogens only through an
  `element` field that the live PDBe atom records did not supply in a form it recognised, so every cached graph
  held its hydrogens and `heavy_atoms` was the *total* atom count (A1JQT 190 atoms = 87 heavy + 103 H; CLA 137,
  DGD 162, CDL 256 are total atom counts). Paths between heavy atoms never run through a hydrogen, so the
  geometry rules G1–G3 and B1–B3 and their descriptors were unaffected. The denominators were not: the engaged
  fractions behind `both_ends_substantially_engaged` (≥ 20%) and `one_sided_engagement` (< 12%) were roughly
  halved, which biased the secondary vote and the 99 `inconclusive` / 3 secondary-evidence entries toward
  `glue_like`. New `strip_hydrogens()` (name starts with H, not a metal name, at most one bond) is applied when a
  graph is built **and every time a cached graph is read**, so no cache has to be rebuilt and no PDBe call is
  made. Re-run from Step 5.5b: the geometry counts stay, the secondary and inconclusive counts can move.

- **Designed-chemistry scope: new `glycan` and `polyether` families; peptides are labelled, not excluded.** The 11 in-scope
  compounds with at least 100 heavy atoms were: four lipopolysaccharide fragments (JSG, WJR, WJW, L0W), evernimicin (6O1), a Triton
  X-305 fragment (DR6), an mRNA cap analogue (LRM) and a glycolipid with 1->6 linked mannoses (IZL) (first taken for peptides; they are not) and three valid PROTACs (YF8, A1BAF, A1B0Y). All eight non-PROTACs are `unclassified`
  by ClassyFire with a low PDB frequency, so they passed all three terms and distorted the compound-level size statistics and the
  in-scope B3 tables. The substructure term now also excludes three or more sugar rings joined through an oxygen (`_glycan_score`)
  and twelve or more oxygens joined through -CH2CH2- links (`_polyether_score`; a PEG linker of a PROTAC has fewer). A heavy-atom
  ceiling was rejected: it would remove the PROTACs. **Peptides** (five or more N-C(alpha)-C(=O)-N amide bonds) stay in scope and get
  the columns `n_peptide_bonds` and `is_peptide` beside the verdict; `designed_chemistry.entry_peptide_flag` gives the per-entry label.
  `small_molecule_compound_analysis` analyses small molecules and peptide compounds apart (new last section, `compound_peptides.csv`);
  `dataset_analysis` has `is_peptide(ccd)`. 20 new tests; `test_designed_chemistry.py` is now part of the code bundle (62 tests).
  **Re-run Step 5.6d**; compound-level numbers change. Not yet measured.
- **Persistent peptide label and a peptide subset.** `peptide_ligand` (bool), `n_peptide_bonds` (Int64, the maximum over the entry's
  bridging compounds, `<NA>` when unlabelled) and `peptide_ligand_ccds` are columns of `df_final_all` (written by Step 5.6d) and of every
  Step 6.1 subset (recomputed in `_prune_row`, so the label follows the compounds that still bridge after residue-contact pruning).
  New subsets `df_peptide` and `df_peptide_ubipathway` (frequency ≤ 60, ≥ `MIN_RESIDUE_CONTACTS`, no weight band); peptide entries are **taken out of**
  the glue/bivalent/hook subsets (entry-level: an entry that also holds a non-peptide labelled compound leaves with its peptide; Step 6.1 prints the
  count of such mixed entries), so peptides are analysed apart. `df_peptide` is the union of the core, rescued and covalent peptide streams. `modality_sets.load_peptide_frame`. An old verdict table without the label raises. Distinct from
  `has_peptide_partner` (a peptide-sized *protein partner*). 15 new tests (`test_peptide_columns.py`).
- **Glycan family counts 1->6 links; SMILES that strict valence checking refused are now evaluated.** On the 2026-11-17 Step 5.6d run IZL (a glycolipid with four pyranoses in a 1->6 chain) passed the glycan term because a ring-O-CH2-ring link joined nothing; the hydroxymethyl carbon now belongs to its ring. 15 of 2,940 compounds (including the PROTAC QIY and several lipids and nucleotides) had no verdict because PDBe writes some atoms (`[N](C)(C)C`) in a way RDKit's valence check rejects; they are now parsed without that check. 3 tests. **Re-run Step 5.6d.**
- **Defect: the tetrapyrrole test excluded a degrader (YFH); new `acyl_lipid` family; peptide cut-off 5.** The tetrapyrrole test counted five-membered one-nitrogen rings without asking whether they were linked, so a VHL-based degrader with a thiazole and two pyrrolidines on separate arms (and piperazines) passed it and was excluded from the designed-chemistry scope. Unchanged since v1.1, so earlier builds are affected; the number of compounds is unknown until a re-run (`check_56d_cell3.py` lists them: those for which the old test fires and the new one does not). The rings must now be linked (shared atom, direct bond, one meso carbon). New family `acyl_lipid` (two or more chains of at least ten acyclic sp3 carbons; catches the lipid A analogue L0W and phospholipids). `PEPTIDE_MIN_BONDS` 6 -> 5: on the 2026-11-11 build every compound with five or more peptide bonds is a peptide (a linear hexapeptide or a cyclic pentapeptide), while at four a VHL-based degrader appears among macrocyclic peptidomimetics. 5 tests; suite 414. **Re-run Step 5.6d.** **Re-run Step 5.6d, then Step 6.1.**
- **Two follow-up fixes from the check-cell-3 output.** (a) The meso-carbon link in the tetrapyrrole test required a carbon of degree 2, which a methylated meso carbon (C5 and C15 of cobalamin) fails; it now accepts any non-carbonyl carbon bonded to both rings, so corrins are linked again while a Pro-Pro amide carbon is not. (b) The polyene SMARTS matched a non-aromatic bicyclic written in Kekule form (6N5/6NV, peptidic inhibitors); every bond of the conjugated chain must now be acyclic (`!@`). Carotenoids, retinoids and cyanines are still caught. 5 tests (CRBN glue-like A1CAC/A1CBG/A1CBH not caught, meso-methyl porphyrin caught, bicyclic peptide not a polyene, retinal still a polyene); suite 419. **Re-run Step 5.6d, then Step 6.1.**
- **Decisions of 2026-11-17: `acyl_lipid` stays; new `metal_cluster` family; macrocycle label.** (a) The `acyl_lipid` family is kept as it is, so the synthetic alpha-GalCer analogues (designed CD1d ligands such as JTM, JTJ, JUD, JU1, JU4, JTV, 07P, 1LA, 48G) stay excluded, consistent with the ClassyFire lipid class (3GB, for example). (b) `metal_cluster`: two or more metal atoms joined directly or through one shared atom (mu-S, mu-O); iron-sulfur and other polynuclear clusters, which are cofactors or inorganic fragments with no ClassyFire class. A single metal (heme, chlorophyll, cobalamin, a platinum drug) never fires. (c) **Macrocycle label** (a label, nothing is excluded or routed): verdict columns `max_ring_size` and `is_macrocycle` (a ring of at least `MACROCYCLE_MIN_RING` = 12 atoms in the smallest set of smallest rings; `None`, not False, without RDKit or a SMILES); per-entry columns `macrocycle_ligand`, `max_ring_size` and `macrocycle_ligand_ccds` in `df_final_all` (Step 5.6d) and every Step 6.1 subset (recomputed in `_prune_row`). It marks the designed macrocyclic peptidomimetics whose rings carry three or four amide bonds and so fall below the peptide cut-off; select a series by combining `macrocycle_ligand` with `n_peptide_bonds` (both are maxima over the entry's compounds and can come from different compounds). A verdict table without the label raises. 20 new tests; suite 439. `check_56d_cell4.py` prints the clusters, the macrocycles by peptide-bond count and the in-scope weight distribution near the 1700 Da cap. **Re-run Step 5.6d, then Step 6.1.**
- **Decisions of 2026-11-18: cyclic peptides with spacers are peptides; the 1700 Da cap stays.** (a) On the 2026-11-17 build one cyclic-peptide scaffold (rings of 22-26 atoms, arginine/lysine-containing; 7Q3, UZZ, 7QG and KPO, JVL, JW6, JVC, 7PZ, DE6, DV0, JG0, O7N, KNR, DE0, DT0, D9U, DUU, and probably JVU, JN9 and IBW) was split by the bond cut-off: members with five alpha-amino-acid amide bonds were peptides, members with one residue replaced by a spacer (aminomethylphenylacetic acid, a GABA unit) had four or three and were not. `is_peptide` is now also true for a macrocycle with `PEPTIDE_MIN_RING_AMIDES` (5) amide bonds (any C(=O)-N) in one ring of 12 or more atoms; new verdict column `n_ring_amides`, rule keys `peptide_min_ring_amides` and `n_peptide_by_ring_amides_only`. Measured on the 44 compounds of that output whose SMILES were complete: ring amides 5-6 for the cyclic-peptide scaffold, 4 for two natural cyclopeptides (TTX, RQK), 3 for a macrolactam series (Y75, VB6, MG3), 2 or fewer for macrocyclic degraders and the 12-membered lactams; the criterion moves the compounds with 5 or more ring amides only. The cyclophilin-RAS-like glue macrocycles (A1AZX, A1DJ6 and the rest of the ring-18 series) were truncated in that output and are expected to stay out; check cell 4 prints `n_ring_amides` for them. `n_peptide_bonds` is unchanged and can be below 5 for a peptide labelled this way. (b) The retrieval cap stays at 1700 Da: of 158,014 Step 1 candidates only 18 (1700-2000 Da), 7 (2000-2500), 15 (2500-3000) and 26 (above 3000) entries have no compound inside the window, and the in-scope compounds thin out towards the cap (24, 12, 7, 1, 2, 1, 1 per 100 Da from 1050 Da; the heaviest designed degraders are YFH 1680, YF8 1639, A1B0Y 1475, A1BAF 1474). (c) Check cell 4 on the 2026-11-17 build: 14 compounds excluded by `metal_cluster` (Fe-S clusters, polyoxometalates of Mo, V and W, the Mn4Ca cluster OEX, a Mo-containing cofactor); none left in scope with two or more linked metals; 24 in-scope compounds with one metal are an open question. 6 new tests; suite 445. **Re-run Step 5.6d, then Step 6.1.**
- **Step 6.1 builds the subsets per bound molecule (2026-11-18, maintainer request).** The mechanism call, weight, ligand frequency, covalent flag, peptide label and residue-contact test belong to one bound molecule (CCD code + `boundMoleculeId`), and one entry can hold molecules of different kinds, so entry-level routing was wrong for mixed entries: an entry with a peptide left the glue, bivalent and hook subsets with its peptide, an entry with a covalent fragment lost its non-covalent glue to the hook set, and a small glue and a PROTAC in one entry shared one entry-level call. New `scripts/bm_subsets.py`: `assign_bound_molecules` decides every bound molecule on its own and `build_subset_frames` makes the frames. **An entry is now one row in every subset one of its molecules belongs to, and each row holds only the molecules of that subset**: bound-molecule-, entity- and CCD-keyed columns are cut to them (`_prune_row(..., only_bms=...)`), proteins that touch only other molecules of the entry drop out, and `moa_*` are derived again from those molecules' own per-molecule results (`moa_classifier.restrict_moa`, `summarise_per_bm`). Rules, applied to the molecule: covalent molecule -> `df_mhook` (150-1700 Da, frequency <= 60), never also a glue; core (passes the contact test, frequency <= 60) -> 150-600 Da `df_small_glues`, 600-1700 Da `df_large_glues` if its own call is `glue_like` and `df_bivalent` if `bivalent_like` or `ambiguous`; rescue (higher-order or strong single-residue contact) only for a non-covalent molecule of an entry in which no molecule passes the test, as before (`RESCUE_IN_PASSING_ENTRIES = False`; the number of molecules the switch would add is printed); a peptide molecule goes to `df_peptide` instead of the other subsets (core peptide: no weight band). **The CCD code and boundMoleculeId stay with every call:** new column `moa_ccd_code` (beside `moa_bm_id`, in `MOA_COLUMNS`; Step 6.1 derives it for a `df_final` from an earlier run), `subset`, `subset_bm_ids`, `subset_ccd_codes` and `subset_moa_calls` on every subset row, and the long table `outputs/bound_molecule_moa.csv` / `.pkl` (one row per bound molecule: CCD code, weight, frequency, own call / basis / rule / evidence, size label, covalent / peptide / macrocycle flags, contact tests, `stream`, `in_<subset>`, `subsets`, and `reason_none` for a molecule in no subset). `route_peptide_entries` is removed. `modality_sets.union_glues` keeps both rows of an entry that has a small and a large glue (different molecules): count entries with `pdb_id.nunique()`. **Counts change**: rows are now molecule-level (an entry with two kinds of molecule is in two frames), and peptide-mixed and covalent-mixed entries keep their other molecules in the glue and bivalent sets. 13 new tests (`tests/test_bm_subsets.py`, incl. the real Step 6.1 cell run on synthetic entries); 4 entry-routing tests removed; suite 454. **Re-run Step 6.1** (Step 5.5b is not needed: `moa_ccd_code` is derived).
- **New: `moa_two_site_contact` and the `anchor_*` descriptors (a measurement, not a call).** A bivalent
  glue (pocket-bound end, linker, junction stretch) and a PROTAC cannot be told apart from contacts, so the
  call is unchanged and each bound molecule now also records, per protein side, the far group (own-patch atoms
  ≥ 4 bonds from the partner's patch), the near group and the gap between them (`anchor_far_atoms`,
  `anchor_near_atoms`, `anchor_gap`, `anchor_side` in `moa_per_bm`). `two_site_contact` is true at far ≥ 10, near
  ≥ 2, gap ≥ 6; the entry columns `moa_two_site_contact` (nullable) and `moa_two_site_bm_id` look at every bound
  molecule of the entry. The Step 5.5b report counts flagged entries by deciding rule. It does not separate glues
  from PROTACs (gaps 12.5-15 vs 6-12 on 11 labelled compounds, margin half a bond); see `assumptions.md` §34l.
  10 tests; suite 329.
- **G3 narrowed, new rule B3, `MAX_STRAY_SHARED` 2 → 3.** G3 ("neighbouring patches") decided most of the
  600–1,700 Da entries, because it read the shortest bond path between the two patches, which a single pair
  of atoms at a junction decides, however large and well separated the rest of the patches are. A side's
  **core** is now its own atoms at least `SEPARATED_MIN_BONDS` (4) bonds from the other side's own patch
  (new descriptors `n_core_a/b`, shown in `moa_evidence`). **G3** fires only if the patches are ≤ 2 bonds
  apart *and* a side has fewer than `MIN_CORE_ATOMS = 6` core atoms. **B3** (`bivalent_like`) fires if the
  patches are ≤ 3 bonds apart but both sides have ≥ 6 core atoms, with at most `MAX_STRAY_SHARED` (3)
  shared atoms and at most 35% of the smaller patch (B2's limits). B3 also covers the former 3-bond gap.
  The rules stay mutually exclusive (G3 vs B3 on the core test, B3 vs B1/B2 on the shortest path, 3 vs
  4 bonds; checked by the randomised test). `MIN_CORE_ATOMS = None` restores the v1.2.0 G3 and switches B3
  off; `MIN_CORE_ATOMS` is a new constant, not `MIN_END_ATOMS` (3), which still separates a moiety from a
  graze in G1, B1 and B2. The Step 5.5b report counts B3 decisions and how many of them G3 decided under
  the v1.2.0 rule. **Not yet measured:** every mechanism-call figure in `dataset_numbers.md` §3 is from the
  rule set with B2 and the v1.2.0 G3. Suite: 306 tests.

- **New geometry rule B2 in the mechanism call.** Complexes in the PROTAC set were being called
  `ambiguous` / `inconclusive` although they showed two separable patches, because the second protein
  also touched one or two atoms of the first protein's patch (a contact that exists only because the
  proteins are brought together). B1 requires every shared atom to lie on the connection between the
  patches, so one graze elsewhere vetoed it. **B2** accepts up to `MAX_STRAY_SHARED` shared atoms (2 in its first measurement, 3 from the G3/B3 change below)
  (at most `STRAY_SHARED_MAX_FRAC = 35%` of the smaller patch), wherever on the molecule they lie
  (an earlier draft also required each to be on the connection or within 2 bonds of a patch; that test
  was dropped at the maintainer's request; it had excluded 17 entries that the final rule calls `bivalent_like`). Everything else B1 asks is unchanged (≥ 3
  own atoms each, patches ≥ 4 bonds apart). More than `MAX_STRAY_SHARED` shared atoms, or a larger share, still block the call; B2 needs the bond graph and abstains without one; `MAX_STRAY_SHARED = 0`
  restores the v1.2.0 rule exactly. B2 never fires with B1 or G1–G3 (randomised test), and its calls
  carry `rule == "B2"`, counted in the Step 5.5b report ("Geometry rule that decided the entry call").
  **Measured on the 2026-11-16 re-run (Step 5.5b, 10,793 entries):** B2 decides 80 entries (B1 185).
  `bivalent_like` 193 → 268, `ambiguous` 179 → 152, `glue_like` 10,421 → 10,373, inconclusive 126 → 99
  (63 of them not size-excluded). Among entries not size-excluded: 180 `bivalent_like`, 69 `ambiguous`,
  3,189 `glue_like`; the size-excluded counts are unchanged. (With the location test of the first draft B2
  decided 63 entries; dropping it adds 17.) Subsets (Step 6.1) and everything downstream follow on the next full re-run.
- **`moa_evidence` of an inconclusive entry now shows the numbers the geometry rules saw** (own atoms,
  shared atoms and share, bonds between the patches, shared on connection), so a near miss can
  be read without recomputing it.
- **`keyword_search_comparison` no longer exhausts memory.** With the baseline now equal to Step 1's
  window the structural query returns 157,327 entries, and holding that many full Solr documents
  (several hundred fields each) ended the WSL session at 95,000. The query now requests only
  `pdb_id` (baseline) or `pdb_id,title,citation_title` (keywords), pages in 2,000, and reduces each
  page to those fields as it arrives. The cache layout read by `external_validation` is unchanged.
- **`keyword_search_comparison`: release-keyed retrieval cache, resumable, and lean loading.** The first
  memory fix was not enough: the notebook still aborted WSL. It now (a) loads `df_final_all` and the eight modality
  pickles one at a time and keeps only the columns it reads, releasing each full frame before the next is opened
  (the peak is the largest single file instead of the sum of nine), and (b) retrieves through
  `scripts/keyword_search.py`, cached per PDB release in `outputs/keyword_search_pdbe_<release>.pkl` with the
  main pipeline's `PDB_RELEASE_DATE` / `FORCE_REFETCH` settings, checkpointed every 10 pages so an abort resumes
  instead of restarting. A changed `BASE_FQ`, page size or `numFound` invalidates the stored pages. The plain-dict
  export `keyword_search_pdbe_hits.pkl` read by `external_validation` is unchanged and now has a `.meta.json` with the
  release; `external_validation` warns when it differs from Step 1's. New: `ReleaseCache.drop_prefix`; 13 tests
  (`tests/test_keyword_search.py`); suite 319.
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

### Fixed and measured — the 2026-11-18 re-run of all seven notebooks (assessed 2026-11-18)

All seven notebooks ran to the end on the per-molecule Step 6.1 build (SNAPSHOT 2026-11-18T10:57:34Z). Every
printed figure was read; `dataset_numbers.md` is rewritten from them. The re-run exposed six defects in the
notebooks (none in the numbers' logic), fixed by `patch_v13_run6.py` with `tests/test_notebook_text_run6.py`
(9 tests; **suite 463**). Cells whose outputs were cleared by the patch must be re-run: `dataset_analysis` cells 21
and 102, `ubiquitination_analysis` cell 45, `small_molecule_compound_analysis` cells 73-74, the pipeline
SNAPSHOT cell 133.

- **`dataset_analysis`: the table of contents repeated one line seven times and §3 repeated one sentence seven
  times** (earlier non-idempotent patch scripts). Both de-duplicated.
- **Four notebooks still said "The outputs saved in this file were produced with the earlier subsets…".** That
  note predates the re-run and was false. Replaced by "Every figure printed in this notebook is computed from the
  subset files on disk when the notebook is run".
- **`dataset_analysis` Key Takeaways printed a wrong exclusion reason and a wrong count.** GRG was reported as
  "PDB frequency 27 > 60" although a prenyl substructure excluded it, and "only by the frequency term" counted
  compounds the other terms also excluded. The cell now reads `DESIGNED_CHEMISTRY.at[ccd, "exclusion_reason"]`
  (`_exclusion_reason`) and counts the compounds that only the frequency term catches (`_n_only_frequency`;
  147 on this build).
- **`ubiquitination_analysis` hard-coded "six targets" for the hook set, and its peptide message listed 12
  accessions beside "removed 7".** Both are now computed and the message names the targets and rows removed.
  (The removal is by `uniprot_id`, so it can also remove a non-peptide row of the same protein; open item.)
- **`small_molecule_compound_analysis` Figure 5 was drawn from the unrestricted compound table** (2,912
  compounds; title "median MW 408 Da, TPSA 93 Å²") while every other number in the notebook uses the designed
  scope (2,328; MW 390, TPSA 87.9, cLogP 2.19). Panels A and C now use `df_compound_summary.loc[…isin(ccds_scope)]`.
- **`dataset_analysis` same-compound labels (§2b) is dominated by non-designed compounds.** 305 of 877
  assessable CCDs (34.8%) carry more than one label, but the top conflicts are NAG (1,260 structures) and other
  glycans, lipids and cofactors. New in the same cell: the reading restricted to the designed scope
  (`moa_analysis.restrict_to_ccds`), saved as `ccd_moa_label_conflicts_decided_designed_scope.csv`. **Not yet run.**
- **SNAPSHOT.** `pipeline_git_commit` is the last commit, not the code that ran (the rule changes and the
  per-molecule Step 6.1 were uncommitted). The snapshot now also records `pipeline_git_dirty`, `subset_unit`
  (`bound_molecule`), `rescue_in_passing_entries`, `moa_max_stray_shared` and `moa_min_core_atoms`.

**Measured (the effect of B3 and the narrowed G3, entry level, 10,793 entries):** `bivalent_like` 268 → **562**,
`glue_like` 10,373 → 10,097, `ambiguous` 152 → 134. B3 decides 278 entries (251 of them G3 under the v1.2.0
rule). Against the curated labels: agreement 70.6% → **77.1%** over independent systems (33 → 34 systems; 72.9% per
entry): sensitivity for curated PROTACs 22/24 entries, specificity for curated glues 29/46 entries; **B3 raises
sensitivity and costs specificity** (the 8tb* series, 9bhq, 9bi1, 9bi2 are curated glues that B3 calls
`bivalent_like`). Subsets (per bound molecule): small glues 2,733 entries (9,170 molecules), large glues 853,
bivalent 437, hooks 972, peptide 24; UPS: 169 / 46 / 108 / 84 / 0. Glue (UPS) 215 entries, 71 systems; the UPS reference
set is 401 entries and 115 systems. **The hook set fell 1,532 → 972 entries** because the covalent molecule itself
must now pass the frequency and weight gates (inference; check `bound_molecule_moa`).

**Statistics that moved (clustered, BH):** H-bond asymmetry glue vs PROTAC r 0.545 → 0.642; interface area glue vs
hook is **null again** (p_adj 0.086) and glue vs PROTAC stays null; PROTAC vs hook stays significant (r −0.502,
p_adj 0.0071); H-bond asymmetry glue vs hook is null (p_adj 0.058). Only hydrophobicity and the two PROTAC H-bond
comparisons are stable across all builds. **The UPS annotation is broad:** 65 of 215 glue, 60 of 84 hook and 36 of
108 PROTAC UPS entries rest only on a non-E3 protein (KRAS, PIN1, OGT, SARS2 replicase, prenyltransferase).

**Keyword comparison** now runs on the corrected baseline (75,017 structural entries from the live index against
Step 1's 74,856 — PDBe index drift; every validated entry is in it, pre-filter false negatives 0). Recall against
the 401-entry reference: glue 0.212, protac 0.142, degrad 0.319, glue|protac 0.352, any 0.449. External recall
(union of three gold standards) 359/483 = **0.743**, unchanged; 11 misses are unexplained.

**Precision.** The v1.2 worklist (drawn 2026-11-16, strata 10,392 / 275 / 88 / 38) is still unadjudicated and has
drifted against this build (glue stratum 209, hook 84, PROTAC 108). Re-draw (same seed) before adjudicating.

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
  non-discriminating.

  > **Superseded in v1.2.1.** Calling it area-based is backwards. The sensitivity grid says so on every
  > build since: the p-value cut costs ~58 points of the direct calls and the area floor ~6, and of the 158
  > weak calls in the 2026-11-18 reference set 157 fail the p-value bar and one fails on area. It is a
  > p-value cut with an area floor that almost nothing fails. The threshold-free **contact-presence** claim is unaffected: glue 98.8%,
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
