# Changelog

All notable changes to ProxiPDB. Dataset counts refer to a **build**, not to "the PDB" — a build
is identified by its PDB release date and its numbers live in `outputs/SNAPSHOT.json`.

Version numbers apply to the **code and schema**. A rebuild on a later PDB release with unchanged
code is a new build, not a new version.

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
