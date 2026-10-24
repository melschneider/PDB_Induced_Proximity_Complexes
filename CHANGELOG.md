# Changelog

All notable changes to ProxiPDB. Dataset counts refer to a **build**, not to "the PDB" — a build
is identified by its PDB release date and its numbers live in `outputs/SNAPSHOT.json`.

Version numbers apply to the **code and schema**. A rebuild on a later PDB release with unchanged
code is a new build, not a new version.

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
  TPDdb and PROTAC-DB 3.0 with a **per-miss diagnosis**. `failed_mutual_ppi` is the dominant miss
  class at 178/483 (36.9%) — the same Step 2 annotation responsible for the non-monotonic build.
  Only 8 misses (1.7%) are unexplained.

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
