# Pipeline notes

Pipeline internals, the designed-chemistry scope rule, build provenance, and the instabilities that
are known behaviour rather than bugs. For the column schema, key formats, API inventory and every
design decision, see [`assumptions.md`](assumptions.md) — that is the canonical reference. For
what changed between releases, see [`CHANGELOG.md`](CHANGELOG.md).

---

## 1. The six steps

| Step | What it does | Output |
|---|---|---|
| 1 | **PDB search and metadata retrieval** — PDBe Solr query for entries with ≥ 2 protein entities and at least one non-polymer ligand | `pdb_data` (dict) |
| 2 | **Coarse complex filtering** — drops incomplete metadata, single-protein entries, water/ion-only ligands; enforces shared-ligand MW ≥ 150 Da, an asymmetric protein floor (one partner > 2,000 Da, the other > 300 Da) and real UniProt accessions. The mutual-PPI annotation is recorded in `pair_provenance` rather than required; Step 2b then requires the two proteins to share a deposited assembly, keeping and counting any pair whose membership cannot be determined | `df_pdbs_filtered__sharedligand_mw_ppi` |
| 3 | **Entity and ligand mapping** — protein and ligand entity dictionaries, weights, chain assignments, UniProt mappings | same frame, 3 columns added |
| 4 | **Binding-site validation — the decisive check.** The PDBe Graph API confirms that the *same bound-molecule instance* contacts two or more distinct protein entities. One pass only, at `min_residues=1` | `df_final` |
| 5 | **Enrichment** — UniProt names, ligand properties and PDB prevalence, P1/P2 roles, bound-molecule interaction profiles, compound annotation, numbering frames, scope verdict, PISA, conservation | columns added in place, plus two companion files |
| 6 | **Final filtering and subsets** — small glues, large glues, bivalent molecules and hooks, and their UPS-filtered variants | `df_small_glues` (150–600 Da), `df_large_glues` and `df_bivalent` (600–1700 Da, split by `moa_call`), `df_mhook`, `df_peptide` + `*_ubipathway`; built per bound molecule, with `bound_molecule_moa` |

**Step 4 is what makes this database different from a metadata query.** Everything before it
produces candidates; Step 4 is the only place a bridging claim is confirmed against the structure.
It runs at the broadest threshold (one residue contact) and stricter residue-contact datasets are
re-derived in Step 6.1 **without further API calls** — so there is exactly one expensive pass.

### Step 5 sub-steps

| Sub-step | What it does |
|---|---|
| 5.1 | Ligand PDB frequency |
| 5.2 | P1/P2 role assignment, `bridging_topology` |
| 5.3 | UniProt name mapping — kept in `outputs/uniprot_entry_names.pkl`; a rerun requests only accessions not in the file |
| 5.4 | UPS pathway protein set (`ubi_uniprots` / `other_uniprots`) |
| 5.5 | Bound-molecule interaction retrieval (including the ligand atoms each protein touches) + covalent-bond assessment |
| 5.5b | Mechanism-of-action call (`moa_call`) for every bridging compound from those ligand atoms; saves `df_final_all` |
| 5.6 | Compound annotation — six lookup tables, through `compound_cache.py` |
| 5.6b | Ligand chemical class (ClassyFire + PDBe cofactors + `compound_type`) |
| 5.6c | Residue-numbering bridge — construct ⇄ UniProt maps, **and** writes `residues_involvement_uniprot` onto `df_final`. The only place canonical sequences are fetched |
| 5.6d | Designed-chemistry scope verdict per bridging CCD (§3 below); also writes `peptide_ligand`, `n_peptide_bonds`, `peptide_ligand_ccds` and `macrocycle_ligand`, `max_ring_size`, `macrocycle_ligand_ccds` into `df_final_all` — **re-run 5.6d before 6.1** (Step 6.1 reads the label and warns if the verdict table predates it) |
| 5.7 | PISA protein–protein interfaces (optional, separate file) |
| 5.8 | Evolutionary conservation — protein–ligand and optional protein–protein layers |

Steps 5.6c and 5.6d exist in the pipeline rather than in a notebook for one reason: **more than one
analysis notebook needs them, and analysis notebooks never read each other's outputs.** Anything
two notebooks need belongs upstream, or they will eventually disagree.

**Step 5.5 is a hard dependency of Step 6.1.** Its cell defines `covalent_bm_ids()` and
`row_has_covalent_bond()` at notebook scope and Step 6.1 calls them directly, so a fresh-kernel
partial re-run raises `NameError`. Both are importable from `scripts/notebook_helpers.py`.

---

## 2. Statistics: the independent unit of observation

**Never report a comparison per deposited structure.** The database is redundant by construction:
322 UPS entries reduce to **90 independent (E3, target) systems**, 3.58 entries per system. A
per-entry test treats a congeneric CRBN series as 20 independent observations.

Everything goes through `scripts/cluster_stats.py`:

```python
from scripts import cluster_stats as cs

df = cs.attach_cluster_keys(df)                    # adds system_pair, system_full
print(cs.format_nonredundant(cs.nonredundant_counts(
    df, cluster_col="system_pair", group_col="modality")))

fam = cs.ComparisonFamily("binding_site §6.3 — H-bond asymmetry by modality")
fam.add("Molecular Glue", "PROTAC", frame, value_col="hbond_asymmetry",
        group_col="modality", cluster_col="system_pair")
res = fam.finalize()                               # Benjamini–Hochberg within the family
print(cs.format_results(res))
```

| Rule | Why |
|---|---|
| Quote rows, entries **and** clusters wherever an *n* appears | `n_entries` alone is the inflated number |
| `p_adj` from a declared `ComparisonFamily`, never a raw *p* | three pairwise modality tests is a family |
| `p_adj > 0.05` → report as null, however small the raw *p* | this is what reclassified the interface-area result |
| `p_paired_shared` when clusters appear in both groups | a UPS-vs-target comparison is paired within a structure |
| Confirm with `cluster_permutation_test()` | permutes the label at cluster level, so a congeneric series is never split |

The per-entry result is returned alongside, labelled **"inflated; do not quote"** — it is there so
the size of the inflation stays visible, not for reporting.

A row whose cluster cannot be derived becomes a **singleton** keyed `f"{missing}:{pdb_id}"`, never
pooled with other unresolved rows. Pooling would manufacture one huge fake cluster.

### What this changed on the 2026-10-14 build

| Comparison | Per entry | Clustered | Verdict |
|---|---|---|---|
| Interface area, glue vs PROTAC | r = 0.28, p = 8.3 × 10⁻⁵ | r = 0.18, p_adj = 0.26; perm p = 0.17 | **null** |
| H-bond asymmetry, glue vs PROTAC | r = 0.52, p = 4.8 × 10⁻¹⁴ | r = 0.33, p_adj = 0.029; perm p = 0.0085 | survives |
| H-bond asymmetry, hook vs PROTAC | r = 0.52, p = 3.4 × 10⁻⁷ | r = 0.55, p_adj = 0.019 | survives |
| Hydrophobicity, UPS vs target | r = −0.56, p = 1.2 × 10⁻⁴⁰ | r = −0.43, p_adj = 1.8 × 10⁻⁶; paired p = 4.8 × 10⁻⁴ | survives |
| Exclusion burden, hook vs glue | — | r = 0.52, p_adj = 0.13 | descriptive only |

All of them are exported to `outputs/binding_site_clustered_statistics.csv`. Figure 4D–E shows the
per-entry and per-system effect sizes side by side, and the redundancy behind each comparison
(Figure S1 until 2026-12-01). The cluster permutation test is a robustness check: it is printed, and
named in the manuscript's Methods, but it is not a column of any table.

---

## 3. The designed-chemistry scope rule

A bridging compound is **in scope** (designed chemistry) unless any of four terms excludes it:

```
excluded  ⟸  ligand_class ∈ {cofactor, lipid, saccharide}
                 (steroid hormones and ring-bearing terpenoids are not labelled lipid)
          ∪  frequency_in_pdb > 60
                 (except the approved drugs in FREQUENCY_EXEMPT_DRUGS: methotrexate, caffeine, paromomycin)
          ∪  structural substructure ∈ {prenyl, polyene, glycan, polyether, acyl_lipid, glycerolipid,
                                        detergent, metal_cluster, tetrapyrrole}
                 (a glycoside of a ring-bearing aglycone of ≥ 20 heavy atoms is not a glycan)
          ∪  ccd_code ∈ NAMED_DETERGENTS   (CHAPS, cholate, deoxycholate, GDN, digitonin: steroidal, no hydrocarbon tail)
          ∪  ccd_code ∈ NAMED_LIPIDS       (A1JAX, HXG: peripheral lipids found in adjudication; assumptions.md §45)
```

**The three refinements keep real drugs, not more noise.** Each was measured against the whole build before it went
in (`assumptions.md` §40). On the 2026-11-18 tables the frequency exemption and the glycoside rule move exactly four
compounds into scope (methotrexate, caffeine, paromomycin, digitoxin) and nothing else. The two lipid carve-outs act in
Step 5.6b, on ClassyFire's subclass, and are expected to add the steroid hormones (up to five) and carbenoxolone,
cotylenin A and cotylenol; Step 5.6b prints what each one moved. To check a scope change yourself, compare the
`is_designed_chemistry` column of two `compound_designed_chemistry.csv` files.

**When a drug you expect is out of scope**, read its `exclusion_reason` in `compound_designed_chemistry.csv`:
- `class:lipid` — find it in Step 5.6b's review list of ring-bearing compounds that keep the lipid label; its ClassyFire
  subclass says whether it is a hormone or terpenoid the carve-outs missed.
- `frequency:N` — the frequency term alone. Add it to `FREQUENCY_EXEMPT_DRUGS` only if it is an approved drug and you
  have read the other compounds at that frequency; every automatic rule tried readmits nucleotides or buffers.
- `substructure:<family>` — the family's rationale is in the rule JSON; a family that fires on a drug is a bug to report
  with the CCD code, not a list entry.

On the 2026-11-18 build, before the detergent and glycerolipid families of v1.2.1, **2,359 of 2,936** bridging
CCDs were in scope; Step 5.6d prints the count under the current rule. The rule is applied once in
Step 5.6d and written to `compound_designed_chemistry.{csv,pkl}` plus a quotable
`compound_designed_chemistry_rule.json`. **Read that file rather than reimplementing the rule** —
that is why it exists.

**Why three terms and not one.** ClassyFire has not been updated since 2023 and returns 404 for over
80% of bridging CCDs — which is a "not yet classified", not a fetch failure. A `ligand_class`-only
scope removes under 10% of compounds. Adding the frequency term still left prenyl, polyene and
porphyrin chemistry inside the designed set, because farnesyl is *both* unclassified and rare: no
single term sees it. The substructure term excluded **197 compounds no other term catches** on the 2026-11-18 build
before v1.2.1 added `glycerolipid` and `detergent` and fixed `acyl_lipid`, which let unsaturated phospholipids,
LMNG and every single-tailed detergent through (`assumptions.md` §36e).

Without RDKit the rule degrades to its two original terms and records
`substructure_term_applied: false`, so such a build is identifiable rather than silently different.
An unparsable SMILES is counted, never treated as an exclusion.

---

## 4. The mechanism classification is decided by the p-value cut

`classify_mechanism(min_area=200, max_p_value=0.5)` splits interfaces into *direct* and *weak*. A
threshold-sensitivity sweep (`mechanism_sensitivity()`, local, no re-fetch) showed that the two cuts
are not doing comparable work:

| Grid point | Direct share (402 UPS entries, build of 2026-12-02) |
|---|---|
| `min_area=200`, `max_p_value=0.50` (default) | 58.7% |
| `min_area=500`, `max_p_value=0.50` | 53.0% |
| `min_area=200`, `max_p_value=0.10` | 1.7% |
| `min_area=200`, `max_p_value=0.05` | 0.0% |

Tightening the p-value cut costs **58.0 points**; tightening area costs **5.8**. Essentially nothing
in the dataset reaches p ≤ 0.1, so the significance cut is not discriminating between mechanisms —
it is a near-uniform pass at 0.5 and a near-uniform fail below it.

**Consequence for reporting:** the direct/weak split is **a p-value cut with an area floor that almost
nothing fails** — of the 158 weak calls in the v1.2.1 reference set, 157 fail the p-value bar (every one with
a p-value present and above 0.5) and one fails on area alone. State the cut, call the split
non-discriminating, and do **not** call it area-based: that was the v1.1 wording and it is backwards.
The **contact-presence** claim is threshold-free and unaffected — glue 97.2%, hook 100.0%, PROTAC 99.0%.

Some entries are missing from the interface layer entirely, dropped by the `max_response_mb=25` guard
(131 on the v1.2.1 build). That omission correlates with assembly size, so count it from
`pisa_fetch_status == "too_large"` on the frame and report it beside any PISA figure; the PISA cell prints
every skipped accession.

---

## 4b. Glue versus bivalent: the mechanism call

A molecular weight cannot tell a large glue from a compact bivalent degrader. Step 5.5b therefore
adds a `moa_call` from the ligand atoms each protein touches (`scripts/moa_classifier.py`), and it
makes the call for **every** bridging compound, small or large. For the two proteins touching the
most ligand atoms, an atom is *own* to a side if only that side touches it and *shared* if both do;
distances are bond counts on the compound's bond graph (PDBe chemical-component atoms and bonds,
cached in `outputs/ccd_bond_graph_cache_<release>.pkl`).

| Step | Condition | Call |
|---|---|---|
| G1 | one side has < 3 own atoms | `glue_like` |
| G2 | ≥ 50% of the smaller patch is shared | `glue_like` |
| G3 | the own patches are ≤ 2 bonds apart and a side has < 6 core atoms (own atoms ≥ 4 bonds from the other patch) | `glue_like` |
| B1 | each side ≥ 3 own atoms, ≤ 20% shared, own patches ≥ 4 bonds apart, every shared atom on the connection | `bivalent_like` |
| B2 | as B1, but ≤ 3 stray shared atoms (≤ 35% of the smaller patch), anywhere on the molecule | `bivalent_like` |
| B3 | patches ≤ 3 bonds apart, but both sides have ≥ 6 core atoms; ≤ 3 shared atoms, ≤ 35% | `bivalent_like` |
| Secondary | five weaker criteria vote (≥ 3 answerable, lead of 2) | the leading call |
| Otherwise | | `ambiguous` |

`moa_basis` ∈ {`atom_geometry`, `secondary_evidence`, `inconclusive`, `no_ligand_atoms`} records which
of these decided the call. A missing ligand-atom set or bond graph makes a rule abstain; it is never
scored as overlap or as separation.

**Weight is a label, not an input.** `size_excluded_bivalency` is a separate true/false column: the
entry's bridging compounds are all lighter than `MOA_SIZE_EXCLUSION_DA` (default 600 Da, below the
smallest known bivalent PROTAC at about 650 Da; a compound of unknown weight counts as not small).
Because the call ignores weight, the label is a validation check: a size-excluded entry is expected
to be `glue_like`. Step 5.5b prints `size_excluded_bivalency × moa_call` and `× moa_basis`;
`dataset_analysis.ipynb` §2b lists the exceptions per bound molecule. An `ambiguous` size-excluded
entry is usually missing atom data (`no_ligand_atoms`), not a contradiction.

**The entry call.** An entry may hold several bridging bound molecules. Those not size-excluded form
the pool (all of them if every one is small). Within the pool, among decided calls, an
`atom_geometry` call outranks a `secondary_evidence` call, then the bound molecule touching more
ligand atoms wins, then the lower `bm_id`. No decided call in the pool means `ambiguous`.
`moa_bm_disagreement` flags entries whose bound molecules, over the whole entry, reached different
decided calls.

**Cost.** No additional API call. The contacts (Step 5.5) and the bond graph (fetched once per
compound, now for every bridging compound) were already needed; evaluating the rules on the
small compounds is about 1.3 s of local computation per 20,000 bound molecules.

**What Step 6.1 does with it.** (From 2026-11-18 per bound molecule, `scripts/bm_subsets.py`, assumptions §33f: an entry is one row in each subset one of its molecules belongs to and the row holds only those molecules, so "entry-level call" below means the call of the row's molecules.) The >600 Da stream is split by call: `glue_like` →
`df_large_glues`; `bivalent_like` or `ambiguous` → `df_bivalent`. `ambiguous` stays on the
bivalent side because a compound this large whose contacts do not show one shared face is not
called a glue. `df_small_glues` keeps every call. The sets can overlap (an entry with a small and a
large compound). The call is computed on the unpruned `df_final` and not recomputed after the
residue-contact pruning.

The thresholds are declared, not fitted — there are 29 independent PROTAC systems in the UPS subset —
and are scored against curated labels in `external_validation.ipynb` §7, per basis.

**Read `moa_basis` before the share of `ambiguous`.** `no_ligand_atoms` means the atom-level
contacts were never recorded and is a data problem; `inconclusive` means they were recorded
and do not settle the question. Step 5.5's check cell separates the two causes of missing atoms
(no protein contact mapped at all, versus contacts mapped without atom names).

---

## 5. Validation: recall and precision

### Recall against external gold standards

`notebooks/external_validation.ipynb` scores recall against TPDdb and PROTAC-DB 3.0 and, more
usefully, **diagnoses every miss**:

| Miss class (2026-11-18 build, 483 curated structures) | n | Share |
|---|---|---|
| recovered | 359 | 74.3% |
| `not_a_ternary_candidate` (the curated row is a binary complex) | 54 | 11.2% |
| `ligand_entity_not_shared` (Step 2) | 41 | 8.5% |
| `shared_ligand_too_light` (Step 2) | 10 | 2.1% |
| `no_uniprot_accession` (Step 2) | 11 | 2.3% |
| `outside_structural_prefilter` (Step 1) | 6 | 1.2% |
| `undiagnosed_step4` | 1 | 0.2% |
| **unexplained** | **1** | **0.2%** |

Each miss is attributed to the first stage that rejects it, so a Step 2 class names a threshold to
reconsider. `unexplained` is the only class that can be a pipeline gap; the one left (7qi1) has no
bridging compound. Before 2026-11-28 the class held 19, because the diagnostic tested Step 4 on any
bound molecule and did not test the accession requirement or the weight of the shared ligands
(`dataset_numbers.md` §13a). Set `REQUIRE_MUTUAL_PPI_IN_BUILD` to the scope the build was made with
(`False` today): with `True` the classifier files misses as `failed_mutual_ppi` against a requirement the build does not apply.

Against a naive PDBe keyword baseline, keyword recall of the reference set is 0.212 for *glue*,
0.142 for *protac*, 0.319 for *degrad*, 0.352 for *glue ∪ protac* and 0.449 for any keyword (v1.2.1 build,
corrected baseline) — which is the argument for structural validation over text search.

### Precision by hand adjudication

`scripts/precision_audit.py` draws a stratified sample with equal allocation across strata, the
curator fills in a verdict per row, and the result is reweighted to the population with Wilson score
intervals.

The first audit sampled 100 hits (25 per stratum) and returned 61 TP / 25 FP / 14 unsure. **It was drawn
from a v1.1 build and describes that build**: the strata below are v1.1 populations, and no v1.2 figure exists
yet (`dataset_numbers.md` §13c). Re-draw with the same seed, adjudicate and re-score before quoting a
precision for a v1.2 build. It is scored under **both** readings of what the database is for, because they
disagree sharply:

| Stratum | Population | Sampled | Structural | Induced-proximity |
|---|---|---|---|---|
| Broad set | 7,912 | 25 | 91.7% | 8.3% |
| Molecular glues | 159 | 25 | 95.2% | 95.2% |
| PROTACs | 117 | 25 | 100% | 100% |
| Covalent hooks | 46 | 25 | 93.8% | 87.5% |
| **Weighted** | | 100 | **91.9%** | **11.8%** |

- **Structural precision** asks whether the bridging interaction is real. A cofactor that genuinely
  bridges two proteins is a true positive.
- **Induced-proximity precision** asks whether the bridge is designed rather than a promiscuous
  cofactor riding along. The same cofactor is then a false positive.

The entire gap is the cofactor background in the broad set: **21 of the 25 false positives are `cofactor_ride_along`**, 20 of them in the broad set. Select the reading with `score_precision(worklist, scope=…)`;
`"induced_proximity"` is the default and reclassifies on a copy, never on the caller's frame.

**Adjudication rule (vocabulary of 2026-12-03).** The resource includes natural glues, so a promiscuous molecule
does not decide a verdict, and a designed drug can sit in a complex that forms without it. Each row is judged in two
steps: first the interaction (does one ligand copy bridge two distinct proteins at a real interface? if not, a
structural `fp_reason`), then whether the association depends on the ligand, the same test for designed and natural
ligands. If it does, the row is a `true_positive` with `bridge_class` `designed` or `natural_glue`. In a
constitutive complex (one that forms stably without the ligand) a designed ligand is `constitutive_complex_ligand`
(an inhibitor at the tubulin or RabGGTase interface) and an endogenous one `cofactor_ride_along`; a non-peptide
additive is `crystallisation_additive`, a co-substrate at a catalytic interface `catalytic_cosubstrate`. Rows not
settled are `unsure`, with `unsure_reason` `role_unclear` or `partner_not_resolved`. The four role reasons count as
true positives under the structural reading. A third reading, `scope="designed"`, counts a natural glue against
designed chemistry, so the natural-glue share is measured as the gap between it and the induced-proximity reading.
`external_validation` §9 prints all three, writes them with the vocabulary version into
`precision_audit_results.csv`, adds the new columns empty to a worklist of the earlier vocabulary (keeping a copy of
it) and lists the rows still to revisit (`assumptions.md` §29c, §29h). The figures above were scored under the earlier
vocabulary. **On the build of 2026-12-02, under the new one** (100 rows): structural 83.2%, induced-proximity 24.0%,
designed 2.9%; modality subsets 91–100% structural and 65–100% induced-proximity; 24 of the 30 induced-proximity false
positives are bridges by a ligand the association does not depend on (`dataset_numbers.md` §13c).

Two things to carry into any re-audit. The **modality subsets are 87–100% under either reading**, so
the scope question is a property of the master table, not of the pipeline's validation step. And 8
of the 9 hook "unsure" verdicts carry the note *"majority of partner not resolved"* — a systematic
property of the covalent-hook set, not curator hesitancy; it is now recorded as `unsure_reason`
`partner_not_resolved` and counted in the report.

The worklist is read back with `read_worklist()`, which tries utf-8 → utf-8-sig → cp1252 →
latin-1 and prints which encoding worked. Excel writes cp1252 on a Windows machine, and one smart
quote in a verdict note is enough to make the file undecodable as UTF-8.

---

## 6. Build provenance and the instabilities

### Quote a build, never "the PDB"

`outputs/SNAPSHOT.json` is the only place a build's entry counts should come from. Not the README,
not `assumptions.md`, not a notebook output cell. It carries the PDB release date, the pipeline
commit, the build timestamp and the counts at both residue thresholds.

### The build is not monotonic in PDB growth

| | 2026-10-07 | 2026-10-14 |
|---|---|---|
| Step 1 unique candidates | 30,120 | 30,160 |
| After Step 2 | 11,751 | 10,467 |
| **Validated entries** | **9,265** | **8,234** |

The dataset shrank 11% while the PDB grew. Traced: Step 1 *grew*; the loss is entirely at Step 2;
and the Step 1 `FILTERS` and the Step 2 `filter_by_sharedligand_mw_ppi_loi` cell are
**byte-identical** between the two builds. PDBe recomputes the mutual-PPI and interaction
annotations that Step 2 reads.

So a smaller result on a later release **is not a regression**, and the behaviour has to be disclosed
rather than fixed. Since v1.2, Step 2 records the mutual annotation and no longer requires it
(`assumptions.md` §32).

### One instability that was ours, not PDBe's

`compound/summary` coverage went 2,425/2,425 → 1,691/2,425 with no code change, and this was
initially recorded as more PDBe instability — in five documents. It was not. The cause was our own
fetcher: no retry adapter, a 15 s timeout across ~9,700 requests, and `None` returned identically
for a timeout and a 404, so a transient failure was indistinguishable from "no such compound".

`scripts/compound_cache.py` fixes it with a retry adapter, a per-fetch status that distinguishes the
two cases, a retry sweep over failures, and a persistent cache. Coverage is back to **2,425/2,425
(100%)**; interactions 100% of answered, substructures 93.6%, similarity 72.5%.

**Quote `frac_covered_of_answered` when comparing coverage across builds** — it separates "the
endpoint has no record" from "we failed to ask properly".

The general lesson, which is why this section exists: *an external dependency is the most
comfortable explanation available, and comfort is not evidence.* The first instability was real and
external; the second looked identical and was ours.

### Keep the compound cache, delete the keyword cache

- **Keep** the release's cache files across runs, above all `outputs/compound_annotation_cache_<release>.pkl`.
  They are what protects coverage from a transient network failure.
- **Keep** `outputs/keyword_search_pdbe_<release>.pkl`; it is the keyword notebook's release-keyed
  retrieval cache (set `PDB_RELEASE_DATE` and `FORCE_REFETCH` in its first cell, as in the main pipeline).
  A new release has a new file name, so nothing needs deleting, and a cache can no longer be mixed with fresh figures.
  That notebook **fails by stalling, not by raising**, and has twice been saved half-run — check
  `execution_count` continuity afterwards.
- **Delete** `outputs/step4_binding_sites_<release>.pkl`, and only that file, when a build's Step 4
  count is in doubt. Through v1.2.1 an unanswered request could be cached as "no bridging ligand"
  (`assumptions.md` §37), so the cache can hold the very verdicts under investigation. Deleting it
  costs one Step 4 retrieval and nothing else.

---

## 7. Residue numbering: three frames

All three were bare integers before v1.1, which is how an entity-sequence position ended up being
compared with a UniProt annotation.

| Suffix | Frame | Where it appears |
|---|---|---|
| `_entityseq` | entity-sequence position (`label_seq_id`) — what the pipeline produces | `residues_involvement_entityseq`, `residues_entityseq`, `pisa_data["ip_residues_by_entity_entityseq"]`, both conservation columns |
| `_uniprot` | UniProt canonical position | anything compared with UniProt, PhosphoSitePlus or mUbiSiDa |
| `_author` | author numbering | `bm_interaction_profile["by_entity_residues"][…]["author_residue_number"]`, mmCIF coordinates |

**Step 5.6c is only as good as UniProt's answers.** A 429 (rate limit) is retried with a pause and
is never recorded as "no sequence"; the step stops, before the maps are built and before
`df_final_all` is touched, if more than 1% of accessions stay unanswered or fewer than 50% of sites
convert. A healthy build converts ~99.5%; a build that reports ~1% has failed, whatever the notebook
prints afterwards. The primary accession that keys each entity is the **first** real one in the
order Solr listed them (Step 3) — it is never sorted.

Since v1.1 the release ships **both** the entity-sequence and the UniProt frame, written upstream in
Step 5.6c, so no analysis notebook has to convert. 210,024 sites, **209,054 converted (99.5%)**;
8,800 positions have no canonical counterpart.

**An unconvertible site is an empty list, never an approximate position.** Read
`residues_involvement_uniprot_provenance` before treating an empty list as "no contacts here" — the
two are not the same claim.

Construct offsets across the whole database run from **−819 to +6,826**, median 0, and **57.2% of
entities need no shift at all** (on the UPS subset: −202 to +5,924, 20.8% needing none). That
majority of zero offsets is exactly why the bare-integer schema worked often enough to go unnoticed.

`sequence` → `sequence_construct` for the same reason: it is the crystallised construct, not the
canonical sequence. A count is not a position, so `residue_count` keeps its name.

---

## 8. Known behaviour worth knowing before you debug

- **`df_final_minres` is not a row-subset of `df_final`.** `filter_by_residue_contacts()` also
  rewrites the bound-molecule- and entity-keyed dict columns, so the same `pdb_id` can carry fewer
  proteins, fewer bound molecules and a different `bridging_topology` in the two frames. Never join
  per-entity or per-`boundMoleculeId` values across them.
- **`ubi_uniprots` membership is not "is degradation machinery".** The set is keyword-derived and
  includes ubiquitinated substrates — KRAS appears as an "E3".
- **`pisa_ip_n_covalent` is not a hook indicator.** It counts protein–protein crosslinks, not the
  protein–ligand bond. Use `row_has_covalent_bond()`.
- **`NaN or 0` evaluates to `NaN`.** NaN is truthy, so `int(row.get("COL", 0) or 0)` raises for
  every missing value — and inside a bare `except: continue` it silently drops rows. This cost the
  PhosphoSitePlus parser 99.7% of its input. Use `pd.to_numeric(..., errors="coerce")`.
- **Never key a persisted dict on `hash(str)`.** Python salts string hashing per process, so keys
  written in one kernel are unreachable in the next and the cache looks empty with no error. The
  numbering cache did this; it now uses a SHA-1 content digest.
- **A column rename can empty a panel without raising.** The v1.1 rename made `numbering_audit`
  default to columns that no longer existed; every row was skipped, the audit returned nothing, and
  the failure surfaced several cells later as `KeyError: 'frac_usable'`. Two rules now enforced by
  tests: a function resolving a column name accepts **both** generations and raises a **named**
  error when neither is present, and a report's empty case carries **every key** its populated case
  does.
- **PDBe Solr differs from the entry API in shape *and* value.** Most Solr fields are arrays, and on
  the search index `molecule_type` is `Protein`/`DNA`/`RNA`/`Sugar` — `polypeptide(L)` is the
  *entry API* convention. Use `is_protein_entity()` and `PROTEIN_MOLECULE_TYPES`, which accept
  both. The mutual-PPI field is `interacting_uniprot_id`, singular. This broke the same cell twice:
  the first fix corrected the shape and declared victory, and the re-run reported
  `0/293 diagnosed accessions have >= 2 protein entities`. **Ship the sanity check with the fix**
  when you cannot verify against live data — that check is the only reason it was caught.
- **`format_results()` prints `p_adj`; the column is `p_adj_bh`.** Two figure cells copied the
  printed header and Figure 4 died on `KeyError: 'p_adj'` in an annotation *after every panel had
  been drawn*. Both sites now guard the lookup: a figure cell should never be what stops a run.

---

### 8b. Found in the 2026-11-15 re-run

- **A stale empty map in the numbering cache looks exactly like "no contacts here".** The cache is
  persisted, so a map built while its sequence was missing (HTTP 429) stays `{}` after the sequence
  arrives. Symptom: Step 5.6c audits ~170k sites with ~27% `unavailable` and a UniProt frame converting
  ~72%. The module now drops every empty map on load and never writes one; the pipeline gate is 0.90.
  If the unavailable share is above a few percent, check this before blaming UniProt.
- **Keyword baseline = Step 1 filters.** `keyword_search_comparison` measures keywords against the
  structural pre-filter; if `BASE_FQ` and Step 1's `FILTERS` differ the recall is against another
  universe. The hit cache carries its `BASE_FQ`; run the keyword notebook before `external_validation`.
- **A diagnostic that depends on a stage must know whether the stage was reached.**
  `has_weight_qualifying_pair` is `None` when no ligand-sharing protein pair exists; treating `None`
  as `False` reported absent evidence for questions never asked.
- **A precision worklist belongs to one build.** The current worklist was drawn on the build of 2026-12-02 and fully
  adjudicated under the vocabulary of 2026-12-03 (100 rows: 83.2% structural, 24.0% induced-proximity, 2.9% designed,
  population-weighted); the cell refuses to redraw it and says so when it is scored against a later build. The
  earlier samples (build of 2026-11-30: 73.7% / 42.8%; v1.1: 91.9% / 11.8%) describe their builds and were scored
  under the earlier vocabulary. Quote each with its build and its vocabulary.
- **Hard-coded statistics in notebook prose drift.** After a rescope, the v1.1 claims "area is null"
  and "H-bond asymmetry is the only surviving difference" remained in markdown and in figure titles,
  contradicting the printed tables. Titles and annotations that state a verdict are computed from the
  result frame; prose points to the printed table.

### 8b2. Found in the 2026-11-18 re-run

- **A notebook's prose and prints are tested against the build they were written for.** Four defects were true on
  the previous build and false on this one: a hard-coded "six targets" (hook set), a hard-coded exclusion reason
  ("frequency 27 > 60"), a note saying the saved outputs predated the subsets, and Figure 5 drawn from a table other
  than the one the rest of the notebook used. Compute every number and reason from the data in the same cell
  (`tests/test_notebook_text_run6.py`).
- **A non-idempotent patch script repeats text.** The dataset-analysis TOC line and one sentence appeared seven
  times. Patch scripts must check for their own insertion before adding it (`patch_v13_run6.py` does).
- **A scope must be applied to figures too.** A statistic restricted to the designed scope next to a figure
  drawn from all compounds is two different populations under one caption.
- **The recorded commit is not the code that ran** when the tree is dirty. The snapshot now carries
  `pipeline_git_dirty`; commit before a release run.
- **Entry counts and molecule counts differ by a factor.** 2,746 small-glue entries hold 9,155 bound molecules (build of 2026-12-02). A
  figure that does not name its unit cannot be checked.
- **The share of same-compound label conflicts is a property of the background.** 35.5% of CCDs seen in two structures carry two labels (build of 2026-12-02),
  but the head of the list is NAG and other non-designed compounds. Read it with the designed-scope reading.
- **UPS-annotated is not E3.** 67 of 217 glue, 60 of 84 hook and 33 of 106 PROTAC UPS entries rest only on a
  non-E3 protein (build of 2026-12-02) (`dataset_numbers.md` §0c).

### 8b3. Found in the 2026-11-25 re-run

- **A silent Step 4 shrinks the build and caches the result.** The candidate set grew by 10 entries
  and the validated set fell by 1,064 (10,838 → 9,774; pass rate 81.0% → 73.0%), with no warning in
  the run. Step 4 counted only connection errors and exhausted retries, so a non-200 status or an
  HTTP 200 with an empty payload read as "no bridging ligand" — and was then written to
  `step4_binding_sites_2026-11-25.pkl`. **Cause confirmed on the instrumented re-run: `200: 44,964,
  404: 3,073`, leaving 1,181 candidate entries unanswered**, with the PDBe entry pages failing at
  the same time (`dataset_numbers.md` §0z).
- **Reporting a failure is not enough; the step has to stop.** The instrumented run printed its
  3,073 404s and still completed through all seven notebooks, producing a full analysis on a build
  missing a thousand entries. Step 4 now raises above `STEP4_MAX_UNANSWERED_FRAC` (0.2%), and
  `SNAPSHOT.json` records `step4_retrieval_complete` either way (`assumptions.md` §37). A warning
  nobody is present to read is not a safeguard.
- **A statistical result surviving a broken build is not evidence the build is sound.** All seven
  clustered comparisons kept their direction and significance on the 9,774-entry build. The
  robustness is real and worth reporting; it says nothing about the entry counts, the composition,
  the recall or the compound tables, which were all wrong.
- **A loss that is not uniform over deposition years is not PDB growth.** 2006–2014 lost 19–36% of
  their entries per year, 2020–2025 lost 5–9%, nothing before 1998 was lost, 2026 gained. Check the
  `deposition_year` distribution against the previous build before accepting a changed total: it
  separates a service problem from a release's real content.
- **A loss spread evenly over `ligand_class` is not a re-annotation of one compound family.** Here:
  unclassified −619, other −240, cofactor −130, saccharide −52, lipid −23.
- **`scripts/step4_recheck.py` answers "was this entry lost or removed?"** per entry, without a
  rebuild: it re-queries the binding-sites endpoint and reports whether a bridging bound molecule is
  still returned, and the status of every request it took to find out.
- **The `unexplained` class of `external_validation` is the cheapest canary for this whole failure
  mode.** It holds curated structures that pass every offline check and are still missing from the
  build — the signature of an unanswered request, not of a threshold. Classified the same way, it
  went 19 → 69 while recall went 0.743 → 0.640, and the new members are landmark complexes that the
  previous build holds (rapamycin–mTOR structures, the three auxin–TIR1 structures). The class is not
  empty on a complete build (19 on 2026-11-18), so read its change, not its size, and compare two
  builds only under the same `REQUIRE_MUTUAL_PPI_IN_BUILD`.

### 8c. Reading a mechanism call that surprises you

`moa_evidence` of an `inconclusive` entry lists the numbers the geometry rules saw: own atoms per side,
shared atoms and their share, bonds between the patches, and whether the shared atoms are on the
connection and the core atoms per side (own atoms ≥ 4 bonds from the other patch). Two separable patches
with up to three stray shared atoms are B2 (patches ≥ 4 bonds apart) or B3 (≤ 3 bonds apart, ≥ 6 core atoms
per side); an entry that is still inconclusive has more shared atoms, a share above 35%, or too few core
atoms. `MAX_STRAY_SHARED`, `STRAY_SHARED_MAX_FRAC` and `MIN_CORE_ATOMS` in `scripts/moa_classifier.py` are the declared levers; the
Step 5.5b report counts the entries each geometry rule decided. Do not tune them on the curated labels
(`external_validation.ipynb` §7 is a falsification test, not a loop).

## 9. Running a release build

The order matters, and two of these have gone wrong before.

**Before the run**

- Set `PDB_RELEASE_DATE` (the pipeline's release) in `keyword_search_comparison.ipynb`; its retrieval
  cache `keyword_search_pdbe_<release>.pkl` is then release-keyed, resumable and replaced only by
  `FORCE_REFETCH = True`. The notebook warns when the release differs from `step1_pdb_ids.json`.
- Set `PDB_RELEASE_DATE` and `FORCE_REFETCH` once, in the *Pipeline settings* cell. Every PDB-reading
  step (1, 2b, 4, 5.1, 5.5, 5.5b, 5.6, 5.7, 5.8) caches under `<step>_<release>.pkl`; there is no
  per-step date or switch. For a new release, set the date to the current Wednesday release: the old
  release's files stay on disk and are not read. `FORCE_REFETCH = True` retrieves everything again.
  **Read the first line the cell prints.** It warns when the date is not a Wednesday and when no cache exists
  for it; PDBe serves only its current release, so a mistyped date retrieves the current data and labels them
  with the wrong release. If that happens, rename the
  release-keyed cache files to the correct date and re-run from cache; the numbers do not change.
- **Keep** `outputs/compound_annotation_cache_<release>.pkl`. It is what protects compound coverage from
  a transient network failure, and deleting it is how a build ends up at 70% coverage for no reason
  (section 6).
- **Read the cache lines.** Each cache prints, when its step starts, what it found on disk. If a
  step later reports `0 entries from cache`, that line says why: no file, a file for another
  release (listed by name), a file that could not be read, a file that is not a release cache, or
  `FORCE_REFETCH`. If the file loaded and nothing was reused, the step summary's `n_changed` counts
  entries whose input fingerprint differs from the cached one. Steps 4 and 5.5 save their cache every
  1,000 entries, so a run that is interrupted resumes from the last chunk.
- Decide whether this is a new PDB release. If it is, the entry counts will move and every number
  quoted anywhere has to be re-derived from the new `SNAPSHOT.json`.
- `uv run pytest tests/ -q` should pass before you start, not after.

**Run order.** The pipeline first, then any analysis notebook. One exception:
`external_validation.ipynb` reads `keyword_search_pdbe_hits.pkl` for its structural baseline, so run
`keyword_search_comparison.ipynb` before it.

**During the run.** Steps 5.7 and 5.8 are the long cells. If the kernel connection drops the kernel
is usually still computing, so relaunch JupyterLab with a websocket keepalive rather than restarting
the run:

```bash
jupyter lab --ServerApp.tornado_settings="{'websocket_ping_interval': 30}"
```

**After the run, two acceptance tests.** Both have failed silently in the past, and both now print a
line that tells you whether to trust what follows.

1. **The external-validation sanity line.** `external_validation.ipynb` prints how many diagnosed
   accessions resolve to two or more protein entities. On the current build it reads
   `239/293 ... >= 2 protein entities; 291 report an interacting ligand`. If it reads a number near
   zero, the PDBe search-index field convention has moved again and **the miss breakdown is not
   reportable**; the recall figures above it are computed offline and stay valid.
2. **The compound-coverage table.** Step 5.6 prints coverage per endpoint with a separate count of
   unanswered requests. Quote `frac_covered_of_answered`, not `frac_covered`. If summary coverage is
   below 100%, check the unanswered column before blaming PDBe: that column exists because a timeout
   and a genuine absence were once indistinguishable, and the fault was ours (section 6).

Also read the validation table Step 5.5b prints, `size_excluded_bivalency × moa_call`. Size-excluded
entries are expected to be `glue_like`; a large `bivalent_like` or `ambiguous` share there means the
rules or the contact data need a look before the subsets are used (`dataset_analysis.ipynb` §2b
lists the exceptions).

Then check `execution_count` continuity in every notebook. `keyword_search_comparison.ipynb` **fails
by stalling, not by raising**, and has twice been saved half-run. A gap in the sequence, or a
notebook with no counts at all, means it did not finish:

```bash
python - <<"EOF"
import json, glob
for p in sorted(glob.glob("notebooks/*.ipynb")):
    ns = [c.get("execution_count") for c in json.load(open(p))["cells"]
          if c["cell_type"] == "code"]
    ns = [n for n in ns if n is not None]
    gaps = [b for a, b in zip(ns, ns[1:]) if b != a + 1]
    print(p, len(ns), gaps[:5])
EOF
```

**Browser export (after the data deposit).** The browser is built from the unpacked Zenodo deposit, not from
`outputs/`, so it shows exactly what is cited (`assumptions.md` §46):

```bash
uv run python -m scripts.export_browser --src <deposit>/outputs --out browser_export
PROXIPDB_BUILD_DIR=<deposit>/outputs uv run pytest tests/test_export_browser.py -q
```

For a new build, first update the version, release, commit and DOIs in `browser/metadata.yml` and the counts its
descriptions and the tests quote, from `dataset_numbers.md`; the landing-text test fails until you do. Then copy
`browser_export/proxipdb_browse.db` and `metadata.yml` into the Pages repository.

---

## 10. Reproducibility: what a build actually needs

A build is **not** reproducible from the code alone, and the deposit says so. Three live
dependencies move underneath it:

1. **PDBe recomputed annotations** — the mutual-PPI and interaction fields Step 2 reads (§6).
2. **ClassyFire** — frozen since 2023, so its 404 rate is itself a moving target if it ever resumes.
3. **UniProt canonical sequences** — the numbering maps are built against whatever is current; the
   cache in the deposit is the record of what was used. The same holds for every release-keyed
   cache: PDBe cannot be asked for an older release, so the `<step>_<release>.pkl` files are the
   only record of what a release returned. UniProt requests (Step 5.3) are not covered by
   `PDB_RELEASE_DATE`.

The UniProt entry names of Step 5.3 are kept in `outputs/uniprot_entry_names.pkl`. The file carries no
release in its name, because an entry name belongs to UniProt and changes rarely; it is part of what
a deposit should contain.

What makes a *result* reproducible is the deposited snapshot plus `SNAPSHOT.json`, not a re-run. A
re-run on a later PDB release is a new build, and should be treated as one.
