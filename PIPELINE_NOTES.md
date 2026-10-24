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
| 2 | **Coarse complex filtering** — drops incomplete metadata, single-protein entries, water/ion-only ligands; enforces shared-ligand MW ≥ 150 Da, protein MW ≥ 2,000 Da, and a mutual-PPI annotation | `df_pdbs_filtered__sharedligand_mw_ppi` |
| 3 | **Entity and ligand mapping** — protein and ligand entity dictionaries, weights, chain assignments, UniProt mappings | same frame, 3 columns added |
| 4 | **Binding-site validation — the decisive check.** The PDBe Graph API confirms that the *same bound-molecule instance* contacts two or more distinct protein entities. One pass only, at `min_residues=1` | `df_final` |
| 5 | **Enrichment** — UniProt names, ligand properties and PDB prevalence, P1/P2 roles, bound-molecule interaction profiles, compound annotation, numbering frames, scope verdict, PISA, conservation | columns added in place, plus two companion files |
| 6 | **Final filtering and subsets** — the three modality subsets and their UPS-filtered variants | `df_mglue`, `df_bivalent`, `df_mhook` + `*_ubipathway` |

**Step 4 is what makes this database different from a metadata query.** Everything before it
produces candidates; Step 4 is the only place a bridging claim is confirmed against the structure.
It runs at the broadest threshold (one residue contact) and stricter residue-contact datasets are
re-derived in Step 6.1 **without further API calls** — so there is exactly one expensive pass.

### Step 5 sub-steps

| Sub-step | What it does |
|---|---|
| 5.1 | Ligand PDB frequency |
| 5.2 | P1/P2 role assignment, `bridging_topology` |
| 5.3 | UniProt name mapping |
| 5.4 | UPS pathway protein set (`ubi_uniprots` / `other_uniprots`) |
| 5.5 | Bound-molecule interaction retrieval + covalent-bond assessment |
| 5.6 | Compound annotation — six lookup tables, through `compound_cache.py` |
| 5.6b | Ligand chemical class (ClassyFire + PDBe cofactors + `compound_type`) |
| 5.6c | Residue-numbering bridge — construct ⇄ UniProt maps, **and** writes `residues_involvement_uniprot` onto `df_final`. The only place canonical sequences are fetched |
| 5.6d | Designed-chemistry scope verdict per bridging CCD (§3 below) |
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

All of them are exported to `outputs/binding_site_clustered_statistics.csv`. Figure S1 shows the
per-entry and per-system effect sizes side by side for each family.

---

## 3. The designed-chemistry scope rule

A bridging compound is **in scope** (designed chemistry) unless any of three terms excludes it:

```
excluded  ⟸  ligand_class ∈ {cofactor classes, lipid, nucleotide, …}
          ∪  frequency_in_pdb > 60
          ∪  SMARTS substructure ∈ {prenyl, polyene, tetrapyrrole}
```

On the current build **1,952 of 2,425** bridging CCDs are in scope. The rule is applied once in
Step 5.6d and written to `compound_designed_chemistry.{csv,pkl}` plus a quotable
`compound_designed_chemistry_rule.json`. **Read that file rather than reimplementing the rule** —
that is why it exists.

**Why three terms and not one.** ClassyFire has not been updated since 2023 and returns 404 for over
80% of bridging CCDs — which is a "not yet classified", not a fetch failure. A `ligand_class`-only
scope removes under 10% of compounds. Adding the frequency term still left prenyl, polyene and
porphyrin chemistry inside the designed set, because farnesyl is *both* unclassified and rare: no
single term sees it. The substructure term excludes **106 compounds no other term catches**.

Without RDKit the rule degrades to its two original terms and records
`substructure_term_applied: false`, so such a build is identifiable rather than silently different.
An unparsable SMILES is counted, never treated as an exclusion.

---

## 4. Mechanism classification is area-based

`classify_mechanism(min_area=200, max_p_value=0.5)` splits interfaces into *direct* and *weak*. A
threshold-sensitivity sweep (`mechanism_sensitivity()`, local, no re-fetch) showed that the two cuts
are not doing comparable work:

| Grid point | Direct share |
|---|---|
| `min_area=200`, `max_p_value=0.50` (default) | 59.3% |
| `min_area=500`, `max_p_value=0.50` | 53.6% |
| `min_area=200`, `max_p_value=0.10` | 2.2% |
| `min_area=200`, `max_p_value=0.05` | 0.0% |

Tightening the p-value cut costs **58.0 points**; tightening area costs **5.7**. Essentially nothing
in the dataset reaches p ≤ 0.1, so the significance cut is not discriminating between mechanisms —
it is a near-uniform pass at 0.5 and a near-uniform fail below it.

**Consequence for reporting:** the direct/weak split is an **area-based** classification, and the
significance cut must be disclosed as non-discriminating. The **contact-presence** claim is
threshold-free and unaffected — glue 98.8%, hook 100.0%, PROTAC 97.4%.

130 entries are missing from the interface layer entirely, dropped by the `max_response_mb=25`
guard. That omission correlates with assembly size, so it is stamped in `SNAPSHOT.json` as
`pisa_skipped_too_large` rather than left in a notebook log.

---

## 5. Validation: recall and precision

### Recall against external gold standards

`notebooks/external_validation.ipynb` scores recall against TPDdb and PROTAC-DB 3.0 and, more
usefully, **diagnoses every miss**:

| Miss class | n | Share |
|---|---|---|
| `failed_mutual_ppi` | 178 | 36.9% |
| other diagnosed classes | 297 | 61.4% |
| **unexplained** | **8** | **1.7%** |

`failed_mutual_ppi` being the dominant class matters: it is the same Step 2 annotation responsible
for the non-monotonic build (§6). The 1.7% unexplained residue is the real measure of how well the
pipeline's behaviour is understood.

Against a naive PDBe keyword baseline, keyword recall of the reference set is 0.258 for *glue*,
0.174 for *protac*, 0.385 for *degrad*, 0.429 for *glue ∪ protac* and 0.543 for any keyword — which
is the argument for structural validation over text search.

### Precision by hand adjudication

`scripts/precision_audit.py` draws a stratified sample with equal allocation across strata, the
curator fills in a verdict per row, and the result is reweighted to the population with Wilson score
intervals.

The first audit sampled 100 hits (25 per stratum) and returned 61 TP / 25 FP / 14 unsure. It is
scored under **both** readings of what the database is for, because they disagree sharply:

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

Two things to carry into any re-audit. The **modality subsets are 87–100% under either reading**, so
the scope question is a property of the master table, not of the pipeline's validation step. And 8
of the 9 hook "unsure" verdicts carry the note *"majority of partner not resolved"* — a systematic
property of the covalent-hook set, not curator hesitancy, and worth a stratum of its own next time.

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
rather than fixed. It is also the reason `failed_mutual_ppi` dominates the miss classes.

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

- **Keep** `outputs/compound_annotation_cache.pkl` across runs. It is what protects coverage from a
  transient network failure.
- **Delete** `outputs/keyword_search_pdbe_hits.pkl` before a release run (or set
  `FORCE_REFRESH = True`), or the keyword notebook reports a fresh hit count beside cached figures.
  That notebook **fails by stalling, not by raising**, and has twice been saved half-run — check
  `execution_count` continuity afterwards.

---

## 7. Residue numbering: three frames

All three were bare integers before v1.1, which is how an entity-sequence position ended up being
compared with a UniProt annotation.

| Suffix | Frame | Where it appears |
|---|---|---|
| `_entityseq` | entity-sequence position (`label_seq_id`) — what the pipeline produces | `residues_involvement_entityseq`, `residues_entityseq`, `pisa_data["ip_residues_by_entity_entityseq"]`, both conservation columns |
| `_uniprot` | UniProt canonical position | anything compared with UniProt, PhosphoSitePlus or mUbiSiDa |
| `_author` | author numbering | `bm_interaction_profile["by_entity_residues"][…]["author_residue_number"]`, mmCIF coordinates |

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

## 9. Running a release build

The order matters, and two of these have gone wrong before.

**Before the run**

- Delete `outputs/keyword_search_pdbe_hits.pkl`, or set `FORCE_REFRESH = True` in
  `keyword_search_comparison.ipynb`. Otherwise the keyword benchmark reports a fresh hit count
  beside cached figures.
- **Keep** `outputs/compound_annotation_cache.pkl`. It is what protects compound coverage from a
  transient network failure, and deleting it is how a build ends up at 70% coverage for no reason
  (section 6).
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

---

## 10. Reproducibility: what a build actually needs

A build is **not** reproducible from the code alone, and the deposit says so. Three live
dependencies move underneath it:

1. **PDBe recomputed annotations** — the mutual-PPI and interaction fields Step 2 reads (§6).
2. **ClassyFire** — frozen since 2023, so its 404 rate is itself a moving target if it ever resumes.
3. **UniProt canonical sequences** — the numbering maps are built against whatever is current; the
   cache in the deposit is the record of what was used.

What makes a *result* reproducible is the deposited snapshot plus `SNAPSHOT.json`, not a re-run. A
re-run on a later PDB release is a new build, and should be treated as one.
