# ProxiPDB — dataset numbers

**Build of 2026-12-02** · PDB release **2026-12-02** (stamped `2026-02-12`, see below) · built **2026-12-02 (15:48:25 UTC)** ·
`outputs/SNAPSHOT.json`: `n_validated_min1res` 11,121; `min_residue_contacts` 2; `n_validated_minres` 7,822;
`n_step1_candidates` 75,233; `n_after_metadata_filter` 13,757; subsets built per bound molecule (Step 6.1);
`proxipdb_version` 1.3.0.

All seven notebooks were re-run on this build on 2026-12-02; every code cell ran and none raised. Every request was
answered from the network (no release cache existed for the stamped date), so this is a complete, fresh retrieval:
Step 4 made 49,589 requests, all answered 200; 0 entries unanswered and 0 without a binding-site record.

**⚠ The release date in the stamp is wrong.** The settings cell had `PDB_RELEASE_DATE = "2026-02-12"`, a Thursday
for which no cache existed. The pipeline warned that PDBe serves only its current release (2026-12-02 or later) and
retrieved everything again, so the data are those of release **2026-12-02** while every cache file and
`SNAPSHOT.json` carry the label 2026-02-12. `keyword_search_comparison` was pinned to 2026-12-02 and warns about the
mismatch; `external_validation` prints the wrong label. **To fix:** set `PDB_RELEASE_DATE = "2026-12-02"`, rename the
release-keyed cache files from `_2026-02-12` to `_2026-12-02`, and re-run the pipeline (served from cache) and the
snapshot cell. Nothing in the numbers below changes; only the label does. This file names the release 2026-12-02.

`pipeline_git_commit` is `988e89ef` with `pipeline_git_dirty: true`: the stamp does not identify the code that ran.
Commit, then re-run the snapshot cell (`GIT_COMMITS_v1.3.0.md`).

**One known gap of this run:** ClassyFire did not answer for 24 compounds (failures are not cached), and they are
labelled `unclassified`. The class term of the scope rule cannot fire for them, although the substructure and
frequency terms still can. Re-running Step 5.6b and Steps 5.6d onwards retries them (§14).

Every number in this file comes from a notebook's own printed output on this build, unless it is labelled with
another build. Derived numbers (arithmetic on printed numbers) are marked *derived*. Provisional items are marked
⚠ and listed in §14. Numbers of earlier builds are in §15 and in `CHANGELOG.md`.

**Read §0 before quoting anything.**

---

## 0. Four warnings that apply to every number below

### 0a. Builds are not comparable entry for entry across scope changes

| Build | PDB release | Validated entries (min 1 residue) |
|---|---|---|
| v1.0 | 2026-10-07 | 9,265 |
| v1.1 | 2026-10-14 | 8,234 |
| v1.2.0 | 2026-11-11 | 10,793 |
| v1.2.1 | 2026-11-18 | 10,838 |
| v1.2.1 + weight fallback (build of 2026-11-30) | 2026-11-18 | 11,055 |
| **v1.3.0 (build of 2026-12-02)** | **2026-12-02** | **11,121** |

The rise from 8,234 to 10,793 was **mostly the v1.2 scope change, not PDB growth**. The rise from 10,838 to 11,055
on the same release was the Step 2 weight fallback (`assumptions.md` §41). The rise from 11,055 to 11,121 is **PDB
growth over two weekly releases** (2026-11-25 and 2026-12-02) with no change to the scope: +216 Step 1 candidates,
+41 at Step 2, +66 validated entries.

**Quote a build, never "the PDB".** `outputs/SNAPSHOT.json` is the provenance record.

### 0b. There are three legitimate denominators, and only one supports a statistic

UPS reference set, this build (`cluster_stats`, printed identically by `dataset_analysis`,
`binding_site_analysis` and `ubiquitination_analysis`):

| Unit | ALL | Glue | Hook | PROTAC |
|---|---|---|---|---|
| rows (subset rows) | 407 | 217 | 84 | 106 |
| **entries** (PDB structures) | **402** | 217 | 84 | 106 |
| **independent systems** ((E3, target) clusters) | **115** | **72** | **29** | **31** |
| unique bridging compounds | 289 | 144 | 73 | 81 |
| entries per system | 3.50 | 3.01 | 2.90 | 3.42 |

ALL has 407 rows but 402 entries because five entries sit in two modalities (glue and PROTAC 3, glue and hook 2):
the subsets are per bound molecule. Entry-level analyses (PISA, interface area, H-bond asymmetry) assign each entry
**one** modality label, which is why `binding_site_analysis` counts 217 + 103 + 82 = 402.

Whole database: 3,443 (E3, target) pairs, mean 3.23 entries per pair.

A per-entry test treats 3.5 congeneric depositions as 3.5 independent observations. **Every comparison in §7
is reported on the system count.** Wherever an *n* appears in the manuscript, all three should appear, and the
one the test used must be named.

### 0c. "UPS" is a broad UniProt annotation, not a list of E3 ligases

The UPS filter keeps proteins whose UniProt record carries the keyword *Ubl conjugation pathway* or matches
the free-text queries (6,235 accessions). That admits non-E3 proteins. `dataset_analysis` §5 counts the entries
whose **only** UPS-annotated protein is a known non-E3:

| Modality | UPS entries | Resting only on a non-E3 UPS protein | Share |
|---|---|---|---|
| Molecular Glue | 217 | 67 | 30.9% |
| Molecular Hook | 84 | **60** | **71.4%** |
| PROTAC (bivalent_like / ambiguous, UPS) | 106 | **33** | **31.1%** |

*Derived:* with those entries removed, 150 glue, 24 hook and 73 PROTAC entries remain (per modality, not summed).
The non-E3 proteins that carry the annotation: RASK_HUMAN 88 entries, PIN1_HUMAN 24, R1AB_SARS2 11, OGT1_HUMAN 11,
PGTB2_RAT 8, RASN_HUMAN 5, RASH_HUMAN 5, PGTB2_HUMAN 2. **Decision taken for the manuscript:** the set is called
"ubiquitin-pathway-annotated" throughout, because no reliable computational extraction of E3 ligases alone was
available.

### 0d. The subsets are per bound molecule: say what a number counts

Step 6.1 decides every bound molecule (CCD code + `boundMoleculeId`) on its own. An entry is one row in each
subset one of its molecules belongs to, and the row holds only those molecules.

* **Rows, entries and molecules differ.** `df_small_glues` has 2,746 rows = 2,746 entries and **9,155
  molecules**. Quote entries or distinct compounds, not molecules, unless the molecule is the point.
* **An entry can be in several subsets** (473 entries are; §1). The glue modality is the union of the small and
  large glue rows: 3,676 rows over **3,476 entries** (200 entries hold both a small and a large glue; *derived*).
* **Peptide molecules are in `df_peptide` only;** their entries' other molecules stay in the glue / bivalent /
  hook subsets.

---

## 1. Funnel

| Stage | Entries | Note |
|---|---|---|
| Step 1 — PDBe Solr search | **75,233** entries (158,556 entities) | structural pre-filter only |
| Step 2 — metadata filtering | **13,757** | weights filled for 60 codes in 1,516 entries (94 codes in 1,691 entries had none; §41); 33 BIRD codes in 94 entries not filled; pairs rejected: `no_accession` 78,510, `below_weight_floor` 207; 616 entries have a peptide-band partner |
| Step 2b — co-residence | 13,757 → 13,757 | 329,469 co-resident pairs, 0 dropped, 0 undetermined |
| Step 4 — instance-level bridging validation | **11,121** (80.8%) | `min_residues = 1`; 49,589 requests, all 200; 0 unanswered; 0 without a binding-site record |
| Step 6.1 — residue-contact threshold | **7,822** | `MIN_RESIDUE_CONTACTS = 2` |

Both earlier funnel counts are recorded in this run (`funnel_count_sources`).

**Entries with a peptide-band partner (300–2,000 Da) among the 11,121: 614** (Step 6.1; `has_peptide_partner`,
written into `df_final_all` by Step 5.6d from the next run on). 378 of them hold a designed-scope bridging compound,
led by fusicoccin (FSC, 15 entries).

### Step 6.1, per bound molecule

| | |
|---|---|
| Entries ≥ 2 residue contacts | 7,822 (with `frequency_in_pdb` ≤ 60: 3,590) |
| Entries below 2 contacts | 3,299 (with frequency ≤ 60: 1,104) |
| **Bound molecules assigned** | **114,054 in 11,121 entries** |
| in a subset | 16,449 *(derived: 114,054 − 97,605)* |
| in no subset | 97,605 |
| &nbsp;&nbsp;`ligand_frequency` (> 60 or unknown) | 95,785 |
| &nbsp;&nbsp;`below_min_residues_entry_has_passing_molecule` | 1,253 |
| &nbsp;&nbsp;`below_min_residues` (weak single contact, no rescue) | 543 |
| &nbsp;&nbsp;`weight_outside_bands` | 21 |
| &nbsp;&nbsp;`covalent_weight_outside_hook_range` | 3 |
| Rescued molecules (higher-order 66; strong single-residue 2,157; both counted) | 2,160 |
| Left out as weak single contacts | 1,796 |
| Strong-contact molecules not rescued because another molecule of their entry passes (`RESCUE_IN_PASSING_ENTRIES = False`) | 1,226 |

Subsets:

| Subset | Rows = entries | Bound molecules | UPS-filtered rows |
|---|---|---|---|
| `df_small_glues` (150–600 Da, every call) | 2,746 | 9,155 | **170** |
| `df_large_glues` (600–1,700 Da, molecule `glue_like`) | 930 | 3,511 | **47** |
| `df_bivalent` (600–1,700 Da, `bivalent_like` / `ambiguous`; UPS file `df_protac_ubipathway`) | 457 | 898 | **106** |
| `df_mhook` (covalent, 150–1,700 Da) | 1,146 | 2,860 | **84** |
| `df_peptide` | 25 | 25 | **0** |

Entries in more than one subset: **473** — large + bivalent 110; small + large 99; small + large + bivalent 70;
small + mhook 67; large + mhook 31; large + bivalent + mhook 27; small + bivalent 25;
small + large + bivalent + mhook 19; small + large + mhook 12; small + bivalent + mhook 11; bivalent + mhook 2.
Entries with a small molecule and a large molecule: 236.

Large-band molecules (4,409) by call × basis: `glue_like` 3,511 (atom_geometry 3,510, secondary_evidence 1);
`bivalent_like` 661 (644 / 17); `ambiguous` 237 (all inconclusive). Small-band molecules (9,155, all
size-excluded): `glue_like` 8,641 (94.4%), `bivalent_like` 316, `ambiguous` 198.

Covalent protein–ligand bonds: **4,376 entries / 17,602 bound molecules**, every one carried by the interaction type
`covalent`; no other type containing "coval" was returned (§3a). Hooks are 1,146 entries, because the covalent
molecule itself must pass the frequency gate (≤ 60) and the 150–1,700 Da window.

Entries with a macrocyclic bridging compound: **1,246** (label only; 784 on the build of 2026-11-30, although the
macrocyclic compounds grew only from 138 to 142 — not explained, §14). Entries with a peptide bridging compound: 25.

Worked example used throughout the notebook: `8vl9` → small_glues (and `df_small_glues_ubipathway`), bm1, A1ACI,
`glue_like`, rule G1.

## 2. Composition

| | |
|---|---|
| Deposition years | 1975 – 2026 (287 entries in 2026; 0 unknown) |
| Median resolution | 2.79 Å (35 unknown) |
| X-ray | 6,106 (55%) |
| Cryo-EM | 4,980 (45%) |
| NMR | 35 |
| Distinct primary UniProt accessions | 7,723 (106 on the UPS side, 7,617 on the other side) |
| Unique bridging CCDs | 3,000 |
| Accessions per entry | 2 → 7,707 (69.3%); ≥ 3 → 3,414 (30.7%) |

### Modality subsets (per bound molecule)

| Modality | Definition | Broad (entries) | UPS-filtered |
|---|---|---|---|
| Small glues | 150–600 Da | 2,746 | **170** |
| Large glues | 600–1,700 Da, molecule `glue_like` | 930 | **47** |
| **Molecular Glue (union)** | small ∪ large | **3,476** entries (3,676 rows) | **217** |
| Bivalent / PROTAC | 600–1,700 Da, molecule `bivalent_like` or `ambiguous` | 457 (367 + 90) | **106** |
| Molecular hooks | covalent, 150–1,700 Da | 1,146 | **84** |
| Peptide | peptide molecule (§5) | 25 | 0 |

Calls inside each subset row (entry-level call re-derived from the molecules the row keeps):

| Subset | rows | glue_like | bivalent_like | ambiguous | size-excluded rows |
|---|---|---|---|---|---|
| small glues | 2,746 | 2,601 | 111 | 34 | 2,746 |
| large glues | 930 | 930 | 0 | 0 | 0 |
| bivalent | 457 | 0 | 367 | 90 | 0 |
| hooks | 1,146 | 1,030 | 101 | 15 | 813 |

The **UPS reference set is 402 entries (407 rows)**; every claim in §7 rests on it.

## 3. Mode of action (`moa_*` columns)

**Rule set:** G1–G3, B1–B3. G3 needs a side with < 6 core atoms (`MIN_CORE_ATOMS = 6`); B2 and B3 tolerate up to 3
stray shared atoms (`MAX_STRAY_SHARED = 3`). The Step 5.5b printout (11,121 entries):

| Call (entry level) | Entries | Share | build of 2026-11-30 (11,055) |
|---|---|---|---|
| `glue_like` | 10,398 | 93.5% | 10,319 (93.3%) |
| `bivalent_like` | **583** | 5.2% | 598 (5.4%) |
| `ambiguous` | 140 | 1.3% | 138 (1.2%) |

| Geometry rule that decided the entry call | Entries | Call |
|---|---|---|
| G1 no second patch | 7,806 | `glue_like` |
| G2 same atoms | 653 | `glue_like` |
| G3 neighbouring patches | 1,939 | `glue_like` |
| B1 separated ends | 183 | `bivalent_like` |
| B2 separated, stray atom | 100 | `bivalent_like` |
| B3 separated cores, junction contact | **283** | `bivalent_like` |

B3 decided 283 entries, 256 of which G3 decided under the v1.2.0 rule.

| Basis of the call | Entries | Share |
|---|---|---|
| `atom_geometry` | 10,964 | 98.6% |
| `secondary_evidence` | 17 | 0.2% |
| `inconclusive` | 85 | 0.8% |
| `no_ligand_atoms` | 55 | 0.5% |

**Size label** (`size_excluded_bivalency`: every bridging compound < 600 Da; informational, not an input to the
call): **7,389 (66.4%)**: 7,199 `glue_like` (97.4%), 114 `bivalent_like` (1.5%), 76 `ambiguous` (1.0%); 49 of the
76 lack ligand-atom data. The 3,732 entries that are not size-excluded: 3,199 `glue_like`, 469 `bivalent_like`,
64 `ambiguous`. Exceptions are listed in `outputs/size_flag_exceptions.csv`.

Calls by weight band of the heaviest bridging compound (ambiguous / bivalent / glue): 150–600 Da → 76 / 114 /
7,199; 600–1,700 Da → 64 / 461 / 3,193; > 1,700 Da → 0 / 8 / 6.

**Bound-molecule level.** 114,054 profiles: 113,651 have ligand atoms for ≥ 2 proteins, 403 for one, 0 for none.
CCD bond graphs: 3,000 compounds (all fetched this run), 2,992 ok, 8 absent, 0 failed. Entries whose bound molecules
disagree with each other: **1,598**.

**Two-site contact** (a side touches the ligand in two places ≥ 6 bonds apart, far group ≥ 10 atoms; a measurement
beside the call, not a PROTAC detector): **682 entries (6.1%)**; no bond graph for 68. By deciding rule: B1 4,
B2 15, B3 95, G1 231, G2 164, G3 167, secondary/none 6.

**Same compound, different label.** 908 CCDs occur in ≥ 2 structures; **322 (35.5%)** receive more than one label
(15,971 structures) and **256 (28.2%)** receive both *glue_like* and *bivalent_like* (13,930 structures). That
reading covers all 3,000 bridging compounds, including CDL (638 structures, 453 of them with a `bivalent_like`
molecule), NAG and ATP, so it describes the promiscuous background as much as designed chemistry.

**Restricted to the designed-chemistry scope** (§5, 2,321 CCDs): **459** compounds are assessable, **89 (19.4%)**
carry more than one label (482 structures) and **62 (13.5%)** carry both decided labels (364 structures). With the
23 peptides set apart: 61 of 457 (13.3%; 362 structures); restricted to molecules in a modality subset: 60 of 432
(13.9%; 358). Quote this reading for a statement about designed chemistry. The list is led by BO2 (bortezomib),
3BV, 04C, G4P (ppGpp), ZNI and F6F. Table: `outputs/ccd_moa_label_conflicts_decided_designed_scope.csv`.

**Against curated labels** (`external_validation` §5):

| | v1.2.0 (2026-11-11) | build of 2026-11-30 | **build of 2026-12-02** |
|---|---|---|---|
| Labelled structures in the build | 293 | 296 | 296 |
| In the 600–1,700 Da zone | 74 | 76 | 76 (0 size-flagged) |
| Ambiguous (not scored) / decided | 4 / 70 | 2 / 74 | 5 / **71** |
| Below the zone (glue_like / bivalent / ambiguous) | 213 / 5 / 1 | 212 / 6 / 2 | 213 / 5 / 2 |
| Independent systems (entries each) | 34 (2.06) | 35 (2.11) | **34 (2.09)** |
| **Agreement, systems** | 77.1% | 77.8% | **77.1%** |
| Agreement, entries (inflated) | 72.9% | 75.7% | 73.2% |
| Disagreements | 19 | 18 | 19 |

Confusion matrix, systems: curated *bivalent* → 9 `bivalent_like`, 1 `glue_like`; curated *glue* → 7
`bivalent_like`, 18 `glue_like`. Per entry: bivalent → 23 / 1; glue → 18 / 29. *Derived:* sensitivity for curated
PROTACs 23 / 24 entries (95.8%) or 9 / 10 systems; specificity for curated glues 29 / 47 entries (61.7%) or 18 / 25
systems. B3 fixes the sensitivity for curated PROTACs and costs specificity: 18 curated glue-labelled entries are
called `bivalent_like`, most by B3 (9bi1, 9bi2, 9bhp, 9bhq, the 8tb* series). Report the rule as a contact-geometry
call with these two rates, not as a PROTAC detector. Basis: atom_geometry 70 decided, 72.9%; secondary_evidence 1
decided, 100%.

### 3a. The covalent rule, and what "covalent clash" is

A molecular hook is defined by a covalent protein–ligand bond, read from the `atom_atom` interaction types of the
bound-molecule interactions endpoint. On this build **every covalent bond in the dataset is carried by the single
type `covalent`** (17,602 bound molecules in 4,376 entries), and the scan for any other type whose name contains
"coval" returned **none**. PDBe entry pages show the phrase "covalent clash" for some ligands (for example A1AUO in
9c5v), but the API returns `clash` and `vdw_clash` for those contacts and no covalent term; 9c5v has no covalent
bound molecule. A covalent clash is therefore **not** admitted (`bm_subsets.COVALENT_ITYPES`).

## 4. Protein-partner topology

Naive classification from `bridging_topology` alone:

| | Entries | Share |
|---|---|---|
| exactly two protein partners | 9,311 | 83.7% *(derived)* |
| higher-order (> 2 partners) | 1,810 | 16.3% *(derived)* |

After excluding bridging molecules whose ligand has `frequency_in_pdb` > 60:

| | Entries | Share |
|---|---|---|
| exactly two protein partners | 4,209 | 37.8% |
| higher-order (> 2 partners) | 626 | 5.6% |
| **no bridging molecule of a compound found in ≤ 60 entries** | **6,286** | **56.5%** |

**6,606 entries (59.4%) change classification under the correction.** The molecules set aside belong to 95,785 of
the 114,054 bound molecules; the largest groups are chlorophyll a (CLA, 20,507 molecules in 418 entries), β-carotene
(BCR, 5,802; 378) and cardiolipin (CDL, 4,068; 648); N-acetylglucosamine (NAG) is spread over more entries than any
(3,156 molecules in 1,266 entries).

Dominant chemical class of the bridging ligand, by entry: unclassified 6,591, other (classified) 2,129,
saccharide 1,348, cofactor 812, lipid 241. **Natural-glue candidates** (lipid/cofactor chemistry bridging > 2
proteins, naive topology): **125 entries** (cofactor 65, lipid 60).

### 4a. Induced proximity by endogenous molecules (`assumptions.md` §43; `dataset_analysis` §2b, Figure 7)

Bound molecules by the layer of their compound (114,054 molecules in 11,121 entries; *only* = every bridging
molecule of the entry is of that layer):

| Layer | Entries | % of entries | Only | Molecules | Compounds |
|---|---|---|---|---|---|
| designed | 3,529 | 31.7 | 2,577 | 9,732 | 2,321 |
| endogenous | **5,381** | **48.4** | 3,798 | 80,284 | 531 |
| additive | 772 | 6.9 | 67 | 4,382 | 48 |
| recurrent | 3,734 | 33.6 | 2,616 | 19,656 | 100 |

*Derived:* 7,592 entries (68.3%) hold no designed-scope compound (11,121 − 3,529).

Endogenous families (an entry can hold several):

| Family | Compounds | Molecules | Entries | Entries in which it bridges > 2 proteins | Leading compounds (entries) |
|---|---|---|---|---|---|
| lipid | 223 | 28,337 | 2,203 | 1,225 | CDL 648, LHG 353, PC1 345, 3PE 327 |
| glycan | 52 | 3,868 | 1,536 | 60 | NAG 1,266, MAN 85, FUC 65 |
| tetrapyrrole | 54 | 33,629 | 1,522 | 641 | CLA 418, HEM 410, HEC 319, BCL 222 |
| metal cluster | 33 | 2,057 | 1,061 | 1 | SF4 509, FES 226, OEX 140, CLF 101 |
| isoprenoid | 96 | 10,434 | 946 | 549 | BCR 378, U10 185, PL9 185 |
| cofactor | 73 | 1,959 | 931 | 61 | NDP 160, FAD 90, NAD 85, SAH 80 |

In **1,588 entries** an endogenous molecule bridges more than two proteins. The recurrent remainder (100 compounds;
no class, no family) is led by ATP (675 entries), GTP (660), ADP (626), MES (298), cholesterol (CLR, 239), palmitic
acid (PLM, 166), myristic acid (MYR, 165) and GDP (136); sphingosine (SPH, 82) is also in it. These lipids carry no
chemical class in this build and escape the substructure families, so the endogenous counts are a lower bound.

Mode-of-action call per layer (bound molecules, %; ambiguous / bivalent_like / glue_like): designed 2.1 / 5.4 /
92.4; endogenous 4.5 / 12.0 / 83.5; additive 1.9 / 2.6 / 95.5; recurrent 1.4 / 0.2 / 98.3.

**Unsigned H-bond asymmetry** |h₁ − h₂|/(h₁ + h₂), one median per compound (103,785 molecules with at least one
hydrogen bond, 2,943 compounds): designed 2,280 compounds, median 0.667; endogenous 521, median 0.680;
**r = −0.031, p = 0.26** (Mann–Whitney, the one test). Per molecule (inflated, not quoted): r = 0.132,
p = 9 × 10⁻¹⁰⁸. Endogenous families (descriptive, not tested): glycan 0.478, lipid 0.600, tetrapyrrole 0.600, metal
cluster 0.612, cofactor 0.786, isoprenoid 1.000.

**Natural-product glues** (all in the designed scope): IAC 1 entry (G1, small glue), FSC 17 entries / 31 molecules
(all `glue_like`, large glues), CW1 1, CX7 1, RAP 11 (ambiguous 2, bivalent_like 3, glue_like 6), FK5 7 (ambiguous 2,
bivalent_like 3, glue_like 2).

### 4b. Engagement diagnostic (adjudication follow-up, `dataset_analysis` §2b)

For the molecules flagged in adjudication as peripheral lipids (6jy4 CDL, 8zgt Y01, 8zet A86, 6vpv BCR, 9qqs A1JAX,
7jrg 3PE, 8oyi HXG; 56 molecules) and as catalytic transfer (4hpu ANP, 9exv FMN, 8g0l CMC; 5 molecules):

* The weaker side touches **2–20% of the molecule** for the lipids (`engaged_frac_b`), the same range as designed
  chemistry (median 0.07 for both the designed and the endogenous layer). This descriptor does **not** separate them.
* The share of the molecule touched by either protein (`union_frac`) does: designed median 0.58 (10th percentile
  0.26), endogenous 0.23, additive 0.20. The flagged lipids lie at 0.04–0.38, mostly below 0.27, which is typical of
  the lipid family (median 0.18), not exceptional within it.
* The three transfer cases are touched by the second protein at **one ligand atom through one residue** (two of the
  five molecules at three atoms / three residues).
* **Two of the flagged lipids are in the designed scope:** A1JAX (9qqs; spared by the cyclic-terpenoid refinement of
  §39, and in the UPS glue set through the MEGF8–MOSMO structures 9qqs, 9qru, 9qs6, 9qsh, 9qty) and HXG (8oyi).

## 5. Designed-chemistry scope (four terms, nine substructure families, with the refinements of §39–§40)

3,000 bridging CCDs → **2,321 in scope (77.4%)**, 679 excluded.

| Term | Excludes | Note |
|---|---|---|
| chemical class (`ligand_class` ∈ cofactor / lipid / saccharide) | 224 | |
| frequency (`frequency_in_pdb` > 60) | 227 | 76 also excluded by class; 151 caught only by frequency, all `unclassified` or `other` |
| substructure (RDKit) | 437 | 302 caught by this term and no other |
| named steroidal detergents (CCD list) | 5 (AJP, CHD, CPS, DXC, I7Y) | 2 caught by this term and no other |
| exempt from the frequency term | 3 (CFF, MTX, PAR) | named approved drugs |
| glycosides kept by the glycan family | 3 (AJP, F9R, IZL) | F9R (digitoxin) is in scope |

Substructure families that fired: acyl_lipid 245, glycerolipid 136, polyene 62, prenyl 61, tetrapyrrole 54,
detergent 41, metal_cluster 33, glycan 7, polyether 3. Excluded compounds by class: unclassified 402, cofactor 92,
lipid 75, saccharide 57, other (classified) 53.

⚠ **24 compounds have no ClassyFire answer on this run** (requests failed; labelled `unclassified`).

**Refinements of §39–§40** (Step 5.6b): 4 steroid hormones (ANO, EST, TES, Y4B) and 11 ring-bearing terpenoids
(9B0, A1AGD, A1JAX, CBO, CW1, CX7, ELJ, ET4, MQ7, SJT, ZEX) are kept out of the lipid class. **Still `lipid` with a
ring:** 36 compounds (Step 5.6b review list), unchanged in kind: detergents, carotenoids, prenyl quinones, CoA
thioesters, glycosylglycerols and phosphoinositides, glycosphingolipids (including JTM and JU4), retinal, A1EQ3,
pregnenolone sulfate (A8W) and digitonin (AJP).

**Peptide label** (≥ 5 α-amino-acid amide bonds, or ≥ 5 ring amides in a ring of ≥ 12 atoms): **23 compounds**
(23 in scope; 18 only by the ring criterion), in **25 entries**; cucurbit[8]uril (C8L, 0 α-amino-acid amide bonds) is
among them (§14). **Macrocycle label** (ring ≥ 12 atoms): 142 compounds (**122 in scope**), **1,246 entries**. The
compound notebook analyses **2,298 compounds** (2,321 − 23 peptides; 76.6% of all bridging CCDs).

**ClassyFire.** 3,000 CCDs with an InChIKey; 2,953 of 2,991 distinct InChIKeys answered from cache, 38 queried, 23
of those failed. 586 of 3,000 CCDs are classified (19.5%), 2,390 are not, and 24 have no answer. `ligand_class`:
unclassified 2,297, other (classified) 479, cofactor 92, lipid 75, saccharide 57. PDBe cofactors: 364 CCDs in 27
classes.

### 5a. Registry tier (Step 5.6d, `assumptions.md` §38)

| | Entries | % of all 11,121 | % of the 3,529 designed-scope entries | Compounds |
|---|---|---|---|---|
| **drug tier** | **843** | 7.6% | 23.9% | 366 |
| **registry tier** (drug included) | **2,382** | 21.4% | 67.5% | 1,496 |
| neither | 8,739 | | | 825 in-scope compounds without a tier |

Entries in a tier only through a peptide compound: 0 (drug), 2 (registry). Share of compounds linked, designed
scope (2,321) vs all bridging (3,000): drug 15.8% / 18.3%, registry 64.5% / 63.2%, ChEMBL 41.4% / 38.5%,
SureChEMBL 49.0% / 50.4%, PubChem 89.2% / 87.3%.

Against the UPS reference set (402 entries): drug tier ∩ UPS **33** (drug only 810, UPS only 369); registry tier
∩ UPS **249** (registry only 2,133, UPS only 153). *Derived:* 89.5% of the registry tier and 96.1% of the drug
tier lie outside the reference set. Figure 7A: designed-scope entries 390 inside / 3,139 outside.

The compounds putting the most entries into the drug tier: F9F (38 entries), T27 (31; rilpivirine), BO2 (29;
bortezomib), G4P (17; ppGpp), FSC (17; fusicoccin), DCQ (17; decylubiquinone), LOC (13; colchicine), F6F (12),
FOK (12; forskolin), RAP (11; rapamycin), JC9 (10), DHB (10). Per-year counts:
`outputs/registry_subset_by_year.csv` (2026 is partial); the linked share is plotted only for years with ≥ 20
designed-scope entries (27 of 40).

## 6. Compound-level numbers (designed scope, §5)

| | In scope | Unrestricted |
|---|---|---|
| Compounds with physchem data | 2,289 (of 2,298) | 2,966 of 3,000 |
| Lipinski Ro5 compliant (≥ 3/4) | 1,800 (78.6%) | — |
| Veber compliant | 1,444 (63.1%) | — |

Scoped medians (2,289 compounds): MW 386 Da, cLogP 2.14, TPSA 87.6 Å², 8 rotatable bonds, Fsp³ 0.36, 2 aromatic
rings, 1 stereocentre. 120 of the 2,289 points lie outside cLogP −2 to 10 or TPSA 0–400 Å² (9 modality-assigned);
Figure 6C, drawn from cLogP −4, reports **29 points outside its axes** in its title: quote 29 beside the figure.
Figure 6A covers 2,232 compounds in 3,369 entries; its legend counts entry–compound pairs per call: `glue_like`
3,133 (401 above 600 Da), `bivalent_like` 370 (211), `ambiguous` 122 (43).

**Per modality (UPS), scoped.** Out of scope: FAR and GRG among the 144 glue compounds; 0YT, 9C1, 9CD, FAR and GER
among the 73 hook compounds; none of the 81 PROTAC compounds.

| Modality (UPS) | Compounds | Scaffolds | Ro5 | Veber | Registered analogue |
|---|---|---|---|---|---|
| Molecular glue | 142 | 123 | 77.5% | 62.0% | 47.9% |
| PROTAC | 81 (80 in the Ro5/Veber table) | 80 | **1.2%** | 6.2% | 9.9% |
| Molecular hook | 68 | 44 | 60.3% | 47.1% | 67.6% |

### Scaffolds

| | In scope | Unrestricted |
|---|---|---|
| Murcko scaffolds | 1,419 over 3,213 entries | 1,415 over 9,746 entries |
| Hill q = 1 | 644.6 | |
| Inverse Simpson (q = 2) | 119.4 | |
| Top-scaffold share | 7.9% (benzene, 254 entries) | |
| Singleton share | 69.3% | |
| Rarefied richness at n = 150 | 123.3 | |

Entries carrying an in-scope bridging compound: **3,504** in the compound notebook, which sets the peptides apart;
**3,529** with them (`dataset_analysis`).

Per modality (UPS sets, scoped):

| Modality | Entries | Scaffolds | Hill q1 | Rarefied@150 | Top share |
|---|---|---|---|---|---|
| Glue | 208 | 123 | 88.4 | 95.7 | 5.8% |
| PROTAC | 106 | 80 | 65.4 | n/a (n < 150) | 11.3% |
| Hook | 74 | 44 | 31.3 | n/a (n < 150) | 17.6% |

Fragments: 303 unique named fragments overall; 2,586 Murcko scaffolds over all compounds. External-database links:
**2,102 of 2,298** in-scope compounds have cross-links (PubChem 89.1%, SureChEMBL 49.5%, ChEMBL 41.9%, Probes And
Drugs 33.9%, MolPort 25.7%, BindingDB 24.6%, DrugBank 15.6%, ClinicalTrials 6.9%, DrugCentral 4.4%).

### PDBe compound-endpoint coverage

Over 3,000 unique bridging CCDs:

| Endpoint | Covered | % of all | Absent | Failed | % of answered |
|---|---|---|---|---|---|
| substructures | 2,827 | 94.2% | 173 | 0 | 94.2% |
| summary | 3,000 | 100.0% | 0 | 0 | 100.0% |
| interactions | 2,979 | 99.3% | 13 | 8 | 99.6% |
| similarity | 2,188 | 72.9% | 812 | 0 | 72.9% |

54 answers served from cache, 11,938 written. The 8 persistent `interactions` failures survive the retry sweep, so
the coverage for that endpoint is a lower bound. Lookup tables: interactions 647,002 rows; similar compounds
717,072 rows.

## 7. Statistical results — on the independent unit

All *p* values are Benjamini–Hochberg adjusted within their declared family. Effect size is rank-biserial *r*.
Per-entry figures show the inflation and **must not be quoted**. Medians and *n* are systems (clusters) unless
stated. Full table: `outputs/binding_site_clustered_statistics.csv` (7 rows).

### 7.1 Hydrophobicity, UPS vs target (binding_site §3)

108 vs 93 systems; medians −0.871 vs 0.138; *r* = −0.362 (moderate); **p_adj = 1.01×10⁻⁵**; paired Wilcoxon on
the 86 shared clusters **p = 1.31×10⁻³** (the paired test is the one to quote). Per entry (inflated): 508 vs
395, *r* = −0.490, p = 1.23×10⁻³⁶. Unclustered, for contrast: medians −0.8 vs 0.2, *r* = −0.458, p = 2.20×10⁻³³.
Per-role means: UPS hydrophobicity −0.579, target 0.177. **The UPS-side surfaces are the more polar.**

### 7.2 Interface area (binding_site §5.3)

| Comparison | n (systems) | medians (Å²) | r | p_adj | per-entry (inflated) |
|---|---|---|---|---|---|
| glue vs PROTAC | 61 vs 31 | 792.9 vs 712.0 | 0.196 | 0.126 | r = 0.269, p = 1.4×10⁻⁴ |
| glue vs hook | 61 vs 21 | 792.9 vs 958.2 | −0.277 | 0.0901 | r = 0.042, p = 0.60 |
| **PROTAC vs hook** | 31 vs 21 | 712.0 vs 958.2 | **−0.499** (moderate) | **0.0076** | r = −0.263, p = 3.6×10⁻³ |

Cluster-level permutation test, glue vs PROTAC: p = 0.1082 (57 vs 29 clusters). Only **PROTAC vs hook** is
significant; glue vs PROTAC stays null, and glue vs hook is null. The hook result inherits §0c (60 of 84 UPS hooks
rest on a non-E3 protein) and its small system count (21). 26 peptide-partner rows are reported separately. The
comparison that is significant per entry and null per system is glue vs PROTAC (r 0.269 → 0.196).

### 7.3 H-bond asymmetry (binding_site §6.3)

| Comparison | n (systems) | medians | r | p_adj | per-entry r |
|---|---|---|---|---|---|
| glue vs PROTAC | 63 vs 31 | 0.500 vs 0.107 | **0.620** | **3.4×10⁻⁶** | 0.620 |
| hook vs PROTAC | 21 vs 31 | 0.667 vs 0.107 | **0.713** | **2.4×10⁻⁵** | 0.565 |
| glue vs hook | 63 vs 21 | 0.500 vs 0.667 | −0.287 | 0.0501 (null) | −0.061 |

Cluster-level permutation test, glue vs PROTAC: p = 0.0001 (58 vs 29 clusters). Glues and hooks concentrate their
H-bonds on the anchor protein; PROTACs spread them. 32 peptide-partner rows are reported separately (glue 15, median
0.696; hook 17, median 0.667). **Glue vs hook sits at p_adj 0.0501**, on the 0.05 line: report it as null and build
nothing on it.

### 7.4 Ubiquitination exclusion burden (clustered)

| Comparison | n | medians | r | p_adj |
|---|---|---|---|---|
| hook vs glue | 10 vs 38 | 0.287 vs 0.070 | 0.334 | 0.261 |
| hook vs PROTAC | 10 vs 21 | 0.287 vs 0.086 | 0.310 | 0.261 |
| glue vs PROTAC | 38 vs 21 | 0.070 vs 0.086 | −0.038 | 0.817 |

None survives. Per-target medians (descriptive): hook 0.212 (12 targets), PROTAC 0.086 (21), glue 0.064 (43).
76 (target, modality) pairings; 75 (98.7%) have ≥ 1 accessible site.

### 7.5 What changed in the statistics

| Claim | v1.1 | v1.2.0 (2026-11-11) | 2026-11-18 (builds of 11-27 / 11-30) | **2026-12-02** |
|---|---|---|---|---|
| Hydrophobicity UPS vs target | survives | survives (r −0.359) | survives (r −0.359) | survives (r −0.362) |
| H-bond asymmetry glue vs PROTAC | survives | survives (r 0.642) | survives (r 0.647) | survives (r 0.620) |
| H-bond asymmetry hook vs PROTAC | survives | survives (r 0.710) | survives (r 0.710) | survives (r 0.713) |
| H-bond asymmetry glue vs hook | null | null (p_adj 0.058) | null (p_adj 0.065) | null (p_adj 0.050) |
| Interface area glue vs PROTAC | null | null (p_adj 0.086) | null (p_adj 0.093) | null (p_adj 0.126) |
| Interface area glue vs hook | null | null (p_adj 0.086) | null (p_adj 0.093) | null (p_adj 0.090) |
| Interface area PROTAC vs hook | null | significant (0.0071) | significant (r −0.502, 0.0071) | **significant** (r −0.499, 0.0076) |
| Exclusion burden | null | null | null | null |

**Every result keeps its direction and significance.** The reference set changed by three glue and two PROTAC
entries and one glue system; the effect sizes move in the second decimal. The three results stable across *all*
builds are hydrophobicity and the two PROTAC H-bond comparisons; the glue-vs-hook results sit near the 0.05 line —
do not build an argument on them.

Other binding-site numbers: 776 of 936 sites scored for druggability (160 skipped, fewer than 3 contacting
residues). Role sites: 936 = 903 protein-side + 33 peptide-side; by modality 476 glue (461 protein + 15 peptide),
218 hook (200 + 18), 242 PROTAC (all protein). P1/P2 vs UPS/other concordance: **41.8%** over 936 entity-ligand rows
(glue 48.3%, hook 28.4%, PROTAC 40.9%); per UPS/target pair (`dataset_analysis` §8): 39.4% of 411 pairs.
Water-contact outliers: 49 entries at or above the 90th percentile (11 contacts). Figure 4E, observations per system:
3.26–4.49 (hydrophobicity 903 / 201 = 4.49; interface area 3.26–3.29; H-bond asymmetry 3.51–3.88).

## 8. Interface geometry (PISA)

Whole build (11,121 entries; all retrieved in this run):

| Fetch status | Entries | | Mechanism call | Entries |
|---|---|---|---|---|
| ok | 7,858 | | direct contact | 5,956 |
| no_interface | 2,441 | | no contact | 2,441 |
| not_found | 688 | | weak / ambiguous contact | 1,902 |
| too large (skipped) | 134 | | no PISA data | 822 |

UPS reference set (402 entries, one modality label each): ok 395, no_interface 7; direct 236, weak 159, none 7.
Contact present: glue 211 of 217 (97.2%), hook 82 of 82 (100%), PROTAC 102 of 103 (99.0%). **Presence of a direct
P1–P2 interface is an integrity check, not a discriminator.** No covalent or disulfide bond lies at any P1–P2
interface.

### 8a. The mechanism call is decided by the p-value cut

| `min_area` | `max_p_value` | Direct share (402 UPS entries) |
|---|---|---|
| 200 | 0.50 *(default)* | **58.7%** |
| 500 | 0.50 | 53.0% |
| 200 | 0.10 | 1.7% |
| 200 | 0.05 | **0.0%** |

Tightening the p cut costs **58.0 points**; tightening the area cut costs **5.8**. Of the 159 weak-call entries,
**158 fail the p-value bar** (every one with a p-value present and above 0.5, none missing) and **one fails on area
alone**. By modality at the default cut: glue 65.9% direct, PROTAC 51.5%, hook 48.8%; at p ≤ 0.05 all three are 0.0%.
State the cut, call the split non-discriminating, and **do not call the split area-based**.

## 9. Conservation

| Layer | Coverage |
|---|---|
| Whole pipeline, protein–ligand | 11,121 / 11,121 entries with API data; 11,115 (99.9%) with ≥ 1 non-null average; sites 270,944 / 271,877 (99.7%) |
| Whole pipeline, protein–protein | layer available for 7,035 structures; 6,981 entries with ≥ 1 scored interface entity |
| UPS subset, protein–ligand | 907 of 936 sites with scores (96.9%) |

On sites scored on both interfaces: median protein–ligand **0.862**, protein–protein **0.463**; **22.4% of sites
(n = 738)** have a protein–protein interface *more* conserved than the protein–ligand site. Median protein–protein
conservation by role: glue target 0.409 / UPS 0.436; hook 0.909 / 0.455; PROTAC 0.490 / 0.444.

## 10. UniProt numbering and annotation overlap (binding_site §12)

| | Sites with a validated map | Annotated | Overlapping an annotation |
|---|---|---|---|
| UPS | 514 | 294 (57%) | 138 (27%) |
| Targets | 402 | 133 (33%) | 61 (15%) |

**471 of 602 annotated positions (78%) are never contacted, across 68 proteins.**

Numbering validation (776 sites, 116 proteins): alignment 716 (92.3%), identity 55 (7.1%), unvalidated 3 (0.4%),
unavailable 2 (0.3%); 5 sites (0.6%) could not be converted. Offsets run from −202 through a median of 6 to +5,924;
22.6% need no shift. The residue labels read as UniProt positions match at **8.0% (target) and 11.6% (UPS)** — the
coincidence background; after mapping 99.2% and 99.5%. 916 of 936 sites (97.9%) have a validated map; 7,896 contact
residues are converted and 103 have no UniProt counterpart.

**Whole-database numbering (Step 5.6c).** `df_final_all` carries 272,762 residue-contact sites; **271,396 (99.5%)**
are converted (alignment 127,857; identity 143,539; unvalidated 1,272; unavailable 94); 1,630,650 entity positions
map to 1,618,416 UniProt positions (11,177 without a canonical counterpart). Bridge scope: 7,392 accessions, 12,409
(accession, construct) pairs; 7,390 sequences held, 2 confirmed unavailable (I7MLU7, Q239R1), 0 unanswered. Offsets
over 5,949 proteins run from −819 through a median of 0 to +6,826; 58.2% need no shift.

## 11. E3 landscape (see §0c)

464 (E3, target) rows (glue 234, PROTAC 121), 53 both-UPS pairs, 464 E3 accessions resolved. **242 of 464
(52.2%)** have the UPS protein mis-ranked as P2 and are corrected, which is why the cluster key is derived from UPS
membership and not from P1/P2 rank. Most frequent UPS-annotated protein: RASK 88 entries (not an E3).

## 12. Ubiquitination sites

| | |
|---|---|
| PhosphoSitePlus parse yield | 98,094 / 98,094 eligible human `-ub` rows (100.0%) from 126,434 raw; 1,497 with LT_LIT evidence |
| Full sources | PSP 98,094 sites / 12,466 proteins; mUbiSiDa 111,207 / 30,142; Kim et al. 15,981 proteins (protein-level) |
| Coverage of this dataset's 143 proteins | PSP 1,495 sites on 113; mUbiSiDa 831 on 87; UniProt 1,292 (1,689 incl. predicted) on 110; Kim 39 |
| Lysine-identity QC | 1,922 / 1,929 (99.6%; 7 dropped) |
| Sites retained | 1,927 on 115 proteins |
| Cross-database support | 1 source 620 (32.2%), 2 sources 822 (42.7%), 3 sources 485 (25.2%) |
| Evidence tiers (dataset proteins) | High 964 (50.0%), Medium 727 (37.7%), Low 236 (12.2%) |

### Accessibility classification

1,125 (protein, position) pairs on 65 targets: accessible 1,039, near-interface excluded 47, at-interface excluded
39; **geometry-dependent 63** (Figure 9: always accessible 976, always occluded 86, geometry-dependent 63).

**711 high-priority sites across 62 targets.** Cross-confirmed by ≥ 2 sources: 3,231 (64.1%). Of the 374 target
sites with at least one known ubiquitination site, 370 have validated numbering and were classified, **368 have an
accessible site** and 2 have all known sites excluded (one at-interface, one near-interface); 368 target binding
sites have protein–protein interface residues contributing to the exclusion. 15 recruited targets have no
residue-level ubiquitination data (1 with Kim protein-level evidence). 31 unique E3 / substrate receptors after
contact-based resolution. E2 co-crystallised in 2 of 402 structures.

### 3D validation of the exclusion buffer

85 sites from 30 structures (4 of 40 sampled pairs skipped, no binding-surface Cα):

| Class | n | Median Cα distance | < 10 Å | > 20 Å |
|---|---|---|---|---|
| Near-interface excluded | 40 | **5.6 Å** | 100% | 0% |
| Accessible | 45 | **21.6 Å** | 4.4% | 55.6% |

Two fold-back cases are reported individually: KC1A (9oty pos 65) 8.5 Å, NEK7 (9h59 pos 74) 9.3 Å.

## 13. Benchmarks

### 13a. External gold standards

| Source | Recovered | Recall | in glue / PROTAC / hook (UPS) |
|---|---|---|---|
| TPDdb | 142 / 188 | 0.755 | 68 / 0 / 1 |
| PROTAC-DB 3.0, PROTAC set | 27 / 37 | 0.730 | 1 / 26 / 0 |
| PROTAC-DB 3.0, glue set | 269 / 341 | 0.789 | 81 / 13 / 24 |
| **Union of all three** | **362 / 483** | **0.749** | 85 / 39 / 24 |
| Listed in ≥ 2 sources | 76 / 83 | **0.916** | 65 / 0 / 1 |

Of the 362, 146 are in a UPS modality subset and 216 are recovered at the broad level only. Recall is unchanged from
the build of 2026-11-30. Source agreement is low: TPDdb and the PROTAC-DB glue set share 83 structures (Jaccard
0.186); the PROTAC-DB PROTAC set shares 0 with both. Listed only by one source: TPDdb 105, PROTAC-DB PROTAC 37,
PROTAC-DB glue 258. Keyword searches on the same denominator: any of three 109 / 483 (0.226), "glue" 74 (0.153),
"degrad" 74 (0.153), "protac" 25 (0.052).

**Miss breakdown — quote this one.**

| Outcome | n | Share | Stage |
|---|---|---|---|
| recovered | 362 | 74.9% | — |
| not_a_ternary_candidate | 54 | 11.2% | the curated row itself |
| ligand_entity_not_shared | 41 | 8.5% | Step 2 |
| no_uniprot_accession | 11 | 2.3% | Step 2 |
| shared_ligand_too_light | 7 | 1.4% | Step 2 |
| outside_structural_prefilter | 6 | 1.2% | Step 1 |
| no_bridging_instance | 1 | 0.2% | Step 4 (by design) |
| unexplained | 1 | 0.2% | 7qi1 (no bridging compound, by hand) |

Rolled up: 417 (86.3%) recovered or correctly excluded, 65 (13.5%) excluded by a scope choice, 1 (0.2%) needing
attention (7qi1, explained by hand). The structure in `no_bridging_instance` is not printed; on the build of
2026-11-30 the one Step 4 miss was 7jux (QOM contacts one protein). Per-structure output:
`outputs/external_validation_miss_analysis.csv`. The history of the miss classification (the corrected diagnostic
of 2026-11-28 and the weight fallback) is in `CHANGELOG.md`.

### 13b. Keyword comparison against the internal reference set

Release 2026-12-02, retrieved in this run (83 pages). The baseline holds **75,233 entries (158,556 entities)**, the
same as Step 1. Every validated entry is in the baseline (pre-filter false negatives 0). Reference: the 402-entry UPS
set (3.6% of the 11,121 entries).

| Keyword | Hits | Recall vs reference | In-reference share | F1 | Whole-DB recall | Agreement with pipeline |
|---|---|---|---|---|---|---|
| glue | 265 | 0.211 | 0.321 | 0.255 | 0.014 | 0.604 |
| protac | 108 | 0.142 | 0.528 | 0.224 | 0.005 | 0.565 |
| degrad | 653 | 0.318 | 0.196 | 0.243 | 0.019 | 0.329 |
| glue \| protac | 372 | 0.351 | 0.379 | 0.364 | 0.020 | 0.591 |
| any | 910 | 0.448 | 0.198 | 0.274 | 0.030 | 0.368 |

`degrad`: 215 true positives, 100 also found by glue/protac, **115 unique rescues**; 438 (67.1%) of its hits are not
retained by the pipeline (423 `degrad`-exclusive); rescue per extra review 0.26. Keyword-only records: 575 (glue only
101, protac only 36, degrad only 423, glue+degrad 4, protac+degrad 11). Combined recall by dataset: UPS glue 0.447,
UPS PROTAC 0.745, bivalent broad 0.182, glue broad 0.040, hook broad 0.038, hook UPS 0.048, whole database 0.030.
Per keyword: glue vs UPS glue 0.359, protac vs UPS PROTAC 0.519. False negatives: 10,786 of 11,121, all wording false
negatives. This benchmark is **not independent of the method under test**; §13a is the one to lead with.

### 13c. Precision — adjudicated on the build of 2026-11-30 ⚠

The worklist in `outputs/` was drawn on the **build of 2026-11-30** (PDB release 2026-11-18; seed 20261019, 25 per
stratum over broad_only 10,654, glue 209, protac 108, hook 84) and adjudicated by hand; **98 of 100 rows are
complete** (2 in broad_only blank). The cell does not redraw it, and warns that it belongs to another build: on this
build the strata hold 10,719 / 212 / 84 / 106 entries, and 22 of the 25 PROTAC rows are still in their stratum. Quote
the figures as "on the build the sample was drawn from".

| Stratum | Population | n | Structural precision (95% CI) | Induced-proximity precision (95% CI) |
|---|---|---|---|---|
| broad_only | 10,654 | 23 | 72.7% [0.52, 0.87] (16 TP, 6 FP, 1 unsure) | 40.9% [0.23, 0.61] (9 TP, 13 FP, 1 unsure) |
| glue | 209 | 25 | 100.0% [0.87, 1.00] | 92.0% [0.75, 0.98] |
| protac | 108 | 25 | 100.0% [0.87, 1.00] | 100.0% [0.87, 1.00] |
| hook | 84 | 25 | 91.7% [0.74, 0.98] (22 TP, 2 FP, 1 unsure) | 91.7% [0.74, 0.98] |
| **Overall (population-weighted)** | | 98 | **73.7%** (worst case 70.6%) | **42.8%** (worst case 41.1%) |

False positives by reason: structural — single_protein_pocket 4, other 4; induced proximity — cofactor_ride_along 9,
single_protein_pocket 4, other 4. Under the structural reading the 9 `cofactor_ride_along` rows count as true
positives. The modality strata carry the claims about designed chemistry; the broad set is where the structural
definition admits background. The earlier sample (v1.1 build, 100 rows) gave 91.9% structural and 11.8%
induced-proximity precision; that remains a statement about that build.

---

## 14. Provisional or invalid items — check before quoting

| Item | Status | What to do |
|---|---|---|
| Release label (header) | data of release 2026-12-02, stamped `2026-02-12`; the title of Figure 1A prints "PDB release 2026-02-12" | set `PDB_RELEASE_DATE = "2026-12-02"`, rename the caches, re-run from cache, the snapshot cell and `dataset_analysis` (Figure 1) |
| Figure 10C legend | prints "no uniprot accession" in lower case | cosmetic; capitalise UniProt in the label map of the Figure 10 cell |
| Snapshot commit (header) | `pipeline_git_dirty: true` | commit, then re-run the snapshot cell |
| Precision (§13c) | adjudicated on the build of 2026-11-30, 98 of 100 rows | finish the 2 rows; quote as a property of that build, or redraw on this one |
| A1JAX and HXG (§4b) | flagged in adjudication as peripheral lipids, both in the designed scope; A1JAX is in the UPS glue set (MEGF8–MOSMO, 5 entries) and tops the druggability ranking | identify A1JAX and HXG in the CCD; if they are a detergent aglycone or a short-chain phospholipid, add them to the scope rule |
| Peripheral lipids and catalytic transfer (§4b) | no contact descriptor separates the flagged lipids from the lipid family; the transfer cases touch the second protein at one atom | report as a limit of a structural definition; add an adjudication category for co-substrates at catalytic interfaces |
| UPS definition (§0c) | decided: "ubiquitin-pathway-annotated" throughout | keep the wording consistent |
| Macrocyclic natural glues (§14a) | 8 of 22 rapamycin/FK506 bound molecules called `bivalent_like`, 4 `ambiguous` | report as a known limit of the call |
| Auxin / TIR1 (§14a) | 3 of the 5 structures validated, all `glue_like` | why 2p1m and 2p1p left the build is not printed |
| MoA rule (§3) | B3 fixes PROTAC sensitivity (23/24 entries) and costs glue specificity (29/47) | report both rates |
| H-bond asymmetry glue vs hook (§7.3) | p_adj 0.0501 | report as null |
| 8 persistent `interactions` failures (§6) | unresolved | coverage for that endpoint is a lower bound |
| Two accessions with no UniProt sequence (I7MLU7, Q239R1) | unresolved | unavailable in the numbering audit |
| ClassyFire (§5) | 24 compounds without an answer | re-run Step 5.6b and everything downstream |
| Macrocycle entries (§1, §5) | 1,246 entries against 784 on 2026-11-30, with 142 against 138 compounds | compare the `macrocycle_ligand_ccds` of the two builds |
| Peptide label (§5) | cucurbit[8]uril (C8L) is labelled a peptide by the ring-amide criterion (urea bonds) | exclude N–C(=O)–N from the ring-amide count |
| Scope judgment call (§5) | A8W (pregnenolone sulfate) stays `lipid` | confirm |
| Registry tier (§5a) | drug-tier leaders include ppGpp, fusicoccin and forskolin | call it "registry-linked", not "drugs" |
| 24 in-scope single-metal compounds | decision pending | decide |
| LRM (1,825 Da) | above the 1,700 Da cap; kept out | none |

### 14a. The three open checks (`external_validation`, this build)

**1. Rapamycin, FK506 and analogues.** Four CCDs are in the build: RAP, RAD (C49-methyl rapamycin), ARD
(C15-methylthienyl rapamycin) and FK5. They make **22 bound molecules in 22 entries**, all macrocycles (largest ring
29 atoms for the rapamycins, 21 for FK5):

| Call | Bound molecules | Rule |
|---|---|---|
| `glue_like` | 10 | G3 8, G1 2 |
| `bivalent_like` | **8** | B1 5, B3 3 (1nsg, 4drj, 6m4u) |
| `ambiguous` | 4 | none (1tco, 21kr, 5gpg, 9chx) |

The call is a **contact-geometry** call, and a large macrocycle that presents two separated faces to FKBP12 and to
mTOR or calcineurin looks two-ended to it; this is the clearest case of the call disagreeing with established
pharmacology. The protein-side search finds 96 entries with an immunophilin, 26 with calcineurin or mTOR, 19 with
both; beside the four CCDs they hold KXX (7u0t), XYU (8er6, 8era), XZ3 (8er7) and 0AN (8ppz). Cyclosporin is not in
the build (deposited as a peptide polymer).

**2. Same-compound labels in the designed scope:** 62 of 459 (13.5%; 364 structures); peptides apart 61 of 457
(13.3%); modality-subset molecules 60 of 432 (13.9%). Over all bridging compounds 256 of 908 (28.2%).

**3. Auxin / TIR1.** All five TIR1–auxin structures 2p1m–2p1q are Step 1 candidates. **Three are in the build** —
2p1n (CFA, 2,4-D), 2p1o (NLA) and 2p1q (IAC) — each with TIR1_ARATH and IAA7_ARATH, each bound molecule `glue_like`
by rule G1, each in `small_glues`. 2p1m and 2p1p left at a later stage.

## 15. Numbers that changed

| Figure | v1.1 | v1.2.0 (2026-11-11) | v1.2.1 (2026-11-18) | 2026-11-30 (weight fallback) | **2026-12-02 (v1.3.0)** |
|---|---|---|---|---|---|
| Validated entries | 8,234 | 10,793 | 10,838 | 11,055 | **11,121** |
| At ≥ 2 residue contacts | 5,953 | 7,533 | 7,564 | 7,761 | **7,822** |
| Step 1 candidates | 30,160 | 74,856 | 75,017 | 75,017 | **75,233** |
| Step 2 output | 10,467 | 13,331 | 13,374 | 13,716 | **13,757** |
| Bound molecules | — | — | 106,492 | 108,997 | **114,054** |
| Bridging compounds | — | — | 2,936 | 2,980 | **3,000** |
| UPS reference set (entries / systems) | — / 90 | — / 115 | 401 / 115 | 401 / 115 | **402 / 115** |
| Glue (UPS) | 160 | 215 | 214 | 214 | **217** |
| PROTAC / bivalent (UPS) | 117 | 108 | 108 | 108 | **106** |
| Hook (UPS) | 46 | 84 | 84 | 84 | 84 |
| Hook (broad) | — | 972 | 977 | 1,139 | **1,146** |
| Small glues (broad / UPS) | — | 2,733 / 169 | 2,739 / 169 | 2,729 / 169 | **2,746 / 170** |
| Large glues (broad / UPS) | — | 853 / 46 | 856 / 45 | 915 / 45 | **930 / 47** |
| Bivalent (broad) | — | 437 | 440 | 454 | **457** |
| `bivalent_like` entries | — | 562 | 572 | 598 | **583** |
| CCDs in designed scope | 1,952 (80.5%) | 2,362 (80.3%) | 2,296 (78.2%) | 2,311 (77.6%) | **2,321 (77.4%)** |
| Same-compound conflicts, designed scope | — | not run | 61 of 456 (13.4%) | 62 of 459 (13.5%) | 62 of 459 (13.5%) |
| Topology, two-partner (corrected) | 3,176 (38.6%) | 4,065 (37.7%) | 4,076 (37.6%) | 4,199 (38.0%) | **4,209 (37.8%)** |
| Glue Ro5 (UPS, scoped) | 82.5% | 79.4% | 79.6% | 79.6% | **77.5%** |
| PROTAC Ro5 | 2.4% | 1.2% | 1.2% | 1.2% | 1.2% |
| Median resolution | 2.74 Å | 2.80 Å | 2.80 Å | 2.79 Å | 2.79 Å |
| Direct-contact share (default cut) | 59.3% | 58.6% | 58.9% | 58.9% | **58.7%** |
| External recall, union | 0.393 | 0.743 | 0.743 | 0.749 | 0.749 |
| Curated-label agreement (systems) | — | 77.1% (34) | 77.1% (34) | 77.8% (35) | **77.1% (34)** |
| H-bond asymmetry glue vs PROTAC | r 0.329 | r 0.642 | r 0.647 | r 0.647 | **r 0.620** |
| Interface area PROTAC vs hook | null | p_adj 0.0071 | 0.0071 | 0.0071 | **0.0076** |
| E3 landscape rows | 390 | 463 | 463 | 463 | **464** |
| 3D accessible / near-interface median | 22.2 / 5.7 Å | 21.4 / 5.8 Å | 21.4 / 5.8 Å | 21.4 / 5.8 Å | **21.6 / 5.6 Å** |
| Endogenous-layer entries | — | — | — | — | **5,381 (48.4%)** |
| Precision, structural / induced proximity | 91.9% / 11.8% (v1.1 sample) | — | — | **73.7% / 42.8%** (sample of this build, 98/100) | — |
| Tests | 157 | 463 | 603 | 644 | **662** |

The headline for the manuscript, true on 2026-12-02: **the build moved by two PDB releases, and nothing in the
analysis changed**. Every statistical result keeps its direction and its significance, every modality definition is
unchanged, and the two things that still decide what the numbers mean are the per-bound-molecule unit (§0d) and the
breadth of the UPS annotation (§0c).
