# ProxiPDB

A structural database of **induced-proximity ternary complexes** mined from the Protein Data Bank:
structures in which a single small-molecule ligand bridges two distinct proteins — the mechanism
behind molecular glues, PROTACs and covalent molecular hooks.

Membership is decided **structurally, at the level of the individual bound-molecule instance**: an
entry is kept only when one physical ligand copy is confirmed to contact at least two distinct
protein entities. That is the test metadata alone cannot make.

**Current build:** v1.3.0 (the unreleased changes of `CHANGELOG.md`) · PDB release 2026-12-02, built
2026-12-02 · **11,121 validated entries** (7,822 with ≥ 2 contact residues per protein) · 114,054 bound
molecules · 3,000 bridging compounds. Authoritative counts for any build are in `outputs/SNAPSHOT.json`.

**Browse online, without installing anything:** https://melschneider.github.io/proxipdb-browser/ (a read-only view of the v1.3.0 data deposit).

Two of the unreleased changes move the build, so a build made before 2026-11-30 is not comparable entry for
entry:

* **Step 2 ligand-weight fallback** (`assumptions.md` §41). Where the search index lists no weight for
  a component, the weight is read from its PDBe compound record, so a heavy ligand is no longer taken
  for 0 Da and dropped. 60 components in 1,516 entries on release 2026-12-02; BIRD (`PRD_*`) components are
  not resolved this way.
* **Step 4 no-binding-site-record rule** (§42). An entry whose every protein entity returns 404 while
  the entry itself answers is recorded as having no site data and is not validated (53 entries on release 2026-11-18, none on 2026-12-02);
  any other unanswered request is retried, and the step raises rather than building on a shortfall.

---

## Quick start

```bash
git clone https://github.com/melschneider/PDB_Induced_Proximity_Complexes.git
cd PDB_Induced_Proximity_Complexes

uv sync && uv run jupyter lab          # or: conda env create -f environment.yml
```

Run the pipeline first, then any analysis notebook:

```
notebooks/ProxiPDB_pipeline.ipynb      # builds everything into outputs/
```

The analysis notebooks have **no order between them** — each reads `outputs/` and nothing else.

### External data

`ubiquitination_analysis.ipynb` and `external_validation.ipynb` need six files that licensing
prevents us from shipping: the PhosphoSitePlus, mUbiSiDa and Kim et al. ubiquitination datasets, and
the TPDdb and PROTAC-DB benchmark files. Download them into `external_data/` before running those
two notebooks —
[`external_data/README_external_data.md`](external_data/README_external_data.md) gives the source,
the procedure and the exact filename for each.

The pipeline itself and the other four analysis notebooks need none of them. **A missing benchmark file does not stop a run**; it lowers the denominator and is reported in the provenance table, so check that table before quoting a recall figure.

---

## Notebooks

| Notebook | What it does |
|---|---|
| `ProxiPDB_pipeline.ipynb` | **Builds the database.** PDB search → filtering → instance-level interface validation → biological and structural annotation → modality subsets. Produces `df_final_all` and all companion tables. |
| `dataset_analysis.ipynb` | Population statistics: growth, resolution, E3 and target landscapes, contact asymmetry, co-occurrence; §2b checks the mechanism call against the size label and lists compounds that act under different calls. |
| `small_molecule_compound_analysis.ipynb` | Bridging-compound chemistry: physicochemical properties, drug-likeness, Murcko scaffolds, fragments, interaction fingerprints, cross-database links. |
| `binding_site_analysis.ipynb` | Binding-site geometry and chemistry, PISA interfaces, conservation, UniProt-annotation overlap. Carries the project's statistics. |
| `ubiquitination_analysis.ipynb` | Ubiquitination-site accessibility in the ternary-complex context, with evidence tiers and a 3D validation. |
| `keyword_search_comparison.ipynb` | Benchmark against naive PDBe keyword search. |
| `external_validation.ipynb` | Recall against TPDdb and PROTAC-DB 3.0, with a per-miss diagnosis, plus the hand-adjudicated precision audit. |

### Before a release run

- In `keyword_search_comparison.ipynb` set `PDB_RELEASE_DATE` to the pipeline's release. Its hits are
  cached per release (`keyword_search_pdbe_<release>.pkl`, written page by page), so nothing needs deleting;
  `FORCE_REFETCH = True` retrieves again.
- Set the release once, in the *Pipeline settings* cell at the top of `ProxiPDB_pipeline.ipynb`:
  `PDB_RELEASE_DATE` (the wwPDB Wednesday release the build belongs to) and `FORCE_REFETCH`.
  Every step that reads from the PDB keeps a cache named `<step>_<release>.pkl`, so a rerun reuses
  what is unchanged and a new release cannot pick up an old release's data. `FORCE_REFETCH = True`
  retrieves everything again. PDBe serves only its current release: a date older than the current
  one is a label for caches you already hold, and the notebook warns when it would not be.
- Keep the cache files of the release you build — they protect compound coverage from transient
  network failures and make a rerun fast.
- Each cache prints one line when its step starts: how many entries it loaded, or why it is
  empty (no file yet, a file for another release, a file that could not be read, `FORCE_REFETCH`).
  If a step reports `0 entries from cache`, read that line first. Steps 4 and 5.5 write their cache
  every 1,000 entries, so an interrupted run resumes. The UniProt entry names (Step 5.3) are kept
  in `outputs/uniprot_entry_names.pkl`, which does not depend on the release.
- Step 2 prints the ligand codes whose weight it filled from the compound records, and Step 4 prints
  the entries with no binding-site record; both counts are written to `outputs/SNAPSHOT.json`
  (`step2_weight_fallback`, `step4_no_site_data_entries`). Read them before quoting the funnel.
- Full procedure, including the two acceptance tests to read after a build:
  [`PIPELINE_NOTES.md`](PIPELINE_NOTES.md) §9.

---

## Key outputs

All in `outputs/`.

| File | Content |
|---|---|
| `df_final_all.csv` / `.pkl` | The master table — every validated entry with all annotations, including the entry labels `has_peptide_partner` (a partner of 300–2,000 Da, e.g. a 14-3-3 client peptide), `peptide_ligand`, `macrocycle_ligand` and `registry_tier` |
| `df_small_glues*.pkl`, `df_large_glues*.pkl`, `df_bivalent.pkl`, `df_protac_ubipathway.pkl`, `df_mhook*.pkl` | Modality subsets; `*_ubipathway` adds the UPS filter |
| `df_peptide*.pkl` | Rows whose bound molecule is a peptide (`peptide_ligand`); that molecule is **not** in the glue, bivalent or hook subsets (Step 6.1 moves it here; the other molecules of its entry stay where they belong) |
| `bound_molecule_moa.csv` / `.pkl` | One row per bound molecule (`pdb_id`, `bm_id`, `ccd_code`): its own mechanism call, weight, flags, the subsets it is in and why it is in none. Use it to find the molecule behind any row |
| `compound_*.csv` / `.pkl` | Six compound lookup tables: fragments, scaffolds, summary, interactions, similar compounds, chemical class |
| `SNAPSHOT.json` | Build provenance — **quote entry counts from here, not from this README** |
| `figures/` | Publication figures (PDF + PNG) |

> **Load `.pkl`, not `.csv`, when you need the nested columns.** CSV stringifies the dict-valued
> columns; recover them with `ast.literal_eval` or `json.loads`.

### Modality definitions

| Subset | MW | Definition |
|---|---|---|
| `df_small_glues` / `df_small_glues_ubipathway` | 150–600 Da | Small compounds, whatever their mechanism call. Compounds this light are labelled `size_excluded_bivalency`: too small to hold two binding ends and a linker |
| `df_large_glues` / `df_large_glues_ubipathway` | 600–1700 Da | Large compounds with `moa_call == glue_like` and `size_excluded_bivalency == False` |
| `df_bivalent` / `df_protac_ubipathway` | 600–1700 Da | Large compounds with `moa_call` `bivalent_like` or `ambiguous`: candidate bifunctional molecules; the UPS-filtered subset is the PROTAC set |
| `df_mhook` / `df_mhook_ubipathway` | 150–1700 Da | Covalent hooks, defined by a covalent protein–ligand bond |

**The subsets are built per bound molecule** (CCD code + `boundMoleculeId`). An entry that holds molecules of different kinds is one row in each subset one of its molecules belongs to, and each row holds only the molecules of that subset (`subset_bm_ids`, `subset_ccd_codes`, `moa_bm_id`, `moa_ccd_code`); a row's `moa_call` is the call of those molecules. Count entries with `pdb_id.nunique()`.

A number of the subsets counts **rows (= entries) or bound molecules**: on the build of 2026-12-02 the small glues
are 2,746 entries and 9,155 molecules, so say which one you mean (`dataset_numbers.md` §0d).

**A molecular glue is `df_small_glues` ∪ `df_large_glues`.** The two sets can share an entry (a
structure holding a small and a large compound, one row in each, each with its own molecule), so do not add their counts;
`scripts/modality_sets.py` (`load_modality_frames`, `union_glues`, `overlap_report`) combines them the
way the analysis notebooks do.

**Naming trap:** the bivalent set is `df_protac` in Step 6.1's code but is saved as
`df_bivalent.pkl`; load that file. "PROTAC" encodes a degradation aim, so only the
UPS-filtered subset carries the name (`df_protac_ubipathway.pkl`).

The file names `df_bivalent.*`, `df_protac_ubipathway.*` and `df_mhook*.*` are the same as in v1.1, but the
content differs (600 Da boundary, `moa_call` columns). A copy left over from a v1.1 build is refused by
`scripts/modality_sets.py` and skipped by the benchmark notebooks; re-run Step 6.1 or delete it. Files
named `df_mglue*` belong to earlier builds and are stale.

**Mechanism call.** Every entry carries `moa_call` ∈ {`glue_like`, `bivalent_like`, `ambiguous`}
(Step 5.5b), made from the ligand atoms each protein touches: a shared or neighbouring set of atoms
means the proteins sit on one face of the ligand (`glue_like`); separate patches joined by a stretch
that neither touches mean two ends and a linker (`bivalent_like`); anything the contacts do not
settle is `ambiguous`. `moa_basis` records why. The molecular weight does not enter the call. It sets
a separate true/false column, `size_excluded_bivalency` (every bridging compound of the entry is
lighter than `MOA_SIZE_EXCLUSION_DA`, 600 Da), which should always go with `glue_like`:
`dataset_analysis.ipynb` §2b checks that and lists the exceptions. The same section lists compounds
(CCD codes) that act under different calls in different structures, with the PDB IDs. The thresholds
are declared, not fitted, and `external_validation.ipynb` §7 scores them against curated labels.
Report the `ambiguous` share beside any conclusion drawn from the call. On the build of 2026-12-02 it agrees with
curated labels in 77.1% of 34 independent systems (23 of 24 curated PROTAC entries and 29 of 47 curated glue
entries are called as curated): the call is a contact-geometry call, not a PROTAC detector, and it trades
specificity for sensitivity (`dataset_numbers.md` §3). The 600–1700 Da split
between large glues and bivalent molecules follows this call; the smallest known bivalent PROTAC is
about 650 Da, which is why 600 Da is the size boundary.

---

## Three things to know before using the data

These are the ones that change how a number should be read. The full technical reference is
[`assumptions.md`](assumptions.md).

**1. Membership is structural, so the database is broader than targeted degradation.**
Once compounds found in more than 60 PDB entries are set aside, 56.5% of entries retain no bridging molecule
at all, and 68.4% hold no compound of the designed scope. Endogenous molecules — lipids, glycans, tetrapyrroles,
metal clusters, carotenoids, cofactors — bridge proteins in 48.4% of entries (`assumptions.md` §43); not every such
bridge is induced proximity (peripheral membrane lipids and co-substrates at catalytic interfaces are among them).
The designed, UPS-associated core is 402 entries (build of 2026-12-02); because the UPS annotation also admits
non-E3 proteins (KRAS, PIN1, prenyltransferase), 67 of 217 glue, 60 of 84 hook and 33 of 106 bivalent UPS entries
rest only on such a protein, so read "UPS" as *ubiquitin-pathway-annotated*, not as *E3 ligase*. A hand-adjudicated
sample of 100 entries of this build, population-weighted, puts **structural precision** (one ligand copy bridges two
distinct proteins) at **83.2%** and **induced-proximity precision** (the association depends on the ligand, designed
or natural) at **24.0%**. The gap is the broad set (21.7% induced proximity); the modality subsets reach 100%
(PROTAC), 82.6% (glue) and 65.2% (hook). Each row is judged first for the interaction, then for whether the
association depends on the ligand (`assumptions.md` §29c; `dataset_numbers.md` §13c).
Use the modality subsets for degrader work, not the master table.
Entries that rest on a peptide-sized partner (614 on this build) carry `has_peptide_partner`; filter on it for
protein–protein comparisons.

**2. Statistics are reported per independent (E3, target) system, not per structure.**
402 UPS entries reduce to **115 independent systems**. Per-entry tests overstate their degrees of
freedom several-fold. `scripts/cluster_stats.py` implements this and every reported comparison
goes through it.

**3. Residue positions come in three numbering frames, and every column says which.**
`_entityseq` (what the structural services return), `_uniprot` (what external annotation uses),
`_author` (coordinates). The release ships both the entity-sequence and UniProt frames, so no
conversion step is needed — but check `residues_involvement_uniprot_provenance` before treating
an empty list as "no contacts here".

---

## Scripts

| Script | Role |
|---|---|
| `pdbe_pisa_data_retrieval.py` | PISA interface retrieval and mechanism classification |
| `pdbe_conservation_data_retrieval.py` | PDBe per-residue conservation |
| `uniprot_numbering.py` | Construct ⇄ UniProt residue numbering |
| `cluster_stats.py` | The independent unit of observation, and every statistical test |
| `designed_chemistry.py` | The four-term designed-chemistry scope rule (class, frequency, substructure, named detergents and lipids) |
| `registry_links.py` | Registry tiers (drug, registry) from the compounds' cross-references |
| `proximity_layers.py` | Layers of bridging chemistry (designed, endogenous, additive, recurrent) for the description of induced proximity outside the designed scope |
| `compound_cache.py` | Stable PDBe compound-endpoint retrieval |
| `ligand_weights.py` | Step 2 weight fallback: component weights read from the PDBe compound records |
| `step4_outcomes.py` | Step 4 request outcomes: retried, no-site-data and failed entries |
| `release_cache.py` | One release setting and per-step caches for everything retrieved from the PDB |
| `partner_scope.py` | Step 2 weight floor, UniProt-accession filter, partner classification |
| `assembly_membership.py` | Step 2b assembly co-membership |
| `moa_classifier.py` | Glue-vs-bivalent call from ligand-atom contacts |
| `modality_sets.py` | The modality frames the analysis notebooks load (glues = small ∪ large, bivalent, hooks) |
| `moa_analysis.py` | Checks of the mechanism call: size label against call, one CCD under different calls |
| `uniprot_names.py` | Step 5.3 UniProt entry names, kept in `outputs/uniprot_entry_names.pkl` |
| `gold_standard.py` | External benchmark loading, recall scoring and the per-miss diagnosis |
| `precision_audit.py` | Stratified sampling and scoring for the precision estimate |
| `notebook_helpers.py` | Pure-logic filtering helpers extracted from notebook cells |
| `plot_style.py` | Shared publication figure style |

## Testing

```bash
uv run pytest tests/ -q          # no network calls; prints the current test count
```

847 tests on the current working tree.

## Dependencies

Specified in `environment.yml` / `uv.lock`. Beyond the usual scientific stack: `scipy`
(statistics), `rdkit` (the scope rule's substructure term — optional, the rule degrades to two
terms and records that it did), `openpyxl` (gold-standard spreadsheets).

## Troubleshooting

**The kernel connection drops during Step 5.7 / 5.8.** These are the longest-running cells and an
idle JupyterLab websocket times out; the kernel is usually still computing. Launch with a
keepalive:

```bash
jupyter lab --ServerApp.tornado_settings="{'websocket_ping_interval': 30}"
```

**Step 4 stops with a message about unanswered entries.** PDBe did not answer for more than the
permitted share of candidates. Confirm the service is answering (`python scripts/step4_recheck.py
<pdb_id> …`), then run the step again: entries with an unanswered request are never cached, so the
re-run costs only their own requests.

---

## Documentation

Four files, all in the repository root. Start with whichever matches what you are doing.

| Document | Read it when |
|---|---|
| [`PIPELINE_NOTES.md`](PIPELINE_NOTES.md) | You want to know how the pipeline works, or something looks broken and may be known behaviour. Step-by-step detail, the designed-chemistry scope rule, the statistical unit, the mechanism-threshold result, the precision audit, the numbering frames, build provenance, the known instabilities, and the procedure for a release build (§9). |
| [`assumptions.md`](assumptions.md) | You are about to write code against the pipeline or its outputs. The full column schema, key formats, API inventory, thresholds, edge cases, the output inventory, statistical policy, and every design decision with its rationale. |
| [`CHANGELOG.md`](CHANGELOG.md) | You are comparing two builds, or wondering why a number moved between releases. |
| [`CLAUDE.md`](CLAUDE.md) | You are pointing an AI coding assistant at this repository. |

A number quoted in a paper or a release note comes from `outputs/SNAPSHOT.json`, not from any of
these files.

## Citation

Cite the archived release, not the repository — the repository moves and a build is not
reproducible from code alone (see [`PIPELINE_NOTES.md`](PIPELINE_NOTES.md) §10).

```
Schneider, M. ProxiPDB: an instance-validated structural resource of induced-proximity
ternary complexes from the Protein Data Bank (code). Zenodo. https://doi.org/10.5281/zenodo.24836337

Schneider, M. ProxiPDB v1.3.0: instance-validated induced-proximity ternary complexes from the
Protein Data Bank (dataset, PDB release 2026-12-02). Zenodo. https://doi.org/10.5281/zenodo.24837694
```

## License

MIT. The deposit does not redistribute the PhosphoSitePlus, mUbiSiDa, Kim et al., TPDdb or
PROTAC-DB source files; see
[`external_data/README_external_data.md`](external_data/README_external_data.md) for how to obtain
each from its source.
