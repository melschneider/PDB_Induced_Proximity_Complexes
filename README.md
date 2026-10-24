# ProxiPDB

A structural database of **induced-proximity ternary complexes** mined from the Protein Data Bank:
structures in which a single small-molecule ligand bridges two distinct proteins — the mechanism
behind molecular glues, PROTACs and covalent molecular hooks.

Membership is decided **structurally, at the level of the individual bound-molecule instance**: an
entry is kept only when one physical ligand copy is confirmed to contact at least two distinct
protein entities. That is the test metadata alone cannot make.

**Current build:** v1.1.0 · PDB release 2026-10-14 · **8,234 validated entries** · 2,425 bridging
compounds. Authoritative counts for any build are in `outputs/SNAPSHOT.json`.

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
| `dataset_analysis.ipynb` | Population statistics: growth, resolution, E3 and target landscapes, contact asymmetry, co-occurrence. |
| `small_molecule_compound_analysis.ipynb` | Bridging-compound chemistry: physicochemical properties, drug-likeness, Murcko scaffolds, fragments, interaction fingerprints, cross-database links. |
| `binding_site_analysis.ipynb` | Binding-site geometry and chemistry, PISA interfaces, conservation, UniProt-annotation overlap. Carries the project's statistics. |
| `ubiquitination_analysis.ipynb` | Ubiquitination-site accessibility in the ternary-complex context, with evidence tiers and a 3D validation. |
| `keyword_search_comparison.ipynb` | Benchmark against naive PDBe keyword search. |
| `external_validation.ipynb` | Recall against TPDdb and PROTAC-DB 3.0, with a per-miss diagnosis, plus the hand-adjudicated precision audit. |

### Before a release run

- Delete `outputs/keyword_search_pdbe_hits.pkl` (or set `FORCE_REFRESH = True`), or the keyword
  notebook mixes a fresh hit count with cached figures.
- Keep `outputs/compound_annotation_cache.pkl` — it protects compound coverage from transient
  network failures.
- Full procedure, including the two acceptance tests to read after a build:
  [`PIPELINE_NOTES.md`](PIPELINE_NOTES.md) §9.

---

## Key outputs

All in `outputs/`.

| File | Content |
|---|---|
| `df_final_all.csv` / `.pkl` | The master table — every validated entry with all annotations |
| `df_mglue*.pkl`, `df_bivalent*.pkl`, `df_mhook*.pkl` | Modality subsets; `*_ubipathway` adds the UPS filter |
| `compound_*.csv` / `.pkl` | Six compound lookup tables: fragments, scaffolds, summary, interactions, similar compounds, chemical class |
| `SNAPSHOT.json` | Build provenance — **quote entry counts from here, not from this README** |
| `figures/` | Publication figures (PDF + PNG) |

> **Load `.pkl`, not `.csv`, when you need the nested columns.** CSV stringifies the dict-valued
> columns; recover them with `ast.literal_eval` or `json.loads`.

### Modality definitions

| Subset | MW | Definition |
|---|---|---|
| `df_mglue` / `df_mglue_ubipathway` | 200–700 Da | Small-molecule glues |
| `df_bivalent` / `df_protac_ubipathway` | 700–1700 Da | Bifunctional degraders |
| `df_mhook` / `df_mhook_ubipathway` | 200–1700 Da | Covalent hooks, defined by a covalent protein–ligand bond |

**Naming trap:** the broad 700–1700 Da set is saved as `df_bivalent.pkl`, not `df_protac.pkl`.
"PROTAC" encodes a degradation aim, so only the UPS-filtered subset carries that name.

**The glue/bivalent split is a mass cutoff and nothing else.** No mode of action is assessed
anywhere in the pipeline — nothing tests whether a compound is bifunctional, has two separable
binding moieties, or contains a linker. Treat the two sets as one population of non-covalent
bridging compounds for any mechanistic question, and the labels as size bins. The hook label is
different: it follows an observed covalent protein–ligand bond.

---

## Three things to know before using the data

These are the ones that change how a number should be read. The full technical reference is
[`assumptions.md`](assumptions.md).

**1. Membership is structural, so the database is broader than targeted degradation.**
Once promiscuous cofactors are excluded, 55.8% of entries retain no bridging molecule at all —
their sole basis for membership is a structural lipid or cofactor. The designed,
UPS-associated core is 322 entries. A hand-adjudicated sample puts structural precision at
**92%** and induced-proximity precision on the broad set at **8%**; the modality subsets are
95–100% under either reading. Use the modality subsets for degrader work, not the master table.

**2. Statistics are reported per independent (E3, target) system, not per structure.**
322 UPS entries reduce to **90 independent systems**. Per-entry tests overstate their degrees of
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
| `designed_chemistry.py` | The three-term designed-chemistry scope rule |
| `compound_cache.py` | Stable PDBe compound-endpoint retrieval |
| `gold_standard.py` | External benchmark loading and recall scoring |
| `precision_audit.py` | Stratified sampling and scoring for the precision estimate |
| `notebook_helpers.py` | Pure-logic filtering helpers extracted from notebook cells |
| `plot_style.py` | Shared publication figure style |

## Testing

```bash
uv run pytest tests/ -q          # 148 tests, ~35 s, no network calls
```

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
[Author]. ProxiPDB: an instance-validated structural resource of induced-proximity
ternary complexes from the Protein Data Bank. Zenodo. [DOI]
```

## License

MIT. The deposit does not redistribute the PhosphoSitePlus, mUbiSiDa, Kim et al., TPDdb or
PROTAC-DB source files; see
[`external_data/README_external_data.md`](external_data/README_external_data.md) for how to obtain
each from its source.
