# External data

The pipeline needs six files that are **not** redistributed with this repository, because their
licences do not permit it or because they should be obtained from the source that maintains them.
Download each one, give it the exact filename in the table below, and put it in this folder.

Nothing here is downloaded automatically. `external_data/` is otherwise empty in a fresh clone.

**A missing file is not an error.** The three benchmark sources degrade gracefully: a missing file
returns an empty set with `available = False`, so `external_validation.ipynb` runs with whichever
sources are present and reports what it used. That is deliberate, and it is also the trap - a
mistyped filename does not stop the run, it quietly lowers the denominator. Check the provenance
table the notebook prints before trusting a recall figure.

| File | Source | Used by |
|---|---|---|
| `PSP_Ubiquitination_site_dataset.tsv` | PhosphoSitePlus | `ubiquitination_analysis.ipynb` |
| `mUbiSiDa_data_2013_10_22.xlsx` | mUbiSiDa | `ubiquitination_analysis.ipynb` |
| `ubiquitination_sites.csv` | Kim et al. 2011, Table S1 | `ubiquitination_analysis.ipynb` |
| `TPD_PDB.txt` | TPDdb | `external_validation.ipynb` |
| `PROTAC-DB_protac_<date>.xlsx` | PROTAC-DB 3.0, PROTAC set | `external_validation.ipynb` |
| `PROTAC-DB_mg_<date>.xlsx` | PROTAC-DB 3.0, molecular-glue set | `external_validation.ipynb` |

**The filenames matter.** The three ubiquitination files are opened by exact name. The two
PROTAC-DB files are found by glob, so their names must start with the prefix shown and may carry any
suffix. `TPD_PDB.txt` is exact. Renaming anything else means editing `scripts/gold_standard.py` or
the notebook that reads it.

A fourth ubiquitination source, the UniProt Proteins API, is queried live and needs no download.

---

## 1. PhosphoSitePlus — `PSP_Ubiquitination_site_dataset.tsv`

<https://www.phosphosite.org>

**An account is now required.** PhosphoSitePlus changed its access policy, so registration and
sign-in come before any download. Registration is free for non-commercial use.

1. Sign in, then go to **Downloads**.
2. Take the dataset listed as **`Ubiquitination_site_dataset`**.
3. Decompress it if it arrives gzipped, and save the tab-separated file here as
   **`PSP_Ubiquitination_site_dataset.tsv`**.

**Do not strip the header block.** PhosphoSitePlus puts three lines of licence and version text
above the column header, and the loader skips exactly those three lines
(`pd.read_csv(..., skiprows=3, sep="\t")`). If you open and re-save the file and those lines are
lost, the first row of data is consumed as the header instead and the parse fails or silently
mis-reads. Check that line 4 is the column header row, beginning `GENE`.

**Licence: CC BY-NC-SA.** Non-commercial, share-alike, and redistribution needs permission. This is
why the file is not shipped here, and why the Zenodo deposit must not contain it or reproduce its
sequence-context column verbatim. Derived facts (positions, counts, evidence tiers) are fine to
publish.

---

## 2. mUbiSiDa — `mUbiSiDa_data_2013_10_22.xlsx`

<http://reprod.njmu.edu.cn/cgi-bin/mubisida/resources.php>

1. Open the page above and find the **Resources** section.
2. Follow **DataDownload** and take the full dataset.
3. Save it here as **`mUbiSiDa_data_2013_10_22.xlsx`**. The date in the name is the release date of
   the 2013-10-22 dataset, which is the most recent one mUbiSiDa has published; keep it so a future
   release is distinguishable.

**This file is read by column position, not by column name** (`pd.read_excel(..., header=None)`).
The loader expects:

| Column | Content |
|---|---|
| 0 | UniProt accession, isoform suffix tolerated and stripped |
| 7 | Site contexts, `position,context;position,context;...`, each ±6 aa around the modified lysine |
| 9 | Full protein sequence |

So **do not add a header row, sort the sheet, or reorder columns.** If a future mUbiSiDa release
changes the column order, the loader needs editing rather than the file.

mUbiSiDa's terms are not stated prominently on the site. Treat it as not redistributable and link to
the source instead, which is what the deposit does.

---

## 3. Kim et al. 2011 — `ubiquitination_sites.csv`

<https://www.sciencedirect.com/science/article/pii/S1097276511006757>

Kim W, Bennett EJ, Huttlin EL, et al. *Systematic and quantitative assessment of the
ubiquitin-modified proteome.* Mol Cell. 2011;44(2):325-340. doi:10.1016/j.molcel.2011.08.025

1. From the article's supplementary material, download **"Table S1. List of all DiGly-Modified Sites
   and Proteins."**
2. Open it and go to the sheet named **"full protein list"**.
3. Export that single sheet as CSV and save it here as **`ubiquitination_sites.csv`**.

**Two columns must be present and named exactly:**

| Column | Content |
|---|---|
| `symbol` | Gene symbol |
| `number_of_ubiquitination_sites` | Count of DiGly-modified sites for that protein |

If the sheet's own headers differ, rename them to these two before saving. Other columns are ignored
and may be left in place.

This dataset is used at **protein level only** — a per-gene site count, not individual positions —
because it is a human cell-line proteomics dataset and the analysis uses it for coverage comparison
rather than for site geometry.

---

## 4. TPDdb — `TPD_PDB.txt`

<https://tpddb.idrblab.net/download>

1. Open the download page above.
2. Choose the file **"The Complex PDB information of TPD"** and download it.
3. Save it here as **`TPD_PDB.txt`**.

Read as tab-separated. The accession column must be named **`Complex_PDB_ID`**. If it is absent the
loader does not raise: it records the problem in the provenance table's `error` field, naming the
column it wanted and listing the columns it found, and returns zero IDs. So a column-name change
shows up as a source contributing nothing, not as a crash.

Cite: Qin X, Zhang Y, Wang Y, et al. *TPDdb: the comprehensive database of targeted protein
degrader.* Nucleic Acids Res. 2026;54(D1):D1683-D1691. doi:10.1093/nar/gkaf996

---

## 5. PROTAC-DB 3.0 — two files

<https://cadd.zju.edu.cn/protacdb/downloads>

Both files come from the same page, under different tabs. The tab labelled **PROTACs** is selected
by default.

**The PROTAC set**

1. With the **PROTACs** tab selected, find the first row, labelled as Compound Group **"All"**.
2. In the **Download (XLSX)** column of that row, click **`protac.xlsx`**.
3. Rename it to **`PROTAC-DB_protac_<YYYY-MM-DD>.xlsx`**, using the release date from column "Released On" (or the date you downloaded it), and save it here. For example `PROTAC-DB_protac_2026-06-06.xlsx`.

**The molecular-glue set**

1. Select the **Molecular Glues** tab.
2. Again in the first row, labelled as Compound Group **"All"**, click **`mg.xlsx`** in the **Download (XLSX)** column.
3. Rename it to **`PROTAC-DB_mg_<YYYY-MM-DD>.xlsx`** and save it here. For example
   `PROTAC-DB_mg_2026-09-09.xlsx`.

**Why the date, and why ISO format.** `scripts/gold_standard.py` resolves these two by the globs
`PROTAC-DB_protac_*.xlsx` and `PROTAC-DB_mg_*.xlsx`, and when several files match it takes the
**last in lexical order**. ISO dates sort lexically into chronological order, so the newest download
wins automatically and you can keep old ones alongside for comparison. `2026-6-6` or `06-06-2026`
break that ordering.

**The two files use different column names** for the accession, which is a property of PROTAC-DB and
not a mistake to correct:

| File | Accession column |
|---|---|
| `PROTAC-DB_protac_*.xlsx` | `PDB` |
| `PROTAC-DB_mg_*.xlsx` | `PDB ID` |

Cite: Ge J, Li S, Weng G, et al. *PROTAC-DB 3.0: an updated database of PROTACs with extended
pharmacokinetic parameters.* Nucleic Acids Res. 2025;53(D1):D1510-D1515. doi:10.1093/nar/gkae768

---

## Checking the downloads

The loaders are deliberately loud about a missing or malformed file, so the fastest check is to run
the two notebooks that read them. If you want to check before that:

```bash
cd external_data && ls -la
```

Expect six files. Then, from the repository root:

```bash
uv run python -c "
from scripts import gold_standard as gs
by_key, prov = gs.load_all_gold_sources('external_data')
print(prov.to_string(index=False))
for k, ids in by_key.items():
    print(f'{k:<20} {len(ids):>5} PDB IDs')
"
```

Each of the three benchmark sources should report `available = True`, a non-zero `n_rows`, and a
few hundred to a few thousand PDB IDs. The provenance table tells you which failure you have:

| Symptom | Cause |
|---|---|
| `available = False` | no file matches the expected name or glob |
| `available = True`, `n_rows = 0` | the file is there but empty, or the wrong sheet was exported |
| `error` names a column | the file is there but the accession column is named differently |
| `n_pdb_ids` near zero despite rows | the column holds something other than PDB accessions |

`n_pdb_ids` can legitimately **exceed** `n_rows_with_pdb`, because one row may list several
accessions. For reference, the downloads used for the v1.1.0 build gave:

| Source | `n_rows` | `n_rows_with_pdb` | `n_pdb_ids` |
|---|---|---|---|
| `tpddb` | 175 | 175 | 188 |
| `protacdb_protac` | 15,502 | 57 | 37 |
| `protacdb_glue` | 24,798 | 309 | 341 |

The PROTAC-DB row counts are large because the files list every compound; only a few hundred rows
carry a resolved structure, which is the expected shape and not a truncated download.

For the ubiquitination files there is no equivalent one-liner, because they are read inside the
notebook. Section 1 of `ubiquitination_analysis.ipynb` prints raw and retained row counts for each
source, and a source contributing zero rows means a parse problem rather than an empty dataset.

## Redistribution

**None of these six files may be redistributed with the dataset deposit.** PhosphoSitePlus is
explicitly CC BY-NC-SA; the others either state restrictive terms or state none, and absent a clear
permission the safe reading is that re-hosting is not allowed. The deposit therefore ships only
derived statistics, and documents this folder's contents by pointing here.
