"""Export a deposited ProxiPDB build to the read-only browse layer (SQLite + Parquet).

The browser (Datasette Lite on GitHub Pages) is a view of the archived dataset, not a new
release: this script only reads a build's ``outputs/`` and writes flat tables.

    entries          one row per validated entry (df_final_all), flat columns only
    bound_molecules  bound_molecule_moa as is: one row per bridging bound molecule
    compounds        one row per bridging CCD: summary, scope verdict, class, layer
    systems          one row per cluster key of cluster_stats.e3_target_pair_key
    subset_rows      the ten deposited subset files: one row per (subset, entry), holding
                     only that subset's molecules and the call re-derived from them
    build            one row: SNAPSHOT.json, the DOIs, and the SHA-256 of every input

Nested columns (residues, PISA, conservation), compound_interactions and
compound_similar_compounds stay in the deposit. Nothing from ``external_data/`` is read,
and a ``site_sequence`` column (PhosphoSitePlus licence) anywhere stops the export.

    uv run python -m scripts.export_browser --src outputs --out browser_export
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sqlite3
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

from scripts import cluster_stats as cs
from scripts import proximity_layers as pl

DB_NAME = "proxipdb_browse.db"
METADATA = Path(__file__).parents[1] / "browser" / "metadata.yml"
# The browser downloads the whole file on first load. v1.3.0 is ~41 MB (6.5 MB gzipped), of
# which 13 MB is bound_molecules.moa_evidence; kept in full by decision of 2026-12-07.
# shortcut: if the Pages smoke test shows a slow first load, null moa_evidence for molecules
# in no subset that do not decide their entry's call (~28 MB).
MAX_DB_MB = 45
FORBIDDEN_COLUMNS = frozenset({"site_sequence"})

# The v1.3.0 build (PDB release 2026-12-02); CITATION.cff carries the same identifiers.
DOIS = {
    "data_doi": "10.5281/zenodo.24837694",
    "code_doi": "10.5281/zenodo.24836338",
    "concept_doi": "10.5281/zenodo.24836337",
}

# entry-level subset flag -> file written by Step 6.1
SUBSET_FILES = {
    "in_small_glues": "df_small_glues.pkl",
    "in_large_glues": "df_large_glues.pkl",
    "in_bivalent": "df_bivalent.pkl",
    "in_mhook": "df_mhook.pkl",
    "in_peptide": "df_peptide.pkl",
    "in_small_glues_ups": "df_small_glues_ubipathway.pkl",
    "in_large_glues_ups": "df_large_glues_ubipathway.pkl",
    "in_protac_ups": "df_protac_ubipathway.pkl",
    "in_mhook_ups": "df_mhook_ubipathway.pkl",
    "in_peptide_ups": "df_peptide_ubipathway.pkl",
}
SOURCE_FILES = ("SNAPSHOT.json", "df_final_all.pkl", "df_final_with_pisa.pkl",
                "bound_molecule_moa.pkl", "compound_summary.pkl",
                "compound_designed_chemistry.pkl", "compound_ligand_class.pkl",
                *SUBSET_FILES.values())

# (primary key, {column: referenced table}) — Datasette renders foreign keys as links
SCHEMA = {
    "entries": (["pdb_id"], {"system_pair": "systems"}),
    "bound_molecules": (["pdb_id", "bm_id"], {"pdb_id": "entries", "ccd_code": "compounds"}),
    "compounds": (["ccd_code"], {}),
    "systems": (["system_pair"], {}),
    "build": ([], {}),
    "subset_rows": (["subset", "pdb_id"], {"pdb_id": "entries"}),
}
FTS = {
    "entries": ["pdb_id", "title", "uniprot_accessions", "uniprot_names", "bridging_ccds"],
    "compounds": ["ccd_code", "compound_name", "inchikey", "chembl_id", "drugbank_id"],
}
INDEXES = {"bound_molecules": ["ccd_code"], "entries": ["system_pair"], "subset_rows": ["pdb_id"]}

RCSB_ENTRY = "https://www.rcsb.org/structure/{}"
PDBE_ENTRY = "https://www.ebi.ac.uk/pdbe/entry/pdb/{}"
PDBE_LIGAND = "https://www.ebi.ac.uk/pdbe-srv/pdbechem/chemicalCompound/show/{}"
RCSB_LIGAND = "https://www.rcsb.org/ligand/{}"
UNIPROT = "https://www.uniprot.org/uniprotkb/{}/entry"


def _unique(values) -> list[str]:
    """Distinct strings in first-seen order."""
    return list(dict.fromkeys(str(v) for v in values))


def _join(values) -> str:
    return "; ".join(values)


def _xref(cross_links, resource: str) -> str | None:
    """First identifier of one resource in a ``compound_summary.cross_links`` JSON string."""
    try:
        links = json.loads(cross_links) if isinstance(cross_links, str) else cross_links
    except ValueError:
        return None
    for link in links if isinstance(links, list) else []:
        if isinstance(link, dict) and link.get("resource") == resource:
            return str(link.get("resource_id"))
    return None


def build_entries(df: pd.DataFrame, pisa: pd.DataFrame, bm: pd.DataFrame,
                  subsets: dict[str, set], layers: pd.DataFrame) -> pd.DataFrame:
    """One flat row per entry of ``df_final_all``."""
    primary = df["protein_entity_to_uniprot_primary_valid_int_only"]
    accs = primary.map(lambda d: _unique(d.values()))
    names = [[(n or {}).get(a, a) for a in acc]
             for acc, n in zip(accs, df["uniprot_names_valid_int_only"])]
    out = pd.DataFrame({
        "pdb_id": df["pdb_id"],
        "title": df["title"],
        "deposition_year": df["deposition_year"],
        "experimental_method": df["experimental_method"].map(
            lambda v: _join(v) if isinstance(v, list) else v),
        "resolution": pd.to_numeric(df["resolution"], errors="coerce"),
        "citation_doi": df["citation_doi"],
        "uniprot_accessions": accs.map(_join),
        "uniprot_names": [_join(n) for n in names],
        "ups_accessions": df["ubi_uniprots"].map(lambda d: _join(_unique((d or {}).values()))),
        "n_protein_entities": primary.map(len),
        "bridging_ccds": df["boundMoleculeIds_filtered"].map(
            lambda d: _join(sorted(set(d.values())))),
    })
    out["n_bound_molecules"] = out["pdb_id"].map(bm.groupby("pdb_id").size()).fillna(0).astype(int)
    for col in ("moa_call", "moa_basis", "moa_bm_id", "moa_ccd_code", "moa_bm_disagreement",
                "size_excluded_bivalency", "moa_two_site_contact", "has_peptide_partner",
                "peptide_ligand", "macrocycle_ligand", "registry_tier"):
        out[col] = df[col].values
    deciding = bm[bm["is_entry_moa_bm"]].set_index("pdb_id")["moa_rule"]
    out.insert(out.columns.get_loc("moa_basis") + 1, "moa_rule", out["pdb_id"].map(deciding))

    mol_layer = bm["ccd_code"].map(layers["layer"])
    for lay in pl.LAYERS:  # layer_designed is the designed-scope flag of the entry
        out[f"layer_{lay}"] = out["pdb_id"].isin(bm.loc[mol_layer == lay, "pdb_id"])
    endo = bm[mol_layer == "endogenous"].assign(family=bm["ccd_code"].map(layers["family"]))
    out["endogenous_families"] = out["pdb_id"].map(
        endo.groupby("pdb_id")["family"].agg(lambda s: _join(sorted(set(s.dropna())))))

    for flag, ids in subsets.items():
        out[flag] = out["pdb_id"].isin(ids)
    out.insert(out.columns.get_loc("in_large_glues") + 1, "in_glue",
               out["in_small_glues"] | out["in_large_glues"])
    out.insert(out.columns.get_loc("in_large_glues_ups") + 1, "in_glue_ups",
               out["in_small_glues_ups"] | out["in_large_glues_ups"])
    out["in_ups_reference"] = out[["in_glue_ups", "in_protac_ups", "in_mhook_ups"]].any(axis=1)

    out["system_pair"] = df.apply(cs.e3_target_pair_key, axis=1).values
    out["has_ups_target_split"] = [bool(u) and bool(o) for u, o in
                                   zip(df["ubi_uniprots"], df["other_uniprots"])]
    p = pisa.set_index("pdb_id")
    out["pisa_mechanism_call"] = out["pdb_id"].map(p["pisa_mechanism_call"])
    out["pisa_interface_area"] = out["pdb_id"].map(
        p["pisa_data"].map(lambda d: d.get("ip_area") if isinstance(d, dict) else None))
    out["rcsb_url"] = out["pdb_id"].map(lambda i: RCSB_ENTRY.format(i.upper()))
    out["pdbe_url"] = out["pdb_id"].map(PDBE_ENTRY.format)
    return out


def build_compounds(summary: pd.DataFrame, verdicts: pd.DataFrame, classes: pd.DataFrame,
                    bm: pd.DataFrame) -> pd.DataFrame:
    """One row per bridging CCD; all three source tables are indexed by CCD code."""
    keep_summary = ["compound_name", "formula", "weight", "smiles", "inchikey",
                    "first_observed", "physchem_crippen_clog_p", "physchem_tpsa",
                    "physchem_lipinski_hbd", "physchem_lipinski_hba",
                    "physchem_num_rotatable_bonds", "physchem_num_heavy_atoms",
                    "physchem_num_rings", "physchem_num_aromatic_rings",
                    "physchem_fraction_csp3", "cross_links"]
    keep_verdicts = ["is_designed_chemistry", "exclusion_reason", "substructure_terms",
                     "ligand_class", "frequency_in_pdb", "excluded_by_class",
                     "excluded_by_frequency", "excluded_by_substructure", "excluded_by_list",
                     "excluded_by_named_lipid", "frequency_exempted", "glycoside_spared",
                     "registry_tier", "is_peptide", "n_peptide_bonds", "is_macrocycle",
                     "max_ring_size"]
    keep_classes = ["cofactor_class", "cf_superclass", "cf_class", "cf_subclass",
                    "is_lipid", "is_cofactor", "is_saccharide"]
    out = (summary[keep_summary]
           .join(verdicts[keep_verdicts], how="outer")
           .join(classes[keep_classes])
           .join(pl.layer_table(verdicts)))
    out.index.name = "ccd_code"
    out = out.reset_index()
    out["ro5_violations"] = ((out["weight"] > 500).astype(int)
                             + (out["physchem_crippen_clog_p"] > 5)
                             + (out["physchem_lipinski_hbd"] > 5)
                             + (out["physchem_lipinski_hba"] > 10))
    out["chembl_id"] = out["cross_links"].map(lambda v: _xref(v, "ChEMBL"))
    out["drugbank_id"] = out["cross_links"].map(lambda v: _xref(v, "DrugBank"))
    out["n_entries"] = out["ccd_code"].map(bm.groupby("ccd_code")["pdb_id"].nunique())
    out["n_bound_molecules"] = out["ccd_code"].map(bm.groupby("ccd_code").size())
    out[["n_entries", "n_bound_molecules"]] = out[["n_entries", "n_bound_molecules"]].fillna(0).astype(int)
    out["pdbe_ligand_url"] = out["ccd_code"].map(PDBE_LIGAND.format)
    out["rcsb_ligand_url"] = out["ccd_code"].map(RCSB_LIGAND.format)
    return out


SUBSET_MODALITY = {"small_glues": "glue", "large_glues": "glue", "bivalent": "bivalent",
                   "protac": "bivalent", "mhook": "hook", "peptide": "peptide"}


def build_subset_rows(frames: dict[str, pd.DataFrame], bm: pd.DataFrame) -> pd.DataFrame:
    """The deposited subset rows, flat: each row's own molecules and the call re-derived from
    them, which no other table carries (``entries`` has the entry-level call)."""
    rule = bm.set_index(["pdb_id", "bm_id"])["moa_rule"]
    parts = []
    for flag, f in frames.items():
        name = flag[3:]  # in_small_glues_ups -> small_glues_ups
        parts.append(pd.DataFrame({
            "subset": name,
            "modality": SUBSET_MODALITY[name.removesuffix("_ups")],
            "ups": name.endswith("_ups"),
            "pdb_id": f["pdb_id"].values,
            "n_molecules": f["subset_bm_ids"].map(len).values,
            "subset_bm_ids": f["subset_bm_ids"].map(lambda v: _join(map(str, v))).values,
            "subset_ccd_codes": f["subset_ccd_codes"].map(lambda v: _join(map(str, v))).values,
            "subset_moa_calls": f["subset_moa_calls"].map(lambda v: _join(map(str, v))).values,
            "moa_call": f["moa_call"].values,
            "moa_basis": f["moa_basis"].values,
            "moa_bm_id": f["moa_bm_id"].values,
            "moa_ccd_code": f["moa_ccd_code"].values,
            "size_excluded_bivalency": f["size_excluded_bivalency"].values,
        }))
    out = pd.concat(parts, ignore_index=True)
    out.insert(out.columns.get_loc("moa_bm_id"), "moa_rule",
               [rule.get((p, b)) for p, b in zip(out["pdb_id"], out["moa_bm_id"])])
    return out


def build_systems(entries: pd.DataFrame) -> pd.DataFrame:
    """One row per cluster key, with entry counts per subset.

    Keys with a UPS/target split read ``<UPS accession>|<target accession>``; the others
    are the two most-contacting accessions, sorted, or ``unassigned:<pdb_id>``."""
    count_cols = ["in_glue", "in_bivalent", "in_mhook", "in_peptide", "in_ups_reference",
                  "in_glue_ups", "in_protac_ups", "in_mhook_ups"]
    g = entries.groupby("system_pair")
    out = g[count_cols].sum().rename(columns=lambda c: "n_" + c[3:])
    out.insert(0, "n_entries", g.size())
    out.insert(0, "has_ups_target_split", g["has_ups_target_split"].any())
    out = out.reset_index()
    pair = out["system_pair"].where(~out["system_pair"].str.startswith("unassigned"))
    split = pair.str.split("|", n=1, expand=True).reindex(columns=[0, 1])
    out.insert(1, "accession_a", split[0])
    out.insert(2, "accession_b", split[1])
    names = {}
    for accs, nms in zip(entries["uniprot_accessions"], entries["uniprot_names"]):
        names.update(zip(accs.split("; "), nms.split("; ")))
    out.insert(3, "name_a", out["accession_a"].map(names))
    out.insert(4, "name_b", out["accession_b"].map(names))
    for side in ("a", "b"):
        out[f"uniprot_url_{side}"] = out[f"accession_{side}"].map(
            lambda a: UNIPROT.format(a) if isinstance(a, str) else None)
    return out


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _git_commit() -> str | None:
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True,
                              check=True, cwd=Path(__file__).parent).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def build_build(snapshot: dict, hashes: dict) -> pd.DataFrame:
    """One row: the snapshot (nested values as JSON), the DOIs and the export provenance."""
    row = {k: json.dumps(v) if isinstance(v, (dict, list)) else v for k, v in snapshot.items()}
    row.update(DOIS)
    row["export_utc"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    row["export_git_commit"] = _git_commit()
    row["source_sha256"] = json.dumps(hashes, sort_keys=True)
    return pd.DataFrame([row])


def build_tables(src: str | Path) -> dict[str, pd.DataFrame]:
    """Read a build's outputs and return the five browse tables."""
    src = Path(src)
    missing = [f for f in SOURCE_FILES if not (src / f).exists()]
    if missing:
        raise FileNotFoundError(f"{src} lacks {missing}: not a complete v1.3 build")
    snapshot = json.loads((src / "SNAPSHOT.json").read_text())
    df = pd.read_pickle(src / "df_final_all.pkl")
    bm = pd.read_pickle(src / "bound_molecule_moa.pkl")
    verdicts = pd.read_pickle(src / "compound_designed_chemistry.pkl")
    pisa = pd.read_pickle(src / "df_final_with_pisa.pkl")[["pdb_id", "pisa_mechanism_call", "pisa_data"]]
    frames = {flag: pd.read_pickle(src / f) for flag, f in SUBSET_FILES.items()}
    subsets = {flag: set(f["pdb_id"]) for flag, f in frames.items()}

    entries = build_entries(df, pisa, bm, subsets, pl.layer_table(verdicts))
    tables = {
        "entries": entries,
        "bound_molecules": bm.reset_index(drop=True),
        "compounds": build_compounds(pd.read_pickle(src / "compound_summary.pkl"), verdicts,
                                     pd.read_pickle(src / "compound_ligand_class.pkl"), bm),
        "systems": build_systems(entries),
        "subset_rows": build_subset_rows(frames, bm),
        "build": build_build(snapshot, {f: _sha256(src / f) for f in SOURCE_FILES}),
    }
    check_tables(tables, snapshot)
    return tables


def check_tables(tables: dict[str, pd.DataFrame], snapshot: dict | None = None) -> None:
    """Refuse to publish: a licensed column, a dict-valued cell, or a count that disagrees
    with the build stamp."""
    for name, t in tables.items():
        bad = FORBIDDEN_COLUMNS & set(t.columns)
        if bad:
            raise ValueError(f"{name} carries {sorted(bad)}, which may not be redistributed")
        nested = [c for c in t.columns if t[c].map(lambda v: isinstance(v, (dict, list, set, tuple))).any()]
        if nested:
            raise ValueError(f"{name} has nested columns {nested}: the browse layer is flat")
        pk = SCHEMA[name][0]
        if pk and t.duplicated(pk).any():
            raise ValueError(f"{name}: primary key {pk} is not unique")
    if snapshot is not None and len(tables["entries"]) != snapshot["n_validated_min1res"]:
        raise ValueError(f"{len(tables['entries'])} entries, SNAPSHOT.json says "
                         f"{snapshot['n_validated_min1res']}: outputs and stamp disagree")


def _sql_type(s: pd.Series) -> str:
    # infer from values: an object column of Python bools must not get TEXT affinity ('0'/'1')
    kind = pd.api.types.infer_dtype(s, skipna=True)
    if kind in ("boolean", "integer"):
        return "INTEGER"
    if kind in ("floating", "mixed-integer-float", "decimal"):
        return "REAL"
    return "TEXT"


def write_sqlite(tables: dict[str, pd.DataFrame], path: str | Path) -> Path:
    """Write the tables with keys, foreign keys, indexes and FTS5 search, then VACUUM."""
    path = Path(path)
    path.unlink(missing_ok=True)
    con = sqlite3.connect(path)
    try:
        for name, t in tables.items():
            pk, fks = SCHEMA[name]
            cols = [f'"{c}" {_sql_type(t[c])}' for c in t.columns]
            if pk:
                cols.append("PRIMARY KEY (" + ", ".join(f'"{c}"' for c in pk) + ")")
            cols += [f'FOREIGN KEY ("{c}") REFERENCES "{ref}"("{SCHEMA[ref][0][0]}")'
                     for c, ref in fks.items()]
            con.execute(f'CREATE TABLE "{name}" ({", ".join(cols)})')
            t.to_sql(name, con, if_exists="append", index=False)
        for name, cols in INDEXES.items():
            for c in cols if name in tables else []:
                con.execute(f'CREATE INDEX "idx_{name}_{c}" ON "{name}"("{c}")')
        for name, cols in FTS.items():
            if name not in tables:
                continue
            q = ", ".join(f'"{c}"' for c in cols)
            con.execute(f'CREATE VIRTUAL TABLE "{name}_fts" USING fts5({q}, content="{name}")')
            con.execute(f'INSERT INTO "{name}_fts"(rowid, {q}) SELECT rowid, {q} FROM "{name}"')
        con.commit()
        con.execute("VACUUM")
    finally:
        con.close()
    return path


def write_parquet(tables: dict[str, pd.DataFrame], out_dir: str | Path) -> None:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    for name, t in tables.items():
        t.to_parquet(out_dir / f"{name}.parquet", index=False)


def main(argv: list[str] | None = None) -> Path:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--src", default="outputs", help="a build's outputs/ (default: outputs)")
    ap.add_argument("--out", default="browser_export", help="output directory")
    args = ap.parse_args(argv)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    tables = build_tables(args.src)
    db = write_sqlite(tables, out / DB_NAME)
    write_parquet(tables, out / "parquet")
    shutil.copy(METADATA, out / METADATA.name)  # the deploy bundle: .db + metadata.yml
    size_mb = db.stat().st_size / 1e6
    for name, t in tables.items():
        print(f"{name:16s} {len(t):>8,} rows  {t.shape[1]:>3} columns")
    print(f"{db}: {size_mb:.1f} MB (target < {MAX_DB_MB} MB)")
    return db


if __name__ == "__main__":
    main()
