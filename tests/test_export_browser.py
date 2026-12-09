"""Tests for the browse-layer export (scripts/export_browser.py).

The integration test fails if the browser disagrees with the paper (Table 1 of the manuscript;
dataset_numbers.md §0b, §1, §2, §3, §4a). It reads a build from ``PROXIPDB_BUILD_DIR``
(default ``outputs/``), so it can be pointed at the unpacked Zenodo deposit, and is skipped
when no build is present.
"""
import html
import os
import re
import sqlite3
from pathlib import Path
from urllib.parse import parse_qsl

import pandas as pd
import pytest

from scripts import export_browser as eb


def _entries_fixture() -> pd.DataFrame:
    """Three entries: a UPS glue+PROTAC entry, a peptide-only entry, an entry with one protein."""
    def row(pdb_id, primary, ubi, other, bms, counts):
        return {
            "pdb_id": pdb_id, "title": f"t {pdb_id}", "deposition_year": 2024,
            "experimental_method": ["X-ray diffraction"], "resolution": "Unknown",
            "citation_doi": None,
            "protein_entity_to_uniprot_primary_valid_int_only": primary,
            "uniprot_names_valid_int_only": {"Q96SW2": "CRBN_HUMAN"},
            "ubi_uniprots": ubi, "other_uniprots": other,
            "boundMoleculeIds_filtered": bms, "residueCounts": counts,
            "moa_call": "glue_like", "moa_basis": "atom_geometry", "moa_bm_id": "bm1",
            "moa_ccd_code": "AAA", "moa_bm_disagreement": False,
            "size_excluded_bivalency": True, "moa_two_site_contact": False,
            "has_peptide_partner": False, "peptide_ligand": False,
            "macrocycle_ligand": False, "registry_tier": "none",
        }
    df = pd.DataFrame([
        row("1aaa", {"1": "Q96SW2", "2": "P11111"}, {"1": "Q96SW2"}, {"2": "P11111"},
            {"bm1": "AAA", "bm2": "BBB"}, {"1 - bm1": 5, "2 - bm1": 3}),
        row("2bbb", {"1": "P22222", "2": "P33333"}, {}, {"1": "P22222", "2": "P33333"},
            {"bm1": "PEP"}, {"1 - bm1": 4, "2 - bm1": 2}),
        row("3ccc", {"1": "P44444"}, {}, {}, {"bm1": "AAA"}, {}),
    ])
    bm = pd.DataFrame({
        "pdb_id": ["1aaa", "1aaa", "2bbb", "3ccc"], "bm_id": ["bm1", "bm2", "bm1", "bm1"],
        "ccd_code": ["AAA", "BBB", "PEP", "AAA"], "is_entry_moa_bm": [True, False, True, True],
        "moa_rule": ["G1", "B1", "G2", None],
    })
    layers = pd.DataFrame({"layer": {"AAA": "designed", "BBB": "endogenous", "PEP": "designed"},
                           "family": {"AAA": None, "BBB": "lipid", "PEP": None}})
    pisa = pd.DataFrame({"pdb_id": ["1aaa", "2bbb", "3ccc"],
                         "pisa_mechanism_call": ["direct contact", "no contact", "no PISA data"],
                         "pisa_data": [{"ip_area": 812.5}, {}, None]})
    subsets = {flag: set() for flag in eb.SUBSET_FILES}
    subsets.update(in_small_glues={"1aaa"}, in_bivalent={"1aaa"}, in_small_glues_ups={"1aaa"},
                   in_protac_ups={"1aaa"}, in_peptide={"2bbb"}, in_peptide_ups={"2bbb"})
    return eb.build_entries(df, pisa, bm, subsets, layers)


def test_entry_flags_systems_and_unassigned_key():
    e = _entries_fixture().set_index("pdb_id")
    assert e.loc["1aaa", "in_glue"] and e.loc["1aaa", "in_ups_reference"]
    # a peptide is not one of the three modalities, so it is not in the reference set
    assert e.loc["2bbb", "in_peptide_ups"] and not e.loc["2bbb", "in_ups_reference"]
    assert e.loc["1aaa", "layer_designed"] and e.loc["1aaa", "layer_endogenous"]
    assert e.loc["1aaa", "endogenous_families"] == "lipid" and pd.isna(e.loc["2bbb", "endogenous_families"])
    assert e.loc["1aaa", "moa_rule"] == "G1" and e.loc["1aaa", "pisa_interface_area"] == 812.5
    assert pd.isna(e.loc["1aaa", "resolution"])
    assert e.loc["1aaa", "system_pair"] == "Q96SW2|P11111" and e.loc["1aaa", "has_ups_target_split"]

    s = eb.build_systems(e.reset_index()).set_index("system_pair")
    assert s.loc["Q96SW2|P11111", ["n_ups_reference", "n_glue_ups", "n_protac_ups"]].tolist() == [1, 1, 1]
    assert s.loc["Q96SW2|P11111", "name_a"] == "CRBN_HUMAN"
    # an entry with one protein becomes a singleton cluster with no accession, never pooled
    lone = s.loc["unassigned:3ccc"]
    assert pd.isna(lone["accession_a"]) and pd.isna(lone["uniprot_url_a"])


def test_subset_rows_keep_their_own_molecules_and_rule():
    """Rows are copied from the subset files with their own molecules (an entry's other molecules
    are not in the row), and a row's rule is that of its own deciding molecule."""
    def frame(bm_ids, ccds, calls, moa_bm, moa_call):
        return pd.DataFrame({"pdb_id": ["1aaa"], "subset_bm_ids": [bm_ids], "subset_ccd_codes": [ccds],
                             "subset_moa_calls": [calls], "moa_call": [moa_call], "moa_basis": ["atom_geometry"],
                             "moa_bm_id": [moa_bm], "moa_ccd_code": [ccds[0]], "size_excluded_bivalency": [False]})
    frames = {"in_bivalent": frame(["bm1", "bm2"], ["AAA", "BBB"], ["glue_like", "bivalent_like"], "bm2", "bivalent_like"),
              "in_protac_ups": frame(["bm1"], ["AAA"], ["glue_like"], "bm1", "glue_like"),
              "in_peptide_ups": frame(["bm1"], ["AAA"], ["glue_like"], "bm1", "glue_like").iloc[0:0]}
    bm = pd.DataFrame({"pdb_id": ["1aaa", "1aaa"], "bm_id": ["bm1", "bm2"], "moa_rule": ["G1", "B1"]})
    rows = eb.build_subset_rows(frames, bm).set_index("subset")
    assert rows.loc["bivalent", ["n_molecules", "subset_bm_ids", "moa_rule", "modality"]].tolist() == [2, "bm1; bm2", "B1", "bivalent"]
    assert rows.loc["protac_ups", ["n_molecules", "moa_rule", "modality", "ups"]].tolist() == [1, "G1", "bivalent", True]
    assert "peptide_ups" not in rows.index  # an empty subset file gives no rows


def test_check_tables_refuses_licensed_nested_and_miscounted():
    ok = {"entries": pd.DataFrame({"pdb_id": ["1aaa"]})}
    eb.check_tables(ok, {"n_validated_min1res": 1})
    with pytest.raises(ValueError, match="site_sequence"):
        eb.check_tables({"entries": pd.DataFrame({"pdb_id": ["1aaa"], "site_sequence": ["K"]})})
    with pytest.raises(ValueError, match="nested"):
        eb.check_tables({"entries": pd.DataFrame({"pdb_id": ["1aaa"], "d": [{"a": 1}]})})
    with pytest.raises(ValueError, match="not unique"):
        eb.check_tables({"entries": pd.DataFrame({"pdb_id": ["1aaa", "1aaa"]})})
    with pytest.raises(ValueError, match="SNAPSHOT"):
        eb.check_tables(ok, {"n_validated_min1res": 2})


def test_sqlite_round_trip_types_search_and_keys(tmp_path):
    entries = _entries_fixture()
    # an object column of Python bools must come back as 0/1, not as the text '0'/'1'
    entries["obj_bool"] = pd.Series([True, False, None], dtype=object)
    tables = {"entries": entries,
              "bound_molecules": pd.DataFrame({"pdb_id": ["1aaa"], "bm_id": ["bm1"], "ccd_code": ["AAA"]}),
              "compounds": pd.DataFrame({c: ["AAA"] for c in eb.FTS["compounds"]}),
              "systems": eb.build_systems(entries),
              "build": pd.DataFrame([{"proxipdb_version": "x"}])}
    con = sqlite3.connect(eb.write_sqlite(tables, tmp_path / "t.db"))
    assert con.execute("SELECT typeof(obj_bool), obj_bool FROM entries WHERE pdb_id='1aaa'").fetchone() == ("integer", 1)
    assert con.execute("SELECT count(*) FROM entries WHERE in_glue = 1").fetchone()[0] == 1
    hits = con.execute("SELECT e.pdb_id FROM entries_fts f JOIN entries e ON e.rowid = f.rowid "
                       "WHERE entries_fts MATCH 'CRBN_HUMAN'").fetchall()
    assert [h[0] for h in hits] == ["1aaa"]
    fks = {(r[2], r[3]) for r in con.execute("PRAGMA foreign_key_list(bound_molecules)")}
    assert fks == {("entries", "pdb_id"), ("compounds", "ccd_code")}


# --- integration: the deposited build ------------------------------------------------

BUILD_DIR = Path(os.environ.get("PROXIPDB_BUILD_DIR", Path(__file__).parents[1] / "outputs"))


@pytest.fixture(scope="module")
def db(tmp_path_factory):
    if not all((BUILD_DIR / f).exists() for f in eb.SOURCE_FILES):
        pytest.skip(f"no complete build in {BUILD_DIR}")
    path = eb.write_sqlite(eb.build_tables(BUILD_DIR), tmp_path_factory.mktemp("browse") / eb.DB_NAME)
    con = sqlite3.connect(path)
    yield con, path
    con.close()


def _n(con, sql):
    return con.execute(sql).fetchone()[0]


def test_build_matches_the_paper(db):
    con, path = db
    assert con.execute("SELECT proxipdb_version, pdb_release_date FROM build").fetchone() == ("1.3.0", "2026-12-02")
    assert _n(con, "SELECT count(*) FROM entries") == 11_121
    assert _n(con, "SELECT count(*) FROM bound_molecules") == 114_054
    assert _n(con, "SELECT count(*) FROM compounds") == 3_000
    assert _n(con, "SELECT count(*) FROM compounds WHERE is_designed_chemistry") == 2_319

    # subsets: entries and bound molecules (Table 1)
    for col, entries, molecules in [("small_glues", 2_746, 9_155), ("large_glues", 930, 3_511),
                                    ("bivalent", 457, 898), ("mhook", 1_146, 2_860),
                                    ("peptide", 25, 25)]:
        assert _n(con, f"SELECT count(*) FROM entries WHERE in_{col}") == entries, col
        assert _n(con, f"SELECT count(*) FROM bound_molecules WHERE in_{col}") == molecules, col
    assert _n(con, "SELECT count(*) FROM entries WHERE in_glue") == 3_476
    assert _n(con, "SELECT sum(in_small_glues) + sum(in_large_glues) FROM entries") == 3_676
    assert _n(con, "SELECT count(*) FROM bound_molecules WHERE in_small_glues OR in_large_glues") == 12_666

    # UPS reference set (dataset_numbers §0b)
    for col, n in [("small_glues_ups", 170), ("large_glues_ups", 47), ("glue_ups", 217),
                   ("protac_ups", 106), ("mhook_ups", 84), ("peptide_ups", 0)]:
        assert _n(con, f"SELECT count(*) FROM entries WHERE in_{col}") == n, col
    assert _n(con, "SELECT count(*) FROM entries WHERE in_ups_reference") == 402
    assert _n(con, "SELECT sum(in_glue_ups + in_protac_ups + in_mhook_ups) FROM entries") == 407
    assert _n(con, "SELECT count(*) FROM systems") == 3_443
    for col, n in [("ups_reference", 115), ("glue_ups", 72), ("protac_ups", 31), ("mhook_ups", 29)]:
        assert _n(con, f"SELECT count(*) FROM systems WHERE n_{col} > 0") == n, col
        # the systems table and a GROUP BY over entries must give the same count
        assert _n(con, f"SELECT count(DISTINCT system_pair) FROM entries WHERE in_{col}") == n, col

    # mode of action (§3) and the worked example
    calls = dict(con.execute("SELECT moa_call, count(*) FROM entries GROUP BY moa_call").fetchall())
    assert calls == {"glue_like": 10_398, "bivalent_like": 583, "ambiguous": 140}
    assert _n(con, "SELECT count(*) FROM entries WHERE moa_rule = 'G1'") == 7_806
    assert con.execute("SELECT in_small_glues, in_small_glues_ups, moa_bm_id, moa_ccd_code, moa_call, "
                       "moa_rule FROM entries WHERE pdb_id = '8vl9'").fetchone() == (1, 1, "bm1", "A1ACI", "glue_like", "G1")

    # proximity layers (§4a)
    for layer, n in [("designed", 3_514), ("endogenous", 5_387), ("additive", 772)]:
        assert _n(con, f"SELECT count(*) FROM entries WHERE layer_{layer}") == n, layer


def test_browse_layer_is_safe_to_publish(db):
    con, path = db
    tables = [r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type IN ('table', 'view')")]
    columns = {c[1] for t in tables for c in con.execute(f'PRAGMA table_info("{t}")')}
    assert "site_sequence" not in columns
    assert path.stat().st_size / 1e6 < eb.MAX_DB_MB
    # every foreign key resolves, so no link in the browser leads nowhere
    assert con.execute("PRAGMA foreign_key_check").fetchall() == []


# --- metadata.yml: the canned queries and the landing text --------------------------

METADATA = Path(__file__).parents[1] / "browser" / "metadata.yml"


def _queries():
    import yaml
    return yaml.safe_load(METADATA.read_text())["databases"]["proxipdb_browse"]["queries"]


def _query(con, name, **params):
    sql = _queries()[name]["sql"]
    cur = con.execute(sql, params)
    cols = [d[0] for d in cur.description]
    return [dict(zip(cols, r)) for r in cur.fetchall()]


def test_canned_queries_match_the_paper(db):
    con, _ = db
    ups = _query(con, "ups_reference_set")
    assert len(ups) == 402 and len({r["system_pair"] for r in ups}) == 115

    # the subset queries, first in the list: one row per entry
    sizes = {q: len(_query(con, q)) for q in ("glues", "bivalent_molecules", "hooks", "glues_ups",
                                               "protacs_ups", "hooks_ups", "peptide_ligands", "macrocycle_ligands")}
    assert sizes == {"glues": 3_476, "bivalent_molecules": 457, "hooks": 1_146, "glues_ups": 217,
                     "protacs_ups": 106, "hooks_ups": 84, "peptide_ligands": 25, "macrocycle_ligands": 1_246}
    assert list(_queries())[:8] == list(sizes)
    glue_sizes = pd.Series([r["size_class"] for r in _query(con, "glues")]).value_counts().to_dict()
    assert glue_sizes["small + large"] == 200

    # Table 1 of the manuscript, as the query computes it
    table1 = {r["stage"].split(" (")[0]: (r["entries"], r["subset_rows"], r["bound_molecules"],
                                         r["ups_entries"], r["ups_systems"])
              for r in _query(con, "table1_funnel_and_subsets")}
    assert table1 == {
        "Step 1, candidates": (75_233, None, None, None, None),
        "Step 2/2b, metadata and assembly": (13_757, None, None, None, None),
        "Step 4, instance-validated": (11_121, None, 114_054, None, None),
        ">= 2 contacting residues per protein": (7_822, None, None, None, None),
        "Small glues": (2_746, 2_746, 9_155, 170, None),
        "Large glues": (930, 930, 3_511, 47, None),
        "Molecular glue": (3_476, 3_676, 12_666, 217, 72),
        "Bivalent": (457, 457, 898, 106, 31),
        "Molecular hooks": (1_146, 1_146, 2_860, 84, 29),
        "Peptide": (25, 25, 25, 0, None),
        "UPS reference set": (None, 407, None, 402, 115),
    }
    # Table 2: entries decided per rule
    table2 = {(r["moa_basis"], r["rule"]): r["entries"] for r in _query(con, "table2_moa_rules")}
    assert table2 == {("atom_geometry", "G1"): 7_806, ("atom_geometry", "G2"): 653, ("atom_geometry", "G3"): 1_939,
                      ("atom_geometry", "B1"): 183, ("atom_geometry", "B2"): 100, ("atom_geometry", "B3"): 283,
                      ("secondary_evidence", ""): 17, ("inconclusive", ""): 85, ("no_ligand_atoms", ""): 55}
    # the two checks of the call (dataset_numbers.md §3 and §14a)
    size = pd.DataFrame(_query(con, "size_check_exceptions"))
    assert len(size) == 190 and size["moa_call"].value_counts().to_dict() == {"bivalent_like": 114, "ambiguous": 76}
    assert (size["moa_basis"] == "no_ligand_atoms").sum() == 49
    conflicts = pd.DataFrame(_query(con, "compound_call_conflicts"))
    designed = conflicts[conflicts["is_designed_chemistry"] == 1]
    assert (len(designed), int(designed["both_decided"].sum()), int(conflicts["both_decided"].sum())) == (89, 62, 256)
    assessed = _n(con, "SELECT count(*) FROM (SELECT ccd_code FROM bound_molecules GROUP BY ccd_code "
                       "HAVING count(DISTINCT pdb_id) >= 2) a JOIN compounds c USING (ccd_code) WHERE c.is_designed_chemistry")
    assert assessed == 457

    # layers (dataset_numbers.md §4a): entries, only, molecules, compounds
    layers = {r["layer"]: (r["entries"], r["entries_only"], r["molecules"], r["compounds"])
              for r in _query(con, "proximity_layers")}
    assert layers == {"designed": (3_514, 2_575, 9_682, 2_319), "endogenous": (5_387, 3_809, 80_334, 533),
                      "additive": (772, 67, 4_382, 48), "recurrent": (3_734, 2_616, 19_656, 100)}
    vhl_cdo1 = {r["pdb_id"] for r in _query(con, "system_structures", system_pair="P40337|Q16878")}
    assert "8vl9" in vhl_cdo1
    # either order, and stray spaces, find the same system
    assert {r["pdb_id"] for r in _query(con, "system_structures", system_pair="Q16878 | P40337")} == vhl_cdo1
    a1aci = _query(con, "compound_structures", ccd="a1aci")
    assert [(r["pdb_id"], r["bm_id"], r["moa_call"], r["moa_rule"]) for r in a1aci] == [("8vl9", "bm1", "glue_like", "G1")]
    fsc = _query(con, "compound_structures", ccd="FSC")
    assert (len(fsc), len({r["pdb_id"] for r in fsc})) == (31, 17)

    fam = {r["family"]: (r["compounds"], r["molecules"], r["entries"], r["entries_higher_order"])
           for r in _query(con, "endogenous_families")}
    assert fam == {"lipid": (225, 28_387, 2_209, 1_225), "glycan": (52, 3_868, 1_536, 60),
                   "tetrapyrrole": (54, 33_629, 1_522, 641), "metal cluster": (33, 2_057, 1_061, 1),
                   "isoprenoid": (96, 10_434, 946, 549), "cofactor": (73, 1_959, 931, 61)}

    nat = _query(con, "natural_glues")
    per_ccd = {c: len({r["pdb_id"] for r in nat if r["ccd_code"] == c})
               for c in ("RAP", "RAD", "ARD", "FK5", "FSC", "CW1", "CX7")}
    assert per_ccd == {"RAP": 11, "RAD": 2, "ARD": 2, "FK5": 7, "FSC": 17, "CW1": 1, "CX7": 1}
    assert {"2p1n", "2p1o", "2p1q"} <= {r["pdb_id"] for r in nat}

    tiers = {r["registry_tier"]: r["entries"] for r in _query(con, "registry_outside_reference")}
    assert tiers == {"drug": 810, "registry": 1_312}


def test_links_on_query_pages_show_the_rows_they_count(db):
    """Each family link of the endogenous query opens exactly that family's entries; the
    registry links open the tiers the description counts. Filters as Datasette applies them:
    __contains is LIKE '%value%', = is equality."""
    con, _ = db

    def links(query):
        html_text = html.unescape(_queries()[query]["description_html"])
        return [dict(parse_qsl(h)) for h in re.findall(r'href="entries\?([^"]+)"', html_text)]

    def count(where, *args):
        return con.execute(f"SELECT count(*) FROM entries WHERE {where}", args).fetchone()[0]

    families = {r["family"]: r["entries"] for r in _query(con, "endogenous_families")}
    shown = {f["endogenous_families__contains"]:
             count("endogenous_families LIKE ?", f"%{f['endogenous_families__contains']}%")
             for f in links("endogenous_families")}
    assert shown == families

    counts = []
    for f in links("registry_outside_reference"):
        tiers = (f.get("registry_tier__in") or f["registry_tier"]).split(",")
        counts.append(count(f"in_ups_reference = ? AND registry_tier IN ({','.join('?' * len(tiers))})",
                            int(f["in_ups_reference"]), *tiers))
    assert counts == [810, 1_312, 2_122]


def test_landing_text_names_the_exported_build(db):
    con, _ = db
    version, release, data_doi, code_doi, commit = con.execute(
        "SELECT proxipdb_version, pdb_release_date, data_doi, code_doi, pipeline_git_commit FROM build").fetchone()
    text = METADATA.read_text()
    for value in (f"v{version}", release, data_doi, code_doi, commit[:7]):
        assert value in text, f"metadata.yml does not name {value}: update it for this build"
