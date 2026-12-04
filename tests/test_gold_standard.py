"""
Tests for scripts/gold_standard.py — external validation against the
literature-curated structure lists.

Parsing is tested on synthetic cells covering every separator and junk value
the three sources actually contain.  Two tests additionally run against the
real files when they are present in external_data/, and skip otherwise, so the
suite stays runnable on a fresh clone.

No network calls.
"""

from pathlib import Path

import pandas as pd
import pytest

from scripts import gold_standard as gs

EXTERNAL = Path(__file__).resolve().parent.parent / "external_data"
has_real_files = EXTERNAL.exists() and any(
    (EXTERNAL / s.filename).exists() for s in gs.GOLD_SOURCES
)
real_only = pytest.mark.skipif(
    not has_real_files, reason="external_data gold-standard files not present"
)


# ---------------------------------------------------------------------------
# Parsing
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("cell,expected", [
    ("6SIP", {"6sip"}),
    ("3OGM/3OGK", {"3ogm", "3ogk"}),                 # TPDdb separator
    ("3BBR, 3B6Q", {"3bbr", "3b6q"}),                # PROTAC-DB separator
    ("6W8I", {"6w8i"}),
    ("5t35", {"5t35"}),                              # already lower case
    ("  7NXW  ", {"7nxw"}),                          # whitespace
    ("1ABC;2DEF|3GHI 4JKL", {"1abc", "2def", "3ghi", "4jkl"}),
    ("6SIP and 7NXW", {"6sip", "7nxw"}),             # "and" is not an ID
    ("pdb_00006sip", {"6sip"}),                      # extended ID -> short form
])
def test_extract_handles_every_real_separator(cell, expected):
    assert gs.extract_pdb_ids([cell]) == expected


@pytest.mark.parametrize("junk", [
    None, "", "   ", "N/A", "-", "none", "not available",
    "10.1038/s41589-025-01936-x", "CRBN", "ABCD", "12345", "1A", float("nan"),
])
def test_extract_rejects_junk(junk):
    assert gs.extract_pdb_ids([junk]) == set()


def test_missing_file_is_not_an_error(tmp_path):
    src = gs.GOLD_SOURCES[0]
    ids, prov = gs.load_gold_source(src, tmp_path)
    assert ids == set()
    assert prov["available"] is False
    assert prov["error"] is None


def test_wrong_column_is_reported_not_raised(tmp_path):
    p = tmp_path / "TPD_PDB.txt"
    p.write_text("TPD_ID\tSomethingElse\nTPD-1\t6SIP\n")
    ids, prov = gs.load_gold_source(gs.GOLD_SOURCES[0], tmp_path)
    assert ids == set()
    assert "not found" in prov["error"]


def test_recall_table_union_and_per_source():
    by_key = {"tpddb": {"a1aa", "b2bb"}, "protacdb_glue": {"b2bb", "c3cc"}}
    gold = gs.build_gold_standard(by_key)
    proxi = {"a1aa", "b2bb"}
    tbl = gs.recall_table(gold, proxi).set_index("gold_source")
    assert tbl.at["tpddb", "recall"] == 1.0
    assert tbl.at["protacdb_glue", "recall"] == 0.5
    assert tbl.at["UNION (all sources)", "n_gold"] == 3
    assert tbl.at["UNION (all sources)", "n_recovered"] == 2
    assert tbl.at["listed by 2+ sources", "n_gold"] == 1


def test_obsolete_entry():
    cls, _ = gs.classify_miss("1xxx", in_final=False,
                              diagnosis={"exists": False})
    assert cls == "obsolete_entry"


@pytest.mark.parametrize("n_ent", [0, 1])
def test_binary_cocrystal_is_a_gold_standard_artefact_not_a_miss(n_ent):
    cls, detail = gs.classify_miss(
        "1abc", in_final=False,
        diagnosis={"exists": True, "n_protein_entities": n_ent})
    assert cls == "not_a_ternary_candidate"
    assert str(n_ent) in detail


# Each miss is attributed to the first pipeline stage that rejects it, Step 1
# first (v1.1.1), so the tests below say that the structure passed Step 1.


def test_weight_window_miss():
    cls, detail = gs.classify_miss(
        "1abc", in_final=False, in_step1=True,
        diagnosis={"exists": True, "n_protein_entities": 2,
                   "has_interacting_ligand": True,
                   "ligand_weights": [60.0, 98.0]})
    assert cls == "outside_weight_window"
    assert "150-1700" in detail


def test_no_bridging_instance_is_the_by_design_exclusion():
    cls, detail = gs.classify_miss(
        "1abc", in_final=False, in_step1=True,
        diagnosis={"exists": True, "n_protein_entities": 2,
                   "has_interacting_ligand": True,
                   "has_bridging_instance": False})
    assert cls == "no_bridging_instance"
    assert "two distinct protein entities" in detail


def test_mutual_ppi_miss():
    """Only a build that applied the mutual-PPI requirement (v1.1 scope) can
    lose a structure to it, and the verdict reads the per-pair test, never the
    pooled `mutual_ppi` approximation."""
    cls, _ = gs.classify_miss(
        "1abc", in_final=False, in_step1=True, require_mutual_ppi=True,
        diagnosis={"exists": True, "n_protein_entities": 2,
                   "has_interacting_ligand": True,
                   "has_bridging_instance": True, "mutual_ppi_pairwise": False})
    assert cls == "failed_mutual_ppi"


def test_unexplained_is_the_last_resort():
    cls, _ = gs.classify_miss(
        "1abc", in_final=False, in_step1=True,
        diagnosis={"exists": True, "n_protein_entities": 2,
                   "has_interacting_ligand": True,
                   "shared_ligand_entity": True,
                   "has_weight_qualifying_pair": True,
                   "mutual_ppi_pairwise": True,
                   "has_bridging_instance": True})
    assert cls == "unexplained"


@pytest.fixture(scope="module")
def real_sources():
    """Parse the real gold-standard files ONCE.

    The PROTAC-DB spreadsheets take about 15 s each to open, so a per-test call
    made this file slower than the rest of the suite put together. Module scope
    is safe here because every consumer only reads.
    """
    if not EXTERNAL.exists():
        pytest.skip("external_data/ not present")
    by_key, prov = gs.load_all_gold_sources(EXTERNAL)
    return by_key, prov


def test_real_files_parse_to_plausible_id_counts(real_sources):
    """The one test that would notice an upstream file changing shape: a renamed
    column or a new ID format shows up here as an empty or malformed source."""
    by_key, prov = real_sources
    assert prov["available"].any()
    for key, ids in by_key.items():
        if not ids:
            continue
        assert all(gs.PDB_ID_RE.match(i) for i in ids), key
        assert all(i == i.lower() for i in ids), key


def test_real_union_is_a_usable_benchmark_size(real_sources):
    by_key, _ = real_sources
    gold = gs.build_gold_standard(by_key)
    # Sanity floor and ceiling: a few hundred curated ternary structures.
    assert 100 < len(gold) < 5000
    assert gold["pdb_id"].is_unique


def test_known_proxipdb_entries_appear_in_the_real_gold_standard(real_sources):
    """8vl9 is the project's canonical validation structure and 7axn is in its
    hook set; both should be claimed by at least one external source, which
    confirms the parse targets the right column."""
    by_key, _ = real_sources
    union = set().union(*by_key.values())
    assert "8vl9" in union
    assert "7axn" in union


# ---------------------------------------------------------------------------
# Configurable file names (v1.1.1)
# ---------------------------------------------------------------------------


def test_glob_override_picks_the_newest_release(tmp_path):
    """ISO dates sort lexically, so the last match is the newest download."""
    for date, pid in [("2026-06-06", "1aaa"), ("2026-09-09", "2bbb"),
                      ("2026-07-07", "3ccc")]:
        (tmp_path / f"TPD_{date}.txt").write_text(
            f"TPD_ID\tComplex_PDB_ID\nTPD-1\t{pid.upper()}\n")
    ids, _ = gs.load_gold_source(gs.GOLD_SOURCES[0], tmp_path,
                                 filename="TPD_*.txt")
    assert ids == {"2bbb"}


def test_unknown_override_key_is_refused_not_ignored(tmp_path):
    """A silently unapplied override would look like a parsing failure later."""
    with pytest.raises(KeyError, match="unknown source key"):
        gs.load_all_gold_sources(tmp_path, filenames={"protacdb": "x.xlsx"})


# ---------------------------------------------------------------------------
# PDBe Solr field conventions
#
# This block exists because the miss diagnostic broke twice on these two
# fields and both failures were silent: the cell filed every miss into one
# class and printed a clean-looking "100% recovered or correctly excluded".
# The first fix corrected the field SHAPE and declared victory; the re-run
# then reported 0/293 accessions with >= 2 protein entities, because the
# remaining fault was the field VALUE. Shape and value are tested separately
# below for that reason.
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("raw,expected", [
    (["Protein"], ["Protein"]),           # the normal Solr case: an array
    ("Protein", ["Protein"]),             # a few fields arrive scalar
    (None, []),                           # absent field
    ([], []),                             # present but empty
    (["Protein", None], ["Protein"]),     # nulls inside the array
    (("A", "B"), ["A", "B"]),             # tuple
])
def test_as_list_normalises_every_shape_solr_returns(raw, expected):
    assert gs.as_list(raw) == expected


@pytest.mark.parametrize("molecule_type,expected", [
    (["Protein"], True),                  # Solr SEARCH index convention
    ("Protein", True),
    (["Polypeptide(L)"], True),           # entry / Graph API convention
    ("polypeptide(L)", True),
    (["protein", "DNA"], True),           # mixed assembly still has a protein
    (["DNA"], False),
    (["RNA"], False),
    (["Sugar"], False),
    (None, False),
    ([], False),
])
def test_is_protein_entity_accepts_both_services_conventions(molecule_type, expected):
    assert gs.is_protein_entity({"molecule_type": molecule_type}) is expected


def test_a_list_valued_molecule_type_is_not_read_as_a_string():
    """The original defect, pinned directly.

    str(["Polypeptide(L)"]).lower() starts with "['", so the naive
    startswith("polypeptide") check returned False for every protein entity.
    """
    doc = {"molecule_type": ["Polypeptide(L)"]}
    assert str(doc["molecule_type"]).lower().startswith("polypeptide") is False
    assert gs.is_protein_entity(doc) is True


def test_protein_molecule_types_covers_both_vocabularies():
    """A regression guard on the constant itself: dropping either prefix makes
    one of the two PDBe services return no proteins at all."""
    assert "protein" in gs.PROTEIN_MOLECULE_TYPES
    assert "polypeptide" in gs.PROTEIN_MOLECULE_TYPES


def test_the_mutual_ppi_field_name_is_singular():
    """Solr's field is `interacting_uniprot_id`, not `..._ids`. A plural guess
    returns an empty set for every document and reads as 'no mutual PPI'."""
    assert gs.INTERACTING_PARTNER_FIELD == "interacting_uniprot_id"
    doc = {"interacting_uniprot_id": ["P0DTD1", "Q96SW2"]}
    assert gs.interacting_partners(doc) == {"P0DTD1", "Q96SW2"}
    assert gs.interacting_partners({"interacting_uniprot_ids": ["P0DTD1"]}) == set()
