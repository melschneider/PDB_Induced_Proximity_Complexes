"""Tests for add_uniprot_positions — writing the UniProt frame onto df_final.

The whole point of moving this upstream is that a consumer should no longer
have to remember that entity-sequence positions are not comparable with
external annotation. These tests cover the contract that makes that safe:
an unconvertible site yields an empty list and a provenance saying why, never
an approximate position.
"""

import pandas as pd
import pytest

from scripts import uniprot_numbering as un


# ---------------------------------------------------------------------------
# A bridge that needs no network
# ---------------------------------------------------------------------------
# Canonical: 20 residues. Construct: the same protein with a 5-residue tag in
# front, so entity position n is canonical position n - 5.
CANON = "MKTAYIAKQRQISFVKSHFS"
TAG = "GSHMG"
CONSTRUCT = TAG + CANON


class FakeBridge(un.NumberingBridge):
    """NumberingBridge with the UniProt fetch replaced by a dict."""

    def __init__(self, sequences, **kw):
        super().__init__(cache_path=None, **kw)
        self._seqs = dict(sequences)

    def uniprot_sequence(self, accession):
        return self._seqs.get(accession, "")


def bridge():
    return FakeBridge({"P00001": CANON})


def make_row(**over):
    row = {
        "pdb_id": "8vl9",
        "residues_involvement_entityseq": {
            # construct positions 6..9 -> canonical 1..4 (M,K,T,A)
            "1 - bm1": ["6M", "7K", "8T", "9A"],
        },
        "valid_entity_sequences_construct": {"1": CONSTRUCT},
        "protein_entity_to_uniprot_primary_valid_int_only": {"1": "P00001"},
    }
    row.update(over)
    return pd.DataFrame([row])


# ---------------------------------------------------------------------------
# The happy path
# ---------------------------------------------------------------------------


def test_positions_are_converted_to_the_canonical_frame():
    out, _ = un.add_uniprot_positions(make_row(), bridge(), progress=False)
    assert out.at[0, "residues_involvement_uniprot"]["1 - bm1"] == [1, 2, 3, 4]


def test_provenance_is_recorded_per_site():
    out, _ = un.add_uniprot_positions(make_row(), bridge(), progress=False)
    prov = out.at[0, "residues_involvement_uniprot_provenance"]["1 - bm1"]
    assert prov in un.PROVENANCE_VALUES
    assert prov == "alignment"


def test_missing_accession_yields_empty_and_unavailable():
    df = make_row(protein_entity_to_uniprot_primary_valid_int_only={})
    out, rep = un.add_uniprot_positions(df, bridge(), progress=False)
    assert out.at[0, "residues_involvement_uniprot"]["1 - bm1"] == []
    assert out.at[0, "residues_involvement_uniprot_provenance"]["1 - bm1"] \
        == "unavailable"
    assert rep["by_provenance"]["unavailable"] == 1


def test_unknown_accession_yields_empty_not_a_guess():
    df = make_row(protein_entity_to_uniprot_primary_valid_int_only={"1": "NOPE"})
    out, _ = un.add_uniprot_positions(df, bridge(), progress=False)
    assert out.at[0, "residues_involvement_uniprot"]["1 - bm1"] == []


def test_letters_that_disagree_are_not_converted():
    """The map exists but its letters are wrong — this is the silent-failure
    case the whole numbering exercise is about."""
    df = make_row(residues_involvement_entityseq={
        "1 - bm1": ["6W", "7W", "8W", "9W"]})      # construct says M,K,T,A
    out, _ = un.add_uniprot_positions(df, bridge(), progress=False)
    assert out.at[0, "residues_involvement_uniprot"]["1 - bm1"] == []
    assert out.at[0, "residues_involvement_uniprot_provenance"]["1 - bm1"] \
        == "unvalidated"


def test_require_validated_false_lets_a_suspect_map_through():
    df = make_row(residues_involvement_entityseq={
        "1 - bm1": ["6W", "7W", "8W", "9W"]})
    out, _ = un.add_uniprot_positions(df, bridge(), progress=False,
                                      require_validated=False)
    assert out.at[0, "residues_involvement_uniprot"]["1 - bm1"] == [1, 2, 3, 4]


def test_positions_outside_the_canonical_sequence_are_counted_unmapped():
    """Tag residues have no canonical counterpart and must be reported, not
    mapped to something plausible."""
    df = make_row(residues_involvement_entityseq={
        "1 - bm1": ["1G", "2S", "6M", "7K"]})       # 1,2 are tag
    out, _ = un.add_uniprot_positions(df, bridge(), progress=False)
    assert out.at[0, "residues_involvement_uniprot"]["1 - bm1"] == [1, 2]
    assert out.at[0, "residues_involvement_uniprot_unmapped"]["1 - bm1"] == 2


# ---------------------------------------------------------------------------
# Multiple entities and bound molecules
# ---------------------------------------------------------------------------


def test_one_unconvertible_site_does_not_affect_its_neighbour():
    df = make_row(
        residues_involvement_entityseq={
            "1 - bm1": ["6M", "7K"],
            "2 - bm1": ["1M"],
        },
        valid_entity_sequences_construct={"1": CONSTRUCT},   # entity 2 missing
        protein_entity_to_uniprot_primary_valid_int_only={
            "1": "P00001", "2": "P00001"},
    )
    out, _ = un.add_uniprot_positions(df, bridge(), progress=False)
    assert out.at[0, "residues_involvement_uniprot"]["1 - bm1"] == [1, 2]
    assert out.at[0, "residues_involvement_uniprot"]["2 - bm1"] == []


def test_pisa_interface_residues_are_converted_in_place():
    df = make_row(pisa_data={"ip_area": 700.0,
                             "ip_residues_by_entity_entityseq": {"1": [6, 7, 8]}})
    out, rep = un.add_uniprot_positions(df, bridge(), progress=False)
    pd_ = out.at[0, "pisa_data"]
    assert pd_["ip_residues_by_entity_uniprot"] == {"1": [1, 2, 3]}
    assert pd_["ip_residues_by_entity_entityseq"] == {"1": [6, 7, 8]}   # kept
    assert rep["n_pisa_rows_converted"] == 1


def test_missing_residues_column_raises_a_named_error():
    df = pd.DataFrame([{"pdb_id": "8vl9"}])
    with pytest.raises(KeyError, match="residues_involvement_entityseq"):
        un.add_uniprot_positions(df, bridge(), progress=False)


def test_report_text_explains_the_empty_list_contract():
    _, rep = un.add_uniprot_positions(make_row(), bridge(), progress=False)
    txt = un.format_uniprot_frame_report(rep)
    assert "EMPTY list" in txt
    assert "never an approximate position" in txt
