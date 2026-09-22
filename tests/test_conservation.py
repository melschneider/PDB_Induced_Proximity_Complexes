"""Tests for pure parsing logic in scripts/pdbe_conservation_data_retrieval.py."""
import pytest
from scripts.pdbe_conservation_data_retrieval import PDBConservationRetriever


@pytest.fixture(autouse=True)
def retriever():
    """Instantiate PDBConservationRetriever without network calls."""
    return PDBConservationRetriever()


# ── parse_valid_entities ───────────────────────────────────────────────

class TestParseValidEntities:
    def test_returns_dict_as_is(self, retriever):
        d = {"5": "sp|P12345", "6": "sp|Q67890"}
        assert retriever.parse_valid_entities(d) == d

    def test_parses_stringified_dict(self, retriever):
        s = "{'5': 'sp|P12345', '6': 'sp|Q67890'}"
        result = retriever.parse_valid_entities(s)
        assert result == {"5": "sp|P12345", "6": "sp|Q67890"}

    def test_returns_empty_for_nan(self, retriever):
        assert retriever.parse_valid_entities(float("nan")) == {}

    def test_returns_empty_for_empty_string(self, retriever):
        assert retriever.parse_valid_entities("") == {}

    def test_returns_empty_for_none(self, retriever):
        assert retriever.parse_valid_entities(None) == {}

    def test_returns_empty_for_bad_string(self, retriever):
        """A malformed string that neither JSON nor ast.literal_eval can parse."""
        result = retriever.parse_valid_entities("not a valid dict")
        assert result == {}

    def test_handles_list_of_entities(self, retriever):
        """When a dict is passed, values can be any string."""
        d = {"5": "entry1", "7": "entry2"}
        assert retriever.parse_valid_entities(d) == d


# ── parse_binding_sites ────────────────────────────────────────────────

class TestParseBindingSites:
    def test_returns_dict_as_is(self, retriever):
        d = {"5 - bm1": ["10", "20", "30"]}
        assert retriever.parse_binding_sites(d) == d

    def test_parses_json_string(self, retriever):
        s = '{"5 - bm1": ["10", "20"]}'
        result = retriever.parse_binding_sites(s)
        assert result == {"5 - bm1": ["10", "20"]}

    def test_parses_literal_string(self, retriever):
        s = "{'5 - bm1': ['10', '20']}"
        result = retriever.parse_binding_sites(s)
        assert result == {"5 - bm1": ["10", "20"]}

    def test_returns_empty_for_none(self, retriever):
        assert retriever.parse_binding_sites(None) == {}

    def test_returns_empty_for_empty_string(self, retriever):
        assert retriever.parse_binding_sites("") == {}

    def test_returns_empty_for_bad_string(self, retriever):
        result = retriever.parse_binding_sites("not valid")
        assert result == {}

    def test_returns_empty_for_non_dict_json(self, retriever):
        result = retriever.parse_binding_sites("[1, 2, 3]")
        assert result == {}


# ── extract_residue_number ─────────────────────────────────────────────

class TestExtractResidueNumber:
    def test_extracts_number(self, retriever):
        assert retriever.extract_residue_number("99E") == 99

    def test_extracts_from_string_number(self, retriever):
        assert retriever.extract_residue_number("42") == 42

    def test_returns_none_for_no_digits(self, retriever):
        assert retriever.extract_residue_number("ABC") is None

    def test_returns_none_for_empty(self, retriever):
        assert retriever.extract_residue_number("") is None


# ── parse_pp_residues ──────────────────────────────────────────────────

class TestParsePpResidues:
    def test_returns_dict_as_is(self, retriever):
        d = {"5": [10, 20]}
        assert retriever.parse_pp_residues(d) == d

    def test_parses_json_string(self, retriever):
        s = '{"5": [10, 20]}'
        assert retriever.parse_pp_residues(s) == {"5": [10, 20]}

    def test_returns_empty_for_none(self, retriever):
        assert retriever.parse_pp_residues(None) == {}

    def test_returns_empty_for_empty_string(self, retriever):
        assert retriever.parse_pp_residues("") == {}

    def test_returns_empty_for_bad_string(self, retriever):
        assert retriever.parse_pp_residues("not valid") == {}


# ── calculate_binding_site_conservation ────────────────────────────────

class TestCalculateBindingSiteConservation:
    def test_returns_empty_for_empty_score_map(self, retriever):
        result = retriever.calculate_binding_site_conservation({}, ["10", "20"])
        assert result["avg_binding_site_conservation"] is None
        assert result["binding_site_conservation_scores"] == []

    def test_returns_empty_for_no_matching_residues(self, retriever):
        score_map = {5: 2.5, 10: 1.8}
        result = retriever.calculate_binding_site_conservation(score_map, ["99", "88"])
        assert result["avg_binding_site_conservation"] is None

    def test_computes_stats(self, retriever):
        score_map = {10: 2.5, 20: 1.8, 30: 3.2}
        result = retriever.calculate_binding_site_conservation(score_map, ["10", "20", "30"])
        assert result["avg_binding_site_conservation"] == round((2.5 + 1.8 + 3.2) / 3, 3)
        assert result["max_binding_site_conservation"] == 3.2
        assert result["min_binding_site_conservation"] == 1.8

    def test_counts_highly_conserved(self, retriever):
        """Score >= 2 counts as highly conserved."""
        score_map = {10: 2.5, 20: 1.5, 30: 3.0}
        result = retriever.calculate_binding_site_conservation(score_map, ["10", "20", "30"])
        assert result["highly_conserved_binding_residues"] == 2

    def test_returns_empty_for_empty_binding_residues(self, retriever):
        result = retriever.calculate_binding_site_conservation({10: 2.5}, [])
        assert result["avg_binding_site_conservation"] is None
