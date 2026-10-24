"""Tests for pure parsing logic in scripts/pdbe_conservation_data_retrieval.py."""
import pytest
from scripts.pdbe_conservation_data_retrieval import PDBConservationRetriever


@pytest.fixture(autouse=True)
def retriever():
    """Instantiate PDBConservationRetriever without network calls."""
    return PDBConservationRetriever()


# ── parse_valid_entities ───────────────────────────────────────────────

class TestParseValidEntities:


    def test_returns_empty_for_nan(self, retriever):
        assert retriever.parse_valid_entities(float("nan")) == {}


    def test_returns_empty_for_bad_string(self, retriever):
        """A malformed string that neither JSON nor ast.literal_eval can parse."""
        result = retriever.parse_valid_entities("not a valid dict")
        assert result == {}


class TestParseBindingSites:

    def test_parses_json_string(self, retriever):
        s = '{"5 - bm1": ["10", "20"]}'
        result = retriever.parse_binding_sites(s)
        assert result == {"5 - bm1": ["10", "20"]}


    def test_returns_empty_for_bad_string(self, retriever):
        result = retriever.parse_binding_sites("not valid")
        assert result == {}


class TestExtractResidueNumber:


    def test_returns_none_for_no_digits(self, retriever):
        assert retriever.extract_residue_number("ABC") is None


class TestParsePpResidues:

    def test_parses_json_string(self, retriever):
        s = '{"5": [10, 20]}'
        assert retriever.parse_pp_residues(s) == {"5": [10, 20]}


    def test_returns_empty_for_bad_string(self, retriever):
        assert retriever.parse_pp_residues("not valid") == {}


# ── calculate_binding_site_conservation ────────────────────────────────

class TestCalculateBindingSiteConservation:
    def test_returns_empty_for_empty_score_map(self, retriever):
        result = retriever.calculate_binding_site_conservation({}, ["10", "20"])
        assert result["avg_binding_site_conservation"] is None
        assert result["binding_site_conservation_scores"] == []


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
