"""Tests for pure utility functions in scripts/plot_style.py."""
import pytest
from scripts.plot_style import cm, modality_key, _lighten


# ── cm ─────────────────────────────────────────────────────────────────

class TestCm:
    def test_converts_mm_to_inches(self):
        inches = cm(85, 70)
        assert inches == pytest.approx((85 / 25.4, 70 / 25.4))

    def test_returns_tuple_of_floats(self):
        result = cm(170, 90)
        assert isinstance(result, tuple)
        assert len(result) == 2
        assert all(isinstance(v, float) for v in result)

    def test_double_col_is_wider_than_single(self):
        single = cm(85, 70)
        double = cm(170, 70)
        assert double[0] > single[0]

    def test_zero_dimensions(self):
        assert cm(0, 0) == (0.0, 0.0)


# ── modality_key ───────────────────────────────────────────────────────

class TestModalityKey:
    def test_maps_plural_to_singular(self):
        assert modality_key("Molecular Glues") == "Molecular Glue"
        assert modality_key("PROTACs") == "PROTAC"
        assert modality_key("Molecular Hooks") == "Molecular Hook"

    def test_passes_through_already_singular(self):
        assert modality_key("Molecular Glue") == "Molecular Glue"
        assert modality_key("PROTAC") == "PROTAC"

    def test_unknown_label_unchanged(self):
        assert modality_key("UnknownLabel") == "UnknownLabel"


# ── _lighten ───────────────────────────────────────────────────────────

class TestLighten:
    def test_returns_valid_hex(self):
        result = _lighten("#0072B2")
        assert result.startswith("#")
        assert len(result) == 7
        assert all(c in "0123456789abcdef" for c in result[1:])

    def test_white_out_at_amount_1(self):
        assert _lighten("#0072B2", amount=1.0) == "#ffffff"

    def test_unchanged_at_amount_0(self):
        # _lighten lowercases the hex output, so compare against lowercase
        assert _lighten("#0072B2", amount=0.0) == "#0072b2"

    def test_lightens_any_hex(self):
        """Any valid hex should lighten toward white."""
        result = _lighten("#D55E00", amount=0.5)
        assert result.startswith("#")
        # Each channel should be >= original
        r_orig = int("#D55E00"[1:3], 16)
        g_orig = int("#D55E00"[3:5], 16)
        b_orig = int("#D55E00"[5:7], 16)
        r_new = int(result[1:3], 16)
        g_new = int(result[3:5], 16)
        b_new = int(result[5:7], 16)
        assert r_new >= r_orig
        assert g_new >= g_orig
        assert b_new >= b_orig
