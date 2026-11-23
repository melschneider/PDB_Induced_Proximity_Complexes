"""
Tests for scripts/partner_scope.py — the v1.2 asymmetric weight floor,
the PRO_* accession filter, and peptide-partner labelling.

The load-bearing test is `test_asymmetric_floor_is_strict_superset`: it is the
guarantee that no v1.1 entry is lost by the scope change, asserted over
randomised weights rather than argued from the arithmetic.

Second in importance are the regression tests built from structures the v1.1
diagnostic actually mis-handled: 3iqv (26,201 Da 14-3-3 + 433 Da Raf1 6-mer)
must newly qualify, and 2p1n's auxin (175 Da) must still be rejected by the
ligand floor and not rescued by the protein-side change.
"""

from __future__ import annotations

import random
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import partner_scope as ps  # noqa: E402


# ---------------------------------------------------------------------------
# Weight coercion — the "Unknown" family
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("value,expected", [
    (26201.566, 26201.566),
    ("26201.566", 26201.566),
    (433, 433.0),
    (0, 0.0),
    ("Unknown", None),
    ("", None),
    (None, None),
    (float("nan"), None),
    ([], None),
    ({}, None),
])
def test_entity_weight_numeric(value, expected):
    got = ps.entity_weight_numeric(value)
    if expected is None:
        assert got is None
    else:
        assert got == pytest.approx(expected)


def test_unreadable_weight_is_none_not_zero():
    """
    The v1.1 bug in one line: `float("Unknown")` raises, and `"Unknown" or 0`
    evaluates to `"Unknown"`. Coercion must yield None — a *missing* weight —
    so that downstream code can abstain rather than treat it as 0 Da and
    reject the entity as sub-floor.
    """
    assert ps.entity_weight_numeric("Unknown") is None
    assert ps.entity_weight_numeric("Unknown") != 0
    assert ps.entity_weight_numeric(0) == 0.0  # a real zero is still a value


# ---------------------------------------------------------------------------
# Partner classification
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("weight,expected", [
    (67750.0, "protein"),
    (26201.566, "protein"),
    (2000.1, "protein"),
    (2000.0, "peptide"),        # floor is exclusive, matching v1.1's `> 2000`
    (1070.028, "peptide"),
    (433.416, "peptide"),       # 3iqv Raf1 6-mer, the smallest real partner
    (300.1, "peptide"),
    (300.0, "below_floor"),
    (175.0, "below_floor"),     # auxin — a ligand, never a protein partner
    ("Unknown", "unknown"),
    (None, "unknown"),
])
def test_classify_partner(weight, expected):
    assert ps.classify_partner(weight) == expected


def test_partner_classes_vocabulary_is_closed():
    """Every class the classifier can emit must be documented."""
    emitted = {ps.classify_partner(w)
               for w in (67750, 2000.1, 433, 175, "Unknown", None, 0)}
    assert emitted <= set(ps.PARTNER_CLASSES)


# ---------------------------------------------------------------------------
# THE load-bearing property
# ---------------------------------------------------------------------------

def test_asymmetric_floor_is_strict_superset():
    """
    Any pair that qualified under v1.1's symmetric `both > 2000` must still
    qualify under v1.2's asymmetric `max > 2000 and min > 300`. Checked over
    randomised weights, including the degenerate regions, rather than trusted
    from the inequality.
    """
    rng = random.Random(20260127)
    for _ in range(5000):
        wa = rng.choice([
            rng.uniform(0, 400), rng.uniform(300, 2100),
            rng.uniform(1900, 80000), rng.uniform(0, 80000),
        ])
        wb = rng.choice([
            rng.uniform(0, 400), rng.uniform(300, 2100),
            rng.uniform(1900, 80000), rng.uniform(0, 80000),
        ])
        v11 = ps.pair_weights_qualify(
            wa, wb, symmetric_floor=ps.LEGACY_SYMMETRIC_FLOOR)
        v12 = ps.pair_weights_qualify(wa, wb)
        if v11:
            assert v12, f"v1.1 pair ({wa:.1f}, {wb:.1f}) lost under v1.2"


def test_asymmetric_floor_admits_strictly_more():
    """The superset must be proper, or the change accomplishes nothing."""
    gained = [
        (26201.566, 433.416),   # 3iqv: 14-3-3 sigma + Raf1 6-mer
        (26542.914, 1070.028),  # a 14-3-3 + longer client phosphopeptide
        (67750.234, 350.0),
    ]
    for wa, wb in gained:
        assert not ps.pair_weights_qualify(
            wa, wb, symmetric_floor=ps.LEGACY_SYMMETRIC_FLOOR)
        assert ps.pair_weights_qualify(wa, wb)


@pytest.mark.parametrize("wa,wb", [
    (26201.566, 300.0),     # partner exactly at the floor
    (26201.566, 175.0),     # auxin-sized: not a protein partner
    (1500.0, 1500.0),       # neither side is an anchor
    (26201.566, "Unknown"), # unreadable partner weight
    ("Unknown", "Unknown"),
    (26201.566, None),
])
def test_pairs_that_must_still_be_rejected(wa, wb):
    assert not ps.pair_weights_qualify(wa, wb)


def test_unreadable_weight_never_qualifies_a_pair():
    """
    A pair must not be admitted on a weight nobody could read. This is the
    direction the v1.1 `or 0` bug failed in, and the asymmetric floor widens
    the blast radius, so it is asserted explicitly.
    """
    assert not ps.pair_weights_qualify("Unknown", 26201.566)
    assert not ps.pair_weights_qualify(26201.566, "")
    assert not ps.pair_weights_qualify(float("nan"), 26201.566)


def test_symmetric_mode_reproduces_v11_exactly():
    rng = random.Random(7)
    for _ in range(2000):
        wa, wb = rng.uniform(0, 80000), rng.uniform(0, 80000)
        expected = wa > 2000 and wb > 2000
        assert ps.pair_weights_qualify(
            wa, wb, symmetric_floor=ps.LEGACY_SYMMETRIC_FLOOR) is expected


# ---------------------------------------------------------------------------
# §2.3 — accessions vs PRO_* feature identifiers
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("value", [
    "P31947", "Q04206", "P03372", "O14733", "A0A023GPI8",
    "P31947-2", "P03372-2",          # isoforms are real accessions
])
def test_real_accessions_recognised(value):
    assert ps.is_real_accession(value)
    assert not ps.is_feature_id(value)


@pytest.mark.parametrize("value", [
    "PRO_0000058606", "PRO_0000086144", "VAR_012345", "VSP_000001",
    "CAR_000123",
])
def test_feature_ids_recognised(value):
    assert ps.is_feature_id(value)
    assert not ps.is_real_accession(value)


@pytest.mark.parametrize("value", ["", None, "not-an-accession", 42, [], "PRO_"])
def test_neither_accession_nor_feature_id(value):
    assert not ps.is_real_accession(value)
    assert not ps.is_feature_id(value)


def test_pick_primary_accession_skips_feature_ids():
    """
    The v1.1 code took `accessions[0]`. Sorted accession sets put PRO_* before
    P/Q accessions, so a peptide entity was keyed by a feature ID that no
    downstream UniProt call could resolve — one of the observed failure modes
    in the 170-structure set.
    """
    assert ps.pick_primary_accession(
        ["PRO_0000058606", "PRO_0000086144", "P61981", "Q96RR4"]) == "P61981"
    assert ps.pick_primary_accession(["P31947"]) == "P31947"
    assert ps.pick_primary_accession(["PRO_0000058606"]) is None
    assert ps.pick_primary_accession([]) is None
    assert ps.pick_primary_accession(None) is None


def test_pick_primary_accession_keeps_source_order():
    """
    UniProt / the PDB index list the primary accession first, so the pick must
    be the first REAL accession in the order given — never the lowest-sorting
    one. Sorting here once keyed a fusion entity by whichever protein's
    accession sorted first.
    """
    # Q96RR4 is listed first, so it is the primary although P61981 sorts lower
    assert ps.pick_primary_accession(["Q96RR4", "P61981"]) == "Q96RR4"
    assert ps.pick_primary_accession(["P61981", "Q96RR4"]) == "P61981"
    # and the order is the information: reversing the list changes the answer
    a = ["Q96RR4", "P61981", "O15111"]
    assert ps.pick_primary_accession(a) == "Q96RR4"
    assert ps.pick_primary_accession(a[::-1]) == "O15111"
    # the input is not mutated or reordered
    assert a == ["Q96RR4", "P61981", "O15111"]


def test_pick_primary_accession_skips_feature_ids_in_place():
    """A feature id is skipped wherever it sits; real accessions keep their order."""
    assert ps.pick_primary_accession(["PRO_0000058606", "Q96RR4", "P61981"]) == "Q96RR4"
    assert ps.pick_primary_accession(["Q96RR4", "PRO_0000058606", "P61981"]) == "Q96RR4"
    assert ps.pick_primary_accession(["", None, "  ", "P61981"]) == "P61981"


def test_pick_primary_accession_isoform_first_is_returned_as_written():
    """An isoform listed first is the primary; a later canonical is not preferred."""
    assert ps.pick_primary_accession(["P12345-2", "P12345"]) == "P12345-2"
    assert ps.pick_primary_accession(["P12345-2"]) == "P12345-2"


def test_pick_primary_accession_set_input_is_deterministic():
    """A set has no order to preserve, so it alone is sorted."""
    assert ps.pick_primary_accession({"Q96RR4", "P61981"}) == "P61981"
    assert ps.pick_primary_accession(frozenset({"Q96RR4", "P61981"})) == "P61981"


def test_pick_primary_accession_accepts_array_and_series():
    import numpy as np
    import pandas as pd
    assert ps.pick_primary_accession(np.array(["Q96RR4", "P61981"])) == "Q96RR4"
    assert ps.pick_primary_accession(pd.Series(["Q96RR4", "P61981"])) == "Q96RR4"


@pytest.mark.parametrize("accessions,expected", [
    (["P61981", "PRO_0000058606"], "ok"),
    (["PRO_0000058606", "PRO_0000086144"], "feature_id_only"),
    ([], "none"),
    (None, "none"),
    (["garbage"], "none"),
])
def test_entity_accession_status(accessions, expected):
    assert ps.entity_accession_status(accessions) == expected


def test_entity_admissible_distinguishes_the_two_rejections():
    """
    `feature_id_only` and `none` are both inadmissible but mean different
    things, and the count of the first must be reportable: a processed-peptide
    entity is exactly what §2.1 now admits and also the most likely to carry
    only a feature ID, so the two changes pull against each other.
    """
    assert ps.entity_admissible(["P61981", "PRO_0000058606"])
    assert not ps.entity_admissible(["PRO_0000058606"])
    assert not ps.entity_admissible([])
    assert ps.entity_admissible(["PRO_0000058606"], require_real_accession=False)
    assert not ps.entity_admissible([], require_real_accession=False)


# ---------------------------------------------------------------------------
# Row-level annotation
# ---------------------------------------------------------------------------

def _entry_frame():
    return pd.DataFrame([
        {   # 14-3-3 + client phosphopeptide: a peptide partner
            "pdb_id": "3iqv",
            "protein_entity_to_weight_valid_int_only": {
                "1": 26201.566, "2": 433.416},
        },
        {   # conventional two-protein complex
            "pdb_id": "6boy",
            "protein_entity_to_weight_valid_int_only": {
                "1": 26542.914, "2": 67750.234},
        },
        {   # one weight unreadable
            "pdb_id": "9zzz",
            "protein_entity_to_weight_valid_int_only": {
                "1": 26000.0, "2": "Unknown"},
        },
    ])


def test_peptide_partner_entities():
    df = _entry_frame()
    assert ps.peptide_partner_entities(df.iloc[0]) == {"2": pytest.approx(433.416)}
    assert ps.peptide_partner_entities(df.iloc[1]) == {}
    assert ps.peptide_partner_entities(df.iloc[2]) == {}


def test_annotate_peptide_partners_is_additive():
    df = _entry_frame()
    out = ps.annotate_peptide_partners(df)
    assert list(df.columns) == [c for c in out.columns
                                if c in df.columns]      # nothing renamed
    assert len(out) == len(df)                           # nothing dropped
    assert out["has_peptide_partner"].tolist() == [True, False, False]
    # v1.1 scope is recoverable by filtering, per §25d
    assert len(out[~out["has_peptide_partner"]]) == 2


def test_annotate_does_not_mutate_input():
    df = _entry_frame()
    before = list(df.columns)
    ps.annotate_peptide_partners(df, copy=True)
    assert list(df.columns) == before


# ---------------------------------------------------------------------------
# Per-site labelling — the distinct group for interface analysis
# ---------------------------------------------------------------------------

def _site_frame():
    return pd.DataFrame([
        {"pdb_id": "3iqv", "entity_id": "1", "uniprot_id": "P31947",
         "modality": "mglue", "system_pair": "P31947|P04049", "residue_count": 18},
        {"pdb_id": "3iqv", "entity_id": "2", "uniprot_id": "P04049",
         "modality": "mglue", "system_pair": "P31947|P04049", "residue_count": 4},
        {"pdb_id": "6boy", "entity_id": "1", "uniprot_id": "Q04206",
         "modality": "protac", "system_pair": "Q04206|P03372", "residue_count": 22},
        {"pdb_id": "6boy", "entity_id": "2", "uniprot_id": "P03372",
         "modality": "protac", "system_pair": "Q04206|P03372", "residue_count": 19},
        {"pdb_id": "9zzz", "entity_id": "2", "uniprot_id": "P99999",
         "modality": "mglue", "system_pair": "P99999|P99998", "residue_count": 9},
    ])


def test_label_site_partner_class():
    out = ps.label_site_partner_class(_site_frame(), _entry_frame(), verbose=False)
    assert out["partner_class"].tolist() == [
        "protein", "peptide", "protein", "protein", "unknown"]
    assert out.loc[1, "entity_weight"] == pytest.approx(433.416)
    assert out.loc[4, "entity_weight"] is None or pd.isna(out.loc[4, "entity_weight"])


def test_label_site_partner_class_is_additive():
    site = _site_frame()
    out = ps.label_site_partner_class(site, _entry_frame(), verbose=False)
    assert len(out) == len(site)
    for col in site.columns:
        assert col in out.columns


def test_split_withholds_unknown_from_both_strata():
    """
    The point of the split. An unweighted site must appear in NEITHER frame:
    defaulting it into one would make a missing value look like a measurement,
    which is the failure the §25d empty-list contract exists to prevent.
    """
    labelled = ps.label_site_partner_class(_site_frame(), _entry_frame(),
                                           verbose=False)
    prot, pept = ps.split_by_partner_class(labelled, verbose=False)
    assert len(prot) == 3
    assert len(pept) == 1
    assert len(prot) + len(pept) == len(labelled) - 1     # the 'unknown' site
    assert "9zzz" not in set(prot["pdb_id"]) | set(pept["pdb_id"])


def test_peptide_sites_are_not_pooled_into_protein_comparisons():
    """
    A peptide side contributes fewer residues by construction, so pooling it
    biases every interface statistic in a direction unrelated to mechanism.
    """
    labelled = ps.label_site_partner_class(_site_frame(), _entry_frame(),
                                           verbose=False)
    prot, pept = ps.split_by_partner_class(labelled, verbose=False)
    assert pept["residue_count"].max() < prot["residue_count"].min()
    assert set(prot["partner_class"]) == {"protein"}
    assert set(pept["partner_class"]) == {"peptide"}


def test_split_requires_labelling_first():
    with pytest.raises(KeyError, match="label_site_partner_class"):
        ps.split_by_partner_class(_site_frame(), verbose=False)


# ---------------------------------------------------------------------------
# Entry-level stratification, for frames with no per-site row
# ---------------------------------------------------------------------------

def _pisa_frame():
    """Entry-level, like df_pisa / area_df — keyed by pdb_id, not by entity."""
    return pd.DataFrame([
        {"pdb_id": "3iqv", "modality": "mglue", "pisa_ip_area": 790.0},
        {"pdb_id": "6boy", "modality": "protac", "pisa_ip_area": 695.0},
        {"pdb_id": "9zzz", "modality": "mglue", "pisa_ip_area": 810.0},
    ])


def test_entry_peptide_flag_lookup():
    entry = ps.annotate_peptide_partners(_entry_frame())
    lookup = ps.entry_peptide_flag_lookup(entry)
    assert lookup == {"3iqv": True, "6boy": False, "9zzz": False}


def test_entry_peptide_flag_lookup_empty_without_the_column():
    assert ps.entry_peptide_flag_lookup(_entry_frame()) == {}


def test_stratify_uses_the_frames_own_column_when_present():
    df = _pisa_frame()
    df["has_peptide_partner"] = [True, False, False]
    without, with_pep = ps.stratify_by_peptide_partner(df, verbose=False)
    assert set(without["pdb_id"]) == {"6boy", "9zzz"}
    assert set(with_pep["pdb_id"]) == {"3iqv"}


def test_stratify_joins_an_entry_level_lookup():
    entry = ps.annotate_peptide_partners(_entry_frame())
    lookup = ps.entry_peptide_flag_lookup(entry)
    without, with_pep = ps.stratify_by_peptide_partner(
        _pisa_frame(), lookup, verbose=False)
    assert set(with_pep["pdb_id"]) == {"3iqv"}
    assert len(without) == 2


def test_stratify_is_case_insensitive_on_pdb_id():
    entry = ps.annotate_peptide_partners(_entry_frame())
    lookup = ps.entry_peptide_flag_lookup(entry)
    df = _pisa_frame()
    df["pdb_id"] = df["pdb_id"].str.upper()
    _, with_pep = ps.stratify_by_peptide_partner(df, lookup, verbose=False)
    assert len(with_pep) == 1


def test_stratify_degrades_gracefully_on_a_pre_v12_build():
    """
    THE compatibility contract. These notebooks must still run against a v1.1
    pickle, where neither the column nor the lookup exists. Everything goes to
    the protein–protein stratum — correct for that build, because the symmetric
    floor made a peptide partner impossible — and nothing crashes.
    """
    without, with_pep = ps.stratify_by_peptide_partner(
        _pisa_frame(), None, verbose=False)
    assert len(without) == 3
    assert len(with_pep) == 0
    assert list(with_pep.columns) == list(_pisa_frame().columns)


def test_stratify_warns_when_it_has_to_degrade(capsys):
    """
    Silence here would be the dangerous case: a v1.2 build whose labelling step
    was skipped looks identical to a v1.1 build, and pooling peptide sides into
    a protein–protein comparison is exactly what this labelling prevents.
    """
    ps.stratify_by_peptide_partner(_pisa_frame(), None, verbose=True)
    out = capsys.readouterr().out
    assert "pre-v1.2" in out
    assert "re-run Step 6.1" in out


def test_stratify_flags_rows_missing_from_the_reference():
    df = _pisa_frame()
    df.loc[len(df)] = {"pdb_id": "7new", "modality": "mglue",
                       "pisa_ip_area": 700.0}
    lookup = {"3iqv": True, "6boy": False, "9zzz": False}
    without, with_pep = ps.stratify_by_peptide_partner(df, lookup, verbose=False)
    assert "7new" in set(without["pdb_id"])
    assert len(without) + len(with_pep) == len(df)


def test_stratify_never_loses_or_duplicates_a_row():
    entry = ps.annotate_peptide_partners(_entry_frame())
    lookup = ps.entry_peptide_flag_lookup(entry)
    df = _pisa_frame()
    without, with_pep = ps.stratify_by_peptide_partner(df, lookup, verbose=False)
    assert len(without) + len(with_pep) == len(df)
    assert set(without["pdb_id"]) | set(with_pep["pdb_id"]) == set(df["pdb_id"])
    assert not set(without["pdb_id"]) & set(with_pep["pdb_id"])


def test_partner_class_report_counts_systems_not_just_sites():
    """
    The peptide stratum is extremely redundant — 170 structures reduced to 14
    systems, two of which held 132. A site count alone overstates the
    independent evidence, so the system count must be in the report.
    """
    labelled = ps.label_site_partner_class(_site_frame(), _entry_frame(),
                                           verbose=False)
    rep = ps.partner_class_report(labelled)
    assert {"group", "partner_class", "n_sites", "n_systems",
            "sites_per_system"} <= set(rep.columns)
    assert "ALL" in set(rep["group"])
    assert set(rep["group"]) >= {"ALL", "mglue", "protac"}
    allrow = rep[(rep["group"] == "ALL") & (rep["partner_class"] == "protein")]
    assert int(allrow["n_sites"].iloc[0]) == 3


def test_partner_class_report_survives_missing_optional_columns():
    labelled = ps.label_site_partner_class(_site_frame(), _entry_frame(),
                                           verbose=False)
    bare = labelled.drop(columns=["modality", "system_pair"])
    rep = ps.partner_class_report(bare)
    assert set(rep["group"]) == {"ALL"}
    assert "n_systems" not in rep.columns or rep["n_systems"].isna().all()
