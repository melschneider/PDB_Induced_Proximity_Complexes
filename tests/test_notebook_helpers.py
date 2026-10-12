"""Tests for pure-logic helpers extracted from notebook cells.

These functions are the validation and filtering logic of the ProxiPDB
pipeline.  They are tested here so that real logic bugs are caught
without running the full notebook (which requires network calls).
"""
import random
import re

import pandas as pd
import pytest
from scripts.notebook_helpers import (
    surviving_contacts,
    filter_by_residue_contacts,
    filter_by_ligand_frequency,
    row_has_ligand_in_weight_range,
    filter_by_weight,
    filter_by_uniprot_set,
    is_higher_order_row,
    filter_higher_order,
    row_has_strong_single_residue_interaction,
    covalent_bm_ids,
    row_has_covalent_bond,
    mglue_range,
    protac_range,
    mhook_range,
    lig_freq_threshold_60,
    MIN_RESIDUE_CONTACTS,
    PI_ITYPES,
    HBOND_ITYPES,
    PAIR_KEYED_COLUMNS,
    BM_KEYED_COLUMNS,
    ENTITY_KEYED_COLUMNS,
    ENTITY_TO_BM_COLUMNS,
    CCD_KEYED_COLUMNS,
    LIGAND_ENTITY_KEYED_COLUMNS,
)


# ── filter_by_weight ───────────────────────────────────────────────────

def make_row(pdb_id, ligands_weights, interaction_type=None, bm_profile=None, uniprots=None):
    """Helper to build a minimal DataFrame row."""
    return pd.Series({
        "pdb_id": pdb_id,
        "frequency_in_pdb": ligands_weights,
        "valid_ligand_id_to_weight": {lid: w for lid, w in ligands_weights.items()},
        "interaction_type": interaction_type or {},
        "bm_interaction_profile": bm_profile or {},
        "primary_uniprot_accessions_valid_int_only_list": uniprots or [],
    })


def make_df(rows):
    """Build a DataFrame from a list of row dicts."""
    return pd.DataFrame(rows, columns=[
        "pdb_id", "frequency_in_pdb", "valid_ligand_id_to_weight",
        "interaction_type", "bm_interaction_profile",
        "primary_uniprot_accessions_valid_int_only_list",
    ])


class TestFilterByWeight:
    def test_keeps_in_range(self):
        df = make_df([
            make_row("8vl9", {"ccd1": 350.0}),
            make_row("9efv", {"ccd2": 900.0}),
        ])
        result = filter_by_weight(df, mglue_range)
        assert len(result) == 1
        assert result.iloc[0]["pdb_id"] == "8vl9"

    def test_filters_outside_range(self):
        df = make_df([
            make_row("8vl9", {"ccd1": 100.0}),   # below mglue min
            make_row("9efv", {"ccd2": 2000.0}),  # above mglue max
        ])
        result = filter_by_weight(df, mglue_range)
        assert len(result) == 0

    def test_protac_range(self):
        df = make_df([
            make_row("8vl9", {"ccd1": 350.0}),
            make_row("9efv", {"ccd2": 1000.0}),
        ])
        result = filter_by_weight(df, protac_range)
        assert len(result) == 1
        assert result.iloc[0]["pdb_id"] == "9efv"

    def test_boundary_lower(self):
        df = make_df([make_row("8vl9", {"ccd1": 200.0})])
        result = filter_by_weight(df, mglue_range)
        assert len(result) == 1  # inclusive boundary

    def test_boundary_upper(self):
        df = make_df([make_row("8vl9", {"ccd1": 700.0})])
        result = filter_by_weight(df, mglue_range)
        assert len(result) == 1  # inclusive boundary

    def test_empty_dataframe(self):
        df = make_df([])
        result = filter_by_weight(df, mglue_range)
        assert len(result) == 0

    def test_no_ligands(self):
        df = make_df([make_row("8vl9", {})])
        result = filter_by_weight(df, mglue_range)
        assert len(result) == 0


# ── row_has_ligand_in_weight_range ─────────────────────────────────────

class TestRowHasLigandInWeightRange:
    def test_true_when_in_range(self):
        row = make_row("8vl9", {"ccd1": 350.0})
        assert row_has_ligand_in_weight_range(row, 200, 700) is True

    def test_false_when_outside_range(self):
        row = make_row("8vl9", {"ccd1": 100.0})
        assert row_has_ligand_in_weight_range(row, 200, 700) is False

    def test_false_when_no_ligands(self):
        row = make_row("8vl9", {})
        assert row_has_ligand_in_weight_range(row, 200, 700) is False

    def test_ignores_missing_weight(self):
        row = make_row("8vl9", {"ccd1": 100.0, "ccd2": 500.0})
        # ccd2 not in valid_ligand_id_to_weight → treated as weight None → skipped
        result = row_has_ligand_in_weight_range(row, 600, 800)
        assert result is False


# ── filter_by_ligand_frequency ─────────────────────────────────────────

class TestFilterByLigandFrequency:
    def test_keeps_below_threshold(self):
        df = make_df([
            make_row("8vl9", {"ccd1": 50}),
            make_row("9efv", {"ccd2": 500}),
        ])
        result = filter_by_ligand_frequency(df, lig_freq_threshold_60)
        assert len(result) == 1
        assert result.iloc[0]["pdb_id"] == "8vl9"

    def test_filters_above_threshold(self):
        df = make_df([make_row("8vl9", {"ccd1": 100})])
        result = filter_by_ligand_frequency(df, lig_freq_threshold_60)
        assert len(result) == 0

    def test_empty_dataframe(self):
        df = make_df([])
        result = filter_by_ligand_frequency(df, 100)
        assert len(result) == 0


# ── filter_by_uniprot_set ──────────────────────────────────────────────

class TestFilterByUniprotSet:
    def test_keeps_matching_rows(self):
        df = make_df([
            make_row("8vl9", {}, uniprots=["P12345", "Q67890"]),
            make_row("9efv", {}, uniprots=["P99999"]),
        ])
        result = filter_by_uniprot_set(df, {"P12345"})
        assert len(result) == 1
        assert result.iloc[0]["pdb_id"] == "8vl9"

    def test_filters_non_matching(self):
        df = make_df([make_row("8vl9", {}, uniprots=["P99999"])])
        result = filter_by_uniprot_set(df, {"P12345"})
        assert len(result) == 0

    def test_empty_uniprot_set_matches_nothing(self):
        df = make_df([make_row("8vl9", {}, uniprots=["P12345"])])
        result = filter_by_uniprot_set(df, set())
        assert len(result) == 0


# ── Residue contact filtering ──────────────────────────────────────────
#
# Fixtures below build a `df_final`-shaped frame from a plain contact table
#   {bm_id: {entity_id: n_contacting_residues}}
# which is the only Step 4 information a residue-contact threshold depends on.

def contacts_to_row(pdb_id, contacts, bm_to_ccd=None, extra=None):
    """Build a df_final-like row from {bm_id: {entity_id: residue_count}}."""
    bm_to_ccd = bm_to_ccd or {bm: f"L{i}" for i, bm in enumerate(sorted(contacts))}
    entities = sorted({e for per_entity in contacts.values() for e in per_entity})
    ccds = sorted(set(bm_to_ccd.values()))

    residue_counts, residues_involvement = {}, {}
    for bm, per_entity in contacts.items():
        for entity, count in per_entity.items():
            residue_counts[f"{entity} - {bm}"] = count
            residues_involvement[f"{entity} - {bm}"] = [f"{i}A" for i in range(count)]

    anchored, recruited, interaction_type = {}, {}, {}
    for bm, per_entity in contacts.items():
        if len(per_entity) < 2:
            continue
        ranked = sorted(per_entity.items(), key=lambda kv: kv[1], reverse=True)
        n = len(ranked)
        interaction_type[bm] = "ternary_3body" if n == 2 else f"higher_order_{n + 1}body"
        anchored[f"{ranked[0][0]}-{bm}"] = {
            "protein_entity": ranked[0][0], "boundMoleculeId": bm,
            "ligand_id": bm_to_ccd[bm], "residue_count": ranked[0][1],
        }
        for entity, count in ranked[1:]:
            recruited[f"{entity}-{bm}"] = {
                "protein_entity": entity, "boundMoleculeId": bm,
                "ligand_id": bm_to_ccd[bm], "residue_count": count,
            }

    row = {
        "pdb_id": pdb_id,
        "residueCounts": residue_counts,
        "residues_involvement": residues_involvement,
        "boundMoleculeIds_filtered": dict(bm_to_ccd),
        "boundMoleculeIds_all": dict(bm_to_ccd),          # immutable reference
        "valid_entity_sequences": {e: "MKV" for e in entities},
        "valid_interacting_protein_entity_to_bm": {
            e: sorted(bm for bm, pe in contacts.items() if e in pe) for e in entities
        },
        "interacting_protein_entity_to_bm": {             # immutable reference
            e: sorted(bm for bm, pe in contacts.items() if e in pe) for e in entities
        },
        "interacting_protein_entities_all": entities,
        "protein_entity_to_uniprot_primary_valid_int_only": {e: f"P{e}" for e in entities},
        "primary_uniprot_accessions_valid_int_only_list": [f"P{e}" for e in entities],
        "anchored_proteins_P1": anchored,
        "recruited_proteins_P2": recruited,
        "interaction_type": interaction_type,
        "frequency_in_pdb": {c: 10 for c in ccds},
        "valid_ligand_id_to_weight": {c: 400.0 for c in ccds},
        "valid_shared_ligands": {str(50 + i): c for i, c in enumerate(ccds)},
        "bm_interaction_profile": {
            bm: {"by_entity": {e: {"hbond": 1} for e in per_entity},
                 "water_contact_count": 3}
            for bm, per_entity in contacts.items()
        },
    }
    row.update(extra or {})
    return row


def contacts_to_df(cases):
    """cases: {pdb_id: {bm_id: {entity_id: residue_count}}}"""
    return pd.DataFrame([contacts_to_row(p, c) for p, c in cases.items()])


def bridging_bms(contacts, min_residues, require_all_entities=False):
    """Independent reference implementation of the PDBe bridging rule: a bound
    molecule bridges when >= 2 protein entities each contact it with at least
    `min_residues` residues.  Written from the rule, not from the helper."""
    kept = set()
    for bm, per_entity in contacts.items():
        qualifying = [e for e, n in per_entity.items() if n >= min_residues]
        if len(qualifying) < 2:
            continue
        if require_all_entities and len(qualifying) != len(per_entity):
            continue
        kept.add(bm)
    return kept


class TestSurvivingContacts:
    def test_keeps_bridging_bound_molecule(self):
        row = contacts_to_row("8vl9", {"bm1": {"3": 5, "4": 7}})
        bms, entities, pairs = surviving_contacts(row["residueCounts"], 2)
        assert bms == {"bm1"}
        assert entities == {"3", "4"}
        assert pairs == {"3 - bm1", "4 - bm1"}

    def test_drops_bound_molecule_touching_one_protein(self):
        row = contacts_to_row("8vl9", {"bm1": {"3": 9}})
        assert surviving_contacts(row["residueCounts"], 2) == (set(), set(), set())

    def test_sub_threshold_entity_is_dropped_but_bm_survives(self):
        # 4-body: two proteins clear the threshold, the third does not.
        row = contacts_to_row("9sv3", {"bm1": {"3": 1, "4": 19, "5": 14}})
        bms, entities, _ = surviving_contacts(row["residueCounts"], 2)
        assert bms == {"bm1"}
        assert entities == {"4", "5"}          # entity 3 pruned, entry retained

    def test_require_all_entities_discards_the_bound_molecule(self):
        row = contacts_to_row("9sv3", {"bm1": {"3": 1, "4": 19, "5": 14}})
        bms, _, _ = surviving_contacts(row["residueCounts"], 2, require_all_entities=True)
        assert bms == set()

    def test_threshold_boundary_is_inclusive(self):
        row = contacts_to_row("8vl9", {"bm1": {"3": 2, "4": 2}})
        assert surviving_contacts(row["residueCounts"], 2)[0] == {"bm1"}
        assert surviving_contacts(row["residueCounts"], 3)[0] == set()

    def test_empty_and_none_input(self):
        assert surviving_contacts({}, 2) == (set(), set(), set())
        assert surviving_contacts(None, 2) == (set(), set(), set())


class TestFilterByResidueContacts:
    def test_splits_rows_at_the_threshold(self):
        df = contacts_to_df({
            "8vl9": {"bm1": {"3": 5, "4": 7}},    # passes
            "9efv": {"bm1": {"5": 13, "9": 1, "10": 1}},  # only one entity clears 2
        })
        df_pass, df_below = filter_by_residue_contacts(df, 2)
        assert list(df_pass["pdb_id"]) == ["8vl9"]
        assert list(df_below["pdb_id"]) == ["9efv"]

    def test_prunes_sub_threshold_entity_from_cell_contents(self):
        df = contacts_to_df({"9sv3": {"bm1": {"3": 1, "4": 19, "5": 14}}})
        row = filter_by_residue_contacts(df, 2)[0].iloc[0]

        assert row["residueCounts"] == {"4 - bm1": 19, "5 - bm1": 14}
        assert set(row["residues_involvement"]) == {"4 - bm1", "5 - bm1"}
        assert set(row["valid_entity_sequences"]) == {"4", "5"}
        assert set(row["protein_entity_to_uniprot_primary_valid_int_only"]) == {"4", "5"}
        assert row["primary_uniprot_accessions_valid_int_only_list"] == ["P4", "P5"]
        assert set(row["interacting_protein_entities_all"]) == {"4", "5"}
        assert set(row["bm_interaction_profile"]["bm1"]["by_entity"]) == {"4", "5"}
        assert set(row["recruited_proteins_P2"]) == {"5-bm1"}   # entity 3 pruned
        assert set(row["anchored_proteins_P1"]) == {"4-bm1"}    # highest count kept

    def test_leaves_immutable_reference_columns_alone(self):
        df = contacts_to_df({"9sv3": {"bm1": {"3": 1, "4": 19, "5": 14}}})
        original, pruned = df.iloc[0], filter_by_residue_contacts(df, 2)[0].iloc[0]
        assert pruned["boundMoleculeIds_all"] == original["boundMoleculeIds_all"]
        assert pruned["interacting_protein_entity_to_bm"] == \
               original["interacting_protein_entity_to_bm"]
        assert pruned["bm_interaction_profile"]["bm1"]["water_contact_count"] == 3

    def test_drops_a_bound_molecule_that_stops_bridging(self):
        df = contacts_to_df({"8vl9": {"bm1": {"3": 5, "4": 7}, "bm2": {"3": 5, "4": 1}}})
        row = filter_by_residue_contacts(df, 2)[0].iloc[0]
        assert set(row["boundMoleculeIds_filtered"]) == {"bm1"}
        assert set(row["bm_interaction_profile"]) == {"bm1"}
        assert set(row["interaction_type"]) == {"bm1"}
        assert all(k.endswith("bm1") for k in row["residueCounts"])

    def test_ligand_lookups_follow_the_surviving_ccds(self):
        df = contacts_to_df({"8vl9": {"bm1": {"3": 5, "4": 7}, "bm2": {"3": 5, "4": 1}}})
        row = filter_by_residue_contacts(df, 2)[0].iloc[0]
        kept_ccds = set(row["boundMoleculeIds_filtered"].values())
        assert set(row["frequency_in_pdb"]) == kept_ccds
        assert set(row["valid_ligand_id_to_weight"]) == kept_ccds
        assert set(row["valid_shared_ligands"].values()) == kept_ccds

    def test_below_threshold_frame_is_returned_unmodified(self):
        df = contacts_to_df({"9efv": {"bm1": {"5": 13, "9": 1, "10": 1}}})
        _, df_below = filter_by_residue_contacts(df, 2)
        original = df.iloc[0]
        for column in ("residueCounts", "interaction_type", "anchored_proteins_P1",
                       "recruited_proteins_P2", "bm_interaction_profile"):
            assert df_below.iloc[0][column] == original[column]

    def test_preserves_columns_and_index(self):
        df = contacts_to_df({"8vl9": {"bm1": {"3": 5, "4": 7}},
                             "9efv": {"bm1": {"5": 13, "9": 1, "10": 1}}})
        df_pass, df_below = filter_by_residue_contacts(df, 2)
        assert list(df_pass.columns) == list(df.columns)
        assert list(df_below.columns) == list(df.columns)
        assert list(df_pass.index) == [0]
        assert list(df_below.index) == [1]
        assert len(df_pass) + len(df_below) == len(df)

    def test_empty_dataframe(self):
        df = contacts_to_df({"8vl9": {"bm1": {"3": 5, "4": 7}}}).iloc[0:0]
        df_pass, df_below = filter_by_residue_contacts(df, 2)
        assert len(df_pass) == 0 and len(df_below) == 0

    def test_min_residues_one_is_the_identity_on_df_final(self):
        """Step 4 already ran at min_residues=1, so re-applying it changes nothing."""
        df = contacts_to_df({"8vl9": {"bm1": {"3": 5, "4": 7}},
                             "9sv3": {"bm1": {"3": 1, "4": 19, "5": 14}}})
        df_pass, df_below = filter_by_residue_contacts(df, 1)
        assert len(df_below) == 0
        for column in ("residueCounts", "boundMoleculeIds_filtered", "interaction_type",
                       "anchored_proteins_P1", "recruited_proteins_P2"):
            assert list(df_pass[column]) == list(df[column])

    def test_thresholds_nest(self):
        df = contacts_to_df({
            "a": {"bm1": {"3": 5, "4": 7}},
            "b": {"bm1": {"3": 2, "4": 3}},
            "c": {"bm1": {"3": 1, "4": 9}},
        })
        previous = None
        for min_residues in (1, 2, 3, 4):
            ids = set(filter_by_residue_contacts(df, min_residues)[0]["pdb_id"])
            if previous is not None:
                assert ids <= previous
            previous = ids

    def test_is_idempotent(self):
        df = contacts_to_df({"9sv3": {"bm1": {"3": 1, "4": 19, "5": 14}}})
        once = filter_by_residue_contacts(df, 2)[0]
        twice = filter_by_residue_contacts(once, 2)[0]
        assert once.iloc[0].to_dict() == twice.iloc[0].to_dict()


# ── Derivation equivalence ─────────────────────────────────────────────
#
# The pipeline runs ONE Step 4 API pass, at min_residues=1, and derives every
# stricter dataset from the returned `residueCounts`.  That is only sound if the
# derivation reproduces what a real pass at min_residues=N would have returned.
# These tests check that claim against an independent implementation of the
# bridging rule, over randomised contact topologies.

class TestDerivationMatchesDirectFiltering:
    @pytest.mark.parametrize("min_residues", [2, 3, 5])
    @pytest.mark.parametrize("require_all_entities", [False, True])
    def test_matches_reference_rule_on_random_topologies(self, min_residues,
                                                         require_all_entities):
        rng = random.Random(f"{min_residues}-{require_all_entities}")
        for _ in range(300):
            contacts = {
                f"bm{b}": {str(e): rng.randrange(0, 8)
                           for e in rng.sample(range(1, 7), rng.randrange(1, 5))}
                for b in range(1, rng.randrange(2, 4))
            }
            df = contacts_to_df({"8vl9": contacts})
            df_pass, df_below = filter_by_residue_contacts(
                df, min_residues, require_all_entities
            )

            expected = bridging_bms(contacts, min_residues, require_all_entities)
            if not expected:
                assert len(df_pass) == 0 and len(df_below) == 1
                continue

            row = df_pass.iloc[0]
            assert set(row["boundMoleculeIds_filtered"]) == expected
            assert row["residueCounts"] == {
                f"{entity} - {bm}": n
                for bm in expected
                for entity, n in contacts[bm].items() if n >= min_residues
            }


# ── Structural invariant: no orphan references ─────────────────────────
#
# `filter_by_residue_contacts` prunes each column group by a rule, so the failure
# mode this design invites is a column that nobody assigned to a group: it then
# silently keeps referring to proteins or bound molecules that were pruned out of
# the rest of the row.  This test fails on any such column, including ones added
# to the schema later.

ENTITY_BM_KEY = re.compile(r"^(\d+) - (bm\d+)$")
P1P2_KEY      = re.compile(r"^(\d+)-(bm\d+)$")
BM_KEY        = re.compile(r"^bm\d+$")
ENTITY_KEY    = re.compile(r"^\d+$")

# Documented as immutable provenance references (assumptions.md §17a).
IMMUTABLE_COLUMNS = frozenset({
    "boundMoleculeIds_all",
    "interacting_protein_entity_to_bm",
    "valid_shared_ligands_first_filter",
    "ligand_entity_to_id",
    "ligand_id_to_weight",
    "annotated_ligand_of_interest",
})


class TestNoOrphanReferences:
    def _rows(self):
        cases = {
            "four_body":   {"bm1": {"3": 1, "4": 19, "5": 14}},
            "two_ligands": {"bm1": {"3": 5, "4": 7}, "bm2": {"3": 6, "4": 1}},
            "mixed":       {"bm1": {"1": 2, "2": 2, "3": 1}, "bm2": {"1": 9, "4": 4}},
        }
        df_pass, _ = filter_by_residue_contacts(contacts_to_df(cases), 2)
        return [df_pass.iloc[i] for i in range(len(df_pass))]

    def test_every_reference_points_at_a_surviving_contact(self):
        for row in self._rows():
            kept_bms, kept_entities, kept_pairs = surviving_contacts(row["residueCounts"], 2)
            kept_ccds = set(row["boundMoleculeIds_filtered"].values())

            for column, value in row.items():
                if column in IMMUTABLE_COLUMNS or not isinstance(value, dict):
                    continue
                for key in value:
                    if (m := ENTITY_BM_KEY.match(key)):
                        assert key in kept_pairs, f"{column}: orphan pair {key}"
                    elif (m := P1P2_KEY.match(key)):
                        assert m.group(1) in kept_entities and m.group(2) in kept_bms, \
                            f"{column}: orphan P1/P2 key {key}"
                    elif BM_KEY.match(key):
                        assert key in kept_bms, f"{column}: orphan bound molecule {key}"
                    elif ENTITY_KEY.match(key) and column not in LIGAND_ENTITY_KEYED_COLUMNS:
                        assert key in kept_entities, f"{column}: orphan entity {key}"

                # bound molecules referenced in list values must survive too
                for listed in value.values():
                    if isinstance(listed, list):
                        assert {b for b in listed if isinstance(b, str) and BM_KEY.match(b)} \
                               <= kept_bms, f"{column}: orphan bound molecule in values"

    def test_every_dict_column_is_classified(self):
        """A dict column that is neither pruned nor documented as immutable is a
        schema addition that `filter_by_residue_contacts` has not been told about."""
        classified = (set(PAIR_KEYED_COLUMNS) | set(BM_KEYED_COLUMNS)
                      | set(ENTITY_KEYED_COLUMNS) | set(ENTITY_TO_BM_COLUMNS)
                      | set(CCD_KEYED_COLUMNS) | set(LIGAND_ENTITY_KEYED_COLUMNS)
                      | {"anchored_proteins_P1", "recruited_proteins_P2",
                         "interaction_type", "pisa_data"}
                      | IMMUTABLE_COLUMNS)
        for row in self._rows():
            for column, value in row.items():
                if not isinstance(value, dict) or column in classified:
                    continue
                offending = [k for k in value if ENTITY_BM_KEY.match(k) or P1P2_KEY.match(k)
                             or BM_KEY.match(k) or ENTITY_KEY.match(k)]
                assert not offending, (
                    f"'{column}' holds entity/bound-molecule keys {offending} but belongs "
                    f"to no pruning group in notebook_helpers"
                )


# ── Contract with the Step 6.1 rescue path ─────────────────────────────

class TestInteractionTypeRecomputation:
    """Pruning a sub-threshold protein can turn a 4-body complex back into a
    classic 3-body one.  The label must follow, or `filter_higher_order()` rescues
    entries that are no longer higher-order."""

    def test_relabels_when_a_protein_is_pruned(self):
        df = contacts_to_df({"9sv3": {"bm1": {"3": 1, "4": 19, "5": 14}}})
        assert df.iloc[0]["interaction_type"] == {"bm1": "higher_order_4body"}

        df_pass, _ = filter_by_residue_contacts(df, 2)
        assert df_pass.iloc[0]["interaction_type"] == {"bm1": "ternary_3body"}
        assert len(filter_higher_order(df_pass)) == 0

    def test_keeps_the_label_when_all_proteins_clear_the_threshold(self):
        df = contacts_to_df({"9xxx": {"bm1": {"3": 4, "4": 19, "5": 14}}})
        df_pass, _ = filter_by_residue_contacts(df, 2)
        assert df_pass.iloc[0]["interaction_type"] == {"bm1": "higher_order_4body"}
        assert len(filter_higher_order(df_pass)) == 1

    def test_below_threshold_stream_keeps_its_label_for_rescue(self):
        # 9efv: one protein at 13 residues, two at 1 -> fails min-2, must stay
        # labelled higher-order so the Step 6.1 rescue can recover it.
        df = contacts_to_df({"9efv": {"bm1": {"5": 13, "9": 1, "10": 1}}})
        _, df_below = filter_by_residue_contacts(df, 2)
        assert df_below.iloc[0]["interaction_type"] == {"bm1": "higher_order_4body"}
        assert len(filter_higher_order(df_below)) == 1


class TestDefaultThreshold:
    def test_default_reproduces_the_canonical_min2_dataset(self):
        assert MIN_RESIDUE_CONTACTS == 2
        df = contacts_to_df({
            "8vl9": {"bm1": {"3": 5, "4": 7}},
            "9efv": {"bm1": {"5": 13, "9": 1, "10": 1}},
        })
        df_pass, _ = filter_by_residue_contacts(df, MIN_RESIDUE_CONTACTS)
        assert set(df_pass["pdb_id"]) == {"8vl9"}


# ── is_higher_order_row / filter_higher_order ──────────────────────────

class TestIsHigherOrderRow:
    def test_true_for_higher_order(self):
        row = make_row("8vl9", {}, interaction_type={"bm1": "higher_order_4body"})
        assert is_higher_order_row(row) is True

    def test_false_for_ternary(self):
        row = make_row("8vl9", {}, interaction_type={"bm1": "ternary_3body"})
        assert is_higher_order_row(row) is False

    def test_false_for_empty(self):
        row = make_row("8vl9", {})
        assert is_higher_order_row(row) is False

    def test_true_with_higher_order_5body(self):
        row = make_row("8vl9", {}, interaction_type={"bm1": "higher_order_5body"})
        assert is_higher_order_row(row) is True


class TestFilterHigherOrder:
    def test_keeps_only_higher_order_rows(self):
        df = make_df([
            make_row("8vl9", {}, interaction_type={"bm1": "higher_order_4body"}),
            make_row("9efv", {}, interaction_type={"bm1": "ternary_3body"}),
        ])
        result = filter_higher_order(df)
        assert len(result) == 1
        assert result.iloc[0]["pdb_id"] == "8vl9"


# ── row_has_strong_single_residue_interaction ──────────────────────────

class TestRowHasStrongSingleResidueInteraction:
    def test_true_with_pi_interaction(self):
        profile = {
            "bm1": {"by_entity": {"5": {"aromatic": 1}}}
        }
        row = make_row("8vl9", {}, bm_profile=profile)
        assert row_has_strong_single_residue_interaction(row) is True

    def test_true_with_multiple_hbonds(self):
        profile = {
            "bm1": {"by_entity": {"5": {"hbond": 2}}}
        }
        row = make_row("8vl9", {}, bm_profile=profile)
        assert row_has_strong_single_residue_interaction(row) is True

    def test_false_with_weak_hbonds(self):
        profile = {
            "bm1": {"by_entity": {"5": {"weak_hbond": 1}}}
        }
        row = make_row("8vl9", {}, bm_profile=profile)
        assert row_has_strong_single_residue_interaction(row) is False

    def test_false_when_no_interactions(self):
        profile = {
            "bm1": {"by_entity": {"5": {"hydrophobic": 3}}}
        }
        row = make_row("8vl9", {}, bm_profile=profile)
        assert row_has_strong_single_residue_interaction(row) is False

    def test_false_with_empty_profile(self):
        row = make_row("8vl9", {}, bm_profile={})
        assert row_has_strong_single_residue_interaction(row) is False


# ── covalent_bm_ids ────────────────────────────────────────────────────

class TestCovalentBmIds:
    def test_returns_covalent_bm_ids(self):
        profile = {
            "bm1": {"by_entity": {"5": {"covalent": 1}}},
            "bm2": {"by_entity": {"6": {"hydrophobic": 2}}},
        }
        assert covalent_bm_ids(profile) == ["bm1"]

    def test_returns_empty_for_no_covalent(self):
        profile = {
            "bm1": {"by_entity": {"5": {"hbond": 2}}}
        }
        assert covalent_bm_ids(profile) == []

    def test_returns_empty_for_none(self):
        assert covalent_bm_ids(None) == []

    def test_returns_empty_for_empty_dict(self):
        assert covalent_bm_ids({}) == []

    def test_multiple_covalent_bms(self):
        profile = {
            "bm1": {"by_entity": {"5": {"covalent": 1}}},
            "bm2": {"by_entity": {"6": {"covalent": 2, "hbond": 1}}},
        }
        result = covalent_bm_ids(profile)
        assert sorted(result) == ["bm1", "bm2"]


# ── row_has_covalent_bond ──────────────────────────────────────────────

class TestRowHasCovalentBond:
    def test_true_with_covalent_bond(self):
        row = pd.Series({
            "bm_interaction_profile": {
                "bm1": {"by_entity": {"5": {"covalent": 1}}}
            }
        })
        assert row_has_covalent_bond(row) is True

    def test_false_without_covalent_bond(self):
        row = pd.Series({
            "bm_interaction_profile": {
                "bm1": {"by_entity": {"5": {"hbond": 2}}}
            }
        })
        assert row_has_covalent_bond(row) is False

    def test_false_with_empty_profile(self):
        row = pd.Series({"bm_interaction_profile": {}})
        assert row_has_covalent_bond(row) is False

    def test_false_with_none_profile(self):
        row = pd.Series({"bm_interaction_profile": None})
        assert row_has_covalent_bond(row) is False
