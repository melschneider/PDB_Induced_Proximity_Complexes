"""Shared fixtures for ProxiPDB tests."""
import pytest
import pandas as pd


@pytest.fixture
def sample_row() -> pd.Series:
    """A minimal valid row with the columns used by notebook helpers."""
    return pd.Series({
        "pdb_id": "8vl9",
        "frequency_in_pdb": {"ccd_1": 100, "ccd_2": 600},
        "valid_ligand_id_to_weight": {"ccd_1": 350.0, "ccd_2": 900.0},
        "primary_uniprot_accessions_valid_int_only_list": [
            "P12345", "Q67890"
        ],
        "bridging_topology": {"bm1": "ternary_3body"},
        "bm_interaction_profile": {},
    })


@pytest.fixture
def sample_pisa_row() -> pd.Series:
    """Row with PISA-style columns for role-resolver tests."""
    return pd.Series({
        "anchored_proteins_P1": {
            "1": {"protein_entity": "5"},
            "2": {"protein_entity": "6"},
        },
        "recruited_proteins_P2": {
            "3": {"protein_entity": "7"},
        },
        "ubi_uniprots": {},
        "other_uniprots": {},
    })


@pytest.fixture
def sample_conservation_row() -> pd.Series:
    """Row with conservation-related columns."""
    return pd.Series({
        "valid_entity_sequences_construct": {"5": "sp|P12345", "6": "sp|Q67890"},
        "residues_involvement_entityseq": {"5 - bm1": ["10", "20", "30"]},
        "pp_residues_by_entity": {},
    })


@pytest.fixture
def weight_range_mglue() -> tuple[float, float]:
    return (200, 700)


@pytest.fixture
def weight_range_protac() -> tuple[float, float]:
    return (700, 1700)


@pytest.fixture
def weight_range_mhook() -> tuple[float, float]:
    return (200, 1700)


@pytest.fixture
def small_uniprot_set() -> set:
    return {"P12345"}


@pytest.fixture
def empty_dict() -> dict:
    return {}


@pytest.fixture
def sample_bm_profile_covalent() -> dict:
    """bm_interaction_profile with a covalent bond flagged."""
    return {
        "bm1": {
            "by_entity": {
                "5": {"covalent": 1, "hbond": 0},
                "6": {"hydrophobic": 3},
            }
        }
    }


@pytest.fixture
def sample_bm_profile_noncovalent() -> dict:
    """bm_interaction_profile with no covalent bond."""
    return {
        "bm1": {
            "by_entity": {
                "5": {"hbond": 2, "hydrophobic": 1},
            }
        }
    }
