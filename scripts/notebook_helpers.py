"""Pure-logic helpers extracted from notebook cells.

These functions contain the filtering and validation logic of the
ProxiPDB pipeline but are defined inside notebook cells and therefore
not importable.  They have been extracted here with identical behaviour
so that (a) notebooks continue to work unchanged and (b) the logic is
testable via plain pytest.

The notebook cells that originally defined these functions still run;
Python resolves names at runtime, so the originals shadow these imports
only if explicitly imported.  The notebook code is unchanged — this
module is additive.
"""
from __future__ import annotations

from collections import Counter, defaultdict

import pandas as pd

try:                                    # the mechanism columns of a restricted row
    from scripts.moa_classifier import restrict_moa as _moa_restrict
except ImportError:                     # pragma: no cover  (run with scripts/ on sys.path)
    from moa_classifier import restrict_moa as _moa_restrict
try:                                    # one covalent rule for Step 5.5 and Step 6.1
    from scripts.bm_subsets import is_covalent_itype as _is_covalent_itype
except ImportError:                     # pragma: no cover
    from bm_subsets import is_covalent_itype as _is_covalent_itype

# --- Filter thresholds (mirroring pipeline Step 6.1) ---
MIN_RESIDUE_CONTACTS = 2
lig_freq_threshold_60 = 60

# Standalone copies of the pipeline's Step 6.1 values, for notebooks that subset
# without re-running the pipeline. They MUST be changed together with Step 6.1: a
# helper module that applied one boundary while the pipeline applied another would
# produce two differently-scoped `df_small_glues` frames with the same name, and nothing
# would report the difference.
#
# Small / large boundary: 600 Da. It is also the default size label of the
# mechanism-of-action call (Step 5.5b `MOA_SIZE_EXCLUSION_DA`, which sets
# `size_excluded_bivalency`), so a compound labelled too small to be bivalent is
# never in the large set. The smallest known bivalent PROTAC is roughly 650 Da.
#
# Glue floor: 150 Da, the lower bound of Step 1's `compound_weight:[150 TO 1700]`
# retrieval and Step 2's `ligand_weight > 150`. A higher floor would drop
# validated entries at subsetting with no record; auxin (175 Da), one of the two
# canonical natural molecular glues, would be excluded by it alone.
#
# The 600-1700 Da compounds are sorted by `moa_call` (Step 5.5b): `glue_like`
# -> large glues; `bivalent_like` / `ambiguous` -> PROTAC / bivalent
# (weight alone cannot show that a compound is bivalent).
small_glue_range = (150, 600)
large_compound_range = (600, 1700)
mhook_range = (150, 1700)    # the full small + large range, so it must
                             # move with the two ranges above or stop being the
                             # union it is documented as

# Interaction types that mark a strong / specific single-residue contact.
PI_ITYPES = frozenset({"aromatic", "FT", "ET", "OT", "CARBONPI", "DONORPI", "AMIDERING"})
HBOND_ITYPES = frozenset({"hbond", "weak_hbond"})
MIN_STRONG_HBONDS = 2


# --- Residue contact filtering ---
#
# `filter_by_residue_contacts` rebuilds a dataset at any minimum residue-contact
# threshold. Unlike a plain row mask it also rewrites the CONTENTS of the
# bound-molecule- and entity-keyed dict columns, so that every protein still
# represented in a returned row contacts the bridging ligand with at least
# `min_residues` residues.
#
# min_residues=2 reproduces the classic `df_final_minres`; min_residues=3 gives
# the equivalent 3-residue dataset, and so on. No API calls are made: `residueCounts`
# from Step 4 already holds the per-(entity, boundMoleculeId) residue count, and the
# Step 4 pass ran at min_residues=1, which is a superset of every higher threshold.
#
# To adapt the function to a customised schema, edit the column groups below —
# each group is rewritten by one rule, and columns that are absent are skipped.

# {"<entity_id> - <bmID>": ...} — dropped when the pair falls below threshold
PAIR_KEYED_COLUMNS = (
    "residues_involvement_entityseq",
    "residueCounts",
    "avg_binding_conservation_per_entity",
    "max_binding_conservation_per_entity",
    "highly_conserved_binding_residues_per_entity",
    "detailed_conservation_data_entityseq",
)

# {"<bmID>": ...} — dropped when the bound molecule no longer bridges 2+ proteins
BM_KEYED_COLUMNS = (
    "boundMoleculeIds_filtered",
    "bm_interaction_profile",
)

# {"<entity_id>": ...} — dropped when the protein entity falls below threshold
ENTITY_KEYED_COLUMNS = (
    "valid_entity_sequences_construct",
    "protein_entity_to_struct_chains_valid_int_only",
    "protein_entity_to_author_chains_valid_int_only",
    "protein_entity_to_uniprot_valid_int_only",
    "protein_entity_to_uniprot_primary_valid_int_only",
    "protein_entity_to_weight_valid_int_only",
    "ubi_uniprots",
    "other_uniprots",
    "avg_pp_conservation_per_entity",
    "max_pp_conservation_per_entity",
    "highly_conserved_pp_residues_per_entity",
    "detailed_pp_conservation_data_entityseq",
)

# {"<entity_id>": [bmID, ...]} — key and value list are both filtered
ENTITY_TO_BM_COLUMNS = (
    "valid_interacting_protein_entity_to_bm",
    "entities_with_conservation",
)

# {"<ccd_code>": ...} — dropped when no surviving bound molecule carries that CCD
CCD_KEYED_COLUMNS = (
    "frequency_in_pdb",
    "valid_ligand_id_to_weight",
)

# {"<ligand_entity_id>": ccd_code} — dropped when the CCD no longer survives
LIGAND_ENTITY_KEYED_COLUMNS = (
    "valid_shared_ligands",
    "valid_ligand_entity_to_id",
)

# Columns deliberately left untouched: `boundMoleculeIds_all`,
# `interacting_protein_entity_to_bm`, `valid_shared_ligands_first_filter`,
# `ligand_entity_to_id`, `ligand_id_to_weight`, `annotated_ligand_of_interest`
# and every `*_all` column are immutable provenance references.


def surviving_contacts(residue_counts, min_residues, require_all_entities=False):
    """Resolve which bound molecules, protein entities and (entity, bm) pairs of one
    row survive a given residue-contact threshold.

    A bound molecule is kept when at least two protein entities each contact it with
    >= min_residues residues. Entities contacting it with fewer residues are dropped
    from the row's contents but do not disqualify the bound molecule, unless
    require_all_entities=True, which instead discards any bound molecule that has a
    sub-threshold contact.

    Returns (kept_bm_ids, kept_entity_ids, kept_pair_keys).
    """
    counts_per_bm = defaultdict(dict)
    for key, count in (residue_counts or {}).items():
        entity_id, bm_id = key.split(" - ")
        counts_per_bm[bm_id][entity_id] = count

    kept_bm_ids, kept_pair_keys = set(), set()
    for bm_id, counts_per_entity in counts_per_bm.items():
        qualifying = {e for e, c in counts_per_entity.items() if c >= min_residues}
        if len(qualifying) < 2:
            continue
        if require_all_entities and len(qualifying) < len(counts_per_entity):
            continue
        kept_bm_ids.add(bm_id)
        kept_pair_keys.update(f"{entity_id} - {bm_id}" for entity_id in qualifying)

    kept_entity_ids = {key.split(" - ")[0] for key in kept_pair_keys}
    return kept_bm_ids, kept_entity_ids, kept_pair_keys


def _prune_row(row, min_residues, require_all_entities, only_bms=None):
    """Rewrite one row's dict columns to the surviving contacts. Returns None if the
    row retains no bridging bound molecule at this threshold.

    ``only_bms`` (an iterable of boundMoleculeIds) additionally restricts the row to
    those bound molecules: every bound-molecule-, entity- and CCD-keyed column is
    rewritten to them alone, entities that contact only other bound molecules drop out,
    and the mechanism-of-action fields (``moa_*``) are derived again from the kept
    molecules' own per-molecule results, so the row's call is the call of its molecule.
    Step 6.1 uses this to put an entry into every subset one of its bound molecules
    belongs to, holding only that molecule.
    """
    kept_bms, kept_entities, kept_pairs = surviving_contacts(
        row.get("residueCounts"), min_residues, require_all_entities
    )
    if only_bms is not None:
        _only = {str(b) for b in only_bms}
        kept_bms = {b for b in kept_bms if str(b) in _only}
        kept_pairs = {k for k in kept_pairs if k.split(" - ")[1] in kept_bms}
        kept_entities = {k.split(" - ")[0] for k in kept_pairs}
    if not kept_bms:
        return None

    row = row.copy()
    kept_ccds = {ccd for bm, ccd in (row.get("boundMoleculeIds_filtered") or {}).items()
                 if bm in kept_bms}

    def prune(column, keep):
        if column in row and isinstance(row[column], dict):
            row[column] = {k: v for k, v in row[column].items() if keep(k)}

    for column in PAIR_KEYED_COLUMNS:
        prune(column, lambda k: k in kept_pairs)
    for column in BM_KEYED_COLUMNS:
        prune(column, lambda k: k in kept_bms)
    for column in ENTITY_KEYED_COLUMNS:
        prune(column, lambda k: k in kept_entities)
    for column in CCD_KEYED_COLUMNS:
        prune(column, lambda k: k in kept_ccds)
    for column in LIGAND_ENTITY_KEYED_COLUMNS:
        if column in row and isinstance(row[column], dict):
            row[column] = {k: v for k, v in row[column].items() if v in kept_ccds}

    # {entity: [bmID, ...]} — filter the keys and the listed bound molecules
    for column in ENTITY_TO_BM_COLUMNS:
        if column in row and isinstance(row[column], dict):
            row[column] = {
                entity: [bm for bm in bms if bm in kept_bms]
                for entity, bms in row[column].items() if entity in kept_entities
            }

    # P1 / P2 dicts are keyed "<entity_id>-<bmID>"; filter on the stored fields so
    # the key format never has to be parsed. P1 is the highest-count entity, so it
    # always survives whenever its bound molecule does.
    for column in ("anchored_proteins_P1", "recruited_proteins_P2"):
        if column in row and isinstance(row[column], dict):
            row[column] = {
                k: v for k, v in row[column].items()
                if v.get("boundMoleculeId") in kept_bms
                and v.get("protein_entity") in kept_entities
            }

    # A row restricted to chosen bound molecules carries the mechanism call of THOSE molecules:
    # `moa_per_bm` is cut to them and the entry-level fields (call, basis, moa_bm_id,
    # moa_ccd_code, evidence, size flag, disagreement) are derived again from what is left.
    if only_bms is not None and isinstance(row.get("moa_per_bm"), (list, tuple)):
        row.update(_moa_restrict(row.get("moa_per_bm"), kept_bms))

    # Topology labels must be recomputed: dropping a sub-threshold protein can turn a
    # higher-order complex back into a classic 3-body one.
    if "bridging_topology" in row:
        n_entities = Counter(key.split(" - ")[1] for key in kept_pairs)
        row["bridging_topology"] = {
            bm: ("ternary_3body" if n == 2 else f"higher_order_{n + 1}body")
            for bm, n in n_entities.items()
        }

    # Interaction-type counts and residue detail inside each bound molecule profile
    if isinstance(row.get("bm_interaction_profile"), dict):
        row["bm_interaction_profile"] = {
            bm: {
                k: ({e: v for e, v in sub.items() if e in kept_entities}
                    if k in ("by_entity", "by_entity_residues") and isinstance(sub, dict) else sub)
                for k, sub in (profile or {}).items()
            }
            for bm, profile in row["bm_interaction_profile"].items()
        }

    # Protein–protein interface residues recorded by Step 5.7
    if isinstance(row.get("pisa_data"), dict) and "ip_residues_by_entity_entityseq" in row["pisa_data"]:
        row["pisa_data"] = dict(row["pisa_data"])
        row["pisa_data"]["ip_residues_by_entity_entityseq"] = {
            e: v for e, v in row["pisa_data"]["ip_residues_by_entity_entityseq"].items()
            if e in kept_entities
        }

    # Entity lists and the flat UniProt list derived from them
    if "interacting_protein_entities_all" in row:
        row["interacting_protein_entities_all"] = [
            e for e in row["interacting_protein_entities_all"] if e in kept_entities
        ]
    if "interacting_protein_entities" in row and isinstance(row["interacting_protein_entities"], list):
        row["interacting_protein_entities"] = [
            pair for pair in row["interacting_protein_entities"]
            if all(e in kept_entities for e in list(pair.keys()) + list(pair.values()))
        ]
    if "primary_uniprot_accessions_valid_int_only_list" in row:
        row["primary_uniprot_accessions_valid_int_only_list"] = list(
            dict.fromkeys((row.get("protein_entity_to_uniprot_primary_valid_int_only") or {}).values())
        )
    if "uniprot_names_valid_int_only" in row and isinstance(row["uniprot_names_valid_int_only"], dict):
        kept_accessions = set(row.get("primary_uniprot_accessions_valid_int_only_list") or [])
        row["uniprot_names_valid_int_only"] = {
            k: v for k, v in row["uniprot_names_valid_int_only"].items() if k in kept_accessions
        }

    return row


def filter_by_residue_contacts(df, min_residues, require_all_entities=False):
    """Split df at a minimum residue-contact threshold.

    Returns (df_pass, df_below):
      df_pass  — rows keeping a bridging ligand at this threshold, with all
                 bound-molecule- and entity-keyed columns rewritten to the
                 surviving contacts only.
      df_below — the remaining rows, returned UNCHANGED so that the Step 6.1
                 rescue paths can still read their original annotations.
    """
    pruned = {idx: _prune_row(row, min_residues, require_all_entities)
              for idx, row in df.to_dict("index").items()}
    passing = [idx for idx, row in pruned.items() if row is not None]

    df_pass = pd.DataFrame(
        [pruned[idx] for idx in passing], index=passing, columns=df.columns
    ).astype(df.dtypes.to_dict(), errors="ignore")
    df_below = df.drop(index=passing)
    return df_pass, df_below


def filter_by_ligand_frequency(df: pd.DataFrame, threshold: float) -> pd.DataFrame:
    """Keep rows where at least one ligand has PDB frequency <= threshold."""
    return df[df["frequency_in_pdb"].apply(
        lambda freq_dict: any(
            (freq is not None and freq <= threshold) for freq in freq_dict.values()
        )
    )]


def row_has_ligand_in_weight_range(row: pd.Series, lower_bound: float, upper_bound: float) -> bool:
    """True if the row contains any ligand with weight in [lower, upper]."""
    for ligand_id, freq in row["frequency_in_pdb"].items():
        weight = row["valid_ligand_id_to_weight"].get(ligand_id)
        if weight is not None and lower_bound <= weight <= upper_bound:
            return True
    return False


def filter_by_weight(df: pd.DataFrame, weight_range: tuple[float, float]) -> pd.DataFrame:
    """Keep rows with any ligand in the given molecular-weight range."""
    return df[df.apply(
        lambda row: row_has_ligand_in_weight_range(row, *weight_range), axis=1
    )]


def filter_by_uniprot_set(df: pd.DataFrame, uniprot_set: set) -> pd.DataFrame:
    """Keep rows where at least one UniProt is in uniprot_set."""
    return df[df["primary_uniprot_accessions_valid_int_only_list"].apply(
        lambda uniprots: bool(set(uniprots) & uniprot_set)
    )]


def is_higher_order_row(row: pd.Series) -> bool:
    """True if any bridging molecule is a higher-order (4-body+) interaction."""
    itypes = row.get("bridging_topology", {}) or {}
    return any(str(t).startswith("higher_order_") for t in itypes.values())


def filter_higher_order(df: pd.DataFrame) -> pd.DataFrame:
    """Subset of rows containing at least one higher-order bridging molecule."""
    return df[df.apply(is_higher_order_row, axis=1)]


def row_has_strong_single_residue_interaction(row: pd.Series) -> bool:
    """True if any contacted entity engages the ligand through a pi-type
    interaction or at least MIN_STRONG_HBONDS hydrogen bonds."""
    profile = row.get("bm_interaction_profile") or {}
    for bm_data in profile.values():
        for ent_counts in (bm_data.get("by_entity") or {}).values():
            if any(ent_counts.get(t, 0) > 0 for t in PI_ITYPES):
                return True
            if sum(ent_counts.get(t, 0) for t in HBOND_ITYPES) >= MIN_STRONG_HBONDS:
                return True
    return False


def covalent_bm_ids(profile: dict) -> list:
    """Return the bm_ids in one bm_interaction_profile whose ligand forms a
    covalent bond to a contacted protein entity (the rule is
    bm_subsets.is_covalent_itype; the types are bm_subsets.COVALENT_ITYPES)."""
    hits = []
    for bm_id, bm_data in (profile or {}).items():
        for ent_counts in (bm_data.get("by_entity") or {}).values():
            if any(_is_covalent_itype(t) and (n or 0) > 0
                   for t, n in (ent_counts or {}).items()):
                hits.append(bm_id)
                break
    return hits


def row_has_covalent_bond(row: pd.Series) -> bool:
    """True if any bound molecule in the row makes a covalent protein-ligand bond."""
    return bool(covalent_bm_ids(row.get("bm_interaction_profile") or {}))
