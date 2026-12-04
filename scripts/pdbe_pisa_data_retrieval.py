"""
pdbe_pisa_data_retrieval.py

Retrieve and assess PDBe PISA interface data for induced-proximity ternary
complexes (molecular glues, PROTACs, molecular hooks).

═══════════════════════════════════════════════════════════════════════════
WHY THIS MODULE EXISTS  /  WHAT CHANGED
═══════════════════════════════════════════════════════════════════════════
PDBe migrated PISA to "PISA-lite" in 2023.  Both of these URLs now return the
SAME data (verified byte-for-byte against the live API, May 2026):

    https://www.ebi.ac.uk/pdbe/api/pisa/interfaces/{pdb}/{assembly}      (legacy path)
    https://www.ebi.ac.uk/pdbe/api/v2/pisa/interfaces/{pdb}/{assembly}   (v2 path)

There is therefore NO reason to call both — doing so doubles API load for zero
extra information.  This module calls ONE endpoint (the explicitly versioned
v2 path) exactly once per structure.

The pre-2023 PISA API exposed per-residue ASA/BSA values inside a "molecules"
array.  THAT STRUCTURE NO LONGER EXISTS.  Per-residue burial therefore cannot
be obtained from PISA anymore.  Fortunately we don't need it: PISA-lite reports
the protein-protein interface directly, which is a cleaner and more direct
measure of induced proximity than per-residue burial ever was.

═══════════════════════════════════════════════════════════════════════════
WHAT WE EXTRACT AND WHY IT MATTERS FOR INDUCED PROXIMITY
═══════════════════════════════════════════════════════════════════════════
The central question for a ternary complex is: do the UPS protein (P1) and the
target protein (P2) make DIRECT contact?

    Molecular glue  →  YES   (P1 and P2 touch; PISA reports a P1-P2 interface)
    PROTAC          →  NO    (held apart by the linker; no P1-P2 interface)
    Molecular hook  →  YES   (direct-contact geometry + a covalent bond)

For each structure we therefore:
  1. Fetch all PISA interfaces in the assembly (one request).
  2. Classify each interface by the ROLES of the two chains it connects,
     using the entity→chain map and (optionally) entity→role labels:
         induced_proximity   P1 (UPS) on one side, P2 (target) on the other
         homomeric           same entity on both sides (crystallographic dimer)
         other               involves an unmapped / cofactor chain
  3. Summarise the induced-proximity interface(s) into a compact set of
     per-structure columns that map straight onto the biology.

═══════════════════════════════════════════════════════════════════════════
VERIFIED v2 /interfaces/ RESPONSE SCHEMA  (8vl9/1, May 2026)
═══════════════════════════════════════════════════════════════════════════
{
  "<pdb>": {
    "assembly_id": "1", "pisa_version": "2.0",
    "assembly": {
      "buried_surface_area": 5996.34, "dissociation_energy": 4.02,
      "accessible_surface_area": 27007.22, "interface_count": 3, ...,
      "interfaces": [
        { "interface_id": "1",
          "interface_area": 1109.78,          # Å²
          "solvation_energy": -17.57,         # kcal/mol
          "stabilization_energy": -24.16,     # kcal/mol (more negative = more stable)
          "p_value": 0.122,                   # interface significance (CSS replacement)
          "number_interface_residues": 96,
          "number_hydrogen_bonds": 14, "number_salt_bridges": 1,
          "number_covalent_bonds": 0, "number_disulfide_bonds": 0,
          "number_other_bonds": 147,          # van der Waals contacts
          "hydrogen_bonds": { "atom_site_1_orig_label_asym_ids": ["B",...],
                              "atom_site_2_orig_label_asym_ids": ["C",...],
                              "atom_site_1_unp_accs": ["Q15370",...], ... },
          "salt_bridges": {...}, "covalent_bonds": {...},
          "disulfide_bonds": {...}, "other_bonds": {...} }
      ]
    }
  }
}

The two chains of an interface are read from atom_site_1/2_orig_label_asym_ids
inside the most-populated bond sub-dict (other_bonds is preferred — van der
Waals contacts are always the most numerous at a real interface).

Each interface also carries a `molecules` array (one entry per chain) listing,
per residue, the `residue_label_seq_ids` and per-residue `buried_surface_areas`.
The protein–protein interface residues (those with BSA > 0) are extracted from
here per entity and stored in `pisa_data["ip_residues_by_entity_entityseq"]`, so the
conservation step (5.8) can score the P-P interface using the same per-(pdb,
entity) conservation map it already fetches for the protein–ligand site — with
no additional API calls.  (NOTE: only residue *positions* are kept; full
per-residue ASA/BSA tables are intentionally not surfaced as columns.)
"""

from __future__ import annotations

import json
import logging
import math
import time
from collections.abc import Callable, Sequence
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import Any

import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# The single endpoint we use.  (The legacy /api/pisa/interfaces/ path returns
# identical data; we deliberately do not call it.)
# ---------------------------------------------------------------------------
PISA_INTERFACES_URL = "https://www.ebi.ac.uk/pdbe/api/v2/pisa/interfaces/{}/{}"

# Role labels for the two bridged proteins.  We use neutral anchor/recruited
# terms because they map 1:1 onto df_final_all's anchored_proteins_P1 /
# recruited_proteins_P2 columns and stay correct even for non-UPS glues.
# For a canonical UPS-recruiting glue: anchor ≈ E3/UPS (P1), recruited ≈ target (P2).
ROLE_ANCHOR    = "anchor"      # P1: anchored protein (more ligand contacts)
ROLE_RECRUITED = "recruited"   # P2: recruited protein (fewer ligand contacts)

# Fetch-status values written to the `pisa_fetch_status` column.
STATUS_OK           = "ok"            # interface(s) found and classified
STATUS_NO_INTERFACE = "no_interface"  # fetched fine, but no P1-P2 interface
STATUS_NOT_FOUND    = "not_found"     # 404 — PISA has no data for this assembly
STATUS_ERROR        = "error"         # network / parse error
STATUS_TOO_LARGE    = "too_large"     # response exceeded max_response_mb
STATUS_PENDING      = "pending"       # not yet processed

# The entity->chain map this module needs holds LABEL (struct_asym) chain ids,
# because that is what PISA reports.  v1.2 renamed the column, so both
# generations are accepted and the v1.2 name wins; resolve_entity_chains_col()
# raises a named error when neither is present, rather than letting
# parse_entity_to_chains() return {} and silently classify every interface as
# `other` (which looks exactly like "this assembly has no P1-P2 interface").
ENTITY_CHAINS_COLUMNS = (
    "protein_entity_to_struct_chains_valid_int_only",   # v1.2
    "protein_entity_to_chains_valid_int_only",          # v1.1
)

# Interface classification categories.
IFACE_INDUCED   = "induced_proximity"
IFACE_HOMOMERIC = "homomeric"
IFACE_OTHER     = "other"


# ═══════════════════════════════════════════════════════════════════════════
# HTTP session
# ═══════════════════════════════════════════════════════════════════════════

def make_session(
    total_retries: int = 5,
    backoff_factor: float = 0.5,
) -> requests.Session:
    """Build a requests.Session that survives PDBe high-load periods.

    The Retry policy:
      * retries on 429 (rate limited) and 5xx (server busy/unavailable),
      * honours the server's `Retry-After` header automatically (urllib3),
      * uses exponential backoff: wait = backoff_factor * (2 ** (attempt-1)),
        i.e. 0.5s, 1s, 2s, 4s, 8s for backoff_factor=0.5.

    This means we behave politely without any custom throttling logic.
    """
    retries = Retry(
        total=total_retries,
        backoff_factor=backoff_factor,
        status_forcelist=(429, 500, 502, 503, 504),
        allowed_methods=frozenset(["GET"]),
        respect_retry_after_header=True,
    )
    sess = requests.Session()
    sess.mount("https://", HTTPAdapter(max_retries=retries))
    sess.headers.update({"User-Agent": "induced-proximity-pisa/3.0"})
    return sess


# ═══════════════════════════════════════════════════════════════════════════
# Small parsing helpers
# ═══════════════════════════════════════════════════════════════════════════

def _norm_chain(chain_id: Any) -> str:
    """Normalise a chain id for matching PISA chains to the entity→chain map.

    PISA's `atom_site_*_chains` field tags symmetry mates with a suffix
    ('B-2'); we read the suffix-free `*_orig_label_asym_ids` instead, but strip
    a trailing '-N' defensively in case a suffixed value is ever passed in.

    Case is PRESERVED: mmCIF label_asym_ids (== PDBe struct_asym_ids) are
    case-sensitive and can be multi-character ('A', 'BA', ...).  Both the PISA
    `orig_label_asym_ids` and the `protein_entity_to_struct_chains_valid_int_only`
    values come from the same label_asym_id namespace, so they match exactly
    with no case folding.
    """
    if not chain_id:
        return ""
    return str(chain_id).split("-")[0].strip()


def resolve_entity_chains_col(
    df: pd.DataFrame,
    entity_chains_col: str | None = None,
) -> str:
    """Return the name of the entity->chains column to read from `df`.

    An explicit name is honoured and must exist.  Otherwise the generations in
    `ENTITY_CHAINS_COLUMNS` are tried in order (v1.2 first).  A missing column
    raises a named `KeyError` here instead of degrading into an empty chain map
    several frames later.
    """
    if entity_chains_col is not None:
        if entity_chains_col in df.columns:
            return entity_chains_col
        raise KeyError(
            f"entity_chains_col={entity_chains_col!r} is not a column of this "
            f"frame; the names this module knows are {ENTITY_CHAINS_COLUMNS}"
        )
    for name in ENTITY_CHAINS_COLUMNS:
        if name in df.columns:
            return name
    raise KeyError(
        "no entity->chains column found: expected one of "
        f"{ENTITY_CHAINS_COLUMNS}. PISA needs the label (struct_asym) chain "
        "map, not the author one — pass entity_chains_col explicitly."
    )


def parse_entity_to_chains(cell: Any) -> dict[str, list[str]]:
    """Coerce an entity→chains cell into {entity_str: [chain, ...]}.

    Accepts values that are either a single chain id (str) or a collection of
    chain ids (list/tuple/set), matching `protein_entity_to_struct_chains_valid_int_only`
    which may hold one struct_asym_id or several per entity.  Returns {} for
    anything that isn't a usable dict.
    """
    if not isinstance(cell, dict):
        return {}
    out: dict[str, list[str]] = {}
    for ent, chains in cell.items():
        if chains is None:
            continue
        if isinstance(chains, str):
            chains = [chains]
        elif not isinstance(chains, (list, tuple, set)):
            chains = [chains]
        normed = [_norm_chain(c) for c in chains if c]
        if normed:
            out[str(ent)] = normed
    return out


# ═══════════════════════════════════════════════════════════════════════════
# Role resolvers — map protein entities to anchor (P1) / recruited (P2)
# ═══════════════════════════════════════════════════════════════════════════
# Pass one of these as `entity_role_resolver` to fetch_pisa_interfaces() to get
# precise interface classification.  Both read columns documented in the
# df_final_all reference and return {entity_id_str: ROLE_ANCHOR | ROLE_RECRUITED}.

def roles_from_p1_p2(row: pd.Series) -> dict[str, str]:
    """RECOMMENDED resolver, from `anchored_proteins_P1` / `recruited_proteins_P2`.

    These columns already encode the project's bridged-protein identification
    (anchor = more ligand contacts, recruited = fewer), so only genuinely
    bridged entities receive a role.  Any other chain in the assembly stays
    unlabelled and its interfaces are classified `other` — which is exactly the
    "consider only relevant validated interfaces" behaviour we want.

    Handles higher-order complexes: every recruited entity (P2, P2', …) is
    labelled ROLE_RECRUITED, so an anchor↔any-recruited interface counts as
    induced proximity.
    """
    roles: dict[str, str] = {}
    for v in (row.get("anchored_proteins_P1") or {}).values():
        ent = v.get("protein_entity") if isinstance(v, dict) else None
        if ent is not None:
            roles[str(ent)] = ROLE_ANCHOR
    for v in (row.get("recruited_proteins_P2") or {}).values():
        ent = v.get("protein_entity") if isinstance(v, dict) else None
        if ent is not None:
            roles[str(ent)] = ROLE_RECRUITED
    return roles


def roles_from_ubi_split(row: pd.Series) -> dict[str, str]:
    """ALTERNATIVE resolver, from `ubi_uniprots` / `other_uniprots`.

    Assigns UPS proteins (E3/E2) to the anchor side and everything else to the
    recruited side — matching the 'ubiquitin_system' vs 'target' convention used
    elsewhere in the analysis.

    Caveat: this misclassifies glues in which BOTH bridged proteins are UPS (or
    both non-UPS), because the two sides would then carry the same role.  Prefer
    `roles_from_p1_p2` for full generality; use this only if you specifically
    want the UPS-vs-target framing.
    """
    roles: dict[str, str] = {}
    for ent in (row.get("ubi_uniprots") or {}):
        roles[str(ent)] = ROLE_ANCHOR
    for ent in (row.get("other_uniprots") or {}):
        roles[str(ent)] = ROLE_RECRUITED
    return roles




def roles_from_ubi_with_p1p2_fallback(row: pd.Series) -> dict[str, str]:
    """Assign anchor/recruited roles using UPS membership as the primary source.

    Uses ubi_uniprots / other_uniprots (biologically curated annotation of which
    entities belong to the ubiquitination system) when both are populated, and falls
    back to anchored_proteins_P1 / recruited_proteins_P2 (residue-count heuristic)
    for entries that have no UPS annotation.

    Why this is preferred over roles_from_p1_p2 alone:
      - The residue-count heuristic agrees with UPS membership in roughly 60 % of
        entries; for the remainder it mis-labels which protein is the E3/adaptor.
      - ubi_uniprots is derived from a curated ubiquitination-pathway gene set and
        is correct wherever the entry involves a UPS protein.
      - Multi-subunit E3s (e.g. CRBN + DDB1): both subunits appear in ubi_uniprots,
        so adaptor-internal interfaces are excluded and only UPS↔target interfaces
        count as induced proximity.
      - 4-body complexes: every entity in other_uniprots (potentially multiple
        recruited proteins) is labelled ROLE_RECRUITED, so each UPS↔target pair
        contributes an induced-proximity interface.

    Fallback (no UPS annotation): uses P1/P2 residue-count assignment, which is
    the best available signal when neither protein is catalogued in the UPS set
    (e.g. non-degrader induced-proximity tools).
    """
    roles: dict[str, str] = {}
    ubi = row.get("ubi_uniprots") or {}
    oth = row.get("other_uniprots") or {}

    if ubi and oth:
        for ent in ubi:
            roles[str(ent)] = ROLE_ANCHOR
        for ent in oth:
            roles[str(ent)] = ROLE_RECRUITED
    else:
        for val in (row.get("anchored_proteins_P1") or {}).values():
            if isinstance(val, dict):
                roles[str(val.get("protein_entity", ""))] = ROLE_ANCHOR
        for val in (row.get("recruited_proteins_P2") or {}).values():
            if isinstance(val, dict):
                roles[str(val.get("protein_entity", ""))] = ROLE_RECRUITED
    return roles

def _build_chain_maps(
    entity_to_chains: dict[str, list[str]],
    entity_to_role: dict[str, str] | None,
) -> tuple[dict[str, str], dict[str, str]]:
    """Return (chain→entity, chain→role) lookup dicts.

    chain→role is empty when no role information is supplied; in that case the
    classifier falls back to entity identity (see _classify_interface).
    """
    chain_to_entity: dict[str, str] = {}
    chain_to_role: dict[str, str] = {}
    for ent, chains in entity_to_chains.items():
        for c in chains:
            chain_to_entity[c] = ent
            if entity_to_role and ent in entity_to_role:
                chain_to_role[c] = entity_to_role[ent]
    return chain_to_entity, chain_to_role


# ═══════════════════════════════════════════════════════════════════════════
# Interface-level parsing & classification
# ═══════════════════════════════════════════════════════════════════════════

# Bond sub-dicts are checked in this order to read the two interface chains.
# other_bonds (van der Waals) is first because it is always the most populated.
_BOND_KEYS = ("other_bonds", "hydrogen_bonds", "salt_bridges",
              "covalent_bonds", "disulfide_bonds")


def _interface_sides(iface: dict) -> tuple[frozenset[str], frozenset[str]]:
    """Read the two sets of chains forming this interface.

    Returns (chains_side1, chains_side2) as normalised-chain frozensets, or
    (∅, ∅) if the interface has no bond data at all (degenerate; skipped).
    """
    for key in _BOND_KEYS:
        bd = iface.get(key) or {}
        s1 = bd.get("atom_site_1_orig_label_asym_ids") or []
        s2 = bd.get("atom_site_2_orig_label_asym_ids") or []
        if s1 and s2:
            return (frozenset(_norm_chain(c) for c in s1),
                    frozenset(_norm_chain(c) for c in s2))
    return frozenset(), frozenset()


def _classify_interface(
    side1: frozenset[str],
    side2: frozenset[str],
    chain_to_entity: dict[str, str],
    chain_to_role: dict[str, str],
) -> str:
    """Classify an interface as induced_proximity / homomeric / other.

    Two-tier logic:

    1. If role labels are available, an interface is `induced_proximity` when
       one side carries an anchor (P1) chain and the other a recruited (P2)
       chain.  This is the precise definition and correctly handles
       multi-subunit E3s: e.g. a CRBN–DDB1 adaptor interface (both anchor-side)
       is classified `homomeric`/`other`, not induced.

    2. Without role labels, we fall back to entity identity: an interface
       between two DIFFERENT protein entities is treated as induced proximity.
       This is exact for the canonical 2-protein ternary complex and only loses
       precision when 3+ protein entities are present (use a role resolver then).
    """
    if chain_to_role:
        roles1 = {chain_to_role[c] for c in side1 if c in chain_to_role}
        roles2 = {chain_to_role[c] for c in side2 if c in chain_to_role}
        anchor_vs_recruited = (
            (ROLE_ANCHOR in roles1 and ROLE_RECRUITED in roles2) or
            (ROLE_RECRUITED in roles1 and ROLE_ANCHOR in roles2)
        )
        if anchor_vs_recruited:
            return IFACE_INDUCED
        if roles1 and roles2 and roles1 == roles2:
            return IFACE_HOMOMERIC
        return IFACE_OTHER

    # Fallback: entity identity.
    ent1 = {chain_to_entity[c] for c in side1 if c in chain_to_entity}
    ent2 = {chain_to_entity[c] for c in side2 if c in chain_to_entity}
    if not ent1 or not ent2:
        return IFACE_OTHER
    if ent1 == ent2:
        return IFACE_HOMOMERIC
    return IFACE_INDUCED


def _interface_metrics(iface: dict) -> dict[str, Any]:
    """Pull the numeric metrics from one interface record into a flat dict.

    All counts are pre-computed by PISA-lite, so no bond iteration is needed.
    """
    def _f(key: str) -> float | None:
        v = iface.get(key)
        try:
            return float(v) if v is not None else None
        except (TypeError, ValueError):
            return None

    def _i(key: str) -> int:
        v = iface.get(key)
        try:
            return int(v) if v is not None else 0
        except (TypeError, ValueError):
            return 0

    return {
        "interface_id":   str(iface.get("interface_id", "")),
        "area":           _f("interface_area"),
        "delta_g":        _f("stabilization_energy"),
        "solv_energy":    _f("solvation_energy"),
        "p_value":        _f("p_value"),
        "n_residues":     _i("number_interface_residues"),
        "n_hbonds":       _i("number_hydrogen_bonds"),
        "n_salt_bridges": _i("number_salt_bridges"),
        "n_covalent":     _i("number_covalent_bonds"),
        "n_disulfide":    _i("number_disulfide_bonds"),
        "n_vdw":          _i("number_other_bonds"),
    }


# ───────────────────────────────────────────────────────────────────────────
# Interface RESIDUE extraction (for the protein–protein conservation layer)
# ───────────────────────────────────────────────────────────────────────────
# The protein–protein binding-site residues are needed by Step 5.8
# (conservation) so the same per-(pdb, entity) conservation score map can be
# scored at the P-P interface as well as the protein–ligand binding site,
# WITHOUT issuing any extra API calls.
#
# Residue positions are read as `label_seq_id` (1-based position along the
# entity sequence).  This is the SAME numbering used by `residues_involvement_entityseq`
# (built from the binding_sites API `startIndex`/`endIndex` into the entity
# sequence) and by the PDBe conservation API `index` field, so the protein–
# ligand and protein–protein residue sets line up against one conservation map.
#
# Two sources are available in the PISA-lite /interfaces/ response:
#   * molecules[] — per chain, the full residue list with per-residue
#     buried_surface_areas; interface residues are those with BSA > 0.  This is
#     the complete, canonical interface-residue set and is preferred.
#   * the bond sub-dicts — per-contact residues (atom_site_*_label_seq_ids);
#     a subset (only residues making an explicit bond), used as a fallback when
#     molecules[] is absent (very old entries).

def _seq_ids_from_molecules(iface: dict) -> dict[str, set[int]]:
    """Return {normalised_chain: {label_seq_id, ...}} of buried interface residues.

    Reads the per-interface ``molecules`` array, keeping only Protein chains and
    only residues whose ``buried_surface_area > 0`` (the genuine interface
    residues — the array also lists merely-surface residues with BSA == 0).
    Returns ``{}`` when the molecules array is absent so the caller can fall
    back to bond-derived residues.
    """
    out: dict[str, set[int]] = {}
    for mol in iface.get("molecules") or []:
        if not isinstance(mol, dict):
            continue
        if str(mol.get("molecule_class", "")).lower() != "protein":
            continue
        chain = _norm_chain(mol.get("chain_id"))
        if not chain:
            continue
        seq_ids = mol.get("residue_label_seq_ids") or []
        bsas    = mol.get("buried_surface_areas") or []
        bucket  = out.setdefault(chain, set())
        for sid, bsa in zip(seq_ids, bsas):
            if sid is None:
                continue
            try:
                if float(bsa) > 0.0:
                    bucket.add(int(sid))
            except (TypeError, ValueError):
                continue
    # drop chains that ended up with no buried residue
    return {c: s for c, s in out.items() if s}


def _seq_ids_from_bonds(iface: dict) -> dict[str, set[int]]:
    """Fallback: collect contacting residues (label_seq_id) per chain from the
    bond sub-dicts. Used only when ``molecules`` is unavailable."""
    out: dict[str, set[int]] = {}
    for key in _BOND_KEYS:
        bd = iface.get(key) or {}
        for side in ("1", "2"):
            chains = bd.get(f"atom_site_{side}_orig_label_asym_ids") or []
            seqs   = bd.get(f"atom_site_{side}_label_seq_ids") or []
            for c, s in zip(chains, seqs):
                cc = _norm_chain(c)
                if not cc or s is None:
                    continue
                try:
                    out.setdefault(cc, set()).add(int(s))
                except (TypeError, ValueError):
                    continue
    return {c: s for c, s in out.items() if s}


def _interface_residues_by_chain(iface: dict) -> dict[str, set[int]]:
    """{normalised_chain: {label_seq_id, ...}} of interface residues for one
    interface, preferring the complete molecules[] set over bond-derived."""
    res = _seq_ids_from_molecules(iface)
    if not res:
        res = _seq_ids_from_bonds(iface)
    return res


def _summarise_structure(
    raw: dict,
    entity_to_chains: dict[str, list[str]],
    entity_to_role: dict[str, str] | None,
) -> dict[str, Any]:
    """Reduce one structure's full PISA response to per-structure columns.

    When several induced-proximity interfaces exist (rare), the LARGEST by area
    is reported as the representative contact, and counts/areas are also summed
    across all of them (the *_total / n_ip_interfaces fields).

    The protein–protein interface residues of every induced-proximity interface
    are also collected per protein entity (union across interfaces) and stored
    in ``pisa_data["ip_residues_by_entity_entityseq"]`` as ``{entity_id: [label_seq_id]}``
    so Step 5.8 (conservation) can score them with the same score map it already
    fetches for the protein–ligand binding site (no extra API calls).
    """
    pdb_key = next(iter(raw))
    assembly = raw[pdb_key].get("assembly", {})
    interfaces = assembly.get("interfaces") or []

    chain_to_entity, chain_to_role = _build_chain_maps(entity_to_chains, entity_to_role)

    induced: list[dict[str, Any]] = []
    residues_by_entity: dict[str, set[int]] = {}
    for iface in interfaces:
        if not isinstance(iface, dict):
            continue
        side1, side2 = _interface_sides(iface)
        if not side1 or not side2:
            continue  # degenerate interface, no bond data
        if _classify_interface(side1, side2, chain_to_entity, chain_to_role) == IFACE_INDUCED:
            m = _interface_metrics(iface)
            m["chains"] = "|".join(sorted(side1)) + " / " + "|".join(sorted(side2))
            induced.append(m)
            # Accumulate the P-P interface residues of this interface per entity
            # (union across all induced-proximity interfaces in the structure).
            for chain, sids in _interface_residues_by_chain(iface).items():
                ent = chain_to_entity.get(chain)
                if ent is not None and sids:
                    residues_by_entity.setdefault(ent, set()).update(sids)

    ip_residues_by_entity_entityseq = {
        ent: sorted(sids) for ent, sids in residues_by_entity.items()
    }

    # Assembly-level context (free in the same response).
    def _af(key: str) -> float | None:
        v = assembly.get(key)
        try:
            return float(v) if v not in (None, "") else None
        except (TypeError, ValueError):
            return None

    out: dict[str, Any] = {
        "pisa_assembly_n_interfaces": len(interfaces),
        "pisa_assembly_bsa_total":    _af("buried_surface_area"),
        "pisa_assembly_diss_energy":  _af("dissociation_energy"),
    }

    if not induced:
        return {
            "pisa_fetch_status":   STATUS_NO_INTERFACE,
            "pisa_has_pp_contact": False,
            "pisa_data": {
                "ip_area": None, "ip_delta_g": None, "ip_solv_energy": None,
                "ip_p_value": None, "ip_n_residues": 0, "ip_n_hbonds": 0,
                "ip_n_salt_bridges": 0, "ip_n_covalent": 0, "ip_n_disulfide": 0,
                "ip_n_vdw": 0, "ip_chains": None, "ip_area_total": 0.0,
                "n_ip_interfaces": 0, "ip_residues_by_entity_entityseq": {},
                "assembly_n_interfaces": out.get("pisa_assembly_n_interfaces"),
                "assembly_bsa_total":    out.get("pisa_assembly_bsa_total"),
                "assembly_diss_energy":  out.get("pisa_assembly_diss_energy"),
            },
        }

    rep        = max(induced, key=lambda m: (m["area"] is not None, m["area"] or 0.0))
    area_total = sum(m["area"] for m in induced if m["area"] is not None)

    return {
        "pisa_fetch_status":   STATUS_OK,
        "pisa_has_pp_contact": True,
        "pisa_data": {
            "ip_area":          rep["area"],
            "ip_delta_g":       rep["delta_g"],
            "ip_solv_energy":   rep["solv_energy"],
            "ip_p_value":       rep["p_value"],
            "ip_n_residues":    rep["n_residues"],
            "ip_n_hbonds":      rep["n_hbonds"],
            "ip_n_salt_bridges":rep["n_salt_bridges"],
            "ip_n_covalent":    rep["n_covalent"],
            "ip_n_disulfide":   rep["n_disulfide"],
            "ip_n_vdw":         rep["n_vdw"],
            "ip_chains":        rep["chains"],
            "ip_area_total":    area_total,
            "n_ip_interfaces":  len(induced),
            "ip_residues_by_entity_entityseq": ip_residues_by_entity_entityseq,
            "assembly_n_interfaces": out.get("pisa_assembly_n_interfaces"),
            "assembly_bsa_total":    out.get("pisa_assembly_bsa_total"),
            "assembly_diss_energy":  out.get("pisa_assembly_diss_energy"),
        },
    }


# ═══════════════════════════════════════════════════════════════════════════
# Network layer (one request per structure, concurrent, cached)
# ═══════════════════════════════════════════════════════════════════════════

def _fetch_one(
    pdb_id: str,
    assembly_id: str,
    session: requests.Session,
    delay: float,
    max_response_mb: float | None = None,
) -> tuple[str, dict | None]:
    """Fetch the PISA interfaces response for one (pdb, assembly).

    Returns (status, raw_json).  `delay` is a small courtesy pause applied
    before the request (per worker thread) to smooth burst load.

    SIZE CAP
    --------
    A few assemblies (large cryo-EM complexes, where assembly 1 may be a whole
    ribosome or proteasome) return PISA responses orders of magnitude bigger
    than a typical two-protein structure.  Parsing one of those costs roughly
    3x its decompressed size in transient memory, and several workers can be
    parsing at once, so an unbounded parse is the dominant OOM risk in this
    module.

    `max_response_mb` is therefore enforced on the DECOMPRESSED bytes as they
    arrive: the body is streamed in chunks and abandoned the moment the running
    total exceeds the cap, so the peak is bounded by the cap itself rather than
    by whatever the server decides to send.  Content-Length is deliberately NOT
    used for this: responses are gzip-encoded, so that header reports the
    COMPRESSED size (10-20x smaller for JSON), and it is absent entirely when
    the server uses chunked transfer encoding.

    Oversized structures get status "too_large" rather than "error" so they can
    be told apart from genuine failures and, if needed, re-run on their own.
    """
    url = PISA_INTERFACES_URL.format(pdb_id.lower(), assembly_id)
    limit = int(max_response_mb * 1024 * 1024) if max_response_mb is not None else None
    resp = None
    try:
        if delay:
            time.sleep(delay)
        # stream=True so the body is pulled in chunks we can count and abort on.
        resp = session.get(url, timeout=60, stream=True)
        if resp.status_code == 404:
            return STATUS_NOT_FOUND, None
        resp.raise_for_status()

        chunks: list[bytes] = []
        total = 0
        # iter_content yields DECOMPRESSED bytes, which is what we need to cap.
        for chunk in resp.iter_content(chunk_size=1 << 20):
            if not chunk:
                continue
            total += len(chunk)
            if limit is not None and total > limit:
                logger.warning(
                    "Skipping %s/%s: response exceeds max_response_mb=%.0f "
                    "(aborted after %.1f MB)",
                    pdb_id, assembly_id, max_response_mb, total / 1024 / 1024,
                )
                return STATUS_TOO_LARGE, None
            chunks.append(chunk)

        body = b"".join(chunks)
        chunks.clear()          # release the chunk list before parsing
        raw = json.loads(body)
        del body
        return STATUS_OK, raw
    except Exception as exc:  # noqa: BLE001
        logger.warning("PISA fetch failed for %s/%s: %s", pdb_id, assembly_id, exc)
        return STATUS_ERROR, None
    finally:
        if resp is not None:
            resp.close()


def _empty_summary(status: str) -> dict[str, Any]:
    """Per-structure output used when no usable PISA data was obtained."""
    return {
        "pisa_fetch_status":   status,
        "pisa_has_pp_contact": False,
        "pisa_data": {
            "ip_area": None, "ip_delta_g": None, "ip_solv_energy": None,
            "ip_p_value": None, "ip_n_residues": 0, "ip_n_hbonds": 0,
            "ip_n_salt_bridges": 0, "ip_n_covalent": 0, "ip_n_disulfide": 0,
            "ip_n_vdw": 0, "ip_chains": None, "ip_area_total": 0.0,
            "n_ip_interfaces": 0, "ip_residues_by_entity_entityseq": {},
            "assembly_n_interfaces": None,
            "assembly_bsa_total": None, "assembly_diss_energy": None,
        },
    }


def fetch_pisa_interfaces(
    df: pd.DataFrame,
    *,
    assembly_id: str = "1",
    pdb_col: str = "pdb_id",
    entity_chains_col: str | None = None,
    entity_role_resolver: Callable[[pd.Series], dict[str, str]] | None = roles_from_ubi_with_p1p2_fallback,
    session: requests.Session | None = None,
    delay: float = 0.05,
    max_workers: int = 5,
    max_response_mb: float | None = 25.0,
    copy: bool = True,
) -> pd.DataFrame:
    """Add PISA induced-proximity interface columns to `df` (one row per PDB).

    Makes exactly ONE API call per unique (pdb_id, assembly_id).

    MEMORY MODEL
    ------------
    Each response is parsed to a compact ~18-field summary *inside the worker*
    and the raw JSON is discarded immediately.  Only the small summaries are
    retained, so peak memory is bounded by `max_workers` concurrent responses
    (plus the final DataFrame) rather than by the full set of raw responses.
    Raw PISA payloads are large — every interface lists per-atom bond arrays we
    do not keep — so this is the difference between a few MB and many GB on
    large datasets.

    The dominant risk is a single oversized response: assembly 1 of a large
    cryo-EM entry can be a whole ribosome or proteasome, whose PISA record is
    orders of magnitude bigger than a two-protein structure, and parsing JSON
    costs about 3x the decompressed text in transient memory.  `max_response_mb`
    caps that by counting decompressed bytes as they stream in (see _fetch_one),
    so a pathological structure is abandoned instead of being parsed.

    If memory is still tight:
      * lower `max_workers` (fewer responses held at once),
      * lower `max_response_mb` to skip pathologically large structures,
      * pass `copy=False` to avoid duplicating the input DataFrame.

    Parameters
    ----------
    df
        One row per PDB entry (e.g. df_final_all); `pdb_col` must be unique.
    assembly_id
        Which deposited assembly to analyse (default "1").
    pdb_col
        Column holding the 4-character PDB id.
    entity_chains_col
        Column holding the entity→chains dict (label/struct_asym ids), used to
        map interface chains back to protein entities.  None (default) resolves
        it from the frame, v1.2 name first; see resolve_entity_chains_col.
    entity_role_resolver
        OPTIONAL.  A function row → {entity_id: role} (e.g. roles_from_p1_p2).
        Supply it so adaptor-internal interfaces in multi-subunit E3s are not
        mistaken for induced-proximity contacts.  When omitted, any interface
        between two DIFFERENT entities is treated as induced proximity — exact
        for canonical 2-protein complexes.
    session
        Reusable HTTP session (created via make_session() if None).
    delay
        Courtesy pause (seconds) before each request, per worker.
    max_workers
        Concurrent requests.  Keep <= 5 to stay gentle on the EBI API and to
        cap peak memory (this is the main memory knob).
    max_response_mb
        Hard cap on the DECOMPRESSED size of a single response (default 25 MB).
        The body is streamed and abandoned the moment it exceeds the cap, so one
        outlier structure cannot exhaust RAM; those entries get status
        "too_large".  Peak memory is therefore bounded by roughly
        `max_workers * 3 * max_response_mb` during parsing.  Set None to disable
        (not recommended on datasets containing large cryo-EM assemblies).
    copy
        Return a new DataFrame (True) or mutate in place (False).

    Columns added
    -------------
    Discriminator
        pisa_has_pp_contact      bool   — True ⇒ direct P1-P2 contact; False ⇒ no contact
        pisa_fetch_status        str    — ok / no_interface / not_found / too_large / error

    Everything else is carried inside the single dict column `pisa_data`, whose
    keys are listed below WITHOUT the `pisa_` prefix (`ip_area`, `ip_p_value`,
    …).  The flat `pisa_ip_*` columns named here exist only after
    `binding_site_analysis.ipynb` expands `pisa_data` at load time — this
    function does not write them.

    Induced-proximity interface (representative = largest UPS–target interface)
        pisa_ip_area             float  — interface area (Å²)
        pisa_ip_delta_g          float  — stabilization energy (kcal/mol)
        pisa_ip_solv_energy      float  — solvation energy (kcal/mol)
        pisa_ip_p_value          float  — interface significance (lower = stronger)
        pisa_ip_n_residues       int
        pisa_ip_n_hbonds         int
        pisa_ip_n_salt_bridges   int
        pisa_ip_n_covalent       int    — > 0 flags a molecular HOOK
        pisa_ip_n_disulfide      int
        pisa_ip_n_vdw            int    — van der Waals contacts
        pisa_ip_chains           str    — e.g. "B / C"
        pisa_ip_area_total       float  — summed area over all UPS–target interfaces
        pisa_n_ip_interfaces     int    — usually 1

    The single dict column `pisa_data` additionally carries
        ip_residues_by_entity_entityseq    dict   — {entity_id: [label_seq_id, ...]} of the
                                          protein–protein interface residues (BSA > 0)
                                          on each protein entity, unioned over all
                                          induced-proximity interfaces. Consumed by
                                          Step 5.8 for the P-P conservation layer.

    Assembly context
        pisa_assembly_n_interfaces  int
        pisa_assembly_bsa_total     float — total buried surface area (Å²)
        pisa_assembly_diss_energy   float — assembly dissociation energy
    """
    if session is None:
        session = make_session()
    entity_chains_col = resolve_entity_chains_col(df, entity_chains_col)
    out = df.copy() if copy else df

    # --- 1. Pre-build per-PDB classification context -----------------------
    # pdb_id is the primary key, so each PDB maps to exactly one row.  We read
    # the (entity→chains, entity→role) maps once per PDB so the worker can parse
    # and classify immediately, then throw the raw JSON away.
    pdb_context: dict[str, tuple[dict, dict | None]] = {}
    for _, row in out.iterrows():
        pdb = str(row[pdb_col]).lower()
        if pdb in pdb_context:
            continue
        e2c = parse_entity_to_chains(row.get(entity_chains_col))
        e2r = entity_role_resolver(row) if entity_role_resolver else None
        pdb_context[pdb] = (e2c, e2r)

    # Row order, read once, so the column-attachment step below does not have to
    # walk the (wide, object-dtype) frame a second time.
    row_keys = [str(p).lower() for p in out[pdb_col]]

    # --- 2. Worker: fetch → summarise → DISCARD raw JSON -------------------
    def _work(pdb: str) -> tuple[str, dict[str, Any]]:
        e2c, e2r = pdb_context[pdb]
        status, raw = _fetch_one(pdb, assembly_id, session, delay, max_response_mb)
        if status == STATUS_OK and raw:
            summary = _summarise_structure(raw, e2c, e2r)
            del raw  # release the large payload before returning
            summary["pisa_fetch_status"] = (
                STATUS_OK if summary["pisa_has_pp_contact"] else STATUS_NO_INTERFACE
            )
            return pdb, summary
        return pdb, _empty_summary(status)

    # --- 3. Run concurrently; keep only the small summaries ----------------
    results: dict[str, dict[str, Any]] = {}
    total = len(pdb_context)
    with ThreadPoolExecutor(max_workers=max_workers) as pool:
        futures = {pool.submit(_work, pdb): pdb for pdb in pdb_context}
        # Discard each Future as soon as it is consumed.  A completed Future
        # keeps a reference to its result, so holding all of them would pin
        # every summary (including ip_residues_by_entity_entityseq) for the whole run.
        for i, fut in enumerate(as_completed(futures), 1):
            pdb, summary = fut.result()
            results[pdb] = summary
            del futures[fut]
            if i % 50 == 0:
                logger.info("Processed %d/%d structures…", i, total)

    # --- 4. Attach columns, aligned to rows --------------------------------
    records = [
        results.get(pdb, _empty_summary(STATUS_PENDING)) for pdb in row_keys
    ]
    metrics_df = pd.DataFrame(records, index=out.index)
    # One assignment rather than a per-column loop: repeatedly inserting single
    # columns into a wide object-dtype frame re-fragments its block manager.
    out[list(metrics_df.columns)] = metrics_df
    del records, metrics_df, results

    _log_summary(out)
    return out


def _log_summary(df: pd.DataFrame) -> None:
    """Log a concise outcome summary at INFO level."""
    status_counts = df["pisa_fetch_status"].value_counts().to_dict()
    n_contact = int(df["pisa_has_pp_contact"].sum())
    logger.info(
        "PISA done — %d structures; %d with direct P1-P2 contact; "
        "status: %s",
        len(df), n_contact, status_counts,
    )


# ═══════════════════════════════════════════════════════════════════════════
# Interpretive layer — turn raw metrics into a human-readable mechanism call
# ═══════════════════════════════════════════════════════════════════════════

def classify_mechanism(
    df: pd.DataFrame,
    *,
    min_area: float = 200.0,
    max_p_value: float = 0.5,
    copy: bool = True,
) -> pd.DataFrame:
    """Add a single high-impact column `pisa_mechanism_call` derived from the
    PISA metrics, plus the supporting boolean `pisa_interface_significant`.

    The call is a coarse, transparent reading of the structural evidence:

        "direct contact"        has a significant P1-P2 protein-protein interface
        "weak/ambiguous contact"       interface present but area too small or p-value too high
        "no contact"            no P1-P2 interface detected (proteins held apart)
        "no PISA data"                 not_found / error / too_large

    NOTE: "covalent contact (hook-like)" has been deliberately removed.
    PISA reports polymer-polymer interface bonds, meaning covalent/disulfide
    bonds at the P-P interface are PROTEIN-PROTEIN crosslinks — not the
    protein-LIGAND covalent bond that defines molecular hooks. Hook detection
    requires protein-ligand interaction data (Section 6, bm_interaction_profile).

    Thresholds are deliberately exposed as parameters and documented inline so
    users can see (and tune) exactly what drives each label.

    min_area     : Å² below which a contact is considered too small to be a
                   confident induced-proximity interface (200 Å² ≈ a handful of
                   residues; genuine glue interfaces are usually 500–1500 Å²).
    max_p_value  : PISA p-value above which an interface is considered
                   statistically unconvincing (possibly a crystal contact).
    copy         : copy the frame before adding the two columns.  Pass False on
                   large frames to add them in place and skip the duplication.
    """
    if copy:
        df = df.copy()

    def _d(row, key, default):
        d = row.get("pisa_data")
        return (d.get(key, default) if isinstance(d, dict) else default) or default

    ip_area   = df.apply(lambda r: float(_d(r, "ip_area",   0)), axis=1)
    ip_pvalue = df.apply(lambda r: float(_d(r, "ip_p_value",1)), axis=1)

    significant = (
        df["pisa_has_pp_contact"].fillna(False).astype(bool)
        & (ip_area   >= min_area)
        & (ip_pvalue <= max_p_value)
    )
    df["pisa_interface_significant"] = significant

    def _call(row: pd.Series) -> str:
        if row.get("pisa_fetch_status", "") in (
            STATUS_NOT_FOUND, STATUS_ERROR, STATUS_TOO_LARGE, STATUS_PENDING
        ):
            return "no PISA data"
        if not row.get("pisa_has_pp_contact"):
            return "no contact"
        if not significant.loc[row.name]:
            return "weak/ambiguous contact"
        return "direct contact"

    df["pisa_mechanism_call"] = df.apply(_call, axis=1)
    return df


# ═══════════════════════════════════════════════════════════════════════════
# Diagnostic helper for a single PDB id
# ═══════════════════════════════════════════════════════════════════════════



def pisa_display(df: pd.DataFrame, pdb_col: str = "pdb_id") -> pd.DataFrame:
    """Return a compact display table from the compact PISA columns.

    Extracts the most informative fields from pisa_data into a flat frame
    suitable for spot-checking in Jupyter.  Does not modify df.
    """
    rows = []
    for _, r in df.iterrows():
        d = r.get("pisa_data") or {}
        rows.append({
            pdb_col:    r.get(pdb_col, ""),
            "status":   r.get("pisa_fetch_status", ""),
            "contact":  r.get("pisa_has_pp_contact", False),
            "call":     r.get("pisa_mechanism_call", ""),
            "area_Å²":  d.get("ip_area"),
            "p_value":  d.get("ip_p_value"),
            "n_hbonds": d.get("ip_n_hbonds"),
            "chains":   d.get("ip_chains"),
        })
    return pd.DataFrame(rows)

def inspect_pisa(
    df: pd.DataFrame,
    pdb_id: str,
    *,
    assembly_id: str = "1",
    pdb_col: str = "pdb_id",
    entity_chains_col: str | None = None,
    entity_role_resolver: Callable[[pd.Series], dict[str, str]] | None = None,
    session: requests.Session | None = None,
) -> None:
    """Print every interface for one structure with its classification.

    Use this to sanity-check entity/role mapping and see why a structure was
    (or wasn't) called a direct contact.

        from src.pdbe_pisa_data_retrieval import inspect_pisa
        inspect_pisa(df_final_all, "8vl9")
    """
    if session is None:
        session = make_session()

    row_mask = df[pdb_col].astype(str).str.lower() == pdb_id.lower()
    if not row_mask.any():
        print(f"[ERROR] {pdb_id!r} not in column {pdb_col!r}.")
        return
    row = df[row_mask].iloc[0]
    entity_chains_col = resolve_entity_chains_col(df, entity_chains_col)
    e2c = parse_entity_to_chains(row.get(entity_chains_col))
    e2r = entity_role_resolver(row) if entity_role_resolver else None
    chain_to_entity, chain_to_role = _build_chain_maps(e2c, e2r)

    print(f"\n{'='*68}\n{pdb_id.lower()} / assembly {assembly_id}\n{'='*68}")
    print(f"entity→chains : {e2c}")
    print(f"chain→role    : {chain_to_role or '(none — using entity-identity fallback)'}")

    status, raw = _fetch_one(pdb_id, assembly_id, session, delay=0.0)
    print(f"fetch status  : {status}")
    if status != STATUS_OK or not raw:
        return

    assembly = raw[next(iter(raw))].get("assembly", {})
    print(f"interfaces    : {assembly.get('interface_count')}\n")
    for iface in assembly.get("interfaces") or []:
        s1, s2 = _interface_sides(iface)
        cls = _classify_interface(s1, s2, chain_to_entity, chain_to_role)
        flag = "  ← INDUCED PROXIMITY" if cls == IFACE_INDUCED else ""
        print(
            f"  id={iface.get('interface_id'):>2}  "
            f"{('|'.join(sorted(s1))+' / '+'|'.join(sorted(s2))):<10}  "
            f"[{cls}]{flag}\n"
            f"        area={iface.get('interface_area')} Å²  "
            f"ΔG={iface.get('stabilization_energy')} kcal/mol  "
            f"p={iface.get('p_value')}\n"
            f"        Hbonds={iface.get('number_hydrogen_bonds')}  "
            f"salt={iface.get('number_salt_bridges')}  "
            f"cov={iface.get('number_covalent_bonds')}  "
            f"SS={iface.get('number_disulfide_bonds')}  "
            f"vdW={iface.get('number_other_bonds')}  "
            f"res={iface.get('number_interface_residues')}"
        )
    print()


# ═══════════════════════════════════════════════════════════════════════════
# Example usage
# ═══════════════════════════════════════════════════════════════════════════
if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")

    df = df_final_all.copy()                              # noqa: F821

    # Recommended: classify interfaces using the project's P1/P2 assignment so
    # that only the genuine anchor↔recruited contact counts as induced proximity
    # (adaptor-internal and crystallographic interfaces are excluded).
    df = fetch_pisa_interfaces(
        df,
        assembly_id="1",
        entity_chains_col="protein_entity_to_struct_chains_valid_int_only",
        entity_role_resolver=roles_from_p1_p2,
        max_workers=5,
    )
    df = classify_mechanism(df)

    print(df["pisa_mechanism_call"].value_counts())
    print(df.groupby("modality")["pisa_has_pp_contact"].mean())  # fraction with direct contact

    # Debug a single structure's interface classification:
    # inspect_pisa(df_final_all, "8vl9", entity_role_resolver=roles_from_p1_p2)


# ═══════════════════════════════════════════════════════════════════════════
# Threshold sensitivity
# ═══════════════════════════════════════════════════════════════════════════
#
# `classify_mechanism` turns two continuous PISA quantities into a four-way
# label using two thresholds, and those thresholds do most of the
# classification work. The default p-value cut of 0.5 in particular is
# permissive: PISA's p-value asks whether an interface is more hydrophobic
# than a random surface patch of the same size, and 0.5 admits anything at or
# better than chance.
#
# A reader is entitled to ask which of the mechanism results are properties of
# the structures and which are properties of the cut. This answers that
# without re-fetching anything: `pisa_data` already carries `ip_area` and
# `ip_p_value` for every entry, so the whole grid is a local re-classification.

#: (min_area Å², max_p_value) pairs. The first is the published default; the
#: rest tighten each threshold separately and then together, so the
#: contribution of each is visible rather than confounded.
DEFAULT_SENSITIVITY_GRID: tuple[tuple[float, float], ...] = (
    (200.0, 0.50),      # published default
    (200.0, 0.10),      # tighten p only
    (200.0, 0.05),      # tighten p hard
    (500.0, 0.50),      # tighten area only (500 Å² ≈ a small real interface)
    (500.0, 0.10),      # both
    (1000.0, 0.05),     # strictest: a large, convincingly non-random interface
)

MECHANISM_CALLS = ("direct contact", "weak/ambiguous contact",
                   "no contact", "no PISA data")


def mechanism_sensitivity(
    df: pd.DataFrame,
    grid: Sequence[tuple[float, float]] = DEFAULT_SENSITIVITY_GRID,
    group_col: str | None = None,
) -> pd.DataFrame:
    """Re-classify the mechanism call across a grid of thresholds.

    Purely local: every value needed is already in ``pisa_data``, so this
    makes no network calls and can be run on any saved build.

    Returns one row per (threshold pair, group), with the count and share of
    each mechanism call. With ``group_col`` (typically ``"modality"``) an
    extra block of rows is added per group, plus an ``"ALL"`` group, so the
    headline per-modality claim can be checked at every threshold.

    The column to read for the paper is ``frac_direct_of_contacting``: the
    share of entries **that have a detected interface at all** which the
    thresholds call direct. The plain ``frac_direct`` is diluted by entries
    with no PISA data, which no threshold choice can affect, so it understates
    how much the cut is doing.
    """
    if "pisa_data" not in df.columns:
        raise KeyError(
            "mechanism_sensitivity needs a 'pisa_data' column — load "
            "df_final_with_pisa.pkl, or pass the frame binding_site_analysis "
            "expands at load time."
        )

    rows: list[dict[str, Any]] = []
    groups: list[tuple[str, pd.DataFrame]] = [("ALL", df)]
    if group_col and group_col in df.columns:
        groups += [(str(g), sub) for g, sub in df.groupby(group_col)]

    for min_area, max_p in grid:
        for gname, sub in groups:
            called = classify_mechanism(
                sub, min_area=min_area, max_p_value=max_p, copy=True
            )["pisa_mechanism_call"]
            counts = called.value_counts()
            n = int(len(called))
            n_direct = int(counts.get("direct contact", 0))
            n_weak = int(counts.get("weak/ambiguous contact", 0))
            n_none = int(counts.get("no contact", 0))
            n_nodata = int(counts.get("no PISA data", 0))
            # entries where a threshold choice can change the answer
            n_contacting = n_direct + n_weak
            rows.append({
                "min_area": min_area,
                "max_p_value": max_p,
                "group": gname,
                "n": n,
                "n_direct": n_direct,
                "n_weak_ambiguous": n_weak,
                "n_no_contact": n_none,
                "n_no_data": n_nodata,
                "frac_direct": n_direct / n if n else float("nan"),
                "frac_direct_of_contacting": (
                    n_direct / n_contacting if n_contacting else float("nan")
                ),
            })
    return pd.DataFrame(rows)


def format_sensitivity(sens: pd.DataFrame,
                       group_col: str | None = None) -> str:
    """Printable sensitivity report, with the stability verdict stated.

    The verdict is the point: a classification whose headline survives a
    tenfold tightening of the p-value cut is a property of the structures; one
    that does not is a property of the cut, and must be reported as such.
    """
    if sens.empty:
        return "No PISA data to test."

    base = sens[(sens["min_area"] == 200.0) & (sens["max_p_value"] == 0.5)]
    lines = [
        "PISA threshold sensitivity — mechanism call across a threshold grid",
        "",
        "  All values are re-classified locally from pisa_data; no re-fetch.",
        "",
        f"  {'min area':>9} {'max p':>6}  {'group':<16}{'n':>7}{'direct':>8}"
        f"{'weak':>7}{'none':>7}{'% direct':>10}{'% of contacting':>17}",
    ]
    for _, r in sens.iterrows():
        lines.append(
            f"  {r['min_area']:>9.0f} {r['max_p_value']:>6.2f}  "
            f"{r['group']:<16}{int(r['n']):>7,}{int(r['n_direct']):>8,}"
            f"{int(r['n_weak_ambiguous']):>7,}{int(r['n_no_contact']):>7,}"
            f"{r['frac_direct']:>9.1%}{r['frac_direct_of_contacting']:>16.1%}"
        )

    # --- what moves, and what does not -------------------------------------
    # Compare the DEFAULT against the strictest point, not the first and last
    # rows of a sorted grid: sorting by (area, p) puts (200, 0.05) first and
    # (1000, 0.05) last, so an earlier version of this report compared two
    # equally strict points and printed "0.0% -> 0.0%", which says nothing.
    allrows = sens[sens["group"] == "ALL"]
    if len(allrows) > 1 and not base.empty:
        b = allrows[(allrows["min_area"] == 200.0)
                    & (allrows["max_p_value"] == 0.5)]
        strictest = allrows.sort_values(
            ["max_p_value", "min_area"], ascending=[True, False])
        if len(b):
            b = b.iloc[0]
            s = strictest.iloc[0]
            lines += [
                "",
                f"  Default (area >= 200, p <= 0.50) vs strictest "
                f"(area >= {s['min_area']:.0f}, p <= {s['max_p_value']:.2f}), "
                f"all entries:",
                f"    direct-contact share   "
                f"{b['frac_direct']:.1%}  ->  {s['frac_direct']:.1%}",
                f"    of those contacting    "
                f"{b['frac_direct_of_contacting']:.1%}  ->  "
                f"{s['frac_direct_of_contacting']:.1%}",
            ]

            # Which threshold is doing the work? Tightening one at a time
            # separates them, and in practice one of the two usually
            # dominates — which is the actionable readout.
            p_only = allrows[(allrows["min_area"] == 200.0)
                             & (allrows["max_p_value"] == 0.10)]
            a_only = allrows[(allrows["min_area"] == 500.0)
                             & (allrows["max_p_value"] == 0.50)]
            if len(p_only) and len(a_only):
                d_p = b["frac_direct_of_contacting"] - \
                    p_only.iloc[0]["frac_direct_of_contacting"]
                d_a = b["frac_direct_of_contacting"] - \
                    a_only.iloc[0]["frac_direct_of_contacting"]
                lines += [
                    "",
                    "  Which threshold does the work (from the default, "
                    "tightening one at a time):",
                    f"    p-value 0.50 -> 0.10   costs {d_p:>6.1%} of the "
                    f"direct calls",
                    f"    area 200 -> 500 Å²     costs {d_a:>6.1%}",
                ]
                if d_p > 3 * max(d_a, 1e-9):
                    lines += [
                        "",
                        "  ** The p-value cut is doing essentially all of the "
                        "classification. **",
                        "     PISA's p-value asks whether an interface is more "
                        "hydrophobic than a",
                        "     random surface patch of the same area. An induced "
                        "interface is small",
                        "     and not a classical hydrophobic core, so a low "
                        "p-value is not what",
                        "     one should expect, and in this dataset almost "
                        "nothing achieves one.",
                        "     Report the direct/weak split as a threshold "
                        "on PISA's p-value,",
                        "     with an area floor that almost nothing fails. Do "
                        "NOT call it an",
                        "     area-based classification - that inverts which "
                        "cut does the work -",
                        "     and do not present it as a significance test "
                        "that most interfaces",
                        "     pass. State the cut and call the split "
                        "non-discriminating.",
                    ]

    # --- the headline claim, at every threshold ----------------------------
    mods = sens[~sens["group"].isin(["ALL"])]
    if not mods.empty:
        lines += ["", "  The per-modality claim at each threshold "
                      "(share of contacting entries called direct):"]
        piv = mods.pivot_table(index=["min_area", "max_p_value"],
                               columns="group",
                               values="frac_direct_of_contacting")
        for idx, r in piv.iterrows():
            cells = "  ".join(f"{c.replace('Molecular ', ''):<6} {v:>6.1%}"
                              for c, v in r.items() if pd.notna(v))
            lines.append(
                f"    area >= {idx[0]:>4.0f} Å², p <= {idx[1]:.2f}:  {cells}")

        spread = piv.max(axis=1) - piv.min(axis=1)
        worst = float(spread.max()) if len(spread) else float("nan")
        lines += [
            "",
            f"  Largest spread between modalities at any threshold: "
            f"{worst:.1%} points.",
        ]
        lines += [
            "",
            "  NOTE ON WHICH CLAIM THIS TESTS. Contact *presence*",
            "  (pisa_has_pp_contact) is threshold-free and is NOT at issue here:",
            "  no choice of area or p-value changes whether an interface was",
            "  detected. What this grid tests is the *significant-interface*",
            "  call, i.e. the direct vs weak/ambiguous split.",
        ]
        if worst < 0.10:
            lines += [
                "",
                "  The modalities stay within 10 points of each other at every",
                "  threshold tested, so the direct/weak split ranks them the",
                "  same way wherever the cut is placed. Report it as such.",
            ]
        else:
            lines += [
                "",
                "  ** The modalities separate by more than 10 points at some",
                "     threshold, so the direct/weak split is threshold-dependent",
                "     and any modality comparison based on it must be qualified",
                "     with the threshold it was measured at. The contact-presence",
                "     claim is unaffected.",
            ]

    lines += [
        "",
        "  Reading this table: the default p <= 0.5 is permissive — PISA's",
        "  p-value asks whether an interface is more hydrophobic than a random",
        "  patch of the same size, so 0.5 admits anything no worse than chance.",
        "  What the grid shows is how much of the 'direct contact' population",
        "  survives a stricter reading, and whether the modalities move",
        "  together when it does.",
    ]
    return "\n".join(lines)
