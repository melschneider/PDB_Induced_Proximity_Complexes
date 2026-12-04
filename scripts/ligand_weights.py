"""
Ligand weights that the PDBe search index does not carry (pipeline Step 2).

Why this module exists
----------------------
Step 2 keeps a ligand entity only if it weighs more than 150 Da. It reads the
weight from the entry's `compound_id` / `compound_weight` lists in the Step 1
search-index documents and treats a ligand that is not in those lists as 0 Da.

On release 2026-11-18 that loses designed ligands. The lists are always the
same length (0 of 75,017 entries differ), so no weight is ever paired with the
wrong compound; but for some entries a ligand that `interacting_ligands` names
against two proteins is simply absent from `compound_id`. In 1,699 entries this
applies to 96 distinct codes. Most are iron-sulfur clusters, chlorophylls and
hemes, which the designed-chemistry scope excludes later anyway, but the list
also holds the fusicoccin-A derivative of 5exa, the 14-3-3 molecular tweezers,
vinorelbine and four vinblastine analogues, strychnine and d-tubocurarine.

The fix: for a shared ligand with no weight in the index, take the weight from
the PDBe compound record (`/pdb/compound/summary/{ccd}`, field `weight`), the
same record Step 5.6 reads. The index weight always wins when it exists; the
fallback only fills gaps, and every filled weight is recorded.

What it does not fix
--------------------
* ``PRD_*`` codes (BIRD molecules: carfilzomib, the PHQ-Leu-Leu-Leu proteasome
  inhibitors, teicoplanin, vancomycin, ...). Step 4 matches the binding-sites
  record by its CCD code (for carfilzomib in 4r67: ``3BV``), never by the PRD
  code, so a weight for the PRD code would let Step 2 pass a ligand that Step 4
  can never find. They are counted and reported, not filled.
* Unknown-ligand placeholders (``UNL``, ``UNX``, ``UNK``), which have no
  meaningful weight.
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

#: Placeholders with no meaningful weight: unknown ligand, unknown atom or ion,
#: unknown residue.
UNKNOWN_LIGAND_CODES = frozenset({"UNL", "UNX", "UNK"})

#: Prefix of BIRD (Biologically Interesting molecule Reference Dictionary) codes.
BIRD_PREFIX = "PRD_"


def ligand_code(interacting_ligand: str) -> str:
    """The CCD code of a Solr `interacting_ligands` value ("CCD : name")."""
    return str(interacting_ligand).split(" : ")[0].strip()


def fallback_eligible(ccd: str) -> bool:
    """True for a real CCD code whose weight can be looked up and matched in Step 4."""
    ccd = str(ccd or "").strip()
    return bool(ccd) and not ccd.startswith(BIRD_PREFIX) and ccd not in UNKNOWN_LIGAND_CODES


def missing_weight_shared_ligands(pdb_data: Mapping[str, Mapping]) -> dict[str, set[str]]:
    """Shared ligands with no weight in the index: ``{code: {pdb_id, ...}}``.

    A ligand counts when its ligand ENTITY is listed (`int_lig_entity`) against
    two or more distinct protein entities, as in Step 2, and its code is absent
    from the entry's `compound_ids`. Every code is returned, PRD and unknown
    placeholders included, so the caller can report all of them; use
    :func:`fallback_eligible` to choose the ones to look up.
    """
    out: dict[str, set[str]] = {}
    for pdb_id, doc in pdb_data.items():
        known = set(doc.get("compound_ids") or [])
        lig_ents: dict[tuple[str, str], set[str]] = {}
        for ent in doc.get("entities", []):
            if ent.get("molecule_type") != "Protein":
                continue
            for name, lig in zip(ent.get("interacting_ligands") or [],
                                 ent.get("int_lig_entity") or []):
                lig_ents.setdefault((ligand_code(name), str(lig)), set()).add(
                    str(ent.get("entity_id")))
        for (ccd, _), ents in lig_ents.items():
            if len(ents) >= 2 and ccd and ccd not in known:
                out.setdefault(ccd, set()).add(pdb_id)
    return out


def weight_from_summary(payload: Any) -> float | None:
    """The `weight` of a PDBe compound-summary payload (a dict, or a list of one)."""
    if not payload:
        return None
    rec = payload[0] if isinstance(payload, list) else payload
    if not isinstance(rec, Mapping):
        return None
    try:
        w = float(rec.get("weight"))
    except (TypeError, ValueError):
        return None
    return w if w > 0 else None


def apply_weight_fallback(pdb_data: Mapping[str, dict],
                          missing: Mapping[str, set[str]],
                          weights: Mapping[str, float | None]) -> dict:
    """Record looked-up weights on the entries that need them.

    Writes ``doc["compound_weight_fallback"] = {ccd: weight}`` on each affected
    entry and leaves `compound_ids` / `compound_weights` untouched, so the index
    lists stay exactly as retrieved and Step 2 can let the index weight win.

    Returns a report: ``filled`` {ccd: weight}, ``unresolved`` (eligible codes
    with no weight from the record), ``skipped_bird`` and ``skipped_unknown``
    (codes not looked up), and ``n_entries_filled``.
    """
    filled: dict[str, float] = {}
    unresolved: list[str] = []
    skipped_bird: list[str] = []
    skipped_unknown: list[str] = []
    entries_filled: set[str] = set()
    for ccd, pdb_ids in sorted(missing.items()):
        if ccd.startswith(BIRD_PREFIX):
            skipped_bird.append(ccd)
            continue
        if ccd in UNKNOWN_LIGAND_CODES:
            skipped_unknown.append(ccd)
            continue
        w = weights.get(ccd)
        if w is None:
            unresolved.append(ccd)
            continue
        filled[ccd] = float(w)
        for pid in pdb_ids:
            if pid in pdb_data:
                pdb_data[pid].setdefault("compound_weight_fallback", {})[ccd] = float(w)
                entries_filled.add(pid)
    return {
        "filled": filled,
        "unresolved": unresolved,
        "skipped_bird": skipped_bird,
        "skipped_unknown": skipped_unknown,
        "n_entries_filled": len(entries_filled),
    }


def ligand_weight_lookup(doc: Mapping) -> dict[str, Any]:
    """The weight table Step 2 uses for one entry: index weights over fallback ones."""
    table: dict[str, Any] = dict(doc.get("compound_weight_fallback") or {})
    table.update(zip(doc.get("compound_ids") or [], doc.get("compound_weights") or []))
    return table
