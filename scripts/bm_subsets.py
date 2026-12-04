"""
bm_subsets.py — Step 6.1 subsets built per bound molecule. New in v1.2.

The mechanism-of-action call, the weight, the ligand frequency, the covalent flag, the
peptide label and the residue-contact test all belong to one BOUND MOLECULE, identified by its
CCD code and its ``boundMoleculeId``. An entry can hold several of them: a 400 Da glue and a
900 Da bivalent compound, a peptide beside a small molecule, a covalent fragment beside a
non-covalent glue. The subsets are therefore built per bound molecule:

* ``assign_bound_molecules`` makes the long table, one row per (``pdb_id``, ``bm_id``), with the
  CCD code, the weight, the mechanism call and its basis, the flags and the subset or subsets
  the molecule belongs to (and the reason it belongs to none);
* ``build_subset_frames`` makes one frame per subset: an entry is in EVERY subset one of its
  bound molecules belongs to, once per subset, and each of those rows holds only the molecules
  of that subset. The bound-molecule-, entity- and CCD-keyed columns are cut to them, entities
  that touch only other molecules of the entry drop out, and the ``moa_*`` columns are derived
  again from those molecules' own results (``moa_bm_id`` and ``moa_ccd_code`` name the molecule
  the call rests on).

The rules are those of the entry-level Step 6.1 of v1.2, applied to the molecule:

``core``      the molecule has >= ``min_residues`` contact residues on >= 2 proteins and a
              ligand frequency <= ``freq_max``:
              150-600 Da -> small glues (every call); 600-1700 Da -> large glues (glue_like)
              or bivalent (bivalent_like, ambiguous), by the molecule's own call
``rescued``   the molecule fails the contact test, its entry has NO molecule that passes it
              (the entry-level triage of earlier versions), it is not covalent and it has a
              higher-order topology (150-600 Da only) or a strong single-residue contact
              (150-600 Da -> small glues; 600-1700 Da -> large glues / bivalent)
``covalent``  the molecule makes a covalent bond to a protein (interaction type in
              ``COVALENT_ITYPES``): molecular hook if its weight is
              150-1700 Da; it is never also a small, large or bivalent molecule
``peptide``   a peptide molecule goes to the peptide subset instead of the subsets it would
              otherwise be in; a core peptide needs no weight band (it is defined by chemistry)

A subset is a view of the same table: nothing here changes a molecule's own call.
"""
from __future__ import annotations

from collections import defaultdict
from typing import Any, Callable, Iterable, Mapping, Optional, Sequence

import pandas as pd

__all__ = [
    "SUBSET_NAMES", "BIVALENT_CALLS", "STRONG_PI_ITYPES", "STRONG_HBOND_ITYPES",
    "MIN_STRONG_HBONDS", "COVALENT_ITYPES", "is_covalent_itype", "bm_has_strong_contact",
    "covalent_bm_set", "assign_bound_molecules",
    "build_subset_frames", "format_assignment_report",
]

SUBSET_NAMES = ("small_glues", "large_glues", "bivalent", "mhook", "peptide")
BIVALENT_CALLS = ("bivalent_like", "ambiguous")

# the single-residue rescue vocabulary of Step 6.1 (kept equal to notebook_helpers')
STRONG_PI_ITYPES = frozenset({"aromatic", "FT", "ET", "OT", "CARBONPI", "DONORPI", "AMIDERING"})
STRONG_HBOND_ITYPES = frozenset({"hbond", "weak_hbond"})
MIN_STRONG_HBONDS = 2


def _surviving_bms(residue_counts: Mapping, min_residues: int) -> set:
    """Bound molecules with >= 2 protein entities contacting them with >= min_residues residues
    (the bound-molecule part of ``notebook_helpers.surviving_contacts``)."""
    per_bm: dict = defaultdict(dict)
    for key, count in (residue_counts or {}).items():
        entity_id, bm_id = str(key).split(" - ")
        per_bm[bm_id][entity_id] = count
    return {bm for bm, per_entity in per_bm.items()
            if sum(1 for c in per_entity.values() if c >= min_residues) >= 2}


# Interaction types that record a covalent protein-ligand bond. PDBe's bound-molecule
# interactions endpoint names exactly one: "covalent". It is held here as a set, and compared
# after lower-casing and mapping spaces and hyphens to underscores, so that a label that only
# differs in case or separator still matches and a second spelling can be added in one place.
#
# "covalent clash" is NOT in this set. The PDBe entry pages show that phrase, but the API
# returns "clash" / "vdw_clash" for those contacts and no covalent term (checked on 9c5v,
# ligand A1AUO, release 2026-11-18, where the website shows a covalent clash and the API
# reports none). A covalent clash on the website is a steric clash between atoms that are
# covalently bonded, which usually means a geometry problem in the deposited model, not a
# protein-ligand bond. Admitting it would route modelling errors into the hook subset.
# The Step 5.5 scan prints every interaction type containing "coval" that this set does not
# admit, so a genuinely new spelling in a later release shows up in the build.
COVALENT_ITYPES = frozenset({"covalent"})


def is_covalent_itype(itype) -> bool:
    """True if an interaction-type label records a covalent bond (see ``COVALENT_ITYPES``)."""
    key = str(itype).strip().lower().replace(" ", "_").replace("-", "_")
    return key in COVALENT_ITYPES


def covalent_bm_set(profile: Mapping | None) -> set:
    """Bound molecules of one ``bm_interaction_profile`` that make a covalent bond to a protein
    (any interaction type in ``COVALENT_ITYPES``, see ``is_covalent_itype``)."""
    out = set()
    for bm_id, data in (profile or {}).items():
        for counts in ((data or {}).get("by_entity") or {}).values():
            if any(is_covalent_itype(t) and (n or 0) > 0 for t, n in (counts or {}).items()):
                out.add(str(bm_id))
                break
    return out


def bm_has_strong_contact(bm_profile: Mapping | None, *, pi_itypes=STRONG_PI_ITYPES,
                          hbond_itypes=STRONG_HBOND_ITYPES,
                          min_hbonds: int = MIN_STRONG_HBONDS) -> bool:
    """True if one bound molecule's contacts include a pi-type interaction or at least
    ``min_hbonds`` hydrogen bonds with one entity (the strong single-residue contact)."""
    for counts in ((bm_profile or {}).get("by_entity") or {}).values():
        if any(counts.get(t, 0) > 0 for t in pi_itypes):
            return True
        if sum(counts.get(t, 0) for t in hbond_itypes) >= min_hbonds:
            return True
    return False


def _in_range(weight, band) -> bool:
    return weight is not None and not pd.isna(weight) and band[0] <= weight <= band[1]


def _evidence_text(evidence) -> str:
    if isinstance(evidence, (list, tuple)):
        return " | ".join(str(e) for e in evidence)
    return "" if evidence is None else str(evidence)


def assign_bound_molecules(
    df: pd.DataFrame, *,
    min_residues: int = 2,
    freq_max: float = 60,
    small_range=(150, 600),
    large_range=(600, 1700),
    mhook_range=(150, 1700),
    bivalent_calls: Sequence[str] = BIVALENT_CALLS,
    peptide_lookup: Optional[Mapping] = None,
    macrocycle_lookup: Optional[Mapping] = None,
    rescue_in_passing_entries: bool = False,
) -> pd.DataFrame:
    """One row per bound molecule of ``df`` (an entry frame, unpruned), with its subsets.

    Columns: ``pdb_id``, ``bm_id``, ``ccd_code``, ``weight``, ``frequency_in_pdb``,
    ``moa_call``, ``moa_basis``, ``moa_rule``, ``moa_evidence``, ``size_excluded``,
    ``two_site_contact``, ``is_entry_moa_bm`` (the molecule the ORIGINAL entry-level call rested
    on), ``covalent``, ``peptide``, ``n_peptide_bonds``, ``macrocycle``, ``max_ring_size``,
    ``passes_min_residues``, ``higher_order``, ``strong_single_residue``, ``entry_has_passing_bm``,
    ``stream`` (``core`` / ``rescued`` / ``covalent`` / ``None``), one boolean ``in_<subset>`` per
    subset, ``subsets`` (``;``-joined) and ``reason_none`` (why the molecule is in no subset).

    ``rescue_in_passing_entries`` (default False) lets a molecule that fails the contact test be
    rescued also when another molecule of its entry passes; earlier versions rescued only entries
    in which no molecule passed. The count of molecules this would add is always reported in the
    column ``rescue_candidate_in_passing_entry``.

    Without ``moa_per_bm`` (mechanism call skipped) a molecule above ``small_range`` is bivalent.
    """
    moa_on = "moa_per_bm" in df.columns
    rows = []
    for rec in df.to_dict("records"):
        pdb_id = rec["pdb_id"]
        bm_to_ccd = {str(b): str(c) for b, c in (rec.get("boundMoleculeIds_filtered") or {}).items()}
        residue_counts = rec.get("residueCounts") or {}
        passing = _surviving_bms(residue_counts, min_residues)
        profiles = {str(k): v for k, v in (rec.get("bm_interaction_profile") or {}).items()}
        covalent = covalent_bm_set(profiles)
        topology = {str(k): v for k, v in (rec.get("bridging_topology") or {}).items()}
        per_bm = {str(p.get("bm_id")): p for p in (rec.get("moa_per_bm") or [])} if moa_on else {}
        freq_map = rec.get("frequency_in_pdb") or {}
        weight_map = rec.get("valid_ligand_id_to_weight") or {}
        entry_moa_bm = rec.get("moa_bm_id") if moa_on else None
        entry_has_passing = bool(passing & set(bm_to_ccd)) if bm_to_ccd else bool(passing)

        # the molecules of the entry: those with a CCD code, plus any with a profile
        bm_ids = sorted(set(bm_to_ccd) | set(profiles) | set(per_bm), key=str)
        for bm in bm_ids:
            ccd = bm_to_ccd.get(bm) or (per_bm.get(bm) or {}).get("ccd_code") or None
            freq = freq_map.get(ccd) if ccd else None
            weight = weight_map.get(ccd) if ccd else None
            p = per_bm.get(bm) or {}
            if moa_on:
                call = p.get("moa_call") or "ambiguous"
                basis = p.get("moa_basis") or "no_ligand_atoms"
            else:
                call, basis = None, None
            size_excl = bool(p.get("size_excluded")) if p else None
            pep = bool(peptide_lookup and ccd in peptide_lookup["peptides"])
            n_pep = (peptide_lookup["bonds"].get(ccd) if peptide_lookup and ccd else None)
            mac = bool(macrocycle_lookup and ccd in macrocycle_lookup["macrocycles"])
            ring = (macrocycle_lookup["rings"].get(ccd) if macrocycle_lookup and ccd else None)

            res_ok = bm in passing
            cov = bm in covalent
            ho = str(topology.get(bm, "")).startswith("higher_order_")
            strong = bm_has_strong_contact(profiles.get(bm))
            f_ok = freq is not None and not pd.isna(freq) and freq <= freq_max
            in_small, in_large = _in_range(weight, small_range), _in_range(weight, large_range)
            in_hook = _in_range(weight, mhook_range)

            # which stream (if any) admits the molecule, before the peptide routing
            stream, wants = None, set()
            reason = None
            if not f_ok:
                reason = "ligand_frequency" if freq is not None and not pd.isna(freq) else "no_frequency"
            elif cov:
                stream = "covalent"
                if in_hook:
                    wants.add("mhook")
                else:
                    reason = "covalent_weight_outside_hook_range"
            elif res_ok:
                stream = "core"
                if in_small:
                    wants.add("small_glues")
                if in_large:
                    wants.add("large_glues")        # split by the molecule's call just below
                if not (in_small or in_large):
                    reason = "weight_outside_bands"
            else:
                rescue_ok = (strong or (ho and in_small))
                eligible_entry = (not entry_has_passing) or rescue_in_passing_entries
                if rescue_ok and (in_small or in_large):
                    if eligible_entry:
                        stream = "rescued"
                        if in_small:
                            wants.add("small_glues")
                        if in_large and strong:
                            wants.add("large_glues")
                    else:
                        reason = "below_min_residues_entry_has_passing_molecule"
                else:
                    reason = "below_min_residues"
            rescue_candidate_in_passing = bool(
                f_ok and not cov and not res_ok and entry_has_passing and strong and (in_small or in_large))

            # the large band is sorted by the molecule's own call
            if "large_glues" in wants:
                wants.discard("large_glues")
                if not moa_on:
                    wants.add("bivalent")
                elif size_excl:
                    reason = "size_excluded_in_large_band"       # weight and size label disagree
                elif call == "glue_like":
                    wants.add("large_glues")
                elif call in bivalent_calls:
                    wants.add("bivalent")
                else:                                            # pragma: no cover  (calls are 3-valued)
                    reason = "unrecognised_moa_call"

            # peptide molecules leave every other subset and go to the peptide subset: a core
            # peptide (it passes the contact test) needs no weight band; a rescued or covalent
            # one is a peptide only where it would have been in one of the other subsets
            if pep and f_ok and (res_ok or wants):
                wants = {"peptide"}
                reason = None
                if res_ok:
                    stream = "core"
            subsets = [s for s in SUBSET_NAMES if s in wants]
            if not subsets and reason is None:
                reason = "no_subset"
            rows.append({
                "pdb_id": pdb_id, "bm_id": bm, "ccd_code": ccd, "weight": weight,
                "frequency_in_pdb": freq,
                "moa_call": call, "moa_basis": basis, "moa_rule": p.get("rule"),
                "moa_evidence": _evidence_text(p.get("evidence")),
                "size_excluded": size_excl, "two_site_contact": p.get("two_site_contact"),
                "is_entry_moa_bm": (str(entry_moa_bm) == bm) if entry_moa_bm is not None else None,
                "covalent": cov, "peptide": pep, "n_peptide_bonds": n_pep,
                "macrocycle": mac, "max_ring_size": ring,
                "passes_min_residues": res_ok, "higher_order": ho,
                "strong_single_residue": strong, "entry_has_passing_bm": entry_has_passing,
                "rescue_candidate_in_passing_entry": rescue_candidate_in_passing,
                "stream": stream if subsets else None,
                **{f"in_{s}": (s in subsets) for s in SUBSET_NAMES},
                "subsets": ";".join(subsets),
                "reason_none": None if subsets else reason,
            })
    cols = ["pdb_id", "bm_id", "ccd_code", "weight", "frequency_in_pdb", "moa_call", "moa_basis",
            "moa_rule", "moa_evidence", "size_excluded", "two_site_contact", "is_entry_moa_bm",
            "covalent", "peptide", "n_peptide_bonds", "macrocycle", "max_ring_size",
            "passes_min_residues", "higher_order", "strong_single_residue", "entry_has_passing_bm",
            "rescue_candidate_in_passing_entry", "stream",
            *[f"in_{s}" for s in SUBSET_NAMES], "subsets", "reason_none"]
    return pd.DataFrame(rows, columns=cols)


def build_subset_frames(
    df: pd.DataFrame, table: pd.DataFrame, prune_row: Callable[..., Optional[dict]], *,
    min_residues: int = 2,
) -> dict:
    """The five subset frames from the assignment table.

    ``prune_row(row, min_residues, require_all_entities, only_bms=...)`` is the Step 6.1 row
    pruner (the notebook cell's ``_prune_row``, or ``notebook_helpers._prune_row``). Each
    subset row is the entry cut to the bound molecules the table assigns to that subset, once
    per entry and subset. Contact residues are counted at ``min_residues`` when every
    molecule of the row passes that test, and at 1 otherwise (rescued and covalent molecules
    do not need to), as the entry-level rescue and hook paths did.

    Added columns: ``subset`` (the subset name), ``subset_bm_ids`` and ``subset_ccd_codes``
    (parallel lists: the molecules the row holds), and ``subset_moa_calls`` (each molecule's own
    call, in the same order). A molecule the row cannot keep (it bridges fewer than two proteins
    even at one residue) is dropped from the row and counted in ``frames.attrs['n_lost']``.
    """
    by_entry: dict = defaultdict(lambda: defaultdict(list))
    info = {}
    for rec in table.itertuples(index=False):
        info[(rec.pdb_id, rec.bm_id)] = rec
        for s in SUBSET_NAMES:
            if getattr(rec, f"in_{s}"):
                by_entry[rec.pdb_id][s].append(rec.bm_id)
    out = {s: [] for s in SUBSET_NAMES}
    lost = 0
    records = {r["pdb_id"]: r for r in df.to_dict("records")}
    for pdb_id, per_subset in by_entry.items():
        row = records[pdb_id]
        for s, bms in per_subset.items():
            all_core = all(info[(pdb_id, b)].passes_min_residues for b in bms)
            pruned = prune_row(row, min_residues if all_core else 1, False, only_bms=set(bms))
            if pruned is None:
                lost += len(bms)
                continue
            kept = [b for b in sorted(bms, key=str) if b in set(pruned.get("boundMoleculeIds_filtered") or bms)]
            pruned = dict(pruned)
            pruned["subset"] = s
            pruned["subset_bm_ids"] = kept
            pruned["subset_ccd_codes"] = [info[(pdb_id, b)].ccd_code for b in kept]
            pruned["subset_moa_calls"] = [info[(pdb_id, b)].moa_call for b in kept]
            out[s].append(pruned)
    frames = {}
    extra = ["subset", "subset_bm_ids", "subset_ccd_codes", "subset_moa_calls"]
    for s, recs in out.items():
        cols = list(df.columns) + [c for c in extra if c not in df.columns]
        for rec in recs:                        # columns a row gained (e.g. moa_ccd_code on an old frame)
            cols += [c for c in rec if c not in cols]
        frame = pd.DataFrame(recs, columns=cols)
        frame = frame.astype({c: t for c, t in df.dtypes.to_dict().items() if c in frame.columns},
                             errors="ignore") if len(frame) else frame
        frames[s] = frame.reset_index(drop=True)
    frames_attrs = {"n_lost": lost}
    for fr in frames.values():
        fr.attrs.update(frames_attrs)
    return frames


def format_assignment_report(table: pd.DataFrame, frames: Optional[Mapping] = None) -> str:
    """A plain-text summary of the assignment table (and the frames, when given)."""
    n = len(table)
    lines = [f"Bound molecules assigned: {n:,} in {table['pdb_id'].nunique():,} entries"]
    for s in SUBSET_NAMES:
        m = table[f"in_{s}"]
        lines.append(f"  {s:<12}{int(m.sum()):>8,} molecules in {table.loc[m, 'pdb_id'].nunique():>7,} entries"
                     + (f"  -> {len(frames[s]):,} rows" if frames is not None and s in frames else ""))
    in_none = table["subsets"] == ""
    lines.append(f"  in no subset{int(in_none.sum()):>8,} molecules")
    for reason, k in table.loc[in_none, "reason_none"].value_counts().items():
        lines.append(f"      {reason:<52}{k:>8,}")
    multi = table[table["subsets"].str.contains(";")]
    if len(multi):
        lines.append(f"  molecules in more than one subset: {len(multi):,} (expected: only a molecule of exactly 600 Da)")
    per_entry = table[table["subsets"] != ""].groupby("pdb_id")["subsets"].agg(
        lambda x: frozenset(s for v in x for s in v.split(";")))
    mixed = per_entry[per_entry.map(len) > 1]
    lines.append(f"  entries in more than one subset: {len(mixed):,}")
    for combo, k in mixed.map(lambda f: " + ".join(s for s in SUBSET_NAMES if s in f)).value_counts().head(12).items():
        lines.append(f"      {combo:<52}{k:>8,}")
    cand = int(table["rescue_candidate_in_passing_entry"].sum())
    lines.append(f"  strong-contact molecules not rescued because another molecule of their entry passes "
                 f"the contact test: {cand:,}")
    if frames is not None and frames[next(iter(frames))].attrs.get("n_lost"):
        lines.append(f"  molecules dropped when pruning rows: {frames[next(iter(frames))].attrs['n_lost']}")
    return "\n".join(lines)
