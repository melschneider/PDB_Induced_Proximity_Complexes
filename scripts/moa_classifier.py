"""
moa_classifier.py — mechanism-of-action call: molecular glue vs bivalent.

THE QUESTION
------------
A *bivalent* molecule (PROTAC-like) has two binding moieties joined by a
linker; each moiety sits in its own protein and the linker engages neither
(or only incidentally). A *molecular glue* is one moiety in one protein that
presents a surface to the second protein. Molecular weight cannot tell these
apart — a large glue and a compact bivalent molecule overlap — so this module
looks at the ligand itself: **which ligand atoms does each protein touch?**

THE RULE IN ONE PARAGRAPH
-------------------------
Take the two proteins that touch the most ligand atoms and compare the atom
sets they touch. If they touch the *same* atoms, or atoms that are *neighbours*
on the molecule, the proteins share one face of the ligand: glue-like. If each
protein touches its own separate patch, the two patches are many bonds apart,
and any atoms touched by both lie in the stretch between them (the linker),
the ligand has two ends: bivalent-like. Everything else is decided by weaker,
secondary evidence, or reported as ambiguous.

One refinement (rule B2): a bivalent molecule whose second protein also grazes one or
two atoms of the first protein's patch, a contact that exists only because the two
proteins are brought together, is not made ambiguous by that graze. B2 accepts up to
``MAX_STRAY_SHARED`` shared atoms (at most ``STRAY_SHARED_MAX_FRAC`` of the smaller
patch), wherever on the molecule they are, as long as the patches are still separated
by a linker. ``MAX_STRAY_SHARED = 0`` restores the stricter v1.2.0 rule.

A second refinement (rule B3, with a narrower G3): the shortest bond path between the
two patches is decided by a single pair of atoms, so one graze at a junction used to
make two otherwise well separated patches 'neighbours' (G3). A side's CORE is its own
atoms at least ``SEPARATED_MIN_BONDS`` bonds from the other side's own patch. G3 now
fires only if one side has fewer than ``MIN_CORE_ATOMS`` core atoms; if both sides have
that many and the patches nevertheless touch within three bonds, B3 calls it
bivalent-like (with B2's limits on shared atoms). ``MIN_CORE_ATOMS = None`` restores the
v1.2.0 G3 and switches B3 off.

THE CALLS
---------
``MOA_CALLS`` — the three values of ``moa_call``: ``glue_like``, ``bivalent_like``,
``ambiguous``. Every bound molecule and every entry gets one, whatever its size.
``MOA_BASES`` — the four values of ``moa_basis``, which say *why* a call was
made (or not) and are as important as the call.
``SIZE_FLAG`` — ``size_excluded_bivalency``: a true/false column beside the call,
not a value of it. It says the bridging compound is below the size at which two
binding moieties and a linker fit (``SIZE_EXCLUSION_CEILING``, 600 Da by default;
a parameter of ``add_moa_calls``). It does not change the call; comparing the two
is a validation (a flagged compound should be ``glue_like``).

THE RULES
---------
``GEOMETRY_RULES``   G1-G3 (glue-like) and B1-B3 (bivalent-like), decided from the
                     contacted ligand atoms and the bond graph.
``SECONDARY_CRITERIA``  five weaker criteria that vote only when geometry
                     cannot decide; a call needs a lead of two votes.
``describe_rules()`` prints all of them from the declared constants, so the
                     documentation cannot drift from the code.

Thresholds are *declared*, not fitted: there are too few independent labelled
systems to fit anything without overfitting. The rule is meant to be scored
against curated labels (external_validation.ipynb, section 7), not tuned on
them.

DATA
----
Per-atom contacts come from the PDBe ``bound_molecule_interactions`` endpoint
(``begin["atom_names"]`` is the list of ligand atoms a residue touches),
collected per protein entity in ``by_entity_ligand_atoms``. Topological
distance needs a molecular graph whose atoms carry CCD atom *names*; a SMILES
string has none, so the bond graph is fetched from the PDBe CCD atoms/bonds
endpoints once per compound and cached. Without a graph the rules that need
distances cannot be evaluated and the entry falls through to the secondary
criteria.

Not implemented: per-side ligand SASA from coordinates. The enclosure criterion
(contacting residues per engaged ligand atom) carries part of that signal
without any coordinate dependency.

No network calls except the optional CCD graph fetch.
"""

from __future__ import annotations

import pickle
import time
from collections import deque
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Iterable, Mapping, Sequence

import pandas as pd

__all__ = [
    "SIZE_FLAG",
    "MOA_CALLS",
    "MOA_BASES",
    "SIZE_EXCLUSION_CEILING",
    "MIN_END_ATOMS",
    "SAME_ATOMS_FRAC",
    "MINOR_OVERLAP_FRAC",
    "MAX_STRAY_SHARED",
    "MIN_CORE_ATOMS",
    "STRAY_SHARED_MAX_FRAC",
    "NEIGHBOUR_MAX_BONDS",
    "SEPARATED_MIN_BONDS",
    "POLAR_RESIDUES",
    "HYDROPHOBIC_RESIDUES",
    "HBOND_TYPES",
    "HYDROPHOBIC_TYPES",
    "GeometryRule",
    "MoACriterion",
    "GEOMETRY_RULES",
    "SECONDARY_CRITERIA",
    "describe_rules",
    "bm_descriptors",
    "classify_descriptors",
    "classify_row",
    "summarise_per_bm",
    "restrict_moa",
    "add_moa_calls",
    "validate_against_labels",
    "format_moa_report",
    "CCD_ATOMS_URL",
    "CCD_BONDS_URL",
    "build_ccd_graph",
    "fetch_ccd_graphs",
    "graph_distance",
    "load_graph_cache",
    "save_graph_cache",
]


# ---------------------------------------------------------------------------
# The vocabulary
# ---------------------------------------------------------------------------

#: Name of the true/false column that records the size criterion. It is NOT a value
#: of ``moa_call``: the contact call is made for every molecule, and the flag is
#: kept beside it so the two can be compared.
SIZE_FLAG = "size_excluded_bivalency"

MOA_CALLS: dict[str, str] = {
    "glue_like": (
        "the two proteins touch the same ligand atoms, or neighbouring ones: "
        "one face of the ligand is shared"
    ),
    "bivalent_like": (
        "each protein touches its own, separated patch of the ligand; atoms "
        "touched by both (if any) lie in the stretch between the patches"
    ),
    "ambiguous": (
        "the contacts do not settle it, or the atom-level contacts needed to "
        "ask the question are missing for this entry (see moa_basis)"
    ),
}

MOA_BASES: dict[str, str] = {
    "atom_geometry": "decided by rule G1, G2, G3, B1, B2 or B3 on the contacted ligand atoms",
    "secondary_evidence": (
        "geometry was inconclusive; the secondary criteria agreed by a margin "
        "of two votes"
    ),
    "inconclusive": (
        "contacts of both proteins are known, but neither the geometry rules "
        "nor the secondary criteria decide"
    ),
    "no_ligand_atoms": (
        "fewer than two proteins have recorded ligand-atom contacts, so the "
        "question cannot be asked for this entry"
    ),
}

#: Below this (Da) a compound is flagged ``size_excluded_bivalency``: it cannot
#: hold two binding moieties plus a linker. A prior from the chemistry of
#: bifunctional molecules, not a fitted value; the smallest known bivalent PROTAC
#: is roughly 650 Da, so 600 Da leaves a margin. The flag does not change the
#: contact call. This is only the DEFAULT: the pipeline passes its own
#: `MOA_SIZE_EXCLUSION_DA` setting to `add_moa_calls(size_ceiling=...)`.
SIZE_EXCLUSION_CEILING = 600

# --- declared thresholds of the geometry rules ------------------------------
#: Ligand atoms only one protein touches that a side needs before it counts as
#: a binding moiety of its own. One or two exclusive atoms is a graze.
MIN_END_ATOMS = 3
#: Share of the smaller contact patch that the other protein also touches, at
#: or above which the proteins are using the same face of the ligand (G2).
SAME_ATOMS_FRAC = 0.5
#: Largest share of the smaller patch that may be shared for the patches to
#: count as separate (B1). Overlap beyond this is not a linker contact.
MINOR_OVERLAP_FRAC = 0.2
#: Bonds between the two proteins' own patches at or below which the patches
#: are neighbours (G3): directly bonded, or one atom apart. Only if, in addition,
#: one side has fewer than ``MIN_CORE_ATOMS`` core atoms.
NEIGHBOUR_MAX_BONDS = 2
#: Shared atoms rules B2 and B3 tolerate: contacts of the second protein on atoms the
#: first protein's patch already holds, which exist because the two proteins are
#: brought together and say nothing about a third binding moiety. 0 switches B2 off
#: (B3 then tolerates none).
MAX_STRAY_SHARED = 3
#: Largest share of the smaller patch those stray atoms may make up (B2). Looser
#: than ``MINOR_OVERLAP_FRAC`` because on a small patch two atoms are already a third.
STRAY_SHARED_MAX_FRAC = 0.35
#: Bonds between the two proteins' own patches at or above which they are
#: separated by a linker (B1). Four bonds is about the shortest linker that can
#: carry two binding moieties into two different pockets.
SEPARATED_MIN_BONDS = 4
#: Core atoms each side needs for the patches to count as two separated moieties
#: even though one pair of atoms touches within ``NEIGHBOUR_MAX_BONDS`` (G3 narrowed,
#: B3). A side's core is its own atoms at least ``SEPARATED_MIN_BONDS`` bonds from the
#: other side's own patch. Declared, not fitted; deliberately larger than
#: ``MIN_END_ATOMS``, which only separates a moiety from a graze, because here the
#: two patches already touch and the question is whether the rest is a real moiety.
#: ``None`` restores the v1.2.0 G3 and switches B3 off.
MIN_CORE_ATOMS = 6

# --- two-site contact (a measurement beside the call, not a rule of it) -----------------
#: A protein side that touches the ligand in two places far apart in bonds, one of them
#: next to the partner's patch: a pocket-bound end ("anchor") plus a stretch at the
#: junction. The FAR group are that side's atoms at least ``ANCHOR_FAR_BONDS`` bonds from
#: the partner's patch (shared atoms are at distance 0, so they are never far); the NEAR
#: group is the rest of its patch; the GAP is the shortest bond path between the two.
ANCHOR_FAR_BONDS = 4
#: ``two_site_contact`` is True for a side with at least this many FAR atoms ...
MIN_ANCHOR_ATOMS = 10
#: ... at least this many NEAR atoms ...
MIN_ANCHOR_NEAR_ATOMS = 2
#: ... and at least this many bonds between the two groups. Declared before it was
#: looked at on labelled compounds, and not fitted to them: bivalent glues and PROTACs
#: overlap in the gap, so the flag says "two separated places of contact", not "glue".
#: ``MIN_ANCHOR_ATOMS = None`` switches the flag off (the descriptors remain).
MIN_ANCHOR_GAP = 6

#: Residue polarity for the (weak) per-side composition descriptor.
POLAR_RESIDUES = frozenset({
    "ARG", "ASN", "ASP", "GLN", "GLU", "HIS", "LYS", "SER", "THR", "TYR",
    "CYS", "TRP",
})
HYDROPHOBIC_RESIDUES = frozenset({
    "ALA", "VAL", "LEU", "ILE", "MET", "PHE", "PRO", "GLY",
})

#: Interaction-type groupings, matching notebook_helpers' vocabulary.
HBOND_TYPES = frozenset({"hbond", "weak_hbond"})
HYDROPHOBIC_TYPES = frozenset({"hydrophobic", "vdw", "vdw_clash", "proximal"})

#: Engaged heavy atoms a side needs before its residues-per-atom ratio means
#: anything. Below it the ratio is dominated by its denominator.
MIN_ATOMS_FOR_ENCLOSURE = 4


# ---------------------------------------------------------------------------
# CCD bond graph — needed because a SMILES has no atom names
# ---------------------------------------------------------------------------

CCD_ATOMS_URL = "https://www.ebi.ac.uk/pdbe/api/pdb/compound/atoms/{ccd}"
CCD_BONDS_URL = "https://www.ebi.ac.uk/pdbe/api/pdb/compound/bonds/{ccd}"


#: Atom names that start with H but are not hydrogen (Hg, Ho, Hf, He).
_NON_HYDROGEN_H_NAMES = frozenset({"HG", "HO", "HF", "HE", "HS"})


def strip_hydrogens(graph: Mapping[str, set[str]]) -> dict[str, set[str]]:
    """
    Drop hydrogens from a bond graph that still contains them.

    The live PDBe atom records did not carry an element that
    ``build_ccd_graph`` recognised, so v1.2 graphs held every hydrogen: the
    "heavy atom" count was the total atom count (CLA 137, DGD 162, CDL 256) and
    the engaged fractions of the secondary criteria were roughly halved. Paths
    between heavy atoms never run through a hydrogen, so the geometry rules
    were unaffected; the denominators were not.

    An atom is taken to be a hydrogen when its name starts with H (CCD names
    are H, H1, HN1, HAA1, HO12, ...), it is not a metal name, and it has at
    most one bond. The test is applied to cached graphs on every load, so no
    cache needs to be rebuilt.
    """
    drop = {a for a, nb in graph.items()
            if str(a).upper().startswith("H")
            and str(a).upper() not in _NON_HYDROGEN_H_NAMES
            and len(nb) <= 1}
    if not drop:
        return {a: set(nb) for a, nb in graph.items()}
    return {a: {b for b in nb if b not in drop}
            for a, nb in graph.items() if a not in drop}


def build_ccd_graph(atoms_payload: Any, bonds_payload: Any,
                    ccd: str) -> dict[str, set[str]]:
    """
    ``{atom_name: {bonded atom_name, ...}}`` for one compound, heavy atoms only.

    Hydrogens are dropped: the contact records name heavy atoms, and keeping H
    would inflate every path length by nothing useful.

    Returns ``{}`` for an unusable payload, which the caller distinguishes from
    a genuine absence by the accompanying status.
    """
    key = str(ccd).upper()

    heavy: set[str] = set()
    atoms = (atoms_payload or {}).get(key) if isinstance(atoms_payload, dict) else None
    for rec in atoms or []:
        if not isinstance(rec, dict):
            continue
        name = str(rec.get("atom_id") or rec.get("name") or "").strip()
        element = str(rec.get("element") or rec.get("type_symbol") or "").strip().upper()
        if name and element not in ("H", "D"):
            heavy.add(name)

    graph: dict[str, set[str]] = {a: set() for a in heavy}
    bonds = (bonds_payload or {}).get(key) if isinstance(bonds_payload, dict) else None
    for rec in bonds or []:
        if not isinstance(rec, dict):
            continue
        a = str(rec.get("atom_id_1") or rec.get("atom_1") or "").strip()
        b = str(rec.get("atom_id_2") or rec.get("atom_2") or "").strip()
        if not a or not b:
            continue
        if heavy and (a not in heavy or b not in heavy):
            continue          # a bond to hydrogen
        graph.setdefault(a, set()).add(b)
        graph.setdefault(b, set()).add(a)

    graph = strip_hydrogens(graph)     # also when the payload names no element
    # A graph with atoms but no bonds is unusable for distances.
    return graph if any(graph.values()) else {}


def graph_distance(graph: Mapping[str, set[str]],
                   source: Iterable[str],
                   target: Iterable[str]) -> tuple[int | None, list[str] | None]:
    """
    Shortest bond-path length between two atom sets, and one shortest path.

    Multi-source BFS from ``source``. Returns ``(None, None)`` when either set
    is empty, absent from the graph, or no path exists — a disconnected
    multi-component bound molecule is a real case, not an error.

    The path is returned because the linker criterion needs its interior atoms:
    a genuine linker is the stretch between the two engaged ends that engages
    neither.
    """
    src = {a for a in source if a in graph}
    tgt = {a for a in target if a in graph}
    if not src or not tgt:
        return None, None
    if src & tgt:
        return 0, []

    prev: dict[str, str | None] = {a: None for a in src}
    q = deque(src)
    while q:
        cur = q.popleft()
        for nxt in graph.get(cur, ()):  # noqa: SIM118
            if nxt in prev:
                continue
            prev[nxt] = cur
            if nxt in tgt:
                path, node = [], nxt
                while node is not None:
                    path.append(node)
                    node = prev[node]
                path.reverse()
                return len(path) - 1, path
            q.append(nxt)
    return None, None


@dataclass
class GraphCacheEntry:
    graph: dict[str, set[str]]
    status: str
    build_id: str | None = None
    fetched_at: float = 0.0


def load_graph_cache(path: str | Path) -> dict[str, GraphCacheEntry]:
    """Load the CCD graph cache, or return an empty one."""
    p = Path(path)
    if not p.exists():
        return {}
    try:
        with open(p, "rb") as fh:
            data = pickle.load(fh)
    except Exception:
        return {}
    if not isinstance(data, dict):
        return {}
    out: dict[str, GraphCacheEntry] = {}
    for k, v in data.items():
        if isinstance(v, GraphCacheEntry):
            out[str(k).upper()] = v
        elif isinstance(v, dict) and "graph" in v:
            out[str(k).upper()] = GraphCacheEntry(**v)
    return out


def save_graph_cache(cache: Mapping[str, GraphCacheEntry],
                     path: str | Path) -> None:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(p.suffix + ".tmp")
    with open(tmp, "wb") as fh:
        pickle.dump(dict(cache), fh)
    tmp.replace(p)


def fetch_ccd_graphs(
    ccd_codes: Sequence[str],
    cache: dict[str, GraphCacheEntry] | None = None,
    build_id: str | None = None,
    session=None,
    max_workers: int = 8,
    timeout: int = 60,
    progress: bool = True,
) -> tuple[dict[str, dict[str, set[str]]], dict]:
    """
    Fetch the heavy-atom bond graph for each CCD. Two calls per compound,
    cached, status-aware.

    Compound-level and therefore cheap: a build has a few thousand unique
    bridging CCDs against ten thousand entries, and the cache makes a re-run
    free.

    A failure yields no graph for that compound, so the graph-based criteria
    abstain for it — they do not silently score it as unseparated, which would
    push every affected compound toward `glue_like`.
    """
    from concurrent.futures import ThreadPoolExecutor, as_completed
    try:
        import requests
        from requests.adapters import HTTPAdapter
        from urllib3.util.retry import Retry
    except ImportError as exc:                         # pragma: no cover
        raise ImportError("fetch_ccd_graphs needs requests") from exc

    codes = [str(c).upper() for c in dict.fromkeys(ccd_codes) if c]
    graphs: dict[str, dict[str, set[str]]] = {}
    status: dict[str, str] = {}

    todo = []
    n_cached = 0
    for ccd in codes:
        prev = (cache or {}).get(ccd)
        if prev is not None and prev.status in ("ok", "not_found"):
            graphs[ccd] = strip_hydrogens(prev.graph) if prev.graph else prev.graph
            status[ccd] = prev.status
            n_cached += 1
        else:
            todo.append(ccd)

    own = session is None
    if todo and session is None:
        session = requests.Session()
        retry = Retry(total=7, backoff_factor=1.0,
                      status_forcelist=[429, 500, 502, 503, 504],
                      allowed_methods=frozenset(["GET"]),
                      respect_retry_after_header=True)
        session.mount("https://", HTTPAdapter(max_retries=retry, pool_maxsize=32))

    def _one(ccd):
        try:
            ra = session.get(CCD_ATOMS_URL.format(ccd=ccd), timeout=timeout)
            rb = session.get(CCD_BONDS_URL.format(ccd=ccd), timeout=timeout)
            if ra.status_code == 404 or rb.status_code == 404:
                return ccd, {}, "not_found"
            ra.raise_for_status()
            rb.raise_for_status()
            g = build_ccd_graph(ra.json(), rb.json(), ccd)
            return ccd, g, ("ok" if g else "not_found")
        except Exception:
            return ccd, {}, "error"

    if progress:
        print(f"  CCD bond graphs: {len(codes):,} compounds "
              f"({n_cached:,} cached, {len(todo):,} to fetch)")
    if todo:
        with ThreadPoolExecutor(max_workers=max_workers) as pool:
            futures = [pool.submit(_one, c) for c in todo]
            for fut in as_completed(futures):
                ccd, g, st = fut.result()
                graphs[ccd] = g
                status[ccd] = st
                if cache is not None and st in ("ok", "not_found"):
                    cache[ccd] = GraphCacheEntry(graph=g, status=st,
                                                 build_id=build_id,
                                                 fetched_at=time.time())
    if own and session is not None:
        try:
            session.close()
        except Exception:                              # pragma: no cover
            pass

    report = {
        "n_ccd": len(codes),
        "n_ok": sum(1 for s in status.values() if s == "ok"),
        "n_not_found": sum(1 for s in status.values() if s == "not_found"),
        "n_error": sum(1 for s in status.values() if s == "error"),
        "n_from_cache": n_cached,
    }
    if progress:
        print(f"    graphs: {report['n_ok']:,} ok, "
              f"{report['n_not_found']:,} absent, {report['n_error']:,} failed")
    return graphs, report


# ---------------------------------------------------------------------------
# Descriptors
# ---------------------------------------------------------------------------

def _polar_fraction(residues: Sequence[Mapping]) -> float | None:
    """Polar share of the contacting residues on one side."""
    codes = [str(r.get("chem_comp_id", "")).upper()
             for r in residues or [] if isinstance(r, dict)]
    scored = [c for c in codes if c in POLAR_RESIDUES or c in HYDROPHOBIC_RESIDUES]
    if not scored:
        return None
    return sum(1 for c in scored if c in POLAR_RESIDUES) / len(scored)


def _type_counts(counts: Mapping[str, int], group: frozenset) -> int:
    return sum(int(v or 0) for k, v in (counts or {}).items() if k in group)


def _asymmetry(a: float | None, b: float | None) -> float | None:
    """|a-b| / (a+b): 0 for equal sides, 1 when one side has everything."""
    if a is None or b is None:
        return None
    total = a + b
    if total <= 0:
        return None
    return abs(a - b) / total


def _distances_from(graph: Mapping[str, set[str]],
                    sources: Iterable[str]) -> dict[str, int]:
    """Bond distance from the nearest source atom to every reachable atom."""
    dist = {a: 0 for a in sources if a in graph}
    queue = deque(dist)
    while queue:
        cur = queue.popleft()
        for nxt in graph.get(cur, ()):  # noqa: SIM118
            if nxt not in dist:
                dist[nxt] = dist[cur] + 1
                queue.append(nxt)
    return dist


def anchor_split(graph: Mapping[str, set[str]], mine: Iterable[str],
                 other: Iterable[str]) -> tuple[int, int, int | None]:
    """One protein side's patch against the partner's patch.

    Returns ``(n_far, n_near, gap)``: how many of ``mine`` lie at least
    ``ANCHOR_FAR_BONDS`` bonds from ``other`` (an atom in another component counts as
    far), how many do not, and the shortest bond path between those two groups
    (``None`` if either group is empty or they are not connected).
    """
    mine = {a for a in mine if a in graph}
    other = {a for a in other if a in graph}
    if not mine or not other:
        return 0, 0, None
    d_other = _distances_from(graph, other)
    far = {a for a in mine if d_other.get(a, ANCHOR_FAR_BONDS) >= ANCHOR_FAR_BONDS}
    near = mine - far
    if not far or not near:
        return len(far), len(near), None
    d_near = _distances_from(graph, near)
    reach = [d_near[a] for a in far if a in d_near]
    return len(far), len(near), (min(reach) if reach else None)


def _two_site(n_far: int, n_near: int, gap: int | None) -> bool | None:
    if MIN_ANCHOR_ATOMS is None:
        return None
    return bool(n_far >= MIN_ANCHOR_ATOMS and n_near >= MIN_ANCHOR_NEAR_ATOMS
                and gap is not None and gap >= MIN_ANCHOR_GAP)


def bm_descriptors(
    profile: Mapping,
    *,
    heavy_atoms: int | None = None,
    ccd_graph: Mapping[str, set[str]] | None = None,
    residue_counts: Mapping[str, int] | None = None,
    bm_id: str | None = None,
) -> dict[str, Any]:
    """
    Descriptors of one bound molecule, for the two proteins touching the most
    ligand atoms ("side A" and "side B").

    ``profile`` is one value of ``bm_interaction_profile``:
    ``{"by_entity", "by_entity_residues", "by_entity_ligand_atoms"}``.

    Complexes with more than two contacting proteins are reduced to the two
    sides touching the most ligand atoms, because the question is about two
    ends of the ligand; ``n_sides`` records how many there were.

    Every descriptor is ``None`` when its input is absent. Nothing is defaulted
    to a neutral value: a missing descriptor makes a rule abstain, it never
    votes.

    Atom-set descriptors (A, B = atoms each side touches; S = A and B;
    own patch = atoms only that side touches):

    ``n_atoms_a/b``        atoms each side touches
    ``n_shared``           atoms both sides touch
    ``shared_frac``        n_shared / the smaller of n_atoms_a, n_atoms_b
    ``n_excl_a/b``         atoms only side A / only side B touches
    ``end_separation``     bonds between the two own patches (None without a
                           bond graph, or if either own patch is empty)
    ``shared_on_connection``  True when every shared atom lies on a shortest
                           bond path between the two own patches, i.e. the
                           overlap sits in the stretch between the ends
    ``n_core_a/b``         own atoms at least ``SEPARATED_MIN_BONDS`` bonds from
                           the other side's own patch (atoms in a different
                           component count as far); None without a bond graph
    ``linker_free_frac``   share of the atoms on one connecting path that
                           neither protein touches
    ``anchor_side``        "a" or "b": the side with the clearest two-site contact
                           (one meeting the thresholds first, else the larger FAR group)
    ``anchor_far_atoms``   atoms of that side's patch at least ``ANCHOR_FAR_BONDS``
                           bonds from the partner's patch
    ``anchor_near_atoms``  the rest of that side's patch
    ``anchor_gap``         bonds between the two groups
    ``two_site_contact``   True when FAR >= ``MIN_ANCHOR_ATOMS``, NEAR >=
                           ``MIN_ANCHOR_NEAR_ATOMS`` and GAP >= ``MIN_ANCHOR_GAP``.
                           A measurement beside the call: it does not change it, and it
                           does not separate a bivalent glue from a PROTAC.
                           None without a bond graph.
    """
    by_atoms = dict((profile or {}).get("by_entity_ligand_atoms") or {})
    by_entity = dict((profile or {}).get("by_entity") or {})
    by_res = dict((profile or {}).get("by_entity_residues") or {})

    atom_sets = {str(e): {str(a) for a in (v or [])}
                 for e, v in by_atoms.items() if v}
    d: dict[str, Any] = {
        "bm_id": bm_id,
        "n_sides": len(atom_sets) or len(by_entity),
        "has_two_sides": len(atom_sets) >= 2,
        "heavy_atoms": heavy_atoms,
    }
    if len(atom_sets) < 2:
        return d

    a_ent, b_ent = sorted(atom_sets, key=lambda e: (-len(atom_sets[e]), e))[:2]
    A, B = atom_sets[a_ent], atom_sets[b_ent]
    shared, own_a, own_b = A & B, A - B, B - A
    smaller = min(len(A), len(B))
    d.update({
        "entity_a": a_ent,
        "entity_b": b_ent,
        "n_atoms_a": len(A),
        "n_atoms_b": len(B),
        "n_shared": len(shared),
        "shared_frac": len(shared) / smaller,
        "jaccard": len(shared) / len(A | B),
        "n_excl_a": len(own_a),
        "n_excl_b": len(own_b),
        "end_separation": None,
        "shared_on_connection": None,
        "n_core_a": None,
        "n_core_b": None,
        "linker_free_frac": None,
        "anchor_side": None,
        "anchor_far_atoms": None,
        "anchor_near_atoms": None,
        "anchor_gap": None,
        "two_site_contact": None,
    })

    # --- how much of the molecule each side engages ------------------------
    if heavy_atoms and heavy_atoms > 0:
        fa, fb = len(A) / heavy_atoms, len(B) / heavy_atoms
        d.update(engaged_frac_a=fa, engaged_frac_b=fb,
                 engaged_frac_min=min(fa, fb),
                 engaged_asymmetry=_asymmetry(fa, fb))
    else:
        d.update(engaged_frac_a=None, engaged_frac_b=None,
                 engaged_frac_min=None,
                 engaged_asymmetry=_asymmetry(len(A), len(B)))

    # --- distance between the two own patches, from the bond graph ---------
    if own_a and own_b and ccd_graph:
        from_a = _distances_from(ccd_graph, own_a)
        reach = [from_a[x] for x in own_b if x in from_a]
        if reach:
            sep = min(reach)
            from_b = _distances_from(ccd_graph, own_b)
            d["end_separation"] = sep
            d["shared_on_connection"] = all(
                s in from_a and s in from_b and from_a[s] + from_b[s] == sep
                for s in shared)
            d["n_core_a"] = sum(1 for x in own_a
                                if from_b.get(x, SEPARATED_MIN_BONDS) >= SEPARATED_MIN_BONDS)
            d["n_core_b"] = sum(1 for x in own_b
                                if from_a.get(x, SEPARATED_MIN_BONDS) >= SEPARATED_MIN_BONDS)
            _, path = graph_distance(ccd_graph, own_a, own_b)
            if path and len(path) > 2:
                interior = path[1:-1]
                free = [x for x in interior if x not in (A | B)]
                d["linker_free_frac"] = len(free) / len(interior)
            else:
                d["linker_free_frac"] = 0.0

    # --- two separated places of contact on one side -----------------------
    if ccd_graph:
        sides = []
        for side, mine, other in (("a", A, B), ("b", B, A)):
            n_far, n_near, gap = anchor_split(ccd_graph, mine, other)
            sides.append((side, n_far, n_near, gap, _two_site(n_far, n_near, gap)))
        side, n_far, n_near, gap, flag = max(
            sides, key=lambda t: (bool(t[4]), t[1], t[3] if t[3] is not None else -1,
                                  t[0] == "a"))
        d.update(anchor_side=side, anchor_far_atoms=n_far, anchor_near_atoms=n_near,
                 anchor_gap=gap, two_site_contact=flag)

    # --- contact character of each side (secondary evidence) ---------------
    for side, ent in (("a", a_ent), ("b", b_ent)):
        counts = by_entity.get(ent)
        residues = by_res.get(ent)
        d[f"n_hbond_{side}"] = _type_counts(counts, HBOND_TYPES) if counts else None
        d[f"polar_frac_{side}"] = _polar_fraction(residues) if residues else None
        d[f"n_residues_{side}"] = len(residues) if residues else None
        if residue_counts and bm_id is not None:
            d[f"n_residues_{side}"] = residue_counts.get(
                f"{ent} - {bm_id}", d[f"n_residues_{side}"])
    d["hbond_asymmetry"] = _asymmetry(d["n_hbond_a"], d["n_hbond_b"])

    # Enclosure proxy: a pocket wraps a ligand, so many residues contact few
    # ligand atoms; a surface patch is the reverse. Below
    # MIN_ATOMS_FOR_ENCLOSURE engaged atoms the ratio is dominated by its
    # denominator, so it is not interpreted.
    cpa = (d["n_residues_a"] / len(A)) if d["n_residues_a"] else None
    cpb = (d["n_residues_b"] / len(B)) if d["n_residues_b"] else None
    d["contacts_per_atom_min"] = (min(cpa, cpb) if cpa is not None
                                  and cpb is not None else None)
    d["enclosure_interpretable"] = smaller >= MIN_ATOMS_FOR_ENCLOSURE
    return d


# ---------------------------------------------------------------------------
# The rules
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class GeometryRule:
    """One rule of the atom-geometry stage. ``test`` returns True (the rule
    fires), False (it does not) or None (a descriptor it needs is missing)."""
    code: str
    name: str
    call: str                     # "glue_like" | "bivalent_like"
    statement: str
    test: Callable[[Mapping[str, Any]], bool | None]


def _own_atoms_min(d: Mapping[str, Any]) -> int | None:
    a, b = d.get("n_excl_a"), d.get("n_excl_b")
    return None if a is None or b is None else min(a, b)


def _g1(d):
    m = _own_atoms_min(d)
    return None if m is None else m < MIN_END_ATOMS


def _g2(d):
    f = d.get("shared_frac")
    return None if f is None else f >= SAME_ATOMS_FRAC


def _cores_on():
    return MIN_CORE_ATOMS is not None and MIN_CORE_ATOMS > 0


def _core_min(d):
    a, b = d.get("n_core_a"), d.get("n_core_b")
    return None if a is None or b is None else min(a, b)


def _g3(d):
    s = d.get("end_separation")
    if s is None:
        return None
    if s > NEIGHBOUR_MAX_BONDS:
        return False
    if not _cores_on():
        return True                       # the v1.2.0 rule
    c = _core_min(d)
    return None if c is None else c < MIN_CORE_ATOMS


def _b1(d):
    m, f = _own_atoms_min(d), d.get("shared_frac")
    if m is None or f is None:
        return None
    if m < MIN_END_ATOMS or f > MINOR_OVERLAP_FRAC:
        return False                      # settled without the bond graph
    sep, on_path = d.get("end_separation"), d.get("shared_on_connection")
    if sep is None or on_path is None:
        return None                       # would need the bond graph
    return sep >= SEPARATED_MIN_BONDS and bool(on_path)


def _b2(d):
    """B1 with a few shared atoms anywhere. Never fires when B1 does."""
    m, f, ns = _own_atoms_min(d), d.get("shared_frac"), d.get("n_shared")
    if m is None or f is None or ns is None:
        return None
    if m < MIN_END_ATOMS or ns > MAX_STRAY_SHARED or f > STRAY_SHARED_MAX_FRAC:
        return False                      # settled without the bond graph
    if _b1(d):
        return False                      # B1 already decides; the rules stay exclusive
    sep = d.get("end_separation")
    if sep is None:
        return None                       # would need the bond graph
    return sep >= SEPARATED_MIN_BONDS


def _b3(d):
    """Two separated cores, a junction contact. Shortest path <= 3 bonds, so B1/B2
    (>= 4) do not apply; both cores large, so G3 does not apply."""
    if not _cores_on():
        return False
    f, ns = d.get("shared_frac"), d.get("n_shared")
    if f is None or ns is None:
        return None
    if ns > MAX_STRAY_SHARED or f > STRAY_SHARED_MAX_FRAC:
        return False                      # settled without the bond graph
    sep, c = d.get("end_separation"), _core_min(d)
    if sep is None or c is None:
        return None                       # would need the bond graph
    return sep < SEPARATED_MIN_BONDS and c >= MIN_CORE_ATOMS


GEOMETRY_RULES: tuple[GeometryRule, ...] = (
    GeometryRule(
        "G1", "no second patch", "glue_like",
        f"one protein touches fewer than {MIN_END_ATOMS} ligand atoms that the "
        "other protein does not touch. It has no binding moiety of its own: "
        "it contacts only the surface the first protein's pocket presents.",
        _g1),
    GeometryRule(
        "G2", "same atoms", "glue_like",
        f"at least {SAME_ATOMS_FRAC:.0%} of the smaller contact patch is also "
        "touched by the other protein: both proteins use the same face of the "
        "ligand.",
        _g2),
    GeometryRule(
        "G3", "neighbouring patches", "glue_like",
        f"the two proteins' own patches are at most {NEIGHBOUR_MAX_BONDS} "
        "bonds apart (directly bonded, or one atom between) and at least one "
        f"side has fewer than {MIN_CORE_ATOMS} core atoms (own atoms "
        f"{SEPARATED_MIN_BONDS} or more bonds from the other side's patch): the "
        "patches sit side by side on one scaffold, with no separated moiety.",
        _g3),
    GeometryRule(
        "B1", "separated ends", "bivalent_like",
        f"each protein has at least {MIN_END_ATOMS} own atoms, the two own "
        f"patches are at least {SEPARATED_MIN_BONDS} bonds apart, at most "
        f"{MINOR_OVERLAP_FRAC:.0%} of the smaller patch is shared, and every "
        "shared atom lies on a shortest bond path between the two patches "
        "(i.e. in the linker).",
        _b1),
    GeometryRule(
        "B2", "separated, stray atom", "bivalent_like",
        f"as B1, except that the second protein may also touch up to "
        f"{MAX_STRAY_SHARED} atoms of the first protein's patch "
        f"(at most {STRAY_SHARED_MAX_FRAC:.0%} of the smaller patch), wherever "
        "they lie on the molecule. Such a contact exists "
        "because the proteins are brought together; it is not a third moiety.",
        _b2),
    GeometryRule(
        "B3", "separated cores, junction contact", "bivalent_like",
        f"the patches touch within {SEPARATED_MIN_BONDS - 1} bonds at one junction, "
        f"but each side has at least {MIN_CORE_ATOMS} core atoms ({SEPARATED_MIN_BONDS}+ "
        "bonds from the other side's patch), the proteins share at most "
        f"{MAX_STRAY_SHARED} atoms and at most {STRAY_SHARED_MAX_FRAC:.0%} of the "
        "smaller patch. One graze at a junction does not make two moieties neighbours.",
        _b3),
)


@dataclass(frozen=True)
class MoACriterion:
    """A secondary criterion: it votes, it never decides alone."""
    name: str
    votes_for: str                # "bivalent_like" | "glue_like"
    description: str
    rationale: str
    test: Callable[[Mapping[str, Any]], bool | None]


def _c_both_engaged(d):
    m = d.get("engaged_frac_min")
    return None if m is None else m >= 0.20


def _c_one_sided(d):
    m = d.get("engaged_frac_min")
    return None if m is None else m < 0.12


def _c_linker(d):
    f = d.get("linker_free_frac")
    return None if f is None else f >= 0.30


def _c_both_enclosed(d):
    m = d.get("contacts_per_atom_min")
    if m is None or not d.get("enclosure_interpretable", True):
        return None
    return m >= 0.8


def _c_hbond_asym(d):
    a = d.get("hbond_asymmetry")
    return None if a is None else a >= 0.45


SECONDARY_CRITERIA: tuple[MoACriterion, ...] = (
    MoACriterion(
        "both_ends_substantially_engaged", "bivalent_like",
        "the smaller side touches >= 20% of the ligand's heavy atoms",
        "each moiety buries a real fraction of the molecule",
        _c_both_engaged),
    MoACriterion(
        "one_sided_engagement", "glue_like",
        "the smaller side touches < 12% of the ligand's heavy atoms",
        "a glue sits in one pocket and barely touches the second protein",
        _c_one_sided),
    MoACriterion(
        "unengaged_linker", "bivalent_like",
        ">= 30% of the atoms on a path between the two patches are touched "
        "by neither protein",
        "a linker joins the two moieties and engages neither",
        _c_linker),
    MoACriterion(
        "both_ends_enclosed", "bivalent_like",
        "the smaller side has >= 0.8 contacting residues per touched ligand "
        "atom (needs >= 4 touched atoms)",
        "a pocket wraps a ligand: many residues, few atoms; both ends must "
        "be pocketed",
        _c_both_enclosed),
    MoACriterion(
        "asymmetric_hbonding", "glue_like",
        "hydrogen-bond asymmetry between the two sides >= 0.45",
        "a glue is asymmetric (one pocket, one surface), a bivalent molecule "
        "symmetric (two pockets)",
        _c_hbond_asym),
)

#: Lead (in votes) the secondary criteria need for a call. Below it: inconclusive.
DECISION_MARGIN = 2
#: Secondary criteria that must be answerable for a call at all.
MIN_CRITERIA_ANSWERED = 3


def describe_rules(size_ceiling: float = SIZE_EXCLUSION_CEILING) -> str:
    """The complete rule set as text, generated from the declared constants.

    ``size_ceiling`` is the size-prior threshold actually in use (the Step 5.5b
    setting), so the printed rule is the rule that will be applied.
    """
    lines = [
        "Mechanism-of-action rule",
        "",
        f"0. SIZE FLAG       compound < {size_ceiling:g} Da  ->  "
        "size_excluded_bivalency = True. A label beside the call, not a call:",
        "                   the rules below are applied to every molecule, whatever its size.",
        "",
        "1. ATOM GEOMETRY   first rule that fires decides "
        "(G1-G3 and B1-B3 exclude each other)",
    ]
    for r in GEOMETRY_RULES:
        lines.append(f"   {r.code}  {r.name:<22}->  {r.call}")
        lines.append(f"       {r.statement}")
    lines += [
        "",
        "2. SECONDARY EVIDENCE   only if no geometry rule fired; "
        f"needs >= {MIN_CRITERIA_ANSWERED} answerable criteria and a lead of "
        f"{DECISION_MARGIN} votes",
    ]
    for c in SECONDARY_CRITERIA:
        lines.append(f"   {c.name:<34}-> {c.votes_for}: {c.description}")
    lines += ["", "3. otherwise       ->  ambiguous (moa_basis: inconclusive)"]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Classification
# ---------------------------------------------------------------------------

def _geometry_evidence(rule: GeometryRule, d: Mapping[str, Any]) -> str:
    sep = d.get("end_separation")
    return (f"{rule.code} {rule.name}: shared "
            f"{d['n_shared']}/{min(d['n_atoms_a'], d['n_atoms_b'])} atoms of "
            f"the smaller patch ({d['shared_frac']:.2f}); own atoms "
            f"{d['n_excl_a']}/{d['n_excl_b']}; bonds between own patches "
            f"{sep if sep is not None else 'n/a'}")


def _geometry_numbers(d: Mapping[str, Any]) -> str:
    """The numbers the geometry rules looked at, so that an inconclusive entry
    shows how near a rule it was (own atoms, shared atoms, separation)."""
    if d.get("n_excl_a") is None:
        return ""
    sep = d.get("end_separation")
    return (f" (own atoms {d['n_excl_a']}/{d['n_excl_b']}; shared "
            f"{d['n_shared']} = {d['shared_frac']:.2f} of the smaller patch; "
            f"bonds between own patches {sep if sep is not None else 'n/a'}; "
            f"shared on connection {d.get('shared_on_connection')}; "
            f"core atoms {d.get('n_core_a')}/{d.get('n_core_b')})")


def classify_descriptors(
    desc: Mapping[str, Any],
    *,
    compound_weight: float | None = None,
    size_ceiling: float = SIZE_EXCLUSION_CEILING,
    margin: int = DECISION_MARGIN,
    min_answered: int = MIN_CRITERIA_ANSWERED,
) -> dict[str, Any]:
    """
    Apply the rule to one bound molecule.

    Returns ``{moa_call, moa_basis, rule, votes_bivalent, votes_glue,
    n_criteria_answered, evidence, size_excluded}``.

    ``size_excluded`` is True when the compound weighs less than ``size_ceiling``.
    It is reported and not acted on: the contact rules below run for every
    molecule, so a small compound gets a contact call too. An unknown weight is
    not "small" (``size_excluded`` False).
    """
    base = {"rule": None, "votes_bivalent": 0, "votes_glue": 0,
            "n_criteria_answered": 0,
            "size_excluded": bool(compound_weight is not None
                                  and compound_weight < size_ceiling)}

    # the question needs two proteins with recorded ligand-atom contacts
    if not desc.get("has_two_sides"):
        return {**base, "moa_call": "ambiguous", "moa_basis": "no_ligand_atoms",
                "evidence": ["fewer than two proteins have ligand-atom contacts"]}

    # 1. atom geometry ------------------------------------------------------
    for rule in GEOMETRY_RULES:
        if rule.test(desc):
            return {**base, "moa_call": rule.call, "moa_basis": "atom_geometry",
                    "rule": rule.code,
                    "evidence": [_geometry_evidence(rule, desc)]}

    # 2. secondary evidence -------------------------------------------------
    votes = {"bivalent_like": 0, "glue_like": 0}
    evidence = ["geometry inconclusive" + _geometry_numbers(desc)]
    answered = 0
    for crit in SECONDARY_CRITERIA:
        verdict = crit.test(desc)
        if verdict is None:
            continue
        answered += 1
        if verdict:
            votes[crit.votes_for] += 1
            evidence.append(f"{crit.name} -> {crit.votes_for}")
    nb, ng = votes["bivalent_like"], votes["glue_like"]
    out = {**base, "votes_bivalent": nb, "votes_glue": ng,
           "n_criteria_answered": answered}
    if answered >= min_answered and abs(nb - ng) >= margin:
        return {**out, "moa_call": "bivalent_like" if nb > ng else "glue_like",
                "moa_basis": "secondary_evidence", "evidence": evidence}
    evidence.append(f"secondary criteria: {answered} answerable, "
                    f"votes {nb} bivalent / {ng} glue (need a lead of {margin})")
    return {**out, "moa_call": "ambiguous", "moa_basis": "inconclusive",
            "evidence": evidence}


_DECIDED = ("glue_like", "bivalent_like")
_BASIS_RANK = {"atom_geometry": 0, "secondary_evidence": 1}


def _round_floats(d: Mapping[str, Any], ndigits: int = 3) -> dict[str, Any]:
    return {k: (round(v, ndigits) if isinstance(v, float) else v)
            for k, v in d.items()}


def classify_row(
    row: Mapping,
    *,
    ccd_graphs: Mapping[str, Mapping[str, set[str]]] | None = None,
    heavy_atom_lookup: Mapping[str, float] | None = None,
    weight_lookup: Mapping[str, float] | None = None,
    size_ceiling: float = SIZE_EXCLUSION_CEILING,
) -> dict[str, Any]:
    """
    Classify one entry from its bridging bound molecules.

    Every bound molecule is classified on its own, whatever its size. The entry
    call rests on one bound molecule, chosen from a pool:

    * the pool is the bound molecules that are NOT size-excluded; if every bound
      molecule is size-excluded, the pool is all of them. (So a large compound in
      the entry decides the entry, as it did before small molecules were
      classified, and an entry of small compounds only is now classified too.)
    * within the pool the best evidence-based call (glue_like / bivalent_like)
      wins: atom-geometry decisions rank above secondary-evidence ones, then the
      bound molecule with more touched ligand atoms, then the bm id;
    * with no decided bound molecule in the pool the entry is ``ambiguous``, and
      the bound molecule shown is an ``inconclusive`` one where there is one.

    ``size_excluded_bivalency`` (True/False) is True when every bound molecule of
    the entry is size-excluded. It is a label beside the call, not an input to it.

    Bound molecules (of the whole entry, not only the pool) that reach different
    evidence-based calls are flagged in ``moa_bm_disagreement``; that is a
    property of the entry, not noise.
    """
    profiles = row.get("bm_interaction_profile") or {}
    bm_to_ccd = row.get("boundMoleculeIds_filtered") or {}
    residue_counts = row.get("residueCounts") or {}

    per_bm = []
    for bm_id, profile in profiles.items():
        ccd = str(bm_to_ccd.get(bm_id, "")).upper()
        desc = bm_descriptors(
            profile, heavy_atoms=(heavy_atom_lookup or {}).get(ccd),
            ccd_graph=(ccd_graphs or {}).get(ccd),
            residue_counts=residue_counts, bm_id=bm_id)
        verdict = classify_descriptors(
            desc, compound_weight=(weight_lookup or {}).get(ccd),
            size_ceiling=size_ceiling)
        per_bm.append(_round_floats({"bm_id": bm_id, "ccd_code": ccd,
                                     **desc, **verdict}))

    return summarise_per_bm(per_bm)


def summarise_per_bm(per_bm: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    """
    The entry-level mechanism columns from a list of per-bound-molecule results
    (the elements of ``moa_per_bm``). ``classify_row`` ends here, and Step 6.1 calls it
    again through ``restrict_moa`` on the bound molecules a subset row keeps, so the
    entry-level fields of a subset row always describe the molecules in that row.

    ``moa_ccd_code`` is the CCD code of the bound molecule the call rests on
    (``moa_bm_id``): the pair (``moa_ccd_code``, ``moa_bm_id``) identifies the molecule
    behind the entry-level call.
    """
    per_bm = list(per_bm)
    if not per_bm:
        return {"moa_call": "ambiguous", "moa_basis": "no_ligand_atoms",
                "moa_bm_id": None, "moa_ccd_code": None,
                "moa_evidence": ["no bridging bound-molecule profile"],
                "moa_per_bm": [], "moa_n_bm": 0, "moa_bm_disagreement": False,
                SIZE_FLAG: False, "moa_two_site_contact": None,
                "moa_two_site_bm_id": None}

    all_decided = [p for p in per_bm if p["moa_call"] in _DECIDED]
    large = [p for p in per_bm if not p["size_excluded"]]
    pool = large or per_bm
    decided = [p for p in pool if p["moa_call"] in _DECIDED]
    unresolved = [p for p in pool if p["moa_call"] == "ambiguous"]
    if decided:
        best = min(decided, key=lambda p: (
            _BASIS_RANK[p["moa_basis"]],
            -((p.get("n_atoms_a") or 0) + (p.get("n_atoms_b") or 0)),
            str(p["bm_id"])))
    elif unresolved:
        best = min(unresolved, key=lambda p: (
            p["moa_basis"] != "inconclusive", str(p["bm_id"])))
    else:
        best = min(per_bm, key=lambda p: str(p["bm_id"]))

    # two-site contact is a property of any bound molecule of the entry, not only of the
    # one the call rests on; it is None when no bound molecule had a bond graph
    known = [p for p in per_bm if p.get("two_site_contact") is not None]
    flagged = [p for p in known if p["two_site_contact"]]
    two_site_bm = (min(flagged, key=lambda p: (-(p.get("anchor_far_atoms") or 0),
                                               str(p["bm_id"])))["bm_id"] if flagged else None)

    return {
        "moa_two_site_contact": (bool(flagged) if known else None),
        "moa_two_site_bm_id": two_site_bm,
        "moa_call": best["moa_call"],
        "moa_basis": best["moa_basis"],
        "moa_bm_id": best["bm_id"],
        "moa_ccd_code": best.get("ccd_code"),
        "moa_evidence": best["evidence"],
        "moa_per_bm": per_bm,
        "moa_n_bm": len(per_bm),
        "moa_bm_disagreement": len({p["moa_call"] for p in all_decided}) > 1,
        SIZE_FLAG: not large,
    }


def restrict_moa(per_bm: Sequence[Mapping[str, Any]] | None,
                 keep_bm_ids) -> dict[str, Any]:
    """
    The entry-level mechanism columns for a row that keeps only ``keep_bm_ids``:
    ``moa_per_bm`` is cut to those bound molecules and every entry-level field
    (call, basis, ``moa_bm_id``, ``moa_ccd_code``, evidence, size flag, disagreement,
    two-site contact) is derived again from what is left. The per-molecule results
    themselves are not recomputed: a molecule's call is the same in every row it is in.
    With one kept molecule the row's call is that molecule's own call.
    """
    keep = {str(b) for b in keep_bm_ids}
    return summarise_per_bm([p for p in (per_bm or []) if str(p.get("bm_id")) in keep])


MOA_COLUMNS = ("moa_call", "moa_basis", "moa_bm_id", "moa_ccd_code", "moa_evidence",
               "moa_per_bm", "moa_n_bm", "moa_bm_disagreement", SIZE_FLAG,
               "moa_two_site_contact", "moa_two_site_bm_id")


def add_moa_calls(
    df: pd.DataFrame,
    *,
    ccd_graphs: Mapping[str, Mapping[str, set[str]]] | None = None,
    heavy_atom_lookup: Mapping[str, float] | None = None,
    weight_lookup: Mapping[str, float] | None = None,
    size_ceiling: float = SIZE_EXCLUSION_CEILING,
    copy: bool = True,
    progress: bool = True,
) -> tuple[pd.DataFrame, dict]:
    """
    Add the mechanism columns to an entry-level frame. Purely additive.

    ``moa_call``             one of MOA_CALLS (glue_like, bivalent_like, ambiguous),
                             made from the contacts for every entry
    ``size_excluded_bivalency``  True when every bridging compound of the entry
                             is lighter than ``size_ceiling``; a label beside the
                             call, which it does not change
    ``moa_basis``            one of MOA_BASES: why that call
    ``moa_bm_id``            the bound molecule the entry-level call rests on
    ``moa_ccd_code``         the CCD code of that bound molecule (with ``moa_bm_id`` it
                             identifies the molecule behind the call)
    ``moa_evidence``         list[str]: the rule that fired and its numbers
    ``moa_per_bm``           list[dict]: every descriptor and verdict, per
                             bound molecule
    ``moa_n_bm``             number of bound molecules classified
    ``moa_bm_disagreement``  bound molecules reached different calls
    ``moa_two_site_contact`` True when any bound molecule has a protein side that touches it
                             in two places far apart in bonds, one next to the partner's
                             patch (see ``MIN_ANCHOR_ATOMS``); False when none does; None
                             when no bound molecule had a bond graph. Beside the call: it
                             does not change it and does not separate a bivalent glue from
                             a PROTAC.
    ``moa_two_site_bm_id``   the bound molecule with the largest far group among them

    ``size_ceiling`` (Da) sets the ``size_excluded_bivalency`` label: a bound
    molecule lighter than this is flagged, and its contacts are still classified.
    The pipeline passes its ``MOA_SIZE_EXCLUSION_DA`` setting here.

    Step 6.1 uses the call to split the compounds above the size boundary into
    ``df_large_glues`` (glue_like) and ``df_bivalent`` (bivalent_like /
    ambiguous); ``df_small_glues`` and ``df_mhook`` do not depend on it.
    """
    out = df.copy() if copy else df
    recs = [classify_row(row, ccd_graphs=ccd_graphs,
                         heavy_atom_lookup=heavy_atom_lookup,
                         weight_lookup=weight_lookup,
                         size_ceiling=size_ceiling)
            for _, row in out.iterrows()]
    for col in MOA_COLUMNS:
        out[col] = [r[col] for r in recs]
    # True / False / <NA> (no bond graph): a nullable column, so `df[df.moa_two_site_contact]`
    # and `.sum()` work without an object-dtype surprise
    out["moa_two_site_contact"] = out["moa_two_site_contact"].astype("boolean")

    flag = out[SIZE_FLAG].astype(bool)
    # which geometry rule decided each entry (None: secondary evidence or no call)
    rules = []
    for per_bm, bm_id in zip(out["moa_per_bm"], out["moa_bm_id"]):
        hit = [p.get("rule") for p in (per_bm or []) if p.get("bm_id") == bm_id]
        rules.append(hit[0] if hit else None)
    by_rule = pd.Series(rules, dtype="object").value_counts().to_dict()
    # entries B3 now decides although the v1.2.0 G3 would have fired (shortest path <= 2)
    b3_from_g3 = 0
    for per_bm, bm_id in zip(out["moa_per_bm"], out["moa_bm_id"]):
        for q in (per_bm or []):
            if (q.get("bm_id") == bm_id and q.get("rule") == "B3"
                    and (q.get("end_separation") is not None)
                    and q["end_separation"] <= NEIGHBOUR_MAX_BONDS):
                b3_from_g3 += 1
    two_site = out["moa_two_site_contact"]
    by_rule_two_site: dict = {}
    for flag_ts, per_bm, bm_id in zip(two_site, out["moa_per_bm"], out["moa_bm_id"]):
        if pd.notna(flag_ts) and bool(flag_ts):
            hit = [q.get("rule") for q in (per_bm or []) if q.get("bm_id") == bm_id]
            key = hit[0] if hit and hit[0] else "secondary/none"
            by_rule_two_site[key] = by_rule_two_site.get(key, 0) + 1
    report = {
        "n_two_site_contact": int(two_site.fillna(False).sum()),
        "n_two_site_unknown": int(two_site.isna().sum()),
        "two_site_by_entry_rule": by_rule_two_site,
        "by_rule": by_rule,
        "b3_formerly_g3": b3_from_g3,
        "n_entries": len(out),
        "size_ceiling_da": size_ceiling,
        "calls": out["moa_call"].value_counts().to_dict(),
        "bases": out["moa_basis"].value_counts().to_dict(),
        "by_call_and_basis": (out.groupby(["moa_call", "moa_basis"])
                              .size().to_dict()),
        "n_disagreement": int(out["moa_bm_disagreement"].sum()),
        "n_size_excluded": int(flag.sum()),
        "calls_size_excluded": out.loc[flag, "moa_call"].value_counts().to_dict(),
        "calls_not_size_excluded": out.loc[~flag, "moa_call"].value_counts().to_dict(),
    }
    if progress:
        print(format_moa_report(report))
    return out, report


def format_moa_report(report: Mapping[str, Any]) -> str:
    n = report.get("n_entries", 0)
    calls = report.get("calls", {})
    bases = report.get("bases", {})
    lines = [f"Mechanism-of-action calls over {n:,} entries", ""]
    for call in MOA_CALLS:
        c = calls.get(call, 0)
        lines.append(f"  {call:<26}{c:>7,}  ({c / max(n, 1):>5.1%})")
    n_small = report.get("n_size_excluded")
    if n_small is not None and report.get("size_ceiling_da") is not None:
        lines += ["", f"  {SIZE_FLAG} = True (every bridging compound < "
                      f"{report['size_ceiling_da']:g} Da): {n_small:,} "
                      f"({n_small / max(n, 1):.1%})"]
        small_calls = report.get("calls_size_excluded", {})
        for call in MOA_CALLS:
            c = small_calls.get(call, 0)
            lines.append(f"      {call:<22}{c:>7,}  "
                         f"({c / max(n_small, 1):>5.1%} of the flagged entries)")
        lines += ["      A flagged compound is expected to be glue_like. Any other",
                  "      call is a case to inspect: a rule that misfires on a small",
                  "      molecule, an entry whose contacts are missing, or a real",
                  "      exception to the size prior."]
    lines += ["", "How the calls were made:"]
    for basis in MOA_BASES:
        c = bases.get(basis, 0)
        lines.append(f"  {basis:<26}{c:>7,}  ({c / max(n, 1):>5.1%})")
    by_rule = report.get("by_rule") or {}
    if by_rule:
        lines += ["", "Geometry rule that decided the entry call:"]
        for r in GEOMETRY_RULES:
            c = by_rule.get(r.code, 0)
            lines.append(f"  {r.code}  {r.name:<24}{c:>7,}  ({r.call})")
        if MAX_STRAY_SHARED > 0:
            lines.append(f"  (B2 and B3 tolerate up to {MAX_STRAY_SHARED} stray shared atoms; "
                         "MAX_STRAY_SHARED = 0 restores the v1.2.0 rule for B2)")
        if _cores_on():
            n3 = report.get("b3_formerly_g3")
            lines.append(f"  (G3 needs a side with < {MIN_CORE_ATOMS} core atoms; B3 decided "
                         f"{by_rule.get('B3', 0):,} entries"
                         + (f", {n3:,} of which G3 decided under the v1.2.0 rule" if n3 is not None else "")
                         + "; MIN_CORE_ATOMS = None restores the v1.2.0 G3)")
    n_ts = report.get("n_two_site_contact")
    if n_ts is not None and MIN_ANCHOR_ATOMS is not None:
        lines += ["", f"  two_site_contact (a side touches the ligand in two places >= "
                      f"{MIN_ANCHOR_GAP} bonds apart; far group >= {MIN_ANCHOR_ATOMS} atoms): "
                      f"{n_ts:,} entries ({n_ts / max(n, 1):.1%}); no bond graph for "
                      f"{report.get('n_two_site_unknown', 0):,}"]
        ts_rules = report.get("two_site_by_entry_rule") or {}
        if ts_rules:
            lines.append("      by the rule that decided the entry call: "
                         + ", ".join(f"{k} {v:,}" for k, v in sorted(ts_rules.items())))
        lines.append("      A measurement beside the call. It does not separate a bivalent glue "
                     "from a PROTAC.")
    lines += [
        "",
        f"  entries whose bound molecules disagree: "
        f"{report.get('n_disagreement', 0):,}",
        "",
        "  `ambiguous` is a result, not a failure: it means the contacts of",
        "  this entry do not settle the question. `no_ligand_atoms` is the",
        "  exception: that is missing data, not a property of the structure.",
    ]
    n_missing = bases.get("no_ligand_atoms", 0)
    if n and n_missing / n > 0.25:
        lines += [
            "",
            f"  ** {n_missing:,} entries ({n_missing / n:.0%}) have no "
            "ligand-atom contacts for two proteins.",
            "     Check by_entity_ligand_atoms in bm_interaction_profile "
            "(Step 5.5).",
        ]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Validation against curated labels
# ---------------------------------------------------------------------------

def validate_against_labels(
    moa_df: pd.DataFrame,
    label_map: Mapping[str, str],
    *,
    cluster_col: str = "system_pair",
    weight_col: str | None = None,
    min_weight: float = SIZE_EXCLUSION_CEILING,
    max_weight: float = 1700,
) -> dict[str, Any]:
    """
    Score the call against externally curated labels.

    ``label_map`` is ``{pdb_id: "glue_like" | "bivalent_like"}``, built from the
    PROTAC-DB glue and PROTAC sets.

    Three constraints:

    1. **Scored on independent systems, not entries.** A congeneric series is
       one observation. Entry-level agreement is reported alongside, labelled
       as inflated.
    2. **Restricted to the overlap zone** (``min_weight``-``max_weight``) for the
       headline figures, because that is where the question is open: a large
       glue and a compact bivalent molecule overlap there. Below ``min_weight``
       the contact call is made as well, but the labels there are almost all
       "glue" and agreement would flatter the rule; those entries are reported
       separately under ``below_size_zone`` (a check that a small compound is
       called ``glue_like``), not folded into the headline accuracy.
    3. **The labels are compound-level, the call is structure-level.** A known
       PROTAC whose deposited contacts do not separate two ends is not a
       counterexample. Such cases land in `ambiguous`, which is counted
       separately from a disagreement rather than scored as an error.

    Agreement is also reported per ``moa_basis``, so the atom-geometry calls
    and the weaker secondary-evidence calls can be judged separately.
    """
    df = moa_df.copy()
    df["pdb_id"] = df["pdb_id"].astype(str).str.lower()
    df["label"] = df["pdb_id"].map({str(k).lower(): v for k, v in label_map.items()})
    labelled = df[df["label"].notna()].copy()

    n_labelled_all = len(labelled)
    below = pd.DataFrame()
    if weight_col and weight_col in labelled.columns:
        w = pd.to_numeric(labelled[weight_col], errors="coerce")
        below = labelled[w < min_weight]
        labelled = labelled[(w >= min_weight) & (w <= max_weight)]

    decided = labelled[labelled["moa_call"].isin(_DECIDED)]

    below_zone = (pd.crosstab(below["label"], below["moa_call"])
                  if len(below) else pd.DataFrame())

    def _matrix(frame):
        if frame.empty:
            return pd.DataFrame()
        return pd.crosstab(frame["label"], frame["moa_call"])

    out: dict[str, Any] = {
        "n_labelled_total": n_labelled_all,
        "n_below_size_zone": len(below),
        "below_size_zone": below_zone,
        "n_in_overlap_zone": len(labelled),
        "n_decided": len(decided),
        "n_ambiguous": int((labelled["moa_call"] == "ambiguous").sum()),
        "n_size_excluded": int(
            labelled[SIZE_FLAG].astype(bool).sum()) if SIZE_FLAG in labelled.columns else 0,
        "confusion_entries": _matrix(decided),
        "accuracy_entries": (
            float((decided["label"] == decided["moa_call"]).mean())
            if len(decided) else float("nan")),
        "accuracy_entries_by_basis": {
            b: float((g["label"] == g["moa_call"]).mean())
            for b, g in decided.groupby("moa_basis")},
        "n_decided_by_basis": decided["moa_basis"].value_counts().to_dict(),
    }

    # --- the primary figure: one observation per independent system ---------
    if cluster_col in labelled.columns and len(decided):
        per_sys = (decided.groupby([cluster_col, "label"])["moa_call"]
                   .agg(lambda s: s.value_counts().idxmax())
                   .reset_index())
        out["n_systems"] = per_sys[cluster_col].nunique()
        out["confusion_systems"] = _matrix(per_sys)
        out["accuracy_systems"] = float(
            (per_sys["label"] == per_sys["moa_call"]).mean())
        out["entries_per_system"] = round(
            len(decided) / max(out["n_systems"], 1), 2)
    else:
        out["n_systems"] = None
        out["confusion_systems"] = pd.DataFrame()
        out["accuracy_systems"] = float("nan")
        out["entries_per_system"] = float("nan")

    show = [c for c in ("pdb_id", "label", "moa_call", "moa_basis",
                        "moa_evidence") if c in decided.columns]
    out["disagreements"] = (
        decided.loc[decided["label"] != decided["moa_call"], show]
        if len(decided) else pd.DataFrame())
    return out
