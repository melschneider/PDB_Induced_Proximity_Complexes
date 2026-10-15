"""
uniprot_numbering.py — entity-sequence ⇄ UniProt residue-numbering bridge.
==========================================================================

Why this module exists
----------------------
Every residue position produced by the ProxiPDB pipeline is expressed in
**1-based entity-sequence numbering** (``label_seq_id``), i.e. position 1 is the
first residue of the construct that was crystallised, not of the canonical
UniProt protein:

* ``residues_involvement`` labels (``"99E"`` → entity position 99, residue E)
* ``pisa_data["ip_residues_by_entity"]`` (``label_seq_id`` lists)
* the PDBe-KB conservation ``index``

Those three agree with each other, so analyses that stay inside the pipeline
(conservation, interface overlap, residue counts) are internally consistent.

External residue-level annotation — UniProt PTM features, PhosphoSitePlus,
mUbiSiDa — is expressed in **UniProt canonical numbering**. Comparing the two
directly is a frame error. It was measured on this dataset (581 sites,
81 proteins, ``numbering_audit()`` below):

===========================  ==================  ==================
role                         entity-frame match  UniProt-frame match
===========================  ==================  ==================
target                                   100.0%                6.6%
ubiquitin_system                         100.0%               11.9%
===========================  ==================  ==================

(The expected rate for a wrong frame is the ~5–8% background of coincidental
amino-acid agreement.) Constructs are offset by anything from −287 to +221
positions — CRBN +69, VHL +51, SMCA2 +221 — so no single global shift fixes it.

This module converts entity positions to UniProt positions so the two frames can
be compared, and reports how well it succeeded.

How the mapping is built
------------------------
The construct sequence is already carried in the dataframes
(``valid_entity_sequences`` → the per-site ``sequence`` column), so the map is
obtained by aligning that sequence to the UniProt canonical sequence:

1. Fetch the canonical sequence once per accession
   (``https://rest.uniprot.org/uniprotkb/{acc}.fasta``), cached on disk.
2. Align construct → canonical with :class:`difflib.SequenceMatcher`
   (exact matching blocks, ``autojunk=False``), keeping blocks of at least
   ``min_block`` residues. This handles N-terminal expression tags, truncated
   constructs and internal deletions in one step; engineered point mutations and
   tag residues fall outside a kept block and are reported as unmapped rather
   than mapped to the wrong position.
3. Validate the result against the amino-acid letter carried in every
   ``residues_involvement`` label — the map is only accepted for a site if the
   letters agree.

Alignment, not SIFTS, is the default because it needs no second web service and
no assumption about an API response shape: the construct sequence is already in
hand and the letters in the residue labels make the result self-checking. Set
``use_sifts=True`` to cross-check against the PDBe SIFTS mapping instead
(``/pdbe/api/mappings/uniprot/{pdb_id}``); segments whose letters disagree are
discarded in favour of the alignment.

Where this runs
---------------
The cache is built by the **main pipeline** (Step 5.6c), which is the only place
that fetches canonical sequences, and written to
``outputs/uniprot_numbering_cache.pkl``. Analysis notebooks load it with
:func:`load_prebuilt` and read it. Building a map from a cached sequence needs no
network, so a notebook can still do that for its own subset.

Typical use
-----------
In the pipeline (online, writes the cache)::

>>> from uniprot_numbering import NumberingBridge
>>> bridge = NumberingBridge(cache_path="../outputs/uniprot_numbering_cache.pkl")
>>> bridge.prefetch(accessions)
>>> for acc, seq in construct_pairs:
...     bridge.entity_to_uniprot_map(acc, seq)
>>> bridge.save()

In an analysis notebook (offline, read-only)::

>>> from uniprot_numbering import load_prebuilt, numbering_audit, summarise_audit
>>> bridge = load_prebuilt("../outputs/uniprot_numbering_cache.pkl")
>>> audit = numbering_audit(combined_site_df, bridge)   # validation panel
>>> summarise_audit(audit)
>>> bridge.map_positions("Q96SW2", entity_seq, [99, 100])   # → {168, 169}

Positions that cannot be mapped are returned as ``None``/omitted, never guessed.
Downstream code must therefore decide explicitly what to do with a site whose
mapping failed; :func:`mappability_report` summarises how many there are.
"""

from __future__ import annotations

import difflib
import hashlib
import os
import pickle
import re
import time
from collections import Counter
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd

__all__ = [
    "parse_residue_label",
    "parse_residue_labels",
    "NumberingBridge",
    "load_prebuilt",
    "numbering_audit",
    "summarise_audit",
    "mappability_report",
]

# ``"99E"`` → (99, "E").  Insertion codes (``"99EA"``) and bare numbers are
# tolerated; anything else returns (None, None).
_LABEL_RE = re.compile(r"^\s*(\d+)\s*([A-Za-z]?)[A-Za-z0-9]*\s*$")

UNIPROT_FASTA_URL = "https://rest.uniprot.org/uniprotkb/{acc}.fasta"
PDBE_SIFTS_URL = "https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/{pdb_id}"

# A site's map is accepted when at least this fraction of its labelled residues
# land on the same amino acid in the UniProt sequence.
DEFAULT_MIN_LETTER_AGREEMENT = 0.9

# Alignment blocks shorter than this are discarded. Matching blocks are exact, so
# a short one inside an expression tag ("MGSSHHHHHHSSGLVPRGSH" matching a few
# scattered residues of the canonical sequence) produces positions that pass the
# letter check while being structurally meaningless. Residues in a discarded
# block are reported as unmapped, which is the conservative outcome.
DEFAULT_MIN_BLOCK = 5

# Where the pipeline writes the cache, and the message every offline failure
# points at. Kept here so the instruction is in one place.
DEFAULT_CACHE_PATH = "../outputs/uniprot_numbering_cache.pkl"
PIPELINE_STEP = "Step 5.6c of the main pipeline"


def _seq_digest(seq: str) -> str:
    """Content hash of a construct sequence.

    ``hash()`` is NOT usable here: Python salts string hashing per process, so a
    map keyed by ``hash(seq)`` and written to disk becomes unreachable in the next
    kernel — the cache would silently look empty and every map would be rebuilt
    (or, offline, come back empty). A digest keeps the keys stable across
    processes, machines and Python versions.
    """
    return hashlib.sha1((seq or "").encode("utf-8")).hexdigest()[:16]


# --------------------------------------------------------------------------- #
# Residue labels
# --------------------------------------------------------------------------- #
def parse_residue_label(label) -> Tuple[Optional[int], Optional[str]]:
    """``"99E"`` → ``(99, "E")``; ``"99"`` → ``(99, None)``; junk → ``(None, None)``."""
    m = _LABEL_RE.match(str(label))
    if not m:
        return None, None
    aa = m.group(2).upper() or None
    return int(m.group(1)), aa


def parse_residue_labels(labels: Iterable) -> List[Tuple[int, Optional[str]]]:
    """Parse an iterable of residue labels, dropping the unparseable ones."""
    out = []
    for lbl in labels or []:
        pos, aa = parse_residue_label(lbl)
        if pos is not None:
            out.append((pos, aa))
    return out


def _letter_agreement(pairs: Sequence[Tuple[int, Optional[str]]],
                      sequence: str,
                      shift: int = 0) -> Tuple[int, int]:
    """(n_hits, n_scored) for 1-based ``pos + shift`` against ``sequence``."""
    if not sequence:
        return 0, 0
    hits = scored = 0
    for pos, aa in pairs:
        if aa is None:
            continue
        idx = pos + shift - 1
        if 0 <= idx < len(sequence):
            scored += 1
            hits += int(sequence[idx].upper() == aa)
    return hits, scored


def _rate(hits: int, scored: int) -> float:
    return (hits / scored) if scored else np.nan


# --------------------------------------------------------------------------- #
# The bridge
# --------------------------------------------------------------------------- #
class NumberingBridge:
    """Entity-sequence → UniProt position maps, built once and cached.

    Parameters
    ----------
    cache_path
        Pickle used to persist fetched sequences and built maps across runs and
        kernels. Written by :meth:`save`, read at construction when present.
    allow_fetch
        Whether this bridge may reach UniProt. ``True`` in the pipeline, which
        builds the cache; ``False`` for the analysis notebooks, which read it.
    session
        Optional ``requests.Session``. One is created on first use otherwise.
    use_sifts
        Cross-check each (pdb_id, entity_id) against the PDBe SIFTS mapping and
        prefer it when its letters validate. Off by default: SIFTS needs a
        second web service and adds nothing the alignment does not already get
        right on this dataset.
    min_letter_agreement
        Fraction of labelled residues that must land on the right amino acid for
        a map to be considered valid for that site.
    """

    def __init__(self,
                 cache_path: Optional[str] = None,
                 allow_fetch: bool = True,
                 session=None,
                 use_sifts: bool = False,
                 min_letter_agreement: float = DEFAULT_MIN_LETTER_AGREEMENT,
                 min_block: int = DEFAULT_MIN_BLOCK,
                 timeout: int = 20,
                 sleep: float = 0.1,
                 verbose: bool = True):
        self.cache_path = cache_path
        self.allow_fetch = allow_fetch
        self.use_sifts = use_sifts
        self.min_letter_agreement = min_letter_agreement
        self.min_block = min_block
        self.timeout = timeout
        self.sleep = sleep
        self.verbose = verbose

        self._session = session
        self._uniprot_seq: Dict[str, str] = {}      # acc → canonical sequence
        self._maps: Dict[Tuple[str, int], Dict[int, int]] = {}   # (acc, seq hash) → map
        self._sifts: Dict[str, dict] = {}           # pdb_id → raw SIFTS payload
        self._failed_fetch: Set[str] = set()
        self.n_fetched = 0

        if cache_path and os.path.exists(cache_path):
            self._load(cache_path)

    # -- persistence -------------------------------------------------------- #
    def _load(self, path: str) -> None:
        try:
            with open(path, "rb") as fh:
                blob = pickle.load(fh)
            self._uniprot_seq.update(blob.get("uniprot_seq", {}))
            self._maps.update(blob.get("maps", {}))
            self._sifts.update(blob.get("sifts", {}))
            if self.verbose:
                print(f"  numbering cache loaded: {len(self._uniprot_seq)} sequences, "
                      f"{len(self._maps)} maps  ({os.path.basename(path)})")
        except Exception as exc:                                  # pragma: no cover
            print(f"  ⚠  numbering cache unreadable ({exc}); starting empty.")

    def save(self, path: Optional[str] = None) -> None:
        """Persist fetched sequences and built maps."""
        path = path or self.cache_path
        if not path:
            return
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        with open(path, "wb") as fh:
            pickle.dump({"uniprot_seq": self._uniprot_seq,
                         "maps": self._maps,
                         "sifts": self._sifts}, fh)
        if self.verbose:
            print(f"  numbering cache saved: {len(self._uniprot_seq)} sequences, "
                  f"{len(self._maps)} maps  -> {path}")

    # -- sequences ---------------------------------------------------------- #
    @property
    def session(self):
        if self._session is None:
            import requests
            self._session = requests.Session()
        return self._session

    def uniprot_sequence(self, accession: str) -> str:
        """Canonical sequence for ``accession`` (``""`` when unavailable)."""
        acc = str(accession or "").split("-")[0].strip()
        if not acc:
            return ""
        if acc in self._uniprot_seq:
            return self._uniprot_seq[acc]
        if acc in self._failed_fetch:
            return ""
        if not self.allow_fetch:
            return ""          # read-only bridge: the cache is the whole truth
        try:
            resp = self.session.get(UNIPROT_FASTA_URL.format(acc=acc),
                                    timeout=self.timeout)
            self.n_fetched += 1
            if resp.status_code == 200 and resp.text.startswith(">"):
                seq = "".join(resp.text.splitlines()[1:]).strip()
                self._uniprot_seq[acc] = seq
                time.sleep(self.sleep)
                return seq
            self._failed_fetch.add(acc)
            if self.verbose:
                print(f"  ⚠  UniProt sequence unavailable for {acc} "
                      f"(HTTP {resp.status_code})")
        except Exception as exc:
            self._failed_fetch.add(acc)
            if self.verbose:
                print(f"  ⚠  UniProt fetch failed for {acc}: {exc}")
        return ""

    def prefetch(self, accessions: Iterable[str]) -> None:
        """Fetch every accession's canonical sequence (progress printed)."""
        accs = sorted({str(a).split("-")[0].strip() for a in accessions if a})
        todo = [a for a in accs
                if a not in self._uniprot_seq and a not in self._failed_fetch]
        if not todo:
            if self.verbose:
                print(f"  all {len(accs)} canonical sequences already cached")
            return
        if not self.allow_fetch:
            if self.verbose:
                print(f"  ⚠  {len(todo)} of {len(accs)} canonical sequences are "
                      f"not in the cache; re-run {PIPELINE_STEP}")
            return
        if self.verbose:
            print(f"  fetching {len(todo)} canonical sequences "
                  f"({len(accs) - len(todo)} already cached)…")
        for i, acc in enumerate(todo, 1):
            self.uniprot_sequence(acc)
            if self.verbose and i % 25 == 0:
                print(f"    {i}/{len(todo)}")
        if self.verbose:
            print(f"  done ({len(self._uniprot_seq)} sequences held, "
                  f"{len(self._failed_fetch)} unavailable)")

    # -- maps --------------------------------------------------------------- #
    def entity_to_uniprot_map(self,
                              uniprot_id: str,
                              entity_sequence: str) -> Dict[int, int]:
        """``{entity position → UniProt position}`` for one construct.

        Built by exact-block alignment of the construct against the canonical
        sequence. Positions with no counterpart (expression tags, engineered
        mutations, non-canonical isoform stretches) are absent from the map.
        """
        ent = (entity_sequence or "").strip().upper()
        acc = str(uniprot_id or "").split("-")[0].strip()
        if not ent or not acc:
            return {}

        key = (acc, _seq_digest(ent), self.min_block)
        if key in self._maps:
            return self._maps[key]

        unp = self.uniprot_sequence(acc).upper()
        if not unp:
            self._maps[key] = {}
            return {}

        if ent == unp:                      # construct is the canonical sequence
            mapping = {i + 1: i + 1 for i in range(len(ent))}
        else:
            mapping = {}
            matcher = difflib.SequenceMatcher(a=ent, b=unp, autojunk=False)
            for block in matcher.get_matching_blocks():
                if block.size < self.min_block:
                    continue            # see DEFAULT_MIN_BLOCK
                for k in range(block.size):
                    mapping[block.a + k + 1] = block.b + k + 1

        self._maps[key] = mapping
        return mapping

    def _sifts_payload(self, pdb_id: str) -> dict:
        pid = str(pdb_id or "").lower().strip()
        if not pid:
            return {}
        if pid in self._sifts:
            return self._sifts[pid]
        if not self.allow_fetch:
            return {}
        try:
            resp = self.session.get(PDBE_SIFTS_URL.format(pdb_id=pid),
                                    timeout=self.timeout)
            payload = resp.json() if resp.status_code == 200 else {}
        except Exception:
            payload = {}
        self._sifts[pid] = payload
        time.sleep(self.sleep)
        return payload

    def sifts_map(self, pdb_id: str, entity_id, uniprot_id: str) -> Dict[int, int]:
        """``{entity position → UniProt position}`` from PDBe SIFTS, if available.

        Uses ``mappings[].start.residue_number`` (entity numbering) together with
        ``unp_start``; one segment per contiguous stretch. Returns ``{}`` when the
        service, the accession or the entity is absent from the payload — the
        caller falls back to the alignment, and every segment is letter-validated
        before use, so a changed response shape degrades to the alignment rather
        than producing wrong positions.
        """
        payload = self._sifts_payload(pdb_id)
        acc = str(uniprot_id or "").split("-")[0].strip()
        ent = str(entity_id).strip()
        try:
            entries = (payload.get(str(pdb_id).lower(), {})
                              .get("UniProt", {})
                              .get(acc, {})
                              .get("mappings", []))
        except AttributeError:
            return {}

        mapping: Dict[int, int] = {}
        for seg in entries or []:
            if str(seg.get("entity_id", "")).strip() != ent:
                continue
            start = (seg.get("start") or {}).get("residue_number")
            end = (seg.get("end") or {}).get("residue_number")
            unp_start = seg.get("unp_start")
            if start is None or end is None or unp_start is None:
                continue
            try:
                start, end, unp_start = int(start), int(end), int(unp_start)
            except (TypeError, ValueError):
                continue
            for k in range(max(0, end - start + 1)):
                mapping[start + k] = unp_start + k
        return mapping

    # -- the public conversion --------------------------------------------- #
    def resolve_site_map(self,
                         uniprot_id: str,
                         entity_sequence: str,
                         labels: Optional[Iterable] = None,
                         pdb_id: Optional[str] = None,
                         entity_id=None) -> Tuple[Dict[int, int], str, float]:
        """Return ``(map, provenance, letter_agreement)`` for one binding site.

        ``provenance`` is ``"alignment"``, ``"sifts"``, ``"identity"``,
        ``"unvalidated"`` (a map exists but its letters disagree) or
        ``"unavailable"`` (no canonical sequence, or no map at all).
        ``letter_agreement`` is NaN when the labels carry no amino-acid letters.
        """
        pairs = parse_residue_labels(labels) if labels is not None else []
        align = self.entity_to_uniprot_map(uniprot_id, entity_sequence)
        unp = self.uniprot_sequence(uniprot_id)

        candidates: List[Tuple[str, Dict[int, int]]] = []
        if self.use_sifts and pdb_id is not None and entity_id is not None:
            sifts = self.sifts_map(pdb_id, entity_id, uniprot_id)
            if sifts:
                candidates.append(("sifts", sifts))
        if align:
            ent = (entity_sequence or "").strip().upper()
            provenance = "identity" if ent and ent == unp.upper() else "alignment"
            candidates.append((provenance, align))

        if not candidates:
            return {}, "unavailable", np.nan

        n_lettered = sum(1 for _, aa in pairs if aa is not None)

        best = None
        for provenance, mapping in candidates:
            mapped = [(mapping[p], aa) for p, aa in pairs if p in mapping]
            hits, scored = _letter_agreement(mapped, unp)
            rate = _rate(hits, scored)
            if scored:
                ok = rate >= self.min_letter_agreement
            else:
                # Nothing could be scored, which means one of two things.  If
                # the site carried amino-acid letters, the map covers none of
                # its residues and is NOT validated for this site.  If it
                # carried no letters at all, there is nothing to check and the
                # map is accepted.
                #
                # Treating both as "validated" (the previous `np.isnan(rate)`
                # test) disagreed with numbering_audit(), which counts a NaN
                # agreement as a failure — so a site could be reported as
                # unconvertible by the validation panel and as validated by
                # map_positions() in the same output.
                ok = (n_lettered == 0)
            score = (1 if ok else 0, -1.0 if np.isnan(rate) else rate)
            if best is None or score > best[0]:
                best = (score, provenance, mapping, rate, ok)

        _, provenance, mapping, rate, ok = best
        return mapping, (provenance if ok else "unvalidated"), rate

    def map_positions(self,
                      uniprot_id: str,
                      entity_sequence: str,
                      positions: Iterable[int],
                      pdb_id: Optional[str] = None,
                      entity_id=None,
                      labels: Optional[Iterable] = None,
                      require_validated: bool = True) -> Tuple[Set[int], int, str]:
        """Convert entity positions to UniProt positions.

        Returns ``(mapped_positions, n_unmapped, provenance)``. With
        ``require_validated`` (the default) an ``"unvalidated"`` or
        ``"unavailable"`` map yields an empty set, so a frame error can never
        silently propagate — the caller sees a provenance it must handle.
        """
        mapping, provenance, _ = self.resolve_site_map(
            uniprot_id, entity_sequence, labels=labels,
            pdb_id=pdb_id, entity_id=entity_id)
        positions = [int(p) for p in (positions or [])]
        if not mapping or (require_validated
                           and provenance in ("unvalidated", "unavailable")):
            return set(), len(positions), provenance
        mapped = {mapping[p] for p in positions if p in mapping}
        return mapped, sum(1 for p in positions if p not in mapping), provenance

    def map_labels(self,
                   uniprot_id: str,
                   entity_sequence: str,
                   labels: Iterable,
                   pdb_id: Optional[str] = None,
                   entity_id=None,
                   require_validated: bool = True) -> Tuple[Set[int], int, str]:
        """:meth:`map_positions` for raw ``residues_involvement`` labels."""
        pairs = parse_residue_labels(labels)
        return self.map_positions(
            uniprot_id, entity_sequence, [p for p, _ in pairs],
            pdb_id=pdb_id, entity_id=entity_id, labels=labels,
            require_validated=require_validated)

    def offset(self, uniprot_id: str, entity_sequence: str) -> Optional[int]:
        """Modal ``uniprot_pos − entity_pos`` for a construct (diagnostics only)."""
        mapping = self.entity_to_uniprot_map(uniprot_id, entity_sequence)
        if not mapping:
            return None
        return Counter(u - e for e, u in mapping.items()).most_common(1)[0][0]


# --------------------------------------------------------------------------- #
# Loading the pipeline-built cache
# --------------------------------------------------------------------------- #
def load_prebuilt(cache_path: str = DEFAULT_CACHE_PATH,
                  verbose: bool = True,
                  **kwargs) -> NumberingBridge:
    """Open the cache the pipeline built, read-only.

    This is how an analysis notebook gets a bridge. ``allow_fetch`` is forced to
    ``False``, so the notebook cannot reach UniProt, cannot take minutes to run,
    and cannot disagree with another notebook about a mapping: the sequences come
    from one pipeline run and are identical for every consumer.

    Raises ``FileNotFoundError`` naming the pipeline step that produces the
    cache, because that is the only way to fix a miss.
    """
    if not os.path.exists(cache_path):
        raise FileNotFoundError(
            f"Numbering cache not found: {cache_path}\n"
            f"It is built by {PIPELINE_STEP} (residue-numbering bridge), which "
            f"fetches the canonical\nsequences once for every accession in the "
            f"dataset. Run that step, then re-run this\nnotebook. Analysis "
            f"notebooks read this cache; they do not fetch sequences "
            f"themselves (assumptions.md §11m)."
        )
    kwargs.pop("allow_fetch", None)
    bridge = NumberingBridge(cache_path=cache_path, allow_fetch=False,
                             verbose=verbose, **kwargs)
    if not bridge._uniprot_seq:
        raise FileNotFoundError(
            f"Numbering cache at {cache_path} holds no sequences. It was likely "
            f"written by a\nfailed run. Re-run {PIPELINE_STEP}."
        )
    return bridge


# --------------------------------------------------------------------------- #
# The validation panel
# --------------------------------------------------------------------------- #
def numbering_audit(site_df: pd.DataFrame,
                    bridge: NumberingBridge,
                    label_col: str = "residues",
                    min_labels: int = 3,
                    prefetch: bool = True) -> pd.DataFrame:
    """Per-site frame check: which numbering do ``residues`` labels live in?

    For every site, the fraction of labelled residues whose amino-acid letter
    matches (a) the construct sequence at that index, (b) the UniProt canonical
    sequence at that index, and (c) the UniProt sequence after conversion
    through :class:`NumberingBridge`.

    A correct frame scores ~1.0; a wrong frame scores at the ~5–8% background of
    coincidental agreement. Column ``entity_frame`` / ``uniprot_frame`` /
    ``mapped`` plus ``provenance``, ``offset`` and ``n_unmapped`` per site.
    """
    if prefetch:
        bridge.prefetch(site_df["uniprot_id"].dropna().unique())

    rows = []
    for r in site_df.itertuples():
        labels = getattr(r, label_col, None) or []
        pairs = parse_residue_labels(labels)
        pairs = [(p, aa) for p, aa in pairs if aa is not None]
        if len(pairs) < min_labels:
            continue

        acc = getattr(r, "uniprot_id", None)
        ent_seq = getattr(r, "sequence", "") or ""
        unp_seq = bridge.uniprot_sequence(acc)

        ent_rate = _rate(*_letter_agreement(pairs, ent_seq))
        unp_rate = _rate(*_letter_agreement(pairs, unp_seq))

        mapping, provenance, mapped_rate = bridge.resolve_site_map(
            acc, ent_seq, labels=labels,
            pdb_id=getattr(r, "pdb_id", None), entity_id=getattr(r, "entity_id", None))
        n_unmapped = sum(1 for p, _ in pairs if p not in mapping)

        rows.append({
            "pdb_id": getattr(r, "pdb_id", None),
            "entity_id": getattr(r, "entity_id", None),
            "uniprot_id": acc,
            "protein_name": getattr(r, "protein_name", None),
            "role": getattr(r, "role", None),
            "modality": getattr(r, "modality", None),
            "n_labels": len(pairs),
            "entity_frame": ent_rate,
            "uniprot_frame": unp_rate,
            "mapped": mapped_rate,
            "provenance": provenance,
            "offset": bridge.offset(acc, ent_seq),
            "n_unmapped": n_unmapped,
            "construct_is_canonical": bool(unp_seq) and ent_seq.upper() == unp_seq.upper(),
        })

    return pd.DataFrame(rows)


def summarise_audit(audit_df: pd.DataFrame,
                    by: str = "role",
                    threshold: float = DEFAULT_MIN_LETTER_AGREEMENT,
                    n_worst: int = 10) -> pd.DataFrame:
    """Print the numbering-validation panel and return the summary table."""
    if audit_df.empty:
        print("numbering_audit produced no rows (no sites with lettered labels).")
        return audit_df

    d = audit_df.copy()
    for col in ("entity_frame", "uniprot_frame", "mapped"):
        d[col + "_ok"] = d[col] >= threshold

    # `by` is absent or entirely null when the caller has no role/modality
    # labels — the pipeline's dataset-wide audit, for instance. groupby would
    # drop every row and print an empty table, which reads as "nothing was
    # validated". Collapse to one group instead.
    if by not in d.columns or d[by].isna().all():
        d["_all"] = "all sites"
        by = "_all"

    summary = (
        d.groupby(by)
        .agg(n_sites=("pdb_id", "size"),
             median_entity_frame=("entity_frame", "median"),
             median_uniprot_frame=("uniprot_frame", "median"),
             median_after_mapping=("mapped", "median"),
             pct_entity_ok=("entity_frame_ok", "mean"),
             pct_uniprot_ok=("uniprot_frame_ok", "mean"),
             pct_mapped_ok=("mapped_ok", "mean"))
        .round(3)
    )

    print(f"Numbering validation — {len(d)} sites, "
          f"{d['uniprot_id'].nunique()} proteins, "
          f"{int(d['n_labels'].sum()):,} labelled residues scored")
    print("Fraction of residue labels whose amino acid matches the sequence at "
          "that position.\nA correct frame scores ~1.0; a wrong frame scores at "
          "the ~5–8% coincidence background.\n")
    print(summary.to_string())

    print("\nMap provenance:")
    for prov, n in d["provenance"].value_counts().items():
        print(f"  {prov:<12}: {n:>4}  ({n / len(d):.1%})")

    unmappable = d[~d["mapped_ok"]]
    if len(unmappable):
        print(f"\n⚠  {len(unmappable)} sites ({len(unmappable)/len(d):.1%}) could not be "
              f"converted to UniProt numbering — worst {n_worst} proteins:")
        worst = (unmappable.groupby(["uniprot_id", "protein_name"])
                 .agg(n_sites=("pdb_id", "size"),
                      median_mapped=("mapped", "median"),
                      provenance=("provenance",
                                  lambda s: s.mode().iloc[0] if len(s) else None))
                 .sort_values("n_sites", ascending=False).head(n_worst))
        print(worst.round(3).to_string())
        print("  These sites must be excluded from any comparison against "
              "UniProt-numbered annotation.")
    else:
        print("\n✓  Every site converted to UniProt numbering and validated "
              "against its residue letters.")

    offs = d.drop_duplicates(["uniprot_id"])["offset"].dropna()
    if len(offs):
        print(f"\nConstruct offsets (UniProt − entity position), {len(offs)} proteins: "
              f"min {int(offs.min())}, median {int(offs.median())}, max {int(offs.max())}; "
              f"{(offs == 0).mean():.1%} need no shift.")
        print("  A single global shift cannot correct this — the map is per construct.")

    return summary


def mappability_report(audit_df: pd.DataFrame,
                       threshold: float = DEFAULT_MIN_LETTER_AGREEMENT) -> dict:
    """Counts of sites/proteins whose positions are usable in UniProt space."""
    if audit_df.empty:
        return {"n_sites": 0, "n_usable": 0, "n_proteins": 0, "n_proteins_usable": 0}
    ok = audit_df["mapped"] >= threshold
    return {
        "n_sites": int(len(audit_df)),
        "n_usable": int(ok.sum()),
        "frac_usable": float(ok.mean()),
        "n_proteins": int(audit_df["uniprot_id"].nunique()),
        "n_proteins_usable": int(audit_df.loc[ok, "uniprot_id"].nunique()),
        "unusable_proteins": sorted(set(audit_df.loc[~ok, "uniprot_id"])
                                    - set(audit_df.loc[ok, "uniprot_id"])),
    }
