"""
uniprot_numbering.py — entity-sequence ⇄ UniProt residue-numbering bridge.
==========================================================================

Why this module exists
----------------------
Every residue position produced by the ProxiPDB pipeline is expressed in
**1-based entity-sequence numbering** (``label_seq_id``), i.e. position 1 is the
first residue of the construct that was crystallised, not of the canonical
UniProt protein:

* ``residues_involvement_entityseq`` labels (``"99E"`` → entity position 99, residue E)
* ``pisa_data["ip_residues_by_entity_entityseq"]`` (``label_seq_id`` lists)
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
(``valid_entity_sequences_construct`` → the per-site ``sequence`` column), so the map is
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
   ``residues_involvement_entityseq`` label — the map is only accepted for a site if the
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

# HTTP statuses that mean "UniProt did not answer", as opposed to "UniProt says
# there is no such sequence". Only the second is a fact about the accession; the
# first says nothing about it and must be retried, never recorded as unavailable.
# A 2026-11 build recorded 2,189 of 2,306 requests refused with 429 as
# "unavailable", which left 98.9 % of sites unconvertible.
TRANSIENT_STATUSES = frozenset({429, 500, 502, 503, 504})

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
                 verbose: bool = True,
                 max_retries: int = 3,
                 retry_pause: float = 2.0,
                 circuit_breaker: int = 8):
        self.cache_path = cache_path
        self.allow_fetch = allow_fetch
        self.use_sifts = use_sifts
        self.min_letter_agreement = min_letter_agreement
        self.min_block = min_block
        self.timeout = timeout
        self.sleep = sleep
        self.verbose = verbose
        self.max_retries = max_retries          # per accession, on a transient failure
        self.retry_pause = retry_pause          # first pause (s); doubles each retry
        self.circuit_breaker = circuit_breaker  # consecutive refusals that end a pass

        self._session = session
        self._uniprot_seq: Dict[str, str] = {}      # acc → canonical sequence
        self._maps: Dict[Tuple[str, int], Dict[int, int]] = {}   # (acc, seq hash) → map
        self._sifts: Dict[str, dict] = {}           # pdb_id → raw SIFTS payload
        # PERMANENT failures only (404 and the like): UniProt answered and said no.
        # Not persisted. A transient failure (429, 5xx, timeout) is never put here.
        self._failed_fetch: Set[str] = set()
        # Accessions whose last attempt got no answer; retried by the next prefetch.
        self._refused: Set[str] = set()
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
            # An EMPTY map is never kept. One stored while its sequence was missing
            # (an earlier run that UniProt rate-limited) outlives that gap: the
            # sequence arrives later in the SAME run, the cached {} is returned
            # instead of a rebuild, and every site of that accession is reported
            # "unavailable". Dropping only the empties whose sequence is held at
            # load time was not enough: it missed the accessions whose sequences
            # are fetched afterwards (2,206 of 7,219 in the 2026-11-13 run, 27% of
            # sites). A genuinely empty map is recomputed to empty, which is cheap.
            stale = [k for k, v in self._maps.items() if not v]
            for k in stale:
                del self._maps[k]
            if stale and self.verbose:
                print(f"  dropped {len(stale)} empty maps (rebuilt on demand, local CPU only)")
        except Exception as exc:                                  # pragma: no cover
            print(f"  ⚠  numbering cache unreadable ({exc}); starting empty.")

    def save(self, path: Optional[str] = None) -> None:
        """Persist fetched sequences and built maps."""
        path = path or self.cache_path
        if not path:
            return
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        tmp = path + ".tmp"
        with open(tmp, "wb") as fh:
            pickle.dump({"uniprot_seq": self._uniprot_seq,
                         "maps": {k: v for k, v in self._maps.items() if v},  # never persist {}
                         "sifts": self._sifts}, fh)
        os.replace(tmp, path)             # atomic: an interrupted save cannot truncate the cache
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

    @staticmethod
    def _retry_after(resp) -> float:
        """Seconds named by a Retry-After header, or 0 (HTTP-date form is ignored)."""
        try:
            return max(0.0, float(resp.headers.get("Retry-After", 0)))
        except Exception:
            return 0.0

    def uniprot_sequence(self, accession: str) -> str:
        """Canonical sequence for ``accession`` (``""`` when unavailable).

        Returns ``""`` for two different reasons, kept apart on purpose:

        * UniProt answered and there is no sequence (404 and similar): the
          accession goes into ``_failed_fetch`` and is not asked for again.
        * UniProt did NOT answer (429, 5xx, timeout, connection error) after
          ``max_retries`` pauses: the accession goes into ``_refused`` and is asked
          for again by the next :meth:`prefetch`. It is never recorded as
          unavailable, because nothing was learnt about it.
        """
        acc = str(accession or "").split("-")[0].strip()
        if not acc:
            return ""
        if acc in self._uniprot_seq:
            return self._uniprot_seq[acc]
        if acc in self._failed_fetch:
            return ""
        if not self.allow_fetch:
            return ""          # read-only bridge: the cache is the whole truth

        status = None
        for attempt in range(self.max_retries + 1):
            retry_after = 0.0
            try:
                resp = self.session.get(UNIPROT_FASTA_URL.format(acc=acc),
                                        timeout=self.timeout)
                self.n_fetched += 1
                status = resp.status_code
                if status == 200 and resp.text.startswith(">"):
                    seq = "".join(resp.text.splitlines()[1:]).strip()
                    self._uniprot_seq[acc] = seq
                    self._refused.discard(acc)
                    time.sleep(self.sleep)
                    return seq
                if status not in TRANSIENT_STATUSES:
                    self._failed_fetch.add(acc)       # a real answer: no such sequence
                    self._refused.discard(acc)
                    if self.verbose:
                        print(f"  ⚠  UniProt sequence unavailable for {acc} "
                              f"(HTTP {status})")
                    return ""
                retry_after = self._retry_after(resp)
            except Exception:
                status = None                         # timeout / connection error
            if attempt < self.max_retries:
                if status == 429:                     # slow down for the rest of the run
                    self.sleep = min(max(self.sleep * 2, 0.25), 2.0)
                time.sleep(min(max(retry_after, self.retry_pause * 2 ** attempt), 120.0))

        self._refused.add(acc)
        if self.verbose:
            print(f"  ⚠  UniProt did not answer for {acc} "
                  f"({'HTTP ' + str(status) if status else 'no response'}) after "
                  f"{self.max_retries + 1} attempts; NOT recorded as unavailable, "
                  f"will be retried")
        return ""

    def pending(self, accessions: Iterable[str]) -> List[str]:
        """Accessions with neither a held sequence nor a definitive 'no such sequence'."""
        accs = sorted({str(a).split("-")[0].strip() for a in accessions if a})
        return [a for a in accs
                if a not in self._uniprot_seq and a not in self._failed_fetch]

    @property
    def refused(self) -> List[str]:
        """Accessions whose last attempt got no answer (sorted)."""
        return sorted(self._refused)

    def _prefetch_pass(self, accs: List[str]) -> None:
        todo = self.pending(accs)
        if not todo:
            return
        if self.verbose:
            print(f"  fetching {len(todo)} canonical sequences "
                  f"({len(accs) - len(todo)} already cached)…")
        consecutive = 0
        for i, acc in enumerate(todo, 1):
            self.uniprot_sequence(acc)
            consecutive = consecutive + 1 if acc in self._refused else 0
            if self.circuit_breaker and consecutive >= self.circuit_breaker:
                if self.verbose:
                    print(f"  ⚠  {consecutive} requests in a row went unanswered; "
                          f"ending this pass ({len(todo) - i} not attempted)")
                break
            if self.verbose and i % 25 == 0:
                print(f"    {i}/{len(todo)}")
        if self.verbose:
            print(f"  done ({len(self._uniprot_seq)} sequences held, "
                  f"{len(self._failed_fetch)} unavailable, "
                  f"{len(self.pending(accs))} still to fetch)")

    def prefetch(self, accessions: Iterable[str],
                 retry_rounds: int = 0,
                 round_pause: float = 30.0) -> dict:
        """Fetch every accession's canonical sequence (progress printed).

        With ``retry_rounds > 0`` the accessions UniProt did not answer are asked
        for again, alone, after a pause that doubles each round (``round_pause``,
        capped at 300 s). A pass ends early after ``circuit_breaker`` unanswered
        requests in a row, so a rate-limit storm costs a pause, not hours of
        per-request retries.

        Returns ``{"requested", "held", "unavailable", "pending", "n_fetched"}``;
        ``pending`` counts accessions still without an answer, which a caller
        that needs complete coverage must treat as a failure.
        """
        accs = sorted({str(a).split("-")[0].strip() for a in accessions if a})
        if not self.pending(accs):
            if self.verbose:
                print(f"  all {len(accs)} canonical sequences already cached")
        elif not self.allow_fetch:
            if self.verbose:
                print(f"  ⚠  {len(self.pending(accs))} of {len(accs)} canonical "
                      f"sequences are not in the cache; re-run {PIPELINE_STEP}")
        else:
            self._prefetch_pass(accs)
            for rnd in range(1, retry_rounds + 1):
                if not self.pending(accs):
                    break
                pause = min(round_pause * 2 ** (rnd - 1), 300.0)
                if self.verbose:
                    print(f"\n  {len(self.pending(accs))} accession(s) without an answer "
                          f"(round {rnd}/{retry_rounds}); waiting {pause:.0f}s, then "
                          f"asking again for only those")
                time.sleep(pause)
                self._prefetch_pass(accs)
        return {
            "requested": len(accs),
            "held": sum(1 for a in accs if a in self._uniprot_seq),
            "unavailable": sum(1 for a in accs if a in self._failed_fetch),
            "pending": len(self.pending(accs)),
            "n_fetched": self.n_fetched,
        }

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
            # No sequence is not a property of the construct, so it is NOT cached:
            # an empty map stored here outlives the missing sequence and is never
            # rebuilt once the sequence arrives (a cache with thousands of
            # sequences and almost no usable maps).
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
        """:meth:`map_positions` for raw ``residues_involvement_entityseq`` labels."""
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
# Per-site frame column names, newest first.  v1.1 renamed these to carry the
# numbering frame in the name; the old names are still accepted so the audit
# works on a frame built before the rename.  Silently reading neither is the
# failure this list exists to prevent: it returned an empty panel while every
# other section carried on, which looked like "no sites have lettered labels"
# rather than "the column is called something else now".
_LABEL_COLS = ("residues_entityseq", "residues")
_SEQUENCE_COLS = ("sequence_construct", "sequence")


def _first_present(row, names, default=None):
    """Value of the first attribute in `names` that exists and is not None."""
    for name in names:
        value = getattr(row, name, None)
        if value is not None:
            return value
    return default


def numbering_audit(site_df: pd.DataFrame,
                    bridge: NumberingBridge,
                    label_col: str | None = None,
                    min_labels: int = 3,
                    prefetch: bool = True) -> pd.DataFrame:
    """Per-site frame check: which numbering do the residue labels live in?

    ``label_col`` defaults to whichever of ``residues_entityseq`` (v1.1) or
    ``residues`` (v1.0) the frame actually carries; pass it explicitly to force
    one. The construct sequence is read from ``sequence_construct`` or
    ``sequence`` by the same rule.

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

    # Resolve the label column once, against the frame's actual columns.
    label_cols = (label_col,) if label_col else _LABEL_COLS
    present = [c for c in label_cols if c in site_df.columns]
    if not present:
        raise KeyError(
            f"numbering_audit: none of {list(label_cols)} is a column of the "
            f"site frame (it has {list(site_df.columns)[:12]}...). The v1.1 "
            f"rename moved 'residues' to 'residues_entityseq'."
        )

    rows = []
    for r in site_df.itertuples():
        labels = _first_present(r, present) or []
        pairs = parse_residue_labels(labels)
        pairs = [(p, aa) for p, aa in pairs if aa is not None]
        if len(pairs) < min_labels:
            continue

        acc = getattr(r, "uniprot_id", None)
        ent_seq = _first_present(r, _SEQUENCE_COLS, "") or ""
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
        worst = (unmappable.groupby(["uniprot_id", "protein_name"], dropna=False)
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
    """Counts of sites/proteins whose positions are usable in UniProt space.

    The empty case returns every key the populated case does, so a caller
    formatting the report cannot die with a KeyError on an empty panel — which
    is exactly how the v1.1 column rename surfaced, several cells after the
    cause.
    """
    if audit_df.empty:
        return {"n_sites": 0, "n_usable": 0, "frac_usable": float("nan"),
                "n_proteins": 0, "n_proteins_usable": 0,
                "unusable_proteins": []}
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


# --------------------------------------------------------------------------- #
# Writing the UniProt frame upstream, onto df_final
# --------------------------------------------------------------------------- #
#
# Until now the construct -> UniProt conversion happened in each analysis
# notebook that needed it. That worked, but it meant every consumer had to
# know that `residues_involvement_entityseq` is not comparable with external
# annotation, and had to remember to convert. A consumer who forgets gets
# plausible-looking overlap statistics that measure coincidence (§11m).
#
# Writing the converted frame onto `df_final` in the pipeline removes that
# obligation: both frames are then present, named, and carry their own
# provenance. It is purely additive — nothing is renamed or dropped — which
# the v1.1 suffix convention is what makes possible.

#: Column names produced by :func:`add_uniprot_positions`.
UNIPROT_FRAME_COLUMNS = (
    "residues_involvement_uniprot",
    "residues_involvement_uniprot_provenance",
    "residues_involvement_uniprot_unmapped",
)

#: Provenance values a site can carry. The last two are failures, and they are
#: kept distinct because they need different responses: "unvalidated" means a
#: map exists but its residue letters disagree (suspect the construct or the
#: accession), "unavailable" means no canonical sequence or no map at all
#: (suspect coverage).
PROVENANCE_VALUES = ("alignment", "identity", "sifts",
                     "unvalidated", "unavailable")

_UNIPROT_MAP_COLS = ("protein_entity_to_uniprot_primary_valid_int_only",)
_RESIDUES_COLS = ("residues_involvement_entityseq", "residues_involvement")
_ENTITY_SEQ_COLS = ("valid_entity_sequences_construct", "valid_entity_sequences")


def _entity_of(pair_key: str) -> str:
    """``"5 - bm1"`` -> ``"5"``. The pipeline's composite key (§5c)."""
    return str(pair_key).split(" - ", 1)[0].strip()


def add_uniprot_positions(
    df: pd.DataFrame,
    bridge: "NumberingBridge",
    *,
    copy: bool = True,
    include_pisa: bool = True,
    require_validated: bool = True,
    progress: bool = True,
) -> Tuple[pd.DataFrame, dict]:
    """Add the UniProt-numbered twin of every position column, in place.

    Adds three columns keyed exactly like ``residues_involvement_entityseq``
    (``"<entity_id> - <boundMoleculeId>"``):

    ``residues_involvement_uniprot``
        sorted UniProt canonical positions, as a list of ints
    ``residues_involvement_uniprot_provenance``
        how the map was obtained, or why it was not (:data:`PROVENANCE_VALUES`)
    ``residues_involvement_uniprot_unmapped``
        how many entity positions had no canonical counterpart — tags,
        engineered mutations, non-canonical isoform stretches

    and, when ``include_pisa`` and a ``pisa_data`` column is present, the key
    ``ip_residues_by_entity_uniprot`` inside each ``pisa_data`` dict.

    **A site whose map cannot be validated gets an empty list, never an
    approximate position.** That is the same contract as
    :meth:`NumberingBridge.map_positions`, and it is the reason the provenance
    column exists: a consumer can tell "this protein has no annotation here"
    from "we could not convert this site", which a bare empty list cannot.

    Returns ``(df, report)``. The report is what the pipeline cell prints and
    what the manuscript quotes for conversion coverage.
    """
    if copy:
        df = df.copy()

    res_col = next((c for c in _RESIDUES_COLS if c in df.columns), None)
    if res_col is None:
        raise KeyError(
            "add_uniprot_positions needs 'residues_involvement_entityseq' "
            f"(or the v1.0 name 'residues_involvement'); found none of "
            f"{_RESIDUES_COLS}"
        )
    seq_col = next((c for c in _ENTITY_SEQ_COLS if c in df.columns), None)
    if seq_col is None:
        raise KeyError(
            "add_uniprot_positions needs 'valid_entity_sequences_construct' "
            f"(or the v1.0 name 'valid_entity_sequences'); found none of "
            f"{_ENTITY_SEQ_COLS}"
        )
    uni_col = next((c for c in _UNIPROT_MAP_COLS if c in df.columns), None)
    if uni_col is None:
        raise KeyError(
            "add_uniprot_positions needs "
            "'protein_entity_to_uniprot_primary_valid_int_only'"
        )

    out_pos, out_prov, out_unmapped = [], [], []
    pisa_converted = 0
    stats = Counter()
    n_positions_in = n_positions_out = n_unmapped_total = 0

    pisa_col = "pisa_data" if (include_pisa and "pisa_data" in df.columns) else None

    for row in df.itertuples(index=False):
        residues = getattr(row, res_col, None) or {}
        seqs = getattr(row, seq_col, None) or {}
        unis = getattr(row, uni_col, None) or {}
        pdb_id = getattr(row, "pdb_id", None)

        pos_map, prov_map, unmapped_map = {}, {}, {}
        if isinstance(residues, dict):
            for key, labels in residues.items():
                entity = _entity_of(key)
                uid = unis.get(entity) if isinstance(unis, dict) else None
                seq = seqs.get(entity) if isinstance(seqs, dict) else None
                n_in = len(labels or [])
                n_positions_in += n_in
                if not uid or not seq:
                    pos_map[key] = []
                    prov_map[key] = "unavailable"
                    unmapped_map[key] = n_in
                    stats["unavailable"] += 1
                    n_unmapped_total += n_in
                    continue
                mapped, n_unmapped, provenance = bridge.map_labels(
                    uid, seq, labels, pdb_id=pdb_id, entity_id=entity,
                    require_validated=require_validated,
                )
                pos_map[key] = sorted(int(p) for p in mapped)
                prov_map[key] = provenance
                unmapped_map[key] = int(n_unmapped)
                stats[provenance] += 1
                n_positions_out += len(mapped)
                n_unmapped_total += int(n_unmapped)

        out_pos.append(pos_map)
        out_prov.append(prov_map)
        out_unmapped.append(unmapped_map)

        # --- the PISA interface residues, same treatment -------------------
        if pisa_col is not None:
            pdata = getattr(row, pisa_col, None)
            if isinstance(pdata, dict):
                ip = pdata.get("ip_residues_by_entity_entityseq") or \
                     pdata.get("ip_residues_by_entity")
                if isinstance(ip, dict) and ip:
                    conv = {}
                    for entity, positions in ip.items():
                        uid = unis.get(str(entity)) if isinstance(unis, dict) else None
                        seq = seqs.get(str(entity)) if isinstance(seqs, dict) else None
                        if not uid or not seq:
                            conv[str(entity)] = []
                            continue
                        mapped, _, _ = bridge.map_positions(
                            uid, seq, positions, pdb_id=pdb_id,
                            entity_id=entity,
                            require_validated=require_validated,
                        )
                        conv[str(entity)] = sorted(int(p) for p in mapped)
                    pdata["ip_residues_by_entity_uniprot"] = conv
                    pisa_converted += 1

    df["residues_involvement_uniprot"] = out_pos
    df["residues_involvement_uniprot_provenance"] = out_prov
    df["residues_involvement_uniprot_unmapped"] = out_unmapped

    n_sites = int(sum(stats.values()))
    ok = int(sum(stats[k] for k in ("alignment", "identity", "sifts")))
    report = {
        "n_rows": int(len(df)),
        "n_sites": n_sites,
        "n_sites_converted": ok,
        "frac_sites_converted": ok / n_sites if n_sites else float("nan"),
        "by_provenance": dict(stats),
        "n_positions_in": n_positions_in,
        "n_positions_out": n_positions_out,
        "n_positions_unmapped": n_unmapped_total,
        "n_pisa_rows_converted": pisa_converted,
        "require_validated": require_validated,
    }
    if progress:
        print(format_uniprot_frame_report(report))
    return df, report


def format_uniprot_frame_report(report: dict) -> str:
    """Printable coverage report for :func:`add_uniprot_positions`."""
    n = report.get("n_sites", 0)
    lines = [
        "Upstream UniProt numbering frame",
        "",
        f"  rows processed            : {report['n_rows']:>8,}",
        f"  (entity, bound-molecule) sites : {n:>3,}",
        f"  converted with a validated map : "
        f"{report['n_sites_converted']:,} ({report['frac_sites_converted']:.1%})",
        "",
        "  by provenance:",
    ]
    for k in PROVENANCE_VALUES:
        v = report.get("by_provenance", {}).get(k, 0)
        if v:
            lines.append(f"    {k:<14}{v:>8,}")
    lines += [
        "",
        f"  entity positions in       : {report['n_positions_in']:>8,}",
        f"  UniProt positions out     : {report['n_positions_out']:>8,}",
        f"  no canonical counterpart  : {report['n_positions_unmapped']:>8,}"
        "   (tags, engineered mutations, isoform stretches)",
    ]
    if report.get("n_pisa_rows_converted"):
        lines.append(
            f"  pisa_data rows converted  : "
            f"{report['n_pisa_rows_converted']:>8,}"
            "   (ip_residues_by_entity_uniprot)")
    lines += [
        "",
        "  A site with an unvalidated or unavailable map gets an EMPTY list,",
        "  never an approximate position. Read the provenance column before",
        "  treating an empty list as 'no residues here'.",
    ]
    unav = report.get("by_provenance", {}).get("unavailable", 0)
    unval = report.get("by_provenance", {}).get("unvalidated", 0)
    if n and (unav + unval) > 0.05 * n:
        lines += [
            "",
            "  ** WARNING ** more than 5% of sites did not convert. Check that",
            "     Step 5.6c prefetched every accession in this build before",
            "     quoting any comparison with external annotation.",
        ]
    return "\n".join(lines)
