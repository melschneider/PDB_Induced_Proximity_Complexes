"""
How Step 4 reads the binding-sites answers for one entry.

Step 4 asks PDBe's binding-sites endpoint once per protein entity. An entry whose
requests were not answered must not be mistaken for an entry with no bridging
ligand, so such an entry is left out of the cache and counted (`assumptions.md`
§37). But one kind of "not answered" is a real, stable answer:

**PDBe has no binding-site record for the entry.** On release 2026-11-18, 53
entries answered HTTP 404 for every one of their protein entities, while the
molecules endpoint answered 200 for the same entries, and a re-check gave the
same result. They are recent cryo-EM assemblies with 2 to 38 protein entities
(photosystems and similar, admitted once Step 2 read the weights of their
chlorophylls and iron-sulfur clusters; §41) and one older entry, 3ksq. With no
binding-site record, Step 4 cannot find a bridging molecule in them, on this
release or on a re-run.

The rule, deliberately narrow:

* every protein-entity request answered 404, and the molecules endpoint
  answering 200 for the entry  ->  ``"no_site_data"``: answered, no binding-site
  record. Counted separately and not as missing; the entry is not in the build.
  Not cached either, so it is asked again on every run and an outage can never
  be stored as "no data".
* any exception, bad JSON or non-404 error, or a 404 for only SOME entities
  ->  ``"failed"``: unanswered, not cached, counted against the 0.2% limit.
  A partial 404 stays a failure because the 2026-11-25 outage looked like that.
* otherwise  ->  ``"ok"``.

A binding-sites outage that kept the molecules endpoint up would pass the first
test, so the share of ``no_site_data`` entries has its own limit in Step 4
(``STEP4_MAX_NO_SITE_DATA_FRAC``, 1%): on 2026-11-18 it is 0.4%; an outage like
2026-11-25's (1,181 of 13,384 entries) is 8.8%.
"""

from __future__ import annotations

from collections.abc import Sequence

OK = "ok"
FAILED = "failed"
NO_SITE_DATA = "no_site_data"


def classify_entry_outcome(statuses: Sequence[object], n_entities: int,
                           molecules_ok: bool | None) -> str:
    """Classify one entry from the outcome of each of its protein-entity requests.

    ``statuses`` holds one item per entity request: the HTTP status as an int, or a
    string for an exception or bad JSON. ``molecules_ok`` is whether the molecules
    endpoint answered 200 with this entry; None when it was not asked.
    """
    statuses = list(statuses)
    if not statuses:
        return FAILED if n_entities else OK
    if all(s == 200 for s in statuses):
        return OK
    all_404 = len(statuses) == n_entities and all(s == 404 for s in statuses)
    if all_404 and molecules_ok:
        return NO_SITE_DATA
    return FAILED


def needs_molecules_check(statuses: Sequence[object], n_entities: int) -> bool:
    """True when only the molecules endpoint can tell no-data from an outage."""
    statuses = list(statuses)
    return bool(statuses) and len(statuses) == n_entities and all(s == 404 for s in statuses)
