#!/usr/bin/env python3
"""Why did an entry drop out of Step 4?

Re-queries the PDBe binding-sites endpoint for a list of entries and reports, per
entry, what the service answers now: the HTTP status of every entity request, the
bound molecules it returns, and whether any single bound molecule contacts two or
more protein entities (the Step 4 bridging criterion).

Use it when the Step 4 pass rate moves between builds. It separates the two causes
the pipeline frame cannot tell apart:

  * the service answers with data, and the entry genuinely has no bridging molecule
    any more -> a real annotation change at PDBe;
  * the service answers with an error or an empty payload -> the entry was dropped
    for want of an answer, and the build is short by that many entries.

Run from the repository root, with the entry IDs either on the command line or in a
file, one per line:

    python scripts/step4_recheck.py 4drh 4dri 4drj 3clr 2qr1
    python scripts/step4_recheck.py --file lost_entries.txt --out outputs/step4_recheck.csv

To list the entries that a new build lost against an older one, compare the two
df_final_all tables (or their pdb_id columns) and pass the difference.
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

BINDING_SITES = ("https://www.ebi.ac.uk/pdbe/api/v2/pdb/entry/"
                 "binding_sites/{pdb_id}/{entity_id}")
MOLECULES = "https://www.ebi.ac.uk/pdbe/api/pdb/entry/molecules/{pdb_id}"


def session(total: int = 7, backoff: float = 1.0) -> requests.Session:
    """The same retry policy the pipeline's Step 4 uses."""
    s = requests.Session()
    retry = Retry(total=total, backoff_factor=backoff,
                  status_forcelist=[429, 500, 502, 503, 504],
                  respect_retry_after_header=True)
    s.mount("https://", HTTPAdapter(max_retries=retry))
    return s


def protein_entities(sess: requests.Session, pdb_id: str) -> tuple[list[str], str]:
    """Protein entity ids of an entry, and the status of the request."""
    try:
        r = sess.get(MOLECULES.format(pdb_id=pdb_id), timeout=30)
    except requests.RequestException as exc:
        return [], type(exc).__name__
    if r.status_code != 200:
        return [], str(r.status_code)
    try:
        payload = r.json()
    except ValueError:
        return [], "bad_json"
    entities = []
    for mol in payload.get(pdb_id.lower(), []):
        if str(mol.get("molecule_type", "")).lower().startswith("polypeptide"):
            entities.append(str(mol.get("entity_id")))
    return entities, "200"


def recheck(sess: requests.Session, pdb_id: str) -> dict:
    """One entry: what the binding-sites endpoint answers for each of its entities."""
    pdb_id = pdb_id.strip().lower()
    entities, mol_status = protein_entities(sess, pdb_id)
    row = {"pdb_id": pdb_id, "molecules_status": mol_status,
           "n_protein_entities": len(entities), "statuses": "", "n_empty": 0,
           "n_bound_molecules": 0, "bridging_bm": "", "is_bridging": "",
           "verdict": ""}
    if not entities:
        row["verdict"] = ("no protein entities returned"
                          if mol_status == "200" else f"molecules request {mol_status}")
        return row

    bm_to_entities: dict[str, set[str]] = defaultdict(set)
    bm_to_ccd: dict[str, str] = {}
    statuses, n_empty = [], 0
    for entity_id in entities:
        try:
            r = sess.get(BINDING_SITES.format(pdb_id=pdb_id, entity_id=entity_id),
                         timeout=30)
        except requests.RequestException as exc:
            statuses.append(f"{entity_id}:{type(exc).__name__}")
            continue
        statuses.append(f"{entity_id}:{r.status_code}")
        if r.status_code != 200:
            continue
        try:
            data = r.json()
        except ValueError:
            statuses[-1] = f"{entity_id}:bad_json"
            continue
        if not data or pdb_id not in data or "data" not in data[pdb_id]:
            n_empty += 1
            continue
        for site in data[pdb_id]["data"]:
            ccd = site.get("accession", "?")
            for res in site.get("residues", []):
                bm = (res.get("additionalData") or {}).get("boundMoleculeId")
                if bm:
                    bm_to_entities[bm].add(entity_id)
                    bm_to_ccd[bm] = ccd

    bridging = sorted(bm for bm, ents in bm_to_entities.items() if len(ents) >= 2)
    row["statuses"] = " ".join(statuses)
    row["n_empty"] = n_empty
    row["n_bound_molecules"] = len(bm_to_entities)
    row["bridging_bm"] = ",".join(f"{bm}={bm_to_ccd[bm]}" for bm in bridging)
    row["is_bridging"] = bool(bridging)

    unanswered = [s for s in statuses if not s.endswith(":200")]
    if bridging:
        row["verdict"] = "bridging molecule present — Step 4 should keep this entry"
    elif unanswered:
        row["verdict"] = f"{len(unanswered)} entity request(s) not answered"
    elif n_empty == len(entities):
        row["verdict"] = "every entity answered 200 with an EMPTY payload"
    elif n_empty:
        row["verdict"] = f"{n_empty} of {len(entities)} entities answered empty"
    else:
        row["verdict"] = "answered with data, no bridging molecule"
    return row


FIELDS = ["pdb_id", "molecules_status", "n_protein_entities", "statuses", "n_empty",
          "n_bound_molecules", "bridging_bm", "is_bridging", "verdict"]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pdb_ids", nargs="*", help="entry IDs to re-check")
    ap.add_argument("--file", help="file of entry IDs, one per line")
    ap.add_argument("--out", help="write the full table to this CSV")
    args = ap.parse_args(argv)

    ids = list(args.pdb_ids)
    if args.file:
        with open(args.file) as fh:
            ids += [ln.strip() for ln in fh if ln.strip()
                    and not ln.startswith("#")]
    ids = list(dict.fromkeys(i.lower() for i in ids))
    if not ids:
        ap.error("give at least one entry ID, on the command line or with --file")

    sess = session()
    rows = []
    for n, pdb_id in enumerate(ids, 1):
        row = recheck(sess, pdb_id)
        rows.append(row)
        print(f"[{n}/{len(ids)}] {pdb_id}  {row['verdict']}"
              + (f"  [{row['bridging_bm']}]" if row["bridging_bm"] else ""))

    print("\nSummary:")
    tally: dict[str, int] = defaultdict(int)
    for row in rows:
        tally[row["verdict"]] += 1
    for verdict, n in sorted(tally.items(), key=lambda kv: -kv[1]):
        print(f"  {n:>5}  {verdict}")

    n_bridging = sum(1 for r in rows if r["is_bridging"] is True)
    if n_bridging:
        print(f"\n  {n_bridging} of {len(rows)} entries DO carry a bridging bound molecule "
              "right now.\n  Those were lost to unanswered or empty requests, not to a "
              "change in the data:\n  delete the release's step4_binding_sites cache and "
              "re-run Step 4.")
    else:
        print("\n  No re-checked entry carries a bridging bound molecule now. If the "
              "requests were\n  all answered with data, the loss is a real annotation "
              "change at PDBe and the build\n  is correct.")

    if args.out:
        with open(args.out, "w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=FIELDS)
            writer.writeheader()
            writer.writerows(rows)
        print(f"\nWrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
