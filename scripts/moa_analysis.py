"""
moa_analysis.py — checks on the mechanism-of-action call (Step 5.5b) that the
analysis notebooks run on ``df_final_all``. New in v1.2.

``size_flag_validation``
    Every entry carries ``size_excluded_bivalency`` (every bridging compound is
    lighter than the size threshold) and a contact-based ``moa_call``. A compound
    too small to hold two binding ends is expected to be ``glue_like``, so the
    flagged entries that are not are the validation exceptions.

``bm_call_table`` / ``ccd_label_conflicts``
    The call is made per bound molecule (``moa_per_bm``). The same compound (CCD)
    can reach different calls in different structures; these two functions list
    which CCDs do, with the PDB IDs behind each label.

All functions take the frame ``df_final_all`` (or any Step 6 subset: they use only
the ``moa_*`` columns, ``pdb_id`` and ``size_excluded_bivalency``).
"""
from __future__ import annotations

from typing import Any

import pandas as pd

SIZE_FLAG = "size_excluded_bivalency"
CALL_ORDER = ["glue_like", "bivalent_like", "ambiguous"]
DECIDED = ("glue_like", "bivalent_like")


def _as_list(v: Any) -> list:
    if isinstance(v, (list, tuple)):
        return list(v)
    return []


def bm_call_table(df: pd.DataFrame) -> pd.DataFrame:
    """One row per (entry, bridging bound molecule) with its own call.

    Columns: pdb_id, bm_id, ccd_code, bm_call, bm_basis, rule, bm_size_excluded,
    entry_call, entry_bm_id, is_entry_basis (the bound molecule the entry call
    rests on).
    """
    rows = []
    for rec in df[["pdb_id", "moa_call", "moa_bm_id", "moa_per_bm"]].itertuples(index=False):
        for bm in _as_list(rec.moa_per_bm):
            rows.append({
                "pdb_id": rec.pdb_id,
                "bm_id": bm.get("bm_id"),
                "ccd_code": str(bm.get("ccd_code") or "").upper(),
                "bm_call": bm.get("moa_call"),
                "bm_basis": bm.get("moa_basis"),
                "rule": bm.get("rule"),
                "bm_size_excluded": bool(bm.get("size_excluded", False)),
                "entry_call": rec.moa_call,
                "entry_bm_id": rec.moa_bm_id,
                "is_entry_basis": bm.get("bm_id") == rec.moa_bm_id,
            })
    cols = ["pdb_id", "bm_id", "ccd_code", "bm_call", "bm_basis", "rule",
            "bm_size_excluded", "entry_call", "entry_bm_id", "is_entry_basis"]
    return pd.DataFrame(rows, columns=cols)


def size_flag_validation(df: pd.DataFrame) -> dict:
    """The validation check: size-excluded compounds should be glue-like.

    Returns
    -------
    dict with
      ``n_entries``, ``n_flagged``, ``n_flagged_glue_like``, ``share_glue_like``
      ``by_call``   crosstab flag x moa_call (entry level, with margins)
      ``by_basis``  crosstab flag x moa_basis (entry level, with margins)
      ``bm_by_call`` crosstab of the same at bound-molecule level
      ``exceptions`` flagged entries whose call is not glue_like, with the
                     evidence, so that each can be inspected
      ``passed``    True when there are no exceptions
    """
    flag = df[SIZE_FLAG].astype(bool)
    n_flag = int(flag.sum())
    glue = flag & (df["moa_call"] == "glue_like")
    by_call = pd.crosstab(df[SIZE_FLAG], df["moa_call"], margins=True)
    by_basis = pd.crosstab(df[SIZE_FLAG], df["moa_basis"], margins=True)

    bm = bm_call_table(df)
    bm_by_call = (pd.crosstab(bm["bm_size_excluded"], bm["bm_call"], margins=True)
                  if len(bm) else pd.DataFrame())

    exc = df.loc[flag & ~glue,
                 [c for c in ("pdb_id", "moa_call", "moa_basis", "moa_bm_id",
                              "moa_evidence", "moa_n_bm", "moa_bm_disagreement")
                  if c in df.columns]].copy()
    if "moa_evidence" in exc.columns:
        exc["moa_evidence"] = exc["moa_evidence"].map(
            lambda v: "; ".join(map(str, v)) if isinstance(v, (list, tuple)) else v)
    # the CCD behind the call
    if len(bm) and len(exc):
        key = bm[bm["is_entry_basis"]].drop_duplicates("pdb_id").set_index("pdb_id")
        exc["ccd_code"] = exc["pdb_id"].map(key["ccd_code"])
    exc = exc.sort_values(["moa_call", "moa_basis", "pdb_id"]).reset_index(drop=True)
    return {
        "n_entries": len(df), "n_flagged": n_flag,
        "n_flagged_glue_like": int(glue.sum()),
        "share_glue_like": (int(glue.sum()) / n_flag) if n_flag else float("nan"),
        "by_call": by_call, "by_basis": by_basis, "bm_by_call": bm_by_call,
        "exceptions": exc, "passed": len(exc) == 0,
    }


def ccd_label_conflicts(bm: pd.DataFrame, decided_only: bool = False,
                        min_structures: int = 2) -> pd.DataFrame:
    """CCDs that act under more than one moa label, with the PDB IDs per label.

    Parameters
    ----------
    bm : output of ``bm_call_table``.
    decided_only : if True, only ``glue_like`` and ``bivalent_like`` count as labels
        (an ``ambiguous`` bound molecule is then no label at all: it is often
        missing contacts rather than a property of the compound).
    min_structures : a CCD needs at least this many structures to be assessed.

    Returns one row per conflicting CCD: ccd_code, n_structures, n_bound_molecules,
    labels (tuple), n_labels, one count column and one PDB-ID column per label
    (``n_<label>``, ``pdb_ids_<label>``), ``minority_label`` (the label with the
    fewest structures) and ``n_structures_internal_conflict`` (structures in which
    two bound molecules of this one compound already disagree; such a structure is
    listed under both labels).
    """
    t = bm.copy()
    t = t[t["ccd_code"] != ""]
    if decided_only:
        t = t[t["bm_call"].isin(DECIDED)]
    t = t[t["bm_call"].notna()]
    rows = []
    for ccd, g in t.groupby("ccd_code"):
        n_struct = g["pdb_id"].nunique()
        labels = [l for l in CALL_ORDER if l in set(g["bm_call"])]
        if n_struct < min_structures or len(labels) < 2:
            continue
        rec = {"ccd_code": ccd, "n_structures": n_struct,
               "n_bound_molecules": len(g), "labels": tuple(labels),
               "n_labels": len(labels)}
        per = {}
        for l in CALL_ORDER:
            ids = sorted(g.loc[g["bm_call"] == l, "pdb_id"].unique())
            rec[f"n_{l}"] = len(ids)
            rec[f"pdb_ids_{l}"] = ", ".join(ids)
            per[l] = len(ids)
        rec["minority_label"] = min((l for l in labels), key=lambda l: (per[l], l))
        # structures whose own bound molecules of this compound disagree
        rec["n_structures_internal_conflict"] = int(
            (g.groupby("pdb_id")["bm_call"].nunique() > 1).sum())
        rows.append(rec)
    cols = (["ccd_code", "n_structures", "n_bound_molecules", "labels", "n_labels"]
            + [f"n_{l}" for l in CALL_ORDER] + [f"pdb_ids_{l}" for l in CALL_ORDER]
            + ["minority_label", "n_structures_internal_conflict"])
    out = pd.DataFrame(rows, columns=cols)
    if len(out):
        out = out.sort_values(["n_labels", "n_structures", "ccd_code"],
                              ascending=[False, False, True]).reset_index(drop=True)
    return out


def restrict_to_ccds(bm: pd.DataFrame, ccds) -> pd.DataFrame:
    """The ``bm_call_table`` rows of the given CCD codes only (for example the designed-chemistry
    scope of Step 5.6d), so that promiscuous cofactors, lipids and glycans seen in hundreds of
    structures do not set a same-compound figure."""
    return bm[bm["ccd_code"].isin(set(ccds))].reset_index(drop=True)


def ccd_label_summary(bm: pd.DataFrame, min_structures: int = 2) -> dict:
    """Counts behind the same-CCD assessment, for the all-labels and the
    decided-only reading."""
    base = bm[bm["ccd_code"] != ""]
    n_ccd = base["ccd_code"].nunique()
    multi = base.groupby("ccd_code")["pdb_id"].nunique()
    n_multi = int((multi >= min_structures).sum())
    out = {"n_ccds": int(n_ccd), f"n_ccds_{min_structures}plus_structures": n_multi}
    for name, dec in (("all_labels", False), ("decided_only", True)):
        c = ccd_label_conflicts(bm, decided_only=dec, min_structures=min_structures)
        out[name] = {
            "n_conflicting_ccds": len(c),
            "share_of_assessable": (len(c) / n_multi) if n_multi else float("nan"),
            "n_structures_in_conflicts": int(sum(c["n_structures"])) if len(c) else 0,
        }
    return out
