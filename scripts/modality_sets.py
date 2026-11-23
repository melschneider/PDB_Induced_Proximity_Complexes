"""
modality_sets.py — the modality frames the analysis notebooks work on. New in v1.2.

The pipeline (Step 6.1) writes four glue/bivalent subsets besides the covalent
hooks. They are built PER BOUND MOLECULE (CCD code + boundMoleculeId): an entry that holds
molecules of different kinds is one row in each subset one of its molecules belongs to, and
each row holds only the molecules of that subset (``subset_bm_ids``, ``subset_ccd_codes``,
``moa_bm_id``, ``moa_ccd_code``); ``outputs/bound_molecule_moa.pkl`` has one row per molecule:

    df_small_glues     150-600 Da, every moa_call             (size_excluded_bivalency)
    df_large_glues     600-1700 Da, moa_call == glue_like     (not size_excluded_bivalency)
    df_bivalent        600-1700 Da, moa_call in {bivalent_like, ambiguous}  (in memory: df_protac)
    df_mhook           covalent, 150-1700 Da

and each of the first three also as ``*_ubipathway``.

The analysis notebooks compare three **modalities**: *Molecular Glue*, *PROTAC*
(bivalent / PROTAC-like) and *Molecular Hook*. A molecular glue is a glue whatever its
size, so the glue modality here is the union of the small and the large glues. The
size class stays visible in the column ``glue_size_class`` (``small`` / ``large`` /
``both``, the last for the few entries that hold a small and a large glue), so that
any figure can split the glues by size without a second load.

``load_peptide_frame`` loads the peptide-ligand subset (``df_peptide``), which is defined by a
label (a peptide bridging compound), cuts across the modalities and is not one of them.

``load_modality_frames`` is the one place that defines this, so that all six
notebooks agree on what "Molecular Glue" means.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

GLUE = "Molecular Glue"
PROTAC = "PROTAC"
HOOK = "Molecular Hook"

# modality label -> files, for the two scopes the notebooks use
_FILES = {
    False: {"small": "df_small_glues.pkl", "large": "df_large_glues.pkl",
            "bivalent": "df_bivalent.pkl", "hook": "df_mhook.pkl"},
    True: {"small": "df_small_glues_ubipathway.pkl",
           "large": "df_large_glues_ubipathway.pkl",
           "bivalent": "df_protac_ubipathway.pkl",
           "hook": "df_mhook_ubipathway.pkl"},
}


# every v1.2 subset carries these (Step 5.5b); a v1.1 file with the same name does not
_REQUIRED_COLUMNS = ("moa_call", "size_excluded_bivalency")


def _row_key(df: pd.DataFrame) -> pd.Series:
    """A row's identity: its entry and, for per-molecule subsets (Step 6.1 of v1.2), the
    bound molecules it holds (``subset_bm_ids``)."""
    if "subset_bm_ids" not in df.columns:
        return df["pdb_id"].astype(str)
    held = df["subset_bm_ids"].map(
        lambda v: ",".join(sorted(map(str, v))) if isinstance(v, (list, tuple)) else "")
    return df["pdb_id"].astype(str) + "|" + held


def union_glues(small: pd.DataFrame, large: pd.DataFrame) -> pd.DataFrame:
    """Small and large glues as one frame.

    The subsets are built per bound molecule: an entry with a small glue and a large glue is
    one row in each set, each holding only its own molecule (``subset_bm_ids``). Those are two
    different molecules, so the union keeps both rows (one entry can therefore appear twice in
    the glue frame; count ``pdb_id`` with ``nunique``). A molecule in both sets (a compound of
    exactly 600 Da) is one row. Frames without ``subset_bm_ids`` (written by an earlier
    version) are united per entry, as before.

    ``glue_size_class``: ``small`` (only in the small set), ``large`` (only in the
    large set) or ``both`` (the same row in both).
    """
    s_keys, l_keys = set(_row_key(small)), set(_row_key(large))
    both = s_keys & l_keys
    out = pd.concat([small, large], ignore_index=True)
    keys = _row_key(out)
    out = out[~keys.duplicated(keep="first")].reset_index(drop=True)
    keys = _row_key(out)
    out["glue_size_class"] = keys.map(
        lambda k: "both" if k in both else ("small" if k in s_keys else "large"))
    return out


def _read(out_dir: Path, name: str) -> pd.DataFrame:
    path = out_dir / name
    if not path.exists():
        raise FileNotFoundError(
            f"{path} not found. The glue subsets were renamed and split in v1.2 "
            "(df_mglue -> df_small_glues + df_large_glues). Re-run the main pipeline "
            "from Step 5.5b (the Step 5.5 contact profiles can be reused) through "
            "Step 6.1.")
    df = pd.read_pickle(path)
    missing = [c for c in _REQUIRED_COLUMNS if c not in df.columns]
    if missing:
        # df_bivalent.pkl, df_protac_ubipathway.pkl and df_mhook*.pkl carry the same
        # names as in v1.1, where they were 700-1700 Da sets without a mechanism call.
        raise ValueError(
            f"{path} has no column {missing}: it was written by a pipeline older than "
            "v1.2 (names unchanged, contents different: 700 Da boundary, no moa_call). "
            "Re-run the main pipeline from Step 5.5b through Step 6.1 and delete the "
            "old file.")
    return df


def load_modality_frames(out_dir: str | Path = "../outputs", ups: bool = True) -> dict:
    """Load the modality frames.

    Returns a dict with ``glue`` (small + large, ``glue_size_class``), ``small``,
    ``large``, ``protac`` and ``hook``. Each carries ``modality``; the three
    modality frames are the ones the notebooks concatenate.
    """
    out = Path(out_dir)
    f = _FILES[bool(ups)]
    small, large = _read(out, f["small"]), _read(out, f["large"])
    protac, hook = _read(out, f["bivalent"]), _read(out, f["hook"])
    glue = union_glues(small, large)
    glue["modality"] = GLUE
    protac = protac.copy(); protac["modality"] = PROTAC
    hook = hook.copy(); hook["modality"] = HOOK
    small = small.copy(); small["modality"] = GLUE
    large = large.copy(); large["modality"] = GLUE
    return {"glue": glue, "small": small, "large": large,
            "protac": protac, "hook": hook}


def load_peptide_frame(out_dir: str | Path = "../outputs", ups: bool = False) -> pd.DataFrame:
    """The peptide-ligand subset (Step 6.1): entries with a peptide bridging compound (``peptide_ligand``).

    It is a label-defined subset that cuts across the modalities, not a fourth modality: the
    same entry can also be in a glue, bivalent or hook frame (with its other molecules). It has the entry-quality gates
    of the core sets (``MIN_RESIDUE_CONTACTS`` and ligand frequency <= 60) and no weight band.
    """
    name = "df_peptide_ubipathway.pkl" if ups else "df_peptide.pkl"
    path = Path(out_dir) / name
    if not path.exists():
        raise FileNotFoundError(f"{path} not found: re-run Step 5.6d and Step 6.1 (peptide_ligand "
                                "and the peptide subsets are new in v1.2.0).")
    df = pd.read_pickle(path)
    if "peptide_ligand" not in df.columns:
        raise ValueError(f"{path} has no peptide_ligand column: it was written before the label existed.")
    return df


def overlap_report(frames: dict) -> str:
    """Entries that are in more than one modality frame (the sets can overlap)."""
    ids = {k: set(frames[k]["pdb_id"]) for k in ("glue", "protac", "hook")}
    lines = ["Overlap between modality frames (entries; each row holds only its own bound molecules):"]
    pairs = (("glue", "protac"), ("glue", "hook"), ("protac", "hook"))
    for a, b in pairs:
        lines.append(f"  {a:<7} & {b:<7}: {len(ids[a] & ids[b]):>5,}")
    g = frames["glue"]["glue_size_class"].value_counts()
    lines.append("  glue size class: " + ", ".join(f"{k} {v:,}" for k, v in g.items()))
    return "\n".join(lines)
