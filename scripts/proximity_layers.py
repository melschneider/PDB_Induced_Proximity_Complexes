"""Which chemistry bridges the proteins: designed compounds, endogenous molecules, additives.

The designed-chemistry scope rule (``designed_chemistry.py``, pipeline Step 5.6d) splits the
bridging compounds into those in scope and those out of it. Out of scope is not one thing.
It holds the cell's own molecules (cofactors, lipids, glycans, haems, carotenoids, metal
clusters), which bridge proteins in nature, and the additives of structure determination
(detergents, polyethylene glycols), which bridge them only in the experiment. This module
names the two, so that the endogenous bridges can be analysed as a layer of induced
proximity in their own right rather than as background.

Every function reads the verdict table ``compound_designed_chemistry`` (one row per CCD
code) and, where molecules are concerned, the per-molecule table ``bound_molecule_moa`` and
the ``moa_per_bm`` column of ``df_final_all``. Nothing is fetched.

Layers, decided per compound in this order:

``designed``
    in the designed-chemistry scope (``is_designed_chemistry``).
``additive``
    out of scope and caught by the named steroidal-detergent list or by the ``detergent`` or
    ``polyether`` substructure family: a solubilisation or crystallisation additive.
``endogenous``
    out of scope, not an additive, and either of chemical class cofactor, lipid or
    saccharide (ClassyFire / PDBe cofactor classes, Step 5.6b), caught by a substructure
    family of natural chemistry (``tetrapyrrole``, ``metal_cluster``, ``polyene``,
    ``prenyl``, ``acyl_lipid``, ``glycerolipid``, ``glycan``), or on the named-lipid list
    of the scope rule (``excluded_by_named_lipid``; family ``lipid``).
``recurrent``
    out of scope for its PDB frequency alone (> 60 entries) with no class or family that
    says what it is: buffers and salts as well as metabolites that ClassyFire left
    unclassified. Reported, not interpreted.

The rule is a reading of the scope verdict, not a second scope rule: it never moves a
compound into or out of the designed scope.
"""
from __future__ import annotations

from typing import Iterable, Mapping

import numpy as np
import pandas as pd

LAYERS = ("designed", "endogenous", "additive", "recurrent")

ADDITIVE_FAMILIES = frozenset({"detergent", "polyether"})
NATURAL_CLASSES = frozenset({"cofactor", "lipid", "saccharide"})
NATURAL_FAMILIES = frozenset({"tetrapyrrole", "metal_cluster", "polyene", "prenyl",
                              "acyl_lipid", "glycerolipid", "glycan"})

# Endogenous families, first match wins. The order resolves the compounds that several
# rules catch: chlorophyll is a tetrapyrrole before it is a prenyl lipid, a carotenoid is
# an isoprenoid before it is a lipid, a glycolipid is a lipid before it is a glycan.
ENDOGENOUS_FAMILY_ORDER = (
    ("metal cluster", {"metal_cluster"}, set()),
    ("tetrapyrrole", {"tetrapyrrole"}, set()),
    ("isoprenoid", {"polyene", "prenyl"}, set()),
    ("lipid", {"acyl_lipid", "glycerolipid"}, {"lipid"}),
    ("glycan", {"glycan"}, {"saccharide"}),
    ("cofactor", set(), {"cofactor"}),
)
ENDOGENOUS_FAMILIES = tuple(name for name, _, _ in ENDOGENOUS_FAMILY_ORDER)


def substructure_families(value) -> frozenset[str]:
    """The families in a ``substructure_terms`` cell ("acyl_lipid;glycerolipid")."""
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return frozenset()
    if isinstance(value, (list, tuple, set, frozenset)):
        return frozenset(str(v).strip() for v in value if str(v).strip())
    return frozenset(t.strip() for t in str(value).replace(",", ";").split(";") if t.strip())


def _flag(row: Mapping, key: str) -> bool:
    v = row.get(key, False)
    return bool(v) if not (isinstance(v, float) and np.isnan(v)) else False


def compound_layer(row: Mapping) -> str:
    """The layer of one compound, from its row of ``compound_designed_chemistry``."""
    if _flag(row, "is_designed_chemistry"):
        return "designed"
    fams = substructure_families(row.get("substructure_terms"))
    if _flag(row, "excluded_by_list") or fams & ADDITIVE_FAMILIES:
        return "additive"
    if (str(row.get("ligand_class")) in NATURAL_CLASSES or fams & NATURAL_FAMILIES
            or _flag(row, "excluded_by_named_lipid")):
        return "endogenous"
    return "recurrent"


def endogenous_family(row: Mapping) -> str | None:
    """The family of an endogenous compound (None for any other layer)."""
    if compound_layer(row) != "endogenous":
        return None
    fams = substructure_families(row.get("substructure_terms"))
    cls = str(row.get("ligand_class"))
    for name, fam_set, cls_set in ENDOGENOUS_FAMILY_ORDER:
        if fams & fam_set or cls in cls_set:
            return name
    if _flag(row, "excluded_by_named_lipid"):
        return "lipid"                 # on the named-lipid list, no class or family
    return "other endogenous"          # unreachable while the two lists agree


def layer_table(verdicts: pd.DataFrame) -> pd.DataFrame:
    """One row per CCD code: ``layer`` and ``family`` (endogenous compounds only)."""
    rows = verdicts.to_dict("index")
    out = pd.DataFrame({
        "layer": {c: compound_layer(r) for c, r in rows.items()},
        "family": {c: endogenous_family(r) for c, r in rows.items()},
    })
    out.index.name = verdicts.index.name or "ccd"
    return out


def label_molecules(bm: pd.DataFrame, layers: pd.DataFrame,
                    ccd_col: str = "ccd_code") -> pd.DataFrame:
    """``bound_molecule_moa`` with the layer and family of each molecule's compound.

    A molecule whose compound is absent from the verdict table (it bridges nothing that
    Step 5.6d saw) is labelled ``unknown``."""
    out = bm.copy()
    out["layer"] = out[ccd_col].map(layers["layer"]).fillna("unknown")
    out["family"] = out[ccd_col].map(layers["family"])
    return out


def entries_by_layer(mol: pd.DataFrame) -> pd.DataFrame:
    """Entries holding a bridging molecule of each layer, and entries holding only that.

    Columns: ``entries`` (at least one molecule of the layer), ``only`` (every bridging
    molecule of the entry is of the layer), ``molecules``, ``compounds``."""
    per_entry = mol.groupby("pdb_id")["layer"].agg(lambda s: frozenset(s))
    rows = {}
    for lay in [*LAYERS, "unknown"]:
        sub = mol[mol["layer"] == lay]
        if sub.empty and lay == "unknown":
            continue
        rows[lay] = {
            "entries": int(sub["pdb_id"].nunique()),
            "only": int(per_entry.apply(lambda s, lay=lay: s == frozenset({lay})).sum()),
            "molecules": int(len(sub)),
            "compounds": int(sub["ccd_code"].nunique()),
        }
    return pd.DataFrame(rows).T.rename_axis("layer")


def endogenous_by_family(mol: pd.DataFrame, higher_order_col: str = "higher_order"
                         ) -> pd.DataFrame:
    """Endogenous molecules per family: compounds, molecules, entries, and the entries in
    which one of them bridges more than two proteins (``higher_order``)."""
    sub = mol[mol["layer"] == "endogenous"]
    ho = sub[higher_order_col].fillna(False).astype(bool) if higher_order_col in sub else False
    rows = {}
    for fam in ENDOGENOUS_FAMILIES:
        f = sub[sub["family"] == fam]
        fho = f[ho[f.index]] if isinstance(ho, pd.Series) else f.iloc[0:0]
        rows[fam] = {"compounds": int(f["ccd_code"].nunique()),
                     "molecules": int(len(f)),
                     "entries": int(f["pdb_id"].nunique()),
                     "entries_higher_order": int(fho["pdb_id"].nunique())}
    return pd.DataFrame(rows).T.rename_axis("family")


def per_molecule_asymmetry(df_all: pd.DataFrame, moa_col: str = "moa_per_bm"
                           ) -> pd.DataFrame:
    """One row per bound molecule from ``moa_per_bm``: hydrogen bonds to the two proteins
    that contact most ligand atoms (sides a and b), and the unsigned asymmetries.

    ``hbond_asymmetry`` = |h_a - h_b| / (h_a + h_b): 0 when the two proteins receive the same
    number of hydrogen bonds, 1 when one receives all of them; undefined without any.
    ``engaged_asymmetry`` is the same index on the ligand atoms each side engages. Both are
    computed by ``moa_classifier`` (Step 5.5b) and read here, not recomputed."""
    rows = []
    for pdb_id, per_bm in zip(df_all["pdb_id"], df_all[moa_col]):
        if isinstance(per_bm, Mapping):
            per_bm = list(per_bm.values())
        if not isinstance(per_bm, (list, tuple)):
            continue
        for d in per_bm:
            if not isinstance(d, Mapping):
                continue
            rows.append({"pdb_id": pdb_id, "bm_id": d.get("bm_id"),
                         "ccd_code": d.get("ccd_code"),
                         "n_hbond_a": d.get("n_hbond_a"), "n_hbond_b": d.get("n_hbond_b"),
                         "hbond_asymmetry": d.get("hbond_asymmetry"),
                         "engaged_asymmetry": d.get("engaged_asymmetry")})
    out = pd.DataFrame(rows, columns=["pdb_id", "bm_id", "ccd_code", "n_hbond_a",
                                      "n_hbond_b", "hbond_asymmetry", "engaged_asymmetry"])
    for c in ("n_hbond_a", "n_hbond_b", "hbond_asymmetry", "engaged_asymmetry"):
        out[c] = pd.to_numeric(out[c], errors="coerce")
    return out


def compound_medians(values: pd.DataFrame, value_col: str,
                     group_cols: Iterable[str] = ("layer", "family")) -> pd.DataFrame:
    """One value per compound: the median of ``value_col`` over its molecules, with the
    number of molecules it summarises. The compound is the unit of the layer comparison,
    because a cofactor deposited in hundreds of structures is one chemical observation."""
    keep = [c for c in group_cols if c in values.columns]
    v = values.dropna(subset=[value_col])
    out = (v.groupby(["ccd_code", *keep], dropna=False)[value_col]
            .agg(["median", "size"]).rename(columns={"median": value_col,
                                                     "size": "n_molecules"})
            .reset_index())
    return out


def named_compounds(codes: Iterable[str], verdicts: pd.DataFrame, mol: pd.DataFrame,
                    names: Mapping[str, str] | None = None) -> pd.DataFrame:
    """Status of named compounds in the build: scope verdict, entries, molecules and their
    calls, and the subsets their molecules are in. A code absent from the build is listed
    with zero entries, so a check against a list of known glues shows what is missing."""
    names = names or {}
    rows = []
    for c in codes:
        m = mol[mol["ccd_code"] == c]
        calls = m["moa_call"].value_counts().to_dict() if "moa_call" in m else {}
        subs = sorted({s for v in m.get("subsets", pd.Series(dtype=str)).dropna()
                       for s in str(v).split(";") if s})
        in_build = c in verdicts.index
        rows.append({
            "ccd_code": c, "name": names.get(c, ""),
            "in_build": in_build,
            "designed_scope": bool(verdicts.at[c, "is_designed_chemistry"]) if in_build else None,
            "entries": int(m["pdb_id"].nunique()), "molecules": int(len(m)),
            "calls": "; ".join(f"{k} {v}" for k, v in sorted(calls.items())),
            "subsets": "; ".join(subs),
        })
    return pd.DataFrame(rows)
