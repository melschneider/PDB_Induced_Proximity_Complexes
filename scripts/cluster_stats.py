"""
cluster_stats.py — cluster-aware group comparisons for ProxiPDB.

WHY THIS MODULE EXISTS
----------------------
Every modality and role comparison in this project used to treat each PDB entry
(or each binding site) as an independent observation. They are not independent.
On the deposition build:

  * CRBN alone accounts for 71 of the 328 UPS-subset entries;
  * there are only 44 distinct E3/substrate receptors and 96 distinct
    (E3, target) pairs in the whole UPS subset;
  * the 14-3-3-sigma hook series contributes fifteen near-identical structures
    (7axn, 7ayf, 7az1, 7az2, 7bdp, 7bdt, 7bdy, 7bfw, 7bg3, 7bgq, 7bgr, 7bgv,
    7bgw, 7nig, 7nj6) whose binding surfaces, and therefore whose exclusion
    zones, are identical.

A congeneric series of fifteen structures on one protein pair is close to one
observation, not fifteen.  Reporting n = 172 glue sites against n = 123 PROTAC
sites and p = 4.5e-13 therefore overstates the degrees of freedom by more than
an order of magnitude.  The effect may well survive — the effect sizes are
moderate to large — but it has to be demonstrated on the independent unit.

THE INDEPENDENT UNIT
--------------------
The project's chosen unit is the **(E3, target) pair**: the biological system
being studied, regardless of how many congeneric ligands have been crystallised
against it.  `e3_target_pair_key()` derives it from `ubi_uniprots` /
`other_uniprots` and the per-entity residue counts, so it works on any frame
that carries those columns — which, per assumptions.md §15, is every modality
pickle.  It is not derived from `anchored_proteins_P1` / `recruited_proteins_P2`,
because contact rank disagrees with curated UPS membership in roughly 40% of
entries (assumptions.md §11l).

For compound-level comparisons (drug-likeness, scaffold diversity) the unit is
not a structure at all; it is the **Murcko scaffold**, because a congeneric
series shares one.  Pass `cluster_col="murcko_smiles"` there.

HOW TO USE IT
-------------
    import cluster_stats as cs

    # 1. attach the cluster label once, on the entry-level frame
    df["system_pair"] = df.apply(cs.e3_target_pair_key, axis=1)

    # 2. report the honest n BEFORE any test
    print(cs.format_nonredundant(cs.nonredundant_counts(df, cluster_col="system_pair")))

    # 3. run the comparisons inside a family, so multiplicity is handled
    fam = cs.ComparisonFamily("binding_site §5.3 interface area")
    fam.add("Molecular Glue", "PROTAC", area_df, value_col="pisa_ip_area",
            group_col="modality", cluster_col="system_pair")
    ...
    results = fam.finalize()          # BH-adjusted, tidy DataFrame
    print(cs.format_results(results))

Every comparison returns BOTH the clustered result (primary) and the
per-observation result (shown only for contrast), so the inflation is visible
rather than hidden.

No network calls.  Pure functions, covered by tests/test_cluster_stats.py.
"""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass, field
from typing import Callable, Hashable, Iterable, Sequence

import numpy as np
import pandas as pd

try:
    from scipy.stats import mannwhitneyu, wilcoxon
    _HAVE_SCIPY = True
except ImportError:                                   # pragma: no cover
    _HAVE_SCIPY = False


__all__ = [
    "e3_target_pair_key",
    "system_key",
    "attach_cluster_keys",
    "nonredundant_counts",
    "format_nonredundant",
    "collapse_to_clusters",
    "rank_biserial_from_u",
    "magnitude",
    "compare_groups",
    "cluster_permutation_test",
    "bh_adjust",
    "ComparisonFamily",
    "format_results",
    "MAGNITUDE_BOUNDS",
]


# ---------------------------------------------------------------------------
# Effect-size interpretation
# ---------------------------------------------------------------------------

# Rank-biserial correlation magnitude bands.  These reproduce the labels the
# notebooks already print (0.287 -> "small", 0.494 -> "moderate",
# 0.512 -> "large", 0.052 -> "negligible"), so switching to this module does
# not silently relabel previously reported effects.
MAGNITUDE_BOUNDS = ((0.10, "negligible"), (0.30, "small"), (0.50, "moderate"))


def magnitude(r: float) -> str:
    """Verbal magnitude for a rank-biserial correlation."""
    if r is None or (isinstance(r, float) and math.isnan(r)):
        return "undefined"
    a = abs(float(r))
    for bound, label in MAGNITUDE_BOUNDS:
        if a < bound:
            return label
    return "large"


def rank_biserial_from_u(u_stat: float, n_a: int, n_b: int) -> float:
    """
    Rank-biserial correlation from a Mann-Whitney U.

    r = 2U / (n_a * n_b) - 1, where U is the statistic for sample A.
    r = +1 means every A value exceeds every B value; 0 means the
    distributions overlap completely.
    """
    if n_a <= 0 or n_b <= 0:
        return float("nan")
    return 2.0 * float(u_stat) / (n_a * n_b) - 1.0


# ---------------------------------------------------------------------------
# Deriving the cluster label
# ---------------------------------------------------------------------------

def _entity_residue_totals(row) -> dict:
    """
    Total residue contacts per protein entity, summed over bound molecules.

    Reads `residueCounts`, whose keys are "<entity_id> - <bmId>" (space-dash-
    space; assumptions.md §5c) and whose values are per-bound-molecule counts
    since the cell-34 fix (§16 gotcha 8).
    """
    totals: dict[str, int] = {}
    counts = row.get("residueCounts") or {}
    if not isinstance(counts, dict):
        return totals
    for key, val in counts.items():
        if not isinstance(key, str) or " - " not in key:
            continue
        entity = key.split(" - ", 1)[0].strip()
        try:
            totals[entity] = totals.get(entity, 0) + int(val)
        except (TypeError, ValueError):
            continue
    return totals


def _dominant_accession(side: dict, totals: dict) -> str | None:
    """
    The accession on one side of the complex that makes the most ligand
    contacts.  `side` is `ubi_uniprots` or `other_uniprots`:
    {entity_id_str: accession_str} (§16 gotcha 6 — values are plain strings).

    Ties break on the accession string, so the key is deterministic across
    kernels.
    """
    if not isinstance(side, dict) or not side:
        return None
    ranked = sorted(
        side.items(),
        key=lambda kv: (-totals.get(str(kv[0]), 0), str(kv[1])),
    )
    return str(ranked[0][1])


def e3_target_pair_key(row, missing: str = "unassigned") -> str:
    """
    Canonical (E3, target) pair label for one entry — the project's independent
    unit of observation.

    The UPS side is taken from `ubi_uniprots` and the target side from
    `other_uniprots`, each reduced to the accession making the most ligand
    contacts, so a multi-subunit ligase (CRBN + DDB1) collapses to the subunit
    that actually engages the bridging compound rather than splitting into two
    clusters.

    Returns "<e3_accession>|<target_accession>".  When one side carries no
    annotation the two highest-contact accessions in the entry are used
    instead, and when that is impossible the entry falls back to its own
    `pdb_id` so it forms a singleton cluster rather than being silently pooled
    with unrelated entries.
    """
    totals = _entity_residue_totals(row)
    ups = row.get("ubi_uniprots") or {}
    other = row.get("other_uniprots") or {}

    e3 = _dominant_accession(ups, totals)
    target = _dominant_accession(other, totals)

    if e3 is not None and target is not None:
        return f"{e3}|{target}"

    # No UPS/target split available: fall back to the two most-contacting
    # accessions in the entry, order-normalised so A|B and B|A agree.
    primary = row.get("protein_entity_to_uniprot_primary_valid_int_only") or {}
    if isinstance(primary, dict) and len(primary) >= 2:
        ranked = sorted(
            primary.items(),
            key=lambda kv: (-totals.get(str(kv[0]), 0), str(kv[1])),
        )
        accs = sorted(str(a) for _, a in ranked[:2])
        return "|".join(accs)

    pdb_id = row.get("pdb_id")
    return f"{missing}:{pdb_id}" if pdb_id else missing


def system_key(row, missing: str = "unassigned") -> str:
    """
    A stricter alternative cluster label: the full set of UPS accessions and
    the full set of non-UPS accessions in the entry.

    Use this for a sensitivity check.  It separates CRBN+DDB1+IKZF1 from
    CRBN+DDB1+BCL6 (as `e3_target_pair_key` also does) but additionally
    separates CRBN+DDB1 from CRBN alone against the same target, so it yields
    more, smaller clusters and is the conservative-in-the-other-direction
    choice.
    """
    ups = row.get("ubi_uniprots") or {}
    other = row.get("other_uniprots") or {}
    if not isinstance(ups, dict):
        ups = {}
    if not isinstance(other, dict):
        other = {}
    u = sorted({str(v) for v in ups.values()})
    o = sorted({str(v) for v in other.values()})
    if not u and not o:
        pdb_id = row.get("pdb_id")
        return f"{missing}:{pdb_id}" if pdb_id else missing
    return f"{'+'.join(u)}|{'+'.join(o)}"


def attach_cluster_keys(
    df: pd.DataFrame,
    pair_col: str = "system_pair",
    system_col: str = "system_full",
) -> pd.DataFrame:
    """
    Add both cluster labels to an entry-level frame, in place-safe fashion.

    Returns a copy.  Call this once, immediately after loading the modality
    frames, so every downstream comparison can cluster without recomputing.
    """
    out = df.copy()
    out[pair_col] = out.apply(e3_target_pair_key, axis=1)
    out[system_col] = out.apply(system_key, axis=1)
    return out


# ---------------------------------------------------------------------------
# Honest sample sizes
# ---------------------------------------------------------------------------

def nonredundant_counts(
    df: pd.DataFrame,
    cluster_col: str = "system_pair",
    entry_col: str = "pdb_id",
    compound_col: str | None = "valid_ligand_entity_to_id",
    group_col: str | None = None,
) -> pd.DataFrame:
    """
    Report entries, independent clusters and distinct bridging compounds
    side by side — the three numbers that should accompany every n in the
    manuscript, so a reader cannot mistake 328 structures for 328 systems.

    When `group_col` is given, the counts are broken down by group as well as
    reported overall.
    """
    def _compounds(sub: pd.DataFrame) -> int:
        if compound_col is None or compound_col not in sub.columns:
            return -1
        seen: set[str] = set()
        for val in sub[compound_col].dropna():
            if isinstance(val, dict):
                seen.update(str(v) for v in val.values())
            elif isinstance(val, (list, tuple, set)):
                seen.update(str(v) for v in val)
            elif isinstance(val, str) and val:
                seen.add(val)
        return len(seen)

    def _row(label: str, sub: pd.DataFrame) -> dict:
        n_entries = sub[entry_col].nunique() if entry_col in sub.columns else len(sub)
        n_clusters = sub[cluster_col].nunique() if cluster_col in sub.columns else -1
        rec = {
            "group": label,
            "n_rows": len(sub),
            "n_entries": n_entries,
            "n_clusters": n_clusters,
            "n_compounds": _compounds(sub),
        }
        rec["entries_per_cluster"] = (
            round(n_entries / n_clusters, 2) if n_clusters and n_clusters > 0 else float("nan")
        )
        return rec

    rows = [_row("ALL", df)]
    if group_col and group_col in df.columns:
        for g, sub in df.groupby(group_col, sort=True):
            rows.append(_row(str(g), sub))
    out = pd.DataFrame(rows)
    return out.replace(-1, np.nan)


def format_nonredundant(counts: pd.DataFrame) -> str:
    """Printable block for the non-redundant counts table."""
    lines = [
        "Sample size on three units (quote all three, never n_entries alone):",
        "",
        f"  {'group':<22}{'rows':>8}{'entries':>9}{'clusters':>10}"
        f"{'compounds':>11}{'entries/cluster':>17}",
    ]
    for _, r in counts.iterrows():
        def _f(v, nd=0):
            if pd.isna(v):
                return "—"
            return f"{v:,.{nd}f}"
        lines.append(
            f"  {str(r['group']):<22}{_f(r['n_rows']):>8}{_f(r['n_entries']):>9}"
            f"{_f(r['n_clusters']):>10}{_f(r['n_compounds']):>11}"
            f"{_f(r['entries_per_cluster'], 2):>17}"
        )
    lines += [
        "",
        "  A cluster is one (E3, target) pair — the independent biological system.",
        "  entries/cluster well above 1 is the redundancy that makes per-entry",
        "  tests overstate their degrees of freedom.",
    ]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Collapsing to clusters
# ---------------------------------------------------------------------------

def collapse_to_clusters(
    df: pd.DataFrame,
    value_col: str,
    group_col: str,
    cluster_col: str = "system_pair",
    agg: str | Callable = "median",
) -> pd.DataFrame:
    """
    One value per (cluster, group): the independent observation.

    Rows with a missing value or a missing cluster label are dropped.  Returns
    a frame with columns [cluster_col, group_col, value_col, "n_collapsed"],
    the last recording how many original rows each cluster value came from —
    useful for weighting and for showing the reader where the redundancy was.
    """
    need = [c for c in (value_col, group_col, cluster_col) if c not in df.columns]
    if need:
        raise KeyError(f"collapse_to_clusters: missing column(s) {need}")

    sub = df[[cluster_col, group_col, value_col]].dropna()
    if sub.empty:
        return pd.DataFrame(columns=[cluster_col, group_col, value_col, "n_collapsed"])

    grouped = sub.groupby([cluster_col, group_col], sort=True)[value_col]
    out = grouped.agg(agg).reset_index()
    out["n_collapsed"] = grouped.size().reset_index(drop=True)
    return out


def _shared_clusters(
    collapsed: pd.DataFrame, group_a, group_b, group_col: str, cluster_col: str
) -> list:
    a = set(collapsed.loc[collapsed[group_col] == group_a, cluster_col])
    b = set(collapsed.loc[collapsed[group_col] == group_b, cluster_col])
    return sorted(a & b)


# ---------------------------------------------------------------------------
# The comparison itself
# ---------------------------------------------------------------------------

@dataclass
class Comparison:
    """One pairwise group comparison, clustered and unclustered."""
    label_a: str
    label_b: str
    value_col: str
    # clustered (primary)
    n_a: int = 0
    n_b: int = 0
    median_a: float = float("nan")
    median_b: float = float("nan")
    r: float = float("nan")
    p: float = float("nan")
    # per-observation (contrast only)
    n_a_obs: int = 0
    n_b_obs: int = 0
    median_a_obs: float = float("nan")
    median_b_obs: float = float("nan")
    r_obs: float = float("nan")
    p_obs: float = float("nan")
    # shared-cluster diagnostics
    n_shared_clusters: int = 0
    p_paired: float = float("nan")
    note: str = ""

    @property
    def magnitude(self) -> str:
        return magnitude(self.r)

    @property
    def magnitude_obs(self) -> str:
        return magnitude(self.r_obs)

    def as_dict(self) -> dict:
        return {
            "comparison": f"{self.label_a} vs {self.label_b}",
            "value": self.value_col,
            "n_a_clusters": self.n_a,
            "n_b_clusters": self.n_b,
            "median_a": self.median_a,
            "median_b": self.median_b,
            "rank_biserial_r": self.r,
            "magnitude": self.magnitude,
            "p_raw": self.p,
            "n_shared_clusters": self.n_shared_clusters,
            "p_paired_shared": self.p_paired,
            "n_a_entries": self.n_a_obs,
            "n_b_entries": self.n_b_obs,
            "r_per_entry": self.r_obs,
            "p_per_entry": self.p_obs,
            "note": self.note,
        }


def _mwu(x: Sequence[float], y: Sequence[float]) -> tuple[float, float, float]:
    """Mann-Whitney U, two-sided p, and rank-biserial r for x against y."""
    x = np.asarray([v for v in x if not pd.isna(v)], dtype=float)
    y = np.asarray([v for v in y if not pd.isna(v)], dtype=float)
    if len(x) == 0 or len(y) == 0:
        return float("nan"), float("nan"), float("nan")
    if not _HAVE_SCIPY:                                # pragma: no cover
        raise ImportError("cluster_stats needs scipy for mannwhitneyu")
    u, p = mannwhitneyu(x, y, alternative="two-sided")
    return float(u), float(p), rank_biserial_from_u(u, len(x), len(y))


def compare_groups(
    df: pd.DataFrame,
    group_a: str,
    group_b: str,
    value_col: str,
    group_col: str,
    cluster_col: str = "system_pair",
    agg: str | Callable = "median",
    min_clusters: int = 3,
) -> Comparison:
    """
    Compare two groups on `value_col`, clustering by `cluster_col` first.

    The clustered Mann-Whitney is the primary result.  The per-observation
    version is computed too and carried alongside, so the degree of
    pseudo-replication in the original analysis stays visible.

    When the same cluster appears in both groups — one (E3, target) pair
    crystallised with both a glue and a PROTAC, say — the two samples are not
    fully independent of each other.  That is reported as `n_shared_clusters`,
    and a Wilcoxon signed-rank test on the shared clusters is added as a
    secondary, properly paired, read on the same question.
    """
    cmp_ = Comparison(label_a=group_a, label_b=group_b, value_col=value_col)

    # --- per-observation (what the notebooks used to do) -------------------
    obs = df[[group_col, value_col]].dropna()
    xa_obs = obs.loc[obs[group_col] == group_a, value_col].to_numpy(dtype=float)
    xb_obs = obs.loc[obs[group_col] == group_b, value_col].to_numpy(dtype=float)
    cmp_.n_a_obs, cmp_.n_b_obs = len(xa_obs), len(xb_obs)
    if len(xa_obs) and len(xb_obs):
        cmp_.median_a_obs = float(np.median(xa_obs))
        cmp_.median_b_obs = float(np.median(xb_obs))
        _, cmp_.p_obs, cmp_.r_obs = _mwu(xa_obs, xb_obs)

    # --- clustered (the primary result) -----------------------------------
    collapsed = collapse_to_clusters(df, value_col, group_col, cluster_col, agg)
    xa = collapsed.loc[collapsed[group_col] == group_a, value_col].to_numpy(dtype=float)
    xb = collapsed.loc[collapsed[group_col] == group_b, value_col].to_numpy(dtype=float)
    cmp_.n_a, cmp_.n_b = len(xa), len(xb)

    if len(xa) < min_clusters or len(xb) < min_clusters:
        cmp_.note = (
            f"not tested: fewer than {min_clusters} independent clusters "
            f"({len(xa)} vs {len(xb)})"
        )
        if len(xa):
            cmp_.median_a = float(np.median(xa))
        if len(xb):
            cmp_.median_b = float(np.median(xb))
        return cmp_

    cmp_.median_a = float(np.median(xa))
    cmp_.median_b = float(np.median(xb))
    _, cmp_.p, cmp_.r = _mwu(xa, xb)

    # --- shared-cluster diagnostic ----------------------------------------
    shared = _shared_clusters(collapsed, group_a, group_b, group_col, cluster_col)
    cmp_.n_shared_clusters = len(shared)
    if len(shared) >= 5 and _HAVE_SCIPY:
        pa = collapsed.set_index([cluster_col, group_col])[value_col]
        try:
            d_a = np.array([pa.loc[(c, group_a)] for c in shared], dtype=float)
            d_b = np.array([pa.loc[(c, group_b)] for c in shared], dtype=float)
            if np.any(d_a - d_b):
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    cmp_.p_paired = float(wilcoxon(d_a, d_b).pvalue)
        except (KeyError, ValueError):
            pass
        cmp_.note = (
            f"{len(shared)} cluster(s) appear in both groups; paired test added"
        )

    return cmp_


def cluster_permutation_test(
    df: pd.DataFrame,
    group_a: str,
    group_b: str,
    value_col: str,
    group_col: str,
    cluster_col: str = "system_pair",
    n_perm: int = 10_000,
    agg: str | Callable = "median",
    random_state: int | None = 0,
) -> dict:
    """
    Robustness check: permute the group label at the CLUSTER level and compare
    the observed difference in cluster medians with the permutation null.

    Keeps every structure's value but never breaks a congeneric series across
    the two groups, so the null respects the dependence structure.  Slower
    than `compare_groups` and reported as a secondary.
    """
    collapsed = collapse_to_clusters(df, value_col, group_col, cluster_col, agg)
    sub = collapsed[collapsed[group_col].isin([group_a, group_b])]
    if sub.empty:
        return {"p_perm": float("nan"), "n_perm": 0, "observed": float("nan")}

    # One label per cluster; a cluster present in both groups is assigned to
    # the group holding more of its original rows.
    per_cluster = (
        sub.sort_values("n_collapsed", ascending=False)
        .drop_duplicates(subset=[cluster_col])
        .set_index(cluster_col)
    )
    labels = per_cluster[group_col].to_numpy()
    values = per_cluster[value_col].to_numpy(dtype=float)

    mask_a = labels == group_a
    if mask_a.sum() == 0 or (~mask_a).sum() == 0:
        return {"p_perm": float("nan"), "n_perm": 0, "observed": float("nan")}

    observed = float(np.median(values[mask_a]) - np.median(values[~mask_a]))
    rng = np.random.default_rng(random_state)
    n_a = int(mask_a.sum())
    count = 0
    for _ in range(n_perm):
        perm = rng.permutation(len(values))
        a = values[perm[:n_a]]
        b = values[perm[n_a:]]
        if abs(np.median(a) - np.median(b)) >= abs(observed) - 1e-12:
            count += 1
    return {
        "p_perm": (count + 1) / (n_perm + 1),
        "n_perm": n_perm,
        "observed": observed,
        "n_clusters_a": n_a,
        "n_clusters_b": int((~mask_a).sum()),
    }


# ---------------------------------------------------------------------------
# Multiplicity
# ---------------------------------------------------------------------------

def bh_adjust(pvalues: Iterable[float]) -> list[float]:
    """
    Benjamini-Hochberg adjusted p-values, NaN-safe and order-preserving.

    NaNs (untested comparisons) stay NaN and are excluded from the ranking
    rather than silently counted as a test.
    """
    p = list(pvalues)
    idx = [i for i, v in enumerate(p) if v is not None and not pd.isna(v)]
    m = len(idx)
    out: list[float] = [float("nan")] * len(p)
    if m == 0:
        return out
    order = sorted(idx, key=lambda i: p[i])
    prev = 1.0
    for rank, i in enumerate(reversed(order), start=1):
        k = m - rank + 1
        val = min(prev, float(p[i]) * m / k)
        out[i] = min(1.0, val)
        prev = out[i]
    return out


@dataclass
class ComparisonFamily:
    """
    A declared family of comparisons, so multiplicity is handled explicitly
    rather than left silent.

    The family is the unit of correction: declare one per question
    ("interface area by modality"), add every pairwise comparison that bears on
    it, then call `finalize()` to get BH-adjusted p-values.
    """
    name: str
    comparisons: list[Comparison] = field(default_factory=list)

    def add(
        self,
        group_a: str,
        group_b: str,
        df: pd.DataFrame,
        value_col: str,
        group_col: str,
        cluster_col: str = "system_pair",
        agg: str | Callable = "median",
        min_clusters: int = 3,
    ) -> Comparison:
        cmp_ = compare_groups(
            df, group_a, group_b, value_col, group_col,
            cluster_col=cluster_col, agg=agg, min_clusters=min_clusters,
        )
        self.comparisons.append(cmp_)
        return cmp_

    def finalize(self) -> pd.DataFrame:
        if not self.comparisons:
            return pd.DataFrame()
        rows = [c.as_dict() for c in self.comparisons]
        out = pd.DataFrame(rows)
        out.insert(0, "family", self.name)
        out["p_adj_bh"] = bh_adjust(out["p_raw"])
        out["significant_adj"] = out["p_adj_bh"] < 0.05
        # Reorder so the primary (clustered) result reads first.
        lead = [
            "family", "comparison", "value",
            "n_a_clusters", "n_b_clusters", "median_a", "median_b",
            "rank_biserial_r", "magnitude", "p_raw", "p_adj_bh",
            "significant_adj",
        ]
        rest = [c for c in out.columns if c not in lead]
        return out[lead + rest]


def format_results(results: pd.DataFrame, show_per_entry: bool = True) -> str:
    """
    Printable report for a finalised family.

    Prints the clustered result as the headline and the per-entry result
    underneath, labelled as inflated, so the two can never be confused.
    """
    if results.empty:
        return "No comparisons in this family."

    fam = results["family"].iloc[0]
    lines = [
        f"FAMILY: {fam}",
        f"  unit of observation : independent cluster ((E3, target) pair)",
        f"  multiplicity        : Benjamini-Hochberg within this family "
        f"({results['p_raw'].notna().sum()} tests)",
        "",
        "  PRIMARY — clustered:",
        f"    {'comparison':<36}{'n_a':>5}{'n_b':>5}{'med_a':>10}{'med_b':>10}"
        f"{'r':>8}{'magnitude':>12}{'p_adj':>11}",
    ]
    for _, r in results.iterrows():
        if pd.isna(r["p_raw"]):
            lines.append(f"    {r['comparison']:<36}  {r['note']}")
            continue
        lines.append(
            f"    {r['comparison']:<36}{int(r['n_a_clusters']):>5}"
            f"{int(r['n_b_clusters']):>5}{r['median_a']:>10.3f}"
            f"{r['median_b']:>10.3f}{r['rank_biserial_r']:>8.3f}"
            f"{r['magnitude']:>12}{r['p_adj_bh']:>11.2e}"
        )

    n_shared = int(results["n_shared_clusters"].fillna(0).max())
    if n_shared:
        lines += [
            "",
            f"  NOTE: up to {n_shared} cluster(s) appear in both groups of a "
            f"comparison, so the",
            "    two samples are not fully independent of each other.  "
            "p_paired_shared in the",
            "    returned frame is a Wilcoxon signed-rank test on those shared "
            "clusters only.",
        ]

    if show_per_entry:
        lines += [
            "",
            "  FOR CONTRAST — per entry (inflated; do not quote):",
            f"    {'comparison':<36}{'n_a':>5}{'n_b':>5}{'r':>8}{'p_raw':>11}",
        ]
        for _, r in results.iterrows():
            if pd.isna(r["p_per_entry"]):
                continue
            lines.append(
                f"    {r['comparison']:<36}{int(r['n_a_entries']):>5}"
                f"{int(r['n_b_entries']):>5}{r['r_per_entry']:>8.3f}"
                f"{r['p_per_entry']:>11.2e}"
            )
        lines += [
            "",
            "    The per-entry p-values treat every congeneric structure as an",
            "    independent observation.  They are shown so the size of that",
            "    inflation is visible, and are not the reported result.",
        ]

    return "\n".join(lines)
