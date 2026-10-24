"""
designed_chemistry.py — the designed-chemistry scope rule for ProxiPDB.

WHAT THIS DECIDES
-----------------
Whether a bridging Chemical Component Dictionary (CCD) code counts as
*designed induced-proximity chemistry*, as opposed to the cofactor, lipid and
natural-product background that a purely structural definition of bridging
necessarily admits.  Compound-level analyses are restricted to the in-scope
set, so this verdict determines what every physicochemical, scaffold and
fragment statistic in the manuscript is about.

Applied **once**, by pipeline Step 5.6d, which writes
`compound_designed_chemistry.{pkl,csv}` and
`compound_designed_chemistry_rule.json`.  Both consuming notebooks
(`small_molecule_compound_analysis`, `dataset_analysis`) read the verdict
rather than re-deriving it, so they cannot disagree (assumptions.md §24).

THE RULE: a union of three exclusions
-------------------------------------
A compound is **excluded** if ANY of these holds:

  1. `ligand_class` in (cofactor, lipid, saccharide)      [Step 5.6b]
  2. `frequency_in_pdb` > 60                              [Step 5.1]
  3. a prenyl / polyene / tetrapyrrole substructure        [this module]

Equivalently, in scope = none of the three fires.

WHY THE THIRD TERM EXISTS
-------------------------
Terms 1 and 2 leave a documented hole.  A compound that is simultaneously
*unclassified by ClassyFire* (which has no record for ~80% of CCD codes) and
*rarer than the frequency threshold* is invisible to both.  On the deposition
build that hole was large enough to leave farnesyl (FAR, 206 Da, a
prenylation) ranked as the "most versatile designed bridging compound", and to
keep carotenoid and porphyrin scaffolds among the twenty most frequent.

Term 3 closes it by asking the chemical question directly, with substructure
matching against the SMILES already present in `compound_summary`.  It is a
chemistry test, not a popularity test, so it catches rare natural-product
chemistry that term 2 cannot and unclassified chemistry that term 1 cannot.

Validated on 25 reference compounds (tests/test_designed_chemistry.py), with
no false positives among IMiDs, VHL ligands, a PROTAC, ATP, NAG, cholesterol,
palmitate, resveratrol, curcumin, warfarin, biotin, a flavin or vitamin D3,
and no false negatives among farnesyl, geranyl, squalene, beta-carotene,
retinal, heme and a chlorin.

RDKIT
-----
Term 3 needs RDKit.  When RDKit is unavailable the module degrades
deliberately rather than silently: `apply_scope_rule()` applies the two-term
union, sets `substructure_term_applied = False` in the rule JSON, and the
notebook captions then state the rule that was actually applied rather than
claiming one that was never computed.  This mirrors how Step 5.6d already
handles a missing Step 5.6b output.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from typing import Iterable, Mapping, Sequence

import pandas as pd

try:
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")        # RDKit is chatty about valence on CCD SMILES
    _HAVE_RDKIT = True
except ImportError:                       # pragma: no cover
    Chem = None                           # type: ignore[assignment]
    _HAVE_RDKIT = False


__all__ = [
    "HAVE_RDKIT",
    "NON_DESIGNED_CLASSES",
    "FREQUENCY_THRESHOLD",
    "SUBSTRUCTURE_RULES",
    "SubstructureVerdict",
    "classify_substructure",
    "classify_many",
    "apply_scope_rule",
    "rule_text",
    "write_rule_json",
]

HAVE_RDKIT = _HAVE_RDKIT

# --- term 1 and term 2 parameters, unchanged ------------------------------
NON_DESIGNED_CLASSES = ("cofactor", "lipid", "saccharide")
FREQUENCY_THRESHOLD = 60


# ---------------------------------------------------------------------------
# Term 3: the substructure rules
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class SubstructureRule:
    """One named chemical family, with its patterns and match threshold."""
    name: str
    description: str
    smarts: tuple[str, ...]
    min_matches: int
    rationale: str


# Each rule is declared here and nowhere else, so adding a fourth family is a
# one-entry change and the rule JSON documents itself.
SUBSTRUCTURE_RULES: tuple[SubstructureRule, ...] = (
    SubstructureRule(
        name="prenyl",
        description="polyprenyl / isoprenoid chain (two or more isoprene units)",
        smarts=(
            # terminal isopropylidene head:  (CH3)2C=CH-CH2-
            "[CX4H3][CX3]([CX4H3])=[CX3H1][CX4H2]",
            # internal unit:  -CH2-C(CH3)=CH-CH2-
            "[CX4H3][CX3](=[CX3H1][CX4H2])[CX4H2]",
        ),
        min_matches=2,
        rationale=(
            "Two or more isoprene units indicate a polyprenyl chain (farnesyl, "
            "geranyl, geranylgeranyl, squalene), which is a lipid modification "
            "rather than designed chemistry. A threshold of two deliberately "
            "retains a single prenyl substituent on an otherwise drug-like "
            "scaffold, which is a legitimate medicinal-chemistry motif."
        ),
    ),
    SubstructureRule(
        name="polyene",
        description="extended conjugated polyene (four or more consecutive C=C)",
        smarts=(
            "[CX3;!a]=[CX3;!a]-[CX3;!a]=[CX3;!a]-[CX3;!a]=[CX3;!a]-[CX3;!a]=[CX3;!a]",
        ),
        min_matches=1,
        rationale=(
            "Four consecutive non-aromatic conjugated double bonds identify "
            "carotenoid and retinoid chromophores (beta-carotene, lycopene, "
            "retinal). Aromatic carbons are excluded explicitly, so aromatic "
            "rings written in Kekule form do not match, and short conjugated "
            "systems such as curcumin, resveratrol or a chalcone are retained."
        ),
    ),
    SubstructureRule(
        name="tetrapyrrole",
        description="porphyrin / chlorin / corrin macrocycle",
        smarts=(),              # structural test, see _tetrapyrrole_score
        min_matches=1,
        rationale=(
            "Detected structurally rather than by one brittle SMARTS, because "
            "aromaticity perception and metal coordination vary across CCD "
            "entries: three or more five-membered rings carrying exactly one "
            "nitrogen, at least four ring nitrogens, and at least 20 heavy "
            "atoms. Catches heme, chlorophyll, cobalamin and siroheme while "
            "retaining single-pyrrole and single-imidazole drug scaffolds. "
            "Mostly a safety net, since PDBe's curated cofactor list already "
            "covers much of this chemistry under term 1."
        ),
    ),
)


def _compiled_patterns():
    """SMARTS objects, compiled once per process."""
    if not _HAVE_RDKIT:                                  # pragma: no cover
        return {}
    cache = getattr(_compiled_patterns, "_cache", None)
    if cache is None:
        cache = {}
        for rule in SUBSTRUCTURE_RULES:
            pats = []
            for sma in rule.smarts:
                patt = Chem.MolFromSmarts(sma)
                if patt is None:                         # pragma: no cover
                    raise ValueError(
                        f"designed_chemistry: SMARTS failed to compile for "
                        f"rule '{rule.name}': {sma}"
                    )
                pats.append(patt)
            cache[rule.name] = tuple(pats)
        _compiled_patterns._cache = cache                # type: ignore[attr-defined]
    return cache


def _tetrapyrrole_score(mol) -> int:
    """
    1 when the molecule carries a tetrapyrrole macrocycle, else 0.

    Structural rather than SMARTS-based: counts five-membered rings with
    exactly one nitrogen, total ring nitrogens, and heavy atoms.
    """
    ring_info = mol.GetRingInfo()
    pyrrole_like = 0
    for ring in ring_info.AtomRings():
        if len(ring) != 5:
            continue
        n_nitrogen = sum(
            1 for idx in ring if mol.GetAtomWithIdx(idx).GetSymbol() == "N"
        )
        if n_nitrogen == 1:
            pyrrole_like += 1
    ring_nitrogens = sum(
        1 for atom in mol.GetAtoms() if atom.GetSymbol() == "N" and atom.IsInRing()
    )
    big_enough = mol.GetNumHeavyAtoms() >= 20
    return int(pyrrole_like >= 3 and ring_nitrogens >= 4 and big_enough)


@dataclass(frozen=True)
class SubstructureVerdict:
    """Outcome of term 3 for one compound."""
    matched: bool
    terms: tuple[str, ...]
    counts: Mapping[str, int]
    parse_ok: bool

    @property
    def reason(self) -> str:
        if not self.parse_ok:
            return "smiles_unparsable"
        return ";".join(self.terms) if self.terms else ""


def classify_substructure(smiles: str | None) -> SubstructureVerdict:
    """
    Apply term 3 to one SMILES string.

    An unparsable or absent SMILES returns `matched=False` with
    `parse_ok=False`: the compound is **not** excluded on the strength of a
    failed parse, since that would silently narrow the scope for a reason that
    has nothing to do with chemistry. Such cases are counted and reported.
    """
    if not _HAVE_RDKIT:                                  # pragma: no cover
        raise RuntimeError(
            "classify_substructure needs RDKit. Install it, or call "
            "apply_scope_rule(), which degrades to the two-term union and "
            "records that in the rule JSON."
        )
    if not isinstance(smiles, str) or not smiles.strip():
        return SubstructureVerdict(False, (), {}, False)

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return SubstructureVerdict(False, (), {}, False)

    patterns = _compiled_patterns()
    counts: dict[str, int] = {}
    hits: list[str] = []
    for rule in SUBSTRUCTURE_RULES:
        if rule.name == "tetrapyrrole":
            score = _tetrapyrrole_score(mol)
        else:
            score = sum(
                len(mol.GetSubstructMatches(patt)) for patt in patterns[rule.name]
            )
        counts[rule.name] = score
        if score >= rule.min_matches:
            hits.append(rule.name)

    return SubstructureVerdict(bool(hits), tuple(hits), counts, True)


def classify_many(smiles_by_ccd: Mapping[str, str | None]) -> pd.DataFrame:
    """
    Term 3 for a whole compound set.

    Returns one row per CCD code with the per-family match counts, the boolean
    verdict, and the reason string.
    """
    rows = []
    for ccd, smi in smiles_by_ccd.items():
        v = classify_substructure(smi)
        row = {
            "ccd_code": ccd,
            "excluded_by_substructure": v.matched,
            "substructure_terms": v.reason,
            "smiles_parsed": v.parse_ok,
        }
        for rule in SUBSTRUCTURE_RULES:
            row[f"n_{rule.name}"] = v.counts.get(rule.name, 0)
        rows.append(row)
    out = pd.DataFrame(rows)
    return out.set_index("ccd_code") if len(out) else out


# ---------------------------------------------------------------------------
# The full three-term rule
# ---------------------------------------------------------------------------

def rule_text(class_term: bool, substructure_term: bool) -> str:
    """The rule as one quotable string, naming only the terms actually used."""
    parts = []
    if class_term:
        parts.append(
            f"ligand_class not in {NON_DESIGNED_CLASSES} [Step 5.6b]"
        )
    parts.append(f"frequency_in_pdb <= {FREQUENCY_THRESHOLD} [Step 5.1]")
    if substructure_term:
        names = "/".join(r.name for r in SUBSTRUCTURE_RULES)
        parts.append(f"no {names} substructure [Step 5.6d, RDKit SMARTS]")
    return " AND ".join(parts)


def apply_scope_rule(
    ccd_codes: Sequence[str],
    ligand_class: Mapping[str, str] | None = None,
    frequency: Mapping[str, float] | None = None,
    smiles: Mapping[str, str | None] | None = None,
    frequency_threshold: int = FREQUENCY_THRESHOLD,
) -> tuple[pd.DataFrame, dict]:
    """
    Apply the full union rule to every bridging CCD code.

    Parameters
    ----------
    ccd_codes
        Every unique bridging CCD code in the build.
    ligand_class
        {ccd: ligand_class} from Step 5.6b.  None disables term 1.
    frequency
        {ccd: frequency_in_pdb} from Step 5.1.  None disables term 2.
    smiles
        {ccd: SMILES} from `compound_summary`.  None, or RDKit unavailable,
        disables term 3.

    Returns
    -------
    (verdict_frame, rule_dict)
        `verdict_frame` is indexed by ccd_code with one boolean column per
        term, the combined `is_designed_chemistry`, and a human-readable
        `exclusion_reason`.  `rule_dict` is the provenance record to write as
        `compound_designed_chemistry_rule.json`.
    """
    class_term = ligand_class is not None
    freq_term = frequency is not None
    sub_term = smiles is not None and _HAVE_RDKIT

    sub_frame = classify_many(smiles) if sub_term else None

    rows = []
    for ccd in ccd_codes:
        lc = (ligand_class or {}).get(ccd)
        freq = (frequency or {}).get(ccd)

        by_class = bool(class_term and lc in NON_DESIGNED_CLASSES)
        by_freq = bool(
            freq_term and freq is not None and float(freq) > frequency_threshold
        )

        by_sub = False
        sub_reason = ""
        parsed = None
        if sub_frame is not None and ccd in sub_frame.index:
            by_sub = bool(sub_frame.at[ccd, "excluded_by_substructure"])
            sub_reason = str(sub_frame.at[ccd, "substructure_terms"] or "")
            parsed = bool(sub_frame.at[ccd, "smiles_parsed"])

        reasons = []
        if by_class:
            reasons.append(f"class:{lc}")
        if by_freq:
            reasons.append(f"frequency:{int(freq)}")
        if by_sub:
            reasons.append(f"substructure:{sub_reason}")

        rows.append({
            "ccd_code": ccd,
            "ligand_class": lc,
            "frequency_in_pdb": freq,
            "excluded_by_class": by_class,
            "excluded_by_frequency": by_freq,
            "excluded_by_substructure": by_sub,
            "substructure_terms": sub_reason,
            "smiles_parsed": parsed,
            "is_designed_chemistry": not (by_class or by_freq or by_sub),
            "exclusion_reason": "; ".join(reasons),
        })

    frame = pd.DataFrame(rows).set_index("ccd_code")

    n = len(frame)
    n_in = int(frame["is_designed_chemistry"].sum())
    only_sub = int(
        (
            frame["excluded_by_substructure"]
            & ~frame["excluded_by_class"]
            & ~frame["excluded_by_frequency"]
        ).sum()
    )
    rule = {
        "rule": rule_text(class_term, sub_term),
        "class_term_applied": class_term,
        "frequency_term_applied": freq_term,
        "substructure_term_applied": sub_term,
        "frequency_threshold": frequency_threshold,
        "non_designed_classes": list(NON_DESIGNED_CLASSES),
        "substructure_rules": [
            {
                "name": r.name,
                "description": r.description,
                "smarts": list(r.smarts),
                "min_matches": r.min_matches,
                "rationale": r.rationale,
            }
            for r in SUBSTRUCTURE_RULES
        ],
        "rdkit_available": _HAVE_RDKIT,
        "n_ccd_codes": n,
        "n_in_scope": n_in,
        "n_excluded": n - n_in,
        "n_excluded_by_class": int(frame["excluded_by_class"].sum()),
        "n_excluded_by_frequency": int(frame["excluded_by_frequency"].sum()),
        "n_excluded_by_substructure": int(frame["excluded_by_substructure"].sum()),
        "n_excluded_by_substructure_only": only_sub,
        "n_smiles_unparsable": (
            int((frame["smiles_parsed"] == False).sum()) if sub_term else None  # noqa: E712
        ),
    }
    if not sub_term:
        rule["substructure_term_note"] = (
            "Term 3 was NOT applied: "
            + ("RDKit is unavailable." if not _HAVE_RDKIT else "no SMILES supplied.")
            + " Captions must state the two-term rule, not the three-term one."
        )
    return frame, rule


def write_rule_json(rule: dict, path: str) -> None:
    """Write the rule provenance record."""
    with open(path, "w") as fh:
        json.dump(rule, fh, indent=2)


def format_scope_report(frame: pd.DataFrame, rule: dict) -> str:
    """Printable summary for the Step 5.6d cell."""
    n = rule["n_ccd_codes"]
    lines = [
        "",
        f"Bridging CCD codes              : {n}",
        f"  designed chemistry (in scope) : {rule['n_in_scope']}  "
        f"({100 * rule['n_in_scope'] / max(n, 1):.1f}%)",
        f"  excluded as non-designed      : {rule['n_excluded']}",
        f"    by chemical class           : {rule['n_excluded_by_class']}",
        f"    by PDB frequency > {rule['frequency_threshold']}       : "
        f"{rule['n_excluded_by_frequency']}",
        f"    by substructure             : {rule['n_excluded_by_substructure']}"
        + (
            f"  ({rule['n_excluded_by_substructure_only']} caught ONLY here)"
            if rule["substructure_term_applied"] else "  (term not applied)"
        ),
        f"  rule: {rule['rule']}",
    ]
    if rule["substructure_term_applied"]:
        hit = frame[frame["excluded_by_substructure"]]
        if len(hit):
            counts = (
                hit["substructure_terms"].str.split(";").explode().value_counts()
            )
            lines.append("")
            lines.append("  Substructure families that fired:")
            for name, cnt in counts.items():
                lines.append(f"    {name:<16}: {cnt}")
        only = frame[
            frame["excluded_by_substructure"]
            & ~frame["excluded_by_class"]
            & ~frame["excluded_by_frequency"]
        ]
        if len(only):
            lines.append("")
            lines.append(
                f"  The {len(only)} compound(s) ONLY the substructure term "
                f"catches — the hole terms 1 and 2 left:"
            )
            for ccd, r in only.head(25).iterrows():
                lines.append(
                    f"    {ccd:<6} {str(r['substructure_terms']):<24} "
                    f"class={r['ligand_class']} freq={r['frequency_in_pdb']}"
                )
            if len(only) > 25:
                lines.append(f"    ... and {len(only) - 25} more")
        n_bad = rule.get("n_smiles_unparsable") or 0
        if n_bad:
            lines.append("")
            lines.append(
                f"  {n_bad} SMILES could not be parsed; those compounds are "
                f"NOT excluded on that basis."
            )
    else:
        lines.append("")
        lines.append(f"  {rule['substructure_term_note']}")
    return "\n".join(lines)
