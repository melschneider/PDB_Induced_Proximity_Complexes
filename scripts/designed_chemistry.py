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

THE RULE: a union of four exclusions
------------------------------------
A compound is **excluded** if ANY of these holds:

  1. `ligand_class` in (cofactor, lipid, saccharide)      [Step 5.6b]
  2. `frequency_in_pdb` > 60                              [Step 5.1]
  3. a prenyl / polyene / glycan / polyether / acyl_lipid / glycerolipid / detergent /
     metal_cluster / tetrapyrrole substructure            [this module]
  4. the CCD code is in `NAMED_DETERGENTS` or `NAMED_LIPIDS`  [this module, two lists]

Equivalently, in scope = none of the four fires. `NAMED_LIPIDS` (2026-12-03) holds lipids that
hand adjudication of the precision sample identified and that no structural term can catch
without catching drugs (assumptions.md §45). Three refinements keep real drugs in scope
(2026-11-27, assumptions.md §40):

  * term 1: steroid hormones (`is_steroid_hormone`) and ring-bearing terpenoids
    (`is_cyclic_terpenoid`) are not labelled lipids by Step 5.6b, although ClassyFire files both
    under the lipid superclass;
  * term 2: the approved drugs in `FREQUENCY_EXEMPT_DRUGS` (methotrexate, caffeine, paromomycin)
    are exempt from the frequency term, and from that term only;
  * term 3: an oligosaccharide on a ring-bearing aglycone of at least `GLYCOSIDE_MIN_AGLYCONE`
    (20) heavy atoms is a glycoside, not a glycan (digitoxin).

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

THE GLYCAN FAMILY (added 2026-11-17)
------------------------------------
Term 1 excludes `saccharide` only where ClassyFire has a record. A lipopolysaccharide
fragment (JSG, 200 heavy atoms, five entries) was `unclassified` with a low PDB
frequency, so it passed all three terms and entered the compound-level statistics, where a
200-atom compound distorts every size distribution. The same hole as farnesyl: an
unclassified, rare compound that a chemistry test can see and the other two terms cannot.
The glycan family counts sugar rings joined to each other through a bridging oxygen and
excludes a compound whose largest connected group has three or more rings (oligosaccharides,
lipopolysaccharides, glycolipids with an oligosaccharide head, cardiac-glycoside-like
trisaccharides). A single sugar on an aglycone, and a disaccharide, stay in scope, as one
prenyl unit does. See `_glycan_score`.

THE POLYETHER FAMILY (added 2026-11-17)
---------------------------------------
The same survey of in-scope compounds with at least 100 heavy atoms (11 compounds) found, besides
four lipopolysaccharide fragments (glycan) and three PROTACs that belong in scope: one
oligosaccharide antibiotic (evernimicin, 6O1), one detergent (a Triton X-305 fragment, DR6)
and two compounds the maintainer first took for peptides (LRM, an mRNA cap analogue; IZL, a
phosphatidylinositol-oligomannoside glycolipid with 1->6 linked sugars: neither is a peptide).

* **polyether**: the largest group of oxygens joined by -CH2-CH2- links. A PEG linker of a
  PROTAC has a few units; a detergent has dozens. The threshold is 12 oxygens, declared with
  a wide margin on both sides, not fitted.

PEPTIDES ARE LABELLED, NOT EXCLUDED (added 2026-11-17)
------------------------------------------------------
A peptide can be a genuine induced-proximity compound (a cyclic peptide glue, a peptide-based
degrader), so the scope keeps it and the verdict frame carries a label instead:
`n_peptide_bonds` (amide bonds of the form N-C(alpha)-C(=O)-N) and `is_peptide`
(`n_peptide_bonds >= PEPTIDE_MIN_BONDS`, 5: a linear hexapeptide or a cyclic pentapeptide; a VHL ligand has two;
or a macrocycle with `PEPTIDE_MIN_RING_AMIDES` (5) amide bonds in one ring, `n_ring_amides`, which keeps a cyclic
peptide whose residue was replaced by a spacer on the same side of the line as its scaffold-mates).
Analyses that are about small-molecule chemistry (size, physicochemical ranges, scaffolds,
fragments) split on it, and `entry_peptide_flag` gives the same label per entry from its
bridging compounds, so peptide entries can be analysed apart. The label never changes
`is_designed_chemistry`. Without RDKit or a SMILES, `is_peptide` is None (not computed), never False.

THE METAL-CLUSTER FAMILY (added 2026-11-17)
-------------------------------------------
Iron-sulfur and other metal clusters (and a few metal-oxo compounds) were in scope: they are
cofactors or inorganic fragments, not designed small molecules, and ClassyFire has no class for them.

* **metal_cluster**: two or more metal atoms joined directly or through one shared atom (a mu-sulfide
  or mu-oxo). A single metal (heme, chlorophyll, cobalamin, a platinum drug) never fires; the
  tetrapyrrole family still decides those on the organic ring.

THE MACROCYCLE LABEL (added 2026-11-17)
---------------------------------------
Like the peptide label, a label and not an exclusion. `max_ring_size` is the largest ring of the
smallest set of smallest rings, `is_macrocycle` is `max_ring_size >= MACROCYCLE_MIN_RING` (12, the
usual definition). It marks the designed macrocyclic peptidomimetics (the cyclophilin-RAS
tri-complex glues, macrocyclic degraders) that the peptide label cannot reach, because their
rings carry three or four alpha-amino-acid amide bonds beside non-peptide units, and a
cut-off low enough to take them would take a VHL-based degrader too. Combine the two columns
(`macrocycle_ligand` with `n_peptide_bonds`) to select a series. A macrocycle is never removed
from a modality subset. Without RDKit or a SMILES the label is None, never False.

DETERGENTS AND GLYCEROLIPIDS (v1.2.1, 2026-11-25)
-------------------------------------------------
On the 2026-11-18 build the designed-scope compounds carrying both mode-of-action labels were led by
maltoside detergents (UMQ, LMN) and phospholipids (EPH, T7X, 9PE). Three gaps let them in, and are closed:

* **acyl_lipid** now measures each tail from its free methyl end, double bonds included (`_acyl_chain_score`).
  The earlier count of connected sp3 groups cut an oleoyl tail into 7 + 8 and merged the two tails on LMNG's
  neopentyl carbon into one, so no unsaturated phospholipid and no LMNG reached two.
* **glycerolipid**: an acylated or alkylated glycerol (one tail of eight or more carbons is enough), which
  takes lysophospholipids, monoolein and phospholipids whose second tail is short in the CCD (9PE).
* **detergent**: a surfactant head with a pure hydrocarbon tail of seven or more carbons (`_detergent_score`).
* **NAMED_DETERGENTS**: steroidal detergents, which have no hydrocarbon tail for the structure to find, by code.

KEEPING REAL DRUGS IN SCOPE (2026-11-27)
---------------------------------------
Each rule above was read against the drugs it excluded on the 2026-11-18 build, and three were
narrowed where a drug was lost and nothing else would be gained by the exclusion:

* **Lipid label (term 1, Step 5.6b).** ClassyFire's lipid superclass holds every steroid and every
  terpenoid. Androstane, estrane and pregnane steroids (testosterone, estradiol, progesterone,
  corticosteroids) and ring-bearing terpenoids (carbenoxolone; the 14-3-3 glues cotylenin A and
  cotylenol) are labelled "other (classified)" instead. Sterols, bile acids, steroidal glycosides,
  carotenoids, acyclic isoprenoids, retinoids and quinone lipids stay lipids.
* **Frequency (term 2).** `FREQUENCY_EXEMPT_DRUGS` names the approved drugs above the threshold.
  It is a reviewed list, not a rule, because every rule tried (a DrugCentral link, a higher
  threshold) also readmitted nucleotides, amino acids, buffers or citrate.
* **Glycan family (term 3).** Sugars on a drug-sized, ring-bearing aglycone no longer count as a
  glycan: digitoxin is kept; lipid A, glycolipids and tagged glycan substrates are not.
  Digitonin, which the glycan family used to catch, is now on `NAMED_DETERGENTS`.

The verdict frame records each one: `frequency_exempted`, `glycoside_spared`; the class labels
carry `is_steroid_hormone` and `is_cyclic_terpenoid` in `compound_ligand_class`.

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
from typing import Iterable, Mapping, Optional, Sequence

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
    "STEROID_CLASS",
    "STEROID_HORMONE_SKELETONS",
    "is_steroid_hormone",
    "PRENOL_CLASS",
    "is_cyclic_terpenoid",
    "has_ring",
    "FREQUENCY_EXEMPT_DRUGS",
    "NAMED_LIPIDS",
    "GLYCOSIDE_MIN_AGLYCONE",
    "FREQUENCY_THRESHOLD",
    "SUBSTRUCTURE_RULES",
    "SubstructureVerdict",
    "classify_substructure",
    "classify_many",
    "apply_scope_rule",
    "rule_text",
    "write_rule_json",
    "peptide_label",
    "peptide_lookup",
    "row_peptide_columns",
    "annotate_peptide_ligands",
    "entry_peptide_flag",
    "PEPTIDE_MIN_BONDS",
    "PEPTIDE_MIN_RING_AMIDES",
    "ring_amide_label",
    "MACROCYCLE_MIN_RING",
    "macrocycle_label",
    "macrocycle_lookup",
    "row_macrocycle_columns",
    "annotate_macrocycle_ligands",
]

HAVE_RDKIT = _HAVE_RDKIT

# --- term 1 and term 2 parameters, unchanged ------------------------------
NON_DESIGNED_CLASSES = ("cofactor", "lipid", "saccharide")
FREQUENCY_THRESHOLD = 60

#: Term 4: detergents excluded by CCD code, because no structural test here can tell them
#: from designed chemistry. Each is steroidal: the tail is a sterol or bile-acid skeleton with
#: hydroxyls, not a hydrocarbon, so the `detergent` family cannot see it, and a steroid core
#: by itself is no reason to exclude (it would take steroid-based glues and hormones with it).
#: Every code and name was checked against the wwPDB Chemical Component Dictionary
#: (2026-11-25). Detergents with a hydrocarbon tail need no entry: the `detergent`,
#: `acyl_lipid`, `polyether` and `glycan` families catch them by structure. Digitonin (AJP) was
#: caught by its pentasaccharide until the glycan family stopped counting glycosides of a
#: drug-sized aglycone (2026-11-27); its aglycone is a spirostan steroid, so it is listed here.
#: Add a code here only after checking that no family catches it.
NAMED_DETERGENTS: dict[str, str] = {
    "CPS": "CHAPS, 3-[(3-cholamidopropyl)dimethylammonio]-1-propanesulfonate",
    "CHD": "cholic acid (sodium cholate)",
    "DXC": "deoxycholic acid (sodium deoxycholate)",
    "I7Y": "glyco-diosgenin (GDN) fragment: a spirostenyl ether maltoside",
    "AJP": "digitonin: a steroidal saponin (spirostan pentaglycoside) detergent",
}


#: Term 4, second list (2026-12-03): lipids that bind at the periphery of membrane complexes,
#: identified in the hand adjudication of the precision sample, that no other term catches and
#: that no structural rule can catch without losing drugs. A1JAX is filed by ClassyFire as a
#: triterpenoid, so the ring-bearing-terpenoid exception of Step 5.6b keeps it out of the lipid
#: class (which keeps carbenoxolone and cotylenin A in scope); HXG has two hexanoyl tails, below
#: the 8-carbon tail of the glycerolipid family, and lowering that threshold would reach
#: compounds nobody has reviewed. Unlike NAMED_DETERGENTS, a compound on this list is an
#: endogenous lipid, not an additive, for proximity_layers. Add a code only after checking it by
#: hand against its CCD entry and its structures (assumptions.md §45).
NAMED_LIPIDS: dict[str, str] = {
    "A1JAX": "steroidal lipid (ClassyFire: triterpenoid) binding at the periphery of a membrane "
             "complex (9qqs; adjudicated 2026-12-03)",
    "HXG": "1,2-dihexanoyl-sn-glycero-3-phosphocholine: a short-chain phosphatidylcholine "
           "(8oyi; adjudicated 2026-12-03)",
}


#: Term 2 exemption: approved drugs that the frequency term alone would exclude. Each is exempt
#: from term 2 ONLY; terms 1, 3 and 4 still apply to it. The list is the result of reading, by
#: name, every compound that the frequency term excludes and no other term does (103 on the
#: 2026-11-18 tables): everything else between a frequency of 60 and 300 is a nucleotide, a buffer,
#: a PEG oligomer, an amino acid, a metal ion or a small anion, and nothing above 300 is a designed
#: drug. A rule cannot do this job: a DrugCentral link also covers tyrosine, adenosine, AMP, ATP,
#: citrate and phytate. Add a code only after checking it the same way (assumptions.md §40a).
FREQUENCY_EXEMPT_DRUGS: dict[str, str] = {
    "MTX": "methotrexate: antifolate, approved (frequency_in_pdb 90 on 2026-11-18)",
    "CFF": "caffeine: adenosine-receptor antagonist, approved (96)",
    "PAR": "paromomycin: aminoglycoside antibiotic, approved (107)",
}


#: Step 5.6b: ClassyFire subclasses of steroid hormones, which are NOT lipids for this resource.
#: ClassyFire files every steroid under the superclass "Lipids and lipid-like molecules", and the
#: BioDolphin lipid rule Step 5.6b follows labels that whole superclass "lipid". That put
#: testosterone and estradiol in the lipid class, and so outside the designed-chemistry scope,
#: while progesterone, aldosterone and DHEA sulfate stayed in scope only because ClassyFire had no
#: answer for them. The three hormone skeletons are carved out: androstane (C19: androgens),
#: estrane (C18: estrogens, 19-nor progestogens) and pregnane (C21: progestogens, corticosteroids,
#: neurosteroids). Sterols (cholestane, ergostane, stigmastane), bile acids and steroidal
#: glycosides are left in the lipid class: membrane sterols and detergent-like bile acids are what
#: the class term is for, and the steroidal detergents are caught by NAMED_DETERGENTS anyway.
STEROID_CLASS = "steroids and steroid derivatives"
STEROID_HORMONE_SKELETONS: tuple[str, ...] = ("androstane", "estrane", "pregnane")


def is_steroid_hormone(cf_class: str | None, cf_subclass: str | None) -> bool:
    """True when ClassyFire's class is "Steroids and steroid derivatives" and its subclass
    names a steroid-hormone skeleton (androstane, estrane or pregnane steroids).

    Matching is case-insensitive and on the skeleton word, so "Androstane steroids" and
    "androstane steroids" both match. A missing class or subclass gives False."""
    if not isinstance(cf_class, str) or not isinstance(cf_subclass, str):
        return False
    if cf_class.strip().lower() != STEROID_CLASS:
        return False
    sub = cf_subclass.strip().lower()
    return any(sub.startswith(k) for k in STEROID_HORMONE_SKELETONS)


#: Step 5.6b: ClassyFire class of the terpenoids. ClassyFire files cyclic terpenoids, a large
#: family of natural-product drugs and molecular glues, under the lipid superclass as "Prenol
#: lipids", so the BioDolphin rule labelled carbenoxolone (a triterpenoid) and cotylenin A and
#: cotylenol (diterpenoid 14-3-3 glues) "lipid" and the class term excluded them. A ring-bearing
#: compound with a terpenoid subclass is carved out of the lipid label. Kept as lipids: acyclic
#: isoprenoids (prenyl phosphates, geraniol, farnesol, squalene), tetraterpenoids (carotenoids),
#: polyterpenoids and polyprenols, retinoids and quinone lipids (ubiquinone, menaquinone, vitamin
#: K), whose subclasses do not match. Carotenoids and long prenyl chains are caught by the polyene
#: and prenyl families anyway, so the carve-out cannot let them back in.
PRENOL_CLASS = "prenol lipids"
_TERPENOID_EXCLUDED_PREFIXES = ("tetraterpen", "polyterpen")


def is_cyclic_terpenoid(cf_class: str | None, cf_subclass: str | None,
                        ring: bool | None) -> bool:
    """True when ClassyFire's class is "Prenol lipids", its subclass is a terpenoid other than a
    tetra- or polyterpenoid (mono-, sesqui-, di-, sester- or triterpenoids, terpene glycosides,
    terpene lactones), and the compound has a ring.

    ``ring`` is ``has_ring(smiles)``; None (no RDKit or no SMILES) gives False, so the carve-out
    is never applied on an unchecked structure."""
    if ring is not True:
        return False
    if not isinstance(cf_class, str) or not isinstance(cf_subclass, str):
        return False
    if cf_class.strip().lower() != PRENOL_CLASS:
        return False
    sub = cf_subclass.strip().lower()
    return "terpen" in sub and not sub.startswith(_TERPENOID_EXCLUDED_PREFIXES)


def has_ring(smiles: str | None) -> bool | None:
    """Whether the compound has any ring. None when RDKit is missing or the SMILES does not
    parse, so a caller can tell "no ring" from "not checked"."""
    if not _HAVE_RDKIT or not isinstance(smiles, str) or not smiles.strip():
        return None
    mol = _mol_from_smiles(smiles)
    return None if mol is None else mol.GetRingInfo().NumRings() > 0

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
            "[CX3;!a]=;!@[CX3;!a]-;!@[CX3;!a]=;!@[CX3;!a]-;!@[CX3;!a]=;!@[CX3;!a]-;!@[CX3;!a]=;!@[CX3;!a]",
        ),
        min_matches=1,
        rationale=(
            "Four consecutive non-aromatic conjugated double bonds, none of them in a "
            "ring (a bicyclic written in Kekule form with a CH2 matched, and excluded a "
            "peptidic inhibitor), identify "
            "carotenoid and retinoid chromophores (beta-carotene, lycopene, "
            "retinal). Aromatic carbons are excluded explicitly, so aromatic "
            "rings written in Kekule form do not match, and short conjugated "
            "systems such as curcumin, resveratrol or a chalcone are retained."
        ),
    ),
    SubstructureRule(
        name="glycan",
        description=("oligosaccharide (three or more sugar rings joined through oxygen), unless it is "
                     "a glycoside of a ring-bearing aglycone of at least 20 heavy atoms"),
        smarts=(),              # structural test, see _glycan_score
        min_matches=3,
        rationale=(
            "Detected structurally: a sugar ring is a saturated five- or six-membered "
            "ring with one ring oxygen, otherwise carbon, and at least three exocyclic "
            "oxygen or nitrogen substituents on its carbons; two sugar rings are joined "
            "when one oxygen bridges a carbon of each. The score is the size of the "
            "largest joined group, and three or more rings excludes the compound. Catches "
            "lipopolysaccharide and glycolipid heads, which are `unclassified` by "
            "ClassyFire and so escape term 1. A single sugar on an aglycone and a "
            "disaccharide are retained, as a single prenyl unit is. A glycoside is retained too: when the "
            "largest non-sugar fragment carries a ring and has at least GLYCOSIDE_MIN_AGLYCONE (20) "
            "heavy atoms, the sugars decorate a drug-sized aglycone (digitoxin's cardenolide has 26) "
            "rather than form the compound. Lipid A and glycolipids keep their exclusion (their "
            "non-sugar part is acyl chains, with no ring), as do sugars carrying a chromogenic or "
            "fluorogenic tag (4-nitrophenyl 9, 4-methylumbelliferyl 13 heavy atoms)."
        ),
    ),
    SubstructureRule(
        name="polyether",
        description="polyethylene-glycol / polyethoxylate chain (twelve or more oxygens linked by -CH2CH2-)",
        smarts=(),              # structural test, see _polyether_score
        min_matches=12,
        rationale=(
            "Detergents and PEG polymers (Triton X, polysorbate, PEG) carry dozens of "
            "ethoxy units; the PEG linker of a PROTAC carries a few. The score is the "
            "largest group of non-ring oxygens joined through -CH2-CH2- links, and "
            "twelve of them is well above any linker in use and well below a detergent."
        ),
    ),
    SubstructureRule(
        name="acyl_lipid",
        description="two or more long hydrocarbon tails (ten or more carbons from a free methyl end)",
        smarts=(),              # structural test, see _acyl_chain_score
        min_matches=2,
        rationale=(
            "Lipid A analogues, phospholipids, glycolipids and two-tailed detergents carry "
            "several hydrocarbon tails and are `unclassified` by ClassyFire when they are rare, "
            "so terms 1 and 2 miss them. A tail is measured from its free methyl end along "
            "acyclic carbons bonded only to carbons, double bonds included, to where it is "
            "attached; ten carbons or more count, and two methyls within three bonds are one "
            "branched end; a chain with no free end (an internal alkylene) counts once. Two tails "
            "exclude, so a PROTAC with one alkyl linker is never excluded. (v1.2.0 counted connected sp3 groups instead, so a cis double bond split "
            "an oleoyl tail below the length and a neopentyl branch merged two tails into one: "
            "every unsaturated phospholipid and LMNG passed.)"
        ),
    ),
    SubstructureRule(
        name="glycerolipid",
        description="glycerol carrying a fatty ester or ether (eight or more carbons)",
        smarts=(),              # structural test, see _glycerolipid_score
        min_matches=1,
        rationale=(
            "Three acyclic CH2-CH-CH2 carbons, each bonded to an oxygen, with at least one "
            "oxygen carrying an acyl or alkyl tail of eight or more carbons: the skeleton of "
            "mono-, di- and triacylglycerols, every glycerophospholipid, lysophospholipids, "
            "ether lipids and galactolipids. It catches a phospholipid whose second tail is "
            "short or missing from the deposited CCD (9PE: heptanoyl beside stearoyl), which "
            "the two-tail test cannot. Designed degraders do not carry an acylated glycerol."
        ),
    ),
    SubstructureRule(
        name="detergent",
        description="surfactant head carrying a hydrocarbon tail of seven or more carbons",
        smarts=(),              # structural test, see _detergent_score
        min_matches=1,
        rationale=(
            "A detergent is one hydrocarbon tail on a polar head, so neither the two-tail nor "
            "the oligosaccharide test sees it: a maltoside head is two sugars, and a dodecyl "
            "tail is one. The test looks for the head directly - an alkyl glycoside or "
            "thioglycoside, a short polyethoxylate, an amine oxide, a quaternary ammonium, a "
            "sulfate, sulfonate or phosphate ester, an N-acyl glucamide - with a tail of seven "
            "or more carbons bonded to it that is a pure hydrocarbon (no aromatic carbon, no "
            "second heteroatom; a terminal cyclohexyl is allowed, for CYMAL). Triton X and its "
            "fragments are matched by their tert-octylphenyl ether. A carboxylate is not a "
            "head: fatty acids belong to term 1. A PROTAC linker always reaches a second "
            "heteroatom and so is never a tail."
        ),
    ),
    SubstructureRule(
        name="metal_cluster",
        description="metal cluster (two or more metal atoms joined directly or through one shared atom)",
        smarts=(),              # structural test, see _metal_cluster_score
        min_matches=2,
        rationale=(
            "Iron-sulfur clusters, other polynuclear metal centres and metal-oxo fragments are "
            "cofactors or inorganic compounds, not designed chemistry, and ClassyFire has no "
            "class for them. The score is the size of the largest group of metal atoms that are "
            "bonded to each other or to one common atom (a mu-sulfide, mu-oxo or mu-nitrido); "
            "two or more excludes. A single metal never fires, so heme, chlorophyll, cobalamin "
            "and a mononuclear metal drug are left to the other terms."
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
            "nitrogen that are LINKED to each other (shared atom, direct bond or one "
            "meso carbon between them), at least four ring nitrogens, and at least 20 "
            "heavy atoms. Catches heme, chlorophyll, cobalamin, siroheme and open-chain "
            "bilins while retaining single-pyrrole and single-imidazole drug scaffolds "
            "and degraders whose thiazole and pyrrolidines sit on separate arms. "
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


def _pyrrole_like_rings(mol) -> list[set]:
    """Five-membered rings carrying exactly one nitrogen (pyrrole, pyrroline, pyrrolidine,
    thiazole...), as atom-index sets."""
    rings = []
    for ring in mol.GetRingInfo().AtomRings():
        if len(ring) == 5 and sum(1 for i in ring if mol.GetAtomWithIdx(i).GetSymbol() == "N") == 1:
            rings.append(set(ring))
    return rings


def _has_exocyclic_dbl_hetero(atom) -> bool:
    """A carbonyl or thiocarbonyl carbon (an amide or ester link, not a meso carbon)."""
    return any(b.GetBondTypeAsDouble() == 2.0 and b.GetOtherAtom(atom).GetSymbol() in ("O", "S")
               for b in atom.GetBonds())


def _largest_linked_group(mol, rings: list[set]) -> int:
    """Size of the largest group of rings linked the way the pyrroles of a tetrapyrrole are:
    sharing an atom, bonded directly (corrin), or bridged by one carbon that is not a carbonyl
    (the meso carbon of a porphyrin, chlorin, corrin or bilin; it may carry a substituent,
    as C5 and C15 of cobalamin carry a methyl). Two rings separated by a carbonyl, a
    heteroatom or a longer linker are not linked."""
    parent = list(range(len(rings)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a in range(len(rings)):
        for b in range(a + 1, len(rings)):
            ra, rb = rings[a], rings[b]
            linked = bool(ra & rb)
            if not linked:
                for i in ra:
                    for nb in mol.GetAtomWithIdx(i).GetNeighbors():
                        k = nb.GetIdx()
                        if k in rb:                                   # bonded directly
                            linked = True
                        elif (k not in ra and nb.GetSymbol() == "C" and not _has_exocyclic_dbl_hetero(nb)
                              and any(x.GetIdx() in rb for x in nb.GetNeighbors())):
                            linked = True                             # one meso carbon between
                        if linked:
                            break
                    if linked:
                        break
            if linked:
                parent[find(a)] = find(b)
    sizes: dict[int, int] = {}
    for i in range(len(rings)):
        sizes[find(i)] = sizes.get(find(i), 0) + 1
    return max(sizes.values(), default=0)


def _tetrapyrrole_score(mol) -> int:
    """
    1 when the molecule carries a tetrapyrrole (macrocyclic or open-chain), else 0.

    Structural rather than SMARTS-based: three or more five-membered one-nitrogen rings
    LINKED to each other (see ``_largest_linked_group``), at least four ring nitrogens and at
    least 20 heavy atoms. The earlier test counted the rings without asking whether they
    were linked, so a degrader carrying a thiazole, a pyrrolidine and a bicyclic
    pyrrolidine on three separate arms (a VHL-based PROTAC) passed it and was excluded.
    """
    ring_nitrogens = sum(1 for a in mol.GetAtoms() if a.GetSymbol() == "N" and a.IsInRing())
    if ring_nitrogens < 4 or mol.GetNumHeavyAtoms() < 20:
        return 0
    return int(_largest_linked_group(mol, _pyrrole_like_rings(mol)) >= 3)


def _tetrapyrrole_score_unlinked(mol) -> int:
    """The test as it was before the linking requirement. Kept only so that the compounds the
    change releases can be listed (``legacy_tetrapyrrole_only``); not used by the rule."""
    ring_nitrogens = sum(1 for a in mol.GetAtoms() if a.GetSymbol() == "N" and a.IsInRing())
    return int(len(_pyrrole_like_rings(mol)) >= 3 and ring_nitrogens >= 4 and mol.GetNumHeavyAtoms() >= 20)


def _is_tail_carbon(atom) -> bool:
    """A carbon that can belong to a hydrocarbon tail: acyclic, not aromatic, and bonded to
    carbons only. Unlike the v1.2.0 test it may be sp2 or sp, so a C=C inside a fatty-acyl
    chain (oleoyl, linoleoyl, arachidonoyl) does not cut the chain in two."""
    return (atom.GetSymbol() == "C" and not atom.IsInRing() and not atom.GetIsAromatic()
            and all(n.GetSymbol() == "C" for n in atom.GetNeighbors()))


#: Minimum carbons from a terminal methyl to where the tail is attached, for `acyl_lipid`.
ACYL_MIN_TAIL = 10
#: Terminal methyls closer than this (in bonds) belong to one branched tail end
#: (iso: 2 bonds apart, anteiso: 3), so a branched fatty-acyl tail counts once.
_TAIL_END_MERGE_BONDS = 3


def _acyl_chain_score(mol) -> int:
    """Number of long hydrocarbon tails.

    A tail is counted from its free end: a terminal methyl inside a connected group of tail
    carbons (`_is_tail_carbon`), measured in carbons along that group to the nearest atom
    where the group is attached to the rest of the molecule (the anchor, included). Tails of
    at least `ACYL_MIN_TAIL` carbons count; two terminal methyls within
    `_TAIL_END_MERGE_BONDS` bonds of each other are one (iso / anteiso branched) end.
    An internal chain - tail carbons with no free end, attached on both sides - counts once
    when it has `ACYL_MIN_TAIL` carbons, as every chain did in v1.2.0. A group with no anchor at all is a free hydrocarbon (an alkane), counted as two tails
    when it reaches the length, since both of its ends are free.

    Why not the v1.2.0 count of connected sp3 groups of ten or more: a cis double bond cut
    an oleoyl chain into pieces of 7 and 8, so every unsaturated phospholipid (EPH, T7X)
    scored below two; two tails joined at a branch carbon (the neopentyl core of LMNG) were
    one group. Measuring from the free end fixes both. Internal chains still count once each
    (an acetogenin's long alkylene, the aryl-capped acyl chain of a glycolipid analogue); one
    of them never reaches two, so a PROTAC with one alkyl linker is not excluded.
    """
    tail = {a.GetIdx() for a in mol.GetAtoms() if _is_tail_carbon(a)}
    if not tail:
        return 0
    seen: set[int] = set()
    n_tails = 0
    for start in tail:
        if start in seen:
            continue
        comp, stack = {start}, [start]
        while stack:
            cur = stack.pop()
            for nb in mol.GetAtomWithIdx(cur).GetNeighbors():
                k = nb.GetIdx()
                if k in tail and k not in comp:
                    comp.add(k)
                    stack.append(k)
        seen |= comp
        anchors = {i for i in comp
                   if any(nb.GetIdx() not in comp for nb in mol.GetAtomWithIdx(i).GetNeighbors())}
        ends = [i for i in comp if mol.GetAtomWithIdx(i).GetDegree() == 1]
        if not ends:
            # An internal chain, attached at both ends (an alkylene between two groups). It
            # counts once if it is long enough, as in v1.2.0: one such chain never reaches the
            # two-tail threshold, so a PROTAC with one alkyl linker stays in scope, but the long
            # alkylene of an acetogenin (88I) or the aryl-capped acyl chain of an
            # alpha-galactosylceramide analogue (7DW) still counts beside their free tail.
            n_tails += 1 if len(comp) >= ACYL_MIN_TAIL else 0
            continue
        if not anchors:                       # a free hydrocarbon: both ends are free
            n_tails += 2 if len(comp) >= ACYL_MIN_TAIL and len(ends) >= 2 else 0
            continue

        def dist_from(src):
            d = {src: 0}
            q = [src]
            while q:
                cur = q.pop(0)
                for nb in mol.GetAtomWithIdx(cur).GetNeighbors():
                    k = nb.GetIdx()
                    if k in comp and k not in d:
                        d[k] = d[cur] + 1
                        q.append(k)
            return d

        long_ends = []
        for e in ends:
            d = dist_from(e)
            to_anchor = min((d[a] for a in anchors if a in d), default=None)
            if to_anchor is not None and to_anchor + 1 >= ACYL_MIN_TAIL:
                long_ends.append((e, d))
        clusters: list[list[int]] = []
        for e, d in long_ends:
            for cl in clusters:
                if any(d.get(o, 10 ** 6) <= _TAIL_END_MERGE_BONDS for o in cl):
                    cl.append(e)
                    break
            else:
                clusters.append([e])
        n_tails += len(clusters)
    return n_tails


def _hydrocarbon_group(mol, start: int, head: int) -> int:
    """Carbons of the pure hydrocarbon group that begins at atom `start` and hangs off atom
    `head`, or 0 if it is not one.

    The group is everything reachable from `start` through carbon atoms without passing
    `head`. It qualifies only if none of its carbons is aromatic and none is bonded to any
    heteroatom except `head` itself: a straight or branched alkyl tail, an unsaturated one, or
    one ending in a cyclohexyl (CYMAL). A group that reaches a second heteroatom (a linker
    going on to another warhead) is not a tail, which is what keeps PROTAC linkers out.
    """
    first = mol.GetAtomWithIdx(start)
    if first.GetSymbol() != "C":
        return 0
    group, stack = {start}, [start]
    while stack:
        cur = stack.pop()
        atom = mol.GetAtomWithIdx(cur)
        if atom.GetIsAromatic():
            return 0
        for nb in atom.GetNeighbors():
            k = nb.GetIdx()
            if k == head or k in group:
                continue
            if nb.GetSymbol() != "C":
                return 0
            group.add(k)
            stack.append(k)
    return len(group)


#: Minimum carbons of the hydrocarbon tail on a surfactant head (`detergent`) or on a
#: glycerol oxygen (`glycerolipid`). Seven is heptyl thioglucoside (HTG), the shortest
#: detergent tail in common crystallographic use.
DETERGENT_MIN_TAIL = 7
GLYCEROLIPID_MIN_TAIL = 8

_GLYCEROL = None


def _glycerolipid_score(mol) -> int:
    """Number of acyclic glycerol units carrying at least one fatty ester or ether.

    The core is three acyclic carbons CH2-CH-CH2, each bonded to an oxygen. An oxygen
    counts when it carries an acyl group, -O-C(=O)-R, or an alkyl group, -O-CH2-R, whose
    hydrocarbon part R is a pure tail of at least `GLYCEROLIPID_MIN_TAIL` carbons. That is
    the common skeleton of mono-, di- and triacylglycerols, every glycerophospholipid
    (PC, PE, PS, PG, PI, PA), lysophospholipids, plasmalogen-type ether lipids and
    galactolipids, however many tails survive in the deposited CCD and however short the
    second one is (9PE carries heptanoyl next to stearoyl).
    """
    global _GLYCEROL
    if _GLYCEROL is None:
        _GLYCEROL = Chem.MolFromSmarts("[CH2;!R]([OX2])[CH1;!R]([OX2])[CH2;!R][OX2]")
    n = 0
    for match in mol.GetSubstructMatches(_GLYCEROL):
        c1, o1, c2, o2, c3, o3 = match
        fatty = False
        for o_idx, c_idx in ((o1, c1), (o2, c2), (o3, c3)):
            o = mol.GetAtomWithIdx(o_idx)
            for nb in o.GetNeighbors():
                k = nb.GetIdx()
                if k == c_idx or nb.GetSymbol() != "C":
                    continue
                carbonyl = any(b.GetBondType() == Chem.BondType.DOUBLE and
                               b.GetOtherAtom(nb).GetSymbol() == "O" for b in nb.GetBonds())
                if carbonyl:                                 # ester: R hangs off the carbonyl
                    for r in nb.GetNeighbors():
                        # acyl length counts the carbonyl carbon: octanoyl = 8
                        if r.GetSymbol() == "C" and \
                                1 + _hydrocarbon_group(mol, r.GetIdx(), k) >= GLYCEROLIPID_MIN_TAIL:
                            fatty = True
                else:                                        # ether: R starts at this carbon
                    if _hydrocarbon_group(mol, k, o_idx) >= GLYCEROLIPID_MIN_TAIL:
                        fatty = True
        if fatty:
            n += 1
    return n


_DETERGENT_HEADS = None


def _detergent_score(mol) -> int:
    """Number of surfactant heads that carry a hydrocarbon tail of `DETERGENT_MIN_TAIL` or more.

    A head is an atom with a recognised polar group around it; its tail is a pure
    hydrocarbon group bonded directly to that atom (`_hydrocarbon_group`). Heads:

      glycoside       O or S bonded to the anomeric carbon of a sugar ring (alkyl glucosides,
                      maltosides and thioglucosides: OG, DDM, UDM, DM, HTG, OTG, CYMAL)
      polyethoxylate  an ether oxygen starting a run of three or more oxygens joined by
                      -CH2-CH2- (C8E4, C12E8, Brij, Thesit)
      amine oxide     N+ with an O- (LDAO)
      quaternary N    N+ with four carbons (DTAB, Fos-choline's ammonium is not the tail
                      bearer, but sulfobetaines and Zwittergents are)
      sulfate         O bonded to S(=O)(=O) (SDS)
      sulfonate       C-S(=O)(=O)O (alkyl sulfonates)
      phosphate       O bonded to P(=O) (Fos-choline, alkyl phosphates)
      glucamide       the carbonyl carbon of N-acyl-N-methylglucamine (MEGA-8/9/10)

    plus one fixed pattern for the alkylphenol ethoxylates, whose tail is aromatic: the
    4-(1,1,3,3-tetramethylbutyl)phenyl ether of Triton X (and its CCD fragments), matched
    with at least one ethoxy unit.

    A carboxylate is deliberately NOT a head: a fatty acid is a lipid that term 1 already
    owns, and palmitate is on the reference list of compounds term 3 must not exclude.
    """
    global _DETERGENT_HEADS
    if _DETERGENT_HEADS is None:
        _DETERGENT_HEADS = {
            "amine_oxide": Chem.MolFromSmarts("[NX4+]([OX1-])"),
            "quaternary_n": Chem.MolFromSmarts("[NX4+;H0]([#6])([#6])([#6])[#6]"),
            "sulfate": Chem.MolFromSmarts("[OX2]S(=O)(=O)[OX1,OX2H1,OX1-]"),
            "sulfonate": Chem.MolFromSmarts("[SX4](=O)(=O)([OX1-,OX2H1])[#6]"),
            "phosphate": Chem.MolFromSmarts("[OX2]P(=O)([OX1-,OX2])[OX1-,OX2]"),
            "glucamide": Chem.MolFromSmarts(
                "[CX3](=O)N(C)C[CH;!R](O)[CH;!R](O)[CH;!R](O)[CH;!R](O)[CH2]O"),
            "triton": Chem.MolFromSmarts("CC(C)(C)CC(C)(C)c1ccc(O[CH2][CH2]O)cc1"),
        }
    heads: set[int] = set()

    # glycoside O/S on a sugar ring's anomeric carbon
    # In a nucleotide or a nucleotide-sugar conjugate, an alkyl glycoside is not a surfactant
    # head: YDD, an ADP-ribose whose distal ribose carries a 1-O-tetradecyl group, is a
    # nucleotide analogue. A molecule holding a nucleoside (a sugar ring with a ring carbon
    # bonded to an aromatic atom, the nucleobase) is therefore not tested for glycoside heads.
    sugar_rings = [ring for ring in mol.GetRingInfo().AtomRings() if _is_sugar_ring(mol, ring)]
    has_nucleoside = any(nb.GetIsAromatic() and nb.GetIdx() not in ring
                         for ring in sugar_rings for i in ring
                         for nb in mol.GetAtomWithIdx(i).GetNeighbors())
    sugar_atoms = set() if has_nucleoside else {i for ring in sugar_rings for i in ring}
    for atom in mol.GetAtoms():
        if atom.GetSymbol() in ("O", "S") and atom.GetDegree() == 2 and not atom.IsInRing():
            nbs = atom.GetNeighbors()
            if any(n.GetIdx() in sugar_atoms for n in nbs):
                for n in nbs:
                    if n.GetIdx() not in sugar_atoms and \
                            _hydrocarbon_group(mol, n.GetIdx(), atom.GetIdx()) >= DETERGENT_MIN_TAIL:
                        heads.add(atom.GetIdx())

    # polyethoxylate: an ether O at the end of a run of >= 3 oxygens joined by -CH2-CH2-
    eth = Chem.MolFromSmarts("[OX2;!R][CH2;!R][CH2;!R][OX2;!R][CH2;!R][CH2;!R][OX2;!R]")
    for m in mol.GetSubstructMatches(eth, uniquify=False):
        for o_idx in (m[0], m[6]):
            o = mol.GetAtomWithIdx(o_idx)
            for n in o.GetNeighbors():
                if n.GetIdx() not in m and \
                        _hydrocarbon_group(mol, n.GetIdx(), o_idx) >= DETERGENT_MIN_TAIL:
                    heads.add(o_idx)

    for name in ("amine_oxide", "quaternary_n", "sulfate", "sulfonate", "phosphate"):
        # uniquify=False: a phosphodiester or a sulfate half-ester matches with either oxygen
        # first, and the one bonded to the tail must be among the matches tried
        for m in mol.GetSubstructMatches(_DETERGENT_HEADS[name], uniquify=False):
            h = m[0]                         # N+, bridging O, S or ester O
            # every neighbour is tried, matched or not: the tail carbon of a quaternary
            # ammonium or a sulfonate is itself part of the match
            for n in mol.GetAtomWithIdx(h).GetNeighbors():
                if _hydrocarbon_group(mol, n.GetIdx(), h) >= DETERGENT_MIN_TAIL:
                    heads.add(h)

    for m in mol.GetSubstructMatches(_DETERGENT_HEADS["glucamide"], uniquify=False):
        c = m[0]
        for n in mol.GetAtomWithIdx(c).GetNeighbors():
            # acyl length counts the carbonyl carbon: MEGA-8 is octanoyl
            if n.GetIdx() not in m and n.GetSymbol() == "C" and \
                    1 + _hydrocarbon_group(mol, n.GetIdx(), c) >= DETERGENT_MIN_TAIL:
                heads.add(c)

    n_triton = len(mol.GetSubstructMatches(_DETERGENT_HEADS["triton"]))
    return len(heads) + n_triton


def _is_sugar_ring(mol, ring) -> bool:
    """A saturated 5- or 6-membered ring with one ring oxygen, all other ring atoms
    sp3 carbon, and at least three exocyclic O or N substituents on its carbons."""
    if len(ring) not in (5, 6):
        return False
    ring_set = set(ring)
    n_oxygen = 0
    n_subst = 0
    for idx in ring:
        atom = mol.GetAtomWithIdx(idx)
        if atom.GetSymbol() == "O":
            n_oxygen += 1
            continue
        if atom.GetSymbol() != "C" or atom.GetIsAromatic() or atom.GetHybridization() != Chem.HybridizationType.SP3:
            return False
        for nb in atom.GetNeighbors():
            if nb.GetIdx() not in ring_set and nb.GetSymbol() in ("O", "N"):
                n_subst += 1
    return n_oxygen == 1 and n_subst >= 3


def _glycan_score(mol) -> int:
    """
    Size of the largest group of sugar rings joined through a bridging oxygen
    (0 when there is no sugar ring; 1 for a single sugar).

    Structural rather than SMARTS-based, because ring size, ring-oxygen position,
    amino and keto sugars and acyl or phosphate substituents vary too much for one
    pattern. Two rings are joined when a two-connected oxygen bonds a carbon of each, or the
    hydroxymethyl carbon of one (a 1->6 link) (the
    ring oxygen of a sugar bonds two carbons of the same ring and joins nothing; an
    orthoester oxygen, which sits in a second ring, does join).
    """
    rings = [r for r in mol.GetRingInfo().AtomRings() if _is_sugar_ring(mol, r)]
    if not rings:
        return 0
    owner: dict[int, int] = {}
    exo: dict[int, int] = {}
    for i, ring in enumerate(rings):
        for idx in ring:
            owner.setdefault(idx, i)
    # A hydroxymethyl carbon (C6 of a hexose: not in the ring, bonded to one sugar-ring carbon and
    # one oxygen) belongs to its ring, so that a 1->6 link (ring-O-CH2-ring) joins two rings.
    for idx, i in list(owner.items()):
        for nb in mol.GetAtomWithIdx(idx).GetNeighbors():
            j = nb.GetIdx()
            if (j not in owner and nb.GetSymbol() == "C" and nb.GetDegree() == 2
                    and any(x.GetSymbol() == "O" for x in nb.GetNeighbors())):
                exo.setdefault(j, i)
    parent = list(range(len(rings)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for atom in mol.GetAtoms():
        if atom.GetSymbol() != "O" or atom.GetDegree() != 2:
            continue
        ends = {owner.get(nb.GetIdx(), exo.get(nb.GetIdx())) for nb in atom.GetNeighbors()
                if nb.GetSymbol() == "C" and (nb.GetIdx() in owner or nb.GetIdx() in exo)}
        if len(ends) == 2:
            a, b = ends
            parent[find(a)] = find(b)
    sizes: dict[int, int] = {}
    for i in range(len(rings)):
        sizes[find(i)] = sizes.get(find(i), 0) + 1
    return max(sizes.values())


#: Glycan-family exception: an oligosaccharide is a glycoside, not a glycan, when its largest
#: non-sugar fragment (the aglycone) carries a ring and has at least this many heavy atoms.
#: Declared with a margin on both sides, not fitted: chromogenic and fluorogenic tags on
#: synthetic glycan substrates have 9 (4-nitrophenyl) to 13 (4-methylumbelliferyl) heavy atoms,
#: drug aglycones start in the mid-20s (digitoxigenin, the cardenolide of digitoxin, has 26).
GLYCOSIDE_MIN_AGLYCONE = 20


def _glycoside_aglycone(mol) -> tuple[int, int]:
    """(heavy atoms, rings) of the largest fragment left once the sugar rings are removed.

    Removed with each sugar ring: its exocyclic O and N substituents (so the glycosidic oxygen
    goes and the aglycone comes away) and its hydroxymethyl carbon. (0, 0) when the compound is
    all sugar. Ring counting uses the fragment's own ring perception, so a ring cut open by the
    removal does not count."""
    sugar = [set(r) for r in mol.GetRingInfo().AtomRings() if _is_sugar_ring(mol, r)]
    if not sugar:
        return 0, 0
    drop: set[int] = set().union(*sugar)
    for ring in sugar:
        for idx in ring:
            for nb in mol.GetAtomWithIdx(idx).GetNeighbors():
                j = nb.GetIdx()
                if j in drop:
                    continue
                if nb.GetSymbol() in ("O", "N"):
                    drop.add(j)
                elif (nb.GetSymbol() == "C" and nb.GetDegree() <= 2
                      and any(x.GetSymbol() == "O" for x in nb.GetNeighbors())):
                    drop.add(j)
    keep = [a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in drop and a.GetAtomicNum() > 1]
    if not keep:
        return 0, 0
    rw = Chem.RWMol(mol)
    for idx in sorted(drop, reverse=True):
        rw.RemoveAtom(idx)
    frags = Chem.GetMolFrags(rw.GetMol(), asMols=True, sanitizeFrags=False)
    best = max(frags, key=lambda f: f.GetNumHeavyAtoms())
    best.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(best)
    return best.GetNumHeavyAtoms(), best.GetRingInfo().NumRings()


def _is_glycoside(mol) -> bool:
    """An oligosaccharide on a drug-sized, ring-bearing aglycone (see GLYCOSIDE_MIN_AGLYCONE)."""
    n_heavy, n_rings = _glycoside_aglycone(mol)
    return n_rings > 0 and n_heavy >= GLYCOSIDE_MIN_AGLYCONE


def _polyether_score(mol) -> int:
    """Largest group of non-ring oxygens joined through -CH2-CH2- links (0 if none).

    A chain of n ethylene glycol units, HO-(CH2CH2O)n-R, scores n + 1.
    """
    def ethylene_partner(o_atom, via):
        """The oxygen two carbons away from ``o_atom`` through carbon ``via``."""
        if via.GetSymbol() != "C" or via.IsInRing() or via.GetTotalNumHs() != 2:
            return None
        for c2 in via.GetNeighbors():
            if c2.GetIdx() == o_atom.GetIdx() or c2.GetSymbol() != "C":
                continue
            if c2.IsInRing() or c2.GetTotalNumHs() != 2:
                continue
            for o2 in c2.GetNeighbors():
                if o2.GetSymbol() == "O" and not o2.IsInRing() and o2.GetIdx() != o_atom.GetIdx() \
                        and o2.GetIdx() != via.GetIdx():
                    return o2.GetIdx()
        return None

    oxygens = [a for a in mol.GetAtoms() if a.GetSymbol() == "O" and not a.IsInRing()]
    parent = {a.GetIdx(): a.GetIdx() for a in oxygens}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for o in oxygens:
        for c in o.GetNeighbors():
            partner = ethylene_partner(o, c)
            if partner is not None and partner in parent:
                parent[find(o.GetIdx())] = find(partner)
    sizes: dict[int, int] = {}
    for o in oxygens:
        r = find(o.GetIdx())
        sizes[r] = sizes.get(r, 0) + 1
    return max(sizes.values()) if sizes else 0


#: Atomic numbers of the metals (the metalloids B, Si, Ge, As, Sb, Te and the halogens, noble gases and
#: non-metals are not): alkali, alkaline earth, transition, post-transition, lanthanide, actinide.
_METALS = frozenset(
    {3, 4, 11, 12, 13, 19, 20, 31, 37, 38, 49, 50, 55, 56, 81, 82, 83, 84, 87, 88}
    | set(range(21, 31)) | set(range(39, 49)) | set(range(57, 80 + 1)) | set(range(89, 104))
)


def _metal_cluster_score(mol) -> int:
    """Size of the largest group of metal atoms linked to each other, directly or through one
    shared non-metal atom (mu-S, mu-O, ...). 1 for a mononuclear compound, 0 for no metal."""
    metals = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() in _METALS]
    if not metals:
        return 0
    parent = {m: m for m in metals}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    mset = set(metals)
    for m in metals:
        for nb in mol.GetAtomWithIdx(m).GetNeighbors():
            j = nb.GetIdx()
            if j in mset:
                union(m, j)                                 # metal-metal bond
            else:
                for nb2 in nb.GetNeighbors():               # a shared bridging atom
                    if nb2.GetIdx() in mset:
                        union(m, nb2.GetIdx())
    sizes: dict[int, int] = {}
    for m in metals:
        r = find(m)
        sizes[r] = sizes.get(r, 0) + 1
    return max(sizes.values())


#: ``is_macrocycle`` is True when the largest ring of the smallest set of smallest rings has at
#: least this many atoms (the usual definition of a macrocycle). A label, not an exclusion.
MACROCYCLE_MIN_RING = 12


def macrocycle_label(smiles: str | None) -> tuple[int | None, bool | None]:
    """``(max_ring_size, is_macrocycle)`` for one SMILES; ``(None, None)`` when it cannot be
    computed (no RDKit, no SMILES, unparsable), which is not the same as ``False``. A compound
    without a ring has ``max_ring_size`` 0."""
    if not _HAVE_RDKIT or not isinstance(smiles, str) or not smiles.strip():
        return None, None
    mol = _mol_from_smiles(smiles)
    if mol is None:
        return None, None
    n = max((len(r) for r in mol.GetRingInfo().AtomRings()), default=0)
    return n, n >= MACROCYCLE_MIN_RING


_PEPTIDE_BOND = None


def _peptide_score(mol) -> int:
    """Number of alpha-amino-acid amide bonds, N-C(alpha)-C(=O)-N (one per carbonyl)."""
    global _PEPTIDE_BOND
    if _PEPTIDE_BOND is None:
        _PEPTIDE_BOND = Chem.MolFromSmarts("[NX3][CX4]C(=[OX1])[NX3]")
    return len({m[2] for m in mol.GetSubstructMatches(_PEPTIDE_BOND)})


#: ``is_peptide`` is True at this many alpha-amino-acid amide bonds or more (a label, not an exclusion).
#: Five: a linear hexapeptide or a cyclic pentapeptide (a ring has as many amide bonds as residues).
#: On the 2026-11-11 build every compound with five or more was a peptide; at four a VHL-based
#: degrader (YFH) already appears among macrocyclic peptidomimetics.
PEPTIDE_MIN_BONDS = 5

#: A macrocycle is also labelled a peptide when this many amide bonds (any C(=O)-N, so a spacer such as
#: 3-(aminomethyl)phenylacetic acid or a GABA unit counts) lie in one ring of at least
#: ``MACROCYCLE_MIN_RING`` atoms. On the 2026-11-11 build a series of cyclic peptides of one scaffold
#: (rings of 23-26 atoms, five ring amides) was split by the bond cut-off alone: members with five
#: alpha-amino-acid amide bonds were peptides, members with one residue replaced by such a spacer (four or
#: three) were not. Ring amides of the next compounds: 4 (two natural cyclopeptides), 3 (a lasso-like
#: series and a macrolactam), 2 or fewer for macrocyclic degraders and glues.
PEPTIDE_MIN_RING_AMIDES = 5


def _mol_from_smiles(smiles: str):
    """RDKit molecule, or None. PDBe writes some charged and hypervalent atoms (an unprotonated
    ``[N](C)(C)C``, ``[N]2=C``) in a way strict valence checking refuses, which left 15 of 2,940
    compounds unevaluated; those are parsed without the valence check and sanitised for
    everything else (ring perception, aromaticity), which is all the substructure and
    peptide terms need."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is not None:
        return mol
    try:
        mol = Chem.MolFromSmiles(smiles, sanitize=False)
        if mol is None:
            return None
        mol.UpdatePropertyCache(strict=False)
        Chem.SanitizeMol(mol, Chem.SANITIZE_ALL ^ Chem.SANITIZE_PROPERTIES)
        return mol
    except Exception:
        return None


_AMIDE = None


def _ring_amide_count(mol) -> int:
    """Largest number of amide bonds (carbonyl carbon and nitrogen) that lie in one ring of at least
    ``MACROCYCLE_MIN_RING`` atoms; 0 without such a ring."""
    global _AMIDE
    if _AMIDE is None:
        _AMIDE = Chem.MolFromSmarts("[CX3](=[OX1])[NX3]")
    big = [set(r) for r in mol.GetRingInfo().AtomRings() if len(r) >= MACROCYCLE_MIN_RING]
    if not big:
        return 0
    pairs = {(m[0], m[2]) for m in mol.GetSubstructMatches(_AMIDE)}
    return max(sum(1 for c, n in pairs if c in ring and n in ring) for ring in big)


def ring_amide_label(smiles: str | None) -> int | None:
    """Number of amide bonds in the most amide-rich macrocyclic ring; ``None`` when it cannot be
    computed (no RDKit, no SMILES, unparsable)."""
    if not _HAVE_RDKIT or not isinstance(smiles, str) or not smiles.strip():
        return None
    mol = _mol_from_smiles(smiles)
    return None if mol is None else _ring_amide_count(mol)


def peptide_label(smiles: str | None) -> tuple[int | None, bool | None]:
    """``(n_peptide_bonds, is_peptide)`` for one SMILES; ``(None, None)`` when it cannot be
    computed (no RDKit, no SMILES, unparsable), which is not the same as ``False``."""
    if not _HAVE_RDKIT or not isinstance(smiles, str) or not smiles.strip():
        return None, None
    mol = _mol_from_smiles(smiles)
    if mol is None:
        return None, None
    n = _peptide_score(mol)
    return n, n >= PEPTIDE_MIN_BONDS


def entry_peptide_flag(df: pd.DataFrame, verdict: pd.DataFrame,
                       ccd_column: str = "valid_ligand_entity_to_id") -> pd.Series:
    """Per entry: True if any bridging compound of the entry is labelled a peptide.

    ``df`` is an entry-level frame whose ``ccd_column`` holds ``{entity: ccd}`` dicts (as
    ``df_final_all`` does); ``verdict`` is the frame ``apply_scope_rule`` returns, or the
    ``compound_designed_chemistry`` table. False when no bridging compound is a peptide,
    and False (not missing) for a compound absent from the table, which bridges nothing.
    Returns a boolean Series on ``df``'s index. A verdict table without ``is_peptide``
    (written before the label existed) raises, instead of reporting no peptides.
    """
    lookup = peptide_lookup(verdict)
    return df[ccd_column].map(
        lambda d: row_peptide_columns(d, lookup)["peptide_ligand"]).astype(bool)


def peptide_lookup(verdict: pd.DataFrame) -> dict:
    """``{"bonds": {ccd: n_peptide_bonds}, "peptides": {ccd, ...}}`` from a verdict table.

    Raises ``KeyError`` for a table written before the label existed (no ``is_peptide``):
    an old table must not read as "no peptides".
    """
    if "is_peptide" not in verdict.columns or "n_peptide_bonds" not in verdict.columns:
        raise KeyError("the verdict table has no is_peptide / n_peptide_bonds columns: "
                       "re-run pipeline Step 5.6d")
    bonds = {str(c): int(n) for c, n in verdict["n_peptide_bonds"].items() if pd.notna(n)}
    peptides = {str(c) for c, v in verdict["is_peptide"].items() if pd.notna(v) and bool(v)}
    return {"bonds": bonds, "peptides": peptides}


def row_peptide_columns(ccd_map, lookup: Mapping) -> dict:
    """The three per-entry peptide columns from the entry's bridging compounds.

    ``ccd_map`` is the ``{ligand_entity: ccd}`` dict (``valid_ligand_entity_to_id``).

    ``peptide_ligand``       True if any bridging compound is a peptide
    ``n_peptide_bonds``      the largest peptide-bond count among the bridging compounds the
                             label was computed for (``None`` when it was computed for none)
    ``peptide_ligand_ccds``  sorted list of the peptide compounds
    """
    ccds = sorted({str(c) for c in (ccd_map.values() if isinstance(ccd_map, dict) else ()) if c})
    known = [lookup["bonds"][c] for c in ccds if c in lookup["bonds"]]
    peps = [c for c in ccds if c in lookup["peptides"]]
    return {"peptide_ligand": bool(peps),
            "n_peptide_bonds": max(known) if known else None,
            "peptide_ligand_ccds": peps}


def annotate_peptide_ligands(df: pd.DataFrame, verdict: pd.DataFrame, *,
                             ccd_column: str = "valid_ligand_entity_to_id",
                             copy: bool = True) -> pd.DataFrame:
    """Add ``peptide_ligand``, ``n_peptide_bonds`` and ``peptide_ligand_ccds`` to an entry frame.

    Purely additive, like ``partner_scope.annotate_peptide_partners``: nothing is renamed or
    dropped, and re-running overwrites the three columns. Note the difference between the
    two labels: ``has_peptide_partner`` says a PROTEIN PARTNER of the entry is peptide-sized;
    ``peptide_ligand`` says a BRIDGING COMPOUND is a peptide.
    """
    lookup = peptide_lookup(verdict)
    out = df.copy() if copy else df
    cols = out[ccd_column].map(lambda m: row_peptide_columns(m, lookup))
    out["peptide_ligand"] = cols.map(lambda d: d["peptide_ligand"]).astype(bool)
    out["n_peptide_bonds"] = pd.array([d["n_peptide_bonds"] for d in cols], dtype="Int64")
    out["peptide_ligand_ccds"] = cols.map(lambda d: d["peptide_ligand_ccds"])
    return out


def macrocycle_lookup(verdict: pd.DataFrame) -> dict:
    """``{"rings": {ccd: max_ring_size}, "macrocycles": {ccd, ...}}`` from a verdict table.

    Raises ``KeyError`` for a table written before the label existed (no ``is_macrocycle``):
    an old table must not read as "no macrocycles".
    """
    if "is_macrocycle" not in verdict.columns or "max_ring_size" not in verdict.columns:
        raise KeyError("the verdict table has no is_macrocycle / max_ring_size columns: "
                       "re-run pipeline Step 5.6d")
    rings = {str(c): int(n) for c, n in verdict["max_ring_size"].items() if pd.notna(n)}
    macros = {str(c) for c, v in verdict["is_macrocycle"].items() if pd.notna(v) and bool(v)}
    return {"rings": rings, "macrocycles": macros}


def row_macrocycle_columns(ccd_map, lookup: Mapping) -> dict:
    """The three per-entry macrocycle columns from the entry's bridging compounds.

    ``macrocycle_ligand``       True if any bridging compound is a macrocycle
    ``max_ring_size``           the largest ring among the bridging compounds the label was
                                computed for (``None`` when it was computed for none)
    ``macrocycle_ligand_ccds``  sorted list of the macrocyclic compounds
    """
    ccds = sorted({str(c) for c in (ccd_map.values() if isinstance(ccd_map, dict) else ()) if c})
    known = [lookup["rings"][c] for c in ccds if c in lookup["rings"]]
    macros = [c for c in ccds if c in lookup["macrocycles"]]
    return {"macrocycle_ligand": bool(macros),
            "max_ring_size": max(known) if known else None,
            "macrocycle_ligand_ccds": macros}


def annotate_macrocycle_ligands(df: pd.DataFrame, verdict: pd.DataFrame, *,
                                ccd_column: str = "valid_ligand_entity_to_id",
                                copy: bool = True) -> pd.DataFrame:
    """Add ``macrocycle_ligand``, ``max_ring_size`` and ``macrocycle_ligand_ccds`` to an entry
    frame. Purely additive; re-running overwrites the three columns. The label is per entry
    and nothing is removed from any subset. Note that ``n_peptide_bonds`` and ``max_ring_size``
    are maxima over the entry's compounds and may come from different compounds."""
    lookup = macrocycle_lookup(verdict)
    out = df.copy() if copy else df
    cols = out[ccd_column].map(lambda m: row_macrocycle_columns(m, lookup))
    out["macrocycle_ligand"] = cols.map(lambda d: d["macrocycle_ligand"]).astype(bool)
    out["max_ring_size"] = pd.array([d["max_ring_size"] for d in cols], dtype="Int64")
    out["macrocycle_ligand_ccds"] = cols.map(lambda d: d["macrocycle_ligand_ccds"])
    return out


@dataclass(frozen=True)
class SubstructureVerdict:
    """Outcome of term 3 for one compound."""
    matched: bool
    terms: tuple[str, ...]
    counts: Mapping[str, int]
    parse_ok: bool
    #: The glycan family would have fired, but the compound is a glycoside of a drug-sized,
    #: ring-bearing aglycone (``GLYCOSIDE_MIN_AGLYCONE``) and was kept.
    glycoside_spared: bool = False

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

    mol = _mol_from_smiles(smiles)
    if mol is None:
        return SubstructureVerdict(False, (), {}, False)

    patterns = _compiled_patterns()
    counts: dict[str, int] = {}
    hits: list[str] = []
    glycoside_spared = False
    for rule in SUBSTRUCTURE_RULES:
        if rule.name == "tetrapyrrole":
            score = _tetrapyrrole_score(mol)
        elif rule.name == "glycan":
            score = _glycan_score(mol)
        elif rule.name == "polyether":
            score = _polyether_score(mol)
        elif rule.name == "acyl_lipid":
            score = _acyl_chain_score(mol)
        elif rule.name == "metal_cluster":
            score = _metal_cluster_score(mol)
        elif rule.name == "glycerolipid":
            score = _glycerolipid_score(mol)
        elif rule.name == "detergent":
            score = _detergent_score(mol)
        else:
            score = sum(
                len(mol.GetSubstructMatches(patt)) for patt in patterns[rule.name]
            )
        counts[rule.name] = score
        if score >= rule.min_matches:
            if rule.name == "glycan" and _is_glycoside(mol):
                glycoside_spared = True          # sugars on a drug-sized aglycone: not a glycan
                continue
            hits.append(rule.name)

    return SubstructureVerdict(bool(hits), tuple(hits), counts, True, glycoside_spared)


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
            "glycoside_spared": v.glycoside_spared,
        }
        for rule in SUBSTRUCTURE_RULES:
            row[f"n_{rule.name}"] = v.counts.get(rule.name, 0)
        rows.append(row)
    out = pd.DataFrame(rows)
    return out.set_index("ccd_code") if len(out) else out


# ---------------------------------------------------------------------------
# The full three-term rule
# ---------------------------------------------------------------------------

def rule_text(class_term: bool, substructure_term: bool, list_term: bool = True,
              exemption_term: bool = True, lipid_list_term: bool = True) -> str:
    """The rule as one quotable string, naming only the terms actually used."""
    parts = []
    if class_term:
        parts.append(
            f"ligand_class not in {NON_DESIGNED_CLASSES} [Step 5.6b; steroid hormones and "
            f"cyclic terpenoids are not lipids]"
        )
    parts.append(f"frequency_in_pdb <= {FREQUENCY_THRESHOLD}"
                 + (" or a named approved drug" if exemption_term else "") + " [Step 5.1]")
    if substructure_term:
        names = "/".join(r.name for r in SUBSTRUCTURE_RULES)
        parts.append(f"no {names} substructure (glycosides of a drug-sized aglycone are not "
                     f"glycans) [Step 5.6d, RDKit]")
    if list_term:
        parts.append("not a named steroidal detergent [Step 5.6d, CCD list]")
    if lipid_list_term:
        parts.append("not a named lipid [Step 5.6d, CCD list]")
    return " AND ".join(parts)


def apply_scope_rule(
    ccd_codes: Sequence[str],
    ligand_class: Mapping[str, str] | None = None,
    frequency: Mapping[str, float] | None = None,
    smiles: Mapping[str, str | None] | None = None,
    frequency_threshold: int = FREQUENCY_THRESHOLD,
    named_detergents: Mapping[str, str] | None = NAMED_DETERGENTS,
    frequency_exempt: Mapping[str, str] | None = FREQUENCY_EXEMPT_DRUGS,
    named_lipids: Mapping[str, str] | None = NAMED_LIPIDS,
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
    named_detergents
        {ccd: description} excluded by code (term 4).  It needs neither RDKit nor a
        SMILES, so it applies in the two-term fallback too.  None disables it.
    frequency_exempt
        {ccd: description} of approved drugs exempt from term 2 only (terms 1, 3 and 4
        still apply). None disables the exemption.
    named_lipids
        {ccd: description} of lipids excluded by code (term 4, second list), recorded in
        the column `excluded_by_named_lipid`. None disables it.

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
    list_term = named_detergents is not None
    exempt_term = frequency_exempt is not None
    lipid_list_term = named_lipids is not None

    sub_frame = classify_many(smiles) if sub_term else None
    pep_term = smiles is not None and _HAVE_RDKIT

    rows = []
    for ccd in ccd_codes:
        lc = (ligand_class or {}).get(ccd)
        freq = (frequency or {}).get(ccd)

        by_class = bool(class_term and lc in NON_DESIGNED_CLASSES)
        above_freq = bool(
            freq_term and freq is not None and float(freq) > frequency_threshold
        )
        freq_exempted = bool(above_freq and exempt_term and ccd in frequency_exempt)
        by_freq = above_freq and not freq_exempted

        by_sub = False
        sub_reason = ""
        parsed = None
        spared = None
        if sub_frame is not None and ccd in sub_frame.index:
            by_sub = bool(sub_frame.at[ccd, "excluded_by_substructure"])
            sub_reason = str(sub_frame.at[ccd, "substructure_terms"] or "")
            parsed = bool(sub_frame.at[ccd, "smiles_parsed"])
            spared = bool(sub_frame.at[ccd, "glycoside_spared"])

        by_list = bool(list_term and ccd in named_detergents)
        by_named_lipid = bool(lipid_list_term and ccd in named_lipids)

        reasons = []
        if by_class:
            reasons.append(f"class:{lc}")
        if by_freq:
            reasons.append(f"frequency:{int(freq)}")
        if by_sub:
            reasons.append(f"substructure:{sub_reason}")
        if by_list:
            reasons.append("list:detergent")
        if by_named_lipid:
            reasons.append("list:lipid")

        n_pep, is_pep = peptide_label((smiles or {}).get(ccd)) if pep_term else (None, None)
        n_ring_am = ring_amide_label((smiles or {}).get(ccd)) if pep_term else None
        if is_pep is not None and n_ring_am is not None:
            is_pep = bool(is_pep or n_ring_am >= PEPTIDE_MIN_RING_AMIDES)    # cyclic peptide with spacers
        ring, is_mac = macrocycle_label((smiles or {}).get(ccd)) if pep_term else (None, None)

        rows.append({
            "ccd_code": ccd,
            "n_peptide_bonds": n_pep,
            "n_ring_amides": n_ring_am,
            "is_peptide": is_pep,
            "max_ring_size": ring,
            "is_macrocycle": is_mac,
            "ligand_class": lc,
            "frequency_in_pdb": freq,
            "excluded_by_class": by_class,
            "excluded_by_frequency": by_freq,
            "excluded_by_substructure": by_sub,
            "excluded_by_list": by_list,
            "excluded_by_named_lipid": by_named_lipid,
            "frequency_exempted": freq_exempted,
            "glycoside_spared": spared,
            "substructure_terms": sub_reason,
            "smiles_parsed": parsed,
            "is_designed_chemistry": not (by_class or by_freq or by_sub or by_list
                                          or by_named_lipid),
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
        "rule": rule_text(class_term, sub_term, list_term, exempt_term, lipid_list_term),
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
        "list_term_applied": list_term,
        "named_detergents": dict(named_detergents or {}),
        "n_excluded_by_list": int(frame["excluded_by_list"].sum()),
        "n_excluded_by_list_only": int((frame["excluded_by_list"] & ~frame["excluded_by_class"]
                                        & ~frame["excluded_by_frequency"]
                                        & ~frame["excluded_by_substructure"]).sum()),
        "named_lipid_term_applied": lipid_list_term,
        "named_lipids": dict(named_lipids or {}),
        "n_excluded_by_named_lipid": int(frame["excluded_by_named_lipid"].sum()),
        "n_excluded_by_named_lipid_only": int((frame["excluded_by_named_lipid"]
                                               & ~frame["excluded_by_class"]
                                               & ~frame["excluded_by_frequency"]
                                               & ~frame["excluded_by_substructure"]
                                               & ~frame["excluded_by_list"]).sum()),
        "frequency_exemption_applied": exempt_term,
        "frequency_exempt_drugs": dict(frequency_exempt or {}),
        "n_frequency_exempted": int(frame["frequency_exempted"].sum()),
        "glycoside_min_aglycone": GLYCOSIDE_MIN_AGLYCONE,
        "n_glycoside_spared": int(frame["glycoside_spared"].fillna(False).astype(bool).sum()),
        "peptide_label_applied": pep_term,
        "peptide_min_bonds": PEPTIDE_MIN_BONDS,
        "peptide_min_ring_amides": PEPTIDE_MIN_RING_AMIDES,
        "n_peptide_by_ring_amides_only": int((frame["is_peptide"].fillna(False).astype(bool)
                                              & (frame["n_peptide_bonds"].fillna(0) < PEPTIDE_MIN_BONDS)).sum()),
        "n_peptide": int(frame["is_peptide"].fillna(False).astype(bool).sum()),
        "n_peptide_in_scope": int((frame["is_peptide"].fillna(False).astype(bool)
                                   & frame["is_designed_chemistry"]).sum()),
        "macrocycle_label_applied": pep_term,
        "macrocycle_min_ring": MACROCYCLE_MIN_RING,
        "n_macrocycle": int(frame["is_macrocycle"].fillna(False).astype(bool).sum()),
        "n_macrocycle_in_scope": int((frame["is_macrocycle"].fillna(False).astype(bool)
                                      & frame["is_designed_chemistry"]).sum()),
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
    ]
    if rule.get("list_term_applied"):
        named = frame[frame["excluded_by_list"]].index.tolist() if "excluded_by_list" in frame else []
        lines.append(
            f"    by the named-detergent list : {rule['n_excluded_by_list']}"
            f"  ({rule['n_excluded_by_list_only']} caught ONLY here)"
            + (f": {', '.join(named)}" if named else ""))
    if rule.get("named_lipid_term_applied"):
        nl = (frame[frame["excluded_by_named_lipid"]].index.tolist()
              if "excluded_by_named_lipid" in frame else [])
        lines.append(
            f"    by the named-lipid list     : {rule['n_excluded_by_named_lipid']}"
            f"  ({rule['n_excluded_by_named_lipid_only']} caught ONLY here)"
            + (f": {', '.join(nl)}" if nl else ""))
    if rule.get("frequency_exemption_applied"):
        ex = frame.index[frame["frequency_exempted"]].tolist()
        lines.append(
            f"    exempt from the frequency term (named approved drugs): {len(ex)}"
            + (f": {', '.join(ex)}" if ex else ""))
    if rule.get("substructure_term_applied") and "glycoside_spared" in frame:
        gs = frame.index[frame["glycoside_spared"].fillna(False).astype(bool)].tolist()
        lines.append(
            f"    glycosides kept by the glycan family (aglycone >= "
            f"{rule['glycoside_min_aglycone']} heavy atoms with a ring): {len(gs)}"
            + (f": {', '.join(gs)}" if gs else ""))
    lines.append(f"  rule: {rule['rule']}")
    if rule.get("peptide_label_applied"):
        lines.append(
            f"  peptides (>= {rule['peptide_min_bonds']} alpha-amino-acid amide bonds, or a macrocycle with "
            f">= {rule['peptide_min_ring_amides']} amide bonds in its ring), "
            f"labelled and NOT excluded: {rule['n_peptide']} "
            f"({rule['n_peptide_in_scope']} in scope; {rule['n_peptide_by_ring_amides_only']} only by the ring criterion)")
    else:
        lines.append("  peptide label NOT computed (no RDKit or no SMILES): is_peptide is empty")
    if rule.get("macrocycle_label_applied"):
        lines.append(
            f"  macrocycles (a ring of >= {rule['macrocycle_min_ring']} atoms), "
            f"labelled and NOT excluded: {rule['n_macrocycle']} "
            f"({rule['n_macrocycle_in_scope']} in scope)")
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
