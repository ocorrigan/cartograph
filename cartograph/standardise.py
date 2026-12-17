"""One preparation pipeline for every molecule this application measures.

Why this module exists
----------------------
PMI, UMAP fingerprints, Tanimoto similarity, physicochemical descriptors,
molecule images and enumeration products each used to take whatever SMILES
arrived and hand it straight to RDKit. That is fine until two routes disagree.
A carboxylate drawn as its sodium salt gets a molecular weight including the
sodium on the properties page, a fingerprint containing the sodium on the UMAP
page, and a conformer ensemble for the whole ion pair on the shape page - three
numbers that are each internally consistent and none of which describe the
molecule the chemist thinks they drew.

Everything here is about making one molecule produce one answer. The pipeline
order is fixed in cartograph.config and documented there; this module
implements it and reports what it did.

What a caller gets back
-----------------------
A StandardisationResult, always - this module does not raise on bad input.
`ok` says whether the molecule may be analysed; `smiles` is the standardised
form; `original` is exactly what arrived, unmodified, so a result can always be
traced back to the input that produced it; `warnings` is a list of structured
Warning records describing every change; `error` explains a rejection.

A rejection is not a failure of this module. It is the answer.

The two capping functions
-------------------------
There are two, they are not interchangeable, and confusing them would be a
quiet scientific error:

  * cap_attachment_points() - in this module - replaces a wildcard with
    HYDROGEN. It is used when a fragment must be analysed, rendered or
    described as a standalone structure. Hydrogen is the neutral choice: it
    adds no heavy atom, no mass to speak of, and does not invent connectivity
    the fragment does not have.

  * capped_mol() - in cartograph.fg_filters, if that module is present -
    replaces a wildcard with CARBON, purely so a SMARTS match sees the
    electronic environment the fragment will have once it is coupled. A
    fragment written `*OC` is an ether in the product, not an alcohol, and
    carbon-capping is what makes the substructure filter say so.

Hydrogen capping describes the fragment. Carbon capping predicts the product.
Neither is a substitute for the other, and they deliberately live in separate
modules so that a future edit to one cannot silently change the other.

Dummy-atom policy
-----------------
An atom of atomic number 0 is legal in exactly two places: an enumeration
scaffold, where a terminal uniquely-mapped [*:n] marks an R-group attachment
point, and a fragment library entry, which carries exactly one terminal [*].

Anywhere else it is an error. A wildcard reaching descriptor, fingerprint or
conformer code is treated as a zero-valence pseudo-atom: it contributes to the
atom count, perturbs the fingerprint, and takes part in the conformer ensemble
as an atom with no chemistry. Public datasets do contain such records, so an
unfilled wildcard in analysis input is rejected rather than measured. The rule
is enforced by one predicate, has_dummy_atoms(), called from one place per
entry point.
"""

import hashlib
from dataclasses import dataclass, field
from typing import List, Optional

from rdkit import Chem
from rdkit import RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

# MolStandardize logs a line per call per stage at info level — "Running
# FragmentRemover" and friends. Across a 132,000-fragment startup that is six
# figures of output which buries every real diagnostic. server.py already
# disables rdApp.*; this covers the scripts and tests that import this module
# without going through the server.
RDLogger.DisableLog("rdApp.info")

from cartograph.config import (
    ALLOWED_ELEMENTS,
    COUNTERION_ELEMENTS,
    STANDARDISATION_POLICY_VERSION,
    STD_CANONICAL_TAUTOMER,
    STD_DISCONNECT_METALS,
    STD_LARGEST_FRAGMENT,
    STD_NEUTRALISE,
    STD_NORMALISE,
    STD_REJECT_DISCARDED_METALS,
    STD_RETAIN_STEREO,
    STD_SANITIZE,
    STD_STRIP_ISOTOPES,
    STD_STRIP_SALTS,
    log,
)
from cartograph.errors import logger, short_smiles

# ── Contexts ─────────────────────────────────────────────────────────
# What the molecule is for. This decides the dummy-atom policy and nothing
# else; every other step is identical, which is the point of the module.
ANALYSIS = "analysis"     # PMI, fingerprints, Tanimoto, descriptors, images
FRAGMENT = "fragment"     # a library entry or scaffold shown as a structure
SCAFFOLD = "scaffold"     # an enumeration input; mapped wildcards are expected

CONTEXTS = (ANALYSIS, FRAGMENT, SCAFFOLD)


# ── Warning codes ────────────────────────────────────────────────────
# Structured rather than free text so a caller can act on them and the dataset
# audit can count them. The message is for a human; the code is for a machine.
SALT_STRIPPED       = "salt_stripped"
FRAGMENT_SELECTED   = "largest_fragment_selected"
METAL_DISCONNECTED  = "metal_disconnected"
ISOTOPES_STRIPPED   = "isotopes_stripped"
CHARGE_NEUTRALISED  = "charge_neutralised"
TAUTOMER_CHANGED    = "tautomer_canonicalised"
NORMALISED          = "normalised"
DUMMY_CAPPED        = "dummy_capped_with_hydrogen"
STEREO_LOST_TO_CAP  = "stereocentre_lost_to_capping"
METAL_DISCARDED     = "metal_bearing_component_discarded"

# ── Rejection codes ──────────────────────────────────────────────────
UNPARSEABLE         = "unparseable"
INVALID_VALENCE     = "invalid_valence"
DISALLOWED_ELEMENT  = "disallowed_element"
DUMMY_ATOM          = "dummy_atom"
EMPTY_AFTER_STRIP   = "empty_after_stripping"


@dataclass
class Warning_:
    """One thing the pipeline changed, or one thing worth knowing about."""
    code: str
    message: str
    detail: Optional[str] = None

    def as_dict(self):
        d = {"code": self.code, "message": self.message}
        if self.detail is not None:
            d["detail"] = self.detail
        return d


@dataclass
class StandardisationResult:
    original: str
    smiles: Optional[str] = None
    mol: Optional[object] = None
    ok: bool = False
    error: Optional[str] = None
    error_code: Optional[str] = None
    warnings: List[Warning_] = field(default_factory=list)
    policy_version: int = STANDARDISATION_POLICY_VERSION

    @property
    def changed(self):
        """True when the standardised SMILES differs from the input."""
        return self.ok and self.smiles is not None and self.smiles != self.original

    def warn(self, code, message, detail=None):
        self.warnings.append(Warning_(code, message, detail))

    def fail(self, code, message):
        self.ok = False
        self.error_code = code
        self.error = message
        self.mol = None
        return self

    def as_dict(self):
        """JSON-safe, for a NDJSON frame or an audit report."""
        return {
            "original":       self.original,
            "smiles":         self.smiles,
            "ok":             self.ok,
            "error":          self.error,
            "error_code":     self.error_code,
            "warnings":       [w.as_dict() for w in self.warnings],
            "policy_version": self.policy_version,
        }


def _chemistry_problem_message(mol):
    """Why sanitisation refused a structure, in the reader's terms.

    RDKit's own exception text is the wrong thing to show: it is written for
    whoever is debugging the library. DetectChemistryProblems asks the same
    question and answers it as a list of described problems, each naming the
    atom it is about, which is what the person looking at the drawing needs.
    It can itself fail on a structure this broken, hence the fallback.
    """
    detail = ""
    try:
        problems = Chem.DetectChemistryProblems(mol)
        if problems:
            detail = str(problems[0].Message()).strip()
    except Exception:                                   # pragma: no cover
        logger.exception("DetectChemistryProblems failed")

    if detail:
        return (f"This structure has a chemistry problem that has to be fixed "
                f"before it can be analysed: {detail}. Correct that atom in "
                f"the structure editor and resubmit.")
    return ("This structure has a chemistry problem that has to be fixed "
            "before it can be analysed, most often an atom with more bonds "
            "than its element allows. Check the valences in the structure "
            "editor and resubmit.")


# ── The dummy-atom predicate — one definition, used everywhere ───────
def has_dummy_atoms(mol):
    """True if any atom has atomic number 0.

    The single definition of what a wildcard is. Every route asks this
    question through this function so that the answer cannot drift between
    them, which is what "reject dummy atoms" quietly failed to mean when each
    entry point decided for itself.
    """
    if mol is None:
        return False
    return any(atom.GetAtomicNum() == 0 for atom in mol.GetAtoms())


def dummy_atom_positions(mol):
    """1-based atom indices of every wildcard, for a message that names them."""
    if mol is None:
        return []
    return [a.GetIdx() + 1 for a in mol.GetAtoms() if a.GetAtomicNum() == 0]


def assert_no_dummy_atoms(mol, what="structure"):
    """Return an error message naming the offending positions, or None.

    Deliberately returns rather than raises: every caller is inside a loop over
    user data and wants to record the rejection and carry on, not unwind.
    """
    positions = dummy_atom_positions(mol)
    if not positions:
        return None
    where = ", ".join(str(p) for p in positions)
    plural = "s" if len(positions) > 1 else ""
    return (f"This {what} contains {len(positions)} wildcard atom{plural} "
            f"(atom position{plural} {where}). A wildcard marks an unfilled "
            f"attachment point, so the structure is incomplete and cannot be "
            f"analysed. Complete the structure or cap the attachment point.")


# ── Hydrogen capping ─────────────────────────────────────────────────
def cap_attachment_points(mol):
    """Replace every wildcard atom with hydrogen and return (mol, lost_stereo).

    The wildcard becomes a real hydrogen, which RemoveHs then makes implicit,
    so it does not survive into the canonical SMILES. `*CCO` becomes `CCO`.

    `lost_stereo` lists the atom indices of stereocentres that were specified
    before capping and are no longer stereocentres after it. That happens when
    a centre's four substituents were only distinguishable because one of them
    was the attachment point: cap it with hydrogen and two branches become
    identical, so the centre is not a stereocentre at all any more. Dropping
    the tag silently would turn a real chemical statement into a rounding
    error, so the caller is told.

    This is NOT the carbon capping used by the functional-group filters. See
    the module docstring: hydrogen describes the fragment as it stands, carbon
    predicts the coupled product, and the two answer different questions.
    """
    if mol is None:
        return None, []

    # Stereocentres are tracked by a tag rather than by atom index. Removing
    # the dummy and then the implicit hydrogen renumbers the atoms, so a
    # before/after comparison of raw indices would report centres as lost
    # purely because they moved — claiming, for example, that capping
    # *CC[C@H](N)C(=O)O destroys a centre it plainly preserves.
    tagged = Chem.Mol(mol)
    for atom in tagged.GetAtoms():
        atom.SetIntProp(_ORIG_IDX, atom.GetIdx())
    before = set(_specified_stereocentres(tagged, by_tag=True))

    rw = Chem.RWMol(tagged)
    for atom in rw.GetAtoms():
        if atom.GetAtomicNum() == 0:
            atom.SetAtomicNum(1)
            atom.SetAtomMapNum(0)
            atom.SetIsotope(0)
            atom.SetNoImplicit(False)
            atom.SetFormalCharge(0)

    capped = rw.GetMol()
    try:
        Chem.SanitizeMol(capped)
        capped = Chem.RemoveHs(capped)
        Chem.AssignStereochemistry(capped, cleanIt=True, force=True)
    except Exception:
        return None, []

    after = set(_specified_stereocentres(capped, by_tag=True))
    lost = sorted(before - after)
    return capped, lost


# Survives RWMol edits, sanitisation and RemoveHs, which atom indices do not.
_ORIG_IDX = "_stdOrigIdx"


def _specified_stereocentres(mol, by_tag=False):
    """Identifiers of the atoms carrying an assigned tetrahedral tag.

    `by_tag` returns the original-index property set by cap_attachment_points,
    which is stable across the renumbering that capping causes. Without it the
    plain atom index is returned, which is only meaningful within one molecule.
    """
    try:
        centres = Chem.FindMolChiralCenters(
            mol, includeUnassigned=False, useLegacyImplementation=False)
    except Exception:
        return []
    if not by_tag:
        return [idx for idx, _ in centres]
    out = []
    for idx, _ in centres:
        atom = mol.GetAtomWithIdx(idx)
        out.append(atom.GetIntProp(_ORIG_IDX)
                   if atom.HasProp(_ORIG_IDX) else idx)
    return out


# ── Element policy ───────────────────────────────────────────────────
def disallowed_elements(mol):
    """Sorted symbols present in `mol` that are outside ALLOWED_ELEMENTS.

    Called at step 6, after salts and metals have gone, so the sodium in
    sodium benzoate never reaches it. What does reach it is a metal that is
    covalently part of the structure, which is exactly the case where a
    conformer ensemble would be meaningless.
    """
    if mol is None:
        return []
    seen = set()
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 0:
            continue                      # wildcards are the dummy policy's job
        symbol = atom.GetSymbol()
        if symbol not in ALLOWED_ELEMENTS:
            seen.add(symbol)
    return sorted(seen)


def elements_are_supported(smiles):
    """True when a SMILES parses and holds only ALLOWED_ELEMENTS.

    The gate for the MMFF-to-UFF fallback. UFF has parameters for most of the
    periodic table and will return a plausible geometry for a coordination
    compound; the NPR values computed from it would sit on the shape triangle
    looking like data. The element check must therefore run BEFORE the
    fallback is offered, not after it fails.
    """
    mol = Chem.MolFromSmiles(smiles) if isinstance(smiles, str) else smiles
    if mol is None:
        return False
    return not disallowed_elements(mol)


# ── The pipeline ─────────────────────────────────────────────────────
def standardise(smiles, context=ANALYSIS):
    """Prepare one molecule. Returns a StandardisationResult; never raises.

    `context` selects the dummy-atom policy and nothing else:
      ANALYSIS  a wildcard is a rejection
      FRAGMENT  a wildcard is capped with hydrogen and a warning recorded
      SCAFFOLD  wildcards are expected and left alone (the enumeration
                validator checks them properly; this pipeline must not
                second-guess it)
    """
    if context not in CONTEXTS:
        raise ValueError(f"unknown context {context!r}; expected one of {CONTEXTS}")

    original = smiles if isinstance(smiles, str) else str(smiles)
    result = StandardisationResult(original=original)

    if not original or not original.strip():
        return result.fail(UNPARSEABLE, "Empty SMILES.")

    # 1. parse, 2. sanitise. Parsing with sanitize=False and sanitising
    #    separately is what lets an invalid valence be reported as such rather
    #    than as an indistinguishable "could not parse".
    mol = Chem.MolFromSmiles(original, sanitize=False)
    if mol is None:
        return result.fail(UNPARSEABLE, "Could not parse this SMILES.")

    if STD_SANITIZE:
        try:
            Chem.SanitizeMol(mol)
        except Exception:
            logger.exception("Sanitisation failed for %s",
                             short_smiles(original))
            return result.fail(INVALID_VALENCE, _chemistry_problem_message(mol))

    # SCAFFOLD stops here. A scaffold's wildcards are load-bearing and its
    # validation belongs to cartograph.enumeration, which checks terminality,
    # mapping and bond order properly. Running salt stripping or largest
    # fragment selection over a scaffold could silently delete a whole branch.
    if context == SCAFFOLD:
        result.mol = mol
        result.smiles = Chem.MolToSmiles(mol)
        result.ok = True
        return result

    # 3. normalise
    if STD_NORMALISE:
        mol = _step(result, mol, rdMolStandardize.Normalize, NORMALISED,
                    "Functional groups rewritten to their canonical form.")

    # 4. metal disconnection
    if STD_DISCONNECT_METALS:
        mol = _step(result, mol, _disconnect_metals, METAL_DISCONNECTED,
                    "An ionic metal-ligand bond was broken.")

    # 5. salts and largest fragment.
    #
    # The element check at step 6 only sees what survives this, which is the
    # whole point — sodium benzoate must not be rejected for its sodium. But
    # that means "sodium acetate became acetic acid" and "an iron carbonyl
    # complex became carbon monoxide" both look like a successful strip. They
    # are not remotely the same event, so what gets discarded is inspected
    # here and a metal-bearing loss is reported distinctly.
    discarded_elements = _elements_outside_largest_fragment(mol)

    if STD_STRIP_SALTS:
        mol = _step(result, mol, _strip_salts, SALT_STRIPPED,
                    "A salt or counterion was removed.")
    if STD_LARGEST_FRAGMENT and mol is not None and _component_count(mol) > 1:
        mol = _step(result, mol, _largest_fragment, FRAGMENT_SELECTED,
                    "The input held several disconnected components; "
                    "the largest was kept and the rest discarded.")

    if mol is None or mol.GetNumAtoms() == 0:
        return result.fail(EMPTY_AFTER_STRIP,
                           "Nothing remained after removing salts and counterions.")

    # An ordinary counterion is bookkeeping and passes without comment. Any
    # other out-of-list element means the surviving fragment is not the input:
    # C[Pt](C)(N)N disconnects to a methyl anion, which neutralises to methane.
    # Analysing that and calling it the input would be worse than refusing it.
    structural = [e for e in discarded_elements if e not in COUNTERION_ELEMENTS]
    if structural and STD_REJECT_DISCARDED_METALS:
        return result.fail(
            DISALLOWED_ELEMENT,
            f"This structure is bound to {', '.join(structural)}, which this "
            f"application cannot model. Removing it would leave a fragment "
            f"that is not the molecule you supplied, so the record is excluded "
            f"rather than analysed in part.")
    if structural:
        result.warn(
            METAL_DISCARDED,
            f"A discarded component contained {', '.join(structural)}. The "
            f"remaining fragment was analysed on its own, so the result "
            f"describes that fragment and not the original complex.",
            detail=", ".join(structural))

    # 6. element check — after the counterions have gone, before anything
    #    downstream trusts the structure.
    bad = disallowed_elements(mol)
    if bad:
        return result.fail(
            DISALLOWED_ELEMENT,
            f"This structure contains {', '.join(bad)}, which this application "
            f"cannot model. Supported elements are "
            f"{', '.join(sorted(ALLOWED_ELEMENTS))}.")

    # 7. isotopes
    if STD_STRIP_ISOTOPES and any(a.GetIsotope() for a in mol.GetAtoms()):
        mol = _step(result, mol, _strip_isotopes, ISOTOPES_STRIPPED,
                    "Isotope labels were removed, so a labelled molecule and "
                    "its unlabelled form give the same answer.")

    # 8. charges
    if STD_NEUTRALISE and any(a.GetFormalCharge() for a in mol.GetAtoms()):
        mol = _step(result, mol, _neutralise, CHARGE_NEUTRALISED,
                    "Formal charges were balanced where chemically sensible.")

    # 9. tautomer — off by default; see the note in config.py
    if STD_CANONICAL_TAUTOMER:
        before = Chem.MolToSmiles(mol) if mol else None
        mol = _step(result, mol, _canonical_tautomer, TAUTOMER_CHANGED,
                    "The tautomer was rewritten to RDKit's canonical form.")
        if mol is not None and Chem.MolToSmiles(mol) == before:
            result.warnings = [w for w in result.warnings
                               if w.code != TAUTOMER_CHANGED]

    if mol is None:
        return result.fail(UNPARSEABLE, "Standardisation produced no molecule.")

    # 10. dummy-atom policy
    if has_dummy_atoms(mol):
        if context == ANALYSIS:
            return result.fail(DUMMY_ATOM,
                               assert_no_dummy_atoms(mol, "structure"))
        positions = dummy_atom_positions(mol)
        capped, lost = cap_attachment_points(mol)
        if capped is None:
            return result.fail(
                DUMMY_ATOM,
                "This fragment's attachment point could not be capped with "
                "hydrogen; the structure may be incomplete.")
        result.warn(
            DUMMY_CAPPED,
            f"{len(positions)} attachment point(s) were capped with hydrogen "
            f"so the fragment could be treated as a complete molecule.",
            detail=f"positions {', '.join(str(p) for p in positions)}")
        if lost and STD_RETAIN_STEREO:
            result.warn(
                STEREO_LOST_TO_CAP,
                f"{len(lost)} stereocentre(s) stopped being stereocentres once "
                f"the attachment point was capped, because the centre was only "
                f"distinguishable through the attachment. The stereochemistry "
                f"of the coupled product is not described by this molecule.",
                detail=f"atom index/indices {', '.join(str(i) for i in lost)}")
        mol = capped

    # 11. re-canonicalise
    try:
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        result.smiles = Chem.MolToSmiles(mol)
    except Exception:
        logger.exception("Canonicalisation failed for %s",
                         short_smiles(original))
        return result.fail(
            UNPARSEABLE,
            "This structure was read but could not be written back out as a "
            "canonical SMILES, so it cannot be analysed. Redraw it in the "
            "structure editor, or remove it and resubmit.")

    result.mol = mol
    result.ok = True
    return result


def standardise_smiles(smiles, context=ANALYSIS):
    """The standardised SMILES, or None if the molecule was rejected.

    A convenience for call sites that only want the string and handle the
    rejection by skipping the record.
    """
    result = standardise(smiles, context)
    return result.smiles if result.ok else None


def prepared_mol(smiles, context=ANALYSIS):
    """(mol, result) for a call site that wants the molecule, not the SMILES.

    Saves the caller a re-parse of the standardised SMILES, which is both
    wasted work and a chance for the two to disagree.
    """
    result = standardise(smiles, context)
    return (result.mol if result.ok else None), result


# ── Step helpers ─────────────────────────────────────────────────────
def _step(result, mol, fn, code, message):
    """Apply one pipeline step, recording a warning only if it changed anything.

    A step that fails is logged and skipped rather than fatal: a molecule that
    cannot be neutralised is still a molecule, and refusing it because one
    cosmetic step misfired would lose data for no scientific reason.
    """
    if mol is None:
        return None
    try:
        before = Chem.MolToSmiles(mol)
    except Exception:
        before = None
    try:
        out = fn(mol)
    except Exception as exc:
        log(f"standardise: {code} failed ({exc}); step skipped")
        return mol
    if out is None:
        return mol
    try:
        after = Chem.MolToSmiles(out)
    except Exception:
        after = None
    if before is not None and after is not None and before != after:
        result.warn(code, message, detail=f"{before} -> {after}")
    return out


def _elements_outside_largest_fragment(mol):
    """Disallowed elements that live only in the components about to be cut.

    Answers "was anything chemically important thrown away", which the
    post-strip element check cannot: by the time it runs, the evidence is gone.
    """
    try:
        frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)
    except Exception:
        return []
    if len(frags) < 2:
        return []
    keep = max(frags, key=lambda f: f.GetNumHeavyAtoms())
    kept = {a.GetSymbol() for a in keep.GetAtoms()}
    lost = set()
    for frag in frags:
        if frag is keep:
            continue
        lost |= {a.GetSymbol() for a in frag.GetAtoms()
                 if a.GetAtomicNum() != 0 and a.GetSymbol() not in ALLOWED_ELEMENTS}
    return sorted(lost - kept)


def _component_count(mol):
    try:
        return len(Chem.GetMolFrags(mol))
    except Exception:
        return 1


def _disconnect_metals(mol):
    return rdMolStandardize.MetalDisconnector().Disconnect(mol)


def _strip_salts(mol):
    return rdMolStandardize.FragmentRemover().remove(mol)


def _largest_fragment(mol):
    return rdMolStandardize.LargestFragmentChooser().choose(mol)


def _strip_isotopes(mol):
    out = Chem.Mol(mol)
    for atom in out.GetAtoms():
        atom.SetIsotope(0)
    Chem.SanitizeMol(out)
    return out


def _neutralise(mol):
    return rdMolStandardize.Uncharger().uncharge(mol)


def _canonical_tautomer(mol):
    return rdMolStandardize.TautomerEnumerator().Canonicalize(mol)


# ── Provenance ───────────────────────────────────────────────────────
def policy_fingerprint():
    """A short digest of every policy constant that can change an output.

    Belongs in the provenance of a result and in any cache key that depends on
    standardised structures. It is derived from the constants rather than
    maintained by hand, so a policy change cannot be forgotten.
    """
    material = ";".join([
        f"version={STANDARDISATION_POLICY_VERSION}",
        f"sanitize={STD_SANITIZE}",
        f"normalise={STD_NORMALISE}",
        f"metals={STD_DISCONNECT_METALS}",
        f"salts={STD_STRIP_SALTS}",
        f"largest={STD_LARGEST_FRAGMENT}",
        f"isotopes={STD_STRIP_ISOTOPES}",
        f"neutralise={STD_NEUTRALISE}",
        f"tautomer={STD_CANONICAL_TAUTOMER}",
        f"stereo={STD_RETAIN_STEREO}",
        f"elements={','.join(sorted(ALLOWED_ELEMENTS))}",
    ])
    return hashlib.sha256(material.encode("utf-8")).hexdigest()[:16]
