#!/usr/bin/env python3
"""
fragment_building_blocks.py
=============================

Single-entry-point re-fragmentation of curated building-block CSVs into the
fragment libraries described in ``Building_Block_Class.docx``.

Every rule in the specification table is implemented once, driven by a single
``RULES`` list, and every worked example from that table is encoded as a
regression test (``--self-test``).

Design notes
------------
*   Each input file is read and parsed **once**; all rules for that file reuse
    the same RDKit molecule objects.
*   All edits go through one ``apply_edit`` pipeline, which:
        1. applies bond-order changes,
        2. attaches the ``[*]`` dummy,
        3. deletes the leaving atoms,
        4. **keeps only the connected component holding the dummy**
           (this is what makes pinacol boronates, azides, carboxylates etc.
           come out clean, never as ``A.B`` dotted SMILES),
        5. sanitises, re-derives stereochemistry, validates,
        6. canonicalises rooted at the dummy so the SMILES starts with ``[*]``.
*   Salts / counterions are stripped before fragmentation (largest component).
*   Output is ``name,smiles`` — the Cartograph fragment-library convention.

Usage
-----
    python fragment_building_blocks.py --self-test        # verify the rules
    python fragment_building_blocks.py --limit 500        # quick smoke run
    python fragment_building_blocks.py                    # full run
    python fragment_building_blocks.py --only aldehyde_deox ketone_deox
    python fragment_building_blocks.py --list             # show all rules
"""

from __future__ import annotations

import argparse
import os
import random
import sys
from dataclasses import dataclass, field
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Tuple

import pandas as pd
from rdkit import Chem
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")

# ═════════════════════════════════════════════════════════════════════════════
# CONFIGURATION
# ═════════════════════════════════════════════════════════════════════════════

INPUT_FOLDER = "Building_Blocks"
OUTPUT_FOLDER = "fragment_libraries_v2"

# Alternative spellings accepted for each input file. Resolution order is:
# exact name -> case-insensitive match -> aliases below. Covers the typo in
# the specification table and British/US spelling variants.
INPUT_ALIASES = {
    "Boronic_Acids_Esters.csv": ("Bornic_Acids_Esters.csv", "Boronic_Acids.csv",
                                 "Boronic_Acids_and_Esters.csv"),
    "Aliphatic_Alcohols.csv": ("Alcohols.csv", "Aliphatic_Alcohol.csv"),
    "Terminal_Alkynes.csv": ("Alkynes.csv",),
    "Sulfonyl_Chlorides.csv": ("Sulphonyl_Chlorides.csv", "Sulfonyl_Chloride.csv"),
    "Carboxylic_Acids.csv": ("Carboxylic_Acid.csv",),
    "Heteroaryl_Halides.csv": ("Heteroaryl_Halide.csv",),
}

# Column auto-detection (first match wins).
SMILES_COLUMNS = ("SMILES", "smiles", "Smiles", "SMILES_CANONICAL")
ID_COLUMNS = ("MOLPORTID", "MolPortID", "name", "ID", "id")

# Halogens treated as leaving groups in the cross-coupling rules.
# Fluorine is excluded by default: aryl and alkyl fluorides are unreactive
# under Suzuki-type coupling and alkyl-halide substitution respectively.
# Set to "F,Cl,Br,I" if you want them back.
HALIDE_ELEMENTS = "Cl,Br,I"

# alpha-Amino acids live in Carboxylic_Acids.csv per the spec table. If a
# dedicated file exists it is used instead; otherwise they are detected by
# SMARTS. When True, molecules matching the alpha-amino-acid pattern are
# excluded from carboxylic_acid_* so the two libraries do not overlap.
AMINO_ACID_FILES = ("Alpha_Amino_Acids.csv", "alpha_amino_acids.csv")
EXCLUDE_AMINO_ACIDS_FROM_ACID_LIBS = True

# HAT alpha-functionalisation: which alpha-carbon to label when the amine has
# more than one. Retains the behaviour of photo_fragmentation.py.
PRIMARY_AMINE_HAT_ALPHA = "least_substituted"
SECONDARY_AMINE_HAT_ALPHA = "most_substituted"

# The unselective alkene_add rule: include C=C inside rings?
ALKENE_ADD_INCLUDE_RING_ALKENES = False

# Stereochemistry at the attachment point is not defined by the parent (the
# bond formed there is the one that was broken, via a planar intermediate), so
# it is cleared. Stereocentres elsewhere in the fragment are preserved.
CLEAR_STEREO_AT_ATTACHMENT = True

# Fragment acceptance filters. Heavy-atom counts exclude the [*] dummy.
MIN_HEAVY_ATOMS = 1
MAX_HEAVY_ATOMS: Optional[int] = None

# Size control per library, applied in this order after deduplication:
#   1. MAX_FRAGMENTS_PER_LIBRARY - hard cap (seeded random sample)
#   2. ROUND_DOWN_TO             - round the row count down to a multiple
#   3. PER_LIBRARY_LIMITS        - per-library override of the cap
# All None/empty by default: every unique fragment is written.
# Sampling is seeded and applied after sorting, so runs are reproducible.
MAX_FRAGMENTS_PER_LIBRARY: Optional[int] = None
ROUND_DOWN_TO: Optional[int] = 50            # round library sizes down to a multiple of 50
PER_LIBRARY_LIMITS: Dict[str, int] = {       # e.g. {"terminal_alkyne_sidechain": 4000}
}
RANDOM_SEED = 42

STRIP_SALTS = True
PROGRESS_EVERY = 20000


# ═════════════════════════════════════════════════════════════════════════════
# SMARTS DEFINITIONS
# ═════════════════════════════════════════════════════════════════════════════

def _smarts(pattern: str) -> Chem.Mol:
    mol = Chem.MolFromSmarts(pattern)
    if mol is None:                                   # pragma: no cover
        raise ValueError(f"Bad SMARTS: {pattern}")
    return mol


_X = HALIDE_ELEMENTS  # e.g. "Cl,Br,I"

SMA = {
    # ── carbonyls ────────────────────────────────────────────────────────
    # Aldehyde: C(=O)H with a carbon substituent (excludes formaldehyde,
    # formates, formamides).
    "aldehyde": _smarts("[CX3H1](=[OX1])[#6]"),
    # Ketone: both flanking atoms are carbon, so esters/amides/acids/anhydrides
    # cannot match.
    "ketone": _smarts("[#6][CX3](=[OX1])[#6]"),
    "carboxylic_acid": _smarts("[CX3](=[OX1])[OX2H1]"),
    "amino_acid": _smarts("[#7;!$([N]=*)]-[CX4]-[CX3](=[OX1])[OX2H1]"),
    "nitrile": _smarts("[#6]-[CX2]#[NX1]"),

    # ── heteroatom nucleophiles ──────────────────────────────────────────
    "aliphatic_alcohol": _smarts("[OX2H]-[CX4]"),
    "phenol": _smarts("[OX2H]-[c]"),
    "thiol": _smarts("[SX2H]-[#6]"),
    # Aliphatic primary amine: not an amide/sulfonamide, not on N or O,
    # not an aniline (those have their own file).
    "primary_amine": _smarts(
        "[NX3;H2;!$(NC=[O,N,S]);!$(N[S,P]=[O,N,S]);!$(N[N,O]);!$(Nc)]-[CX4]"),
    "secondary_amine": _smarts(
        "[NX3;H1;!$(NC=[O,N,S]);!$(N[S,P]=[O,N,S]);!$(N[N,O]);!$(Nc)]"),
    # Aniline for the "through nitrogen" rule: primary or secondary.
    "aniline_any": _smarts(
        "[NX3;H1,H2;$(N[c]);!$(NC=[O,N,S]);!$(N[S,P]=[O,N,S])]"),
    # Aniline for deamination: must be primary (diazonium chemistry).
    "aniline_primary": _smarts(
        "[NX3;H2;$(N[c]);!$(NC=[O,N,S]);!$(N[S,P]=[O,N,S])]-[c]"),

    # ── unsaturation ─────────────────────────────────────────────────────
    "terminal_alkene": _smarts("[CH2X3]=[CX3]"),
    "any_alkene": _smarts("[CX3]=[CX3]"),
    "terminal_alkyne": _smarts("[CH1X2]#[CX2]-[#6]"),

    # ── leaving groups ───────────────────────────────────────────────────
    "aromatic_halide": _smarts(f"[c]-[{_X}]"),
    "alkyl_halide": _smarts(f"[CX4]-[{_X}]"),
    "boron": _smarts("[#6]-[B]"),
    "azide": _smarts("[#6]-[NX2]=[NX2+]=[NX1-]"),
    "azide_alt": _smarts("[#6]-[NX2]=[NX2]#[NX1]"),
    "sulfonyl_chloride": _smarts("[SX4](=[OX1])(=[OX1])-[Cl]"),

    # ── activating groups for alkene classification ──────────────────────
    "ewg": _smarts(
        "[$([CX3]=[OX1]),$([CX2]#[NX1]),$([SX4](=[OX1])=[OX1]),"
        "$([NX3](=[OX1])=[OX1]),$([N+](=[OX1])[O-])]"),
}


# ═════════════════════════════════════════════════════════════════════════════
# CORE EDIT PIPELINE
# ═════════════════════════════════════════════════════════════════════════════

@dataclass
class Edit:
    """One fragmentation event on a parent molecule."""
    attach_idx: int                                   # atom that receives [*]
    remove: Tuple[int, ...] = ()                      # atoms to delete
    bond_changes: Tuple[Tuple[int, int, Chem.BondType], ...] = ()


def _find_dummy(mol: Chem.Mol) -> Optional[int]:
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 0:
            return atom.GetIdx()
    return None


def canonical_wildcard_first(mol: Chem.Mol) -> Optional[str]:
    """Canonical SMILES rooted at the dummy, rendered as a leading ``[*]``."""
    idx = _find_dummy(mol)
    if idx is None:
        return None
    smi = Chem.MolToSmiles(mol, rootedAtAtom=idx, canonical=True)
    if smi.startswith("*"):
        smi = "[*]" + smi[1:]
    return smi if smi.startswith("[*]") else None


def _clear_attachment_stereo(frag: Chem.Mol) -> None:
    """Drop stereo descriptors at the attachment point.

    The bond being formed is the one that was broken (or the C-H that was
    abstracted), so the parent does not define the configuration there --
    these couplings go through planar radical or ionic intermediates.
    Stereocentres elsewhere in the fragment are untouched.
    """
    idx = _find_dummy(frag)
    if idx is None:
        return
    for neighbour in frag.GetAtomWithIdx(idx).GetNeighbors():
        neighbour.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        for bond in neighbour.GetBonds():
            if bond.GetStereo() != Chem.BondStereo.STEREONONE:
                bond.SetStereo(Chem.BondStereo.STEREONONE)


def apply_edit(mol: Chem.Mol, edit: Edit) -> Optional[Tuple[str, str]]:
    """Apply one Edit. Returns (dedup_key, wildcard_first_smiles) or None."""
    try:
        rw = Chem.RWMol(mol)

        frees_valence = False

        # 1. bond-order changes (C=O -> C-O, C#N -> C=N, C=C -> C-C)
        for i, j, order in edit.bond_changes:
            bond = rw.GetBondBetweenAtoms(i, j)
            if bond is None:
                return None
            if edit.attach_idx in (i, j) and order < bond.GetBondType():
                frees_valence = True
            rw.RemoveBond(i, j)
            rw.AddBond(i, j, order)

        # 2. does the attachment consume a hydrogen, or a freed valence?
        attach_atom = rw.GetAtomWithIdx(edit.attach_idx)
        removed_neighbours = {
            n.GetIdx() for n in attach_atom.GetNeighbors()
        } & set(edit.remove)
        if removed_neighbours:
            frees_valence = True

        if not frees_valence:
            if attach_atom.GetTotalNumHs() < 1:
                return None                      # no free valence for [*]
            if attach_atom.GetNumExplicitHs() > 0:
                attach_atom.SetNumExplicitHs(attach_atom.GetNumExplicitHs() - 1)

        # 3. attach the dummy (appended last, so existing indices are stable)
        dummy_idx = rw.AddAtom(Chem.Atom(0))
        rw.AddBond(edit.attach_idx, dummy_idx, Chem.BondType.SINGLE)

        # 4. delete leaving atoms, highest index first
        for idx in sorted(set(edit.remove), reverse=True):
            rw.RemoveAtom(idx)

        frag = rw.GetMol()

        # 5. keep only the component carrying the dummy; discard leaving
        #    groups (pinacol backbones, N2, CO2, counterions, ...)
        pieces = Chem.GetMolFrags(frag, asMols=True, sanitizeFrags=False)
        frag = next((p for p in pieces if _find_dummy(p) is not None), None)
        if frag is None:
            return None

        # 6. sanitise and clean up stereo flags orphaned by the edit
        Chem.SanitizeMol(frag)
        if CLEAR_STEREO_AT_ATTACHMENT:
            _clear_attachment_stereo(frag)
        Chem.AssignStereochemistry(frag, cleanIt=True, force=True)

        # 7. validate
        dummies = sum(1 for a in frag.GetAtoms() if a.GetAtomicNum() == 0)
        if dummies != 1:
            return None
        heavy = sum(1 for a in frag.GetAtoms() if a.GetAtomicNum() > 1)
        if heavy < MIN_HEAVY_ATOMS:
            return None
        if MAX_HEAVY_ATOMS is not None and heavy > MAX_HEAVY_ATOMS:
            return None

        key = Chem.MolToSmiles(frag)
        out = canonical_wildcard_first(frag)
        if out is None or Chem.MolFromSmiles(out) is None:
            return None
        return key, out

    except Exception:
        return None


# ═════════════════════════════════════════════════════════════════════════════
# TRANSFORMS  (each returns a list of Edit objects for one parent molecule)
# ═════════════════════════════════════════════════════════════════════════════

SINGLE = Chem.BondType.SINGLE
DOUBLE = Chem.BondType.DOUBLE


def _matches(mol: Chem.Mol, key: str) -> Sequence[Sequence[int]]:
    return mol.GetSubstructMatches(SMA[key])


def _branch_atoms(mol: Chem.Mol, start: int, blocked: Iterable[int]) -> List[int]:
    """All atoms reachable from ``start`` without passing through ``blocked``."""
    blocked = set(blocked)
    seen, stack, out = set(blocked), [start], []
    while stack:
        idx = stack.pop()
        if idx in seen:
            continue
        seen.add(idx)
        out.append(idx)
        for nbr in mol.GetAtomWithIdx(idx).GetNeighbors():
            if nbr.GetIdx() not in seen:
                stack.append(nbr.GetIdx())
    return out


def _heavy_degree(atom: Chem.Atom) -> int:
    return sum(1 for n in atom.GetNeighbors() if n.GetAtomicNum() > 1)


# ── aldehydes / ketones ──────────────────────────────────────────────────

def t_aldehyde_deox(mol):
    """O=CCC -> [*]CCC   (remove O, [*] on the carbonyl carbon)"""
    return [Edit(attach_idx=c, remove=(o,)) for c, o, _ in _matches(mol, "aldehyde")]


def t_aldehyde_reduc(mol):
    """O=CCC -> [*]C(O)CC   (C=O reduced to C-O, [*] on that carbon)"""
    return [Edit(attach_idx=c, bond_changes=((c, o, SINGLE),))
            for c, o, _ in _matches(mol, "aldehyde")]


def t_ketone_deox(mol):
    """O=C(C)C -> [*]C(C)C"""
    return [Edit(attach_idx=c, remove=(o,)) for _, c, o, _ in _matches(mol, "ketone")]


def t_ketone_reduc(mol):
    """O=C(C)C -> [*]C(O)(C)C"""
    return [Edit(attach_idx=c, bond_changes=((c, o, SINGLE),))
            for _, c, o, _ in _matches(mol, "ketone")]


# ── alcohols / phenols ───────────────────────────────────────────────────

def t_alcohol_add(mol):
    """OCCC -> [*]OCCC"""
    return [Edit(attach_idx=o) for o, _ in _matches(mol, "aliphatic_alcohol")]


def t_alcohol_deox(mol):
    """OCCC -> [*]CCC"""
    return [Edit(attach_idx=c, remove=(o,)) for o, c in _matches(mol, "aliphatic_alcohol")]


def t_phenol_add(mol):
    """Oc1ccccc1 -> [*]Oc1ccccc1"""
    return [Edit(attach_idx=o) for o, _ in _matches(mol, "phenol")]


def t_phenol_deox(mol):
    """Oc1ccccc1 -> [*]c1ccccc1"""
    return [Edit(attach_idx=c, remove=(o,)) for o, c in _matches(mol, "phenol")]


# ── thiols ───────────────────────────────────────────────────────────────

def t_thiol_add(mol):
    """SCCC -> [*]SCCC"""
    return [Edit(attach_idx=s) for s, _ in _matches(mol, "thiol")]


def t_thiol_dethio(mol):
    """SCCC -> [*]CCC"""
    return [Edit(attach_idx=c, remove=(s,)) for s, c in _matches(mol, "thiol")]


# ── amines ───────────────────────────────────────────────────────────────

def t_primary_amine_add(mol):
    """NCCC -> [*]NCCC"""
    return [Edit(attach_idx=n) for n, _ in _matches(mol, "primary_amine")]


def t_primary_amine_deamin(mol):
    """NCCC -> [*]CCC"""
    return [Edit(attach_idx=c, remove=(n,)) for n, c in _matches(mol, "primary_amine")]


def t_primary_amine_hat(mol):
    """NCCC -> [*]C(N)CC   ([*] on the alpha-amino carbon)"""
    edits = []
    for n, _ in _matches(mol, "primary_amine"):
        alphas = [a.GetIdx() for a in mol.GetAtomWithIdx(n).GetNeighbors()
                  if a.GetSymbol() == "C" and not a.GetIsAromatic()]
        if not alphas:
            continue
        reverse = PRIMARY_AMINE_HAT_ALPHA == "most_substituted"
        alphas.sort(key=lambda i: _heavy_degree(mol.GetAtomWithIdx(i)), reverse=reverse)
        edits.append(Edit(attach_idx=alphas[0]))
    return edits


def t_primary_amine_alpha_sidechain(mol):
    """NCCC -> [*]CC   (cleave C(alpha)-C(beta), keep the side chain)"""
    edits = []
    for n, alpha in _matches(mol, "primary_amine"):
        for nbr in mol.GetAtomWithIdx(alpha).GetNeighbors():
            beta = nbr.GetIdx()
            if beta == n or nbr.GetAtomicNum() == 1:
                continue
            bond = mol.GetBondBetweenAtoms(alpha, beta)
            if bond is None or bond.IsInRing():
                continue          # cleaving a ring bond would not disconnect
            edits.append(Edit(attach_idx=beta,
                              remove=tuple(_branch_atoms(mol, alpha, [beta]))))
    return edits


def t_secondary_amine_add(mol):
    """N(C1)CCC1 -> [*]N1CCCC1"""
    return [Edit(attach_idx=n) for (n,) in _matches(mol, "secondary_amine")]


def t_secondary_amine_hat(mol):
    """N(C1)CCC1 -> [*]C1NCCC1"""
    edits = []
    for (n,) in _matches(mol, "secondary_amine"):
        alphas = [a.GetIdx() for a in mol.GetAtomWithIdx(n).GetNeighbors()
                  if a.GetSymbol() == "C" and not a.GetIsAromatic()]
        if not alphas:
            continue
        reverse = SECONDARY_AMINE_HAT_ALPHA == "most_substituted"
        alphas.sort(key=lambda i: _heavy_degree(mol.GetAtomWithIdx(i)), reverse=reverse)
        edits.append(Edit(attach_idx=alphas[0]))
    return edits


def t_aniline_add(mol):
    """Nc1ccccc1 -> [*]Nc1ccccc1"""
    return [Edit(attach_idx=n) for (n,) in _matches(mol, "aniline_any")]


def t_aniline_deamin(mol):
    """Nc1ccccc1 -> [*]c1ccccc1"""
    return [Edit(attach_idx=c, remove=(n,)) for n, c in _matches(mol, "aniline_primary")]


# ── alkenes ──────────────────────────────────────────────────────────────

def _classify_terminal_alkenes(mol) -> List[Tuple[str, int, int, Optional[int]]]:
    """(class, terminal C, internal C, substituent on internal C)."""
    ewg = set()
    for match in _matches(mol, "ewg"):
        ewg.update(match)

    out = []
    for term, intern in _matches(mol, "terminal_alkene"):
        subs = [n.GetIdx() for n in mol.GetAtomWithIdx(intern).GetNeighbors()
                if n.GetIdx() != term and n.GetAtomicNum() > 1]
        if not subs:
            continue                                   # ethylene
        sub = subs[0]
        sub_atom = mol.GetAtomWithIdx(sub)
        if sub_atom.GetIsAromatic():
            cls = "vinyl_arene"
        elif sub in ewg:
            cls = "michael_acceptor"
        elif sub_atom.GetSymbol() == "C":
            cls = "unactivated"
        else:
            continue
        out.append((cls, term, intern, sub))
    return out


def _alkene_class_transform(cls: str, mode: str):
    """Build one of the nine terminal-alkene transforms."""
    def transform(mol):
        edits = []
        for found, term, intern, sub in _classify_terminal_alkenes(mol):
            if found != cls:
                continue
            if mode == "add":                    # keep C=C, [*] on terminal C
                edits.append(Edit(attach_idx=term))
            elif mode == "conj":                 # C=C -> C-C, [*] on terminal C
                edits.append(Edit(attach_idx=term,
                                  bond_changes=((term, intern, SINGLE),)))
            elif mode == "sidechain":            # drop both alkene carbons
                bond = mol.GetBondBetweenAtoms(intern, sub)
                if bond is None or bond.IsInRing():
                    continue
                edits.append(Edit(attach_idx=sub, remove=(term, intern)))
        return edits

    transform.__name__ = f"t_{cls}_alkene_{mode}"
    return transform


def t_alkene_add_unselective(mol):
    """c1ccccc1C=CC -> [*]C(c1ccccc1)=CC  and  [*]C(C)=Cc1ccccc1"""
    edits = []
    for a, b in _matches(mol, "any_alkene"):
        bond = mol.GetBondBetweenAtoms(a, b)
        if bond is None or bond.GetIsAromatic():
            continue
        if bond.IsInRing() and not ALKENE_ADD_INCLUDE_RING_ALKENES:
            continue
        for idx in (a, b):
            if mol.GetAtomWithIdx(idx).GetTotalNumHs() >= 1:
                edits.append(Edit(attach_idx=idx))
    return edits


# ── alkynes / azides ─────────────────────────────────────────────────────

def t_terminal_alkyne(mol):
    """C#Cc1ccccc1 -> [*]C#Cc1ccccc1"""
    return [Edit(attach_idx=term) for term, _, _ in _matches(mol, "terminal_alkyne")]


def t_terminal_alkyne_sidechain(mol):
    """C#Cc1ccccc1 -> [*]c1ccccc1"""
    return [Edit(attach_idx=sub, remove=(term, intern))
            for term, intern, sub in _matches(mol, "terminal_alkyne")]


def t_azide(mol):
    """[N-]=[N+]=Nc1ccccc1 -> [*]c1ccccc1"""
    seen, edits = set(), []
    for key in ("azide", "azide_alt"):
        for c, n1, _n2, _n3 in _matches(mol, key):
            if (c, n1) in seen:
                continue
            seen.add((c, n1))
            edits.append(Edit(attach_idx=c, remove=(n1,)))
    return edits


# ── halides / boron / sulfonyl ───────────────────────────────────────────

def _aromatic_halide_transform(want_hetero: bool):
    def transform(mol):
        ring_info = mol.GetRingInfo()

        def on_heteroring(carbon: int) -> bool:
            for ring in ring_info.AtomRings():
                if carbon in ring and any(
                        mol.GetAtomWithIdx(i).GetAtomicNum() not in (6, 0)
                        for i in ring):
                    return True
            return False

        matches = list(_matches(mol, "aromatic_halide"))
        if not matches:
            return []
        preferred = [m for m in matches if on_heteroring(m[0]) == want_hetero]
        chosen = preferred or matches
        return [Edit(attach_idx=c, remove=(x,)) for c, x in chosen]

    transform.__name__ = f"t_{'hetero' if want_hetero else ''}aryl_halide"
    return transform


def t_alkyl_halide(mol):
    """BrCCC -> [*]CCC"""
    return [Edit(attach_idx=c, remove=(x,)) for c, x in _matches(mol, "alkyl_halide")]


def t_boronic(mol):
    """B(O)(O)c1ccccc1 -> [*]c1ccccc1  (whole boron group falls away)"""
    return [Edit(attach_idx=c, remove=(b,)) for c, b in _matches(mol, "boron")]


def t_sulfonyl_chloride(mol):
    """ClS(=O)(=O)c1ccccc1 -> [*]S(=O)(=O)c1ccccc1"""
    return [Edit(attach_idx=s, remove=(cl,))
            for s, _o1, _o2, cl in _matches(mol, "sulfonyl_chloride")]


def t_nitrile_reduc(mol):
    """CCC#N -> [*]C(CC)=N"""
    return [Edit(attach_idx=c, bond_changes=((c, n, DOUBLE),))
            for _r, c, n in _matches(mol, "nitrile")]


# ── carboxylic acids / amino acids ───────────────────────────────────────

def t_acid_deox(mol):
    """OC(c1ccccc1)=O -> [*]C(c1ccccc1)=O   (amide coupling: lose OH)"""
    return [Edit(attach_idx=c, remove=(oh,))
            for c, _o, oh in _matches(mol, "carboxylic_acid")]


def t_acid_decarbox(mol):
    """OC(c1ccccc1)=O -> [*]c1ccccc1   (lose CO2H, [*] on the alpha carbon)"""
    edits = []
    for c, o, oh in _matches(mol, "carboxylic_acid"):
        alphas = [n.GetIdx() for n in mol.GetAtomWithIdx(c).GetNeighbors()
                  if n.GetIdx() not in (o, oh) and n.GetAtomicNum() > 1]
        if len(alphas) != 1:
            continue                       # formic acid / carbamate-like
        edits.append(Edit(attach_idx=alphas[0], remove=(c, o, oh)))
    return edits


def is_amino_acid(mol: Chem.Mol) -> bool:
    return mol.HasSubstructMatch(SMA["amino_acid"])


# ═════════════════════════════════════════════════════════════════════════════
# RULE TABLE  (mirrors Building_Block_Class.docx)
# ═════════════════════════════════════════════════════════════════════════════

@dataclass
class Rule:
    output: str                       # output stem -> <output>.csv
    input_file: str                   # file name inside INPUT_FOLDER
    transform: Callable
    reaction: str                     # reaction mode, for the manifest
    all_matches: bool = False         # keep every match, not just the first
    row_filter: Optional[Callable[[Chem.Mol], bool]] = None
    examples: List[Tuple[str, object]] = field(default_factory=list)


ALDEHYDES = "Aldehydes.csv"
KETONES = "Ketones.csv"
ALCOHOLS = "Aliphatic_Alcohols.csv"
PHENOLS = "Phenols.csv"
PRIM_AMINES = "Primary_Amines.csv"
SEC_AMINES = "Secondary_Amines.csv"
ANILINES = "Anilines.csv"
THIOLS = "Thiols.csv"
ALKENES = "Alkenes.csv"
ARYL_HALIDES = "Aryl_Halides.csv"
HET_HALIDES = "Heteroaryl_Halides.csv"
ALKYL_HALIDES = "Alkyl_Halides.csv"
BORONICS = "Boronic_Acids_Esters.csv"
ACIDS = "Carboxylic_Acids.csv"
ALKYNES = "Terminal_Alkynes.csv"
AZIDES = "Azides.csv"
NITRILES = "Nitriles.csv"
SULFONYL_CL = "Sulfonyl_Chlorides.csv"


def _not_amino_acid(mol: Chem.Mol) -> bool:
    return not is_amino_acid(mol)


RULES: List[Rule] = [
    Rule("aldehyde_deox", ALDEHYDES, t_aldehyde_deox, "reductive amination",
         examples=[("O=CCC", "[*]CCC")]),
    Rule("aldehyde_reduc", ALDEHYDES, t_aldehyde_reduc, "nucleophilic addition",
         examples=[("O=CCC", "[*]C(O)CC")]),

    Rule("ketone_deox", KETONES, t_ketone_deox, "reductive amination",
         examples=[("O=C(C)C", "[*]C(C)C")]),
    Rule("ketone_reduc", KETONES, t_ketone_reduc, "nucleophilic addition",
         examples=[("O=C(C)C", "[*]C(O)(C)C")]),

    Rule("alkyl_alcohol_add", ALCOHOLS, t_alcohol_add, "through oxygen",
         examples=[("OCCC", "[*]OCCC")]),
    Rule("alcohol_deox", ALCOHOLS, t_alcohol_deox, "deoxygenative coupling",
         examples=[("OCCC", "[*]CCC")]),

    Rule("phenol_add", PHENOLS, t_phenol_add, "through oxygen",
         examples=[("Oc1ccccc1", "[*]Oc1ccccc1")]),
    Rule("phenol_deox", PHENOLS, t_phenol_deox, "deoxygenative coupling",
         examples=[("Oc1ccccc1", "[*]c1ccccc1")]),

    Rule("primary_amine_add", PRIM_AMINES, t_primary_amine_add, "through nitrogen",
         examples=[("NCCC", "[*]NCCC")]),
    Rule("primary_amine_deamin", PRIM_AMINES, t_primary_amine_deamin,
         "deaminative coupling", examples=[("NCCC", "[*]CCC")]),
    Rule("primary_amine_hat", PRIM_AMINES, t_primary_amine_hat,
         "HAT alpha-functionalisation", examples=[("NCCC", "[*]C(N)CC")]),
    Rule("primary_amines_alpha_sidechain", PRIM_AMINES,
         t_primary_amine_alpha_sidechain, "alpha side chain (imine)",
         all_matches=True, examples=[("NCCC", "[*]CC")]),

    Rule("secondary_amine_add", SEC_AMINES, t_secondary_amine_add,
         "through nitrogen", examples=[("N(C1)CCC1", "[*]N1CCCC1")]),
    Rule("secondary_amine_hat", SEC_AMINES, t_secondary_amine_hat,
         "HAT alpha-functionalisation", examples=[("N(C1)CCC1", "[*]C1NCCC1")]),

    Rule("aniline_add", ANILINES, t_aniline_add, "through nitrogen",
         examples=[("Nc1ccccc1", "[*]Nc1ccccc1")]),
    Rule("aniline_deamin", ANILINES, t_aniline_deamin, "deaminative coupling",
         examples=[("Nc1ccccc1", "[*]c1ccccc1")]),

    Rule("thiol_add", THIOLS, t_thiol_add, "through sulfur",
         examples=[("SCCC", "[*]SCCC")]),
    Rule("thiol_dethio", THIOLS, t_thiol_dethio, "dethiolative coupling",
         examples=[("SCCC", "[*]CCC")]),

    Rule("michael_acceptor_alkene_add", ALKENES,
         _alkene_class_transform("michael_acceptor", "add"), "Heck-type",
         examples=[("C=CC(OC)=O", "[*]C=CC(OC)=O")]),
    Rule("michael_acceptor_alkene_conj", ALKENES,
         _alkene_class_transform("michael_acceptor", "conj"), "conjugate addition",
         examples=[("C=CC(OC)=O", "[*]CCC(OC)=O")]),
    Rule("michael_acceptor_alkene_sidechain", ALKENES,
         _alkene_class_transform("michael_acceptor", "sidechain"), "side chain",
         examples=[("C=CC(OC)=O", "[*]C(OC)=O")]),

    Rule("unactivated_alkene_add", ALKENES,
         _alkene_class_transform("unactivated", "add"), "Heck-type",
         examples=[("C=CCC", "[*]C=CCC")]),
    Rule("unactivated_alkene_conj", ALKENES,
         _alkene_class_transform("unactivated", "conj"), "conjugate addition",
         examples=[("C=CCC", "[*]CCCC")]),
    Rule("unactivated_alkene_sidechain", ALKENES,
         _alkene_class_transform("unactivated", "sidechain"), "side chain",
         examples=[("C=CCC", "[*]CC")]),

    Rule("vinyl_arene_alkene_add", ALKENES,
         _alkene_class_transform("vinyl_arene", "add"), "Heck-type",
         examples=[("C=Cc1ccccc1", "[*]C=Cc1ccccc1")]),
    Rule("vinyl_arene_alkene_conj", ALKENES,
         _alkene_class_transform("vinyl_arene", "conj"), "conjugate addition",
         examples=[("C=Cc1ccccc1", "[*]CCc1ccccc1")]),
    Rule("vinyl_arene_alkene_sidechain", ALKENES,
         _alkene_class_transform("vinyl_arene", "sidechain"), "side chain",
         examples=[("C=Cc1ccccc1", "[*]c1ccccc1")]),

    Rule("alkene_add", ALKENES, t_alkene_add_unselective, "Heck-type",
         all_matches=True,
         examples=[("c1ccccc1C=CC",
                    {"[*]C(c1ccccc1)=CC", "[*]C(C)=Cc1ccccc1"})]),

    Rule("aryl_halide", ARYL_HALIDES, _aromatic_halide_transform(False),
         "Suzuki-type", examples=[("Brc1ccccc1", "[*]c1ccccc1")]),
    Rule("heteroaryl_halide", HET_HALIDES, _aromatic_halide_transform(True),
         "Suzuki-type", examples=[("Brc1ncccc1", "[*]c1ccccn1")]),
    Rule("alkyl_halide", ALKYL_HALIDES, t_alkyl_halide, "alkyl addition",
         examples=[("BrCCC", "[*]CCC")]),

    Rule("boronic", BORONICS, t_boronic, "Suzuki coupling",
         examples=[("B(O)(O)c1ccccc1", "[*]c1ccccc1"),
                   ("CC1(C)OB(c2ccccc2)OC1(C)C", "[*]c1ccccc1")]),

    Rule("carboxylic_acid_decarbox", ACIDS, t_acid_decarbox,
         "decarboxylative coupling", row_filter=_not_amino_acid,
         examples=[("OC(c1ccccc1)=O", "[*]c1ccccc1")]),
    Rule("carboxylic_acid_deox", ACIDS, t_acid_deox, "amide coupling",
         row_filter=_not_amino_acid,
         examples=[("OC(c1ccccc1)=O", "[*]C(c1ccccc1)=O")]),

    Rule("amino_acid_decarbox", ACIDS, t_acid_decarbox,
         "decarboxylative coupling", row_filter=is_amino_acid,
         examples=[("OC(C(N)C)=O", "[*]C(N)C")]),
    Rule("amino_acid_deox", ACIDS, t_acid_deox, "amide coupling",
         row_filter=is_amino_acid,
         examples=[("OC(C(N)C)=O", "[*]C(C(N)C)=O")]),

    Rule("terminal_alkyne", ALKYNES, t_terminal_alkyne, "Sonogashira-type",
         examples=[("C#Cc1ccccc1", "[*]C#Cc1ccccc1")]),
    Rule("terminal_alkyne_sidechain", ALKYNES, t_terminal_alkyne_sidechain,
         "side chain (click)", examples=[("C#Cc1ccccc1", "[*]c1ccccc1")]),

    Rule("azide", AZIDES, t_azide, "side chain (click)",
         examples=[("[N-]=[N+]=Nc1ccccc1", "[*]c1ccccc1")]),

    Rule("nitrile_reduc", NITRILES, t_nitrile_reduc, "nucleophilic addition",
         examples=[("CCC#N", "[*]C(CC)=N")]),

    Rule("sulfonyl_chloride", SULFONYL_CL, t_sulfonyl_chloride, "sulfonyl addition",
         examples=[("ClS(=O)(=O)c1ccccc1", "[*]S(=O)(=O)c1ccccc1")]),
]


# ═════════════════════════════════════════════════════════════════════════════
# INPUT HANDLING
# ═════════════════════════════════════════════════════════════════════════════

_LARGEST_FRAGMENT = None


def _get_largest_fragment_chooser():
    global _LARGEST_FRAGMENT
    if _LARGEST_FRAGMENT is None:
        try:
            from rdkit.Chem.MolStandardize import rdMolStandardize
            _LARGEST_FRAGMENT = rdMolStandardize.LargestFragmentChooser()
        except Exception:                                  # pragma: no cover
            _LARGEST_FRAGMENT = False
    return _LARGEST_FRAGMENT


def parse_molecule(smiles: str) -> Optional[Chem.Mol]:
    """Parse and, if configured, strip salts / counterions."""
    if not isinstance(smiles, str) or not smiles.strip():
        return None
    mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None:
        return None
    if STRIP_SALTS and "." in Chem.MolToSmiles(mol):
        chooser = _get_largest_fragment_chooser()
        if chooser:
            try:
                mol = chooser.choose(mol)
            except Exception:
                mol = max(Chem.GetMolFrags(mol, asMols=True),
                          key=lambda m: m.GetNumHeavyAtoms())
        else:
            mol = max(Chem.GetMolFrags(mol, asMols=True),
                      key=lambda m: m.GetNumHeavyAtoms())
    return mol


def pick_column(df: pd.DataFrame, candidates: Sequence[str]) -> Optional[str]:
    for col in candidates:
        if col in df.columns:
            return col
    return None


def resolve_input_path(filename: str) -> Optional[str]:
    """Find an input file, tolerating case and known alternative spellings."""
    direct = os.path.join(INPUT_FOLDER, filename)
    if os.path.exists(direct):
        return direct
    if not os.path.isdir(INPUT_FOLDER):
        return None
    available = {name.lower(): name for name in os.listdir(INPUT_FOLDER)}
    for candidate in (filename,) + tuple(INPUT_ALIASES.get(filename, ())):
        actual = available.get(candidate.lower())
        if actual:
            return os.path.join(INPUT_FOLDER, actual)
    return None


def load_input(path: str, limit: Optional[int]) -> Optional[List[Tuple[str, Chem.Mol]]]:
    """Read one building-block CSV and return [(id, mol), ...]."""
    if not os.path.exists(path):
        return None
    df = pd.read_csv(path)
    smiles_col = pick_column(df, SMILES_COLUMNS)
    if smiles_col is None:
        print(f"  ! no SMILES column in {os.path.basename(path)} "
              f"(found: {list(df.columns)})")
        return []
    id_col = pick_column(df, ID_COLUMNS) or smiles_col
    if limit:
        df = df.head(limit)

    records, unparsed = [], 0
    for i, (raw, ident) in enumerate(zip(df[smiles_col], df[id_col])):
        if PROGRESS_EVERY and i and i % PROGRESS_EVERY == 0:
            print(f"    parsed {i:,}/{len(df):,}")
        mol = parse_molecule(raw)
        if mol is None:
            unparsed += 1
            continue
        records.append((str(ident), mol))
    if unparsed:
        print(f"    {unparsed:,} unparseable SMILES skipped")
    return records


# ═════════════════════════════════════════════════════════════════════════════
# RUNNER
# ═════════════════════════════════════════════════════════════════════════════

def resolve_amino_acid_source() -> Optional[str]:
    """Return a dedicated amino-acid CSV if one exists, else None."""
    for name in AMINO_ACID_FILES:
        if resolve_input_path(name):
            return name
    return None


def run_rule(rule: Rule, records: List[Tuple[str, Chem.Mol]]) -> Tuple[Dict[str, str], dict]:
    """Apply one rule to a parsed input file. Returns (fragments, stats)."""
    fragments: Dict[str, Tuple[str, str]] = {}   # key -> (smiles, name)
    stats = {"input": len(records), "matched": 0, "generated": 0, "failed": 0}

    for ident, mol in records:
        if rule.row_filter is not None and not rule.row_filter(mol):
            continue
        try:
            edits = rule.transform(mol)
        except Exception:
            stats["failed"] += 1
            continue
        if not edits:
            continue
        stats["matched"] += 1
        if not rule.all_matches:
            edits = edits[:1]
        for edit in edits:
            result = apply_edit(mol, edit)
            if result is None:
                stats["failed"] += 1
                continue
            key, smiles = result
            stats["generated"] += 1
            if key not in fragments:
                fragments[key] = (smiles, ident)

    stats["unique"] = len(fragments)
    return {smi: name for smi, name in fragments.values()}, stats


def _sample(df: pd.DataFrame, n: int) -> pd.DataFrame:
    """Seeded random subset of n rows, original order preserved."""
    rng = random.Random(RANDOM_SEED)
    keep = sorted(rng.sample(range(len(df)), n))
    return df.iloc[keep].reset_index(drop=True)


def write_library(stem: str, fragments: Dict[str, str]) -> int:
    rows = [{"name": name, "smiles": smi} for smi, name in fragments.items()]
    if not rows:
        # remove any stale file from a previous run so the folder never
        # contains a library that this run did not produce
        stale = os.path.join(OUTPUT_FOLDER, f"{stem}.csv")
        if os.path.exists(stale):
            os.remove(stale)
        return 0
    df = pd.DataFrame(rows).sort_values(["name", "smiles"]).reset_index(drop=True)

    cap = PER_LIBRARY_LIMITS.get(stem, MAX_FRAGMENTS_PER_LIBRARY)
    if cap and len(df) > cap:
        df = _sample(df, cap)
    if ROUND_DOWN_TO and len(df) >= ROUND_DOWN_TO:
        keep = (len(df) // ROUND_DOWN_TO) * ROUND_DOWN_TO
        if keep < len(df):
            df = _sample(df, keep)

    os.makedirs(OUTPUT_FOLDER, exist_ok=True)
    df.to_csv(os.path.join(OUTPUT_FOLDER, f"{stem}.csv"), index=False)
    return len(df)


def main(argv=None) -> int:
    global INPUT_FOLDER, OUTPUT_FOLDER, MAX_FRAGMENTS_PER_LIBRARY, ROUND_DOWN_TO

    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input-folder", default=INPUT_FOLDER)
    parser.add_argument("--output-folder", default=OUTPUT_FOLDER)
    parser.add_argument("--limit", type=int, default=None,
                        help="only process the first N rows of each input file")
    parser.add_argument("--only", nargs="+", metavar="RULE",
                        help="run only these output libraries")
    parser.add_argument("--max-per-library", type=int, default=None,
                        help="cap each library at N fragments (seeded sample)")
    parser.add_argument("--round-down", type=int, default=None,
                        help="round each library size down to a multiple of N")
    parser.add_argument("--list", action="store_true", help="list rules and exit")
    parser.add_argument("--self-test", action="store_true",
                        help="check every rule against the specification examples")
    args = parser.parse_args(argv)

    INPUT_FOLDER = args.input_folder
    OUTPUT_FOLDER = args.output_folder
    if args.max_per_library is not None:
        MAX_FRAGMENTS_PER_LIBRARY = args.max_per_library
    if args.round_down is not None:
        ROUND_DOWN_TO = args.round_down

    if args.list:
        print(f"{'output':<34} {'input file':<28} reaction")
        print("-" * 90)
        for rule in RULES:
            print(f"{rule.output:<34} {rule.input_file:<28} {rule.reaction}")
        print(f"\n{len(RULES)} rules")
        return 0

    if args.self_test:
        return 0 if self_test() else 1

    rules = RULES
    if args.only:
        wanted = set(args.only)
        rules = [r for r in RULES if r.output in wanted]
        missing = wanted - {r.output for r in rules}
        if missing:
            print(f"Unknown rule(s): {', '.join(sorted(missing))}")
            return 2

    # A dedicated amino-acid file overrides the SMARTS split of the acids file.
    aa_file = resolve_amino_acid_source()
    for rule in rules:
        if rule.output.startswith("amino_acid_") and aa_file:
            rule.input_file = aa_file
            rule.row_filter = None
        elif (rule.output.startswith("carboxylic_acid_")
              and (aa_file or not EXCLUDE_AMINO_ACIDS_FROM_ACID_LIBS)):
            rule.row_filter = None

    print("=" * 74)
    print("BUILDING-BLOCK RE-FRAGMENTATION")
    print("=" * 74)
    print(f"Input:  {INPUT_FOLDER}/")
    print(f"Output: {OUTPUT_FOLDER}/")
    print(f"Rules:  {len(rules)}")
    if aa_file:
        print(f"Amino acids: {aa_file}")
    else:
        print("Amino acids: detected by SMARTS inside "
              f"{ACIDS} (excluded from carboxylic_acid_* "
              f"= {EXCLUDE_AMINO_ACIDS_FROM_ACID_LIBS})")
    if args.limit:
        print(f"LIMIT: first {args.limit} rows per input file")

    # group rules by input file so each file is parsed once
    by_file: Dict[str, List[Rule]] = {}
    for rule in rules:
        by_file.setdefault(rule.input_file, []).append(rule)

    manifest, missing_files = [], []
    for filename, file_rules in by_file.items():
        path = resolve_input_path(filename)
        print(f"\n{'-' * 74}\n{filename}")
        if path and os.path.basename(path) != filename:
            print(f"  using {os.path.basename(path)}")
        records = load_input(path, args.limit) if path else None
        if records is None:
            print("  ! file not found - skipping "
                  f"({', '.join(r.output for r in file_rules)})")
            missing_files.append(filename)
            continue
        print(f"  {len(records):,} molecules parsed")

        for rule in file_rules:
            fragments, stats = run_rule(rule, records)
            written = write_library(rule.output, fragments)
            print(f"  {rule.output:<34} matched {stats['matched']:>7,}  "
                  f"unique {stats['unique']:>7,}  written {written:>7,}")
            manifest.append({
                "output_file": f"{rule.output}.csv",
                "input_file": filename,
                "reaction": rule.reaction,
                "input_molecules": stats["input"],
                "molecules_matched": stats["matched"],
                "fragments_generated": stats["generated"],
                "unique_fragments": stats["unique"],
                "fragments_written": written,
                "failed_edits": stats["failed"],
            })

    if manifest:
        os.makedirs(OUTPUT_FOLDER, exist_ok=True)
        pd.DataFrame(manifest).to_csv(
            os.path.join(OUTPUT_FOLDER, "_manifest.csv"), index=False)

    total = sum(m["fragments_written"] for m in manifest)
    print(f"\n{'=' * 74}")
    print(f"{len(manifest)} libraries written, {total:,} fragments total")
    print(f"Manifest: {os.path.join(OUTPUT_FOLDER, '_manifest.csv')}")
    if missing_files:
        print(f"\nMissing input files ({len(missing_files)}): "
              f"{', '.join(sorted(missing_files))}")
    return 0


# ═════════════════════════════════════════════════════════════════════════════
# SELF-TEST  — the worked examples from Building_Block_Class.docx
# ═════════════════════════════════════════════════════════════════════════════

def _canon(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles)
    return Chem.MolToSmiles(mol) if mol else f"<unparseable:{smiles}>"


def self_test() -> bool:
    print("=" * 74)
    print("SELF-TEST - specification examples")
    print("=" * 74)
    passed = failed = untested = 0

    for rule in RULES:
        if not rule.examples:
            untested += 1
            print(f"  ?  {rule.output:<34} no example in the specification")
            continue

        for parent, expected in rule.examples:
            mol = parse_molecule(parent)
            edits = rule.transform(mol) if mol else []
            if not rule.all_matches:
                edits = edits[:1]
            produced = []
            for edit in edits:
                result = apply_edit(mol, edit)
                if result:
                    produced.append(result[1])

            got = {_canon(s) for s in produced}
            want = ({_canon(s) for s in expected}
                    if isinstance(expected, (set, list, tuple))
                    else {_canon(expected)})

            ok = want.issubset(got) and len(got) == len(want)
            if ok:
                passed += 1
                print(f"  OK {rule.output:<34} {parent}  ->  "
                      f"{', '.join(sorted(produced))}")
            else:
                failed += 1
                print(f"  XX {rule.output:<34} {parent}")
                print(f"       expected: {sorted(want)}")
                print(f"       got:      {sorted(got)}")

    print("-" * 74)
    print(f"{passed} passed, {failed} failed, {untested} without examples")
    return failed == 0


if __name__ == "__main__":
    sys.exit(main())