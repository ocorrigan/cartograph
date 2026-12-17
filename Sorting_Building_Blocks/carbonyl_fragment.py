#!/usr/bin/env python3
"""
Identify and fragment non-cyclic ketones, esters, and amides.

- Ketones: Generate 2 fragments (fragment on both sides of C=O)
- Esters: Generate 1 fragment (keep ester side -C(=O)OR)
- Amides: Generate 1 fragment (keep amide side -C(=O)NR)

All fragments saved to carbonyl.csv with [*] at start of SMILES.

Chemistry policy is not defined in this file. Every input row goes through
cartograph.standardise.standardise(smiles, ANALYSIS) before a carbonyl is
looked for, and every fragment goes through standardise(smiles, FRAGMENT)
before it is kept -- the same entry point used by PMI, UMAP fingerprints,
descriptors and rendering. The element whitelist, salt stripping, metal
handling, isotope and charge policy and the valence check all live in
cartograph/config.py and are applied through those calls, never restated here.

Filtering runs BEFORE fragmentation, which is the point of the design: the
fragment stored is derived from the molecule the application would analyse,
not from the raw supplier string. A ketone supplied as its hydrochloride
therefore gives the same fragment as the free base rather than a second,
salt-contaminated entry.

Two SMILES are in play for every fragment and they are not interchangeable:

  * the attachment-preserving canonical form, '[*]C(=O)CC', which is what is
    written to the library -- the [*] is the attachment point enumeration
    couples onto;
  * standardise(..., FRAGMENT).smiles, 'CCC=O', in which the wildcard has been
    capped with HYDROGEN so the fragment can be measured as a complete
    molecule.

The capped form is the property source and the validity gate. It must never
reach the output CSV: writing it would delete the attachment point and break
enumeration silently, because the resulting file still loads and still looks
like a fragment library.

Usage:
    python carbonyl_fragment.py
    python carbonyl_fragment.py --dry-run
    python carbonyl_fragment.py --limit 20000 --dry-run
"""

import argparse
import collections
import csv
import datetime
import hashlib
import json
import os
import random
import sys

# This script lives in a subdirectory of the project root rather than beside
# the package it imports, so the root has to go on sys.path before cartograph
# is imported.
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_ROOT = os.path.dirname(SCRIPT_DIR)
if PROJECT_ROOT not in sys.path:
    sys.path.insert(0, PROJECT_ROOT)

import pandas as pd
from rdkit import Chem
from rdkit import RDLogger
from rdkit.Chem import Descriptors

from cartograph.config import MAX_SMILES_LEN
from cartograph.standardise import (
    ANALYSIS, FRAGMENT, standardise,
    STANDARDISATION_POLICY_VERSION, policy_fingerprint,
    SALT_STRIPPED, FRAGMENT_SELECTED, METAL_DISCONNECTED, METAL_DISCARDED,
    ISOTOPES_STRIPPED, CHARGE_NEUTRALISED, NORMALISED, TAUTOMER_CHANGED,
    DUMMY_CAPPED, STEREO_LOST_TO_CAP,
)
from cartograph.enumeration import attachment_bond, unsupported_bond_label

# Disable RDKit warnings
RDLogger.DisableLog('rdApp.*')


# ============================================================================
# SELECTION POLICY
# ============================================================================
# Which fragments enter the library. This is NOT chemistry policy. The
# chemistry policy -- the element whitelist, salt and metal handling, isotope
# stripping, neutralisation, the valence check and the dummy-atom rules --
# lives in cartograph/config.py and reaches this script only through
# standardise(). Nothing below may contradict it.
#
# These constants are deliberately not imported from sort_building_blocks.py
# or build_background_sets.py. Those policies are related but not the same,
# and sharing a constant between them would mean a change to one silently
# moved the other.

CARBONYL_SELECTION_POLICY_VERSION = 1

# A fragment's MW is measured on the H-capped form, and is NOT a product's MW:
# a 300 Da fragment on a 300 Da scaffold gives a ~600 Da product, which is
# nothing like the <=300 Da background datasets. Set this deliberately.
MAX_FRAGMENT_MW          = 300.0
MIN_FRAGMENT_HEAVY_ATOMS = 2      # a bare [*]C is a methyl, and legitimate
ROUND_DOWN_TO            = 100    # library size rounded down to a multiple
RANDOM_SEED              = 42     # seeded trim, so two runs agree byte-for-byte


# ── Configuration ────────────────────────────────────────────────────
INPUT_FILE = 'molport_building_blocks.csv'
OUTPUT_FOLDER = 'fragment_library_defunctionalisation'
OUTPUT_FILE = 'carbonyl.csv'

REPORT_FILE = 'carbonyl_fragment_report.csv'
MANIFEST_FILE = 'carbonyl_fragment.manifest.json'

REPORT_COLUMNS = [
    'input_row', 'name', 'original_smiles', 'standardised_smiles',
    'fragment_smiles', 'carbonyl_type', 'status', 'warnings', 'detail',
]


# ── Status and reason codes ──────────────────────────────────────────
# Named rather than typed as literals at the call site so a test can import
# them and the manifest's keys cannot drift from what the code writes. The
# codes standardise() produces are its own and are recorded verbatim.
STATUS_KEPT      = 'kept'
STATUS_DUPLICATE = 'duplicate'
STATUS_TRIMMED   = 'trimmed'

EMPTY_SMILES     = 'empty_smiles'
SMILES_TOO_LONG  = 'smiles_too_long'
NO_CARBONYL      = 'no_carbonyl'

CARBONYL_SCAN_FAILED    = 'carbonyl_scan_failed'
FRAGMENTATION_FAILED    = 'fragmentation_failed'
FRAGMENT_NO_MOLECULE    = 'fragment_no_molecule'
FRAGMENT_NO_WILDCARD    = 'fragment_no_wildcard'
FRAGMENT_DISCONNECTED   = 'fragment_disconnected'
CANONICALISATION_FAILED = 'canonicalisation_failed'
WILDCARD_NOT_FIRST      = 'wildcard_not_first'

WILDCARD_COUNT              = 'wildcard_count'
ATTACHMENT_NOT_TERMINAL     = 'attachment_not_terminal'
UNSUPPORTED_ATTACHMENT_BOND = 'unsupported_attachment_bond'
WILDCARD_LABELLED           = 'wildcard_labelled'

MW_OVER_LIMIT = 'mw_over_limit'
TOO_SMALL     = 'too_small'

# Every warning standardise() can raise, listed so the manifest's warning
# counter has a stable key order and so a code that disappears from the
# pipeline fails the import here rather than quietly vanishing from reports.
WARNING_CODES = (
    NORMALISED, METAL_DISCONNECTED, METAL_DISCARDED, SALT_STRIPPED,
    FRAGMENT_SELECTED, ISOTOPES_STRIPPED, CHARGE_NEUTRALISED,
    TAUTOMER_CHANGED, DUMMY_CAPPED, STEREO_LOST_TO_CAP,
)

# RDKit signals a chemistry failure with MolSanitizeException (a ValueError)
# and an API misuse with RuntimeError. Only those two are caught: a bare
# `except:` would swallow KeyboardInterrupt along with them.
RDKIT_ERRORS = (ValueError, RuntimeError)


# ── Helper functions ─────────────────────────────────────────────────

def _pct(done, total):
    """Percentage complete, 0 when there is nothing to do.

    A guard rather than a convenience: the progress lines used to divide by
    len(df) and by the carbonyl count directly, so an empty input file ended
    the run with ZeroDivisionError instead of an empty library.
    """
    if not total:
        return 0
    return 100 * done // total


def canonicalize_with_wildcard_first(mol):
    """Convert molecule to canonical SMILES with [*] at the start.

    Returns (smiles, reason). `reason` names the failure when no SMILES could
    be produced; the bare `except:` this replaces returned an anonymous None
    and made a missing wildcard, an unwritable molecule and a keyboard
    interrupt indistinguishable from one another.
    """
    if mol is None:
        return None, FRAGMENT_NO_MOLECULE

    wildcard_idx = None
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 0:
            wildcard_idx = atom.GetIdx()
            break

    if wildcard_idx is None:
        return None, FRAGMENT_NO_WILDCARD

    try:
        canonical = Chem.MolToSmiles(mol, rootedAtAtom=wildcard_idx, canonical=True)
    except RDKIT_ERRORS:
        return None, CANONICALISATION_FAILED

    if canonical.startswith('*'):
        canonical = '[*]' + canonical[1:]

    if not canonical.startswith('[*]'):
        return None, WILDCARD_NOT_FIRST

    return canonical, None


def is_in_ring(atom):
    """Check if atom is part of a ring."""
    return atom.IsInRing()


def identify_carbonyl_type(mol):
    """
    Identify non-cyclic ketones, esters, and amides.
    Returns list of (type, carbonyl_c_idx, substituent_indices) tuples.

    type: 'ketone', 'ester', or 'amide'
    carbonyl_c_idx: index of the C=O carbon
    substituent_indices: list of indices to remove for each fragment

    Takes a molecule rather than a SMILES string. It used to re-parse the raw
    input itself, as fragment_carbonyl also did, so the atom indices returned
    here were derived from one parse and applied to another. They agreed in
    practice, but nothing guaranteed it, and a disagreement deletes the wrong
    atom and yields a plausible wrong fragment rather than an error.

    Returns (results, reason).
    """
    if mol is None:
        return [], FRAGMENT_NO_MOLECULE

    try:
        results = []

        # Find all C=O groups
        for atom in mol.GetAtoms():
            if atom.GetSymbol() == 'C':
                # Check if in ring
                if is_in_ring(atom):
                    continue

                # Check for C=O
                has_double_o = False
                double_o_idx = None
                other_neighbors = []

                for bond in atom.GetBonds():
                    neighbor = bond.GetOtherAtom(atom)
                    if neighbor.GetSymbol() == 'O' and bond.GetBondType() == Chem.BondType.DOUBLE:
                        has_double_o = True
                        double_o_idx = neighbor.GetIdx()
                    else:
                        other_neighbors.append(neighbor)

                if not has_double_o:
                    continue

                carbonyl_c_idx = atom.GetIdx()

                # Classify based on neighbors
                if len(other_neighbors) == 2:
                    neighbor1, neighbor2 = other_neighbors

                    # Check for ester: C(=O)-O
                    if neighbor1.GetSymbol() == 'O' and neighbor1.GetIdx() != double_o_idx:
                        # Ester: keep the O side
                        # Remove the other substituent (neighbor2 and everything attached)
                        results.append(('ester', carbonyl_c_idx, neighbor2.GetIdx()))

                    elif neighbor2.GetSymbol() == 'O' and neighbor2.GetIdx() != double_o_idx:
                        # Ester: keep the O side
                        results.append(('ester', carbonyl_c_idx, neighbor1.GetIdx()))

                    # Check for amide: C(=O)-N
                    elif neighbor1.GetSymbol() == 'N':
                        # Amide: keep the N side
                        results.append(('amide', carbonyl_c_idx, neighbor2.GetIdx()))

                    elif neighbor2.GetSymbol() == 'N':
                        # Amide: keep the N side
                        results.append(('amide', carbonyl_c_idx, neighbor1.GetIdx()))

                    # Ketone: both neighbors are C
                    elif neighbor1.GetSymbol() == 'C' and neighbor2.GetSymbol() == 'C':
                        # Generate 2 fragments
                        results.append(('ketone', carbonyl_c_idx, neighbor1.GetIdx()))
                        results.append(('ketone', carbonyl_c_idx, neighbor2.GetIdx()))

        return results, None

    except RDKIT_ERRORS:
        return [], CARBONYL_SCAN_FAILED


def fragment_carbonyl(mol, carbonyl_c_idx, remove_idx):
    """
    Fragment at carbonyl by removing the substituent at remove_idx.
    Keep the carbonyl carbon and add [*] to it.

    Takes -- and returns -- a molecule. The caller passes the same molecule
    identify_carbonyl_type() derived its indices from, so the indices always
    refer to the atoms they were found on.

    Returns (fragment_mol, reason). The molecule still carries its wildcard;
    canonicalisation and validation belong to the caller, so that a failure at
    each step can be named separately.
    """
    if mol is None:
        return None, FRAGMENT_NO_MOLECULE

    try:
        # Find all atoms connected to remove_idx (the entire substituent to remove)
        # We need to do a breadth-first search to find all atoms in that fragment
        # Get all atoms in the fragment to remove (not including carbonyl)
        visited = set([carbonyl_c_idx])
        to_visit = [remove_idx]
        atoms_to_remove = []

        while to_visit:
            current_idx = to_visit.pop(0)
            if current_idx in visited:
                continue

            visited.add(current_idx)
            atoms_to_remove.append(current_idx)

            current_atom = mol.GetAtomWithIdx(current_idx)
            for neighbor in current_atom.GetNeighbors():
                neighbor_idx = neighbor.GetIdx()
                if neighbor_idx not in visited:
                    to_visit.append(neighbor_idx)

        # Sort in reverse to avoid index shifting
        atoms_to_remove.sort(reverse=True)

        # Remove atoms
        ed_mol = Chem.EditableMol(mol)
        for idx in atoms_to_remove:
            ed_mol.RemoveAtom(idx)
            # Adjust carbonyl_c_idx
            if carbonyl_c_idx > idx:
                carbonyl_c_idx -= 1

        # Add wildcard to carbonyl carbon
        wildcard_idx = ed_mol.AddAtom(Chem.Atom(0))
        ed_mol.AddBond(carbonyl_c_idx, wildcard_idx, Chem.BondType.SINGLE)

        new_mol = ed_mol.GetMol()
        new_mol = Chem.RemoveHs(new_mol, updateExplicitCount=True)
        Chem.SanitizeMol(new_mol)

        # Keep only the component holding the dummy.
        #
        # The BFS above marks the carbonyl carbon visited before it starts
        # walking, so it never crosses back through it. In a macrocycle whose
        # ring passes through BOTH carbonyl substituents, the walk reaches the
        # retained side the long way round and deletes it as well -- or, where
        # the deletions sever the ring, leaves a second disconnected piece
        # behind. Either way the result canonicalises to a dotted 'A.B' SMILES
        # that is not a fragment at all. This is the same defect that was fixed
        # the same way in refragment_building_blocks.py.
        new_mol = _component_holding_dummy(new_mol)
        if new_mol is None:
            return None, FRAGMENT_DISCONNECTED

        return new_mol, None

    except RDKIT_ERRORS:
        return None, FRAGMENTATION_FAILED


def _component_holding_dummy(mol):
    """The one connected component carrying the wildcard, or None.

    A single-component molecule is returned untouched rather than round-tripped
    through GetMolFrags, so the common case costs nothing.
    """
    try:
        frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    except RDKIT_ERRORS:
        return None
    if len(frags) == 1:
        return mol
    holding = [f for f in frags
               if any(a.GetAtomicNum() == 0 for a in f.GetAtoms())]
    if len(holding) != 1:
        return None
    return holding[0]


def check_wildcard_shape(mol):
    """Validate the attachment point on a wildcard-bearing fragment.

    Returns (reason, detail); (None, '') when the fragment is couplable.

    attachment_bond() and unsupported_bond_label() are cartograph.enumeration's
    own -- the same two functions substitute_rgroup() uses at enumeration time.
    A fragment that passes here is therefore one that couples there, which a
    hand-written equivalent could not promise.
    """
    wildcards = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 0]
    if len(wildcards) != 1:
        return WILDCARD_COUNT, str(len(wildcards))

    wildcard = wildcards[0]

    bond = attachment_bond(wildcard)
    if bond is None:
        return ATTACHMENT_NOT_TERMINAL, ''

    label = unsupported_bond_label(bond)
    if label:
        # A wildcard on a double, triple or aromatic bond describes a
        # different operation altogether; substitute_rgroup cannot couple it.
        return UNSUPPORTED_ATTACHMENT_BOND, label

    if wildcard.GetAtomMapNum() or wildcard.GetIsotope():
        # Library fragments are written as a bare '*'. substitute_rgroup sets
        # the map number itself, from the scaffold position being filled.
        return WILDCARD_LABELLED, (f"map={wildcard.GetAtomMapNum()} "
                                   f"isotope={wildcard.GetIsotope()}")

    return None, ''


def file_sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def warning_codes(result):
    """The warning codes on a StandardisationResult, in pipeline order."""
    return [w.code for w in result.warnings]


# ── Main script ──────────────────────────────────────────────────────

def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input", default=None,
                        help=f"input catalogue CSV (default: {INPUT_FILE})")
    parser.add_argument("--output-folder", default=None,
                        help=f"output folder (default: {OUTPUT_FOLDER})")
    parser.add_argument("--limit", type=int, default=None,
                        help="process only the first N input rows")
    parser.add_argument("--dry-run", action="store_true",
                        help="compute and report, write no library file")
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)

    input_file = args.input or INPUT_FILE
    output_folder = args.output_folder or OUTPUT_FOLDER

    os.makedirs(output_folder, exist_ok=True)

    print("=" * 60)
    print("CARBONYL FRAGMENTER")
    print("=" * 60)
    print(f"Input file:    {input_file}")
    print(f"Output folder: {output_folder}/")
    print(f"Chemistry policy:  standardisation v{STANDARDISATION_POLICY_VERSION} "
          f"({policy_fingerprint()})")
    print(f"Selection policy:  carbonyl v{CARBONYL_SELECTION_POLICY_VERSION} "
          f"(MW<={MAX_FRAGMENT_MW}, heavy>={MIN_FRAGMENT_HEAVY_ATOMS}, "
          f"round down to {ROUND_DOWN_TO})")
    if args.dry_run:
        print("Mode:          DRY RUN (no library file will be written)")

    if not os.path.exists(input_file):
        print(f"\nERROR: File not found: {input_file}")
        return 1

    # Read input file
    df = pd.read_csv(input_file, nrows=args.limit)
    print(f"\nLoaded {len(df)} building blocks")

    if 'SMILES' not in df.columns:
        print(f"\nERROR: no SMILES column in {input_file}; "
              f"found {list(df.columns)}")
        return 1
    has_names = 'MOLPORTID' in df.columns

    report_path = os.path.join(output_folder, REPORT_FILE)
    report_handle = open(report_path, "w", newline="", encoding="utf-8")
    report = csv.writer(report_handle)
    report.writerow(REPORT_COLUMNS)

    # Insertion-ordered, so the first occurrence of a fragment wins and the
    # library follows input order. dicts preserve insertion order in the Python
    # this targets, but the trim below indexes into an explicit list rather
    # than relying on that as a side effect.
    fragments = {}
    unique_records = []

    rejections = collections.Counter()
    warnings_seen = collections.Counter()
    type_counts = collections.Counter()
    kept_by_type = collections.Counter()

    rows_in = 0
    rows_passing_gate = 0
    fragments_generated = 0
    duplicates = 0

    print("\nIdentifying non-cyclic ketones, esters, and amides...")

    for idx, row in df.iterrows():
        if idx % 10000 == 0 and idx > 0:
            print(f"  Progress: {idx}/{len(df)} ({_pct(idx, len(df))}%) "
                  f"- {len(unique_records)} unique so far")

        rows_in += 1
        raw = row['SMILES']
        # SMILES_CANONICAL is deliberately ignored. It is a supplier field and
        # has not been through this application's policy.
        raw_smiles = raw if isinstance(raw, str) else ''
        name = str(row['MOLPORTID']) if has_names else f"row_{idx}"

        if not raw_smiles.strip():
            rejections[EMPTY_SMILES] += 1
            report.writerow([idx, name, raw_smiles, '', '', '',
                             EMPTY_SMILES, '', 'no SMILES in this row'])
            continue

        # ── The shared gate ──────────────────────────────────────────
        # One call. The element whitelist, salt stripping, metal
        # disconnection, the discarded-component check, isotope stripping,
        # neutralisation and the valence check all happen inside it, and none
        # of them are restated in this script.
        #
        # ANALYSIS, not FRAGMENT: the input is a whole building block with no
        # attachment point, so a supplier row that does carry a dummy atom is
        # a malformed input we want rejected, not capped.
        result = standardise(raw_smiles, ANALYSIS)
        codes = warning_codes(result)
        for code in codes:
            warnings_seen[code] += 1
        warn_text = ';'.join(codes)

        if not result.ok:
            rejections[result.error_code] += 1
            report.writerow([idx, name, raw_smiles, '', '', '',
                             result.error_code, warn_text, result.error or ''])
            continue

        # The one selection filter at input level. Deliberately nothing else
        # here: a large ketone can still yield a small fragment, so the weight
        # limit belongs on the fragment and not on the block.
        if len(result.smiles) > MAX_SMILES_LEN:
            rejections[SMILES_TOO_LONG] += 1
            report.writerow([idx, name, raw_smiles, result.smiles, '', '',
                             SMILES_TOO_LONG, warn_text,
                             f"{len(result.smiles)} > {MAX_SMILES_LEN}"])
            continue

        rows_passing_gate += 1

        # Salt stripping and neutralisation are IMPROVEMENTS here rather than
        # divergences, because fragmentation now runs downstream of them: the
        # fragment stored is derived from the molecule the tool would analyse.
        # There is deliberately no standardisation_alters_entry rejection --
        # that rule belongs to sort_building_blocks.py, which stores the input
        # block itself, and copying it across would throw away most of the
        # catalogue for no reason. The warning codes are recorded above so the
        # rate stays visible.
        carbonyls, scan_reason = identify_carbonyl_type(result.mol)

        if scan_reason is not None:
            rejections[scan_reason] += 1
            report.writerow([idx, name, raw_smiles, result.smiles, '', '',
                             scan_reason, warn_text, ''])
            continue

        if not carbonyls:
            rejections[NO_CARBONYL] += 1
            report.writerow([idx, name, raw_smiles, result.smiles, '', '',
                             NO_CARBONYL, warn_text,
                             'no non-cyclic ketone, ester or amide'])
            continue

        for carbonyl_type, carbonyl_c_idx, remove_idx in carbonyls:
            type_counts[carbonyl_type] += 1
            fragments_generated += 1

            frag_mol, reason = fragment_carbonyl(
                result.mol, carbonyl_c_idx, remove_idx)

            if reason is not None:
                rejections[reason] += 1
                report.writerow([idx, name, raw_smiles, result.smiles, '',
                                 carbonyl_type, reason, warn_text, ''])
                continue

            # ── Wildcard shape, on the [*]-bearing molecule ──────────
            shape_reason, shape_detail = check_wildcard_shape(frag_mol)
            if shape_reason is not None:
                rejections[shape_reason] += 1
                report.writerow([idx, name, raw_smiles, result.smiles, '',
                                 carbonyl_type, shape_reason, warn_text,
                                 shape_detail])
                continue

            frag_smiles, canon_reason = canonicalize_with_wildcard_first(frag_mol)
            if canon_reason is not None:
                rejections[canon_reason] += 1
                report.writerow([idx, name, raw_smiles, result.smiles, '',
                                 carbonyl_type, canon_reason, warn_text, ''])
                continue

            # ── The shared gate, fragment context ────────────────────
            # FRAGMENT caps the wildcard with hydrogen, so frag.smiles is
            # 'CCO' for an input of '[*]CCO'. frag.ok gates, frag.mol is the
            # property source, and frag.smiles is NEVER written to the output:
            # it has no attachment point, and a library of capped fragments
            # loads cleanly and enumerates nothing.
            frag = standardise(frag_smiles, FRAGMENT)
            frag_codes = warning_codes(frag)
            for code in frag_codes:
                warnings_seen[code] += 1
            frag_warn_text = ';'.join(codes + frag_codes)

            if not frag.ok:
                rejections[frag.error_code] += 1
                report.writerow([idx, name, raw_smiles, result.smiles,
                                 frag_smiles, carbonyl_type, frag.error_code,
                                 frag_warn_text, frag.error or ''])
                continue

            # DUMMY_CAPPED and STEREO_LOST_TO_CAP are expected consequences of
            # this context and are never rejections. A stereocentre lost to
            # capping belongs to a fragment whose stereochemistry only becomes
            # meaningful once it is coupled; it is counted, not refused.

            # ── Selection filters, on the H-capped form ──────────────
            mw = Descriptors.MolWt(frag.mol)
            if mw > MAX_FRAGMENT_MW:
                rejections[MW_OVER_LIMIT] += 1
                report.writerow([idx, name, raw_smiles, result.smiles,
                                 frag_smiles, carbonyl_type, MW_OVER_LIMIT,
                                 frag_warn_text,
                                 f"{mw:.2f} > {MAX_FRAGMENT_MW}"])
                continue

            heavy = frag.mol.GetNumHeavyAtoms()
            if heavy < MIN_FRAGMENT_HEAVY_ATOMS:
                rejections[TOO_SMALL] += 1
                report.writerow([idx, name, raw_smiles, result.smiles,
                                 frag_smiles, carbonyl_type, TOO_SMALL,
                                 frag_warn_text,
                                 f"{heavy} < {MIN_FRAGMENT_HEAVY_ATOMS}"])
                continue

            if len(frag_smiles) > MAX_SMILES_LEN:
                rejections[SMILES_TOO_LONG] += 1
                report.writerow([idx, name, raw_smiles, result.smiles,
                                 frag_smiles, carbonyl_type, SMILES_TOO_LONG,
                                 frag_warn_text,
                                 f"{len(frag_smiles)} > {MAX_SMILES_LEN}"])
                continue

            # ── Deduplicate on the attachment-preserving form ────────
            if frag_smiles in fragments:
                duplicates += 1
                report.writerow([idx, name, raw_smiles, result.smiles,
                                 frag_smiles, carbonyl_type, STATUS_DUPLICATE,
                                 frag_warn_text,
                                 f"first seen at input row "
                                 f"{fragments[frag_smiles]}"])
                continue

            fragments[frag_smiles] = idx
            unique_records.append({'name': name, 'smiles': frag_smiles})
            kept_by_type[carbonyl_type] += 1
            report.writerow([idx, name, raw_smiles, result.smiles, frag_smiles,
                             carbonyl_type, STATUS_KEPT, frag_warn_text, ''])

    report_handle.close()

    # ── Round down to a multiple of ROUND_DOWN_TO ────────────────────
    # A private Random instance, not the module-level one, so nothing else in
    # the process can perturb the draw. A library holding fewer than
    # ROUND_DOWN_TO fragments keeps all of them rather than rounding to zero.
    unique_count = len(unique_records)
    if unique_count >= ROUND_DOWN_TO:
        target = (unique_count // ROUND_DOWN_TO) * ROUND_DOWN_TO
    else:
        target = unique_count

    if target < unique_count:
        rng = random.Random(RANDOM_SEED)
        chosen = sorted(rng.sample(range(unique_count), target))
    else:
        chosen = list(range(unique_count))

    chosen_set = set(chosen)
    trimmed_smiles = {unique_records[i]['smiles']
                      for i in range(unique_count) if i not in chosen_set}
    written = [unique_records[i] for i in chosen]

    if trimmed_smiles:
        _mark_trimmed(report_path, trimmed_smiles)

    # sorted() is stable, so rows sharing a name keep their input order and two
    # runs over the same input produce the same file byte for byte.
    written = sorted(written, key=lambda record: record['name'])

    # ── Write the library ────────────────────────────────────────────
    output_path = os.path.join(output_folder, OUTPUT_FILE)

    if args.dry_run:
        print(f"\nDRY RUN: {len(written)} fragments would be written to "
              f"{output_path}")
    else:
        with open(output_path, "w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(['name', 'smiles'])
            for record in written:
                writer.writerow([record['name'], record['smiles']])
        print(f"\n  Saved {output_path}: {len(written)} fragments")

    # ── Manifest ─────────────────────────────────────────────────────
    manifest = {
        "input_file": os.path.basename(input_file),
        "input_sha256": file_sha256(input_file),
        "input_rows": rows_in,
        "row_limit": args.limit,
        "dry_run": bool(args.dry_run),
        "python_version": sys.version.split()[0],
        "rdkit_version": __import__("rdkit").__version__,
        "standardisation_policy_version": STANDARDISATION_POLICY_VERSION,
        "standardisation_policy_fingerprint": policy_fingerprint(),
        "carbonyl_selection_policy_version": CARBONYL_SELECTION_POLICY_VERSION,
        "max_fragment_mw": MAX_FRAGMENT_MW,
        "min_fragment_heavy_atoms": MIN_FRAGMENT_HEAVY_ATOMS,
        "round_down_to": ROUND_DOWN_TO,
        "random_seed": RANDOM_SEED,
        "max_smiles_len": MAX_SMILES_LEN,
        "rows_passing_input_gate": rows_passing_gate,
        "fragments_generated": fragments_generated,
        "unique_fragments": unique_count,
        "fragments_written": len(written),
        "duplicates_collapsed": duplicates,
        "carbonyls_by_type": {t: type_counts[t] for t in sorted(type_counts)},
        "kept_by_type": {t: kept_by_type[t] for t in sorted(kept_by_type)},
        "rejection_counts": {r: rejections[r] for r in sorted(rejections)},
        "warning_counts": {c: warnings_seen[c] for c in WARNING_CODES
                           if warnings_seen[c]},
        "stereo_lost_to_cap": warnings_seen[STEREO_LOST_TO_CAP],
        "generated_utc": datetime.datetime.now(
            datetime.timezone.utc).isoformat(timespec="seconds"),
        "outputs": {},
    }
    if not args.dry_run and os.path.exists(output_path):
        manifest["outputs"][OUTPUT_FILE] = file_sha256(output_path)

    manifest_path = os.path.join(output_folder, MANIFEST_FILE)
    with open(manifest_path, "w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2)

    # ── Summary ──────────────────────────────────────────────────────
    print(f"\n{'=' * 60}")
    print("SUMMARY")
    print(f"{'=' * 60}")
    print(f"  Rows in:                  {rows_in:,}")
    print(f"  Rows passing input gate:  {rows_passing_gate:,} "
          f"({_pct(rows_passing_gate, rows_in)}%)")
    print(f"  Fragments generated:      {fragments_generated:,}")
    print(f"  Unique fragments:         {unique_count:,}")
    print(f"  Duplicates collapsed:     {duplicates:,}")
    print(f"  Written after trim:       {len(written):,}")

    if type_counts:
        print("\n  Carbonyls found by type:")
        for carbonyl_type in sorted(type_counts):
            print(f"    {carbonyl_type}: {type_counts[carbonyl_type]:,} "
                  f"(kept {kept_by_type[carbonyl_type]:,})")

    if rejections:
        print("\n  Top rejection reasons:")
        for reason, count in rejections.most_common(10):
            print(f"    {reason}: {count:,}")

    warned = [(c, warnings_seen[c]) for c in WARNING_CODES if warnings_seen[c]]
    if warned:
        print("\n  Standardisation warnings:")
        for code, count in warned:
            print(f"    {code}: {count:,}")

    print(f"\n  Report:   {report_path}")
    print(f"  Manifest: {manifest_path}")
    print()
    return 0


def _mark_trimmed(report_path, trimmed_smiles):
    """Rewrite the report, flipping 'kept' to 'trimmed' for the trimmed set.

    A streaming pass rather than an in-memory report, because the report holds
    at least one row per input row and the catalogue runs to seven figures.
    Only the first occurrence of a fragment was ever written as 'kept', so
    matching on the fragment SMILES cannot mislabel a duplicate.
    """
    status_idx = REPORT_COLUMNS.index('status')
    smiles_idx = REPORT_COLUMNS.index('fragment_smiles')
    temp_path = report_path + '.tmp'

    with open(report_path, "r", newline="", encoding="utf-8") as src, \
         open(temp_path, "w", newline="", encoding="utf-8") as dst:
        reader = csv.reader(src)
        writer = csv.writer(dst)
        for row in reader:
            if (len(row) > status_idx
                    and row[status_idx] == STATUS_KEPT
                    and row[smiles_idx] in trimmed_smiles):
                row[status_idx] = STATUS_TRIMMED
            writer.writerow(row)

    os.replace(temp_path, report_path)


if __name__ == "__main__":
    sys.exit(main())
