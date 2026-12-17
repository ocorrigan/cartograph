#!/usr/bin/env python3
"""
Sort a supplier building-block catalogue into per-reactivity-class CSVs,
applying the same molecule preparation and element policy the application
applies to every other molecule it handles.

This replaces the two earlier scripts:

  * sort_building_blocks.py   SMARTS classification into one file per class
  * sort_aryl_halides.py      a second pass splitting aryl from heteroaryl

The aryl/heteroaryl split is now a first-class part of the classification
rather than a post-hoc pass, and the earlier heuristic is corrected: the old
script asked whether the *molecule* contained an aromatic heteroatom anywhere,
so 3-bromo-N-phenylpyridin-2-amine and 4-bromobiphenyl-with-a-pyridine-tail
were both called heteroaryl even when the halogen sat on a plain benzene ring.
The question that actually matters is whether the aromatic ring system
*bearing the halogen* contains a heteroatom, which is what is asked here.

Chemistry policy is not defined in this file. Every molecule goes through
cartograph.standardise.standardise(smiles, ANALYSIS) -- the same entry point
used by PMI, UMAP fingerprints, descriptors and rendering -- so a block that
survives here is a block the application can actually model. The element
whitelist, salt stripping, metal handling, isotope and charge policy all live
in cartograph/config.py and are applied through that call, never restated here.

Note on elements: ALLOWED_ELEMENTS marks what MMFF94 can parameterise, and it
guards *analysis* -- PMI, UMAP, descriptors. A building block is not analysed;
it is a synthon that is consumed by the coupling. Boron leaves during a Suzuki
reaction and never appears in the product the application measures, so a
reagent library can legitimately carry an element the analysis policy refuses.
EXTENDED_BLOCK_ELEMENTS below (boron only) widens the gate for this script's
process only,
loudly and on the record. It does not change the server, and it carries one
obligation: an extended element must be CONSUMED by the coupling. A boronic
ester used as an inert substituent would give products the application then
refuses to analyse, and that failure would surface at enumeration time rather
than here.

SELECTION_POLICY below governs which surviving blocks enter a library. It is
separate from the chemistry policy on purpose: a change to one must not
silently move the other.

Usage:
    python sort_building_blocks.py
    python sort_building_blocks.py --dry-run
    python sort_building_blocks.py --limit 5000 --output-folder Building_Blocks_smoke
    python sort_building_blocks.py --input molport_building_blocks.csv --jobs 8
"""

import argparse
import collections
import csv
import datetime
import hashlib
import json
import multiprocessing
import os
import sys

# This script lives in a subdirectory of the project root rather than beside
# the package it imports, so the root has to go on sys.path before cartograph
# is imported. It runs at module scope, not inside main(), because on Windows a
# multiprocessing worker spawns a fresh interpreter and re-imports this file:
# without the bootstrap here, every child would fail on the cartograph import.
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_ROOT = os.path.dirname(SCRIPT_DIR)
if PROJECT_ROOT not in sys.path:
    sys.path.insert(0, PROJECT_ROOT)

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors

from cartograph.config import ALLOWED_ELEMENTS, MAX_SMILES_LEN
from cartograph.standardise import (
    ANALYSIS,
    STANDARDISATION_POLICY_VERSION,
    policy_fingerprint,
    standardise,
)

RDLogger.DisableLog("rdApp.*")


# ============================================================================
# SELECTION POLICY
# ============================================================================
# Which standardised blocks enter a library. NOT chemistry policy -- that is
# cartograph/config.py, applied through standardise(). Nothing here may
# contradict it, and nothing here is imported from the background-dataset
# builder: a building block's weight is not a product's weight, and coupling
# the two constants would mean a change to one moved the other unseen.

SELECTION_POLICY_VERSION = 2

# Defaults are anchored to the script's own directory, not to the working
# directory, so the catalogue and its output land together whether the script
# is launched from this folder or from the project root. An explicit --input or
# --output-folder is still resolved against the working directory, which is the
# behaviour a command-line argument is expected to have.
DEFAULT_INPUT = os.path.join(SCRIPT_DIR, "molport_building_blocks.csv")
DEFAULT_OUTPUT_FOLDER = os.path.join(SCRIPT_DIR, "Building_Blocks")

# Elements permitted in a building block on top of config.ALLOWED_ELEMENTS.
#
# These are synthon elements: present in the reagent, absent from the product.
# B (Suzuki) only. Se was considered and rejected: no SMARTS class describes a
# selenium block, so every one would fall out as no_class_matched anyway, and
# admitting an element with no route through the classifier just widens the
# analysis gate for nothing. P and Si are already in ALLOWED_ELEMENTS and need
# no extension -- the script reports which of these were already permitted so
# the list cannot quietly rot.
#
# Widening is applied by rebinding cartograph.standardise.ALLOWED_ELEMENTS for
# this process. It is deliberately not a config change: the server's analysis
# gate must stay where it is, because MMFF94 cannot parameterise B or Se and a
# conformer ensemble built for one would be meaningless.
#
# Side effect worth knowing: _elements_outside_largest_fragment also consults
# this set, so a discarded salt component containing B or Se is not
# reported as a structural loss. For a reagent catalogue that is the intended
# reading.
EXTENDED_BLOCK_ELEMENTS = frozenset({"B"})

# A block's MW is not the product's MW. Three 300 Da blocks on a scaffold give
# a ~900 Da product, which is nothing like the <=300 Da background datasets.
# Choose this deliberately.
MAX_BLOCK_MW = 300.0

MIN_BLOCK_HEAVY_ATOMS = 3

# "ring_system" -- the fused aromatic system bearing the halogen is inspected,
#                  so 5-bromoindole is heteroaryl (the benzo ring is fused to
#                  a pyrrole).
# "ring"        -- only the single SSSR ring bearing the halogen, so
#                  5-bromoindole is aryl.
# Ring system is the default because fused heteroatoms change the electronics
# at the halogenated carbon.
HETEROARYL_SCOPE = "ring_system"

# A block matching several classes is written to each, as the original script
# did. Set False to write it only to the first match in definition order.
ALLOW_MULTIPLE_CLASSES = True


# ============================================================================
# BUILDING BLOCK DEFINITIONS
# ============================================================================
# Aryl_Halides from the original is split into two entries below and resolved
# by ring analysis rather than by SMARTS, because "is the ring bearing this
# halogen a heteroaromatic" is not expressible as one substructure query.

ARYL_HALIDE_MATCH = "[c]-[Cl,Br,I]"

BUILDING_BLOCKS = {
    "Aryl_Halides":         None,          # resolved by _halide_classes()
    "Heteroaryl_Halides":   None,          # resolved by _halide_classes()
    "Boronic_Acids_Esters": "[#6]-[#5](-[#8])-[#8]",
    "Terminal_Alkynes":     "[C;H1]#[C]",
    "Alkenes":              "[C;!a]=[C;!a]",
    "Primary_Amines":       "[NX3H2;!$(NC=[O,S])]",
    "Secondary_Amines":     "[NX3H1;!$(NC=[O,S])]",
    "Anilines":             "[c]-[NX3H2]",
    "Thiols":               "[SH]",
    "Carboxylic_Acids":     "[CX3](=O)[OX2H1]",
    "Aldehydes":            "[CX3H1](=O)[#6]",
    "Ketones":              "[#6]-[CX3](=O)-[#6]",
    "Sulfonyl_Chlorides":   "[SX4](=O)(=O)[Cl]",
    "Nitriles":             "[C]#N",
    "Alkyl_Halides":        "[CX4]-[Cl,Br,I]",
    # Alcohols are split, and both patterns require the hydroxyl to sit on
    # CARBON. A looser pattern such as [OX2H1;!$(OC=O)] -- any hydroxyl that is
    # not a carboxylic acid -- also catches B-OH, S-OH and P-OH, which would
    # file every boronic acid as a phenol as well. Anchoring on carbon handles
    # the whole family at once rather than special-casing boron.
    #
    # Enols (HO on a non-aromatic sp2 carbon) match neither and are filed
    # nowhere, which is the honest answer for a tautomeric species.
    "Aliphatic_Alcohols":   "[CX4][OX2H1]",
    "Phenols":              "[c][OX2H1]",
    "Azides":               "[$(*-[N-]=[N+]=[N-]),$(*-[N]=[N+]=[N-])]",
}

RING_ANALYSIS_CLASSES = ("Aryl_Halides", "Heteroaryl_Halides")

OUTPUT_COLUMNS = ["smiles", "name", "original_smiles", "classes"]

# Classes whose emptiness has a known cause worth stating in the summary.
KNOWN_EMPTY_CAUSE = {
    "Boronic_Acids_Esters": (
        "boron reaches this script only through EXTENDED_BLOCK_ELEMENTS; if "
        "that set no longer contains B, every boronic acid is rejected as "
        "disallowed_element by the shared policy"
    ),
}

# Class files this script no longer writes. Named so a stale file left over
# from an earlier run cannot be mistaken for current output.
RETIRED_CLASS_FILES = ("Alcohols_and_Phenols.csv",)


# ============================================================================
# CLASSIFICATION
# ============================================================================

_COMPILED = None
_ARYL_PATTERN = None


def apply_extended_elements():
    """Widen the element gate for this process only.

    Rebinding the name in cartograph.standardise is what takes effect, because
    standardise.py binds ALLOWED_ELEMENTS at import. Called once in the parent
    and again in every worker: on Windows multiprocessing spawns rather than
    forks, so a child re-imports the module clean and would otherwise reject
    every boronic acid while the parent accepted them.
    """
    if not EXTENDED_BLOCK_ELEMENTS:
        return
    import cartograph.standardise as _std
    _std.ALLOWED_ELEMENTS = frozenset(ALLOWED_ELEMENTS) | EXTENDED_BLOCK_ELEMENTS


def _init_worker():
    apply_extended_elements()
    _compile()


def extended_elements_in(mol):
    """Which extended elements this molecule actually carries."""
    return sorted({a.GetSymbol() for a in mol.GetAtoms()
                   if a.GetSymbol() in EXTENDED_BLOCK_ELEMENTS})


def _compile():
    """Compile SMARTS once per process. Lazy so multiprocessing workers each
    build their own rather than trying to pickle Mol objects."""
    global _COMPILED, _ARYL_PATTERN
    if _COMPILED is not None:
        return
    _COMPILED = {}
    for name, smarts in BUILDING_BLOCKS.items():
        if smarts is None:
            continue
        pattern = Chem.MolFromSmarts(smarts)
        if pattern is None:
            raise ValueError(f"SMARTS for {name!r} did not compile: {smarts}")
        _COMPILED[name] = pattern
    _ARYL_PATTERN = Chem.MolFromSmarts(ARYL_HALIDE_MATCH)
    if _ARYL_PATTERN is None:
        raise ValueError(f"ARYL_HALIDE_MATCH did not compile: {ARYL_HALIDE_MATCH}")


def _aromatic_ring_systems(mol):
    """Fused aromatic ring systems as a list of atom-index sets.

    Two aromatic rings sharing at least one atom are fused and belong to the
    same system; the relation is applied transitively, so the three rings of
    acridine come back as one system.
    """
    rings = [set(r) for r in mol.GetRingInfo().AtomRings()
             if all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in r)]
    systems = []
    for ring in rings:
        merged = ring
        rest = []
        for system in systems:
            if system & merged:
                merged = merged | system
            else:
                rest.append(system)
        rest.append(merged)
        systems = rest
    return systems


def _halide_classes(mol):
    """Which of Aryl_Halides / Heteroaryl_Halides this molecule belongs to.

    A molecule can be both: 2-chloro-5-(4-bromophenyl)pyridine carries one
    halogen on a benzene ring and one on a pyridine ring, and is a legitimate
    member of each library.
    """
    matches = mol.GetSubstructMatches(_ARYL_PATTERN)
    if not matches:
        return set()

    systems = _aromatic_ring_systems(mol) if HETEROARYL_SCOPE == "ring_system" else None
    ring_info = mol.GetRingInfo()
    found = set()

    for carbon_idx, _halogen_idx in matches:
        if HETEROARYL_SCOPE == "ring_system":
            scope = next((s for s in systems if carbon_idx in s), {carbon_idx})
        else:
            scope = set()
            for ring in ring_info.AtomRings():
                if carbon_idx in ring and all(
                        mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
                    scope |= set(ring)
            if not scope:
                scope = {carbon_idx}

        heteroatomic = any(mol.GetAtomWithIdx(i).GetAtomicNum() != 6 for i in scope)
        found.add("Heteroaryl_Halides" if heteroatomic else "Aryl_Halides")

    return found


def classify(mol):
    """All classes this standardised molecule belongs to, in definition order."""
    _compile()
    halides = _halide_classes(mol)
    classes = []
    for name in BUILDING_BLOCKS:
        if name in RING_ANALYSIS_CLASSES:
            if name in halides:
                classes.append(name)
        elif mol.HasSubstructMatch(_COMPILED[name]):
            classes.append(name)
    if classes and not ALLOW_MULTIPLE_CLASSES:
        classes = classes[:1]
    return classes


# ============================================================================
# PER-ROW PIPELINE
# ============================================================================

def process_row(args):
    """Prepare and classify one catalogue row.

    Returns a plain dict so it survives the multiprocessing boundary.
    Classification runs on the *standardised* molecule, so a block is filed
    under the structure the application will actually analyse rather than the
    one the supplier happened to draw.
    """
    index, raw_smiles, name = args
    record = {
        "index": index,
        "name": name,
        "original_smiles": raw_smiles,
        "smiles": None,
        "classes": [],
        "status": None,
        "warnings": [],
        "extended": [],
        "detail": "",
    }

    result = standardise(raw_smiles, ANALYSIS)
    record["warnings"] = [w.code for w in result.warnings]

    if not result.ok:
        record["status"] = result.error_code
        record["detail"] = result.error or ""
        return record

    mol = result.mol
    record["smiles"] = result.smiles
    record["extended"] = extended_elements_in(mol)

    if Descriptors.MolWt(mol) > MAX_BLOCK_MW:
        record["status"] = "mw_over_limit"
        record["detail"] = f"{Descriptors.MolWt(mol):.1f}"
        return record

    if mol.GetNumHeavyAtoms() < MIN_BLOCK_HEAVY_ATOMS:
        record["status"] = "too_small"
        record["detail"] = str(mol.GetNumHeavyAtoms())
        return record

    if len(result.smiles) > MAX_SMILES_LEN:
        record["status"] = "smiles_too_long"
        return record

    classes = classify(mol)
    if not classes:
        record["status"] = "no_class_matched"
        return record

    record["classes"] = classes
    record["status"] = "kept"
    return record


# ============================================================================
# INPUT
# ============================================================================

SMILES_HEADERS = ("smiles", "canonical_smiles", "smiles_canonical", "structure", "smi")
NAME_HEADERS = ("molportid", "name", "id", "catalog_id", "compound_id")


def resolve_columns(header):
    """(smiles index, name index) from a header row, by name where possible.

    Falls back to the original scripts' positional assumption -- column 0 is
    the SMILES and column 2 the identifier -- but says so, because a silently
    wrong column choice would file the whole catalogue under nothing.
    """
    lowered = [h.strip().lower() for h in header]
    smiles_idx = next((lowered.index(h) for h in SMILES_HEADERS if h in lowered), None)
    name_idx = next((lowered.index(h) for h in NAME_HEADERS if h in lowered), None)

    if smiles_idx is None and len(header) >= 1:
        smiles_idx = 0
        print(f"  WARNING: no recognised SMILES header in {header!r}; "
              f"falling back to column 0")
    if name_idx is None and len(header) >= 3:
        name_idx = 2
        print(f"  WARNING: no recognised identifier header in {header!r}; "
              f"falling back to column 2")
    return smiles_idx, name_idx


def read_rows(path, limit=None):
    """Stream (index, smiles, name) tuples. Streaming rather than pandas
    because a supplier catalogue can run to millions of rows."""
    with open(path, "r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.reader(handle)
        try:
            header = next(reader)
        except StopIteration:
            print(f"  ERROR: {path} is empty")
            return
        print(f"  header: {header}")
        smiles_idx, name_idx = resolve_columns(header)
        if smiles_idx is None:
            print(f"  ERROR: cannot locate a SMILES column in {path}")
            return

        for index, row in enumerate(reader):
            if limit is not None and index >= limit:
                break
            if len(row) <= smiles_idx:
                continue
            smiles = row[smiles_idx].strip()
            if name_idx is not None and len(row) > name_idx:
                name = row[name_idx].strip()
            else:
                name = f"row_{index}"
            yield (index, smiles, name)


def file_sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


# ============================================================================
# MAIN
# ============================================================================

def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input", default=DEFAULT_INPUT)
    parser.add_argument("--output-folder", default=DEFAULT_OUTPUT_FOLDER)
    parser.add_argument("--limit", type=int, default=None,
                        help="process only the first N rows (smoke testing)")
    parser.add_argument("--jobs", type=int,
                        default=max(1, (os.cpu_count() or 2) - 1))
    parser.add_argument("--dry-run", action="store_true",
                        help="classify and report, write nothing")
    parser.add_argument("--report", metavar="PATH",
                        help="per-row report CSV (default: <output>/classification_report.csv)")
    args = parser.parse_args()

    if not os.path.exists(args.input):
        print(f"Error: '{args.input}' not found (cwd: {os.getcwd()})")
        return 1

    if args.limit is not None and not args.dry_run and \
            os.path.abspath(args.output_folder) == os.path.abspath(DEFAULT_OUTPUT_FOLDER):
        print("Error: --limit with the default output folder would overwrite the "
              "real libraries with a partial run. Pass --output-folder or --dry-run.")
        return 1

    print(f"Input:   {args.input}")
    print(f"Output:  {args.output_folder}"
          + ("  (dry run: nothing will be written)" if args.dry_run else ""))
    print(f"Policy:  standardisation v{STANDARDISATION_POLICY_VERSION} "
          f"({policy_fingerprint()}), selection v{SELECTION_POLICY_VERSION}")
    print(f"         MAX_BLOCK_MW={MAX_BLOCK_MW} "
          f"MIN_BLOCK_HEAVY_ATOMS={MIN_BLOCK_HEAVY_ATOMS} "
          f"HETEROARYL_SCOPE={HETEROARYL_SCOPE}")
    print(f"         elements: {', '.join(sorted(ALLOWED_ELEMENTS))}")

    already = sorted(EXTENDED_BLOCK_ELEMENTS & set(ALLOWED_ELEMENTS))
    genuinely_new = sorted(EXTENDED_BLOCK_ELEMENTS - set(ALLOWED_ELEMENTS))
    if EXTENDED_BLOCK_ELEMENTS:
        print("\n" + "!" * 70)
        print("ELEMENT GATE WIDENED for this process only.")
        print(f"  extended by: {', '.join(genuinely_new) or '(nothing new)'}")
        if already:
            print(f"  already permitted by config, no extension needed: "
                  f"{', '.join(already)}")
        print("  These are synthon elements. MMFF94 cannot parameterise them, so")
        print("  any PRODUCT that retains one will be refused by the analysis")
        print("  routes. The coupling must consume it.")
        print("!" * 70)
    apply_extended_elements()

    print(f"\nWorkers: {args.jobs}")

    if not args.dry_run:
        os.makedirs(args.output_folder, exist_ok=True)
        for stale in RETIRED_CLASS_FILES:
            stale_path = os.path.join(args.output_folder, stale)
            if os.path.exists(stale_path):
                os.remove(stale_path)
                print(f"  removed retired class file: {stale}")
                print(f"  NOTE: if cartograph/data/building_blocks.json still "
                      f"references {stale}, update it -- the loader will fail "
                      f"on a missing file.")

    handles, writers = {}, {}
    if not args.dry_run:
        for name in BUILDING_BLOCKS:
            path = os.path.join(args.output_folder, f"{name}.csv")
            handle = open(path, "w", newline="", encoding="utf-8")
            writer = csv.writer(handle)
            writer.writerow(OUTPUT_COLUMNS)
            handles[name] = handle
            writers[name] = writer

    report_path = args.report or os.path.join(
        args.output_folder, "classification_report.csv")
    report_handle = report_writer = None
    if not args.dry_run:
        report_handle = open(report_path, "w", newline="", encoding="utf-8")
        report_writer = csv.writer(report_handle)
        report_writer.writerow(["index", "name", "original_smiles", "smiles",
                                "classes", "status", "warnings",
                                "extended_elements", "detail"])

    statuses = collections.Counter()
    warning_counts = collections.Counter()
    class_counts = collections.Counter()
    duplicate_counts = collections.Counter()
    extended_counts = collections.Counter()
    extended_by_class = collections.defaultdict(collections.Counter)
    seen = {name: set() for name in BUILDING_BLOCKS}
    processed = 0

    rows = read_rows(args.input, limit=args.limit)

    def consume(record):
        nonlocal processed
        processed += 1
        statuses[record["status"]] += 1
        for code in record["warnings"]:
            warning_counts[code] += 1
        for symbol in record["extended"]:
            extended_counts[symbol] += 1

        written_to = []
        if record["status"] == "kept":
            for name in record["classes"]:
                if record["smiles"] in seen[name]:
                    duplicate_counts[name] += 1
                    continue
                seen[name].add(record["smiles"])
                class_counts[name] += 1
                written_to.append(name)
                for symbol in record["extended"]:
                    extended_by_class[name][symbol] += 1
                if not args.dry_run:
                    writers[name].writerow([
                        record["smiles"], record["name"],
                        record["original_smiles"], ";".join(record["classes"]),
                    ])
            if record["classes"] and not written_to:
                statuses["kept"] -= 1
                statuses["duplicate"] += 1

        if report_writer is not None:
            report_writer.writerow([
                record["index"], record["name"], record["original_smiles"],
                record["smiles"] or "", ";".join(record["classes"]),
                record["status"], ";".join(record["warnings"]),
                ";".join(record["extended"]), record["detail"],
            ])

        if processed % 100000 == 0:
            print(f"  processed {processed:,} | kept {statuses['kept']:,}")

    try:
        if args.jobs > 1:
            with multiprocessing.Pool(processes=args.jobs,
                                      initializer=_init_worker) as pool:
                for record in pool.imap(process_row, rows, chunksize=200):
                    consume(record)
        else:
            for row in rows:
                consume(process_row(row))
    finally:
        for handle in handles.values():
            handle.close()
        if report_handle is not None:
            report_handle.close()

    # ── summary ──────────────────────────────────────────────────────
    print("\n" + "=" * 70)
    print(f"Processed {processed:,} rows")
    print("=" * 70)

    print("\nOutcome:")
    for status, count in statuses.most_common():
        share = count / processed * 100 if processed else 0
        print(f"  {status:.<34} {count:>10,}  ({share:4.1f}%)")

    if warning_counts:
        print("\nStandardisation changes applied:")
        for code, count in warning_counts.most_common():
            print(f"  {code:.<34} {count:>10,}")

    print("\nBlocks per class (after deduplication):")
    for name in BUILDING_BLOCKS:
        count = class_counts.get(name, 0)
        dupes = duplicate_counts.get(name, 0)
        suffix = f"   ({dupes:,} duplicate(s) collapsed)" if dupes else ""
        print(f"  {name:.<34} {count:>10,}{suffix}")
        if extended_by_class.get(name):
            detail = ", ".join(f"{sym}={n:,}"
                               for sym, n in sorted(extended_by_class[name].items()))
            print(f"      contains extended elements: {detail}")
        if count == 0 and name in KNOWN_EMPTY_CAUSE:
            print(f"      NOTE: {KNOWN_EMPTY_CAUSE[name]}")
        elif count == 0:
            print(f"      NOTE: empty -- check the SMARTS or the input catalogue")

    if extended_counts:
        detail = ", ".join(f"{sym}={n:,}" for sym, n in sorted(extended_counts.items()))
        print(f"\nBlocks carrying an extended element: {detail}")
        print("  Every one of these must lose that element in the coupling, or the")
        print("  enumerated product will fail the analysis routes' element check.")

    if statuses.get("dummy_atom"):
        print(f"\nNOTE: {statuses['dummy_atom']:,} row(s) carry an attachment point "
              f"wildcard. This script treats the catalogue as whole reagents and "
              f"uses the ANALYSIS context, which rejects wildcards. A library of "
              f"[*]-fragments needs the FRAGMENT context instead.")

    # ── manifest ─────────────────────────────────────────────────────
    if not args.dry_run:
        manifest = {
            "input_file": os.path.basename(args.input),
            "input_sha256": file_sha256(args.input),
            "rows_read": processed,
            "row_limit": args.limit,
            "python_version": sys.version.split()[0],
            "rdkit_version": __import__("rdkit").__version__,
            "standardisation_policy_version": STANDARDISATION_POLICY_VERSION,
            "standardisation_policy_fingerprint": policy_fingerprint(),
            "allowed_elements": sorted(ALLOWED_ELEMENTS),
            "extended_block_elements": sorted(EXTENDED_BLOCK_ELEMENTS),
            "effective_elements": sorted(
                set(ALLOWED_ELEMENTS) | EXTENDED_BLOCK_ELEMENTS),
            "extended_element_counts": dict(extended_counts),
            "extended_by_class": {k: dict(v) for k, v in extended_by_class.items()},
            "selection_policy_version": SELECTION_POLICY_VERSION,
            "max_block_mw": MAX_BLOCK_MW,
            "min_block_heavy_atoms": MIN_BLOCK_HEAVY_ATOMS,
            "heteroaryl_scope": HETEROARYL_SCOPE,
            "allow_multiple_classes": ALLOW_MULTIPLE_CLASSES,
            "status_counts": dict(statuses),
            "warning_counts": dict(warning_counts),
            "class_counts": {n: class_counts.get(n, 0) for n in BUILDING_BLOCKS},
            "duplicates_collapsed": dict(duplicate_counts),
            "generated_utc": datetime.datetime.now(
                datetime.timezone.utc).isoformat(timespec="seconds"),
            "outputs": {},
        }
        for name in BUILDING_BLOCKS:
            path = os.path.join(args.output_folder, f"{name}.csv")
            if os.path.exists(path):
                manifest["outputs"][f"{name}.csv"] = file_sha256(path)

        manifest_path = os.path.join(args.output_folder,
                                     "sort_building_blocks.manifest.json")
        with open(manifest_path, "w", encoding="utf-8") as handle:
            json.dump(manifest, handle, indent=2)
        print(f"\nWrote {args.output_folder}/ "
              f"({len(BUILDING_BLOCKS)} class files, report, manifest)")

    return 0


if __name__ == "__main__":
    sys.exit(main())