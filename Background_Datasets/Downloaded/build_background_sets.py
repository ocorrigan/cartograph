"""
Build the bundled background reference datasets from their original downloads.

Each background dataset shipped with Cartograph is a 1500-compound sample. This
script is how that sample is produced: it reads an original downloaded CSV,
prepares every molecule through the application's own standardisation pipeline,
applies a small set of background-only selection filters, deduplicates, and
writes a seeded sample beside the input file together with a provenance
manifest and a per-molecule audit report.

Why it exists
-------------
The bundled datasets were not independently reproducible and their provenance
was not recorded. Anyone should be able to take the original download, run one
command, and get the same 1500 rows byte for byte, with a manifest saying which
policy versions produced them.

The one thing this script must never do
---------------------------------------
It does not standardise molecules itself. Every molecule goes through
`cartograph.standardise.standardise(smiles, ANALYSIS)` - the same call the live
PMI, UMAP, descriptor and rendering routes make. Salt stripping, metal
disconnection, normalisation, neutralisation, isotope handling, element and
valence checking and final canonicalisation all live there, are versioned
there, and must have exactly one implementation. A second copy in this script
would let the background datasets drift away from the molecules a user pastes
into the tool, which is the whole defect this closes.

What this script does own is two things the shared pipeline deliberately does
not: a dataset-specific pre-substitution for DNA-attachment placeholder atoms,
and the selection policy below - which standardised molecules are eligible to
be sampled into a reference set.

Usage (from the cartograph conda env):
    python build_background_sets.py --input-dir "Background Datasets/Downloaded"
    python build_background_sets.py --input-dir ... --dry-run
    python build_background_sets.py --input-dir ... --files kindel.csv
    python build_background_sets.py --input-dir ... --n 1500 --seed 42 --jobs 4
"""

import argparse
import collections
import datetime
import glob
import hashlib
import json
import multiprocessing
import os
import platform
import random
import sys

import pandas as pd
import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors

from cartograph import config
from cartograph.config import MAX_SMILES_LEN
from cartograph.standardise import (
    ANALYSIS,
    CHARGE_NEUTRALISED,
    DISALLOWED_ELEMENT,
    DUMMY_ATOM,
    EMPTY_AFTER_STRIP,
    FRAGMENT_SELECTED,
    INVALID_VALENCE,
    ISOTOPES_STRIPPED,
    METAL_DISCONNECTED,
    NORMALISED,
    SALT_STRIPPED,
    STANDARDISATION_POLICY_VERSION,
    TAUTOMER_CHANGED,
    UNPARSEABLE,
    policy_fingerprint,
    standardise,
)
from pmi_core import (
    MAX_PMI_HEAVY_ATOMS,
    MAX_PMI_ROT_BONDS,
    canonical_enantiomer_smiles,
)

RDLogger.DisableLog("rdApp.*")


# -- Selection policy -------------------------------------------------
# These govern WHICH standardised molecules are sampled into a reference set.
# They are not chemistry policy. The chemistry - what a molecule is turned
# into, and what is refused outright - belongs entirely to
# cartograph/config.py and cartograph/standardise.py, and nothing here may
# contradict it. A selection filter that admitted something the shared gate
# rejects, or that transformed a structure, would mean the background was
# prepared differently from a molecule a user pastes into the live tool.
#
# Bump SELECTION_POLICY_VERSION when any constant below changes; it is
# recorded in every manifest.
SELECTION_POLICY_VERSION = 1

# 600 rather than a lead-like ceiling because the DEL sets are much of the
# reason the background exists. A trisynthon DEL compound is routinely
# 400-600 Da: at 300 every row of dos_del and kindel is excluded and those
# two datasets come out empty, and ZINC22 keeps about 2% of its rows.
MAX_MW            = 600.0   # Descriptors.MolWt on the standardised molecule
MIN_HEAVY_ATOMS   = 6       # exclude trivial fragments

# Optional further narrowing of config.ALLOWED_ELEMENTS. None means accept
# whatever standardise() accepted, which is what keeps the background
# comparable with live user molecules. Setting this removes whole classes of
# compound from every plot's background: e.g. frozenset({"C","H","N","O","S"})
# would drop every halogenated compound while the tool still accepts them.
SELECTION_ELEMENTS = None

DEDUPLICATE_ENANTIOMERS = False   # report collisions, do not merge


def _assert_selection_subset(elements):
    """A narrowed selection set must be a subset of the shared element gate.

    Admitting an element the pipeline rejects is incoherent: no such molecule
    can ever reach the filter, so the constant would silently describe a
    dataset that cannot exist.
    """
    if elements is None:
        return
    extra = sorted(set(elements) - set(config.ALLOWED_ELEMENTS))
    if extra:
        raise ValueError(
            f"SELECTION_ELEMENTS contains {', '.join(extra)}, which "
            f"cartograph.config.ALLOWED_ELEMENTS does not allow. A selection "
            f"filter cannot admit an element the shared standardisation gate "
            f"rejects. Allowed: {', '.join(sorted(config.ALLOWED_ELEMENTS))}.")


_assert_selection_subset(SELECTION_ELEMENTS)


# -- Dataset-specific pre-substitution --------------------------------
# Some raw files mark the DNA attachment point with a placeholder atom rather
# than a wildcard. The placeholder is outside ALLOWED_ELEMENTS, so an
# unsubstituted row would be rejected as disallowed_element and the real
# reason would never appear in the report. Substitution therefore happens on
# the raw string, before anything else touches the molecule. The token is
# bracketed, so a literal string replacement is unambiguous.
PRE_SUBSTITUTIONS = {
    # "stem": [("[token]", "replacement"), ...]
}


# -- Selection rejection codes ----------------------------------------
# Kept distinct from the standardise() error codes so a manifest never
# conflates "this molecule is not something the tool can model" with "this
# molecule is fine but is not what a background set is made of".
ELEMENT_NOT_SELECTED = "element_not_selected"
MW_OVER_LIMIT        = "mw_over_limit"
TOO_SMALL            = "too_small"
PMI_GUARD            = "pmi_guard"
SMILES_TOO_LONG      = "smiles_too_long"

ELIGIBLE             = "eligible"
SELECTED             = "selected"
ELIGIBLE_NOT_SAMPLED = "eligible_not_sampled"
DUPLICATE            = "duplicate"

# The vocabularies, taken from standardise.py rather than retyped, so a code
# renamed there breaks the import here instead of silently emptying a manifest
# counter. The warning list is written out in full in every manifest, zeros
# included: "no salt was stripped" and "salt stripping was never looked at"
# must not look the same on the record.
STANDARDISATION_WARNINGS = (
    SALT_STRIPPED, FRAGMENT_SELECTED, METAL_DISCONNECTED, ISOTOPES_STRIPPED,
    CHARGE_NEUTRALISED, TAUTOMER_CHANGED, NORMALISED,
)
STANDARDISATION_REJECTIONS = (
    UNPARSEABLE, INVALID_VALENCE, DISALLOWED_ELEMENT, DUMMY_ATOM,
    EMPTY_AFTER_STRIP,
)
SELECTION_REJECTIONS = (
    ELEMENT_NOT_SELECTED, MW_OVER_LIMIT, TOO_SMALL, PMI_GUARD, SMILES_TOO_LONG,
)

# Recorded in transformations when a pre-substitution fired. It is a change to
# the input structure and belongs on the record alongside the pipeline's own
# warning codes.
PRE_SUBSTITUTED = "pre_substituted"

SELECTION_METHOD = ("seeded uniform sample without replacement from the "
                    "sorted deduplicated eligible pool")

SMILES_COLUMNS = ["smiles", "canonical_smiles", "SMILES", "structure", "smi"]
NAME_COLUMNS = ["name", "id", "chembl_id", "zinc_id", "nsc", "compound_id"]

OUTPUT_COLUMNS = ["smiles", "name", "original_smiles", "transformations"]

REPORT_FILENAME = "build_background_sets_report.csv"
REPORT_COLUMNS = ["file", "row_index", "name", "original_smiles",
                  "standardised_smiles", "status", "transformations", "detail"]

# The stage counters, in pipeline order, so the manifest reads as a funnel.
STAGE_KEYS = [
    "rows_read", "pre_substituted", "standardised_ok",
    "passed_element_selection", "passed_mw", "passed_min_heavy_atoms",
    "passed_pmi_guard", "passed_smiles_length",
    "unique", "eligible", "selected",
]

# The gates in the order process_row() applies them. A record remembers the
# last gate it passed, so the survivors of any one gate are the records whose
# last gate is that one or a later one.
GATE_ORDER = ["passed_element_selection", "passed_mw",
              "passed_min_heavy_atoms", "passed_pmi_guard",
              "passed_smiles_length"]


# -- Per-molecule work ------------------------------------------------
def apply_pre_substitutions(stem, smiles):
    """(substituted smiles, number of replacements made) for one raw string.

    Matched on the input file stem rather than on the content, so a placeholder
    is only ever removed from a file known to use one.
    """
    count = 0
    lowered = stem.lower()
    for key, rules in PRE_SUBSTITUTIONS.items():
        if not lowered.startswith(key.lower()):
            continue
        for token, replacement in rules:
            occurrences = smiles.count(token)
            if occurrences:
                smiles = smiles.replace(token, replacement)
                count += occurrences
    return smiles, count


def process_row(task):
    """Prepare and screen one input molecule. Returns a plain dict.

    Plain data rather than a result object, so it survives the multiprocessing
    boundary intact.
    """
    stem, row_index, name, raw = task

    record = {
        "file": stem + ".csv",
        "row_index": row_index,
        "name": name,
        "original_smiles": raw,
        "standardised_smiles": "",
        "status": ELIGIBLE,
        "transformations": "",
        "detail": "",
        "pre_substituted": False,
        "substitutions": 0,
        "warning_codes": [],
        "mmff_ok": None,
        "enantiomer_key": None,
        "stage": None,
    }

    # 1-2. the raw string is kept exactly as read; substitution acts on a copy.
    prepared, substitutions = apply_pre_substitutions(stem, raw)
    record["substitutions"] = substitutions
    record["pre_substituted"] = substitutions > 0

    # 3. the shared pipeline. Every chemical decision is made here and nowhere
    #    else in this file.
    result = standardise(prepared, context=ANALYSIS)

    codes = [w.code for w in result.warnings]
    details = [w.detail for w in result.warnings if w.detail]
    if record["pre_substituted"]:
        codes.insert(0, PRE_SUBSTITUTED)
    record["warning_codes"] = codes
    record["transformations"] = ";".join(codes)

    if not result.ok:
        record["status"] = result.error_code or UNPARSEABLE
        record["detail"] = result.error or ""
        return record

    mol = result.mol
    record["standardised_smiles"] = result.smiles

    # 4. optional narrowing of the shared element gate
    if SELECTION_ELEMENTS is not None:
        offending = sorted({a.GetSymbol() for a in mol.GetAtoms()
                            if a.GetSymbol() not in SELECTION_ELEMENTS})
        if offending:
            record["status"] = ELEMENT_NOT_SELECTED
            record["detail"] = ", ".join(offending)
            return record
    record["stage"] = "passed_element_selection"

    # 5. molecular weight
    mw = Descriptors.MolWt(mol)
    if mw > MAX_MW:
        record["status"] = MW_OVER_LIMIT
        record["detail"] = f"MW {mw:.2f} > {MAX_MW}"
        return record
    record["stage"] = "passed_mw"

    # 6. trivial fragments
    heavy = mol.GetNumHeavyAtoms()
    if heavy < MIN_HEAVY_ATOMS:
        record["status"] = TOO_SMALL
        record["detail"] = f"{heavy} heavy atoms < {MIN_HEAVY_ATOMS}"
        return record
    record["stage"] = "passed_min_heavy_atoms"

    # 7. the live PMI guards, imported rather than restated. A row breaching
    #    these is one the tool cannot compute a shape for, so excluding it is
    #    alignment: no selected row can come back blank from
    #    precompute_datasets.py.
    rot = Descriptors.NumRotatableBonds(mol)
    if heavy > MAX_PMI_HEAVY_ATOMS or rot > MAX_PMI_ROT_BONDS:
        record["status"] = PMI_GUARD
        record["detail"] = (f"{heavy} heavy atoms (max {MAX_PMI_HEAVY_ATOMS}), "
                            f"{rot} rotatable bonds (max {MAX_PMI_ROT_BONDS})")
        return record
    record["stage"] = "passed_pmi_guard"

    # 8. the live input validator's length cap. Effectively unreachable at
    #    MW <= 300; it is here so a background row can never be one the live
    #    validator would refuse.
    if len(result.smiles) > MAX_SMILES_LEN:
        record["status"] = SMILES_TOO_LONG
        record["detail"] = f"{len(result.smiles)} characters > {MAX_SMILES_LEN}"
        return record
    record["stage"] = "passed_smiles_length"

    # 9. recorded, never filtered on: pmi_core falls back to UFF, so a
    #    molecule MMFF cannot parameterise is still one the tool handles. The
    #    parameter check needs no conformer, so none is embedded.
    try:
        record["mmff_ok"] = bool(
            AllChem.MMFFHasAllMoleculeParams(Chem.AddHs(Chem.Mol(mol))))
    except Exception:
        record["mmff_ok"] = False

    record["enantiomer_key"] = canonical_enantiomer_smiles(result.smiles)
    record["detail"] = "; ".join(details)
    return record


def _worker(task):
    return process_row(task)


# -- File handling ----------------------------------------------------
def _first_column(columns, candidates):
    """First candidate present, matched case-insensitively, in candidate order."""
    lookup = {str(c).strip().lower(): c for c in columns}
    for candidate in candidates:
        key = candidate.strip().lower()
        if key in lookup:
            return lookup[key]
    return None


def _sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _cell(value):
    return "" if value is None or pd.isna(value) else str(value)


def output_paths(path, n):
    """(csv, manifest) for an input file, both beside the input."""
    stem = os.path.splitext(path)[0]
    return f"{stem}_{n}.csv", f"{stem}_{n}.manifest.json"


def discover_inputs(input_dir):
    """Source CSVs in a directory, excluding this script's own products.

    A generated sample is identified by the manifest written beside it rather
    than by its name, so re-running over a directory that already holds
    outputs is a re-derivation and not a collision.
    """
    found = []
    for path in sorted(glob.glob(os.path.join(input_dir, "*.csv"))):
        if os.path.basename(path) == REPORT_FILENAME:
            continue
        if os.path.exists(os.path.splitext(path)[0] + ".manifest.json"):
            continue
        found.append(path)
    return found


def build_file(path, n, seed, dry_run, pool=None, jobs=1):
    """Prepare, screen, deduplicate and sample one input file.

    Returns (report_rows, summary). summary["skipped"] is set when the file has
    no usable SMILES column, which the caller turns into a non-zero exit.
    """
    name = os.path.basename(path)
    stem = os.path.splitext(name)[0]
    out_csv, out_manifest = output_paths(path, n)

    df = pd.read_csv(path)
    smiles_column = _first_column(df.columns, SMILES_COLUMNS)
    if smiles_column is None:
        print(f"  SKIP {name}: no SMILES column "
              f"(looked for {', '.join(SMILES_COLUMNS)})")
        return [], {"file": name, "skipped": True, "short": False}

    name_column = _first_column(df.columns, NAME_COLUMNS)

    tasks = []
    for row_index, row in enumerate(df.itertuples(index=False)):
        values = dict(zip(df.columns, row))
        raw = _cell(values[smiles_column])
        identifier = _cell(values[name_column]) if name_column else ""
        if not identifier:
            identifier = f"{stem}_{row_index}"
        tasks.append((stem, row_index, identifier, raw))

    # imap, not imap_unordered: results must come back in input row order or
    # the deduplication below would keep a different representative per run.
    if pool is not None and jobs > 1:
        records = list(pool.imap(_worker, tasks, chunksize=64))
    else:
        records = [process_row(task) for task in tasks]

    # Pre-substitution sanity. A row without a placeholder in a file configured
    # in PRE_SUBSTITUTIONS means the input is not the file we think it is, so
    # it is said out loud.
    substitutions = sum(r["substitutions"] for r in records)
    if any(stem.lower().startswith(k.lower()) for k in PRE_SUBSTITUTIONS):
        unsubstituted = sum(1 for r in records if not r["pre_substituted"])
        if unsubstituted:
            print(f"  WARNING {name}: {unsubstituted} of {len(records)} row(s) "
                  f"contained no pre-substitution placeholder. This file is "
                  f"configured in PRE_SUBSTITUTIONS, so every row was expected "
                  f"to carry one; check that the input is what it is thought "
                  f"to be.")

    # Deduplicate on the standardised SMILES, first occurrence in input row
    # order wins, so which representative survives does not depend on sorting.
    seen = set()
    pool_rows = []
    duplicates = 0
    for record in records:
        if record["status"] != ELIGIBLE:
            continue
        key = record["standardised_smiles"]
        if key in seen:
            record["status"] = DUPLICATE
            duplicates += 1
            continue
        seen.add(key)
        pool_rows.append(record)

    # Enantiomer collisions are reported, not merged: those rows give identical
    # NPR coordinates downstream, and that is better known now than discovered
    # in a plot later.
    keys = collections.Counter(r["enantiomer_key"] for r in pool_rows
                               if r["enantiomer_key"])
    enantiomer_collisions = sum(c - 1 for c in keys.values() if c > 1)
    if DEDUPLICATE_ENANTIOMERS and enantiomer_collisions:
        kept, merged = [], set()
        for record in pool_rows:
            key = record["enantiomer_key"]
            if key is not None and key in merged:
                record["status"] = DUPLICATE
                duplicates += 1
                continue
            if key is not None:
                merged.add(key)
            kept.append(record)
        pool_rows = kept

    # Sort before sampling so the selection depends on the content of the pool
    # and not on the order the rows happened to arrive in.
    pool_rows.sort(key=lambda r: r["standardised_smiles"])

    short = len(pool_rows) < n
    if short:
        chosen = list(pool_rows)
        print(f"  WARNING {name}: only {len(pool_rows)} eligible molecule(s) "
              f"for a requested sample of {n} - short by {n - len(pool_rows)}. "
              f"Writing every eligible row. No filter was relaxed to reach {n}.")
    else:
        chosen = random.Random(seed).sample(pool_rows, n)
    chosen.sort(key=lambda r: r["standardised_smiles"])

    chosen_ids = {id(r) for r in chosen}
    for record in pool_rows:
        record["status"] = (SELECTED if id(record) in chosen_ids
                            else ELIGIBLE_NOT_SAMPLED)

    counts = _stage_counts(records, len(pool_rows), len(chosen))
    rejections = _rejection_counts(records)
    warnings = _warning_counts(records)

    manifest = {
        "input_file": name,
        "input_sha256": _sha256(path),
        "generated_utc": datetime.datetime.now(
            datetime.timezone.utc).isoformat().replace("+00:00", "Z"),
        "generator": os.path.basename(__file__),
        "rdkit_version": rdkit.__version__,
        "python_version": platform.python_version(),
        "standardisation_policy_version": STANDARDISATION_POLICY_VERSION,
        "standardisation_policy_fingerprint": policy_fingerprint(),
        "selection_policy_version": SELECTION_POLICY_VERSION,
        "selection_policy": {
            "MAX_MW": MAX_MW,
            "MIN_HEAVY_ATOMS": MIN_HEAVY_ATOMS,
            "SELECTION_ELEMENTS": (None if SELECTION_ELEMENTS is None
                                   else sorted(SELECTION_ELEMENTS)),
            "DEDUPLICATE_ENANTIOMERS": DEDUPLICATE_ENANTIOMERS,
            "MAX_SMILES_LEN": MAX_SMILES_LEN,
        },
        "max_pmi_heavy_atoms": MAX_PMI_HEAVY_ATOMS,
        "max_pmi_rot_bonds": MAX_PMI_ROT_BONDS,
        "pre_substitutions": [list(rule) for key, rules
                              in sorted(PRE_SUBSTITUTIONS.items())
                              if stem.lower().startswith(key.lower())
                              for rule in rules],
        "pre_substitutions_applied": substitutions,
        "requested_n": n,
        "seed": seed,
        "selection_method": SELECTION_METHOD,
        "counts": counts,
        "duplicates_removed": duplicates,
        "rejections": rejections,
        "warnings": warnings,
        "mmff_unparameterisable_selected": sum(
            1 for r in chosen if r["mmff_ok"] is False),
        "enantiomer_collisions": enantiomer_collisions,
        "short_of_requested_n": short,
        "output_file": os.path.basename(out_csv),
        "output_sha256": None,
        "dry_run": bool(dry_run),
        # Source, citation and licence are not recorded here: the code cannot
        # know them, and they are documented in Background_Datasets/LICENSE.md.
    }

    if not dry_run:
        out_frame = pd.DataFrame(
            [{"smiles": r["standardised_smiles"],
              "name": r["name"],
              "original_smiles": r["original_smiles"],
              "transformations": r["transformations"]} for r in chosen],
            columns=OUTPUT_COLUMNS)
        out_frame.to_csv(out_csv, index=False, lineterminator="\n")
        manifest["output_sha256"] = _sha256(out_csv)
        with open(out_manifest, "w", encoding="utf-8", newline="\n") as handle:
            json.dump(manifest, handle, indent=2, sort_keys=True)
            handle.write("\n")

    report_rows = [{key: record[key] for key in REPORT_COLUMNS}
                   for record in records]

    summary = {
        "file": name,
        "skipped": False,
        "short": short,
        "counts": counts,
        "duplicates": duplicates,
        "rejections": rejections,
        "warnings": warnings,
        "enantiomer_collisions": enantiomer_collisions,
        "mmff_unparameterisable": manifest["mmff_unparameterisable_selected"],
        "manifest": manifest,
        "output_csv": out_csv,
    }
    return report_rows, summary


def _stage_counts(records, unique, selected):
    """The funnel: how many rows survived each stage, in pipeline order."""
    reached = collections.Counter(r["stage"] for r in records if r["stage"])
    counts = collections.OrderedDict((key, 0) for key in STAGE_KEYS)
    counts["rows_read"] = len(records)
    counts["pre_substituted"] = sum(1 for r in records if r["pre_substituted"])
    counts["standardised_ok"] = sum(1 for r in records
                                    if r["standardised_smiles"])
    for position, key in enumerate(GATE_ORDER):
        counts[key] = sum(reached[later] for later in GATE_ORDER[position:])
    counts["unique"] = unique
    counts["eligible"] = unique
    counts["selected"] = selected
    return dict(counts)


def _rejection_counts(records):
    """Rejections split by who made the decision.

    "This molecule is not something the tool can model" and "this molecule is
    fine but is not what a background set is made of" are different statements
    about a dataset, and a single flat tally would blur them.
    """
    tallies = collections.Counter(
        r["status"] for r in records
        if r["status"] not in (SELECTED, ELIGIBLE_NOT_SAMPLED, DUPLICATE,
                               ELIGIBLE))
    standardisation = {code: tallies.get(code, 0)
                       for code in sorted(STANDARDISATION_REJECTIONS)}
    selection = {code: tallies.get(code, 0)
                 for code in sorted(SELECTION_REJECTIONS)}
    other = {code: count for code, count in sorted(tallies.items())
             if code not in standardisation and code not in selection}
    out = {"standardisation": standardisation, "selection": selection}
    if other:
        out["other"] = other
    return out


def _warning_counts(records):
    """Every transformation the pipeline applied, by code.

    The seven headline codes are always present, zero included, so a manifest
    states the salt-stripped, isotope-stripped and neutralised counts rather
    than leaving them to be inferred from an absent key.
    """
    tallies = collections.Counter(
        code for r in records for code in r["warning_codes"])
    out = {code: tallies.get(code, 0) for code in STANDARDISATION_WARNINGS}
    for code, count in sorted(tallies.items()):
        out.setdefault(code, count)
    return dict(sorted(out.items()))


# -- Reporting --------------------------------------------------------
def _print_summary(summary):
    counts = summary["counts"]
    print(f"  {summary['file']}: {counts['rows_read']} read"
          f" -> {counts['standardised_ok']} standardised"
          f" -> {counts['passed_smiles_length']} passed selection"
          f" -> {counts['eligible']} eligible"
          f" -> {counts['selected']} written")
    if summary["duplicates"]:
        print(f"      duplicates removed: {summary['duplicates']}")
    if summary["enantiomer_collisions"]:
        print(f"      enantiomer collisions in the eligible pool: "
              f"{summary['enantiomer_collisions']} "
              f"(reported only; these give identical NPR coordinates)")
    if summary["mmff_unparameterisable"]:
        print(f"      selected rows MMFF cannot parameterise: "
              f"{summary['mmff_unparameterisable']} "
              f"(UFF fallback; not excluded)")
    for origin, tallies in sorted(summary["rejections"].items()):
        for code, count in sorted(tallies.items()):
            if count:
                print(f"      rejected ({origin}) {code}: {count}")
    for code, count in sorted(summary["warnings"].items()):
        if count:
            print(f"      transformed {code}: {count}")


# -- CLI --------------------------------------------------------------
def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input-dir", required=True,
                        help="directory holding the original downloaded CSVs")
    parser.add_argument("--files", nargs="+", metavar="NAME",
                        help="process only these files from --input-dir")
    parser.add_argument("--n", type=int, default=1500,
                        help="molecules to sample per dataset (default 1500)")
    parser.add_argument("--seed", type=int, default=42,
                        help="sampling seed (default 42)")
    parser.add_argument("--jobs", type=int, default=1,
                        help="worker processes (default 1)")
    parser.add_argument("--dry-run", action="store_true",
                        help="compute and report everything, write nothing")
    args = parser.parse_args(argv)

    input_dir = args.input_dir
    if not os.path.isdir(input_dir):
        print(f"ERROR: no such directory: {input_dir}")
        return 1
    if args.n < 1:
        print("ERROR: --n must be at least 1")
        return 1

    discovered = discover_inputs(input_dir)
    if args.files:
        selected = []
        for filename in args.files:
            path = os.path.join(input_dir, os.path.basename(filename))
            if not os.path.isfile(path):
                print(f"ERROR: no such file in {input_dir}: {filename}")
                return 1
            selected.append(path)
    else:
        selected = discovered

    if not selected:
        print(f"No source CSV files found in '{input_dir}'")
        return 1

    # Hard guard, before any work: a computed output must never be one of the
    # files being read. Overwriting an original download is unrecoverable.
    def norm(candidate):
        return os.path.normcase(os.path.abspath(candidate))

    inputs = {norm(p) for p in discovered} | {norm(p) for p in selected}
    for path in selected:
        out_csv, _ = output_paths(path, args.n)
        if norm(out_csv) in inputs:
            print(f"ERROR: the output for {os.path.basename(path)} would be "
                  f"{os.path.basename(out_csv)}, which is itself an input file "
                  f"in this directory. Refusing to overwrite a source dataset. "
                  f"Move or rename it, or choose a different --n.")
            return 1

    print(f"Building background sets from '{input_dir}'")
    print(f"  files:  {len(selected)}")
    print(f"  sample: n={args.n} seed={args.seed}")
    print(f"  method: {SELECTION_METHOD}")
    print(f"  policy: standardisation v{STANDARDISATION_POLICY_VERSION} "
          f"({policy_fingerprint()}), selection v{SELECTION_POLICY_VERSION}")
    if args.dry_run:
        print("  dry run: nothing will be written")

    all_rows = []
    summaries = []
    pool = None
    try:
        if args.jobs > 1:
            pool = multiprocessing.Pool(processes=args.jobs)
        for path in selected:
            print(f"Processing {os.path.basename(path)}...")
            rows, summary = build_file(path, args.n, args.seed, args.dry_run,
                                       pool=pool, jobs=args.jobs)
            all_rows.extend(rows)
            summaries.append(summary)
            if not summary["skipped"]:
                _print_summary(summary)
    finally:
        if pool is not None:
            pool.close()
            pool.join()

    report_path = os.path.join(input_dir, REPORT_FILENAME)
    if all_rows and not args.dry_run:
        pd.DataFrame(all_rows, columns=REPORT_COLUMNS).to_csv(
            report_path, index=False, lineterminator="\n")
        print(f"\nPer-molecule report written to {report_path}")

    processed = [s for s in summaries if not s["skipped"]]
    skipped = [s for s in summaries if s["skipped"]]
    shorts = [s for s in processed if s["short"]]

    print("\nOverall:")
    print(f"  files processed: {len(processed)}"
          + (f", skipped: {len(skipped)}" if skipped else ""))
    print(f"  molecules read:    "
          f"{sum(s['counts']['rows_read'] for s in processed)}")
    print(f"  molecules written: "
          f"{sum(s['counts']['selected'] for s in processed)}")
    for summary in shorts:
        print(f"  WARNING short file: {summary['file']} wrote "
              f"{summary['counts']['selected']} of {args.n}")

    return 1 if (skipped or shorts) else 0


if __name__ == "__main__":
    sys.exit(main())
