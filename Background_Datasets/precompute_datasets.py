"""
Precompute the PMI, properties and UMAP trio the application loads at startup.

For every `<stem>.csv` in the data directory holding a `smiles` column this
writes the three files cartograph/datasets.py discovers and loads:

    <stem>_pmi.csv     smiles, name, NPR1, NPR2
    <stem>_props.csv   smiles, name, then the ten PROP_COLUMNS in order
    <stem>_umap.csv    smiles, name, umap1, umap2

Shape selects the molecules, and the other two follow
------------------------------------------------------
The input files are deliberately larger than the datasets shipped with the
application - 1500 rows to land 1000 - because conformer generation is the one
step that legitimately refuses a molecule: past the heavy-atom or rotatable-bond
guard, unparseable, no force field, no embedding. Rather than carry those rows
forward as blanks, the run is ordered so that shape decides the membership:

  1. conformer_pmi() runs over every row of the input.
  2. Rows without NPR coordinates are dropped.
  3. Of the survivors, those that also yield properties and a fingerprint are
     kept, and the first --target of them (1000 by default, in input order)
     become the dataset.
  4. Properties and the UMAP fit are computed for exactly that selection.

So all three files hold the same molecules, in the same order, and every row of
every file carries a plottable value. No downstream dropna changes a length,
and the three files can still be joined by position. If fewer than --target
molecules survive the run says so loudly and writes what it has; it never pads
the shortfall from elsewhere in the input.

Selection is by input order, not by sampling, so the same input file always
yields the same 1000 molecules.

An input is therefore named for the rows it holds and its trio for the rows
that survived. --rename 1500=1000 spans that gap: chembl_approved_drugs_1500.csv
writes chembl_approved_drugs_1000_pmi.csv and its two siblings, which is the
key cartograph/datasets.py already carries a label for. Only output names are
rewritten; no input file is touched.

Every number comes from the function the live routes call
---------------------------------------------------------
conformer_pmi() for shape, calculate_properties() for descriptors and
calculate_molecular_fingerprint() for the embedding input. None of the
protocol is reimplemented here: this script embeds no conformer of its own,
builds no fingerprint of its own and does no descriptor arithmetic. A
background dataset has to be measured by the same code as a molecule a user
submits, or the two are not comparable and the plot that puts them on one axis
is meaningless. This script owns discovery, the name column, failure
bookkeeping, writing and provenance - nothing scientific.

What umap1 and umap2 are, and what they are not
-----------------------------------------------
The coordinates written here come from a UMAP fit over the BACKGROUND ALONE.
/dataset_umap/{key} serves them, and they are correct for the background-only
view.

The joint route ignores them completely. It refits the background together
with the user's cycle molecules in a single fit_transform, because two
independent UMAP fits do not share a coordinate space: the axes are not
comparable, and overlaying stored background coordinates onto joint-fit cycle
points would produce a plot that looks entirely plausible and means nothing.
If you are ever tempted to save a fit here and reuse it there, that is why it
is not done.

UMAP output is also not stable across umap-learn versions even at
random_state=42 - the algorithm's internals change between releases. The
version that produced a file is therefore recorded in its manifest, and a
background regenerated under a different version should be regenerated in
full rather than in part.

Usage (from the cartograph conda env):
    python precompute_datasets.py
    python precompute_datasets.py --files chembl_approved_drugs_1500.csv
    python precompute_datasets.py --rename 1500=1000
    python precompute_datasets.py --target 500
    python precompute_datasets.py --target 0            # keep every survivor
    python precompute_datasets.py --only props umap
    python precompute_datasets.py --skip-existing
    python precompute_datasets.py --limit 20 --suffix _smoke
    python precompute_datasets.py --require-complete
    python precompute_datasets.py --pmi-variants
    python precompute_datasets.py --pmi-variants --limit 20 --out-dir scratch/pmi_variants_smoke

PMI method variants (--pmi-variants)
------------------------------------
The app offers four PMI methods: 10 or 30 conformers, scored by the
lowest-energy conformer or by the unweighted ensemble mean. The published
background, {stem}_pmi.csv, is c30_lowest and never changes. --pmi-variants
writes the other three beside it, under suffixes the *_pmi.csv discovery glob
does not match, exactly as the UMAP layouts do:

    <stem>_pmi_c30_mean.csv     smiles, name, NPR1, NPR2,
                                NPR1_sd, NPR2_sd, n_conformers_averaged
    <stem>_pmi_c10_lowest.csv   smiles, name, NPR1, NPR2
    <stem>_pmi_c10_mean.csv     as c30_mean
    <stem>_pmi_variants.manifest.json

The molecule set and its order come from the existing {stem}_pmi.csv, through
load_selection(); nothing is re-selected, and props and UMAP are not touched.
A molecule that fails under a variant keeps its row with empty NPR values, so
every variant stays aligned with the base file row for row.

Before anything is written for a stem, the 30-conformer lowest-energy result
is recomputed and compared with {stem}_pmi.csv, row by row, exactly, at 4 dp.
Conformer generation is only reproducible within one RDKit build, so a
mismatch means this environment is not the one that produced the published
file. That stem then gets no output at all, the first differing rows are
reported, and the run exits non-zero once every stem has been attempted.
"""

import argparse
import collections
import datetime
import functools
import glob
import hashlib
import json
import multiprocessing
import os
import platform
import re
import sys
import time

import numpy as np
import pandas as pd
import rdkit
import umap
from rdkit import RDLogger

# This script lives beside the datasets it writes, one directory below the
# project root, and the functions it must call rather than reimplement live at
# that root. Running a script puts its own directory on the import path, not
# the working directory, so the root is added explicitly - otherwise the
# imports below resolve only when PYTHONPATH happens to carry it. The data
# directory defaults to this script's own folder, so it runs from anywhere.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from cartograph.config import (                                   # noqa: E402
    FP_BITS,
    FP_RADIUS,
    MIN_UMAP_POINTS,
    UMAP_PARAMS,
    UMAP_NEIGHBOUR_OPTIONS,
)
from cartograph.datasets import PROP_COLUMNS                  # noqa: E402
from cartograph.descriptors import calculate_properties       # noqa: E402
from cartograph.embedding import calculate_molecular_fingerprint  # noqa: E402
from cartograph.standardise import (                          # noqa: E402
    STANDARDISATION_POLICY_VERSION,
    policy_fingerprint,
)
from pmi_core import (                                        # noqa: E402
    PMI_MINIMISE_MAX_ITERS,
    PMI_NUM_CONFS,
    PMI_SEED,
    PmiStatus,
    conformer_pmi,
)

RDLogger.DisableLog("rdApp.*")


PARTS = ("pmi", "props", "umap")

# Suffixes of files this script produces, so a rerun never treats its own
# output as an input.
OUTPUT_SUFFIXES = tuple(f"_{part}.csv" for part in PARTS)

# Variant outputs: the UMAP layouts (_umap_n{N}) and the PMI methods
# (_pmi_c{N}_{aggregate}). Their suffixes are chosen so the app's discovery
# globs do not match them, which also means OUTPUT_SUFFIXES does not, so they
# are recognised by pattern instead.
VARIANT_OUTPUT = re.compile(r"_(umap_n\d+|pmi_c\d+_[a-z]+)\.csv$")

# Other CSVs that live in the data directory but are not datasets.
EXCLUDED_NAMES = ("build_background_sets_report.csv",)

PROGRESS_EVERY = 200

# How many complete molecules a dataset should end up with. Not a protocol
# constant - it is the size of the shipped background, and --target overrides
# it. The inputs carry 1500 rows so that this many survive conformer
# generation.
DEFAULT_TARGET_ROWS = 1000

# The PMI method variants --pmi-variants writes: (method id, conformers,
# aggregate). c30_lowest is the published protocol and is the existing
# {stem}_pmi.csv itself, so it is the reproducibility gate, not an output.
PMI_BASE_METHOD = "c30_lowest"
PMI_VARIANTS = (
    ("c30_mean", 30, "mean"),
    ("c10_lowest", 10, "lowest"),
    ("c10_mean", 10, "mean"),
)
# Conformer counts to run, the gate's own count first so a failing stem
# costs one run, not two. Each run yields both aggregates.
PMI_VARIANT_CONFS = (PMI_NUM_CONFS, 10)
# NPR values are written at 4 dp, so the gate compares at 4 dp.
PMI_GATE_DECIMALS = 4
PMI_GATE_REPORT_ROWS = 10


# ── Workers ──────────────────────────────────────────────────────────
# Plain dicts cross the multiprocessing boundary; PmiResult would not.
def _pmi_worker(smiles):
    return conformer_pmi(smiles).as_dict()


def _pmi_variant_worker(smiles, num_confs):
    return conformer_pmi(smiles, num_confs=num_confs, seed=PMI_SEED).as_dict()


def _props_worker(smiles):
    return calculate_properties(smiles)


# ── Discovery ────────────────────────────────────────────────────────
def is_input_csv(path):
    """True for a dataset source file, false for anything this script writes."""
    name = os.path.basename(path)
    if name in EXCLUDED_NAMES:
        return False
    if "_manifest" in name:
        return False
    if VARIANT_OUTPUT.search(name):
        return False
    return not name.endswith(OUTPUT_SUFFIXES)


def discover_inputs(data_dir):
    """(path, rows) for every CSV in `data_dir` that carries a smiles column."""
    found = []
    for path in sorted(glob.glob(os.path.join(data_dir, "*.csv"))):
        if not is_input_csv(path):
            continue
        try:
            columns = pd.read_csv(path, nrows=0).columns
        except Exception as exc:
            print(f"  skipping {os.path.basename(path)}: unreadable ({exc})")
            continue
        if "smiles" not in columns:
            continue
        found.append(path)
    return found


def _row_count(path):
    try:
        return len(pd.read_csv(path, usecols=["smiles"]))
    except Exception:
        try:
            return len(pd.read_csv(path))
        except Exception:
            return -1


def _sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


# ── Alignment ────────────────────────────────────────────────────────
def assert_aligned(frame, smiles, names, label):
    """One row per selected molecule, in selection order, same smiles and name.

    This guards against a frame quietly losing its correspondence to the
    selection - a dropna, a sort, a reset_index - so that row 400 of the PMI
    file and row 400 of the properties file describe different molecules.
    Nothing downstream could detect that, so it is checked here, on every
    frame, before it is written.
    """
    if len(frame) != len(smiles):
        raise AssertionError(
            f"{label}: {len(frame)} rows for {len(smiles)} selected molecules")
    if list(frame["smiles"]) != list(smiles):
        raise AssertionError(f"{label}: smiles column does not match the input")
    if list(frame["name"]) != list(names):
        raise AssertionError(f"{label}: name column does not match the input")


def assert_frames_agree(frames):
    """Cross-check every frame produced in this run against every other."""
    labels = sorted(frames)
    for left, right in zip(labels, labels[1:]):
        one, two = frames[left], frames[right]
        if len(one) != len(two):
            raise AssertionError(
                f"{left} has {len(one)} rows, {right} has {len(two)}")
        if list(one["smiles"]) != list(two["smiles"]):
            raise AssertionError(f"{left} and {right} disagree on smiles")
        if list(one["name"]) != list(two["name"]):
            raise AssertionError(f"{left} and {right} disagree on name")


# ── PMI ──────────────────────────────────────────────────────────────
def compute_pmi(smiles_list, names, label, pool):
    """The shape protocol, unaltered, one row per input molecule.

    Every input row is measured and every row comes back, failures included
    with empty NPR values. This frame is the raw result, not an output file:
    select_complete() decides which of these rows become the dataset, and only
    the selected rows are ever written.
    """
    total = len(smiles_list)
    npr1_vals, npr2_vals = [], []
    statuses = collections.Counter()
    force_fields = collections.Counter()
    done = 0

    for result in pool.imap(_pmi_worker, smiles_list, chunksize=4):
        npr1_vals.append(result["npr1"])
        npr2_vals.append(result["npr2"])
        statuses[result["status"]] += 1
        if result["force_field"]:
            force_fields[result["force_field"]] += 1
        done += 1
        if done % PROGRESS_EVERY == 0 or done == total:
            # Failures so far, not failures projected onto the whole file: the
            # count has to mean the same thing at 200 molecules as at the end.
            failed = (done - statuses[PmiStatus.OK]
                      - statuses[PmiStatus.NOT_CONVERGED])
            print(f"    {label}: {done}/{total} ({failed} without coordinates)")

    frame = pd.DataFrame({
        "smiles": smiles_list,
        "name": names,
        "NPR1": npr1_vals,
        "NPR2": npr2_vals,
    })
    return frame, statuses, force_fields


def print_pmi_quality(label, total, statuses, force_fields):
    """The part a bare success count hides: which force field, and how many
    results came from an ensemble in which nothing converged.
    """
    ok = statuses[PmiStatus.OK]
    unconverged = statuses[PmiStatus.NOT_CONVERGED]
    with_coords = ok + unconverged

    print(f"    {label}: {with_coords}/{total} with coordinates "
          f"({ok} converged, {unconverged} not converged)")

    for status, count in sorted(statuses.items()):
        if status in (PmiStatus.OK, PmiStatus.NOT_CONVERGED) or not count:
            continue
        print(f"        {status}: {count}")

    if force_fields:
        breakdown = ", ".join(f"{ff}={n}" for ff, n in sorted(force_fields.items()))
        print(f"        force fields: {breakdown}")

    if unconverged:
        print(f"        NOTE: {unconverged} molecule(s) produced coordinates "
              f"from an ensemble in which nothing converged within "
              f"{PMI_MINIMISE_MAX_ITERS} iterations. Their energies are upper "
              f"bounds; filter on status if that matters for your use.")


# ── Selection ────────────────────────────────────────────────────────
def has_coordinates(npr1, npr2):
    """Whether a PMI row carries two real numbers.

    Covers None from a failed calculation and NaN from a file read back off
    disk, because the selection has to mean the same thing whether the
    coordinates were just computed or reused from an existing _pmi.csv.
    """
    for value in (npr1, npr2):
        if value is None:
            return False
        try:
            number = float(value)
        except (TypeError, ValueError):
            return False
        if not np.isfinite(number):
            return False
    return True


def pmi_survivors(pmi_frame):
    """Positions in a PMI frame that produced coordinates.

    These are the candidates for the dataset. Conformer generation is the step
    that legitimately refuses a molecule, so it is the step that decides
    membership; properties and fingerprints then only ever remove a stray.
    """
    return [position for position in range(len(pmi_frame))
            if has_coordinates(pmi_frame["NPR1"][position],
                               pmi_frame["NPR2"][position])]


def complete_rows(props_frame, fingerprints):
    """Positions among the candidates that also measured properties and a
    fingerprint, plus a count of why the others were dropped.

    A molecule that clears conformer generation and then fails here is rare,
    but it must still be excluded from all three files rather than from one:
    the trio is joined by position, so a row dropped from one file and kept in
    another is worse than a row dropped from all of them.
    """
    keep, reasons = [], collections.Counter()
    for position in range(len(props_frame)):
        if props_frame[PROP_COLUMNS[0]][position] is None:
            reasons["no_properties"] += 1
            continue
        if fingerprints[position] is None:
            reasons["no_fingerprint"] += 1
            continue
        keep.append(position)
    return keep, reasons


def take_target(complete, target, label):
    """The first `target` complete molecules, in input order.

    First-N and not a random sample, so that rerunning the script over an
    unchanged input file reproduces the same dataset exactly. `target` of 0
    means keep every survivor.
    """
    if not target or len(complete) <= target:
        if target and len(complete) < target:
            print(f"    WARNING {label}: only {len(complete)} molecule(s) "
                  f"came through complete, short of the {target} asked for. "
                  f"Writing what there is - add rows to the input file if the "
                  f"full count matters.")
        return list(complete)
    return list(complete[:target])


def fingerprint_all(smiles_list):
    """One fingerprint per molecule, None where it could not be built."""
    return [calculate_molecular_fingerprint(smiles) for smiles in smiles_list]


# ── Properties ───────────────────────────────────────────────────────
def compute_props(smiles_list, names, label, pool):
    """The ten descriptors, written through exactly as calculate_properties
    returns them - same order, same rounding, nothing added or dropped."""
    total = len(smiles_list)
    columns = {column: [] for column in PROP_COLUMNS}
    failures = 0
    done = 0

    for result in pool.imap(_props_worker, smiles_list, chunksize=4):
        for column in PROP_COLUMNS:
            columns[column].append(result[column])
        if result[PROP_COLUMNS[0]] is None:
            failures += 1
        done += 1
        if done % PROGRESS_EVERY == 0 or done == total:
            print(f"    {label}: {done}/{total} ({failures} failed)")

    frame = pd.DataFrame({"smiles": smiles_list, "name": names, **columns},
                         columns=["smiles", "name"] + list(PROP_COLUMNS))
    return frame, failures


# ── UMAP ─────────────────────────────────────────────────────────────
def compute_umap(smiles_list, names, fingerprints, label,
                 n_neighbors=UMAP_PARAMS["n_neighbors"]):
    """Fit the selected molecules on their own, one coordinate pair per row.

    Takes the fingerprints already built for the selection rather than
    rebuilding them, so the molecules that are embedded are exactly the
    molecules the other two files describe. Every fingerprint here is real -
    an unfingerprintable molecule was excluded from the dataset upstream -
    so no row comes back with empty coordinates.

    n_neighbors selects the neighbourhood size. The default is the published
    setting and produces the {stem}_umap.csv the app loads by default; the
    other values in UMAP_NEIGHBOUR_OPTIONS produce the alternative layouts
    the UMAP page offers. Everything else about the fit is unchanged, so the
    variants embed the same molecules in the same order.

    Returns the frame, or None when too few molecules survive to make an
    embedding meaningful.
    """
    if any(fingerprint is None for fingerprint in fingerprints):
        raise AssertionError(
            f"{label}: an unfingerprintable molecule reached the UMAP fit; "
            f"the selection should already have removed it")

    if len(fingerprints) < MIN_UMAP_POINTS:
        print(f"    ERROR {label}: only {len(fingerprints)} molecule(s) "
              f"produced a fingerprint, below the MIN_UMAP_POINTS floor of "
              f"{MIN_UMAP_POINTS}. An embedding of this few points is not "
              f"meaningful, so no file is written.")
        return None

    # The clamp the live joint route applies, for the same reason: UMAP cannot
    # ask for more neighbours than there are other points.
    params = dict(UMAP_PARAMS)
    params["n_neighbors"] = min(n_neighbors, len(fingerprints) - 1)

    print(f"    {label}: fitting {len(fingerprints)} fingerprints "
          f"(n_neighbors={params['n_neighbors']}, metric={params['metric']})")
    coordinates = umap.UMAP(**params).fit_transform(np.array(fingerprints))

    frame = pd.DataFrame({
        "smiles": smiles_list,
        "name": names,
        "umap1": [float(pair[0]) for pair in coordinates],
        "umap2": [float(pair[1]) for pair in coordinates],
    })
    return frame


# ── Writing ──────────────────────────────────────────────────────────
def write_frame(frame, path):
    frame.to_csv(path, index=False, lineterminator="\n")
    print(f"    wrote {os.path.basename(path)} ({len(frame)} rows)")


def existing_is_usable(path, expected_rows, label):
    """For --skip-existing: the file is there, but is it the right length?"""
    rows = _row_count(path)
    if rows != expected_rows:
        print(f"    WARNING {label}: existing {os.path.basename(path)} has "
              f"{rows} rows but the selection has {expected_rows}. It is stale "
              f"or was written from a different input. Leaving it alone; rerun "
              f"without --skip-existing to rebuild it.")
        return False
    print(f"    skipping {os.path.basename(path)} (exists, {rows} rows)")
    return True


def load_selection(path, label):
    """Read an existing _pmi.csv back as the selection for this run.

    Properties and UMAP are computed for whichever molecules the PMI stage
    kept, so a run that does not recompute PMI has to get that membership from
    somewhere. The file on disk is the record of it. Rows without coordinates
    are dropped on the way in, which should remove nothing: a file written by
    this script has no such rows.

    Returns the frame, or None if the file cannot serve as a selection.
    """
    try:
        frame = pd.read_csv(path)
    except Exception as exc:
        print(f"    WARNING {label}: cannot read {os.path.basename(path)} "
              f"({exc})")
        return None

    missing = [column for column in ("smiles", "name", "NPR1", "NPR2")
               if column not in frame.columns]
    if missing:
        print(f"    WARNING {label}: {os.path.basename(path)} is missing "
              f"{', '.join(missing)}; it cannot define the selection")
        return None

    frame = frame.replace([np.inf, -np.inf], np.nan)
    usable = frame.dropna(subset=["NPR1", "NPR2"]).reset_index(drop=True)
    if len(usable) != len(frame):
        print(f"    WARNING {label}: {os.path.basename(path)} holds "
              f"{len(frame) - len(usable)} row(s) without coordinates; they "
              f"take no part in the selection")
    if usable.empty:
        print(f"    WARNING {label}: {os.path.basename(path)} has no rows "
              f"with coordinates")
        return None

    usable["smiles"] = [str(value) for value in usable["smiles"]]
    usable["name"] = ["" if pd.isna(value) else str(value)
                      for value in usable["name"]]
    return usable


# ── Naming ───────────────────────────────────────────────────────────
def output_stem(stem, args):
    """The stem the trio is written under.

    An input file is named for the rows it holds and an output file for the
    rows that survived, and those are different numbers: 1500 in,
    --target out. --rename 1500=1000 spans the gap, so the input keeps an
    honest name while the trio is written under the key
    cartograph/datasets.py already knows. The substitution is textual and
    touches output names only; no input file is ever renamed.
    """
    renamed = stem
    for old, new in args.rename:
        renamed = renamed.replace(old, new)
    return renamed + args.suffix


def umap_part_name(n_neighbors):
    """The part name, and so the filename suffix, for one UMAP layout.

    The published setting keeps the bare "umap" name: {stem}_umap.csv is what
    the trio convention and cartograph/datasets.py's discovery glob expect,
    and it must not move. Everything else is a variant.
    """
    if n_neighbors == UMAP_PARAMS["n_neighbors"]:
        return "umap"
    return f"umap_n{n_neighbors}"


# ── One dataset ──────────────────────────────────────────────────────
def process_file(path, args, pool):
    """Build the requested parts of one trio. Returns a summary dict."""
    stem = os.path.splitext(os.path.basename(path))[0]
    out_stem = output_stem(stem, args)
    directory = os.path.dirname(path)

    frame = pd.read_csv(path)
    if args.limit:
        frame = frame.head(args.limit)

    smiles_list = [str(value) for value in frame["smiles"]]
    if "name" in frame.columns:
        names = ["" if pd.isna(value) else str(value) for value in frame["name"]]
        names = [value or f"{stem}_{index}" for index, value in enumerate(names)]
    else:
        names = [f"{stem}_{index}" for index in range(len(smiles_list))]

    total = len(smiles_list)
    wanted = args.target or total
    print(f"  {stem}: {total} molecules in, {wanted} wanted out")
    if out_stem != stem:
        print(f"    {stem}: writing as {out_stem}_pmi.csv and siblings")

    summary = {
        "stem": stem,
        "out_stem": out_stem,
        "input": os.path.basename(path),
        "rows": total,
        "target": args.target,
        "selected": 0,
        "parts_written": [],
        "parts_skipped": [],
        "dropped": {},
        "statuses": {},
        "force_fields": {},
        "umap_params_used": None,
        "umap_params_by_n": {},
        "error": None,
    }
    frames = {}

    def output(part):
        return os.path.join(directory, f"{out_stem}_{part}.csv")

    def stop(message):
        print(f"    ERROR {stem}: {message}")
        summary["error"] = message
        write_manifest(directory, path, out_stem, summary, args)
        return summary

    pmi_path = output("pmi")

    # -- Shape first: it decides which molecules the dataset contains.
    candidates, reused = None, False
    if os.path.exists(pmi_path) and (
            args.skip_existing or "pmi" not in args.only):
        why = ("--skip-existing" if args.skip_existing
               else "--only excludes pmi")
        print(f"    {stem}: taking the selection from the existing "
              f"{os.path.basename(pmi_path)} ({why})")
        candidates = load_selection(pmi_path, stem)
        reused = candidates is not None

    if candidates is None:
        if "pmi" not in args.only:
            print(f"    {stem}: properties and UMAP describe whichever "
                  f"molecules the PMI stage keeps, and there is no "
                  f"{os.path.basename(pmi_path)} to reuse, so conformer "
                  f"generation runs even though --only excludes it")
        pmi_frame, statuses, force_fields = compute_pmi(
            smiles_list, names, stem, pool)
        print_pmi_quality(stem, total, statuses, force_fields)
        summary["statuses"] = dict(sorted(statuses.items()))
        summary["force_fields"] = dict(sorted(force_fields.items()))

        survivors = pmi_survivors(pmi_frame)
        summary["dropped"]["no_pmi"] = total - len(survivors)
        candidates = pmi_frame.iloc[survivors].reset_index(drop=True)
        print(f"    {stem}: {len(candidates)}/{total} molecule(s) have "
              f"coordinates and go forward")

    candidate_smiles = list(candidates["smiles"])
    candidate_names = list(candidates["name"])

    # -- Properties and fingerprints for the candidates, which is what settles
    #    the last of the membership.
    props_frame, _ = compute_props(
        candidate_smiles, candidate_names, stem, pool)
    fingerprints = fingerprint_all(candidate_smiles)
    keep, reasons = complete_rows(props_frame, fingerprints)
    for reason, count in reasons.items():
        summary["dropped"][reason] = count
    if reasons:
        detail = ", ".join(f"{reason}={count}"
                           for reason, count in sorted(reasons.items()))
        print(f"    {stem}: dropped after the shape stage: {detail}")

    selected = take_target(keep, args.target, stem)
    summary["selected"] = len(selected)

    if reused and len(selected) != len(candidates):
        return stop(
            f"the existing {os.path.basename(pmi_path)} holds "
            f"{len(candidates)} molecule(s) but only {len(selected)} belong in "
            f"this run's selection. Writing properties or UMAP for a different "
            f"set of molecules would break the row-for-row correspondence "
            f"between the three files. Rerun without --skip-existing, and with "
            f"pmi in --only, to rebuild the trio together.")

    if not selected:
        return stop("no molecule produced a complete result")

    smiles_out = [candidate_smiles[position] for position in selected]
    names_out = [candidate_names[position] for position in selected]
    print(f"    {stem}: {len(smiles_out)} molecule(s) selected "
          f"from {total} input row(s)")

    # -- PMI
    if "pmi" in args.only:
        if reused:
            summary["parts_skipped"].append("pmi")
        else:
            pmi_out = candidates.iloc[selected][
                ["smiles", "name", "NPR1", "NPR2"]].reset_index(drop=True)
            assert_aligned(pmi_out, smiles_out, names_out, f"{out_stem}_pmi")
            write_frame(pmi_out, pmi_path)
            frames["pmi"] = pmi_out
            summary["parts_written"].append("pmi")

    # -- Properties
    if "props" in args.only:
        path_out = output("props")
        if args.skip_existing and os.path.exists(path_out) \
                and existing_is_usable(path_out, len(selected), stem):
            summary["parts_skipped"].append("props")
        else:
            props_out = props_frame.iloc[selected].reset_index(drop=True)
            assert_aligned(props_out, smiles_out, names_out,
                           f"{out_stem}_props")
            write_frame(props_out, path_out)
            frames["props"] = props_out
            summary["parts_written"].append("props")

    # -- UMAP
    # One file per requested neighbourhood size, all from the same `selected`
    # molecules and the same fingerprints. The default keeps the plain
    # {stem}_umap.csv name and the trio convention; the others take the
    # _umap_n{N} suffix, which the app's dataset discovery deliberately does
    # not match. Every frame goes through assert_aligned and then
    # assert_frames_agree, so a variant can only ever describe exactly the
    # molecules its siblings do.
    if "umap" in args.only:
        for n_neighbors in args.umap_neighbours:
            part = umap_part_name(n_neighbors)
            path_out = output(part)
            if args.skip_existing and os.path.exists(path_out) \
                    and existing_is_usable(path_out, len(selected), stem):
                summary["parts_skipped"].append(part)
                continue

            umap_frame = compute_umap(
                smiles_out, names_out,
                [fingerprints[position] for position in selected], stem,
                n_neighbors=n_neighbors)
            if umap_frame is None:
                summary["error"] = (
                    f"fewer than MIN_UMAP_POINTS ({MIN_UMAP_POINTS}) "
                    f"fingerprintable molecules")
                break

            assert_aligned(umap_frame, smiles_out, names_out,
                           f"{out_stem}_{part}")
            write_frame(umap_frame, path_out)
            frames[part] = umap_frame
            summary["parts_written"].append(part)
            params = dict(UMAP_PARAMS)
            params["n_neighbors"] = min(n_neighbors, len(selected) - 1)
            # Keyed by requested N for the variants; the bare key keeps its
            # old meaning — the published n=15 fit — so an older reader of a
            # manifest still finds what it expects there.
            summary["umap_params_by_n"][str(n_neighbors)] = params
            if n_neighbors == UMAP_PARAMS["n_neighbors"]:
                summary["umap_params_used"] = params

    assert_frames_agree(frames)
    write_manifest(directory, path, out_stem, summary, args)
    return summary


# ── Provenance ───────────────────────────────────────────────────────
def write_manifest(directory, input_path, out_stem, summary, args):
    """The evidence that a trio was produced by the protocol it claims."""
    outputs = {}
    parts = list(PARTS) + [umap_part_name(n) for n in UMAP_NEIGHBOUR_OPTIONS
                           if n != UMAP_PARAMS["n_neighbors"]]
    for part in parts:
        path = os.path.join(directory, f"{out_stem}_{part}.csv")
        if os.path.exists(path):
            outputs[f"{out_stem}_{part}.csv"] = _sha256(path)

    manifest = {
        "input_file": os.path.basename(input_path),
        "input_sha256": _sha256(input_path),
        "rows": summary["rows"],
        "input_rows": summary["rows"],
        "target_rows": summary["target"],
        "selected_rows": summary["selected"],
        "generated_utc": datetime.datetime.now(
            datetime.timezone.utc).isoformat().replace("+00:00", "Z"),
        "generator": os.path.basename(__file__),
        "parts_written": summary["parts_written"],
        "parts_skipped": summary["parts_skipped"],
        "python_version": platform.python_version(),
        "rdkit_version": rdkit.__version__,
        "umap_learn_version": getattr(umap, "__version__", "unknown"),
        "numpy_version": np.__version__,
        "pmi_num_confs": PMI_NUM_CONFS,
        "pmi_seed": PMI_SEED,
        "fp_radius": FP_RADIUS,
        "fp_bits": FP_BITS,
        # The bare key keeps its original meaning: the published n=15 fit.
        # umap_params_by_n carries every layout this run wrote, keyed by the
        # requested n_neighbors as a string.
        "umap_params_used": summary["umap_params_used"],
        "umap_params_by_n": summary["umap_params_by_n"],
        "standardisation_policy_version": STANDARDISATION_POLICY_VERSION,
        "standardisation_policy_fingerprint": policy_fingerprint(),
        "pmi_statuses": summary["statuses"],
        "force_fields": summary["force_fields"],
        # Why input molecules did not reach the output, by cause. The three
        # files hold selected_rows molecules each; these are the rest.
        "dropped": dict(sorted(summary["dropped"].items())),
        "error": summary["error"],
        "outputs": outputs,
        "limit": args.limit,
        "rename": [f"{old}={new}" for old, new in args.rename],
        "umap_neighbours": list(args.umap_neighbours),
        "suffix": args.suffix,
    }

    path = os.path.join(directory, f"{out_stem}_precompute.manifest.json")
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        json.dump(manifest, handle, indent=2, sort_keys=True)
        handle.write("\n")


# ── PMI method variants ──────────────────────────────────────────────
def pmi_variant_name(out_stem, method):
    """The filename of one PMI method variant.

    {stem}_pmi_{method}.csv sits beside {stem}_pmi.csv but does not end in
    _pmi.csv, so cartograph/datasets.py's *_pmi.csv discovery never mistakes
    a variant for a dataset of its own - the same rule the _umap_n{N} files
    follow.
    """
    return f"{out_stem}_pmi_{method}.csv"


def compute_pmi_results(smiles_list, num_confs, label, pool):
    """conformer_pmi() at `num_confs`, one result dict per molecule, in order.

    Every molecule comes back, failures included; a variant file keeps the
    failure's row with empty values rather than dropping it.
    """
    total = len(smiles_list)
    worker = functools.partial(_pmi_variant_worker, num_confs=num_confs)
    results = []
    failed = 0
    for result in pool.imap(worker, smiles_list, chunksize=4):
        results.append(result)
        if not result["ok"]:
            failed += 1
        done = len(results)
        if done % PROGRESS_EVERY == 0 or done == total:
            print(f"    {label} c{num_confs}: {done}/{total} "
                  f"({failed} without coordinates)", flush=True)
    return results


def _gate_value(value):
    """A coordinate as the gate compares it: rounded to the written 4 dp, or
    None for anything that is not a finite number."""
    if value is None:
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if not np.isfinite(number):
        return None
    return round(number, PMI_GATE_DECIMALS)


def reproducibility_gate(base, results):
    """Rows where the recomputed c30_lowest result differs from the base file.

    The published {stem}_pmi.csv is the 30-conformer lowest-energy protocol,
    so recomputing it here must give back exactly what is on disk. If it does
    not, this environment is not the one that wrote the file, and variants
    computed here would not be comparable with it. A row the base file holds
    without coordinates counts as a mismatch: there is nothing to vouch for.
    """
    mismatches = []
    for position, result in enumerate(results):
        published = (_gate_value(base["NPR1"][position]),
                     _gate_value(base["NPR2"][position]))
        recomputed = (_gate_value(result["npr1"]), _gate_value(result["npr2"]))
        if None in published or published != recomputed:
            mismatches.append({
                "row": position,
                "smiles": base["smiles"][position],
                "name": base["name"][position],
                "published": list(published),
                "recomputed": list(recomputed),
                "status": result["status"],
            })
    return mismatches


def variant_frame(smiles, names, results, aggregate):
    """One variant file's rows, in selection order.

    The lowest-energy files carry the base file's four columns. The mean files
    add the population SD of each NPR over the averaged conformers and how
    many conformers that was. A failed molecule has empty NPR values (and SDs,
    and an average over 0 conformers), never a missing row.
    """
    if aggregate == "lowest":
        return pd.DataFrame({
            "smiles": list(smiles),
            "name": list(names),
            "NPR1": [result["npr1"] for result in results],
            "NPR2": [result["npr2"] for result in results],
        })
    return pd.DataFrame({
        "smiles": list(smiles),
        "name": list(names),
        "NPR1": [result["npr1_mean"] for result in results],
        "NPR2": [result["npr2_mean"] for result in results],
        "NPR1_sd": [result["npr1_sd"] for result in results],
        "NPR2_sd": [result["npr2_sd"] for result in results],
        "n_conformers_averaged": [int(result["mean_over"] or 0)
                                  for result in results],
    })


def failed_rows(frame):
    """Rows of a variant frame without a usable NPR pair."""
    return sum(1 for position in range(len(frame))
               if not has_coordinates(frame["NPR1"][position],
                                      frame["NPR2"][position]))


def process_pmi_variants(path, args, pool):
    """Write the three PMI method variants for one input. Returns a summary.

    The molecules are the existing {stem}_pmi.csv's, in its order. Nothing is
    written for the stem unless the reproducibility gate passes.
    """
    started = time.monotonic()
    stem = os.path.splitext(os.path.basename(path))[0]
    out_stem = output_stem(stem, args)
    base_path = os.path.join(args.data_dir, f"{out_stem}_pmi.csv")
    summary = {
        "stem": stem,
        "out_stem": out_stem,
        "base": os.path.basename(base_path),
        "rows": 0,
        "gate": None,
        "failed_rows": {},
        "written": [],
        "seconds": None,
        "error": None,
    }

    def stop(message):
        print(f"    ERROR {stem}: {message}")
        summary["error"] = message
        summary["seconds"] = round(time.monotonic() - started, 1)
        return summary

    if not os.path.isfile(base_path):
        return stop(f"there is no {summary['base']} to take the selection "
                    f"from; --pmi-variants never selects molecules itself")
    try:
        base_rows = len(pd.read_csv(base_path))
    except Exception as exc:
        return stop(f"cannot read {summary['base']} ({exc})")
    base = load_selection(base_path, stem)
    if base is None:
        return stop(f"{summary['base']} cannot define the selection")
    if len(base) != base_rows:
        return stop(f"{summary['base']} holds rows without coordinates, so a "
                    f"variant could not match it row for row")
    if args.limit:
        base = base.head(args.limit).reset_index(drop=True)

    smiles = list(base["smiles"])
    names = list(base["name"])
    summary["rows"] = len(smiles)
    print(f"  {stem}: {len(smiles)} molecule(s) from {summary['base']}")

    results = {}
    statuses = {}
    force_fields = {}

    def run(num_confs):
        results[num_confs] = compute_pmi_results(smiles, num_confs, stem, pool)
        statuses[num_confs] = collections.Counter(
            result["status"] for result in results[num_confs])
        force_fields[num_confs] = collections.Counter(
            result["force_field"] for result in results[num_confs]
            if result["force_field"])
        print_pmi_quality(f"{stem} c{num_confs}", len(smiles),
                          statuses[num_confs], force_fields[num_confs])

    # -- The gate first: the published protocol, recomputed.
    run(PMI_NUM_CONFS)
    mismatches = reproducibility_gate(base, results[PMI_NUM_CONFS])
    summary["gate"] = {
        "method": PMI_BASE_METHOD,
        "num_confs": PMI_NUM_CONFS,
        "aggregate": "lowest",
        "decimals": PMI_GATE_DECIMALS,
        "compared_rows": len(smiles),
        "mismatched_rows": len(mismatches),
        "passed": not mismatches,
        "first_mismatches": mismatches[:PMI_GATE_REPORT_ROWS],
    }
    if mismatches:
        print(f"    GATE FAILED {stem}: {len(mismatches)}/{len(smiles)} row(s) "
              f"differ from {summary['base']} at {PMI_GATE_DECIMALS} dp. "
              f"First {min(len(mismatches), PMI_GATE_REPORT_ROWS)}:")
        for mismatch in mismatches[:PMI_GATE_REPORT_ROWS]:
            print(f"      row {mismatch['row']} {mismatch['name']}: published "
                  f"{mismatch['published']} recomputed "
                  f"{mismatch['recomputed']} ({mismatch['status']}) "
                  f"{mismatch['smiles']}")
        return stop(
            f"reproducibility gate failed on {len(mismatches)} row(s). This "
            f"environment does not reproduce {summary['base']}, so nothing was "
            f"written for this stem")
    print(f"    gate passed {stem}: all {len(smiles)} c30_lowest row(s) match "
          f"{summary['base']} exactly at {PMI_GATE_DECIMALS} dp")

    for num_confs in PMI_VARIANT_CONFS[1:]:
        run(num_confs)

    # -- Build and check every frame before writing any of them.
    frames = {PMI_BASE_METHOD: base[["smiles", "name", "NPR1", "NPR2"]]}
    for method, num_confs, aggregate in PMI_VARIANTS:
        frame = variant_frame(smiles, names, results[num_confs], aggregate)
        assert_aligned(frame, smiles, names, pmi_variant_name(out_stem, method))
        frames[method] = frame
        summary["failed_rows"][method] = failed_rows(frame)
    assert_frames_agree(frames)

    os.makedirs(args.out_dir, exist_ok=True)
    for method, _, _ in PMI_VARIANTS:
        write_frame(frames[method],
                    os.path.join(args.out_dir, pmi_variant_name(out_stem, method)))
        summary["written"].append(method)

    summary["seconds"] = round(time.monotonic() - started, 1)
    write_variants_manifest(path, base_path, out_stem, summary, statuses,
                            force_fields, args)
    print(f"    {stem}: done in {summary['seconds']} s")
    return summary


def write_variants_manifest(input_path, base_path, out_stem, summary, statuses,
                            force_fields, args):
    """Provenance for one stem's PMI variants, beside the variant files.

    Kept apart from {stem}_precompute.manifest.json, which describes the trio
    and is never rewritten by this mode.
    """
    variants = {}
    outputs = {}
    for method, num_confs, aggregate in PMI_VARIANTS:
        name = pmi_variant_name(out_stem, method)
        digest = _sha256(os.path.join(args.out_dir, name))
        outputs[name] = digest
        variants[method] = {
            "file": name,
            "num_confs": num_confs,
            "aggregate": aggregate,
            "failed_rows": summary["failed_rows"][method],
        }

    manifest = {
        "generator": os.path.basename(__file__),
        "mode": "pmi-variants",
        "generated_utc": datetime.datetime.now(
            datetime.timezone.utc).isoformat().replace("+00:00", "Z"),
        "input_file": os.path.basename(input_path),
        "input_sha256": _sha256(input_path),
        "base_file": os.path.basename(base_path),
        "base_sha256": _sha256(base_path),
        "base_method": PMI_BASE_METHOD,
        "rows": summary["rows"],
        "limit": args.limit,
        "python_version": platform.python_version(),
        "rdkit_version": rdkit.__version__,
        "numpy_version": np.__version__,
        "pmi_seed": PMI_SEED,
        "pmi_minimise_max_iters": PMI_MINIMISE_MAX_ITERS,
        "standardisation_policy_version": STANDARDISATION_POLICY_VERSION,
        "standardisation_policy_fingerprint": policy_fingerprint(),
        "variants": variants,
        # Keyed by conformer count as a string: one run at each count serves
        # both of its aggregates, so the statuses are per run, not per file.
        "pmi_statuses_by_num_confs": {
            str(n): dict(sorted(counts.items()))
            for n, counts in statuses.items()},
        "force_fields_by_num_confs": {
            str(n): dict(sorted(counts.items()))
            for n, counts in force_fields.items()},
        "reproducibility_gate": summary["gate"],
        "outputs": outputs,
        "wall_seconds": summary["seconds"],
    }

    path = os.path.join(args.out_dir, f"{out_stem}_pmi_variants.manifest.json")
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        json.dump(manifest, handle, indent=2, sort_keys=True)
        handle.write("\n")


def run_pmi_variants(selected, args, workers):
    """--pmi-variants over every selected input. Returns the exit code."""
    print(f"Writing PMI method variants for {len(selected)} dataset(s) from "
          f"'{args.data_dir}' to '{args.out_dir}'")
    print(f"  methods:  {', '.join(method for method, _, _ in PMI_VARIANTS)} "
          f"(gate: {PMI_BASE_METHOD} against the existing _pmi.csv)")
    print(f"  protocol: seed={PMI_SEED}, conformers {list(PMI_VARIANT_CONFS)}")
    print(f"  workers:  {workers}")
    if args.limit:
        print(f"  limit:    first {args.limit} rows of each _pmi.csv")

    summaries = []
    with multiprocessing.Pool(processes=workers) as pool:
        for path in selected:
            print(f"\nProcessing {os.path.basename(path)}...", flush=True)
            summaries.append(process_pmi_variants(path, args, pool))

    print("\nOverall:")
    for summary in summaries:
        gate = summary["gate"]
        verdict = ("not run" if gate is None
                   else "passed" if gate["passed"]
                   else f"FAILED ({gate['mismatched_rows']} rows)")
        failed = ", ".join(f"{method}={count}" for method, count
                           in summary["failed_rows"].items()) or "-"
        print(f"  {summary['stem']}: {summary['rows']} row(s), gate {verdict}, "
              f"failed rows {failed}, {summary['seconds']} s")
        if summary["error"]:
            print(f"      ERROR: {summary['error']}")

    gate_failures = [s for s in summaries
                     if s["gate"] is not None and not s["gate"]["passed"]]
    if gate_failures:
        print(f"  {len(gate_failures)} stem(s) failed the reproducibility gate: "
              f"{', '.join(s['stem'] for s in gate_failures)}")
        return 2
    if any(summary["error"] for summary in summaries):
        return 1
    return 0


# ── CLI ──────────────────────────────────────────────────────────────
def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data-dir",
                        default=os.path.dirname(os.path.abspath(__file__)),
                        help="directory holding the dataset CSVs (default: "
                             "the directory this script is in)")
    parser.add_argument("--files", nargs="+", metavar="NAME",
                        help="process only these files from --data-dir")
    parser.add_argument("--only", nargs="+", choices=PARTS, default=list(PARTS),
                        help="which outputs to build (default all three). "
                             "props and umap describe the molecules the PMI "
                             "stage keeps, so excluding pmi reuses an existing "
                             "_pmi.csv, or recomputes PMI without writing it")
    parser.add_argument("--umap-neighbours", nargs="+", type=int,
                        choices=UMAP_NEIGHBOUR_OPTIONS,
                        default=list(UMAP_NEIGHBOUR_OPTIONS),
                        dest="umap_neighbours", metavar="N",
                        help=f"which UMAP layouts to write (default all of "
                             f"{list(UMAP_NEIGHBOUR_OPTIONS)}; "
                             f"{UMAP_PARAMS['n_neighbors']}, the published "
                             f"setting, is written as {{stem}}_umap.csv). Any "
                             f"other value from "
                             f"{list(UMAP_NEIGHBOUR_OPTIONS)} is written as "
                             f"{{stem}}_umap_n{{N}}.csv from the same "
                             f"molecules and fingerprints")
    parser.add_argument("--target", type=int, default=DEFAULT_TARGET_ROWS,
                        metavar="N",
                        help=f"how many complete molecules each dataset should "
                             f"end up with, taken in input order (default "
                             f"{DEFAULT_TARGET_ROWS}; 0 keeps every molecule "
                             f"that came through complete)")
    parser.add_argument("--skip-existing", action="store_true",
                        help="leave an output that already exists in place")
    parser.add_argument("--limit", type=int,
                        help="process only the first N rows (needs --suffix)")
    parser.add_argument("--suffix", default="",
                        help="append to the output stem, e.g. _smoke")
    parser.add_argument("--rename", nargs="+", default=["1500=1000"],
                        metavar="OLD=NEW",
                        help="textual substitutions applied to the output "
                             "stem only (default 1500=1000, how the shipped "
                             "backgrounds are named), e.g. --rename 1500=1000 so that "
                             "chembl_approved_drugs_1500.csv writes "
                             "chembl_approved_drugs_1000_pmi.csv. Input files "
                             "are never renamed")
    parser.add_argument("--require-complete", action="store_true",
                        help="exit non-zero if any molecule was dropped, or if "
                             "a dataset came in under --target")
    parser.add_argument("--pmi-variants", action="store_true",
                        dest="pmi_variants",
                        help="write only the PMI method variants "
                             "({stem}_pmi_c30_mean.csv, _pmi_c10_lowest.csv, "
                             "_pmi_c10_mean.csv and _pmi_variants.manifest."
                             "json) for the molecules of each existing "
                             "{stem}_pmi.csv, after checking that the "
                             "published c30_lowest values reproduce exactly. "
                             "Never touches props, UMAP or the trio")
    parser.add_argument("--out-dir", dest="out_dir", metavar="DIR",
                        help="with --pmi-variants: where the variants are "
                             "written (default --data-dir). Required, and "
                             "different from --data-dir, with --limit")
    args = parser.parse_args(argv)

    if args.pmi_variants:
        if args.suffix:
            print("ERROR: --pmi-variants writes {stem}_pmi_{method}.csv for "
                  "the stem of an existing _pmi.csv and takes no --suffix. "
                  "Use --out-dir for a trial run.")
            return 1
        if args.out_dir is None:
            args.out_dir = args.data_dir
        if args.limit and os.path.normcase(os.path.abspath(args.out_dir)) \
                == os.path.normcase(os.path.abspath(args.data_dir)):
            print("ERROR: --pmi-variants --limit needs an --out-dir other "
                  "than --data-dir. A truncated run must not be able to "
                  "overwrite a real variant file with 20 rows.")
            return 1
    elif args.out_dir is not None:
        print("ERROR: --out-dir applies only to --pmi-variants")
        return 1

    if args.limit and not args.suffix and not args.pmi_variants:
        print("ERROR: --limit needs --suffix. A truncated run must not be able "
              "to overwrite a real dataset with 20 rows.")
        return 1
    if args.limit is not None and args.limit < 1:
        print("ERROR: --limit must be at least 1")
        return 1
    if args.target is not None and args.target < 0:
        print("ERROR: --target cannot be negative (0 means keep everything)")
        return 1
    substitutions = []
    for rule in args.rename:
        if rule.count("=") != 1 or rule.startswith("="):
            print(f"ERROR: --rename takes OLD=NEW, not {rule!r}")
            return 1
        substitutions.append(tuple(rule.split("=")))
    args.rename = substitutions
    if args.limit and args.target and args.limit < args.target \
            and not args.pmi_variants:
        print(f"ERROR: --limit {args.limit} reads fewer rows than the "
              f"--target of {args.target}, so the target could never be met. "
              f"Lower --target for a smoke run.")
        return 1
    if not os.path.isdir(args.data_dir):
        print(f"ERROR: no such directory: {args.data_dir}")
        return 1

    if args.files:
        selected = []
        for filename in args.files:
            path = os.path.join(args.data_dir, os.path.basename(filename))
            if not os.path.isfile(path):
                print(f"ERROR: no such file in {args.data_dir}: {filename}")
                return 1
            selected.append(path)
    else:
        selected = discover_inputs(args.data_dir)

    if not selected:
        print(f"No dataset CSVs with a 'smiles' column found in "
              f"'{args.data_dir}'")
        return 1

    # Two inputs renamed onto one stem would have the second silently
    # overwrite the first's trio, and the manifest would record only the
    # survivor.
    claimed = {}
    for path in selected:
        stem = os.path.splitext(os.path.basename(path))[0]
        out = output_stem(stem, args)
        if out in claimed:
            print(f"ERROR: {os.path.basename(path)} and {claimed[out]} would "
                  f"both be written as {out}_*.csv. Adjust --rename so each "
                  f"input has its own output stem.")
            return 1
        claimed[out] = os.path.basename(path)

    workers = max(1, (os.cpu_count() or 2) - 1)
    if args.pmi_variants:
        return run_pmi_variants(selected, args, workers)

    print(f"Precomputing {', '.join(args.only)} for {len(selected)} dataset(s) "
          f"in '{args.data_dir}'")
    for path in selected:
        stem = os.path.splitext(os.path.basename(path))[0]
        out = output_stem(stem, args)
        arrow = f"  ->  {out}_*.csv" if out != stem else ""
        print(f"  {os.path.basename(path):48s} {_row_count(path):7d} rows"
              f"{arrow}")
    print(f"  protocol: num_confs={PMI_NUM_CONFS} seed={PMI_SEED} "
          f"fp=Morgan(r={FP_RADIUS}, {FP_BITS} bits)")
    print(f"  umap:     {UMAP_PARAMS} (umap-learn "
          f"{getattr(umap, '__version__', 'unknown')})")
    print(f"  workers:  {workers}")
    if args.target:
        print(f"  target:   the first {args.target} molecule(s) per dataset "
              f"that produce PMI, properties and a fingerprint")
    else:
        print("  target:   every molecule that comes through complete")
    if args.limit:
        print(f"  limit:    first {args.limit} rows, output suffix "
              f"{args.suffix!r}")

    summaries = []
    with multiprocessing.Pool(processes=workers) as pool:
        for path in selected:
            print(f"\nProcessing {os.path.basename(path)}...")
            summaries.append(process_file(path, args, pool))

    print("\nOverall:")
    failed_files = [s for s in summaries if s["error"]]
    total_dropped = 0
    short = []
    for summary in summaries:
        parts = ", ".join(summary["parts_written"]) or "nothing"
        detail = ", ".join(f"{reason}={count}"
                           for reason, count in sorted(summary["dropped"].items())
                           if count)
        total_dropped += sum(summary["dropped"].values())
        if args.target and summary["selected"] < args.target:
            short.append(summary)
        line = (f"  {summary['stem']}: {summary['selected']}/{summary['rows']} "
                f"molecule(s), wrote {parts}")
        if summary["parts_skipped"]:
            line += f" (skipped {', '.join(summary['parts_skipped'])})"
        if detail:
            line += f"  dropped: {detail}"
        print(line)
        if summary["error"]:
            print(f"      ERROR: {summary['error']}")

    print(f"  {len(summaries)} dataset(s), {total_dropped} molecule(s) "
          f"dropped short of a complete result")
    for summary in short:
        print(f"  SHORT: {summary['stem']} has {summary['selected']} of the "
              f"{args.target} asked for")

    if failed_files:
        return 1
    if args.require_complete and (total_dropped or short):
        print("  --require-complete: failing because at least one molecule "
              "did not produce a complete result, or a dataset came in under "
              "--target.")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
