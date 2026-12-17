"""
Quick vs Thorough: how much does halving-and-then-some the conformer count
actually move an NPR coordinate?

The PMI page offers a 10-conformer "Quick" option beside the published
30-conformer protocol, on the argument that rigid molecules are unaffected and
flexible ones shift only slightly. That is an empirical claim about this
application's own datasets, and this script is what turns it into a number a
methods section can quote.

What it measures
----------------
For a seeded sample from each background *_pmi.csv, it computes NPR1/NPR2
through cartograph.shape.standardised_pmi at 10 and at 30 conformers, times
both, and reports:

  * the Euclidean distance between the two coordinates, as a median and a
    95th percentile - the median says what usually happens, the 95th says how
    bad the tail is, and only the tail matters for a figure;
  * the fraction moving further than 0.02 and than 0.05. 0.02 is roughly one
    marker width on a default plot: below it the two answers are the same
    point to a reader. 0.05 is a visible relocation;
  * the speed ratio actually observed, rather than the nominal 3x;
  * all of the above split by rotatable-bond count, because that is the
    variable the claim is really about. A benchmark that reported only an
    overall median would hide exactly the molecules the warning is for.

It reads the CSVs for their SMILES only, and recomputes both coordinates
itself. The stored NPR values are not reused: they were produced by a
different code path at a different time, and the comparison has to be between
two runs of the same function.

This writes nothing into the dataset directory and never modifies an input.

Usage
-----
    python scripts/benchmark_conformers.py --out results/conformer_bench
    python scripts/benchmark_conformers.py --out /tmp/bench --n 50
    python scripts/benchmark_conformers.py --self-test

The full run is slow by design - 200 molecules per dataset at 40 conformers
each - so it is run by hand when needed. --self-test does
five molecules from one file into a temporary directory and checks the outputs
are well formed.
"""

import argparse
import csv
import glob
import math
import os
import random
import statistics
import sys
import tempfile
import time

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(_HERE))

from rdkit import Chem                                          # noqa: E402
from rdkit.Chem import rdMolDescriptors                         # noqa: E402

from cartograph.config import DATA_DIR, PMI_CONF_OPTIONS        # noqa: E402
from cartograph.shape import standardised_pmi                   # noqa: E402
from pmi_core import PMI_NUM_CONFS                              # noqa: E402

# Distances a reader would and would not notice, on a plot whose axes both run
# 0 to 1. Roughly one marker width, and a clear relocation.
NOTICEABLE = 0.02
LARGE = 0.05

# Reported separately because the claim being tested is about flexibility.
# Above 20 a molecule is refused by MAX_PMI_ROT_BONDS, so there is no fourth.
ROT_BINS = ((0, 5), (6, 10), (11, 20))

QUICK = min(PMI_CONF_OPTIONS)
THOROUGH = PMI_NUM_CONFS

CSV_COLUMNS = ["dataset", "smiles", "rot_bonds",
               "npr1_quick", "npr2_quick", "npr1_thorough", "npr2_thorough",
               "delta", "seconds_quick", "seconds_thorough"]


def rotatable_bonds(smiles):
    """Rotatable-bond count, or None if RDKit cannot read the SMILES."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    return int(rdMolDescriptors.CalcNumRotatableBonds(mol))


def sample_smiles(path, n, rng):
    """Up to n SMILES from a *_pmi.csv, sampled without replacement."""
    with open(path, encoding="utf-8-sig", newline="") as handle:
        rows = [row.get("smiles", "").strip() for row in csv.DictReader(handle)]
    smiles = [s for s in rows if s]
    if len(smiles) <= n:
        return smiles
    return rng.sample(smiles, n)


def measure(smiles):
    """Both coordinates and both timings for one molecule.

    Returns None when either count refuses the molecule. A refusal is
    deterministic and identical at both settings - the guards are on the
    molecule, not the ensemble - so a molecule that fails is simply not part
    of the comparison rather than evidence about it.
    """
    start = time.perf_counter()
    quick = standardised_pmi(smiles, num_confs=QUICK, aggregate="lowest")
    quick_seconds = time.perf_counter() - start

    start = time.perf_counter()
    thorough = standardised_pmi(smiles, num_confs=THOROUGH,
                                aggregate="lowest")
    thorough_seconds = time.perf_counter() - start

    if quick[0] is None or thorough[0] is None:
        return None

    delta = math.dist(quick, thorough)
    return {
        "npr1_quick": quick[0], "npr2_quick": quick[1],
        "npr1_thorough": thorough[0], "npr2_thorough": thorough[1],
        "delta": delta,
        "seconds_quick": quick_seconds,
        "seconds_thorough": thorough_seconds,
    }


def summarise(records):
    """The reported statistics for one group of measurements."""
    if not records:
        return None
    deltas = [r["delta"] for r in records]
    quick_total = sum(r["seconds_quick"] for r in records)
    thorough_total = sum(r["seconds_thorough"] for r in records)
    return {
        "n": len(records),
        "median_delta": statistics.median(deltas),
        "p95_delta": percentile(deltas, 95),
        "frac_over_noticeable": fraction_over(deltas, NOTICEABLE),
        "frac_over_large": fraction_over(deltas, LARGE),
        "identical": sum(1 for d in deltas if d == 0.0) / len(deltas),
        "seconds_quick": quick_total,
        "seconds_thorough": thorough_total,
        "speed_ratio": (thorough_total / quick_total) if quick_total else float("nan"),
    }


def percentile(values, pct):
    """Nearest-rank percentile. Explicit rather than statistics.quantiles so
    the answer is well defined for the small per-bin samples this produces."""
    if not values:
        return float("nan")
    ordered = sorted(values)
    rank = max(1, math.ceil(pct / 100 * len(ordered)))
    return ordered[min(rank, len(ordered)) - 1]


def fraction_over(values, threshold):
    return sum(1 for v in values if v > threshold) / len(values) if values else float("nan")


def bin_for(rot_bonds):
    if rot_bonds is None:
        return None
    for low, high in ROT_BINS:
        if low <= rot_bonds <= high:
            return f"{low}-{high}"
    return f"{ROT_BINS[-1][1] + 1}+"


def write_csv(path, records):
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=CSV_COLUMNS,
                                lineterminator="\n")
        writer.writeheader()
        for record in records:
            writer.writerow({key: record.get(key) for key in CSV_COLUMNS})


def format_row(label, stats):
    if stats is None:
        return f"| {label} | 0 | — | — | — | — | — |"
    return (f"| {label} | {stats['n']} | {stats['median_delta']:.4f} | "
            f"{stats['p95_delta']:.4f} | {stats['frac_over_noticeable']:.1%} | "
            f"{stats['frac_over_large']:.1%} | {stats['speed_ratio']:.2f}× |")


def write_markdown(path, overall, by_dataset, by_bin, args):
    lines = [
        f"# Quick ({QUICK} conformers) vs Thorough ({THOROUGH} conformers)",
        "",
        f"Sample: up to {args.n} molecules per dataset, seed {args.seed}, "
        f"from `{args.data_dir}`.",
        "",
        "ΔNPR is the Euclidean distance between the two NPR coordinates for "
        f"the same molecule. {NOTICEABLE} is roughly one marker width on a "
        f"default plot; {LARGE} is a visible relocation.",
        "",
        "| Group | n | median ΔNPR | 95th pct | > 0.02 | > 0.05 | speed-up |",
        "|---|---|---|---|---|---|---|",
        format_row("**All**", overall),
    ]
    for name, stats in sorted(by_dataset.items()):
        lines.append(format_row(name, stats))
    lines.append("")
    lines.append("## By rotatable bonds")
    lines.append("")
    lines.append("| Rotatable bonds | n | median ΔNPR | 95th pct | > 0.02 | > 0.05 | speed-up |")
    lines.append("|---|---|---|---|---|---|---|")
    for label in [f"{low}-{high}" for low, high in ROT_BINS]:
        lines.append(format_row(label, by_bin.get(label)))
    lines.append("")
    if overall:
        lines.append(
            f"{overall['identical']:.1%} of molecules returned byte-identical "
            f"coordinates at both settings.")
        lines.append("")
    lines.append(
        "Generated by `scripts/benchmark_conformers.py`. The stored NPR values "
        "in the dataset files are not used: both coordinates are recomputed "
        "here so the comparison is between two runs of the same function.")
    lines.append("")

    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(lines))


def resolve_out_dir(out, data_dir):
    """Refuse to write into the dataset directory.

    The background files are the published artefact. A benchmark writing a CSV
    beside them could be picked up by the dataset discovery glob, and at best
    would sit in the directory the project treats as read-only.
    """
    out_abs = os.path.abspath(out)
    data_abs = os.path.abspath(data_dir)
    if out_abs == data_abs or out_abs.startswith(data_abs + os.sep):
        raise SystemExit(
            f"--out must not be inside the dataset directory ({data_abs}). "
            f"The background files are read-only here.")
    os.makedirs(out_abs, exist_ok=True)
    return out_abs


def run(args):
    out_dir = resolve_out_dir(args.out, args.data_dir)
    paths = sorted(glob.glob(os.path.join(args.data_dir, "*_pmi.csv")))
    if args.files:
        wanted = set(args.files)
        paths = [p for p in paths if os.path.basename(p) in wanted]
    if not paths:
        raise SystemExit(f"no *_pmi.csv found in {args.data_dir}")

    rng = random.Random(args.seed)
    records = []

    for path in paths:
        name = os.path.basename(path)[: -len("_pmi.csv")]
        smiles_list = sample_smiles(path, args.n, rng)
        print(f"{name}: {len(smiles_list)} molecules")
        for index, smiles in enumerate(smiles_list, start=1):
            result = measure(smiles)
            if result is None:
                continue
            result["dataset"] = name
            result["smiles"] = smiles
            result["rot_bonds"] = rotatable_bonds(smiles)
            records.append(result)
            if index % 25 == 0:
                print(f"    {index}/{len(smiles_list)}")

    if not records:
        raise SystemExit("no molecule produced coordinates at both settings")

    overall = summarise(records)
    by_dataset = {}
    for record in records:
        by_dataset.setdefault(record["dataset"], []).append(record)
    by_dataset = {k: summarise(v) for k, v in by_dataset.items()}

    by_bin = {}
    for record in records:
        label = bin_for(record["rot_bonds"])
        if label is not None:
            by_bin.setdefault(label, []).append(record)
    by_bin = {k: summarise(v) for k, v in by_bin.items()}

    csv_path = os.path.join(out_dir, "conformer_benchmark.csv")
    md_path = os.path.join(out_dir, "conformer_benchmark.md")
    write_csv(csv_path, records)
    write_markdown(md_path, overall, by_dataset, by_bin, args)

    print()
    print(f"{len(records)} molecules compared")
    print(f"  median ΔNPR   {overall['median_delta']:.4f}")
    print(f"  95th pct      {overall['p95_delta']:.4f}")
    print(f"  > {NOTICEABLE}        {overall['frac_over_noticeable']:.1%}")
    print(f"  > {LARGE}        {overall['frac_over_large']:.1%}")
    print(f"  speed-up      {overall['speed_ratio']:.2f}x")
    print(f"wrote {csv_path}")
    print(f"wrote {md_path}")
    return 0


def self_test(args):
    """Five molecules from one dataset into a temp directory, checking the
    outputs exist and are well formed. Enough to catch a broken column list or
    a formatting error without a half-hour run."""
    paths = sorted(glob.glob(os.path.join(args.data_dir, "*_pmi.csv")))
    if not paths:
        raise SystemExit(f"no *_pmi.csv found in {args.data_dir}")

    with tempfile.TemporaryDirectory() as tmp:
        probe = argparse.Namespace(
            data_dir=args.data_dir, out=tmp, n=5, seed=args.seed,
            files=[os.path.basename(paths[0])])
        run(probe)

        csv_path = os.path.join(tmp, "conformer_benchmark.csv")
        md_path = os.path.join(tmp, "conformer_benchmark.md")
        assert os.path.exists(csv_path), "no CSV written"
        assert os.path.exists(md_path), "no markdown written"

        with open(csv_path, encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle)
            assert reader.fieldnames == CSV_COLUMNS, \
                f"unexpected columns: {reader.fieldnames}"
            rows = list(reader)
        assert rows, "CSV has a header but no rows"
        for row in rows:
            delta = float(row["delta"])
            assert delta >= 0.0, f"negative delta: {delta}"
            assert 0.0 <= float(row["npr1_quick"]) <= 1.0
            assert 0.0 <= float(row["npr2_thorough"]) <= 1.0

        with open(md_path, encoding="utf-8") as handle:
            markdown = handle.read()
        assert "median ΔNPR" in markdown, "summary table missing"
        assert "By rotatable bonds" in markdown, "stratified table missing"

    print()
    print(f"self-test passed: {len(rows)} molecules, "
          f"{len(CSV_COLUMNS)} columns, markdown summary well formed")
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data-dir", default=DATA_DIR,
                        help=f"directory holding the *_pmi.csv files, read "
                             f"only (default {DATA_DIR!r})")
    parser.add_argument("--files", nargs="+", metavar="NAME",
                        help="benchmark only these *_pmi.csv files")
    parser.add_argument("--n", type=int, default=200, metavar="N",
                        help="molecules sampled per dataset (default 200)")
    parser.add_argument("--seed", type=int, default=42,
                        help="sampling seed (default 42)")
    parser.add_argument("--out", metavar="DIR",
                        help="directory for the CSV and markdown summary. "
                             "Required, and must not be inside the dataset "
                             "directory")
    parser.add_argument("--self-test", action="store_true", dest="self_test",
                        help="five molecules into a temp directory, checking "
                             "the outputs are well formed")
    args = parser.parse_args(argv)

    if args.self_test:
        return self_test(args)
    if not args.out:
        parser.error("--out is required (or use --self-test)")
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
