"""Cap each fragment-library CSV at a fixed number of rows, excluding any
fragment that carries an element the analysis routes cannot model.

Scans every CSV directly in Fragment_Libraries/building_block_libraries/ and
Fragment_Libraries/functional_group_libraries_big/ (non-recursive).

Two things happen to each file, in this order:

  1. ELEMENT FILTER. A fragment whose elements are not all in
     cartograph.config.ALLOWED_ELEMENTS is dropped. In practice this means
     boron. A boron-consuming rule strips the boron -- a Suzuki fragment
     comes out of fragmentation as [*]c1ccccc1, not [*]c1ccccc1B(O)O -- so
     boron SURVIVING into a fragment means it was a spectator on that
     coupling, and the enumerated product would then be refused by the
     element gate at analysis time. Rejecting here makes that a build-time
     loss with a visible count instead of a runtime failure the user sees.

     The same parent can therefore be kept in one library and dropped from
     another. O=C(O)c1ccc(B(O)O)cc1 gives [*]c1ccc(C(=O)O)cc1 under the
     boronic rule (boron consumed, kept) and [*]c1ccc(B(O)O)cc1 under the
     decarboxylative rule (boron a spectator, dropped). That asymmetry is
     the point, not a counting bug.

  2. CAP. A file with more than --limit surviving rows (default 5,000) is
     cut to a random sample of exactly --limit; files at or below the limit
     keep every surviving row.

SOURCE OF TRUTH. If a full-size original exists in _full_size_originals/,
it is read INSTEAD of the working file. This makes the script idempotent
and re-runnable: a second run filters and samples the full pool again
rather than sampling an already-trimmed file, which would compound the
trimming. A library containing no excluded element therefore reproduces
byte-identical output on a re-run, because the pool and the seed are both
unchanged; only libraries that actually lose rows to the filter resample.

Before a working file is rewritten, the original is copied byte-for-byte
to _full_size_originals/ and checked by SHA-256. An existing backup is
never overwritten, so a backup can never be replaced by a trimmed copy.

Sampling is reproducible: each file gets its own random.Random seeded with
RANDOM_SEED plus the filename, so the result does not depend on file order.
Sampled rows keep their original relative order and are written back
byte-for-byte as they were read (same header, quoting, line endings and
BOM). Files without a `smiles` column (e.g. _manifest.csv) and files whose
name starts with `_` are skipped.

Dry-run by default; pass --apply to back up and rewrite files. Run from the
project root:

    python Sorting_Building_Blocks/cap_fragment_libraries.py
    python Sorting_Building_Blocks/cap_fragment_libraries.py --apply
"""

import argparse
import csv
import hashlib
import io
import random
import shutil
import sys
from pathlib import Path

from rdkit import Chem, RDLogger

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cartograph.config import ALLOWED_ELEMENTS  # noqa: E402

LIBRARY_DIRS = [
    ROOT / "Fragment_Libraries" / "building_block_libraries",
    ROOT / "Fragment_Libraries" / "functional_group_libraries_big",
]
BACKUP_DIRNAME = "_full_size_originals"
BOM = b"\xef\xbb\xbf"
RANDOM_SEED = 42
DEFAULT_LIMIT = 5000

# The element gate is NOT restated here. It is read from cartograph.config so
# that this filter cannot drift from the gate the analysis routes apply, and
# so that adding a synthon element to the reagent-side widening in
# sort_building_blocks.py does not silently need a second edit here.

# A fragment whose SMILES will not parse is dropped and reported separately.
# It cannot be checked for elements, and it could not be enumerated either.
DROP_UNPARSEABLE = True

RDLogger.DisableLog("rdApp.*")


def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def line_ending(line):
    stripped = line.rstrip("\r\n")
    return line[len(stripped):]


def excluded_elements(smiles):
    """Symbols in `smiles` outside ALLOWED_ELEMENTS, or None if unparseable.

    The [*] attachment point (atomic number 0) is not an element and is
    skipped. Implicit hydrogens need no check: H is in the allowed set.
    """
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        return None
    return sorted({a.GetSymbol() for a in mol.GetAtoms()
                   if a.GetAtomicNum() != 0
                   and a.GetSymbol() not in ALLOWED_ELEMENTS})


def read_source(path):
    """Full-size original if one exists, else the working file.

    Returns (raw_bytes, source_path). Reading the backup is what makes a
    re-run idempotent rather than compounding an earlier trim.
    """
    backup = path.parent / BACKUP_DIRNAME / path.name
    if backup.exists():
        return backup.read_bytes(), backup
    return path.read_bytes(), path


def cap_file(path, limit, apply):
    """Return a result dict, or None if this is not a library file."""
    raw, source = read_source(path)
    has_bom = raw.startswith(BOM)
    text = raw[len(BOM):].decode("utf-8") if has_bom else raw.decode("utf-8")

    lines = text.splitlines(keepends=True)
    if not lines:
        return None

    header = next(csv.reader([lines[0]]))
    normalised = [h.strip().lower() for h in header]
    if "smiles" not in normalised:
        return None
    smiles_col = normalised.index("smiles")

    rows = lines[1:]
    n = len(rows)

    # The line-based approach assumes one record per physical line. A quoted
    # field containing a newline would break that, so refuse such files.
    if sum(1 for _ in csv.reader(io.StringIO(text, newline=""))) - 1 != n:
        return {"before": n, "after": n, "excluded": 0, "unparseable": 0,
                "symbols": {}, "from_backup": source != path,
                "action": "skipped (record count differs from line count)"}

    # 1. element filter
    kept_idx = []
    excluded = 0
    unparseable = 0
    symbols = {}
    for i, line in enumerate(rows):
        fields = next(csv.reader([line]), [])
        if len(fields) <= smiles_col:
            unparseable += 1
            if DROP_UNPARSEABLE:
                continue
            kept_idx.append(i)
            continue
        bad = excluded_elements(fields[smiles_col].strip())
        if bad is None:
            unparseable += 1
            if DROP_UNPARSEABLE:
                continue
            kept_idx.append(i)
            continue
        if bad:
            excluded += 1
            for symbol in bad:
                symbols[symbol] = symbols.get(symbol, 0) + 1
            continue
        kept_idx.append(i)

    surviving = len(kept_idx)

    # 2. cap
    if surviving > limit:
        rng = random.Random(f"{RANDOM_SEED}:{path.name}")
        kept_idx = sorted(rng.sample(kept_idx, limit))
    after = len(kept_idx)

    result = {"before": n, "after": after, "excluded": excluded,
              "unparseable": unparseable, "symbols": symbols,
              "from_backup": source != path}

    if after == n:
        result["action"] = "unchanged"
        return result

    kept = [rows[i] for i in kept_idx]

    # Every kept line must end in a terminator except possibly the last,
    # which mirrors the source file's final line.
    eol = line_ending(lines[0]) or "\n"
    kept = [ln if line_ending(ln) else ln + eol for ln in kept]
    if not line_ending(lines[-1]) and kept:
        kept[-1] = kept[-1].rstrip("\r\n")

    backup = path.parent / BACKUP_DIRNAME / path.name
    backup_existed = backup.exists()
    result["action"] = ("rewritten from backup" if backup_existed
                        else "trimmed")

    if not apply:
        return result

    # Back up the WORKING file only when no original is held yet. When a
    # backup exists it is already the full-size pool this run read from, and
    # overwriting it with a trimmed copy would destroy the source of truth.
    if not backup_existed:
        backup.parent.mkdir(exist_ok=True)
        shutil.copy2(path, backup)
        if backup.read_bytes() != raw or sha256_bytes(backup.read_bytes()) != sha256_bytes(raw):
            result["after"] = n
            result["action"] = "skipped (backup verification failed)"
            return result

    out = (lines[0] + "".join(kept)).encode("utf-8")
    path.write_bytes(BOM + out if has_bom else out)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--apply", action="store_true",
                        help="back up and rewrite files (default is a dry-run report)")
    parser.add_argument("--limit", type=int, default=DEFAULT_LIMIT,
                        help=f"maximum data rows per file (default {DEFAULT_LIMIT})")
    args = parser.parse_args()

    counts = {}
    total_before = total_after = 0
    total_excluded = total_unparseable = 0
    all_symbols = {}
    losers = []

    print(f"Element gate: {', '.join(sorted(ALLOWED_ELEMENTS))}")
    print("A fragment carrying anything else was not consumed by its coupling "
          "and is dropped.")

    for lib_dir in LIBRARY_DIRS:
        print(f"\n{lib_dir.relative_to(ROOT)}")
        for path in sorted(lib_dir.glob("*.csv")):
            result = None if path.name.startswith("_") else cap_file(
                path, args.limit, args.apply)
            if result is None:
                print(f"  {path.name:45s} {'':>8s}    {'':>8s}  skipped")
                counts["skipped"] = counts.get("skipped", 0) + 1
                continue

            total_before += result["before"]
            total_after += result["after"]
            total_excluded += result["excluded"]
            total_unparseable += result["unparseable"]
            for symbol, count in result["symbols"].items():
                all_symbols[symbol] = all_symbols.get(symbol, 0) + count
            counts[result["action"]] = counts.get(result["action"], 0) + 1

            note = ""
            if result["excluded"]:
                detail = ", ".join(f"{s} x{c}" for s, c
                                   in sorted(result["symbols"].items()))
                note = f"  [-{result['excluded']} excluded: {detail}]"
                losers.append((path.name, result["excluded"], detail))
            if result["unparseable"]:
                note += f"  [-{result['unparseable']} unparseable]"
            src = "*" if result["from_backup"] else " "
            print(f"  {path.name:45s}{src}{result['before']:>8,} ->"
                  f" {result['after']:>8,}  {result['action']}{note}")

    mode = "Applied" if args.apply else "Dry-run"
    print(f"\n* = pool read from {BACKUP_DIRNAME}/ rather than the working file.")
    print(f"\n{mode}: {total_before:,} rows -> {total_after:,} rows "
          f"(limit {args.limit:,}).")
    for action, count in sorted(counts.items()):
        print(f"  {action:45s} {count:>4d} files")

    print(f"\nExcluded by the element gate: {total_excluded:,} fragments")
    for symbol, count in sorted(all_symbols.items()):
        print(f"  {symbol:<4s} {count:>8,}")
    if total_unparseable:
        verb = "dropped" if DROP_UNPARSEABLE else "kept"
        print(f"Unparseable SMILES ({verb}): {total_unparseable:,}")

    if losers:
        print("\nLibraries losing fragments to the element gate:")
        for name, count, detail in sorted(losers, key=lambda x: -x[1]):
            print(f"  {name:45s} {count:>6,}  {detail}")
        print("\n  A parent kept in one library and dropped from another is "
              "expected:\n  the coupling that consumes the element keeps its "
              "fragment, the ones\n  that leave it as a spectator do not.")

    if not args.apply:
        print("\nDry-run only; re-run with --apply to back up and rewrite the files.")


if __name__ == "__main__":
    main()