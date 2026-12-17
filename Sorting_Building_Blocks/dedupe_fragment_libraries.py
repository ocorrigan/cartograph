"""Remove duplicate SMILES within each fragment-library CSV.

Scans every CSV in Fragment_Libraries/building_block_libraries/ and
Fragment_Libraries/functional_group_libraries_big/. Within each file, rows
whose `smiles` value (exact string match, surrounding whitespace ignored) has
already appeared are dropped; the first occurrence is kept. Duplicates are
only detected within a single file, never across files.

Rows are written back byte-for-byte as they were read (same quoting, line
endings and BOM), so the only change to a file is the removed lines. Files
without a `smiles` column (e.g. _manifest.csv) are skipped. Empty SMILES
cells are left alone.

Dry-run by default; pass --apply to rewrite files. Run from the project root:

    python Sorting_Building_Blocks/dedupe_fragment_libraries.py
    python Sorting_Building_Blocks/dedupe_fragment_libraries.py --apply
"""

import argparse
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
LIBRARY_DIRS = [
    ROOT / "Fragment_Libraries" / "building_block_libraries",
    ROOT / "Fragment_Libraries" / "functional_group_libraries_big",
]
BOM = b"\xef\xbb\xbf"


def dedupe_file(path, apply):
    raw = path.read_bytes()
    has_bom = raw.startswith(BOM)
    text = raw[len(BOM):].decode("utf-8") if has_bom else raw.decode("utf-8")

    lines = text.splitlines(keepends=True)
    if not lines:
        return None

    header = next(csv.reader([lines[0]]))
    try:
        smiles_idx = [h.strip().lower() for h in header].index("smiles")
    except ValueError:
        return None

    seen = set()
    kept = [lines[0]]
    removed = 0
    for line in lines[1:]:
        fields = next(csv.reader([line]), [])
        smi = fields[smiles_idx].strip() if len(fields) > smiles_idx else ""
        if smi and smi in seen:
            removed += 1
            continue
        if smi:
            seen.add(smi)
        kept.append(line)

    if apply and removed:
        out = "".join(kept).encode("utf-8")
        path.write_bytes(BOM + out if has_bom else out)

    return len(lines) - 1, removed


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--apply", action="store_true",
                        help="rewrite files (default is a dry-run report)")
    args = parser.parse_args()

    total_rows = total_removed = 0
    for lib_dir in LIBRARY_DIRS:
        print(f"\n{lib_dir.relative_to(ROOT)}")
        for path in sorted(lib_dir.glob("*.csv")):
            result = dedupe_file(path, args.apply)
            if result is None:
                print(f"  {path.name:45s} skipped (no smiles column)")
                continue
            rows, removed = result
            total_rows += rows
            total_removed += removed
            flag = "" if removed == 0 else "  <-- duplicates"
            print(f"  {path.name:45s} {rows:>8,} rows  {removed:>6,} duplicates{flag}")

    verb = "Removed" if args.apply else "Would remove"
    print(f"\n{verb} {total_removed:,} duplicate rows out of {total_rows:,}.")
    if not args.apply and total_removed:
        print("Dry-run only; re-run with --apply to rewrite the files.")


if __name__ == "__main__":
    main()
