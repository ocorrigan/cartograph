"""
assign_lan_ids.py — the last step of the building-block pipeline: replace the
supplier (MolPort) catalogue numbers in the shipped fragment libraries with
internal Lancaster IDs, LAN-000001, LAN-000002, ...

    python Sorting_Building_Blocks/assign_lan_ids.py             # relabel
    python Sorting_Building_Blocks/assign_lan_ids.py --dry-run   # counts only
    python Sorting_Building_Blocks/assign_lan_ids.py --check     # exit 1 if any MolPort ID is left

Paths are resolved from this file, so it can be run from any directory.

Scope
-----
Only the library CSVs directly inside each Fragment_Libraries/ folder
(Fragment_Libraries/*/*.csv) are read and rewritten; _full_size_originals/ is
never touched. In those files only the leading `name` field changes, and only
where it is a MolPort ID (^Molport-\\d{3}-\\d{3}-\\d{3}$). The edit is made line
by line on the raw bytes — the ID at the start of a line, up to its comma, is
swapped and the rest of the line is kept as it is — rather than by parsing and
re-writing the CSV, so the `smiles` column, row order, header, quoting, line
endings and encoding cannot change.

Why the mapping must preserve order
-----------------------------------
Seeded enumeration sorts each R-group's fragment pool by (name, smiles)
before it truncates the pool and draws from it (`_resolve_rgroup_fragments`
in cartograph/enumeration.py, the `frags.sort(...)` used with RGroupStreams).
The order of that sorted pool decides which building block every seeded draw
picks. If relabelling changed the order, every seeded run — the manuscript
example included — would produce different products for the same seed.

So the mapping is built to keep that order exactly:

  * every distinct MolPort ID across all the library CSVs is collected;
  * they are sorted ascending as plain strings;
  * they are numbered LAN-000001, LAN-000002, ... in that order, with a
    fixed-width six-digit number, so string order equals numeric order and
    the new names sort exactly as the old ones did.

Because one library holds either only MolPort names or none, and no two
distinct IDs share a LAN ID, the (name, smiles) sort of every pool is the same
permutation before and after. The mapping is global, so a building block that
appears in several libraries carries the same LAN ID in all of them. It is
deterministic: the same set of MolPort IDs always gives the same mapping.

The mapping is written to Sorting_Building_Blocks/lan_id_map.csv
(lan_id,molport_id). That file links the LAN IDs back to the supplier
catalogue and is kept local (gitignored).

Safety
------
The script refuses to run if any library mixes MolPort names with other
names (LAN- and Molport- sort differently against names such as "Methoxy",
so the order argument above would not hold), if any library already mixes
MolPort and LAN names (a half-finished earlier run), or if there are more than
999,999 IDs. Every new file is computed in memory before any is written, and
each is replaced through a temporary file. If no MolPort ID is left, it
reports that and writes nothing, so a second run cannot overwrite the map.
"""

import argparse
import glob
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
LIB_GLOB = os.path.join(ROOT, "Fragment_Libraries", "*", "*.csv")
MAP_PATH = os.path.join(HERE, "lan_id_map.csv")

MOLPORT_NAME = re.compile(rb"^(Molport-\d{3}-\d{3}-\d{3}),")
MOLPORT_ANY = re.compile(rb"Molport-\d{3}-\d{3}-\d{3}", re.IGNORECASE)
LAN_NAME = re.compile(rb"^LAN-\d{6},")
WIDTH = 6
MAX_IDS = 10 ** WIDTH - 1


def library_files():
    """Library CSVs whose first header field is `name`, in a fixed order."""
    out = []
    for path in sorted(glob.glob(LIB_GLOB)):
        with open(path, "rb") as fh:
            first = fh.readline()
        if first.startswith(b"\xef\xbb\xbf"):
            first = first[3:]
        if first.split(b",", 1)[0].strip() == b"name":
            out.append(path)
    return out


def rel(path):
    return os.path.relpath(path, ROOT).replace(os.sep, "/")


def scan(path):
    """(lines, molport ids by line index, count of other names, count of LAN names)."""
    with open(path, "rb") as fh:
        lines = fh.read().splitlines(keepends=True)
    hits, other, lan = {}, 0, 0
    for i, line in enumerate(lines[1:], start=1):
        if not line.strip():
            continue
        m = MOLPORT_NAME.match(line)
        if m:
            hits[i] = m.group(1)
        else:
            other += 1
            if LAN_NAME.match(line):
                lan += 1
    return lines, hits, other, lan


def build_mapping(ids):
    """{molport_id: lan_id}, numbered in ascending string order of the IDs."""
    ordered = sorted(ids)
    if len(ordered) > MAX_IDS:
        raise SystemExit(f"{len(ordered)} MolPort IDs exceed the {WIDTH}-digit "
                         f"limit of {MAX_IDS}; stopping.")
    return {mp: b"LAN-%0*d" % (WIDTH, n) for n, mp in enumerate(ordered, 1)}


def write_atomic(path, data):
    tmp = path + ".tmp"
    with open(tmp, "wb") as fh:
        fh.write(data)
    os.replace(tmp, path)


def check(files):
    left = {}
    for path in files:
        with open(path, "rb") as fh:
            n = len(MOLPORT_ANY.findall(fh.read()))
        if n:
            left[rel(path)] = n
    for name, n in left.items():
        print(f"  {name}: {n} MolPort ID(s) remain")
    print("check: " + ("FAIL" if left else "OK, no MolPort ID in any library CSV"))
    return 1 if left else 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--dry-run", action="store_true",
                    help="report per-file counts and write nothing")
    ap.add_argument("--check", action="store_true",
                    help="exit 1 if any MolPort ID remains in a library CSV")
    args = ap.parse_args(argv)

    files = library_files()
    if args.check:
        return check(files)

    scanned = {}
    problems = []
    ids = set()
    for path in files:
        lines, hits, other, lan = scan(path)
        scanned[path] = (lines, hits)
        ids.update(hits.values())
        if hits and other:
            problems.append(f"{rel(path)}: {len(hits)} MolPort names mixed with "
                            f"{other} other names ({lan} of them LAN IDs)")
    if problems:
        print("Refusing to relabel; mixed name schemes:")
        for p in problems:
            print("  " + p)
        return 2

    if not ids:
        print("No MolPort IDs found in any library CSV; nothing to do "
              "(the map is left as it is).")
        return 0

    mapping = build_mapping(ids)
    rows = 0
    new_data = {}
    for path in files:
        lines, hits = scanned[path]
        if not hits:
            print(f"  {rel(path)}: 0")
            continue
        for i, mp in hits.items():
            lines[i] = mapping[mp] + lines[i][len(mp):]
        new_data[path] = b"".join(lines)
        rows += len(hits)
        print(f"  {rel(path)}: {len(hits)}")

    print(f"{len(ids)} distinct MolPort IDs, {rows} rows in "
          f"{len(new_data)} of {len(files)} library files; "
          f"LAN-{1:0{WIDTH}d} .. LAN-{len(ids):0{WIDTH}d}")
    if args.dry_run:
        print("dry run: nothing written")
        return 0

    map_bytes = b"lan_id,molport_id\n" + b"".join(
        lan + b"," + mp + b"\n"
        for mp, lan in sorted(mapping.items(), key=lambda kv: kv[1]))
    write_atomic(MAP_PATH, map_bytes)
    for path, data in new_data.items():
        write_atomic(path, data)
    print(f"wrote {rel(MAP_PATH)} and {len(new_data)} library files")
    return 0


if __name__ == "__main__":
    sys.exit(main())
