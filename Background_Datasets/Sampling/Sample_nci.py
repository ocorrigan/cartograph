"""
Sample_nci.py

Builds a 5,000-molecule random background set from the NCI/DTP Open repository,
written as a CSV of names + SMILES, using the SAME filters as the other
Cartograph background libraries:
  - must parse with RDKit
  - no unusual isotopes
  - no metals
  - no '.' in canonical SMILES (salts / mixtures dropped)
  - duplicate canonical SMILES collapsed

Everything happens in THIS SCRIPT'S OWN FOLDER: the source file is downloaded
here (and re-used on later runs), and the CSV is written here, no matter which
directory you launch the script from.

Licence note: NCI/DTP "Open" structures are public domain and freely
redistributable. Work that uses them should acknowledge the NCI Developmental
Therapeutics Program (DTP) as the source of the open chemical structure data.

Setup (one-off):
    pip install rdkit

Usage:
    python Sample_nci.py                    # download (~207 MB) + sample 5000

    # Optional overrides:
    python Sample_nci.py --n 1000
    python Sample_nci.py --url <other NCI structure link>
    python Sample_nci.py --infile NCI-Open_2012-05-01.sdf.gz   # skip download

If you would rather not have the script download anything, drop the structure
file into this folder yourself and pass it with --infile; a bare filename is
looked up here.

Current source links (verify if the download 404s -- NCI's release filenames are
archaeological, spanning 1999-2016):
    https://cactus.nci.nih.gov/download/nci/
    https://wiki.nci.nih.gov/display/NCIDTPdata/Chemical+Data

Notes:
  - Both SDF and SMILES/CSV sources are handled; the format is detected from the
    file extension. .gz is fine either way.
  - Records are reservoir-sampled while streaming, so the 207 MB SDF never has to
    be held in memory.

For a *curated diverse* set instead of a random draw from the full Open
database, see the footer note on the NCI Diversity Set.
"""

import argparse
import csv
import gzip
import os
import random
import sys
import urllib.request

from rdkit import Chem
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")

# ----------------------------- configuration ------------------------------ #
# Everything is resolved relative to this file, not the shell's cwd, so the
# script can be launched from anywhere and still find its inputs and write its
# outputs alongside itself.
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

NCI_SOURCE_URL = "https://cactus.nci.nih.gov/download/nci/NCI-Open_2012-05-01.sdf.gz"

LOCAL_BASE  = "nci_open_download"   # base name; extension added automatically
OUT_NAME    = "nci_open_5000.csv"
NAME_PREFIX = "NCI"
N_SAMPLE    = 5000
RANDOM_SEED = 42
# -------------------------------------------------------------------------- #

METALS = {
    "Li", "Na", "K", "Rb", "Cs", "Fr",
    "Be", "Mg", "Ca", "Sr", "Ba", "Ra",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Al", "Ga", "In", "Sn", "Tl", "Pb", "Bi", "Po",
    "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy",
    "Ho", "Er", "Tm", "Yb", "Lu",
    "Ac", "Th", "Pa", "U", "Np", "Pu",
    "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr",
}

# Extensions we know how to unpack, longest first so ".sdf.gz" wins over ".gz".
KNOWN_EXTS = (".sdf.gz", ".smi.gz", ".txt.gz", ".csv.gz",
              ".sdf", ".smi", ".txt", ".csv")


def is_clean_molecule(mol):
    if mol is None:
        return False
    for atom in mol.GetAtoms():
        if atom.GetIsotope() != 0:
            return False
        if atom.GetSymbol() in METALS:
            return False
    return True


def canonicalise(mol):
    """Return a clean canonical SMILES for mol, or None if it fails the filters."""
    if not is_clean_molecule(mol):
        return None
    try:
        canon = Chem.MolToSmiles(mol)
    except Exception:
        return None
    if not canon or "." in canon:
        return None
    return canon


def clean_smiles(raw_smiles):
    """Parse and clean a SMILES string; returns canonical SMILES or None."""
    if not raw_smiles:
        return None
    raw_smiles = raw_smiles.strip()
    if not raw_smiles:
        return None
    try:
        mol = Chem.MolFromSmiles(raw_smiles, sanitize=True)
    except Exception:
        return None
    return canonicalise(mol)


def download(url, out_dir, local_base):
    """Download the source file into out_dir, preserving its extension."""
    ext = next((e for e in KNOWN_EXTS if url.lower().endswith(e)), ".dat")
    local = os.path.join(out_dir, local_base + ext)
    if os.path.exists(local):
        print(f"  using cached file: {os.path.basename(local)} "
              f"({os.path.getsize(local) / 1e6:.1f} MB)")
        return local
    print(f"  downloading: {url}")
    print("  (this is a few hundred MB -- one-off, it is cached afterwards)")
    req = urllib.request.Request(url, headers={"User-Agent": "Cartograph/1.0"})
    tmp = local + ".part"
    with urllib.request.urlopen(req, timeout=300) as resp, open(tmp, "wb") as out:
        while True:
            chunk = resp.read(1 << 20)
            if not chunk:
                break
            out.write(chunk)
    os.replace(tmp, local)
    print(f"  saved -> {local} ({os.path.getsize(local) / 1e6:.1f} MB)")
    return local


def read_records(path, name_prefix):
    """Yield (name, canonical_smiles) from either an SDF or a SMILES/CSV file.

    Molecules failing the cleanliness filters are skipped here, so callers only
    ever see records that are safe to write out.
    """
    if ".sdf" in path.lower():
        yield from _read_sdf(path, name_prefix)
    else:
        yield from _read_smiles_table(path, name_prefix)


def _read_sdf(path, name_prefix):
    # ForwardSDMolSupplier streams without loading the whole file into memory.
    handle = gzip.open(path, "rb") if path.endswith(".gz") else open(path, "rb")
    with handle:
        for i, mol in enumerate(Chem.ForwardSDMolSupplier(handle), 1):
            if mol is None:
                continue
            canon = canonicalise(mol)
            if canon is None:
                continue
            yield (_sdf_name(mol, name_prefix, i), canon)


def _sdf_name(mol, name_prefix, index):
    """Pull an identifier out of an SDF record: title line, then NSC-ish fields."""
    if mol.HasProp("_Name") and mol.GetProp("_Name").strip():
        return mol.GetProp("_Name").strip()
    for prop in ("NSC", "NSC Number", "NSC_NUMBER", "ID", "REGID"):
        if mol.HasProp(prop) and mol.GetProp(prop).strip():
            return f"{name_prefix}_{mol.GetProp(prop).strip()}"
    return f"{name_prefix}_{index}"


def _read_smiles_table(path, name_prefix):
    """Handle "<smiles> <id>" and "<id>,<smiles>" style files, either column order."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for i, line in enumerate(fh, 1):
            line = line.strip()
            if not line or line.lower().startswith("smiles"):
                continue
            parts = ([p.strip() for p in line.split(",")] if "," in line
                     else line.split())
            if not parts:
                continue
            if len(parts) == 1:
                smi, name = parts[0], f"{name_prefix}_{i}"
            else:
                # The token richest in SMILES-only characters is the structure;
                # the first other token is the identifier.
                smi = max(parts, key=lambda p: sum(c in p for c in "()=#[]@"))
                name = next((p for p in parts if p != smi), f"{name_prefix}_{i}")
            canon = clean_smiles(smi)
            if canon is None:
                continue
            yield (name, canon)


def sample_records(path, name_prefix, n, seed):
    """Reservoir-sample n clean, unique (name, smiles) records while streaming."""
    rng = random.Random(seed)
    reservoir = []
    seen = set()
    n_clean = 0

    for read_no, (name, canon) in enumerate(read_records(path, name_prefix), 1):
        if read_no % 20000 == 0:
            print(f"  ...read {read_no} structures, {n_clean} clean so far")
        if canon in seen:
            continue
        seen.add(canon)
        n_clean += 1
        if len(reservoir) < n:
            reservoir.append((name, canon))
        else:
            j = rng.randint(0, n_clean - 1)
            if j < n:
                reservoir[j] = (name, canon)

    return reservoir, n_clean


def write_csv(out_path, records):
    with open(out_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["name", "smiles"])
        for name, smi in records:
            w.writerow([name, smi])


def main():
    ap = argparse.ArgumentParser(
        description="Download the NCI/DTP Open set and sample clean molecules "
                    "with their SMILES, into this script's folder."
    )
    ap.add_argument("--infile", default=None,
                    help="use a structure file already on disk instead of "
                         "downloading (a bare filename is looked up in this "
                         "script's folder)")
    ap.add_argument("--url", default=NCI_SOURCE_URL,
                    help="NCI structure file to download (SMILES or SDF, .gz ok)")
    ap.add_argument("--out", default=None,
                    help=f"output CSV (default: {OUT_NAME}, written next to this script)")
    ap.add_argument("--name", default=NAME_PREFIX,
                    help="name prefix for molecules lacking an identifier")
    ap.add_argument("--n", type=int, default=N_SAMPLE, help="sample size")
    ap.add_argument("--seed", type=int, default=RANDOM_SEED)
    args = ap.parse_args()

    print("NCI Open random background set")
    print(f"Working folder: {SCRIPT_DIR}")

    if args.infile:
        path = args.infile
        if not os.path.isabs(path) and os.path.dirname(path) == "":
            path = os.path.join(SCRIPT_DIR, path)
        if not os.path.isfile(path):
            print(f"  No such file: {path}")
            return 1
        print(f"  using local file: {os.path.basename(path)}")
    else:
        if not args.url:
            print("  Set --url (or NCI_SOURCE_URL) to a current NCI structure link.")
            return 1
        path = download(args.url, SCRIPT_DIR, LOCAL_BASE)

    out = args.out or OUT_NAME
    if not os.path.isabs(out):
        out = os.path.join(SCRIPT_DIR, out)

    print(f"  reading + cleaning structures (sampling {args.n}) ...")
    records, n_clean = sample_records(path, args.name, args.n, args.seed)
    write_csv(out, records)

    print(f"  Total clean unique molecules seen: {n_clean}")
    if len(records) < args.n:
        print(f"  WARNING: only {len(records)} clean molecules available "
              f"(asked for {args.n})")
    print(f"  Wrote {len(records)} sampled molecules -> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())


# --------------------------------------------------------------------------- #
# NCI DIVERSITY SET (curated diverse subset instead of full Open database)
# --------------------------------------------------------------------------- #
# The Diversity Set (currently Diversity Set V/VII, ~1.5-2k compounds chosen for
# maximal scaffold diversity) is a better "diverse background" than a random
# draw from the full Open database. DTP distributes it as plated-compound NSC
# lists at https://dtp.cancer.gov/organization/dscb/obtaining/available_plates.htm
# Workflow:
#   1. Download the Diversity Set plate NSC list (Excel/CSV).
#   2. Resolve each NSC number to a structure via the cactus resolver, e.g.
#        https://cactus.nci.nih.gov/chemical/structure/<NSC>/smiles
#      (be gentle - add a delay between requests).
#   3. Save the (NSC, smiles) pairs as a two-column CSV in this folder and run
#      this script with --infile <that file>.
