"""
sample_zinc22.py

Builds a 5,000-molecule random background set from ZINC22 via the public
CartBlanche22 random-substance API, written as a CSV of ZINC IDs + SMILES,
using the SAME filters as the other Cartograph background libraries:
  - must parse with RDKit
  - no unusual isotopes
  - no metals
  - no '.' in canonical SMILES (salts / mixtures dropped)
  - duplicate canonical SMILES collapsed

Everything happens in THIS SCRIPT'S OWN FOLDER: the CSV is written here no
matter which directory you launch the script from.

Licence note: ZINC permits sharing the *results of a search* but not
redistribution of major portions of the database. A seeded random 5,000 is a
small search result, not a major portion -> fine to ship as a labelled sample.
Cite: Irwin et al., "ZINC-22 - A Free Multi-Billion-Scale Database of Tangible
Compounds for Ligand Discovery", J. Chem. Inf. Model. 2023, 63, 1166-1176.

Setup (one-off):
    pip install rdkit

Usage:
    python sample_zinc22.py                 # fetch + sample 5000

    # Optional overrides:
    python sample_zinc22.py --n 1000
    python sample_zinc22.py --batch 1000    # smaller API jobs if the server is slow
    python sample_zinc22.py --subset lead-like

API note (confirmed from the cartblanche22 source, docking-org/cartblanche22):
the random endpoint is an asynchronous Celery job, in three steps:
  1. POST /substance/random.json  with form field `count`  -> {"task": "<jobid>"}
  2. GET  /substance/random/<jobid>.json                   -> {"status": "...",
                                                               "progress": <f>}
     repeated until status == "SUCCESS"
  3. the SUCCESS body's "result" is a JSON *string* (double-encoded) holding the
     list of molecule dicts, so it is parsed twice. Each dict looks like
     {"tranche": "H27P220", "zincid": "ZINCrs...", "SMILES": "COCC..."}.

Because cleaning and de-duplication drop some of what the API returns, the
script requests molecules in batches and keeps going until it has enough unique
clean structures (or runs out of attempts), rather than guessing an oversample
factor up front.
"""

import argparse
import csv
import json
import os
import random
import sys
import time
import urllib.parse
import urllib.request

from rdkit import Chem
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")

# ----------------------------- configuration ------------------------------ #
# Everything is resolved relative to this file, not the shell's cwd, so the
# script can be launched from anywhere and still write its output alongside
# itself.
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

OUT_NAME    = "zinc22_5000.csv"
NAME_PREFIX = "ZINC"
N_SAMPLE    = 5000
RANDOM_SEED = 42

BATCH_SIZE   = 2500         # molecules requested per API job
MAX_BATCHES  = 12           # safety stop, so a bad day cannot loop forever
SUBSET       = None         # optional: "lead-like", "drug-like", "fragment", or None

POLL_TIMEOUT = 600          # max seconds to wait for a single job
POLL_EVERY   = 5            # seconds between status polls
HTTP_TIMEOUT = 60           # per-request timeout

SUBMIT_URL   = "https://cartblanche22.docking.org/substance/random.json"
STATUS_TMPL  = "https://cartblanche22.docking.org/substance/random/{jobid}.json"
HEADERS      = {"User-Agent": "Cartograph/1.0"}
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


# ------------------------------- cleaning --------------------------------- #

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


# --------------------------------- API ------------------------------------ #

def _submit(count, subset):
    """Submit the random job; return the task id (jobid) or None."""
    fields = {"count": count}
    if subset:
        fields["subset"] = subset
    data = urllib.parse.urlencode(fields).encode("utf-8")
    headers = dict(HEADERS)
    headers["Content-Type"] = "application/x-www-form-urlencoded"
    req = urllib.request.Request(SUBMIT_URL, data=data, headers=headers)
    with urllib.request.urlopen(req, timeout=HTTP_TIMEOUT) as resp:
        body = resp.read().decode("utf-8", errors="replace")
    try:
        return json.loads(body).get("task")
    except Exception:
        print(f"    unexpected submit response: {body[:200]!r}")
        return None


def _poll(jobid):
    """Poll the status endpoint until SUCCESS; return the raw 'result' field."""
    url = STATUS_TMPL.format(jobid=jobid)
    deadline = time.time() + POLL_TIMEOUT
    last_progress = -1.0
    while time.time() < deadline:
        req = urllib.request.Request(url, headers=HEADERS)
        try:
            with urllib.request.urlopen(req, timeout=HTTP_TIMEOUT) as resp:
                body = resp.read().decode("utf-8", errors="replace")
            d = json.loads(body)
        except Exception as exc:
            print(f"    poll error ({exc}); retrying ...")
            time.sleep(POLL_EVERY)
            continue

        status = str(d.get("status", "")).upper()
        if status == "SUCCESS":
            return d.get("result")
        if status in ("ERROR", "FAILURE"):
            print(f"    job failed: {d.get('message', 'no message')}")
            return None

        progress = d.get("progress", 0) or 0
        if progress != last_progress:
            if isinstance(progress, float) and progress > 0:
                print(f"    ... status={status or 'PENDING'} progress={progress:.0%}")
            else:
                print(f"    ... status={status or 'PENDING'}")
            last_progress = progress
        time.sleep(POLL_EVERY)

    print("    timed out waiting for the job to finish.")
    return None


def _result_to_records(result):
    """Turn the (double-encoded JSON) 'result' into (zinc_id, smiles) tuples."""
    if result is None:
        return []
    data = result
    if isinstance(data, str):
        try:
            data = json.loads(data)
        except Exception:
            return _parse_delimited(result)
    if isinstance(data, dict):
        for val in data.values():
            if isinstance(val, list):
                data = val
                break
    if not isinstance(data, list):
        return []

    recs = []
    for item in data:
        if not isinstance(item, dict):
            continue
        low = {str(k).lower(): v for k, v in item.items()}
        smi = low.get("smiles")
        zid = low.get("zinc_id") or low.get("zincid") or low.get("sub_id") or NAME_PREFIX
        if smi:
            recs.append((str(zid), str(smi)))
    return recs


def _parse_delimited(text):
    """Fallback parser if 'result' is ever delimited text rather than JSON."""
    recs = []
    for line in str(text).splitlines():
        line = line.strip()
        if not line or line.lower().startswith(("zinc_id", "smiles")):
            continue
        parts = ([p.strip() for p in line.split(",")] if "," in line
                 else line.split("\t") if "\t" in line else line.split())
        if len(parts) < 2:
            continue
        zid = next((p for p in parts if p.upper().startswith("ZINC")), parts[0])
        smi = next((p for p in parts if p != zid), None)
        if smi:
            recs.append((zid, smi))
    return recs


def fetch_batch(count, subset):
    """Run one random job end-to-end; return raw (zinc_id, smiles) tuples."""
    print(f"    submitting random(count={count}) ...")
    try:
        jobid = _submit(count, subset)
    except Exception as exc:
        print(f"    submit failed: {exc}")
        return []
    if not jobid:
        print("    no task id returned.")
        return []
    print(f"    task id: {jobid}")
    result = _poll(jobid)
    recs = _result_to_records(result)
    print(f"    retrieved {len(recs)} molecules")
    return recs


# ------------------------------- sampling --------------------------------- #

def collect_clean(n_wanted, batch_size, max_batches, subset):
    """Fetch batches until n_wanted unique clean molecules are in hand.

    Returns (records, n_raw) where records is a list of (zinc_id, canonical
    smiles) with unique SMILES, in the order they arrived.
    """
    records = []
    seen = set()
    n_raw = 0

    for attempt in range(1, max_batches + 1):
        still_needed = n_wanted - len(records)
        if still_needed <= 0:
            break
        print(f"  batch {attempt} ({len(records)}/{n_wanted} clean so far):")
        raw = fetch_batch(batch_size, subset)
        if not raw:
            print("    empty batch; stopping early.")
            break
        n_raw += len(raw)
        for zid, smi in raw:
            canon = clean_smiles(smi)
            if canon is None or canon in seen:
                continue
            seen.add(canon)
            records.append((zid, canon))

    return records, n_raw


def write_csv(out_path, records):
    with open(out_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["name", "smiles"])
        for name, smi in records:
            w.writerow([name, smi])


def main():
    ap = argparse.ArgumentParser(
        description="Sample random clean molecules with their SMILES from "
                    "ZINC22 (CartBlanche22 random API), into this script's folder."
    )
    ap.add_argument("--out", default=None,
                    help=f"output CSV (default: {OUT_NAME}, written next to this script)")
    ap.add_argument("--n", type=int, default=N_SAMPLE, help="sample size")
    ap.add_argument("--seed", type=int, default=RANDOM_SEED)
    ap.add_argument("--batch", type=int, default=BATCH_SIZE,
                    help="molecules requested per API job")
    ap.add_argument("--max-batches", type=int, default=MAX_BATCHES,
                    help="give up after this many API jobs")
    ap.add_argument("--subset", default=SUBSET,
                    help="optional ZINC subset, e.g. lead-like / drug-like / fragment")
    args = ap.parse_args()

    print("ZINC22 random background set")
    print(f"Working folder: {SCRIPT_DIR}")

    out = args.out or OUT_NAME
    if not os.path.isabs(out):
        out = os.path.join(SCRIPT_DIR, out)

    print(f"  fetching + cleaning structures (sampling {args.n}) ...")
    records, n_raw = collect_clean(args.n, args.batch, args.max_batches, args.subset)

    if not records:
        print("  No molecules returned. If this persists, the API has changed - "
              "see the tranche fallback in this file's footer.")
        return 1

    # The API draw is already random, so this only trims the last batch's
    # overshoot -- seeded so a given pool always yields the same CSV.
    if len(records) > args.n:
        records = random.Random(args.seed).sample(records, args.n)

    write_csv(out, records)

    print(f"  Raw molecules fetched: {n_raw}")
    if len(records) < args.n:
        print(f"  WARNING: only {len(records)} clean molecules available "
              f"(asked for {args.n}) -- try raising --max-batches")
    print(f"  Wrote {len(records)} sampled molecules -> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())


# --------------------------------------------------------------------------- #
# TRANCHE FALLBACK (only if the random API above stops working entirely)
# --------------------------------------------------------------------------- #
# Pick a couple of 2D tranches in the Cartblanche browser, download the .smi.gz
# files into this folder, then:
#   import glob, gzip, os
#   recs = []
#   for path in glob.glob(os.path.join(SCRIPT_DIR, "*.smi.gz")):
#       with gzip.open(path, "rt") as fh:
#           for ln in fh:
#               parts = ln.split()
#               if len(parts) >= 2:
#                   canon = clean_smiles(parts[0])       # (smiles, zinc_id) order
#                   if canon:
#                       recs.append((parts[1], canon))
#   write_csv(os.path.join(SCRIPT_DIR, OUT_NAME), recs[:N_SAMPLE])
