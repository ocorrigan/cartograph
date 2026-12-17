"""Background dataset discovery and startup loading.

The three
loaded_* dictionaries are populated once at import and then only read, so
server re-exports the same objects rather than copies.
loaded_pmi_variants holds the base PMI frame itself as its
PMI_BACKGROUND_BASE_METHOD entry, not a copy.
"""

import glob
import os

import numpy as np

from cartograph.config import (
    DATA_DIR,
    PMI_BACKGROUND_BASE_METHOD,
    PMI_METHODS,
    UMAP_NEIGHBOUR_OPTIONS,
    UMAP_PARAMS,
)
from cartograph.io_utils import safe_read_csv


# ── Dataset configurations ───────────────────────────────────────────
# Background datasets are auto-discovered from DATA_DIR. Each dataset is a
# trio of CSVs sharing a stem:
#     {stem}_pmi.csv     NPR1, NPR2 (+ smiles/name for hover)
#     {stem}_props.csv   MW, clogP, QED, ... (PROP_COLUMNS)
#     {stem}_umap.csv    umap1, umap2, smiles
# Drop a new trio into DATA_DIR and restart — no code change needed.

# Optional pretty labels; any stem not listed falls back to a title-cased name.
# The order here is also the order datasets appear in the dropdowns.
DATASET_LABELS = {
    "chembl_approved_drugs_1000":       "ChEMBL Approved Drugs",
    "chembl_natural_products_1000":     "ChEMBL Natural Products",
    "zinc22_1000":                      "ZINC22",
    "gdb13_1000":                       "Generated Database (GDB)",
    "nci_open_1000":                    "NCI Open",
    "dos_del_1000":                     "Diversity Oriented Synthesis (DOS) DEL",
    "kindel_1000":                      "KinDEL (DDR1, MAPK14)",
}

def pretty_label(stem):
    return DATASET_LABELS.get(stem, stem.replace("_", " ").title())

def discover_dataset_keys(suffix):
    """Return dataset stems found in DATA_DIR for a given suffix (pmi/props/umap)."""
    keys = []
    for path in sorted(glob.glob(os.path.join(DATA_DIR, f"*_{suffix}.csv"))):
        stem = os.path.basename(path)[: -len(f"_{suffix}.csv")]
        keys.append(stem)
    return keys

PROP_COLUMNS = ["MW", "clogP", "QED", "aromatic_rings", "rot_bonds",
                 "TPSA", "Fsp3", "HBD", "HBA", "bertz"]

# ── Load PMI datasets on startup ─────────────────────────────────────
loaded_datasets = {}

# Each base file's smiles column as it was on disk, before the NaN rows were
# dropped: the PMI variants below are checked against this, row for row.
_pmi_base_smiles = {}


def _smiles_column(df):
    """The column holding a PMI file's SMILES, or None. The /dataset route
    accepts "smiles" or "Smiles", so the variant check does too."""
    for name in ("smiles", "Smiles"):
        if name in df.columns:
            return name
    return None


def _prepare_pmi_frame(df):
    """Clean a PMI frame for serving: infinities become NaN, rows without
    both NPRs are dropped, and dist_to_sphere is added for the spherical
    triangles. Applied to each file on its own, so a molecule one method
    failed on drops out of that method's set only."""
    df = df.replace([np.inf, -np.inf], np.nan)
    df = df.dropna(subset=["NPR1", "NPR2"])
    df["dist_to_sphere"] = np.sqrt(
        (df["NPR1"] - 1.0) ** 2 + (df["NPR2"] - 1.0) ** 2
    )
    return df


for key in discover_dataset_keys("pmi"):
    df = safe_read_csv(os.path.join(DATA_DIR, f"{key}_pmi.csv"),
                       required_cols=["NPR1", "NPR2"])
    if df is None:
        continue
    column = _smiles_column(df)
    _pmi_base_smiles[key] = (df[column].reset_index(drop=True)
                             if column else None)
    df = _prepare_pmi_frame(df)
    loaded_datasets[key] = df
    print(f"Loaded {key}_pmi.csv: {len(df)} molecules")

# ── PMI method variants ──────────────────────────────────────────────
# The same background molecules scored by the other live PMI methods, so the
# PMI page can draw its background with the method its own molecules use.
# {stem}_pmi.csv is the published protocol (PMI_BACKGROUND_BASE_METHOD,
# c30_lowest) and keeps its name; the others are {stem}_pmi_{method}.csv,
# written by precompute_datasets.py --pmi-variants. That suffix does not end
# in _pmi.csv, so the discovery glob above can never take a variant for a
# new dataset stem.
#
# As with the UMAP layouts, a variant is only usable if it holds exactly the
# base file's molecules in the same order, so the smiles columns are compared
# row for row (before either drops a failed row) and a mismatch is refused
# rather than repaired. NaN rows are then dropped per variant: a molecule
# that embedded at 30 conformers but not at 10 is missing from the c10 sets
# only.
loaded_pmi_variants = {}


def pmi_variant_filename(key, method_id):
    """The file a dataset's background set for one PMI method lives in."""
    if method_id == PMI_BACKGROUND_BASE_METHOD:
        return f"{key}_pmi.csv"
    return f"{key}_pmi_{method_id}.csv"


for key, base_df in loaded_datasets.items():
    variants = {PMI_BACKGROUND_BASE_METHOD: base_df}
    base_smiles = _pmi_base_smiles.get(key)

    for method_id in PMI_METHODS:
        if method_id == PMI_BACKGROUND_BASE_METHOD:
            continue
        filename = pmi_variant_filename(key, method_id)
        path = os.path.join(DATA_DIR, filename)
        if not os.path.exists(path):
            continue
        df = safe_read_csv(path, required_cols=["NPR1", "NPR2"])
        if df is None:
            continue
        column = _smiles_column(df)
        if base_smiles is None or column is None or not (
                df[column].reset_index(drop=True).equals(base_smiles)):
            print(f"Warning: {filename} does not match {key}_pmi.csv "
                  f"molecule for molecule; skipping this PMI method")
            continue
        df = _prepare_pmi_frame(df)
        variants[method_id] = df
        print(f"Loaded {filename}: {len(df)} molecules ({method_id})")

    loaded_pmi_variants[key] = variants

# ── Load properties datasets ─────────────────────────────────────────
loaded_props_datasets = {}

for key in discover_dataset_keys("props"):
    df = safe_read_csv(os.path.join(DATA_DIR, f"{key}_props.csv"),
                       required_cols=["smiles"] + PROP_COLUMNS)
    if df is None:
        continue
    df = df.replace([np.inf, -np.inf], np.nan)
    loaded_props_datasets[key] = df
    print(f"Loaded {key}_props.csv: {len(df)} molecules")

# ── Load UMAP background datasets ────────────────────────────────────
loaded_umap_datasets = {}

for key in discover_dataset_keys("umap"):
    df = safe_read_csv(os.path.join(DATA_DIR, f"{key}_umap.csv"),
                       required_cols=["umap1", "umap2", "smiles"])
    if df is None:
        print(f"  (regenerate {key}_umap.csv with precompute_datasets.py)")
        continue
    df = df.dropna(subset=["umap1", "umap2"])
    loaded_umap_datasets[key] = df
    print(f"Loaded {key}_umap.csv: {len(df)} molecules")

# ── Alternative UMAP layouts ─────────────────────────────────────────
# The same background molecules embedded at a different n_neighbors, so the
# UMAP page can offer Local / Balanced / Global without refitting anything
# at request time. {stem}_umap.csv is the n=15 layout and keeps its name;
# the others are {stem}_umap_n{N}.csv, a suffix the *_umap.csv discovery
# glob above deliberately does not match, so a variant can never be mistaken
# for a new dataset stem.
#
# A variant is only usable if it embeds exactly the molecules the base file
# does, in the same order: the page draws one layout and labels it with the
# other's molecules otherwise, which would look entirely plausible. The
# smiles column is therefore compared row for row, and a mismatch is
# refused rather than repaired.
loaded_umap_variants = {}

for key, base_df in loaded_umap_datasets.items():
    variants = {UMAP_PARAMS["n_neighbors"]: base_df}

    for n in UMAP_NEIGHBOUR_OPTIONS:
        if n == UMAP_PARAMS["n_neighbors"]:
            continue
        filename = f"{key}_umap_n{n}.csv"
        path = os.path.join(DATA_DIR, filename)
        if not os.path.exists(path):
            continue
        df = safe_read_csv(path, required_cols=["umap1", "umap2", "smiles"])
        if df is None:
            continue
        df = df.dropna(subset=["umap1", "umap2"])
        if not df["smiles"].reset_index(drop=True).equals(
                base_df["smiles"].reset_index(drop=True)):
            print(f"Warning: {filename} does not match {key}_umap.csv "
                  f"molecule for molecule; skipping this layout")
            continue
        variants[n] = df
        print(f"Loaded {filename}: {len(df)} molecules (n_neighbors={n})")

    loaded_umap_variants[key] = variants

# ── Incomplete trios ─────────────────────────────────────────────────
# Each suffix is discovered on its own, so a stem that lacks one file still
# loads the others and appears in only some tools' dropdowns. Say so at
# startup. This only warns; which datasets are exposed is unchanged.
_loaded_by_suffix = {
    "pmi":   loaded_datasets,
    "props": loaded_props_datasets,
    "umap":  loaded_umap_datasets,
}
for key in sorted(set().union(*_loaded_by_suffix.values())):
    missing = [f"{key}_{suffix}.csv"
               for suffix, loaded in _loaded_by_suffix.items() if key not in loaded]
    if missing:
        print(f"Warning: dataset {key} is incomplete: missing {', '.join(missing)}")
