"""Fingerprinting for the UMAP embedding.

Morgan
bits from RDKit's rdFingerprintGenerator API, as a numpy bool array, which
is the form the Jaccard metric wants. The radius, bit count and chirality
setting are in cartograph.config; they are part of the published embedding
and are not per-call arguments. Stereochemistry is excluded by the
FP_INCLUDE_CHIRALITY policy there, stated explicitly rather than inherited
from an RDKit default.
"""

import threading

import numpy as np
from rdkit.Chem import rdFingerprintGenerator

from cartograph.config import FP_BITS, FP_INCLUDE_CHIRALITY, FP_RADIUS
from cartograph.errors import logger, short_smiles
from cartograph.standardise import ANALYSIS, prepared_mol

_local = threading.local()


def _morgan_generator():
    """One generator per worker thread; the settings are fixed by config."""
    gen = getattr(_local, "morgan", None)
    if gen is None:
        gen = rdFingerprintGenerator.GetMorganGenerator(
            radius=FP_RADIUS,
            fpSize=FP_BITS,
            includeChirality=FP_INCLUDE_CHIRALITY,
        )
        _local.morgan = gen
    return gen


def fingerprint_with_reason(smiles):
    """(fp, error_code, error). fp is a numpy bool array, or None on failure."""
    try:
        # The one preparation step. A fingerprint of the sodium salt is not
        # comparable with a fingerprint of the acid, and a wildcard sets bits
        # for an atom that is not there, so both are settled here rather than
        # by each caller. UMAP and Tanimoto share this function, which is why
        # standardising it once covers both.
        mol, result = prepared_mol(smiles, ANALYSIS)
        if mol is None:
            return None, result.error_code, result.error
        fp = _morgan_generator().GetFingerprint(mol)
        return np.array(fp, dtype=bool), None, None
    except Exception:
        # The raw exception is for whoever reads the log; the caller puts this
        # string in front of a chemist, next to the molecule it belongs to.
        logger.exception("Fingerprinting failed for %s", short_smiles(smiles))
        return None, "fingerprint_error", (
            "This molecule was read, but no fingerprint could be built from "
            "it, so it cannot be placed on the map. Check the structure in "
            "the editor, or remove it and calculate again.")


def calculate_molecular_fingerprint(smiles):
    """Morgan fingerprint as numpy bool array for use with jaccard metric."""
    fp, _, _ = fingerprint_with_reason(smiles)
    return fp
