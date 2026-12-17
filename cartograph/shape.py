"""Shape analysis: PMI quality logging, the sphere-apex triangle, and the
pool builder for the shape-focused enumeration.

The
conformer protocol itself is in pmi_core.py, which this module only calls.
"""

import functools
import math

import numpy as np
import rdkit

from cartograph.config import (
    PMI_CACHE_SIZE,
    PMI_DEFAULT_AGGREGATE,
    PMI_DEFAULT_NUM_CONFS,
    log,
)
from cartograph.fragments import FRAGMENT_SOURCES
from cartograph.standardise import (
    ANALYSIS,
    elements_are_supported,
    standardise,
)
from pmi_core import (
    PMI_EMBED_MAX_ITERATIONS,
    PMI_MINIMISE_MAX_ITERS,
    PMI_SEED,
    PmiStatus,
    _check_aggregate,
    conformer_pmi,
)


class PmiCoords(tuple):
    """(npr1, npr2), carrying the conformer ensemble's combined SD as .sd.

    It unpacks, indexes and compares exactly like the plain pair, so every
    caller that does `npr1, npr2 = calculate_pmi(...)` or compares with
    (None, None) is unaffected. .sd is sqrt(npr1_sd**2 + npr2_sd**2) over
    the whole ensemble, whichever aggregate the coordinates come from, or
    None when there is no ensemble.
    """
    def __new__(cls, npr1, npr2, sd=None):
        obj = super().__new__(cls, (npr1, npr2))
        obj.sd = sd
        return obj

    def __getnewargs__(self):
        # Pickle (and copy) through __new__'s own signature.
        return (self[0], self[1], self.sd)


def combined_sd(npr1_sd, npr2_sd):
    """Combined spread of the ensemble in (NPR1, NPR2) space, to 4 dp.

    The population SDs of the two coordinates added in quadrature, so one
    number says how far the conformers wander on the triangle. None when
    either component is missing (no ensemble to describe)."""
    if npr1_sd is None or npr2_sd is None:
        return None
    return round(math.hypot(npr1_sd, npr2_sd), 4)


# ── In-process PMI result cache ──────────────────────────────────────
# The conformer protocol is deterministic — ETKDGv3 with a fixed seed,
# single-threaded embedding, deterministic MMFF/UFF — so the same
# standardised SMILES always yields the same (npr1, npr2), including the
# same (None, None) for a deterministic refusal such as an over-size
# molecule. Memoising it is therefore free of scientific consequence and
# turns a repeat calculation into a dictionary lookup.
#
# The cache is per process and is lost on restart. lru_cache is
# thread-safe; two threads missing on the same key both compute, which is
# acceptable and cheaper than a lock. Exceptions are not cached.
#
# One entry holds both aggregations of one ensemble, as a pair of pairs,
# plus the ensemble's combined SD: ((npr1, npr2) of the lowest-energy
# conformer, (npr1, npr2) ensemble mean, sd). The SD describes the whole
# ensemble, so it is the same for both aggregations.
# The aggregate is not in the key, so one embedding serves both methods, and
# _pmi_for_standardised picks the pair on the way out, so the two methods
# can never be confused for one another.
@functools.lru_cache(maxsize=PMI_CACHE_SIZE)
def _cached_pmi(std_smiles, num_confs, seed, embed_iters, min_iters, rdkit_version):
    # Protocol parameters are part of the key so a future change to the
    # conformer count (or an RDKit upgrade) can never return a stale value.
    # conformer_pmi is called with only num_confs and seed, so the iteration
    # counts are carried in the key alone.
    result = conformer_pmi(std_smiles, num_confs=num_confs, seed=seed)
    return (result.coordinates_for("lowest"), result.coordinates_for("mean"),
            combined_sd(result.npr1_sd, result.npr2_sd))


def _pmi_for_standardised(std_smiles, num_confs=PMI_DEFAULT_NUM_CONFS,
                          aggregate=PMI_DEFAULT_AGGREGATE):
    """Cached PMI for an already-standardised SMILES.

    Keyed on the standardised structure, never on raw input: standardisation
    and the rejection gates in front of the conformer generator must run on
    every call, and they are cheap next to embedding 30 conformers.

    num_confs selects the conformer count; it is already part of the cache
    key, so the two settings never share an entry. aggregate ("lowest" or
    "mean") selects which of the entry's two pairs is returned.
    """
    _check_aggregate(aggregate)
    lowest, mean, sd = _cached_pmi(std_smiles, num_confs, PMI_SEED,
                                   PMI_EMBED_MAX_ITERATIONS,
                                   PMI_MINIMISE_MAX_ITERS, rdkit.__version__)
    return PmiCoords(*(mean if aggregate == "mean" else lowest), sd=sd)


def pmi_cache_stats():
    """Hit/miss counters for the in-process PMI cache, for /heavy_stats."""
    info = _cached_pmi.cache_info()
    return {"hits": info.hits, "misses": info.misses,
            "size": info.currsize, "max_size": info.maxsize}


def standardised_pmi(smiles, num_confs=PMI_DEFAULT_NUM_CONFS,
                     aggregate=PMI_DEFAULT_AGGREGATE):
    """calculate_pmi() on the standardised structure. (npr1, npr2) or (None, None).

    pmi_core.py owns the conformer protocol and is kept unchanged, so the
    preparation happens here, in front of it, rather than inside it.
    Every PMI route in the application goes through this function, which is
    what makes a shape coordinate comparable with a fingerprint and a
    descriptor computed from the same input.

    Two things are settled before the conformer generator ever runs:

      * A wildcard is rejected. It would otherwise be embedded as a
        zero-valence pseudo-atom and would sit in the principal-moment
        calculation as though it were a real atom.
      * An out-of-list element is rejected BEFORE the MMFF-to-UFF fallback
        is reached. UFF has parameters for most of the periodic table and
        will return a confident geometry for a coordination compound; the
        NPR values derived from it would land on the shape triangle looking
        exactly like data. The gate has to come first, not after MMFF fails.

    num_confs is the conformer count for this call, and aggregate how the
    ensemble is reduced to one point ("lowest" or "mean"). Both default to
    the app's default PMI method (PMI_DEFAULT_METHOD in cartograph.config).
    """
    _check_aggregate(aggregate)
    result = standardise(smiles, ANALYSIS)
    if not result.ok:
        log(f"PMI rejected: {result.error_code}: {str(smiles)[:60]}")
        return None, None

    # Belt and braces on the fallback gate. standardise() has already
    # applied the element policy; this states the dependency at the point
    # where breaking it would be silent rather than loud.
    if not elements_are_supported(result.mol):
        log(f"PMI rejected: unsupported element: {str(smiles)[:60]}")
        return None, None

    return _pmi_for_standardised(result.smiles, num_confs=num_confs,
                                 aggregate=aggregate)


def standardised_pmi_with_report(smiles, num_confs=PMI_DEFAULT_NUM_CONFS,
                                 aggregate=PMI_DEFAULT_AGGREGATE):
    """((npr1, npr2), StandardisationResult) for callers that must explain
    a dropped molecule rather than silently returning fewer points.

    num_confs and aggregate are as for standardised_pmi(), and default to the
    app's default PMI method."""
    _check_aggregate(aggregate)
    result = standardise(smiles, ANALYSIS)
    if not result.ok or not elements_are_supported(result.mol):
        return (None, None), result
    return _pmi_for_standardised(result.smiles, num_confs=num_confs,
                                 aggregate=aggregate), result


def pmi_with_quality(smiles, num_confs=PMI_DEFAULT_NUM_CONFS,
                     aggregate=PMI_DEFAULT_AGGREGATE):
    """conformer_pmi() plus a log line whenever the ensemble was anything
    other than cleanly converged, so degraded results are visible on the
    server console rather than only in the returned metadata.

    num_confs defaults to the app's default PMI method. The full PmiResult
    carries both aggregations; aggregate is checked here and names the one
    the caller will read, via result.coordinates_for(aggregate)."""
    _check_aggregate(aggregate)
    result = conformer_pmi(smiles, num_confs=num_confs)
    if result.status != PmiStatus.OK:
        log(f"PMI {result.status}: {smiles[:60]} -> {result.summary()}")
    return result


# ── Spherical triangle calculation ───────────────────────────────────
def calculate_spherical_triangle(df, percentile):
    npr1     = df["NPR1"].values
    npr2     = df["NPR2"].values
    n_points = len(npr1)
    target   = int(np.ceil(n_points * percentile / 100))

    print(f"Target points for {percentile}% triangle: {target} of {n_points}")

    def get_vertices(t):
        sphere        = np.array([1.0, 1.0])
        rod           = np.array([0.0, 1.0])
        disc          = np.array([0.5, 0.5])
        top_vertex    = sphere + t * (rod  - sphere)
        bottom_vertex = sphere + t * (disc - sphere)
        return sphere, top_vertex, bottom_vertex

    def count_points_in_triangle(t):
        sphere, top_v, bottom_v = get_vertices(t)
        v0    = bottom_v - sphere
        v1    = top_v    - sphere
        count = 0
        for i in range(n_points):
            p     = np.array([npr1[i], npr2[i]]) - sphere
            d00   = np.dot(v0, v0)
            d01   = np.dot(v0, v1)
            d11   = np.dot(v1, v1)
            d20   = np.dot(p,  v0)
            d21   = np.dot(p,  v1)
            denom = d00 * d11 - d01 * d01
            if abs(denom) < 1e-10:
                continue
            u = (d11 * d20 - d01 * d21) / denom
            v = (d00 * d21 - d01 * d20) / denom
            if u >= 0 and v >= 0 and (u + v) <= 1:
                count += 1
        return count

    lo, hi = 0.0, 1.0
    for _ in range(50):
        mid   = (lo + hi) / 2
        count = count_points_in_triangle(mid)
        if count < target:
            lo = mid
        else:
            hi = mid
        if abs(hi - lo) < 1e-6:
            break

    t = hi
    sphere, top_v, bottom_v = get_vertices(t)
    final_count = count_points_in_triangle(t)

    print(f"Final triangle contains {final_count} points (target: {target}), t={t:.4f}")

    return {
        "vertices": [
            sphere.tolist(),
            top_v.tolist(),
            bottom_v.tolist()
        ],
        "count":  final_count,
        "target": target,
        "t":      t
    }


def _build_shape_pool(library_keys):
    """Union the selected building-block libraries into a single de-duplicated
    fragment pool for a one-R-group enumeration. Each fragment is tagged with
    the group and mode it came from so the results table can show its reaction
    class. De-duplication is by fragment SMILES, so a building block listed
    under two selected modes is only enumerated once."""
    bb   = FRAGMENT_SOURCES["building_blocks"]["libraries"]
    pool = []
    seen = set()
    for lib_key in library_keys:
        frags = bb.get(lib_key)
        if not frags:
            continue
        group, _, mode = lib_key.partition("::")
        for frag in frags:
            smi = frag["smiles"]
            if smi in seen:
                continue
            seen.add(smi)
            pool.append({
                "name":   frag["name"],
                "smiles": smi,
                "group":  group,
                "mode":   mode,
            })
    return pool
