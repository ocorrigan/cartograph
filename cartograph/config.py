"""
cartograph.config — every tunable the backend reads at import time.

One place to look for the limits that bound a request, the concurrency
settings, the fragment-cache versions and the fixed analysis parameters.
Nothing here imports from the rest of the package, so any module may import
it without a cycle.

The os.environ lookups are written exactly as they were in server.py: a
deployment may set CARTOGRAPH_WORKERS and CARTOGRAPH_HEAVY_TIMEOUT, and
they are read once at import. CARTOGRAPH_PROFILE (full or web) is read the
same way, before the worker count, which it can cap.
"""

import os

# ── Debug logging ────────────────────────────────────────────────────
# Flip DEBUG to True to print the verbose per-request enumeration
# diagnostics to the server console. Off by default so a normal run
# doesn't spam the terminal.
DEBUG = False


def log(*args):
    if DEBUG:
        print(*args)


# ── Resource limits & concurrency ────────────────────────────────────
# Caps that bound how much work any single request can ask for. Tune to
# the host. These protect the server from both accidental and malicious
# oversized requests.
MAX_PRODUCTS        = 1000    # ceiling on enumeration target
# MAX_PMI_PRODUCTS, the PMI-page ceiling, is set per profile: see below
# _PROFILE_SETTINGS.
MAX_SMILES_LEN      = 2000    # reject absurdly long SMILES strings
MAX_CYCLE_MOLECULES = 1000    # ceiling on molecules sent to a UMAP/bulk call
MAX_UMAP_TOTAL_MOLECULES = 5000  # all cycles combined, one UMAP call
MAX_UMAP_POINTS     = 20000   # background + cycle combined ceiling for a UMAP fit
MIN_UMAP_POINTS     = 5       # below this a UMAP embedding is not meaningful
MAX_LIST_SMILES_LEN = 2000    # per-item character cap inside bulk / UMAP lists

# Client-side CSV ceilings. A longer file is truncated with a warning
# rather than refused, so a chemist with a 5000-row catalogue still gets
# a usable plot from the first N rows.
MAX_CSV_ROWS     = 1000   # UMAP and Properties
# MAX_CSV_ROWS_PMI follows MAX_PMI_PRODUCTS, so is defined beside it below.


# Image / SVG rendering caps. These bound the work the drawing and PDF
# endpoints can be asked to do, so an oversized request can't exhaust memory.
MIN_IMG_DIM     = 50          # smallest sensible molecule image edge (px)
MAX_IMG_DIM     = 2000        # largest molecule image edge (px)

# ── SVG / PDF export limits ──────────────────────────────────────────
# These bound the two endpoints that turn client-supplied SVG into raster or
# PDF output. They are the most memory-hungry paths in the app: a few hundred
# bytes of SVG can declare a canvas of billions of pixels, and rasterising it
# allocates 4 bytes each. Every limit below is checked *before* any pixels are
# produced. See "Export limits" in the README for tuning guidance.
#
# Sizes are in bytes of UTF-8, never in characters: len() on a str counts code
# points, so a 3-million-character string of astral-plane characters is 12 MB.
MAX_SVG_REQUEST_BYTES = 16_000_000  # whole request body, refused before parsing
MAX_SVG_BYTES         = 2_000_000   # one SVG document
MAX_TOTAL_SVG_BYTES   = 12_000_000  # sum of all SVGs in a combine request
MAX_COMBINE_SVGS      = 100         # most SVGs combine_svgs will tile at once


# Per-image geometry, applied to the dimensions the SVG itself declares.
MAX_SVG_DIM         = 5_000         # longest edge of one SVG, in CSS px
MAX_SVG_PIXELS      = 25_000_000    # area of one rasterised tile
MAX_COMBINED_PIXELS = 100_000_000   # ceiling on the combined canvas area
COMBINE_SCALE       = 3             # supersampling factor for combined output


# ── Deployment profile ───────────────────────────────────────────────
# One codebase, two profiles, chosen at startup by CARTOGRAPH_PROFILE:
#
#   full  the private download. Every PMI method, Most 3D Products, and as
#         many heavy workers as CARTOGRAPH_WORKERS asks for. The default, so
#         a downloaded copy works with no setup.
#   web   the hosted version. Only the 10-conformer PMI methods, no Most 3D
#         Products (an exhaustive 3D scoring of up to MAX_SHAPE_PRODUCTS
#         molecules), and never more than WEB_MAX_WORKERS heavy workers.
#
# Resolved once, here, before HEAVY_WORKERS below, so the executor in
# concurrency.py and rolling_heavy's default width are sized for the profile.
# The server enforces the profile; the UI only mirrors it (/app_config).
# An unknown value stops the server at import rather than guessing.
PROFILES = ("full", "web")
PROFILE = os.environ.get("CARTOGRAPH_PROFILE", "").strip().lower() or "full"
if PROFILE not in PROFILES:
    raise RuntimeError(
        f"CARTOGRAPH_PROFILE={os.environ.get('CARTOGRAPH_PROFILE')!r} is not a "
        f"known profile; use one of {list(PROFILES)} (unset means 'full')"
    )

# The heavy-worker ceiling the web profile never exceeds.
WEB_MAX_WORKERS = 2

# Per profile: the PMI methods a request may use (by PMI_METHODS id, below),
# the background sets /dataset* may serve, the defaults for each, and the
# optional features. Method ids are listed in PMI_METHODS display order.
_PROFILE_SETTINGS = {
    "full": {
        "pmi_methods":        ("c10_lowest", "c10_mean", "c30_lowest", "c30_mean"),
        "default_pmi_method": "c30_mean",
        "background_methods": ("c10_lowest", "c10_mean", "c30_lowest", "c30_mean"),
        "default_background_method": "c30_mean",
        "features":           {"most_3d": True},
        "max_pmi_products":   1000,
    },
    "web": {
        "pmi_methods":        ("c10_lowest", "c10_mean"),
        "default_pmi_method": "c10_mean",
        "background_methods": ("c10_lowest", "c10_mean"),
        "default_background_method": "c10_mean",
        "features":           {"most_3d": False},
        "max_pmi_products":   200,
    },
}
_PROFILE = _PROFILE_SETTINGS[PROFILE]
FEATURES = dict(_PROFILE["features"])

# Ceiling on PMI-page work: one enumeration run, one bulk PMI request, and
# the molecules one PMI cycle may hold. Every product is conformer-scored,
# so the hosted profile caps it lower than the private download.
MAX_PMI_PRODUCTS = _PROFILE["max_pmi_products"]
MAX_CSV_ROWS_PMI = MAX_PMI_PRODUCTS    # PMI CSV upload: one row, one scored molecule


# UMAP and enumeration are CPU-bound. Run them in a dedicated thread pool and
# gate concurrency with a semaphore so a burst of requests queues instead of
# spawning unbounded heavy jobs and starving the event loop. The worker count
# can be raised on a bigger host via the CARTOGRAPH_WORKERS environment variable
# without touching the code. In the web profile it defaults to WEB_MAX_WORKERS
# and is clamped to it, with a startup warning if the environment asked for
# more.
if PROFILE == "web":
    _requested_workers = max(1, int(os.environ.get("CARTOGRAPH_WORKERS",
                                                   str(WEB_MAX_WORKERS))))
    HEAVY_WORKERS = min(_requested_workers, WEB_MAX_WORKERS)
    if _requested_workers > WEB_MAX_WORKERS:
        print(f"Warning: CARTOGRAPH_WORKERS={_requested_workers} is above the "
              f"web profile's ceiling; using {WEB_MAX_WORKERS} heavy workers")
else:
    HEAVY_WORKERS = max(1, int(os.environ.get("CARTOGRAPH_WORKERS", "6")))

# How many callers may wait for a worker before the server starts refusing
# work. Without a ceiling the wait queue is the only thing bounded by nothing:
# each queued caller holds its request body, its parsed molecules and its
# connection, so an unbounded queue converts a CPU limit into a memory limit
# and every client waits for a reply that is minutes away.
HEAVY_MAX_QUEUE = max(HEAVY_WORKERS,
                      int(os.environ.get("CARTOGRAPH_MAX_QUEUE", str(HEAVY_WORKERS * 16))))

# How many heavy streaming runs (/enumerate, /enumerate_shape,
# /enumerate_props, /calculate_bulk_pmi_stream) may be open at once. A run is
# admitted, or refused with a 503, before its stream starts, so overload is
# never discovered mid-run; an admitted run's jobs then skip the queue cap
# above, which bounds this work at HEAVY_MAX_STREAMS x HEAVY_WORKERS jobs.
HEAVY_MAX_STREAMS = max(1, int(os.environ.get(
    "CARTOGRAPH_MAX_STREAMS", "3" if PROFILE == "web" else "8")))

# Wall-clock ceiling for one unit of heavy work. See the caveat on
# HeavyExecutor.run: this bounds how long a *caller* waits, not how long the
# C++ call runs.
HEAVY_TIMEOUT_SECONDS = float(os.environ.get("CARTOGRAPH_HEAVY_TIMEOUT", "120"))

# The light pool: millisecond-scale 2D depiction only (/mol_image). It is kept
# separate from the heavy pool so a gallery of structure images never queues
# behind conformer generation, and a burst of images never fills the heavy
# queue and turns a PMI run away with a 503. Its queue is deep because each
# job is a single drawing. Nothing slower than a 2D drawing may run on it, or
# it becomes a second, unaccounted heavy pool.
LIGHT_WORKERS = max(1, int(os.environ.get("CARTOGRAPH_LIGHT_WORKERS", "2")))
LIGHT_MAX_QUEUE = max(LIGHT_WORKERS,
                      int(os.environ.get("CARTOGRAPH_LIGHT_MAX_QUEUE", "256")))
LIGHT_TIMEOUT_SECONDS = float(os.environ.get("CARTOGRAPH_LIGHT_TIMEOUT", "15"))

# Entries in the in-process PMI result cache (standardised SMILES -> NPRs).
# ~200 bytes each; 50 000 entries is roughly 10 MB. 0 disables the cache.
PMI_CACHE_SIZE = max(0, int(os.environ.get("CARTOGRAPH_PMI_CACHE_SIZE", "50000")))

# How live PMI reduces a conformer ensemble to one point: the lowest-energy
# conformer (the published protocol, and pmi_core's own default) or the
# unweighted ensemble mean. Same values as pmi_core.PMI_AGGREGATES.
PMI_AGGREGATE_OPTIONS = ("lowest", "mean")

# The live PMI methods a request may ask for, as (num_confs, aggregate)
# pairs. Background {stem}_pmi.csv files are always the published protocol
# (PMI_NUM_CONFS, "lowest") whatever is chosen here; the other methods'
# background sets are separate files (PMI_BACKGROUND_BASE_METHOD below).
PMI_METHODS = {            # id -> (num_confs, aggregate)
    "c10_lowest": (10, "lowest"), "c10_mean": (10, "mean"),
    "c30_lowest": (30, "lowest"), "c30_mean": (30, "mean"),
}

# The methods this profile lets a request use. A known method outside this
# set is refused with a 400 that names the allowed ones (ProfileRefusal in
# server.py); anything else is a 422 validation error as before.
ALLOWED_PMI_METHODS = tuple(_PROFILE["pmi_methods"])

# User-selectable conformer counts for live PMI, derived from the allowed
# methods so the num_confs validator follows the profile. PMI_NUM_CONFS
# (pmi_core.py) stays the published protocol; background *_pmi.csv files
# are always generated at that value. 10 is the quick option in the UI.
PMI_CONF_OPTIONS = tuple(sorted({PMI_METHODS[m][0] for m in ALLOWED_PMI_METHODS}))

# Every conformer count any method uses, whatever the profile allows. A
# count in here but not in PMI_CONF_OPTIONS is a profile refusal (400), not
# a malformed request (422).
PMI_KNOWN_CONF_OPTIONS = tuple(sorted({pair[0] for pair in PMI_METHODS.values()}))

# The app-level default: what a request that omits num_confs and aggregate
# gets. It comes from the profile (c30_mean in full, c10_mean in web); the
# request models and shape.py derive from it.
PMI_DEFAULT_METHOD = _PROFILE["default_pmi_method"]
PMI_DEFAULT_NUM_CONFS, PMI_DEFAULT_AGGREGATE = PMI_METHODS[PMI_DEFAULT_METHOD]


# Background PMI sets, by the same method ids. {stem}_pmi.csv is the
# published protocol, so it is the PMI_BACKGROUND_BASE_METHOD layer; every
# other method is {stem}_pmi_{method}.csv, written by
# precompute_datasets.py --pmi-variants for the same molecules in the same
# order. ALLOWED_BACKGROUND_METHODS is what /dataset/{key} accepts and
# DEFAULT_BACKGROUND_METHOD what it serves when the request names none. Like
# PMI_DEFAULT_METHOD, both come from the profile. The base file is always
# loaded (it is the dataset's frame), even when the profile does not serve it.
PMI_BACKGROUND_BASE_METHOD = "c30_lowest"
ALLOWED_BACKGROUND_METHODS = tuple(_PROFILE["background_methods"])
DEFAULT_BACKGROUND_METHOD = _PROFILE["default_background_method"]


def pmi_method_id(num_confs, aggregate):
    """The PMI_METHODS id for a (num_confs, aggregate) pair, or None when the
    pair is not a known method. Whether the profile allows it is
    ALLOWED_PMI_METHODS' business."""
    for method_id, pair in PMI_METHODS.items():
        if pair == (num_confs, aggregate):
            return method_id
    return None


def profile_summary():
    """The one startup line that says which profile is running."""
    methods = ", ".join(ALLOWED_PMI_METHODS)
    most_3d = "on" if FEATURES["most_3d"] else "off"
    workers = "heavy worker" if HEAVY_WORKERS == 1 else "heavy workers"
    return (f"Cartograph profile: {PROFILE} ({HEAVY_WORKERS} {workers}; "
            f"PMI methods {methods}; Most 3D {most_3d})")


# ── Fragment cache ───────────────────────────────────────────────────
# The cache directory is disposable generated state; the two version
# numbers are part of every cache key, so bumping either invalidates every
# entry on disk. Do not bump them for a refactor.
FRAGMENT_CACHE_DIR = "fragment_cache"
USE_FRAGMENT_CACHE = True   # set False to always re-parse the CSVs from scratch
CACHE_SCHEMA_VERSION = 2
VALIDATION_POLICY_VERSION = 1

# ── Data discovery ───────────────────────────────────────────────────
# Resolved relative to the process working directory, not the module, which
# works because uvicorn is launched from the project root.
DATA_DIR = "Background_Datasets"

# ── Fingerprints and the UMAP fit ────────────────────────────────────
FP_RADIUS = 2
FP_BITS   = 2048
# Stereochemistry in the Morgan fingerprint. Deliberately False (a decision,
# not an inherited RDKit default). Enantiomers, and stereoisomers that differ
# only at tagged centres, therefore get identical bits: they share a UMAP point
# and score Tanimoto 1.0. This matches the PMI path, where
# canonical_enantiomer_smiles() collapses enantiomers, and keeps the map robust
# to libraries that draw stereochemistry inconsistently (a defined centre and
# the same centre left undefined would otherwise diverge). Setting True would
# still not separate ring cis/trans isomers (e.g. 4-aminocyclohexanol).
# This is part of the published embedding: changing it invalidates every
# background _umap.csv, and they must be regenerated in the same change.
FP_INCLUDE_CHIRALITY = False

UMAP_PARAMS = {
    "n_neighbors":  15,
    "min_dist":     0.1,
    "n_components": 2,
    "metric":       "jaccard",
    "random_state": 42,
}

# User-selectable UMAP neighbourhood sizes. UMAP_PARAMS["n_neighbors"] (15)
# stays the default and the published setting. 5 = "Local", 30 = "Global".
UMAP_NEIGHBOUR_OPTIONS = (5, 15, 30)

# ── Enumeration tunables ─────────────────────────────────────────────
MAX_FRAGS_PER_RGROUP = 1000    # floor on the per-R-group fragment pool
FRAG_POOL_MULTIPLIER = 5   # pool holds ~5x as many combinations as products asked for
ATTEMPT_MULTIPLIER   = 10     # try up to N x the (clamped) target before giving up
STALL_LIMIT          = 1000   # stop after this many consecutive unproductive tries

# Seed for the fragment sampler. None means fresh entropy per run, so
# enumerating the same scaffold twice explores a different slice of the
# combinatorial space each time. This is documented behaviour, not an
# oversight: re-running is how a chemist sees more of the library.
#
# Seeded enumeration is opt-in, per request: an enumeration request may carry
# its own `seed`, which overrides this default for that run only. A seeded run
# gives each R-group its own random stream, derived from (seed, R-group label),
# so two scaffolds enumerated with the same seed and the same libraries draw
# the same building blocks at each R-group label (see ProductEnumerator).
ENUM_SEED            = None

# The seed the UI pre-fills when the user switches to seeded enumeration. It is
# a starting value only; the server never applies it to a request on its own.
DEFAULT_ENUM_SEED    = 42

# Bounds of a request's seed: an unsigned 32-bit integer.
ENUM_SEED_MAX        = 2**32 - 1

# ── Shape enumeration ────────────────────────────────────────────────
MAX_SHAPE_PRODUCTS  = 5000    # hard ceiling on the exhaustive pool size
SHAPE_WARN_PRODUCTS = 1500    # pools above this are slow; the UI warns first

# ── Molecule standardisation ─────────────────────────────────────────
# Every route that measures a molecule - PMI, fingerprints, Tanimoto,
# descriptors, images, enumeration products - prepares it through
# cartograph.standardise first, so a number computed on one route is
# comparable with the same number computed on another.
#
# The step ORDER below is fixed and is part of the policy. It is not an
# implementation detail and must not be reordered to make a test pass:
#
#   1. parse                 SMILES -> mol, no sanitisation yet
#   2. sanitise              valence errors surface here and reject
#   3. normalise             functional groups to canonical forms
#   4. metal disconnection   ionic metal-ligand bonds broken
#   5. salt / fragment       counterions removed, largest fragment kept
#   6. element check         AFTER 5, so a sodium salt of an organic acid
#                            is not rejected for its counterion
#   7. isotope stripping     2H -> H, 13C -> C
#   8. neutralisation        charges balanced where chemically sensible
#   9. tautomer canonicalise the tautomer, do not enumerate alternatives
#  10. dummy-atom policy     reject, or cap with hydrogen, per route
#  11. re-canonicalise       final SMILES
#
# Steps 6 and 10 are gates: they reject rather than transform. Everything
# else rewrites the molecule and records a warning describing what changed.

# Bump when any policy below changes in a way that alters an output value.
# This is NOT CACHE_SCHEMA_VERSION and NOT VALIDATION_POLICY_VERSION; those
# two are protected and key the fragment cache. This one describes the
# chemistry and belongs in the provenance of a result.
STANDARDISATION_POLICY_VERSION = 1

STD_SANITIZE            = True   # step 2; False only to inspect raw input
STD_NORMALISE           = True   # step 3; nitro groups, azides, sulfoxides
STD_DISCONNECT_METALS   = True   # step 4; before the largest-fragment pick
STD_STRIP_SALTS         = True   # step 5; RDKit's default salt list
STD_LARGEST_FRAGMENT    = True   # step 5; keep the biggest organic piece
STD_STRIP_ISOTOPES      = True   # step 7; 13C-labelled and unlabelled agree
STD_NEUTRALISE          = True   # step 8; a carboxylate and its acid agree
STD_CANONICAL_TAUTOMER  = False  # step 9; see the note below
STD_RETAIN_STEREO       = True   # never discard a stereocentre silently

# Tautomer canonicalisation is OFF by default and that is a deliberate
# scientific choice, not an oversight. RDKit's canonical tautomer is a
# scoring convention, not a statement about which form predominates in
# solution, and switching it on moves NPR coordinates for any molecule
# whose canonical form differs from the one drawn. Turning it on changes
# published values and requires regenerating every background dataset,
# so it is opt-in and gated on bumping the policy version above.

# Elements MMFF94 can parameterise. The check runs at step 6, after salts
# have gone, and it gates the MMFF-to-UFF fallback rather than following
# it: UFF will happily return a geometry for a ferrocene, and the NPR
# values derived from it would look reasonable and mean nothing.
ALLOWED_ELEMENTS = frozenset([
    "H", "C", "N", "O", "F", "Si", "P", "S", "Cl", "Br", "I",
])

# Counterions that may be stripped without comment. These form ionic salts
# with an organic acid or base and carry no structural information about
# the molecule of interest, so removing one is bookkeeping.
#
# Any OTHER out-of-list element found in a discarded component is a
# different event entirely and is a rejection, not a warning. Disconnecting
# C[Pt](C)(N)N leaves a methyl anion as the largest fragment; neutralise it
# and the pipeline would hand methane to the conformer generator as though
# it were the input. The molecule that comes out has to still be the
# molecule that went in.
COUNTERION_ELEMENTS = frozenset([
    "Li", "Na", "K", "Rb", "Cs", "Mg", "Ca", "Sr", "Ba", "Zn", "Al",
])

# False downgrades the rejection above to a warning. Only sensible when
# auditing a dataset to see what is in it, never for analysis.
STD_REJECT_DISCARDED_METALS = True

# What to do with an atomic-number-0 atom. Routes that measure a molecule
# reject; routes that must render or describe a fragment as a standalone
# structure cap it with hydrogen. There is no route that analyses a dummy
# atom as though it were an element.
STD_DUMMY_POLICY_ANALYSIS = "reject"
STD_DUMMY_POLICY_FRAGMENT = "cap"


# ── Downloads ────────────────────────────────────────────────────────
MAX_DOWNLOAD_NAME = 80
