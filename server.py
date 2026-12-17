from fastapi import Depends, FastAPI, HTTPException
from fastapi.staticfiles import StaticFiles
from fastapi.responses import JSONResponse
from typing import Optional
from pydantic import BaseModel, Field, field_validator, model_validator
import numpy as np
import asyncio
from rdkit.Chem import rdMolDescriptors
from rdkit import RDLogger
import umap
from fastapi.responses import StreamingResponse
import json
from fastapi.responses import Response
from fastapi.responses import RedirectResponse
import math
from fastapi import Request
from fastapi import Query

# Silenced before the cartograph imports below, which load the background
# datasets and fragment libraries as they are imported.
RDLogger.DisableLog('rdApp.*')

# ── Configuration ────────────────────────────────────────────────────
# Every tunable lives in cartograph.config. Imported by name rather than with
# a star import so this file still lists what it depends on.
from cartograph.config import (
    log,
    MAX_PRODUCTS,
    MAX_PMI_PRODUCTS,
    MAX_SMILES_LEN,
    MAX_CYCLE_MOLECULES,
    MAX_UMAP_TOTAL_MOLECULES,
    MAX_UMAP_POINTS,
    MIN_UMAP_POINTS,
    MAX_LIST_SMILES_LEN,
    MIN_IMG_DIM,
    MAX_IMG_DIM,
    MAX_SVG_REQUEST_BYTES,
    MAX_TOTAL_SVG_BYTES,
    MAX_COMBINE_SVGS,
    MAX_COMBINED_PIXELS,
    COMBINE_SCALE,
    HEAVY_WORKERS,
    PMI_CONF_OPTIONS,
    PMI_AGGREGATE_OPTIONS,
    PMI_DEFAULT_AGGREGATE,
    PMI_DEFAULT_NUM_CONFS,
    pmi_method_id,
    profile_summary,
    ALLOWED_PMI_METHODS,
    ALLOWED_BACKGROUND_METHODS,
    FEATURES,
    PMI_DEFAULT_METHOD,
    PMI_KNOWN_CONF_OPTIONS,
    PMI_METHODS,
    PROFILE,
    DATA_DIR,
    DEFAULT_BACKGROUND_METHOD,
    UMAP_PARAMS,
    UMAP_NEIGHBOUR_OPTIONS,
    ENUM_SEED,
    ENUM_SEED_MAX,
    MAX_SHAPE_PRODUCTS,
)

# -- Concurrency ------------------------------------------------------
# The bounded execution service lives in cartograph.concurrency; the two
# exception handlers and the /heavy_stats route below stay here because they
# are route registrations.
from cartograph.concurrency import (
    HeavyOverloaded,
    HeavyTimeout,
    heavy,
    light,
    run_heavy,
    rolling_heavy,
    stream_slots,
    WAIT,
    DONE,
    TIMED_OUT,
    heavy_overload_response,
    heavy_timeout_response,
    heavy_error_frame,
)
from cartograph.streaming import heavy_ndjson, release_after
from starlette.background import BackgroundTask

# -- Security headers and IO helpers ----------------------------------
from cartograph.security import security_headers
from cartograph.io_utils import (
    _sanitize_filename,
    _too_large,
    read_body_limited,
)

# ── Dataset configurations ───────────────────────────────────────────
# Discovery and startup loading live in cartograph.datasets. The loaded_*
# dictionaries are the same objects, not copies, so anything that mutates
# one in place is seen everywhere.
from cartograph.datasets import (
    DATASET_LABELS,
    PROP_COLUMNS,
    loaded_datasets,
    loaded_pmi_variants,
    loaded_props_datasets,
    loaded_umap_datasets,
    loaded_umap_variants,
    pmi_variant_filename,
    pretty_label,
)

# ── Fragment library sources with metadata ───────────────────────────
# Sources, building block metadata and startup loading live in
# cartograph.fragments. FRAGMENT_SOURCES is the same dictionary the loader
# filled.
from cartograph.fragments import FRAGMENT_SOURCES

# ── PMI calculation ──────────────────────────────────────────────────
# The conformer protocol lives in pmi_core.py, which imports only RDKit.
# Background_Datasets/precompute_datasets.py imports the same module, so the
# live enumeration and the precomputed background datasets (*_pmi.csv) cannot
# drift apart: there is one implementation, not two copies.
#
# How far 10 conformers move NPR relative to 30 is measured by
# scripts/benchmark_conformers.py.
from pmi_core import (
    MAX_PMI_HEAVY_ATOMS,
    MAX_PMI_ROT_BONDS,
)

# Every PMI route resolves calculate_pmi from here. The name still means
# "(smiles) -> (npr1, npr2)", but the molecule is standardised first: salts
# stripped, charges balanced, wildcards and unmodellable elements refused
# before the conformer generator sees them. pmi_core.py owns the
# protocol; this only decides what is handed to it.
#
# Background_Datasets/precompute_datasets.py, which generates the background
# *_pmi.csv files, calls pmi_core directly rather than this wrapper; its
# input SMILES are standardised earlier, by
# Background_Datasets/Downloaded/build_background_sets.py. Any background row
# whose SMILES this pipeline would rewrite was computed from a different
# structure than the live route uses.
from cartograph.shape import standardised_pmi as calculate_pmi
# Spherical triangle calculation, the PMI memo's stats, and the pool builder.
from cartograph.shape import (
    _build_shape_pool,
    calculate_spherical_triangle,
    pmi_cache_stats,
)

# ── User-facing error text ───────────────────────────────────────────
# standardise/ANALYSIS are imported for the failure paths only: when a route
# has to say *why* a molecule was refused, the reason is the one
# standardise() already recorded.
from cartograph.errors import (
    logger,
    molecule_label,
    short_smiles,
    unknown_dataset_message,
)
from cartograph.standardise import ANALYSIS, FRAGMENT, UNPARSEABLE, standardise

# ── UMAP calculation ─────────────────────────────────────────────────
from cartograph.embedding import calculate_molecular_fingerprint, fingerprint_with_reason

# ── Physicochemical descriptors ──────────────────────────────────────
from cartograph.descriptors import calculate_properties

# ── Functional group filters ─────────────────────────────────────────
from cartograph.fg_filters import (
    catalogue_hash,
    library_fg_ids,
    load_fg_catalogue,
    public_catalogue,
)

# ── R group substitution and enumeration ─────────────────────────────
# The engine lives in cartograph.enumeration.
from cartograph.enumeration import (
    ProductEnumerator,
    _bad_request,
    _prepare_enumeration,
    _rlabels,
    build_product,
    count_kept_fragments,
    fg_exclusion_provenance,
    parse_scaffold,
    rgroup_streams,
)

# ── SVG rendering (all of it on heavy workers) ───────────────────────
# Lives in cartograph.rendering.
from cartograph.rendering import (
    _combine_svgs_sync,
    _render_mol_svg,
    _svg_to_pdf_bytes,
    validate_svg,
)


app = FastAPI()

# One line at startup that says which deployment profile is running.
print(profile_summary())

# The middleware is registered here rather than decorated in security.py,
# because the app object lives in this module.
app.middleware("http")(security_headers)


# Every non-streaming endpoint answers overload and timeout the same way,
# without repeating the try/except. Streaming endpoints cannot use these once
# their status line is sent, so they catch both inside the generator and emit
# an error frame instead; their up-front admission (_admitted_stream) is
# refused before that, and so does come through the 503 handler.
@app.exception_handler(HeavyOverloaded)
async def _handle_heavy_overloaded(request, exc):
    return heavy_overload_response(exc)


@app.exception_handler(HeavyTimeout)
async def _handle_heavy_timeout(request, exc):
    return heavy_timeout_response(exc)


def _admitted_stream(body):
    """
    The StreamingResponse for one heavy streaming run, admitted up front.

    Called after the request has passed validation and every 400 check, so a
    run is refused (StreamsFull, answered as 503 with Retry-After by the
    handler above) before any status line is sent, rather than with an
    in-band frame part-way through. The slot is released twice over: by
    release_after() when the body ends or is closed, and by a BackgroundTask
    for a client that goes before the body is ever iterated. The token makes
    the second release a no-op.
    """
    token = stream_slots.acquire()
    return StreamingResponse(release_after(token, body),
                             media_type="application/x-ndjson",
                             background=BackgroundTask(token.release))


# A PMI method the application knows but the deployment profile does not
# offer (a 30-conformer method on the web profile) is a 400 that names the
# methods the profile allows, not a 422: the request is well formed, and the
# server is choosing not to run it. The request validators raise it, and
# because it is not a ValueError Pydantic lets it through instead of folding
# it into a validation error, so it reaches this handler on every PMI route.
class ProfileRefusal(Exception):
    pass


@app.exception_handler(ProfileRefusal)
async def _handle_profile_refusal(request, exc):
    return JSONResponse(status_code=400, content={"error": str(exc)})


def _profile_refusal_message(what):
    return (f"{what} is not available in the {PROFILE} version of Cartograph; "
            f"use one of {list(ALLOWED_PMI_METHODS)}")


@app.get("/app_config")
def get_app_config():
    """What this deployment offers, for the frontend to mirror: the PMI
    methods and background sets it accepts, their defaults, the optional
    features and the enumeration ceilings. The server enforces all of it
    regardless. Small and public; no-cache so a restart under another
    profile is seen on the next page load."""
    return JSONResponse(
        content={
            "profile":                   PROFILE,
            "pmi_methods":               list(ALLOWED_PMI_METHODS),
            "default_pmi_method":        PMI_DEFAULT_METHOD,
            "background_methods":        list(ALLOWED_BACKGROUND_METHODS),
            "default_background_method": DEFAULT_BACKGROUND_METHOD,
            "features":                  dict(FEATURES),
            "max_products": {
                "enumerate": MAX_PRODUCTS,
                "pmi":       MAX_PMI_PRODUCTS,
                "shape":     MAX_SHAPE_PRODUCTS,
                # UMAP: per cycle, and all cycles combined in one call.
                "umap_cycle": MAX_CYCLE_MOLECULES,
                "umap_total": MAX_UMAP_TOTAL_MOLECULES,
            },
        },
        headers={"Cache-Control": "no-cache"},
    )


@app.get("/heavy_stats")
def get_heavy_stats():
    """Live view of the execution service: how many jobs are running, how many
    are waiting, and the high-water marks since the last reset. Used by the
    concurrency tests and useful when sizing CARTOGRAPH_WORKERS for a host.

    "pmi_cache" reports the in-process PMI memo: hits, misses and size.
    "light" reports the separate depiction pool /mol_image runs on."""
    return {**heavy.stats(), "pmi_cache": pmi_cache_stats(),
            "light": light.stats()}


# ── Data models ──────────────────────────────────────────────────────
def _check_paired_lengths(a, b, name_a, name_b):
    """
    Guard against mismatched paired lists (e.g. smiles + names). Without this,
    a shorter second list either truncates the pairing via zip() (silent data
    loss) or, when both lists are indexed by position later on, raises an
    IndexError deep inside a background thread.
    """
    if len(a) != len(b):
        raise ValueError(
            f"{name_a} ({len(a)} items) and {name_b} ({len(b)} items) must be the same length"
        )
    return a, b


def _validate_smiles_list(v):
    """
    Guard the size of each entry in a bulk list. The list *length* is capped by
    Field(max_length=...) on the model; this stops a request smuggling in a few
    enormous strings (which would otherwise sail past validation and try to
    allocate huge amounts of memory).
    """
    for i, item in enumerate(v):
        if not isinstance(item, str):
            raise ValueError(
                f"entry {i + 1} is not text; every entry must be a SMILES string"
            )
        if len(item) > MAX_LIST_SMILES_LEN:
            raise ValueError(
                f"entry {i + 1} is {len(item)} characters, above the "
                f"{MAX_LIST_SMILES_LEN}-character limit for one molecule; "
                f"check that row has not run together with the next one"
            )
    return v


def _validate_num_confs(v):
    """Shared by every request model that reaches a PMI route.

    The API speaks in numbers; the Quick/Thorough labels exist only in the
    frontend. A request that omits the field gets the conformer count of
    PMI_DEFAULT_METHOD, which is the published PMI_NUM_CONFS (30) in the
    full profile. A count some method uses but the profile does not allow is
    a ProfileRefusal (400) rather than a validation error.
    """
    if v in PMI_KNOWN_CONF_OPTIONS and v not in PMI_CONF_OPTIONS:
        raise ProfileRefusal(_profile_refusal_message(f"num_confs={v}"))
    if v not in PMI_CONF_OPTIONS:
        raise ValueError(
            f"num_confs must be one of {list(PMI_CONF_OPTIONS)}"
        )
    return v


def _validate_aggregate(v):
    """Shared by every request model that reaches a PMI route: how the
    conformer ensemble is reduced to one point. The default is the aggregate
    of PMI_DEFAULT_METHOD, so a request that omits it gets the app default."""
    if v not in PMI_AGGREGATE_OPTIONS:
        raise ValueError(
            f"aggregate must be one of {list(PMI_AGGREGATE_OPTIONS)}"
        )
    return v


def _validate_pmi_method(req):
    """The (num_confs, aggregate) pair must be one of PMI_METHODS. Each field
    is checked on its own first; this catches a pair of individually valid
    values that is not an offered method. A known method the profile does
    not allow is a ProfileRefusal (400)."""
    method_id = pmi_method_id(req.num_confs, req.aggregate)
    if method_id is None:
        raise ValueError(
            f"num_confs={req.num_confs} with aggregate={req.aggregate!r} is "
            f"not an available PMI method"
        )
    if method_id not in ALLOWED_PMI_METHODS:
        raise ProfileRefusal(_profile_refusal_message(f"The {method_id} PMI method"))
    return req


def _pmi_method_fields(req):
    """The aggregate and method id a PMI response echoes beside num_confs."""
    return {"aggregate": req.aggregate,
            "pmi_method": pmi_method_id(req.num_confs, req.aggregate)}


class MoleculeRequest(BaseModel):
    smiles: str = Field(..., min_length=1, max_length=MAX_SMILES_LEN)
    name: str = Field(..., max_length=500)
    num_confs: int = PMI_DEFAULT_NUM_CONFS
    aggregate: str = PMI_DEFAULT_AGGREGATE

    @field_validator("num_confs", mode="after")
    @classmethod
    def _check_num_confs(cls, v):
        return _validate_num_confs(v)

    @field_validator("aggregate", mode="after")
    @classmethod
    def _check_aggregate(cls, v):
        return _validate_aggregate(v)

    @model_validator(mode="after")
    def _check_pmi_method(self):
        return _validate_pmi_method(self)


class BulkSmilesRequest(BaseModel):
    smiles_list: list = Field(..., max_length=MAX_CYCLE_MOLECULES)
    names_list: list = Field(..., max_length=MAX_CYCLE_MOLECULES)
    num_confs: int = PMI_DEFAULT_NUM_CONFS
    aggregate: str = PMI_DEFAULT_AGGREGATE

    @field_validator("smiles_list", "names_list")
    @classmethod
    def _check_entries(cls, v):
        return _validate_smiles_list(v)

    @field_validator("num_confs", mode="after")
    @classmethod
    def _check_num_confs(cls, v):
        return _validate_num_confs(v)

    @field_validator("aggregate", mode="after")
    @classmethod
    def _check_aggregate(cls, v):
        return _validate_aggregate(v)

    @model_validator(mode="after")
    def _check_pmi_method(self):
        return _validate_pmi_method(self)

    @model_validator(mode="after")
    def _check_lengths(self):
        _check_paired_lengths(self.smiles_list, self.names_list, "smiles_list", "names_list")
        return self


def _checked_fg_ids(ids):
    """Functional group exclusion ids, de-duplicated in order. An id the
    catalogue does not hold is a 422 that names it, never silently ignored."""
    catalogue = load_fg_catalogue()
    unknown = [i for i in ids if i not in catalogue]
    if unknown:
        raise ValueError(
            f"unknown functional group id(s): {', '.join(unknown)}. "
            f"GET /fg_filters lists the valid ids."
        )
    return list(dict.fromkeys(ids))


class RGroupSpec(BaseModel):
    """One R-group selection from the UI: which attachment point it fills and
    which fragment libraries feed it. Typed so FastAPI validates the shape and
    returns a clean 422 on malformed input instead of crashing mid-request."""
    position:  int       = Field(1, ge=1)
    source:    str       = Field("small", max_length=100)
    libraries: list[str] = Field(default_factory=list, max_length=200)
    exclude_fg: list[str] = Field(default_factory=list, max_length=50)

    @field_validator("exclude_fg", mode="after")
    @classmethod
    def _check_exclude_fg(cls, v):
        return _checked_fg_ids(v)


def _validate_enum_seed(v):
    """Shared by every request model that reaches a sampling enumeration route.

    None (the default) keeps enumeration unseeded: a fresh random sample per
    run. An int opts in to seeded enumeration for that run only. The field is
    strict, so a string, float or bool never reaches here as an int."""
    if v is not None and not 0 <= v <= ENUM_SEED_MAX:
        raise ValueError(f"seed must be between 0 and {ENUM_SEED_MAX}")
    return v


def _enumeration_streams(req):
    """The run's per-R-group streams: the request's own seed, else ENUM_SEED
    (None, so unseeded)."""
    return rgroup_streams(req.seed if req.seed is not None else ENUM_SEED)


class EnumerationRequest(BaseModel):
    scaffold_smiles: str = Field(..., min_length=1, max_length=MAX_SMILES_LEN)
    r_groups: list[RGroupSpec] = Field(..., max_length=50)
    max_products: int = Field(200, ge=1, le=MAX_PMI_PRODUCTS)
    num_confs: int = PMI_DEFAULT_NUM_CONFS
    aggregate: str = PMI_DEFAULT_AGGREGATE
    seed: Optional[int] = Field(None, strict=True)

    @field_validator("num_confs", mode="after")
    @classmethod
    def _check_num_confs(cls, v):
        return _validate_num_confs(v)

    @field_validator("aggregate", mode="after")
    @classmethod
    def _check_aggregate(cls, v):
        return _validate_aggregate(v)

    @model_validator(mode="after")
    def _check_pmi_method(self):
        return _validate_pmi_method(self)

    @field_validator("seed", mode="after")
    @classmethod
    def _check_seed(cls, v):
        return _validate_enum_seed(v)


# ── API endpoints ────────────────────────────────────────────────────
@app.get("/")
def root():
    return RedirectResponse(url="/static/start.html")


@app.get("/datasets")
def get_datasets():
    # DATASET_LABELS order first, then any discovered datasets not listed there.
    ordered = list(DATASET_LABELS) + [k for k in loaded_datasets if k not in DATASET_LABELS]
    result = {}
    for key in ordered:
        if key in loaded_datasets:
            result[key] = {
                "label": pretty_label(key),
                "count": len(loaded_datasets[key]),
                # The background PMI methods this dataset has on disk, so the
                # PMI page can grey out the rest before anyone asks for them.
                "pmi_methods": _available_pmi_methods(key),
                "default_pmi_method": DEFAULT_BACKGROUND_METHOD,
            }
    return result


def _available_pmi_methods(key):
    """The allowed background PMI methods loaded for a dataset, in
    ALLOWED_BACKGROUND_METHODS order."""
    loaded = loaded_pmi_variants.get(key, {})
    return [m for m in ALLOWED_BACKGROUND_METHODS if m in loaded]


def _pmi_background(key, pmi_method):
    """The background frame for one dataset and PMI method, the method id
    resolved, and the error response to send instead (or None).

    No pmi_method means DEFAULT_BACKGROUND_METHOD. One that is not an allowed
    method is a bad request (422, as /dataset_umap does for n_neighbors). An
    allowed method whose file was never generated, or was refused at
    startup, is a 404 that names the file, so whoever runs the server knows
    what to add.
    """
    if pmi_method is None:
        pmi_method = DEFAULT_BACKGROUND_METHOD
    if pmi_method in PMI_METHODS and pmi_method not in ALLOWED_BACKGROUND_METHODS:
        # A real method the deployment profile does not serve (a
        # 30-conformer set on the web profile): refused, not malformed.
        return None, pmi_method, JSONResponse(
            status_code=400,
            content={"error": (
                f"The {pmi_method} background set is not available in the "
                f"{PROFILE} version of Cartograph; use one of "
                f"{list(ALLOWED_BACKGROUND_METHODS)}"
            )})
    if pmi_method not in ALLOWED_BACKGROUND_METHODS:
        return None, pmi_method, JSONResponse(
            status_code=422,
            content={"error": (
                f"pmi_method must be one of {list(ALLOWED_BACKGROUND_METHODS)}"
            )})
    if key not in loaded_datasets:
        return None, pmi_method, JSONResponse(
            status_code=404,
            content={"error": unknown_dataset_message(key, loaded_datasets,
                                                      "shape dataset")})
    variants = loaded_pmi_variants.get(key, {})
    if pmi_method not in variants:
        filename = pmi_variant_filename(key, pmi_method)
        return None, pmi_method, JSONResponse(
            status_code=404,
            content={
                "error": (
                    f"The {pmi_method} background for '{key}' is not "
                    f"available: {filename} is missing from {DATA_DIR}/ or "
                    f"did not match {key}_pmi.csv. Generate it with "
                    f"precompute_datasets.py --pmi-variants and restart the "
                    f"server, or choose another background set."
                ),
                "missing_variant":       True,
                "missing_file":          filename,
                "pmi_method":            pmi_method,
                "available_pmi_methods": _available_pmi_methods(key),
            })
    return variants[pmi_method], pmi_method, None


@app.get("/dataset/{key}")
def get_dataset(key: str, pmi_method: Optional[str] = None):
    df, pmi_method, error = _pmi_background(key, pmi_method)
    if error is not None:
        return error
    df_clean = df[["NPR1", "NPR2"]].copy()

    if "smiles" in df.columns:
        df_clean["smiles"] = df["smiles"]
    elif "Smiles" in df.columns:
        df_clean["smiles"] = df["Smiles"]
    else:
        df_clean["smiles"] = ""

    df_clean = df_clean.replace([np.inf, -np.inf], np.nan).dropna(
        subset=["NPR1", "NPR2"]
    )

    return {
        "npr1":   df_clean["NPR1"].tolist(),
        "npr2":   df_clean["NPR2"].tolist(),
        "smiles": df_clean["smiles"].tolist(),
        "count":  len(df_clean),
        "pmi_method":            pmi_method,
        "available_pmi_methods": _available_pmi_methods(key),
    }


# ── Spherical triangle calculation ───────────────────────────────────
# Computed from the same background set /dataset/{key} serves for that
# pmi_method, so the triangles always outline the points drawn under them.
@app.get("/top5_triangle/{key}")
def get_top5_triangle(key: str, pmi_method: Optional[str] = None):
    df, _, error = _pmi_background(key, pmi_method)
    if error is not None:
        return error
    return calculate_spherical_triangle(df, 5)


@app.get("/top10_triangle/{key}")
def get_top10_triangle(key: str, pmi_method: Optional[str] = None):
    df, _, error = _pmi_background(key, pmi_method)
    if error is not None:
        return error
    return calculate_spherical_triangle(df, 10)


def _pmi_failure_message(smiles, index=None):
    """Why one molecule has no shape coordinate, in terms its submitter can act on.

    Three different things end up as the same (None, None), and they need
    different advice: the structure was refused before any 3D work began (and
    standardise() knows exactly why), it was refused by the size guard, or the
    conformer generator ran and came back with nothing. The heavy-atom and
    rotatable-bond counts are recomputed the same way pmi_core's guard
    computes them, so the numbers quoted here are the ones that refused it.

    standardise() is re-run here rather than threaded through the success
    path: this is the failure path, the answer is already known to be no, and
    calculate_pmi stays the single function every PMI route calls.
    """
    label = molecule_label(smiles, index)
    try:
        report = standardise(smiles, ANALYSIS)
    except Exception:
        logger.exception("Standardisation failed while explaining a PMI refusal")
        report = None

    if report is not None and not report.ok:
        return (f"{label} was not analysed. {report.error} "
                f"Correct it in the structure editor, or remove it and resubmit.")

    mol = getattr(report, "mol", None)
    if mol is not None:
        heavy_atoms = mol.GetNumHeavyAtoms()
        rotatable   = rdMolDescriptors.CalcNumRotatableBonds(mol)
        if heavy_atoms > MAX_PMI_HEAVY_ATOMS or rotatable > MAX_PMI_ROT_BONDS:
            return (
                f"{label} is too big for shape analysis: {heavy_atoms} heavy "
                f"atoms and {rotatable} rotatable bonds, against limits of "
                f"{MAX_PMI_HEAVY_ATOMS} and {MAX_PMI_ROT_BONDS}. Conformer "
                f"generation is capped so that one molecule cannot stall the "
                f"server. Try a smaller analogue, or shorten the flexible chain."
            )

    return (f"{label} was read and standardised, but no 3D conformer could be "
            f"embedded for it, so it has no shape coordinate. That usually "
            f"means a strained or over-constrained ring system. Check the "
            f"geometry in the structure editor, or remove it and resubmit.")


def _properties_failure_message(smiles, index=None):
    """Why one molecule has no descriptors.

    Unlike PMI there is no size guard and no 3D step: if the descriptors are
    blank, the structure did not survive standardise(), and standardise()
    recorded why.
    """
    label = molecule_label(smiles, index)
    try:
        report = standardise(smiles, ANALYSIS)
    except Exception:
        logger.exception(
            "Standardisation failed while explaining a properties refusal")
        report = None

    if report is not None and not report.ok:
        return (f"{label} was not analysed. {report.error} "
                f"Correct it in the structure editor, or remove it and resubmit.")
    return (f"{label} could not be described. Check the structure in the "
            f"editor, or remove it and resubmit.")


@app.post("/calculate_pmi")
async def api_calculate_pmi(req: MoleculeRequest):
    # Was a sync `def`, which FastAPI runs in Starlette's own threadpool —
    # 40 threads by default, entirely outside this app's semaphore. A burst of
    # single-molecule requests could therefore run 40 concurrent conformer
    # generations no matter what CARTOGRAPH_WORKERS said.
    coords = await heavy.run(calculate_pmi, req.smiles, req.num_confs,
                             req.aggregate)
    npr1, npr2 = coords
    # A failure path may return a plain pair, which has no .sd.
    npr_sd = getattr(coords, "sd", None)
    if npr1 is None:
        # A refusal can have causes other than invalid SMILES, so the reason
        # is worked out here, on the failure path only.
        return JSONResponse(
            status_code=400,
            content={"error": _pmi_failure_message(req.smiles)}
        )
    return {"npr1": npr1, "npr2": npr2, "npr_sd": npr_sd,
            "num_confs": req.num_confs, **_pmi_method_fields(req)}


@app.post("/calculate_bulk_pmi_stream")
async def api_calculate_bulk_pmi_stream(req: BulkSmilesRequest, request: Request):
    """
    NPR1/NPR2 for a list of molecules, streamed. Emits NDJSON: a "progress" record
    per batch (carrying that batch's results so the client accumulates as it
    goes) and a final "complete" record. Lets the UI show a progress wheel and
    cancel mid-run — aborting the fetch trips request.is_disconnected(), which
    stops the server scoring any further molecules.

    Molecules run on a rolling pool rather than in fixed batches, so a slow
    conformer generation no longer holds up the ones behind it. Results are
    reordered back into input order before they are emitted.
    """
    # BulkSmilesRequest is shared with /calculate_bulk_props, which takes
    # MAX_CYCLE_MOLECULES, so the tighter PMI ceiling is enforced here, before
    # the run is admitted. It matches the PMI page's CSV row cap.
    if len(req.smiles_list) > MAX_PMI_PRODUCTS:
        return JSONResponse(status_code=400, content={"error": (
            f"{len(req.smiles_list)} molecules were sent for shape analysis, "
            f"above the limit of {MAX_PMI_PRODUCTS} per run, since each one "
            f"needs its own conformer generation. Send at most "
            f"{MAX_PMI_PRODUCTS}; the CSV loader keeps the first "
            f"{MAX_PMI_PRODUCTS} rows of a longer file."
        )})

    pairs = list(zip(req.smiles_list, req.names_list))
    total = len(pairs)

    def generate():
        processed = 0

        # Items carry their input index so the output can be put back in order:
        # the rolling pool yields in completion order, but the client appends
        # each batch as it arrives and CSV order has to survive into the cycle.
        items = ((i, smi, name) for i, (smi, name) in enumerate(pairs))

        def pull():
            return next(items, DONE)

        def pmi_of(item):
            # The refusal reason is worked out here, on the heavy worker, so
            # the standardise() re-run never lands on the event loop.
            coords = calculate_pmi(item[1], num_confs=req.num_confs,
                                   aggregate=req.aggregate)
            npr1, npr2 = coords
            error = (_pmi_failure_message(item[1], item[0])
                     if npr1 is None else None)
            return npr1, npr2, getattr(coords, "sd", None), error

        holding = {}      # index -> finished record, waiting for its turn
        next_out = 0      # the next index that may be emitted
        ready = []        # contiguous finished records not yet sent

        def progress_frame(batch):
            return {
                "type":      "progress",
                "processed": processed,
                "total":     total,
                "batch":     batch,
            }

        def on_result(item, result):
            nonlocal processed, next_out, ready
            index, smi, name = item
            if result is TIMED_OUT:
                # One molecule outran the deadline: it fails alone, and the
                # rest of the run carries on.
                result = (None, None, None, (
                    f"{molecule_label(smi, index)} timed out after "
                    f"{heavy.default_timeout:g} s of conformer generation, "
                    f"so it has no shape coordinate. Try a smaller analogue, "
                    f"or remove it and resubmit."))
            npr1, npr2, npr_sd, error = result
            holding[index] = {"smiles": smi, "name": name,
                              "npr1": npr1, "npr2": npr2,
                              "npr_sd": npr_sd,
                              "ok": npr1 is not None,
                              "num_confs": req.num_confs,
                              **_pmi_method_fields(req)}
            if error is not None:
                holding[index]["error"] = error
            # Release the contiguous completed prefix, so nothing is sent
            # before an earlier molecule that is still being embedded.
            while next_out in holding:
                ready.append(holding.pop(next_out))
                next_out += 1

            if len(ready) >= HEAVY_WORKERS:
                processed += len(ready)
                yield progress_frame(ready)
                ready = []

        def on_complete(cancelled):
            nonlocal processed
            if ready:
                processed += len(ready)
                yield progress_frame(ready)

            yield {
                "type":      "complete",
                "processed": processed,
                "total":     total,
                "cancelled": cancelled,
                "num_confs": req.num_confs,
                **_pmi_method_fields(req),
            }

        return heavy_ndjson(request, pmi_of, pull, on_result, on_complete,
                            "bulk PMI")

    return _admitted_stream(generate())


# ── Fragment library endpoints ───────────────────────────────────────
@app.get("/fragment_sources")
def get_fragment_sources():
    """Return available fragment library sources"""
    return {
        "sources": [
            {
                "key": key,
                "label": info["label"],
                "library_count": len(info["libraries"])
            }
            for key, info in FRAGMENT_SOURCES.items()
        ]
    }


@app.get("/fg_filters")
def get_fg_filters():
    """The functional group exclusion catalogue, with the version recorded in
    results so an exclusion can be traced to the SMARTS that applied it."""
    return {"version": catalogue_hash(), "groups": public_catalogue()}


class FragmentCountRequest(BaseModel):
    """One R-group's library selection and exclusions, validated like
    RGroupSpec."""
    source:     str       = Field("small", max_length=100)
    libraries:  list[str] = Field(default_factory=list, max_length=200)
    exclude_fg: list[str] = Field(default_factory=list, max_length=50)

    @field_validator("exclude_fg", mode="after")
    @classmethod
    def _check_exclude_fg(cls, v):
        return _checked_fg_ids(v)


@app.post("/fragment_counts")
async def fragment_counts(req: FragmentCountRequest):
    """How many fragments a selection holds and how many survive its
    exclusions. The first call for a library matches it against the whole
    catalogue, so it runs on the heavy pool."""
    if req.source not in FRAGMENT_SOURCES:
        return _bad_request(_unknown_source_message(req.source))
    libraries = FRAGMENT_SOURCES[req.source]["libraries"]
    for key in req.libraries:
        if key not in libraries:
            return _bad_request(_unknown_library_message(req.source, key, libraries))
    total, kept = await run_heavy(
        count_kept_fragments, req.source, req.libraries, req.exclude_fg
    )
    return {"total": total, "kept": kept}


def _unknown_source_message(source_key):
    """The fragment sources are a fixed set, so the message can just list them."""
    return (f"There is no fragment source called '{source_key}'. The sources "
            f"are: {', '.join(sorted(FRAGMENT_SOURCES))}. Choose one of those "
            f"in the R-group panel.")


def _unknown_library_message(source_key, library_key, libraries):
    """Which libraries that source actually holds.

    An empty list is its own answer: the source exists but none of its CSVs
    loaded, which is a server-side problem the user cannot fix by choosing
    differently.
    """
    if not libraries:
        return (f"The fragment source '{source_key}' has no libraries loaded, "
                f"so '{library_key}' cannot be found in it. Its CSV files are "
                f"missing or failed to parse; the server log lists which.")
    return (f"The fragment source '{source_key}' has no library called "
            f"'{library_key}'. It holds: {', '.join(sorted(libraries))}. "
            f"Choose one of those in the R-group panel.")


@app.get("/fragment_libraries/{source_key}")
def get_fragment_libraries(source_key: str):
    """Get libraries for a specific source"""
    if source_key not in FRAGMENT_SOURCES:
        return JSONResponse(
            status_code=404,
            content={"error": _unknown_source_message(source_key)}
        )

    source_info = FRAGMENT_SOURCES[source_key]
    
    # For building blocks, return grouped structure
    if source_key == "building_blocks":
        groups = {}
        for lib_key, metadata in source_info["metadata"].items():
            group_name = metadata["group"]
            if group_name not in groups:
                groups[group_name] = []
            groups[group_name].append({
                "key": lib_key,
                "mode": metadata["mode"],
                "description": metadata["description"],
                "guidance": metadata["guidance"],
                "icon": metadata["icon"],
                "count": metadata["count"]
            })
        return {"type": "grouped", "groups": groups}
    
    # For functional groups, return flat list
    libraries = source_info["libraries"]
    return {
        "type": "flat",
        "libraries": [
            {"name": name, "count": len(frags)}
            for name, frags in libraries.items()
        ]
    }


@app.get("/fragments/{source_key}/{library_key}")
def get_library_fragments(source_key: str, library_key: str):
    """Get fragments from a specific library"""
    if source_key not in FRAGMENT_SOURCES:
        return JSONResponse(
            status_code=404,
            content={"error": _unknown_source_message(source_key)}
        )

    libraries = FRAGMENT_SOURCES[source_key]["libraries"]
    
    # Direct match
    if library_key in libraries:
        return {"fragments": libraries[library_key]}
    
    # Case-insensitive search
    for name, frags in libraries.items():
        if name.lower() == library_key.lower():
            return {"fragments": frags}
    
    return JSONResponse(
        status_code=404,
        content={"error": _unknown_library_message(source_key, library_key,
                                                  libraries)}
    )


# ── R group substitution and enumeration ─────────────────────────────
async def _warm_fg_matches(req):
    """Match every library an exclusion needs on the heavy pool, before
    _prepare_enumeration runs inline in the handler. The first match of a
    large library is slow; the memo in cartograph.fg_filters makes the later
    lookup inside _resolve_rgroup_fragments free, and that lazy build stays as
    the fallback. Unknown sources and libraries are skipped here so that
    _prepare_enumeration still reports them."""
    needed = []
    for rg in req.r_groups:
        if not getattr(rg, "exclude_fg", None) or rg.source not in FRAGMENT_SOURCES:
            continue
        all_libs = FRAGMENT_SOURCES[rg.source]["libraries"]
        for lib_key in rg.libraries:
            key = (rg.source, lib_key)
            if lib_key in all_libs and key not in needed:
                needed.append(key)
    for source_key, lib_key in needed:
        await run_heavy(
            library_fg_ids, source_key, lib_key,
            FRAGMENT_SOURCES[source_key]["libraries"][lib_key],
        )


@app.post("/enumerate")
async def enumerate_products(req: EnumerationRequest, request: Request):
    await _warm_fg_matches(req)
    streams = _enumeration_streams(req)
    err, mol, positions, frag_lists = _prepare_enumeration(req, streams)
    if err is not None:
        return err

    enumerator = ProductEnumerator(mol, positions, frag_lists, req.max_products,
                                   streams=streams)

    async def generate():
        results       = []
        last_progress = 0
        products      = enumerator.products()

        # Products are scored on a rolling pool: a finished conformer
        # generation is replaced immediately rather than waiting for the rest
        # of a batch, so every worker stays busy for the whole run.
        #
        # The generator must not be resumed while enough products are already
        # in flight. products() increments `accepted` as it yields and only
        # re-checks its while guard when resumed, so calling next() once
        # `accepted >= achievable` makes it return and be permanently
        # exhausted — after which a mark_rejected() for a failed conformer
        # could never be replaced and the run would silently come back short.
        # WAIT holds the generator still until a result or a rejection moves
        # `accepted` back below the target.
        def pull():
            if enumerator.accepted >= enumerator.achievable:
                return WAIT
            record = next(products, None)
            return DONE if record is None else record

        def pmi_of(record):
            return calculate_pmi(record["smiles"], num_confs=req.num_confs,
                                 aggregate=req.aggregate)

        jobs = rolling_heavy(pmi_of, pull)
        try:
            async for record, coords in jobs:
                # A product that outran the deadline counts as a conformer
                # failure: it is rejected alone and the run carries on.
                npr1, npr2 = ((None, None) if coords is TIMED_OUT
                              else coords)
                if npr1 is None:
                    # Conformer generation failed. PMI is this endpoint's whole
                    # point, so the product is no use here — hand it back to the
                    # core, which counts it as failed and keeps looking. The
                    # pool refills after this yield, so the freed target slot is
                    # picked up by the very next pull().
                    enumerator.mark_rejected()
                else:
                    results.append({**record, "npr1": npr1, "npr2": npr2,
                                    "npr_sd": getattr(coords, "sd", None),
                                    "num_confs": req.num_confs,
                                    **_pmi_method_fields(req)})

                    # Progress update every 10 successful products. `target` is
                    # what the user asked for, so the bar honestly reflects any
                    # shortfall.
                    if len(results) % 10 == 0 and len(results) > last_progress:
                        last_progress = len(results)
                        yield json.dumps({
                            "type":       "progress",
                            "successful": len(results),
                            "target":     req.max_products,
                            "failed":     enumerator.failed,
                            "duplicates": enumerator.duplicates,
                        }) + "\n"

                    if len(results) >= enumerator.achievable:
                        break   # never more than achievable

                # Stop immediately if the client has navigated away / closed the
                # tab, so we don't keep burning CPU on results nobody will see.
                if await request.is_disconnected():
                    log("Client disconnected, aborting enumeration")
                    break
        except (HeavyOverloaded, HeavyTimeout) as exc:
            yield heavy_error_frame(exc)
            return
        finally:
            await jobs.aclose()

        yield json.dumps({
            "type":      "complete",
            "results":   results,
            "num_confs": req.num_confs,
            **_pmi_method_fields(req),
            **enumerator.summary(),
            **_fg_exclusions_field(req),
        }) + "\n"

    return _admitted_stream(generate())


def _fg_exclusions_field(req):
    """The fg_exclusions key for a complete message, present only when some
    R group excluded something, so an ordinary run's message is unchanged."""
    provenance = fg_exclusion_provenance(req)
    return {} if provenance is None else {"fg_exclusions": provenance}

# ── Shape-focused single-R-group enumeration ─────────────────────────
# Exhaustive over the selected building-block libraries: one product per
# building block, every product 3D-scored, then ranked by proximity to the
# sphere apex (NPR1 = 1, NPR2 = 1). Unlike /enumerate there is no random
# sampling and no MAX_PRODUCTS cap — the total is simply the size of the
# de-duplicated building-block pool, so the progress bar reports a true
# denominator. A separate, higher safety ceiling guards against a selection
# so large that exhaustive conformer generation would run for a very long time.


class ShapeEnumRequest(BaseModel):
    """One-R-group, building-blocks-only enumeration. `libraries` is a list of
    building-block library keys in the 'Group::Mode' form (e.g.
    'Aldehydes::Reductive Amination'). The route accepts exactly one; the
    list shape is kept so the request format does not change."""
    scaffold_smiles: str       = Field(..., min_length=1, max_length=MAX_SMILES_LEN)
    libraries:       list[str] = Field(..., min_length=1, max_length=200)
    num_confs:       int       = PMI_DEFAULT_NUM_CONFS
    aggregate:       str       = PMI_DEFAULT_AGGREGATE

    @field_validator("num_confs", mode="after")
    @classmethod
    def _check_num_confs(cls, v):
        return _validate_num_confs(v)

    @field_validator("aggregate", mode="after")
    @classmethod
    def _check_aggregate(cls, v):
        return _validate_aggregate(v)

    @model_validator(mode="after")
    def _check_pmi_method(self):
        return _validate_pmi_method(self)


def _require_most_3d():
    """Most 3D Products is off in the web profile. A dependency rather than a
    check in the handler, because FastAPI resolves dependencies before it
    validates the body: every request gets the same 404, malformed or not."""
    if not FEATURES["most_3d"]:
        raise HTTPException(
            status_code=404,
            detail="Most 3D Products is not available in the web version")


@app.post("/enumerate_shape", dependencies=[Depends(_require_most_3d)])
async def enumerate_shape(req: ShapeEnumRequest, request: Request):
    # Parse the scaffold through the shared validator, so an unmapped,
    # duplicated or non-terminal wildcard is caught here exactly as it is on
    # the other enumeration routes — then require exactly one attachment point.
    # This tool is deliberately single-R-group so that "enumerate everything"
    # stays bounded by the building-block pool rather than a combinatorial
    # product.
    mol, positions, error = parse_scaffold(req.scaffold_smiles)
    if error is not None:
        return error

    if len(positions) > 1:
        return _bad_request(
            f"This tool enumerates a single R group, but the scaffold has "
            f"{len(positions)} attachment points ({_rlabels(positions)}). Leave "
            f"only one R-group marker on the scaffold, then try again."
        )
    position = positions[0]

    # One reaction class per run, matching the single-select picker on the
    # page. Checked here rather than with max_length so the user gets a
    # readable message instead of a raw validation error.
    if len(req.libraries) != 1:
        return _bad_request(
            f"Select exactly one reaction class ({len(req.libraries)} were "
            f"selected)."
        )

    # Unknown library keys would otherwise be skipped silently by
    # _build_shape_pool, leaving the user with a smaller pool than they picked
    # — or the bare "no building blocks found" message below.
    bb      = FRAGMENT_SOURCES["building_blocks"]["libraries"]
    unknown = [k for k in req.libraries if k not in bb]
    if unknown:
        return _bad_request(
            f"{len(unknown)} unknown building-block "
            f"librar{'y' if len(unknown) == 1 else 'ies'} selected: "
            f"{', '.join(repr(k) for k in unknown[:3])}"
            f"{', …' if len(unknown) > 3 else ''}."
        )

    pool = _build_shape_pool(req.libraries)
    if not pool:
        return _bad_request(
            "The selected building-block libraries are empty."
        )
    if len(pool) > MAX_SHAPE_PRODUCTS:
        return JSONResponse(
            status_code=400,
            content={"error": f"The selected libraries hold {len(pool)} building blocks, "
                              f"above the {MAX_SHAPE_PRODUCTS} ceiling for exhaustive 3D "
                              f"scoring. Narrow the selection and try again."}
        )

    total = len(pool)
    step  = max(HEAVY_WORKERS, total // 100)   # throttle progress to ~100 updates
    log(f"Shape enumeration: {total} building blocks at R{position}")

    async def generate():
        results    = []
        seen       = set()   # canonical product SMILES — collapse identical products
        processed  = 0
        failed     = 0
        duplicates = 0
        last_emit  = 0

        cancelled = False
        fragments = iter(pool)

        def progress_frame():
            return json.dumps({
                "type":       "progress",
                "processed":  processed,
                "total":      total,
                "successful": len(results),
                "failed":     failed,
                "duplicates": duplicates,
            }) + "\n"

        # Walk the pool on a rolling pool of HEAVY_WORKERS scorers, so a slow
        # conformer generation no longer holds up the fragments behind it. No
        # sampling: every fragment is touched exactly once, so `processed`
        # still climbs monotonically to `total`. It is advanced by pull(),
        # which runs ahead of the results — the cheap structural step is not
        # worth deferring.
        def pull():
            """Cheap structural step: build each product's SMILES and
            de-duplicate, before spending any conformer time on it."""
            nonlocal processed, failed, duplicates
            for frag in fragments:
                processed += 1
                smi = build_product(mol, [position], (frag,))
                if smi is None:
                    failed += 1                     # bad coupling, leftover wildcard or disallowed element
                    continue
                if smi in seen:
                    duplicates += 1
                    continue
                seen.add(smi)
                return (smi, frag)
            return DONE

        def pmi_of(candidate):
            return calculate_pmi(candidate[0], num_confs=req.num_confs,
                                 aggregate=req.aggregate)

        jobs = rolling_heavy(pmi_of, pull)
        try:
            async for (smi, frag), coords in jobs:
                # A fragment that outran the deadline fails alone.
                npr1, npr2 = ((None, None) if coords is TIMED_OUT
                              else coords)
                if npr1 is None:
                    failed += 1                     # conformer generation failed or timed out
                else:
                    # npr1/npr2 are the requested method's coordinates
                    # (lowest-energy or ensemble mean), so the ranking
                    # follows the method the request chose.
                    dist = ((npr1 - 1.0) ** 2 + (npr2 - 1.0) ** 2) ** 0.5
                    results.append({
                        "name":           f"R{position}={frag['name']}",
                        "smiles":         smi,
                        "npr1":           npr1,
                        "npr2":           npr2,
                        "npr_sd":         getattr(coords, "sd", None),
                        "dist_to_sphere": round(dist, 4),
                        "num_confs":      req.num_confs,
                        **_pmi_method_fields(req),
                        "building_block": {
                            "name":   frag["name"],
                            "smiles": frag["smiles"],
                            "group":  frag["group"],
                            "mode":   frag["mode"],
                        },
                    })

                # Emit a throttled progress record with a real denominator.
                # The `processed > last_emit` guard keeps the tail of the run
                # from repeating the same frame once the pool is walked out.
                if processed > last_emit and (processed - last_emit >= step
                                              or processed >= total):
                    last_emit = processed
                    yield progress_frame()

                if await request.is_disconnected():
                    log("Client disconnected, aborting shape enumeration")
                    cancelled = True
                    break
        except (HeavyOverloaded, HeavyTimeout) as exc:
            yield heavy_error_frame(exc)
            return
        finally:
            await jobs.aclose()

        # A pool that yielded no scorable candidate at all never reaches the
        # emit inside the loop, so the run would report no progress frame.
        if not cancelled and processed > last_emit:
            last_emit = processed
            yield progress_frame()

        # Rank by proximity to the sphere apex — most 3D (smallest distance)
        # first. The frontend slices the requested top-N from this ordering.
        results.sort(key=lambda r: r["dist_to_sphere"])

        log(f"Shape complete: {len(results)} scored of {total} "
            f"({failed} failed, {duplicates} duplicates)")

        yield json.dumps({
            "type":       "complete",
            "results":    results,
            "total":      total,
            "successful": len(results),
            "failed":     failed,
            "duplicates": duplicates,
            "position":   position,
            "num_confs":  req.num_confs,
            **_pmi_method_fields(req),
        }) + "\n"

    return _admitted_stream(generate())

# ── UMAP enumeration endpoint ───────────────────────────────────────
# The UMAP page needs structures and nothing else: its plot comes from Morgan
# fingerprints, which are 2D. Enumerating via /enumerate made it pay for a
# seeded conformer ensemble per product *and* silently discarded every product
# whose embedding failed or that tripped the PMI size guards
# (MAX_PMI_HEAVY_ATOMS / MAX_PMI_ROT_BONDS) — exactly the large, floppy DEL
# products a chemical-space map most wants to see. This route runs the shared
# structural core and stops there.
class EnumerationUMAPRequest(BaseModel):
    scaffold_smiles: str = Field(..., min_length=1, max_length=MAX_SMILES_LEN)
    r_groups: list[RGroupSpec] = Field(..., max_length=50)
    max_products: int = Field(200, ge=1, le=MAX_PRODUCTS)
    seed: Optional[int] = Field(None, strict=True)

    @field_validator("seed", mode="after")
    @classmethod
    def _check_seed(cls, v):
        return _validate_enum_seed(v)


@app.post("/enumerate_umap")
async def enumerate_umap(req: EnumerationUMAPRequest, request: Request):
    await _warm_fg_matches(req)
    streams = _enumeration_streams(req)
    err, mol, positions, frag_lists = _prepare_enumeration(req, streams)
    if err is not None:
        return err

    enumerator = ProductEnumerator(mol, positions, frag_lists, req.max_products,
                                   streams=streams)

    async def generate():
        results       = []
        last_progress = 0

        # Structure generation is comparatively cheap, so unlike /enumerate
        # there is no batching across the heavy pool — but the loop still hands
        # control back to the event loop every product, both to stay responsive
        # and to give the disconnect check somewhere to land.
        for record in enumerator.products():
            # Keep the product the core just handed us before deciding whether
            # to stop, so `results` and the enumerator's counters stay in step.
            results.append(record)

            if len(results) % 10 == 0 and len(results) > last_progress:
                last_progress = len(results)
                yield json.dumps({
                    "type":       "progress",
                    "successful": len(results),
                    "target":     req.max_products,
                    "failed":     enumerator.failed,
                    "duplicates": enumerator.duplicates,
                }) + "\n"

            # Stop as soon as the client has navigated away or cancelled, so we
            # don't keep enumerating results nobody will see.
            if await request.is_disconnected():
                log("Client disconnected, aborting UMAP enumeration")
                break

            await asyncio.sleep(0)

        yield json.dumps({
            "type":    "complete",
            "results": results,
            **enumerator.summary(),
            **_fg_exclusions_field(req),
        }) + "\n"

    return StreamingResponse(generate(), media_type="application/x-ndjson")


# ── Properties enumeration endpoint ─────────────────────────────────
class PropRange(BaseModel):
    """An inclusive [min, max] range for one property; either bound may be
    left out, but not both."""
    min: Optional[float] = Field(None, allow_inf_nan=False)
    max: Optional[float] = Field(None, allow_inf_nan=False)

    @model_validator(mode="before")
    @classmethod
    def _quote_non_finite(cls, data):
        # A hand-written body can carry NaN or Infinity, which json.loads
        # accepts. The 422 echoes the rejected input, and a non-finite float
        # there would make that response itself unencodable (a 500), so it
        # is passed on as text: the fields still read "nan" and "inf" as
        # floats and refuse them as not finite.
        if isinstance(data, dict):
            return {k: (str(v) if isinstance(v, float) and not math.isfinite(v)
                        else v)
                    for k, v in data.items()}
        return data

    @model_validator(mode="after")
    def _check_bounds(self):
        if self.min is None and self.max is None:
            raise ValueError("a property range needs a min, a max or both")
        if (self.min is not None and self.max is not None
                and self.min > self.max):
            raise ValueError("property range min must not exceed max")
        return self


class EnumerationPropsRequest(BaseModel):
    scaffold_smiles: str = Field(..., min_length=1, max_length=MAX_SMILES_LEN)
    r_groups: list[RGroupSpec] = Field(..., max_length=50)
    max_products: int = Field(200, ge=1, le=MAX_PRODUCTS)
    seed: Optional[int] = Field(None, strict=True)
    property_ranges: Optional[dict[str, PropRange]] = None

    @field_validator("seed", mode="after")
    @classmethod
    def _check_seed(cls, v):
        return _validate_enum_seed(v)

    @field_validator("property_ranges", mode="after")
    @classmethod
    def _check_property_ranges(cls, v):
        if v is None:
            return None
        if len(v) > len(PROP_COLUMNS):
            raise ValueError(
                f"at most {len(PROP_COLUMNS)} property ranges are allowed")
        unknown = sorted(k for k in v if k not in PROP_COLUMNS)
        if unknown:
            raise ValueError(
                f"unknown properties: {', '.join(unknown)}; expected one of "
                f"{', '.join(PROP_COLUMNS)}")
        # An empty mapping asks for nothing, so it is treated exactly as an
        # absent one: the run, its frames and its output are today's.
        return v or None


def _within_ranges(props, ranges):
    """True when every bounded property lies within its inclusive range. A
    blank value (failed or timed-out descriptor) cannot be shown to satisfy a
    bound, so it counts as outside."""
    for name, rng in ranges.items():
        value = props.get(name)
        if value is None:
            return False
        if rng.min is not None and value < rng.min:
            return False
        if rng.max is not None and value > rng.max:
            return False
    return True


@app.post("/enumerate_props")
async def enumerate_props(req: EnumerationPropsRequest, request: Request):
    await _warm_fg_matches(req)
    streams = _enumeration_streams(req)
    err, mol, positions, frag_lists = _prepare_enumeration(req, streams)
    if err is not None:
        return err

    # Same clamp, de-duplication and stall logic as every other enumeration
    # endpoint — it all lives in ProductEnumerator. Properties are 2D
    # descriptors, so nothing here is dropped for want of a conformer.
    enumerator = ProductEnumerator(mol, positions, frag_lists, req.max_products,
                                   streams=streams)

    async def generate():
        results       = []
        last_progress = 0
        products      = enumerate(enumerator.products())

        ranges        = req.property_ranges

        # Descriptors run on the heavy pool through the same rolling pool as
        # /enumerate. Without property ranges no product is ever rejected
        # here, so pull() never needs to WAIT: the generator stops by itself
        # at the target. With ranges a product outside them is handed back
        # (mark_out_of_range), and the generator must be held still while
        # enough products are in flight, for the reason given in /enumerate:
        # resumed at the target it would be exhausted for good, and a later
        # rejection could never be replaced.
        def pull():
            if ranges and enumerator.accepted >= enumerator.achievable:
                return WAIT
            item = next(products, None)
            return DONE if item is None else item

        def props_of(item):
            _, record = item
            return calculate_properties(record["smiles"])

        # out_of_range is reported only by a run that asked for ranges, so a
        # run without them streams exactly the frames it always has.
        def range_counts():
            return ({} if not ranges
                    else {"out_of_range": enumerator.out_of_range})

        jobs = rolling_heavy(props_of, pull)
        try:
            async for (order, record), props in jobs:
                if props is TIMED_OUT:
                    # Outran the deadline: keep the product, with every
                    # descriptor blank, as calculate_properties reports a
                    # failure.
                    props = dict.fromkeys(PROP_COLUMNS)
                if ranges and not _within_ranges(props, ranges):
                    # Outside the user's ranges: not added, and no longer
                    # counted toward the target, so the next pull() refills
                    # the freed slot.
                    enumerator.mark_out_of_range()
                else:
                    results.append((order, {**record, **props}))

                if len(results) % 10 == 0 and len(results) > last_progress:
                    last_progress = len(results)
                    yield json.dumps({
                        "type":       "progress",
                        "successful": len(results),
                        "target":     req.max_products,
                        "failed":     enumerator.failed,
                        "duplicates": enumerator.duplicates,
                        **range_counts(),
                    }) + "\n"

                # Stop as soon as the client has navigated away or cancelled,
                # so we don't keep computing results nobody will see.
                if await request.is_disconnected():
                    log("Client disconnected, aborting properties enumeration")
                    break
        except (HeavyOverloaded, HeavyTimeout) as exc:
            yield heavy_error_frame(exc)
            return
        finally:
            await jobs.aclose()

        # The pool finishes jobs in completion order; hand the results back in
        # the order the enumerator produced them, as the route always has.
        results.sort(key=lambda pair: pair[0])

        range_fields = ({} if not ranges else {"property_ranges": {
            name: rng.model_dump() for name, rng in ranges.items()}})
        yield json.dumps({
            "type":    "complete",
            "results": [record for _, record in results],
            **enumerator.summary(**range_counts(), **range_fields),
            **_fg_exclusions_field(req),
        }) + "\n"

    return _admitted_stream(generate())

# ── UMAP endpoints ───────────────────────────────────────────────────
@app.get("/dataset_umap/{key}")
def get_dataset_umap(key: str, n_neighbors: int = UMAP_PARAMS["n_neighbors"]):
    """Return pre-computed UMAP coordinates for a background dataset.

    n_neighbors selects which precomputed layout to serve. The default is the
    published setting, whose file is {key}_umap.csv; the others are only
    available where a {key}_umap_n{N}.csv has been generated, so the response
    reports what this dataset actually has rather than leaving the page to
    guess.
    """
    if n_neighbors not in UMAP_NEIGHBOUR_OPTIONS:
        return JSONResponse(
            status_code=422,
            content={"error": (
                f"n_neighbors must be one of {list(UMAP_NEIGHBOUR_OPTIONS)}"
            )}
        )
    if key not in loaded_umap_datasets:
        return JSONResponse(
            status_code=404,
            content={"error": unknown_dataset_message(key, loaded_umap_datasets,
                                                      "UMAP dataset")}
        )

    available = sorted(loaded_umap_variants.get(key, {}))
    if n_neighbors not in loaded_umap_variants.get(key, {}):
        # Not an error in the data — that layout was simply never precomputed
        # for this dataset. Said explicitly so the page can grey the option out
        # instead of showing an empty plot.
        return JSONResponse(
            status_code=404,
            content={
                "error": (
                    f"UMAP layout n_neighbors={n_neighbors} is not precomputed "
                    f"for '{key}'"
                ),
                "missing_variant":        True,
                "available_n_neighbors":  available,
            }
        )

    df = loaded_umap_variants[key][n_neighbors]
    return {
        "umap1":  df["umap1"].tolist(),
        "umap2":  df["umap2"].tolist(),
        "smiles": df["smiles"].tolist(),
        "count":  len(df),
        "n_neighbors":           n_neighbors,
        "available_n_neighbors": available,
    }

class TanimotoAnchorRequest(BaseModel):
    anchor_smiles: str  = Field(..., min_length=1, max_length=MAX_SMILES_LEN)
    smiles_list:   list = Field(..., max_length=MAX_UMAP_POINTS)

    @field_validator("smiles_list")
    @classmethod
    def _check_entries(cls, v):
        return _validate_smiles_list(v)


@app.post("/tanimoto_to_anchor")
async def tanimoto_to_anchor(req: TanimotoAnchorRequest):
    """
    Tanimoto similarity of every supplied molecule to a single anchor
    molecule, computed on the SAME Morgan bit vectors used for the UMAP
    embedding (radius=FP_RADIUS, nBits=FP_BITS). Returns a list aligned
    with smiles_list; entries that fail to parse come back as null.
    """
    if not req.smiles_list:
        return JSONResponse(status_code=400, content={"error": (
            "No molecules were sent to compare against the anchor. Add "
            "molecules to a cycle and try again."
        )})
    return await run_heavy(_tanimoto_to_anchor_sync, req)


def _tanimoto_to_anchor_sync(req: TanimotoAnchorRequest):
    anchor_fp = calculate_molecular_fingerprint(req.anchor_smiles)
    if anchor_fp is None:
        return JSONResponse(
            status_code=400,
            content={"error": (
                f"The anchor molecule ({short_smiles(req.anchor_smiles)}) "
                f"could not be fingerprinted, so there is nothing to measure "
                f"similarity against. Pick a different molecule as the "
                f"anchor, or correct this one in the structure editor."
            )}
        )

    valid_fps, valid_idx = [], []
    for i, smi in enumerate(req.smiles_list):
        fp = calculate_molecular_fingerprint(str(smi))
        if fp is not None:
            valid_fps.append(fp)
            valid_idx.append(i)

    out = [None] * len(req.smiles_list)
    if valid_fps:
        X     = np.array(valid_fps, dtype=bool)
        inter = np.logical_and(X, anchor_fp).sum(axis=1).astype(float)
        union = np.logical_or(X, anchor_fp).sum(axis=1).astype(float)
        with np.errstate(divide="ignore", invalid="ignore"):
            sims = np.where(union > 0, inter / union, 0.0)
        for k, idx in enumerate(valid_idx):
            out[idx] = round(float(sims[k]), 4)

    return {"similarity": out}

def _validate_n_neighbors(v):
    """Shared by the two fit routes. Off-list values are refused rather than
    clamped, so a layout can never be labelled with a setting it was not fitted
    at. The size-of-set clamp is separate and is reported back explicitly."""
    if v not in UMAP_NEIGHBOUR_OPTIONS:
        raise ValueError(
            f"n_neighbors must be one of {list(UMAP_NEIGHBOUR_OPTIONS)}"
        )
    return v


class JointUMAPRequest(BaseModel):
    dataset_key:  str = Field(..., max_length=100)
    cycle_smiles: list = Field(..., max_length=MAX_UMAP_TOTAL_MOLECULES)
    cycle_names:  list = Field(..., max_length=MAX_UMAP_TOTAL_MOLECULES)
    n_neighbors:  int = UMAP_PARAMS["n_neighbors"]

    @field_validator("cycle_smiles", "cycle_names")
    @classmethod
    def _check_entries(cls, v):
        return _validate_smiles_list(v)

    @field_validator("n_neighbors", mode="after")
    @classmethod
    def _check_n_neighbors(cls, v):
        return _validate_n_neighbors(v)

    @model_validator(mode="after")
    def _check_lengths(self):
        _check_paired_lengths(self.cycle_smiles, self.cycle_names, "cycle_smiles", "cycle_names")
        return self


@app.post("/calculate_joint_umap")
async def calculate_joint_umap(req: JointUMAPRequest):
    """
    Full joint UMAP embedding of background dataset + all cycle molecules.
    Heavy fit_transform runs in the bounded thread pool.
    """
    if req.dataset_key not in loaded_umap_datasets:
        return JSONResponse(
            status_code=404,
            content={"error": unknown_dataset_message(
                req.dataset_key, loaded_umap_datasets, "UMAP dataset")}
        )

    if not req.cycle_smiles:
        return JSONResponse(
            status_code=400,
            content={"error": (
                "No cycle molecules were submitted, so there is nothing to "
                "plot against the background. Add molecules to a cycle (by "
                "drawing them, pasting SMILES or loading a CSV) and "
                "calculate again."
            )}
        )

    bg_count = len(loaded_umap_datasets[req.dataset_key])
    total_points = bg_count + len(req.cycle_smiles)
    if total_points > MAX_UMAP_POINTS:
        return JSONResponse(
            status_code=413,
            content={"error": (
                f"Too many points for a single UMAP fit "
                f"({total_points} > {MAX_UMAP_POINTS}). "
                f"Reduce the number of cycle molecules."
            )}
        )

    return await run_heavy(_calculate_joint_umap_sync, req)


def _calculate_joint_umap_sync(req: JointUMAPRequest):
    bg_df     = loaded_umap_datasets[req.dataset_key]
    bg_smiles = bg_df["smiles"].tolist()

    all_smiles = bg_smiles + list(req.cycle_smiles)
    all_names  = [f"bg_{i}" for i in range(len(bg_smiles))] + list(req.cycle_names)
    bg_count   = len(bg_smiles)

    fingerprints  = []
    valid_indices = []
    fail_reasons  = {}

    for i, smi in enumerate(all_smiles):
        fp, error_code, error = fingerprint_with_reason(str(smi))
        if fp is not None:
            fingerprints.append(fp)
            valid_indices.append(i)
        else:
            fail_reasons[i] = (error_code, error)

    if len(fingerprints) < MIN_UMAP_POINTS:
        return JSONResponse(
            status_code=400,
            content={"error": (
                f"Only {len(fingerprints)} of {len(all_smiles)} molecules "
                f"could be fingerprinted, and a projection needs at least "
                f"{MIN_UMAP_POINTS}. The molecules that failed are listed "
                f"with their own reasons alongside the results. Correct or "
                f"remove them, or add more molecules, and calculate again."
            )}
        )

    X = np.array(fingerprints, dtype=bool)

    params = dict(UMAP_PARAMS)
    params["n_neighbors"] = min(req.n_neighbors, len(fingerprints) - 1)

    try:
        reducer   = umap.UMAP(**params)
        embedding = reducer.fit_transform(X)
    except Exception:
        logger.exception(
            "Joint UMAP fit failed: dataset=%s, cycle molecules=%d, "
            "fingerprints=%d, n_neighbors=%s",
            req.dataset_key, len(req.cycle_smiles), len(fingerprints),
            params["n_neighbors"])
        return JSONResponse(
            status_code=500,
            content={"error": (
                f"The chemical-space projection could not be fitted for "
                f"'{req.dataset_key}' with {len(fingerprints)} molecules. "
                f"The molecules themselves were read and fingerprinted; it is "
                f"the projection step that failed. Try again with a different "
                f"layout setting or a smaller set of cycle molecules. If "
                f"it keeps failing, the server log records the details."
            )}
        )

    valid_set  = set(valid_indices)
    embed_idx  = 0
    bg_results = []
    cy_results = []

    for orig_idx in range(len(all_smiles)):
        if orig_idx in valid_set:
            entry = {
                "smiles": all_smiles[orig_idx],
                "name":   all_names[orig_idx],
                "umap1":  round(float(embedding[embed_idx, 0]), 4),
                "umap2":  round(float(embedding[embed_idx, 1]), 4),
                "ok":     True,
            }
            embed_idx += 1
        else:
            entry = {
                "smiles": all_smiles[orig_idx],
                "name":   all_names[orig_idx],
                "umap1":  None,
                "umap2":  None,
                "ok":     False,
            }
            if orig_idx >= bg_count:
                entry["error_code"], entry["error"] = fail_reasons[orig_idx]

        if orig_idx < bg_count:
            bg_results.append(entry)
        else:
            cy_results.append(entry)

    bg_ok = [r for r in bg_results if r["ok"]]

    return {
        "background": {
            "umap1":  [r["umap1"]  for r in bg_ok],
            "umap2":  [r["umap2"]  for r in bg_ok],
            "smiles": [r["smiles"] for r in bg_ok],
        },
        "cycle":        cy_results,
        "n_background": len(bg_ok),
        "n_cycle":      len([r for r in cy_results if r["ok"]]),
        "n_failed":     len([r for r in bg_results + cy_results if not r["ok"]]),
        "n_failed_cycle": len([r for r in cy_results if not r["ok"]]),
        "n_neighbors_requested": req.n_neighbors,
        "n_neighbors_used":      params["n_neighbors"],
    }

class CycleOnlyUMAPRequest(BaseModel):
    cycle_smiles: list = Field(..., max_length=MAX_UMAP_TOTAL_MOLECULES)
    cycle_names:  list = Field(..., max_length=MAX_UMAP_TOTAL_MOLECULES)
    n_neighbors:  int = UMAP_PARAMS["n_neighbors"]

    @field_validator("cycle_smiles", "cycle_names")
    @classmethod
    def _check_entries(cls, v):
        return _validate_smiles_list(v)

    @field_validator("n_neighbors", mode="after")
    @classmethod
    def _check_n_neighbors(cls, v):
        return _validate_n_neighbors(v)

    @model_validator(mode="after")
    def _check_lengths(self):
        _check_paired_lengths(self.cycle_smiles, self.cycle_names, "cycle_smiles", "cycle_names")
        return self


@app.post("/calculate_cycle_only_umap")
async def calculate_cycle_only_umap(req: CycleOnlyUMAPRequest):
    """
    UMAP embedding of cycle molecules only — no background dataset.
    Heavy fit_transform runs in the bounded thread pool.
    """
    if not req.cycle_smiles:
        return JSONResponse(
            status_code=400,
            content={"error": (
                "No cycle molecules were submitted, so there is nothing to "
                "project. Add molecules to a cycle (by drawing them, pasting "
                "SMILES or loading a CSV) and calculate again."
            )}
        )
    return await run_heavy(_calculate_cycle_only_umap_sync, req)


def _calculate_cycle_only_umap_sync(req: CycleOnlyUMAPRequest):
    all_smiles = list(req.cycle_smiles)
    all_names  = list(req.cycle_names)

    fingerprints  = []
    valid_indices = []
    fail_reasons  = {}

    for i, smi in enumerate(all_smiles):
        fp, error_code, error = fingerprint_with_reason(str(smi))
        if fp is not None:
            fingerprints.append(fp)
            valid_indices.append(i)
        else:
            fail_reasons[i] = (error_code, error)

    if len(fingerprints) < MIN_UMAP_POINTS:
        return JSONResponse(
            status_code=400,
            content={"error": (
                f"Only {len(fingerprints)} of {len(all_smiles)} molecules "
                f"could be fingerprinted, and a projection needs at least "
                f"{MIN_UMAP_POINTS}. The molecules that failed are listed "
                f"with their own reasons alongside the results. Correct or "
                f"remove them, or add more molecules, and calculate again."
            )}
        )

    X = np.array(fingerprints, dtype=bool)

    params = dict(UMAP_PARAMS)
    params["n_neighbors"] = min(req.n_neighbors, len(fingerprints) - 1)

    try:
        reducer   = umap.UMAP(**params)
        embedding = reducer.fit_transform(X)
    except Exception:
        logger.exception(
            "Cycle-only UMAP fit failed: %d fingerprints, n_neighbors=%s",
            len(fingerprints), params["n_neighbors"])
        return JSONResponse(
            status_code=500,
            content={"error": (
                f"The chemical-space projection could not be fitted for these "
                f"{len(fingerprints)} molecules. They were read and "
                f"fingerprinted; it is the projection step that failed. Try "
                f"again with a different layout setting, or add a background "
                f"dataset to the plot. If it keeps failing, the server "
                f"log records the details."
            )}
        )

    valid_set  = set(valid_indices)
    embed_idx  = 0
    cy_results = []

    for orig_idx in range(len(all_smiles)):
        if orig_idx in valid_set:
            cy_results.append({
                "smiles": all_smiles[orig_idx],
                "name":   all_names[orig_idx],
                "umap1":  round(float(embedding[embed_idx, 0]), 4),
                "umap2":  round(float(embedding[embed_idx, 1]), 4),
                "ok":     True,
            })
            embed_idx += 1
        else:
            error_code, error = fail_reasons[orig_idx]
            cy_results.append({
                "smiles":     all_smiles[orig_idx],
                "name":       all_names[orig_idx],
                "umap1":      None,
                "umap2":      None,
                "ok":         False,
                "error_code": error_code,
                "error":      error,
            })

    return {
        "cycle":    cy_results,
        "n_cycle":  len([r for r in cy_results if r["ok"]]),
        "n_failed": len([r for r in cy_results if not r["ok"]]),
        "n_failed_cycle": len([r for r in cy_results if not r["ok"]]),
        "n_neighbors_requested": req.n_neighbors,
        "n_neighbors_used":      params["n_neighbors"],
    }

# ── Properties endpoints ─────────────────────────────────────────────
@app.get("/dataset_props/{key}")
def get_dataset_props(key: str):
    """Return pre-calculated physicochemical properties for a background dataset."""
    if key not in loaded_props_datasets:
        return JSONResponse(
            status_code=404,
            content={"error": unknown_dataset_message(key, loaded_props_datasets,
                                                      "properties dataset")}
        )
    df = loaded_props_datasets[key]
    # The loader already refuses a props file without smiles; this keeps the
    # route from raising a 500 if such a frame ever reaches it anyway, and
    # answers in the same shape as an unknown dataset.
    if "smiles" not in df.columns:
        return JSONResponse(
            status_code=404,
            content={"error": (
                f"The properties dataset '{key}' has no smiles column, so its "
                f"molecules cannot be identified. Its {key}_props.csv looks "
                f"truncated or hand-edited: regenerate the trio with "
                f"precompute_datasets.py and restart the server."
            )}
        )
    result = {"smiles": df["smiles"].tolist()}
    for col in PROP_COLUMNS:
        if col in df.columns:
            result[col] = [
                None if (v != v) else v  # NaN → None for JSON
                for v in df[col].tolist()
            ]
        else:
            result[col] = [None] * len(df)
    return result


@app.post("/calculate_bulk_props")
async def api_calculate_bulk_props(req: BulkSmilesRequest):
    """Calculate physicochemical properties for a list of SMILES."""
    # CPU-bound: run in the bounded heavy pool so concurrent calls can't
    # oversubscribe the CPU (same guarantee as the UMAP / enumeration paths).
    return await run_heavy(_calculate_bulk_props_sync, req)


def _calculate_bulk_props_sync(req: BulkSmilesRequest):
    results = []
    for i, (smiles, name) in enumerate(zip(req.smiles_list, req.names_list)):
        props = calculate_properties(smiles)
        record = {
            "smiles": smiles,
            "name":   name,
            "ok":     props["MW"] is not None,
            **props
        }
        if not record["ok"]:
            record["error"] = _properties_failure_message(smiles, i)
        results.append(record)
    return {"results": results}


@app.get("/mol_image")
async def mol_image(
    smiles: str = Query(..., min_length=1, max_length=MAX_SMILES_LEN),
    width:  int = Query(400, ge=MIN_IMG_DIM, le=MAX_IMG_DIM),
    height: int = Query(300, ge=MIN_IMG_DIM, le=MAX_IMG_DIM),
):
    try:
        # On the light pool, not the heavy one: a drawing takes milliseconds
        # and must never queue behind conformer generation.
        svg = await light.run(_render_mol_svg, smiles, width, height)
        # On the failure path only: ask standardise() why. FRAGMENT because it
        # was the renderer's last attempt, and it caps wildcards, so a bare
        # attachment point is never reported as the problem.
        report = (await light.run(standardise, smiles, FRAGMENT)
                  if svg is None else None)
    except (HeavyOverloaded, HeavyTimeout):
        raise                                  # handled by the app-wide handlers
    except Exception:
        logger.exception("Depiction failed for %s", short_smiles(smiles))
        return JSONResponse(status_code=500, content={"error": (
            f"The structure {short_smiles(smiles)} could not be drawn. This is "
            f"a fault on the server rather than a problem with the molecule; "
            f"the details are in the server log. Try again, and if the picture "
            f"never appears the rest of the row is still valid without it."
        )})

    if svg is None:
        if (report is not None and report.error_code != UNPARSEABLE
                and report.error):
            return JSONResponse(status_code=400, content={"error": (
                f"The structure {short_smiles(smiles)} cannot be drawn. "
                f"{report.error}"
            )})
        return JSONResponse(status_code=400, content={"error": (
            f"The structure {short_smiles(smiles)} could not be read as "
            f"SMILES, so there is nothing to draw. Check for unclosed rings "
            f"or unbalanced brackets, or redraw it in the structure editor."
        )})
    # The same SMILES and size always draw the same SVG, so a success can be
    # cached. Errors carry no cache header.
    return Response(content=svg, media_type="image/svg+xml",
                    headers={"Cache-Control": "public, max-age=86400"})


# ── SVG rendering (all of it on heavy workers) ───────────────────────
@app.post("/svg_to_pdf")
async def svg_to_pdf(request: Request):
    # The body is read and bounded here rather than declared as Form(...)
    # parameters, because FastAPI would have parsed the whole multipart body
    # into memory before this function was ever entered — any limit checked
    # after that point protects nothing.
    body, error = await read_body_limited(request, MAX_SVG_REQUEST_BYTES)
    if error is not None:
        return error

    async def replay():
        return {"type": "http.request", "body": body, "more_body": False}

    try:
        form = await Request(request.scope, replay).form()
    except Exception:
        return JSONResponse(status_code=400, content={"error": (
            "The export request could not be read as form data, so the plot "
            "was not converted. Reload the page and export again."
        )})

    svg = form.get("svg")
    if not isinstance(svg, str) or not svg.strip():
        return JSONResponse(status_code=400, content={"error": (
            "The export request carried no plot. Wait for the plot to finish "
            "drawing, then export again."
        )})

    _, _, error = validate_svg(svg)
    if error is not None:
        return error

    filename = _sanitize_filename(str(form.get("filename") or "plot"))
    try:
        # CairoSVG is a C library doing real work; called directly from this
        # async endpoint it blocked the event loop for the whole render, so
        # every other request on the process stalled behind one PDF export.
        pdf_bytes = await heavy.run(_svg_to_pdf_bytes, svg)
        return Response(
            content=pdf_bytes,
            media_type="application/pdf",
            headers={"Content-Disposition": f"attachment; filename={filename}.pdf"}
        )
    except Exception:
        logger.exception("SVG to PDF conversion failed (%d bytes of SVG)",
                         len(svg.encode("utf-8")))
        return JSONResponse(status_code=400, content={"error": (
            "This plot could not be converted to PDF. The SVG passed the size "
            "checks but the renderer could not draw it (an embedded font or "
            "image is the usual cause). Export it as PNG instead, or remove "
            "any custom annotation and try again."
        )})


@app.post("/combine_svgs")
async def combine_svgs(request: Request):
    # 1. Bound the body before json.loads() sees it. Calling request.json()
    #    first would buffer and parse, say, 100 SVGs of 5 MB each before the
    #    "too many / too big" checks ran.
    body, error = await read_body_limited(request, MAX_SVG_REQUEST_BYTES)
    if error is not None:
        return error

    try:
        payload = json.loads(body)
    except (ValueError, UnicodeDecodeError):
        return JSONResponse(status_code=400, content={"error": (
            "The export request could not be read as JSON, so nothing was "
            "combined. Reload the page and export again."
        )})
    if not isinstance(payload, dict):
        return JSONResponse(status_code=400, content={"error": (
            "The export request was valid JSON but not an object, so it "
            "carried no structures to combine. Reload the page and export "
            "again."
        )})

    svgs     = payload.get("svgs", [])
    fmt      = payload.get("format", "png")
    filename = _sanitize_filename(str(payload.get("filename", "combined")))

    if not isinstance(svgs, list) or not svgs:
        return JSONResponse(status_code=400, content={"error": (
            "No structures were sent to combine. Select at least one "
            "molecule in the gallery and export again."
        )})
    if len(svgs) > MAX_COMBINE_SVGS:
        return _too_large(
            f"{len(svgs)} SVGs supplied, above the {MAX_COMBINE_SVGS} limit"
        )

    # 2. Total byte budget as well as per-SVG. Without it, MAX_COMBINE_SVGS
    #    documents at MAX_SVG_BYTES each is 200 MB of legal request.
    total_bytes = 0
    for i, svg in enumerate(svgs):
        if not isinstance(svg, str):
            return JSONResponse(status_code=400, content={"error": (
                f"Structure {i + 1} in this export is not a drawing, so the "
                f"set could not be combined. Reload the page and export the "
                f"selection again."
            )})
        total_bytes += len(svg.encode("utf-8"))
        if total_bytes > MAX_TOTAL_SVG_BYTES:
            return _too_large(
                f"SVGs total more than the {MAX_TOTAL_SVG_BYTES}-byte limit"
            )

    try:
        cols = int(payload.get("cols", 2))
    except (TypeError, ValueError):
        cols = 2
    cols = max(1, min(cols, len(svgs)))

    # 3. Validate every SVG's declared geometry *before* rasterising any of
    #    them. A few hundred bytes of SVG can declare a 100000 px canvas, and
    #    at COMBINE_SCALE that is trillions of pixels, so nothing is rendered
    #    until every size has been checked.
    sizes = []
    for i, svg in enumerate(svgs):
        width, height, error = validate_svg(svg, index=i)
        if error is not None:
            return error
        sizes.append((width, height))

    # 4. Size the grid from the largest tile, not the first one. With mixed
    #    sizes, a cell sized from svgs[0] would let a small first image pass the
    #    check and then silently crop every later tile.
    cell_w = math.ceil(max(w for w, _ in sizes) * COMBINE_SCALE)
    cell_h = math.ceil(max(h for _, h in sizes) * COMBINE_SCALE)
    rows   = math.ceil(len(svgs) / cols)
    canvas_w, canvas_h = cell_w * cols, cell_h * rows

    if canvas_w * canvas_h > MAX_COMBINED_PIXELS:
        return _too_large(
            f"Combined canvas would be {canvas_w}x{canvas_h} "
            f"({canvas_w * canvas_h} pixels), above the "
            f"{MAX_COMBINED_PIXELS}-pixel limit"
        )

    # 5. Rasterise and assemble on a heavy worker. CairoSVG and Pillow are
    #    C libraries doing seconds of work; run inline in this async function
    #    they would block the event loop and every other request behind it. One heavy slot covers the whole assembly
    #    rather than one per tile, so a single export cannot occupy the pool.
    try:
        payload, media_type = await heavy.run(
            _combine_svgs_sync, svgs, sizes, cols, cell_w, cell_h,
            canvas_w, canvas_h, fmt,
        )
    except (HeavyOverloaded, HeavyTimeout):
        raise
    except Exception:
        logger.exception("Combining %d SVGs failed (format=%s)", len(svgs), fmt)
        return JSONResponse(status_code=400, content={"error": (
            f"These {len(svgs)} structures could not be combined into one "
            f"{fmt.upper()}. They passed the size checks but the renderer "
            f"could not draw them; the details are in the server log. Try "
            f"the other output format, or export a smaller selection."
        )})

    extension = "pdf" if media_type == "application/pdf" else "png"
    return Response(
        content=payload,
        media_type=media_type,
        headers={"Content-Disposition": f"attachment; filename={filename}.{extension}"},
    )

app.mount("/static", StaticFiles(directory="static"), name="static")