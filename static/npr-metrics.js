/*
 * npr-metrics.js: the per-molecule shape metrics the PMI page reports
 * besides the plotted coordinates: distances to the corners of the NPR
 * triangle, and the rounding and formatting both the saved-cycle CSV and the
 * on-screen panels use for them and for the conformer SD (npr_sd).
 *
 * The corner distances are plain Euclidean distances in (NPR1, NPR2) space to
 * the rod (0, 1), disc (0.5, 0.5) and sphere (1, 1) vertices. They are
 * computed here, from the molecule's plotted npr1/npr2, rather than by the
 * server: they are a view of the coordinates the record already holds, so
 * they follow whichever PMI method produced those coordinates and need never
 * be stored or recalculated.
 *
 * "Missing" has two forms, one per destination: an empty CSV cell (what a
 * spreadsheet reads as no value) and "n/a" on screen. A molecule with no SD
 * (background data, or a cycle saved before npr_sd existed) is missing, not
 * zero.
 *
 * Everything below is pure, so it also runs in Node.
 *
 * The View Structures sorts live here too (GALLERY_SORTS, galleryOrder,
 * galleryMetric). A sort is a view: galleryOrder returns indices into the
 * cycle's molecules and never reorders them, because plot clicks find a
 * molecule by its index in cycle.molecules.
 *
 * Globals: NPR_CORNERS, nprCornerDistances, roundMetric, formatMetric,
 * GALLERY_SORTS, GALLERY_METRIC_LABELS, galleryMetric, galleryOrder,
 * gallerySortSpec.
 * Dependencies: structure-gallery.js (galleryOrderBy), at call time. Loaded
 * by pmi.html, after csv-values.js. Takes no config.
 */

const NPR_CORNERS = {rod: [0, 1], disc: [0.5, 0.5], sphere: [1, 1]};

/**
 * Distances from (npr1, npr2) to each corner of the NPR triangle, unrounded.
 * null when either coordinate is not a finite number.
 */
function nprCornerDistances(npr1, npr2) {
    if (typeof npr1 !== "number" || typeof npr2 !== "number"
        || !Number.isFinite(npr1) || !Number.isFinite(npr2)) return null;
    const out = {};
    for (const [corner, [x, y]] of Object.entries(NPR_CORNERS)) {
        out[corner] = Math.hypot(npr1 - x, npr2 - y);
    }
    return out;
}

function isMetric(value) {
    return typeof value === "number" && Number.isFinite(value);
}

/** value rounded to dp places, or "" (the CSV's empty cell) when missing. */
function roundMetric(value, dp) {
    if (!isMetric(value)) return "";
    return Number(value.toFixed(dp));
}

/** value as a string to dp places, or "n/a" when missing. */
function formatMetric(value, dp) {
    if (!isMetric(value)) return "n/a";
    return value.toFixed(dp);
}

// metric is a corner name or "npr_sd"; "added" has none and keeps the order
// the molecules were added in.
const GALLERY_SORTS = [
    {id: "added",   label: "Order added",       metric: null,     dir: "asc"},
    {id: "rod",     label: "Closest to rod",    metric: "rod",    dir: "asc"},
    {id: "disc",    label: "Closest to disc",   metric: "disc",   dir: "asc"},
    {id: "sphere",  label: "Closest to sphere", metric: "sphere", dir: "asc"},
    {id: "sd_low",  label: "Lowest SD",         metric: "npr_sd", dir: "asc"},
    {id: "sd_high", label: "Highest SD",        metric: "npr_sd", dir: "desc"},
];

// The card line's label and decimal places for each metric: distances to 3 dp
// on screen, the SD to 4 (its values are an order of magnitude smaller).
const GALLERY_METRIC_LABELS = {
    rod:    {label: "Rod distance",    dp: 3},
    disc:   {label: "Disc distance",   dp: 3},
    sphere: {label: "Sphere distance", dp: 3},
    npr_sd: {label: "SD",              dp: 4},
};

function gallerySort(sortId) {
    return GALLERY_SORTS.find(s => s.id === sortId) || GALLERY_SORTS[0];
}

/** The value molecule is sorted on under sortId, or null when it has none. */
function galleryMetric(molecule, sortId) {
    const metric = gallerySort(sortId).metric;
    if (!metric || !molecule) return null;
    if (metric === "npr_sd") {
        return isMetric(molecule.npr_sd) ? molecule.npr_sd : null;
    }
    const d = nprCornerDistances(molecule.npr1, molecule.npr2);
    return d ? d[metric] : null;
}

/**
 * Indices into molecules in display order for sortId. Molecules without a
 * value go last whichever the direction; ties, and the missing tail, keep
 * their original order. An unknown sortId is "added".
 */
function galleryOrder(molecules, sortId) {
    return sharedGalleryOrderBy()(molecules, gallerySortSpec(sortId));
}

/**
 * sortId as a structure-gallery.js sort, {id, label, value, dir}: the form
 * the PMI page configures its gallery with. "added" has no value function.
 */
function gallerySortSpec(sortId) {
    const sort = gallerySort(sortId);
    return {
        id: sort.id, label: sort.label, dir: sort.dir,
        value: sort.metric ? (m => galleryMetric(m, sort.id)) : null,
    };
}

// The ordering itself is structure-gallery.js's galleryOrderBy, shared with
// every page's gallery. In the browser it is a global by the time anything
// sorts (that module loads later in the <head>); under node it is required.
function sharedGalleryOrderBy() {
    return (typeof galleryOrderBy === "function") ? galleryOrderBy
        : require("./structure-gallery.js").galleryOrderBy;
}

if (typeof module !== "undefined" && module.exports) {
    module.exports = {
        NPR_CORNERS, nprCornerDistances, roundMetric, formatMetric,
        GALLERY_SORTS, GALLERY_METRIC_LABELS, galleryMetric, galleryOrder,
        gallerySortSpec,
    };
}
