/*
 * prop-filters.js: the pure logic behind the Properties page's "Filter by
 * property range" card: a cycle's extent for a property, whether a min–max
 * range narrows it, and which molecules a set of ranges keeps.
 *
 * A range is {min, max}; an extent is {min, max} over the molecules with a
 * finite value, or null when none has one. Only a narrowed range filters, so
 * ranges left at the extremes filter nothing. A molecule with no value for a
 * narrowed property fails it: it cannot be shown to be inside the range.
 *
 * Everything here returns indices into the molecules and never reorders or
 * mutates them, because plot clicks find a molecule by its index in
 * cycle.molecules. Removing what fails is the page's job, through the same
 * path a delete takes.
 *
 * The enumeration modal's optional property ranges are typed bounds rather
 * than sliders over a cycle: enumRangeBound reads one typed bound and
 * enumRangesPayload turns a set of them into /enumerate_props'
 * property_ranges, or says which properties are invalid.
 *
 * Globals: propExtent, isNarrowed, rangeSummary, roundToStep, sliderBounds,
 * effectiveRange, enumRangeBound, enumRangesPayload. Dependencies: none. Loaded by properties.html only,
 * directly after csv-values.js (so before enumeration.js). Pure, so it also
 * runs in Node.
 */

function isFiniteValue(v) {
    return typeof v === "number" && Number.isFinite(v);
}

/** {min, max} of molecules[i][key] over finite values, or null for none. */
function propExtent(molecules, key) {
    let min = Infinity, max = -Infinity;
    for (const m of molecules || []) {
        const v = m ? m[key] : undefined;
        if (!isFiniteValue(v)) continue;
        if (v < min) min = v;
        if (v > max) max = v;
    }
    return min === Infinity ? null : {min, max};
}

/** True when range excludes part of extent: min above it or max below it. */
function isNarrowed(range, extent) {
    if (!range || !extent) return false;
    return range.min > extent.min || range.max < extent.max;
}

/**
 * Which molecules pass every narrowed range, inclusive at both ends:
 * {keep: [idx], remove: [idx], missing: n}, where missing counts the removed
 * molecules that have no value for at least one narrowed property.
 */
function rangeSummary(molecules, ranges, extents) {
    const narrowed = Object.keys(ranges || {})
        .filter(k => isNarrowed(ranges[k], (extents || {})[k]));
    const keep = [], remove = [];
    let missing = 0;
    (molecules || []).forEach((m, i) => {
        let pass = true, absent = false;
        for (const k of narrowed) {
            const v = m ? m[k] : undefined;
            if (!isFiniteValue(v)) { pass = false; absent = true; continue; }
            if (v < ranges[k].min || v > ranges[k].max) pass = false;
        }
        if (pass) keep.push(i);
        else { remove.push(i); if (absent) missing++; }
    });
    return {keep, remove, missing};
}

// The decimals a step is written with, so 0.1 * 3 comes back as 0.3.
function stepDecimals(step) {
    const s = String(step);
    const dot = s.indexOf(".");
    return dot === -1 ? 0 : s.length - dot - 1;
}

/**
 * value on the grid of step: "round" (the default) to the nearest, "floor"
 * down or "ceil" up. The 1e-9 keeps a value already on the grid, such as
 * 1.2 / 0.1 = 11.999…, from moving one step.
 */
function roundToStep(value, step, mode) {
    const q = value / step;
    const n = mode === "floor" ? Math.floor(q + 1e-9)
            : mode === "ceil"  ? Math.ceil(q - 1e-9)
            : Math.round(q);
    return Number((n * step).toFixed(stepDecimals(step)));
}

/**
 * The slider's own bounds for extent: the extent widened outward to the
 * step. A range input only reaches values on its step grid, so a slider
 * bounded at the raw extent could not reach a max such as 400.04 at step 0.1
 * and would narrow the moment it was touched.
 */
function sliderBounds(extent, step) {
    if (!extent) return null;
    return {min: roundToStep(extent.min, step, "floor"),
            max: roundToStep(extent.max, step, "ceil")};
}

/**
 * The range in force for a stored {min, max}, where null means "follow the
 * bound": each end clamped into bounds, min never above max.
 */
function effectiveRange(stored, bounds) {
    if (!bounds) return null;
    const clamp = v => Math.min(bounds.max, Math.max(bounds.min, v));
    const s = stored || {};
    const min = isFiniteValue(s.min) ? clamp(s.min) : bounds.min;
    const max = isFiniteValue(s.max) ? clamp(s.max) : bounds.max;
    return {min: Math.min(min, max), max};
}

/**
 * One typed enumeration bound: null when blank (no bound), the number when
 * it is a finite number, NaN for anything else.
 */
function enumRangeBound(text) {
    const t = String(text == null ? "" : text).trim();
    if (t === "") return null;
    const v = Number(t);
    return Number.isFinite(v) ? v : NaN;
}

/**
 * The property_ranges for typed bounds {key: {min, max}} (strings):
 * {ranges, invalid}. ranges holds only the properties with a bound set, each
 * {min?, max?}, and is null when none is; invalid lists the properties with
 * a bound that is not a number or a min above its max. Bounds are inclusive,
 * as on the server.
 */
function enumRangesPayload(typed) {
    const ranges = {}, invalid = [];
    for (const key of Object.keys(typed || {})) {
        const min = enumRangeBound(typed[key] && typed[key].min);
        const max = enumRangeBound(typed[key] && typed[key].max);
        if (Number.isNaN(min) || Number.isNaN(max)
                || (min !== null && max !== null && min > max)) {
            invalid.push(key);
            continue;
        }
        if (min === null && max === null) continue;
        ranges[key] = {};
        if (min !== null) ranges[key].min = min;
        if (max !== null) ranges[key].max = max;
    }
    return {ranges: Object.keys(ranges).length ? ranges : null, invalid};
}

if (typeof module !== "undefined" && module.exports) {
    module.exports = {
        propExtent, isNarrowed, rangeSummary, roundToStep, sliderBounds,
        effectiveRange, enumRangeBound, enumRangesPayload,
    };
}
