/*
 * param-labels.js: the friendly names for the two user-selectable parameters,
 * and the pure logic both pages need to label a plot with them.
 *
 * The API speaks in ids and numbers: a PMI method is one of c10_lowest,
 * c10_mean, c30_lowest and c30_mean (num_confs 10 or 30, aggregate lowest or
 * mean), and n_neighbors is 5, 15 or 30. Those are what the server
 * validates, echoes back and records in a manifest, and they are what a
 * figure caption or a methods section has to quote. "30 · ensemble average",
 * Local, Balanced and Global are presentation only, and they live here so
 * that the pages cannot drift into calling the same setting by two
 * different names.
 *
 * Everything below is pure: it takes numbers and molecule records and returns
 * strings. No DOM, no fetch, no page state, so it runs in Node as well as in
 * a browser.
 *
 * A note on the defaults, because it drives the tagging rules. The default
 * PMI method (PMI_DEFAULT_METHOD, 30 · ensemble average) is what the page
 * selects on load, and Balanced (15) is the published UMAP setting. So the
 * default is the silent case: a cycle computed entirely with the default
 * method gets no tag at all, because tagging it would put the method into
 * every figure legend the application produces. Only a departure from the
 * default is worth the reader's attention.
 *
 * Dependencies: none. Load it after safe-dom.js and before any inline script.
 */

/**
 * The PMI methods, in display order: the conformer count, and how the
 * conformer ensemble becomes one point. These match cartograph/config.py's
 * PMI_METHODS. "Ensemble average" is explained in the same words in every
 * tooltip and in action-info.js.
 */
const ENSEMBLE_AVERAGE_TEXT =
    "Ensemble average is the mean NPR over all converged conformers, less " +
    "sensitive to which single conformer happens to be lowest in energy.";

const PMI_METHODS = [
    { id: "c10_lowest", num_confs: 10, aggregate: "lowest",
      label: "10 · lowest energy",
      tooltip: "10 conformers; the shape of the lowest-energy one. Roughly 3× " +
               "faster than 30. Flexible molecules may land in slightly " +
               "different positions than with 30." },
    { id: "c10_mean",   num_confs: 10, aggregate: "mean",
      label: "10 · ensemble average",
      tooltip: "10 conformers, averaged. " + ENSEMBLE_AVERAGE_TEXT +
               " Roughly 3× faster than 30." },
    { id: "c30_lowest", num_confs: 30, aggregate: "lowest",
      label: "30 · lowest energy",
      tooltip: "30 conformers; the shape of the lowest-energy one. The " +
               "published protocol of the original background datasets." },
    { id: "c30_mean",   num_confs: 30, aggregate: "mean",
      label: "30 · ensemble average",
      tooltip: "30 conformers, averaged. " + ENSEMBLE_AVERAGE_TEXT +
               " Recommended for figures." },
];

/** What the PMI page selects on load, for its molecules and its background. */
const PMI_DEFAULT_METHOD = "c30_mean";
const PMI_DEFAULT_BACKGROUND_METHOD = "c30_mean";

/** The background set every dataset has: {stem}_pmi.csv itself. */
const PMI_BACKGROUND_BASE_METHOD = "c30_lowest";

/** UMAP neighbourhood options, in display order. */
const UMAP_NEIGHBOUR_MODES = [
    { value: 5,  label: "Local",    tooltip: "Emphasises close analogues; clusters split apart." },
    { value: 15, label: "Balanced", tooltip: "Standard setting, matching the published background layouts." },
    { value: 30, label: "Global",   tooltip: "Smoother overall layout; fine structure blurs. Distances between clusters are still not chemically meaningful." },
];
const UMAP_DEFAULT_NEIGHBOURS = 15;

/** The PMI_METHODS entry for an id, or null if it is not an offered method. */
function pmiMethod(id) {
    return PMI_METHODS.find((m) => m.id === id) || null;
}

/** The method id for a (num_confs, aggregate) pair, or null. */
function pmiMethodId(numConfs, aggregate) {
    const method = PMI_METHODS.find(
        (m) => m.num_confs === numConfs && m.aggregate === aggregate);
    return method ? method.id : null;
}

/**
 * The label for a method id, or null if it is not one of the offered
 * methods. Null rather than a guess: an id this build does not offer came
 * from somewhere else (an imported CSV, an older cycle), and inventing a
 * name for it would be a claim about how it was computed.
 */
function pmiMethodLabel(id) {
    const method = pmiMethod(id);
    return method ? method.label : null;
}

/** A method's tooltip, marked "(default)" when it is the default. */
function pmiMethodTooltip(id, defaultId = PMI_DEFAULT_METHOD) {
    const method = pmiMethod(id);
    if (!method) return null;
    return id === defaultId ? `${method.tooltip} (default)` : method.tooltip;
}

/**
 * The method a saved-cycle CSV row records, from its pmi_method cell and its
 * conformer-count cell. `methodCell` is undefined when the file has no
 * pmi_method column at all.
 *
 * A file with no pmi_method column was saved before ensemble averaging
 * existed, when every PMI came from the lowest-energy conformer, so a row
 * that records a conformer count n is c{n}_lowest. That is how it was
 * computed, not a guess. A file that has the column means what it says: a
 * blank or unknown cell is "not recorded" (undefined), never inferred.
 */
function savedPmiMethod(methodCell, confsCell) {
    if (methodCell !== undefined) {
        const id = String(methodCell ?? "").trim();
        return pmiMethod(id) ? id : undefined;
    }
    if (confsCell === undefined || confsCell === null) return undefined;
    const text = String(confsCell).trim();
    if (text === "") return undefined;
    return pmiMethodId(Number(text), "lowest") ?? undefined;
}

/** The label for a neighbourhood size, or null if it is not offered. */
function neighbourLabel(n) {
    const mode = UMAP_NEIGHBOUR_MODES.find((m) => m.value === n);
    return mode ? mode.label : null;
}

/**
 * The legend tag for a whole cycle, from its molecules' `pmi_method` fields.
 *
 * All the default method (or nothing recorded) -> "" (the default is silent)
 * All one other method                          -> that method's label
 * More than one method present                  -> "Mixed"
 *
 * Molecules with no recorded method are ignored rather than counted as a
 * second value. A cycle loaded from a CSV written before either column
 * existed has no method to report, and calling that "Mixed" would invent a
 * conflict that is not in the data.
 */
function cycleConformerTag(molecules, defaultId = PMI_DEFAULT_METHOD) {
    if (!molecules || !molecules.length) return "";

    const methods = new Set();
    for (const mol of molecules) {
        if (!mol) continue;
        if (pmiMethodLabel(mol.pmi_method) !== null) methods.add(mol.pmi_method);
    }

    if (methods.size === 0) return "";
    if (methods.size > 1) return "Mixed";

    const only = [...methods][0];
    return only === defaultId ? "" : pmiMethodLabel(only);
}

/**
 * A cycle's name as the plot legend should show it: the name alone when the
 * cycle was computed with the default method, or "Name · Tag" when it was
 * not.
 */
function cycleLegendName(baseName, molecules, defaultId = PMI_DEFAULT_METHOD) {
    const tag = cycleConformerTag(molecules, defaultId);
    return tag ? `${baseName} · ${tag}` : baseName;
}

/**
 * The hover line for one point, from its method id. Always says something:
 * a point with no recorded method is reported as such rather than silently
 * assumed to be the default, since that assumption is exactly what a mixed
 * cycle breaks.
 */
function conformerHoverText(id) {
    const label = pmiMethodLabel(id);
    return label === null ? "PMI method: not recorded" : `PMI method: ${label}`;
}

/**
 * The background set to show instead when the wanted one is not available
 * for a dataset: the default background method if that dataset has it, else
 * the published base file, which every dataset has, else whatever it does
 * have first. null when `available` is empty.
 */
function fallbackBackgroundMethod(available, defaultId = PMI_DEFAULT_BACKGROUND_METHOD) {
    if (!Array.isArray(available) || available.length === 0) return null;
    if (available.includes(defaultId)) return defaultId;
    if (available.includes(PMI_BACKGROUND_BASE_METHOD)) return PMI_BACKGROUND_BASE_METHOD;
    return available[0];
}

/**
 * The one-line warning for when the page's molecules and its background are
 * computed with different methods. "" when they match, or when either is not
 * an offered method, about which there is nothing true to say.
 */
function backgroundMismatchNote(calcId, backgroundId) {
    const calc = pmiMethodLabel(calcId);
    const background = pmiMethodLabel(backgroundId);
    if (calc === null || background === null || calcId === backgroundId) return "";
    return `Your molecules use ${calc}; the background uses ${background}. ` +
           "Positions are not strictly comparable.";
}

/**
 * How to describe the layout actually used by a fit.
 *
 * UMAP cannot ask for more neighbours than there are other points, so a small
 * cycle clamps the setting below the request. The plot then is not the layout
 * the user selected, and saying so is the honest option: a silent clamp would
 * have the label claim a setting the fit never used.
 */
function umapLayoutLabel(requested, used) {
    const label = neighbourLabel(requested) || `n = ${requested}`;
    if (used === undefined || used === null || used === requested) return label;
    if (used > requested) return label;
    return `${label} (n = ${used}, limited by set size)`;
}

if (typeof module !== "undefined" && module.exports) {
    module.exports = {
        ENSEMBLE_AVERAGE_TEXT, PMI_METHODS, PMI_DEFAULT_METHOD,
        PMI_DEFAULT_BACKGROUND_METHOD, PMI_BACKGROUND_BASE_METHOD,
        UMAP_NEIGHBOUR_MODES, UMAP_DEFAULT_NEIGHBOURS,
        pmiMethod, pmiMethodId, pmiMethodLabel, pmiMethodTooltip,
        savedPmiMethod, neighbourLabel, cycleConformerTag,
        cycleLegendName, conformerHoverText, fallbackBackgroundMethod,
        backgroundMismatchNote, umapLayoutLabel,
    };
}
