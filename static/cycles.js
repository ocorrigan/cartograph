/*
 * cycles.js: the cycle data model and its rendering.
 *
 * A cycle is one named, styled collection of molecules. All three tools show
 * four of them, let you switch between them with tabs, rename them, style
 * them, add and remove molecules, and save or reload them as CSV. This module
 * owns that model: the `cycles` array, which one is selected, the molecule
 * list rendering, and every mutation the tabs and side panel drive.
 *
 * The common record shape
 * -----------------------
 * A molecule is `{ name, smiles, date_added }` plus whatever the page needs:
 * npr1/npr2 on the PMI page, umap1/umap2 on the UMAP page, ten descriptors on
 * the Properties page. This module never reads those extra fields, so pages
 * attach them freely; only saveCycle needs to know they exist, and it is told
 * through `csvHeaders`.
 *
 * A cycle is `{ name, colour, show, molecules }` plus the appearance controls
 * that page offers. PMI and UMAP have a marker size and an alpha; Properties
 * has a single opacity. Rather than carry a union of all three, a page
 * declares its controls in `appearance` and the module drives them generically.
 *
 * Per-page configuration
 * ----------------------
 * Call configureCycles() once, before anything else runs:
 *
 *   configureCycles({
 *       appearance: [{key: "size", input: "cycle-size", label: "cycle-size-val"}],
 *       defaults:   {size: 8, alpha: 0.8},
 *       redraw:     updatePlot,
 *       afterMutate: null,
 *       csvHeaders: ["name", "smiles", "npr1", "npr2", "date_added"],
 *       csvValue:   null,
 *       fileSuffix: "_pmi.csv",
 *   });
 *
 * `redraw` exists because the pages disagree on the name: updatePlot on PMI
 * and UMAP, updatePlots on Properties, which draws ten. `afterMutate` exists
 * for the UMAP page, which marks its embedding stale whenever the molecule set
 * changes; the other pages supply nothing and behave exactly as before.
 *
 * `csvValue(molecule, header)` is for a saved column whose name differs from
 * the field it comes from: the PMI page writes `conformers` from `confs`,
 * because the CSV is read by people and the record is read by code. Pages
 * that supply nothing get row[header] exactly as before.
 *
 * Dependencies: safe-dom.js (elem, replaceChildren, cssColour, safeFilename),
 * ui-utils.js (val, checked, showConfirm) and csv-values.js (toCsv). Load this
 * module after all three.
 *
 * Not here: getting molecules *into* a cycle. addSmilesToCycle,
 * addManualSmiles, handleCSVLoad and handleSavedCycleLoad stay on the pages,
 * because they are genuinely different pipelines: different endpoints,
 * different record fields, streaming on one page and not on the others. They
 * call into this module once they hold records.
 */

const CYCLE_COUNT = 4;

const CYCLE_BASE_DEFAULTS = [
    { name: "Cycle 1", colour: "#4A90D9", show: true },
    { name: "Cycle 2", colour: "#2E7D32", show: true },
    { name: "Cycle 3", colour: "#F5A623", show: true },
    { name: "Cycle 4", colour: "#9B59B6", show: true },
];

const cycleConfig = {
    appearance:  [],
    defaults:    {},
    redraw:      () => {},
    afterMutate: null,
    csvHeaders:  ["name", "smiles", "date_added"],
    csvValue:    null,
    fileSuffix:  ".csv",
};

let cycles = [];
let selectedCycle = 1;

/** Apply the page's configuration and build its four cycles. */
function configureCycles(config) {
    Object.assign(cycleConfig, config || {});
    cycles = CYCLE_BASE_DEFAULTS.map(base => ({
        ...base,
        ...cycleConfig.defaults,
        molecules: [],
    }));
    return cycles;
}

/** The cycle the tabs currently have selected. */
function currentCycle() {
    return cycles[selectedCycle - 1];
}

/** Run the page's post-mutation hook, if any, then redraw. */
function afterCycleMutation() {
    if (cycleConfig.afterMutate) cycleConfig.afterMutate();
    cycleConfig.redraw();
}

// ── Tabs and the appearance panel ────────────────────────────────────
function selectCycle(num) {
    saveCycleUIToState();          // keep the outgoing cycle's edits
    selectedCycle = num;

    for (let i = 1; i <= CYCLE_COUNT; i++) {
        const tab = document.getElementById(`tab-${i}`);
        tab.style.opacity = i === num ? "1" : "0.5";
        tab.textContent = cycles[i - 1].name;
    }

    const c = cycles[num - 1];
    document.getElementById("cycle-name").value   = c.name;
    document.getElementById("show-cycle").checked = c.show;
    document.getElementById("cycle-colour").value = c.colour;

    for (const field of cycleConfig.appearance) {
        const input = document.getElementById(field.input);
        if (input) input.value = c[field.key];
        if (field.label) {
            const label = document.getElementById(field.label);
            if (label) label.textContent = c[field.key];
        }
    }

    renderMolList();
    cycleConfig.redraw();
}

function saveCycleUIToState() {
    const c = currentCycle();
    if (!c) return;
    c.show   = checked("show-cycle");
    c.colour = val("cycle-colour");
    for (const field of cycleConfig.appearance) {
        c[field.key] = parseFloat(val(field.input));
    }
}

function updateCycleName() {
    const name = val("cycle-name");
    currentCycle().name = name;
    document.getElementById(`tab-${selectedCycle}`).textContent = name;
    cycleConfig.redraw();
}

// ── The molecule list ────────────────────────────────────────────────
function renderMolList() {
    const c   = currentCycle();
    const el  = document.getElementById("mol-list");
    const cnt = document.getElementById("mol-count");
    cnt.textContent = c.molecules.length;

    if (c.molecules.length === 0) {
        replaceChildren(el, elem("p", {
            text: "No molecules yet",
            style: {fontSize: "11px", color: "#aaa", textAlign: "center", padding: "8px"},
        }));
        return;
    }

    // Built as DOM nodes: the SMILES is a CSV-controlled string, and putting it
    // into a title="..." attribute by hand would let a double quote end the
    // attribute and turn whatever followed into live markup.
    replaceChildren(el, c.molecules.map((m, i) => elem("div", {className: "mol-item"}, [
        elem("div", {className: "mol-dot", style: {background: cssColour(c.colour)}}),
        elem("span", {className: "mol-name", text: `Molecule ${i + 1}`, title: m.smiles}),
        m.embedFailed
            ? elem("span", {className: "mol-warn", text: "⚠", title: m.embedError})
            : null,
        elem("button", {
            className: "mol-remove",
            text: "✕",
            on: {click: () => removeMolecule(i)},
        }),
    ])));
}

// ── Mutations ────────────────────────────────────────────────────────
function removeMolecule(idx) {
    showConfirm(
        "Remove Molecule",
        `Are you sure you want to remove "Molecule ${idx + 1}" from ${currentCycle().name}?`,
        () => {
            currentCycle().molecules.splice(idx, 1);
            renderMolList();
            afterCycleMutation();
        }
    );
}

function clearCycle() {
    showConfirm(
        "Clear Cycle",
        `Are you sure you want to clear all molecules from ${currentCycle().name}?`,
        () => {
            currentCycle().molecules = [];
            renderMolList();
            afterCycleMutation();
        }
    );
}

// ── Embedding results ────────────────────────────────────────────────
/**
 * Rebuild per-cycle molecule lists from an embedding response without
 * dropping anything. Returns a new array of arrays (one per cycle); the
 * inputs are not mutated. A molecule whose result is not ok keeps its place
 * with umap1/umap2 = null and embedFailed/embedError set; a molecule that
 * succeeds has any earlier failure flag cleared.
 * Throws if results.length !== cycleMap.length, so the caller can leave the
 * existing cycles untouched.
 */
function mergeEmbeddingResults(cycleMap, results, cycleCount) {
    if (!Array.isArray(cycleMap) || !Array.isArray(results)
            || results.length !== cycleMap.length) {
        throw new Error(
            `Embedding response has ${Array.isArray(results) ? results.length : "no"} ` +
            `cycle results for ${Array.isArray(cycleMap) ? cycleMap.length : "no"} molecules`);
    }

    const merged = [];
    for (let i = 0; i < cycleCount; i++) merged.push([]);

    cycleMap.forEach(({cycleIdx, molecule}, j) => {
        const result = results[j] || {};
        const copy   = {...molecule};
        if (result.ok) {
            copy.umap1 = result.umap1;
            copy.umap2 = result.umap2;
            delete copy.embedFailed;
            delete copy.embedError;
        } else {
            copy.umap1       = null;
            copy.umap2       = null;
            copy.embedFailed = true;
            copy.embedError  = result.error || result.error_code || "could not be fingerprinted";
        }
        merged[cycleIdx].push(copy);
    });
    return merged;
}

/**
 * Count molecules flagged embedFailed across all cycles, and molecules in
 * total. Pure; drives the UMAP page's "could not be placed" notice.
 */
function countEmbedFailures(cycleList) {
    let failed = 0;
    let total  = 0;
    for (const c of cycleList || []) {
        for (const m of (c && c.molecules) || []) {
            total++;
            if (m.embedFailed) failed++;
        }
    }
    return {failed, total};
}

// ── Cycle capacity ───────────────────────────────────────────────────
/**
 * How many of `incoming` new molecules fit in a cycle that already holds
 * `current`, under a ceiling of `cap`: {fit, dropped}. The caller adds the
 * first `fit`, in their existing order, and drops the rest. A cap that is
 * not a positive number means no ceiling. Pure; the PMI page caps each
 * cycle at the server's MAX_PMI_PRODUCTS.
 */
function cycleRoom(current, incoming, cap) {
    const want = Math.max(0, Math.floor(Number(incoming) || 0));
    if (!(Number(cap) > 0)) return {fit: want, dropped: 0};
    const room = Math.max(0, Math.floor(cap) - Math.max(0, Number(current) || 0));
    const fit  = Math.min(want, room);
    return {fit, dropped: want - fit};
}

/** What the user is told when `dropped` molecules did not fit in a cycle. */
function cycleCapMessage(cycleName, cap, dropped) {
    return `${cycleName} is limited to ${cap} molecules on this server; ` +
           `${dropped} ${dropped === 1 ? "was" : "were"} not added`;
}

// ── Saving and loading ───────────────────────────────────────────────
function saveCycle() {
    const c = currentCycle();
    if (c.molecules.length === 0) {
        alert("No molecules to save in this cycle");
        return;
    }

    // csv-values.js quotes what needs it, doubles inner quotes, defuses
    // spreadsheet formulas in user-supplied names, and emits a BOM so Excel
    // reads the file as UTF-8.
    const rows = cycleConfig.csvValue
        ? c.molecules.map(m => Object.fromEntries(
            cycleConfig.csvHeaders.map(h => [h, cycleConfig.csvValue(m, h)])))
        : c.molecules;
    const csv  = toCsv(cycleConfig.csvHeaders, rows);
    const blob = new Blob([csv], { type: "text/csv" });
    const url  = URL.createObjectURL(blob);
    const a    = document.createElement("a");
    a.href     = url;
    a.download = safeFilename(c.name, cycleConfig.fileSuffix, "cycle");
    a.click();
    URL.revokeObjectURL(url);
}

/** Open the file picker for a previously saved cycle CSV. */
function loadSavedCycle() {
    document.getElementById("saved-cycle-input").click();
}

/** Open the file picker for a plain SMILES CSV. */
function loadCycleCSV() {
    document.getElementById("csv-file-input").click();
}

/**
 * Rename the selected cycle after a file load and sync the name field and tab.
 * Every page does this identically at the end of its loader.
 */
function renameCycleFromFile(filename) {
    const stem = String(filename).replace(/\.csv$/i, "");
    currentCycle().name = stem;
    document.getElementById("cycle-name").value = stem;
    document.getElementById(`tab-${selectedCycle}`).textContent = stem;
    return stem;
}

if (typeof module !== "undefined" && module.exports) {
    module.exports = {
        CYCLE_COUNT, CYCLE_BASE_DEFAULTS, cycleConfig,
        configureCycles, currentCycle, afterCycleMutation,
        selectCycle, saveCycleUIToState, updateCycleName,
        renderMolList, removeMolecule, clearCycle, mergeEmbeddingResults,
        countEmbedFailures, cycleRoom, cycleCapMessage, saveCycle, loadSavedCycle, loadCycleCSV, renameCycleFromFile,
    };
}
