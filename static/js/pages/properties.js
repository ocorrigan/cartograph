// ── Property definitions ─────────────────────────────────────────────
// dp is the precision a value is shown to in View Structures: counts and the
// Bertz index as integers, MW and TPSA to 1 dp, the fractional scores to 2.
const PROPS = [
    { key: "MW",             label: "Molecular Weight",      unit: "Da", dp: 1 },
    { key: "clogP",          label: "cLogP",                 unit: "",   dp: 2 },
    { key: "QED",            label: "QED",                   unit: "",   dp: 2 },
    { key: "aromatic_rings", label: "Aromatic Rings",        unit: "",   dp: 0 },
    { key: "rot_bonds",      label: "Rotatable Bonds",       unit: "",   dp: 0 },
    { key: "TPSA",           label: "Polar Surface Area",    unit: "Å²", dp: 1 },
    { key: "Fsp3",           label: "Fsp3",                  unit: "",   dp: 2 },
    { key: "bertz",          label: "Bertz Complexity",      unit: "",   dp: 0 },
    { key: "HBD",            label: "H-Bond Donors",         unit: "",   dp: 0 },
    { key: "HBA",            label: "H-Bond Acceptors",      unit: "",   dp: 0 },
];

const binSizes = {
    MW:             10,
    clogP:          0.5,
    QED:            0.05,
    aromatic_rings: 1,
    rot_bonds:      1,
    TPSA:           5,
    Fsp3:           0.05,
    HBD:            1,
    HBA:            1,
    bertz:          10,
};

// The property range filter's slider steps: whole numbers for the counts
// and the Bertz index, 0.1 for MW and TPSA, 0.01 for the fractional scores.
const FILTER_STEPS = {
    MW:             0.1,
    clogP:          0.01,
    QED:            0.01,
    aromatic_rings: 1,
    rot_bonds:      1,
    TPSA:           0.1,
    Fsp3:           0.01,
    HBD:            1,
    HBA:            1,
    bertz:          1,
};

// ── State ────────────────────────────────────────────────────────────
let bgData = {};

// Stripping nulls from a background property array is O(n) over the whole
// dataset, and updatePlots() did it once per property on every redraw.
// The cleaned arrays only change when a new dataset is loaded, so cache them
// against the identity of the bgData object.
let bgCleanCache = { src: null, byKey: {} };

function bgCleanValues(key) {
    if (bgCleanCache.src !== bgData) {
        bgCleanCache = { src: bgData, byKey: {} };
    }
    if (!(key in bgCleanCache.byKey)) {
        bgCleanCache.byKey[key] = (bgData[key] || [])
            .filter(v => v !== null && v !== undefined);
    }
    return bgCleanCache.byKey[key];
}
let scaffoldSmiles = null;

// datasets.js owns the picker; this page owns loading a dataset's contents.
configureDatasets({
    load: (key) => loadDataset(key),
});

// cycles.js owns the cycle model; this declares what this page's UI offers.
// This page has a single opacity control rather than the size+alpha pair, and
// redraws ten plots rather than one.
configureCycles({
    appearance: [
        {key: "opacity", input: "cycle-opacity", label: "cycle-opacity-val"},
    ],
    defaults:   {opacity: 0.7},
    redraw:     () => updatePlots(),
    // seed is blank for anything but a seeded enumeration.
    csvHeaders: ["name", "smiles", "MW", "clogP", "QED", "aromatic_rings",
                 "rot_bonds", "TPSA", "Fsp3", "HBD", "HBA", "bertz", "seed",
                 "date_added"],
    fileSuffix: "_props.csv",
});

// ── Functional group exclusions ──────────────────────────────────────
// fg-filters.js owns the exclusion catalogue and panel; this page owns the
// R-group state the ticks are stored in.
configureFgFilters({})
    .then(catalogue => {
        for (const rNum of [1, 2, 3]) mountFgExclusionPanel(rNum, catalogue);
    })
    .catch(err => console.error("Functional group filters unavailable:", err));

// enumeration.js owns the modal and the run; this declares this page's
// product slider, where it posts, and the descriptors it keeps per product.
configureEnumeration({
    maxProducts:     1000,
    defaultProducts: 200,
    // Streams NDJSON progress frames, then one complete frame carrying the
    // results: the same frames as /enumerate_umap.
    endpoint:        "/enumerate_props",
    // The default body, plus property_ranges only when a bound is set, so a
    // run without ranges sends exactly what it always has.
    buildPayload: (rGroups, numProducts) => {
        const {ranges} = enumRangesPayload(enumRangesTyped());
        return {
            scaffold_smiles: scaffoldSmiles,
            r_groups:        rGroups,
            max_products:    numProducts,
            ...(ranges ? {property_ranges: ranges} : {}),
        };
    },
    progressNote: (msg) => typeof msg.out_of_range === "number"
        ? `${msg.out_of_range} outside property ranges discarded` : "",
    onResults: (data, run) => {
        // Add results to current cycle
        const c = cycles[selectedCycle - 1];
        for (const mol of data.results) {
            c.molecules.push({
                name:           mol.name,
                smiles:         mol.smiles,
                date_added:     formatDate(),
                MW:             mol.MW,
                clogP:          mol.clogP,
                QED:            mol.QED,
                aromatic_rings: mol.aromatic_rings,
                rot_bonds:      mol.rot_bonds,
                TPSA:           mol.TPSA,
                Fsp3:           mol.Fsp3,
                HBD:            mol.HBD,
                HBA:            mol.HBA,
                bertz:          mol.bertz,
                // The seed of a seeded run; Random leaves it unrecorded.
                seed:           run.seed ?? undefined,
            });
        }
        let text = `✅ Added ${data.successful} products to ${c.name} (${data.failed} failed)`;
        // Only a run that sent ranges reports out_of_range and echoes them.
        if (data.property_ranges) {
            text += ` · ${data.out_of_range} outside property ranges discarded`;
            if (data.successful < data.requested) {
                text += ` · Short of the ${data.requested} requested: only ` +
                        `${data.successful} products within the property ranges ` +
                        "were found before sampling stopped";
            }
        }
        return text;
    },
    afterRun: () => updatePlots(),
});

// ── Enumeration property ranges ──────────────────────────────────────
// Optional bounds the server applies during the run: a product outside them
// is discarded and sampling continues. The enumeration modal's markup is
// shared with pmi and umap, so it carries only the empty #enum-prop-ranges
// and the rows are built here. Blank is no bound.
const enumRangeInputs = {};

function enumRangesTyped() {
    const typed = {};
    for (const key in enumRangeInputs) {
        const {min, max} = enumRangeInputs[key];
        // A number input reads "" for text it cannot parse; say so instead,
        // so a typo is an error rather than a silently dropped bound.
        const read = (input) => input.validity.badInput ? "invalid" : input.value;
        typed[key] = {min: read(min), max: read(max)};
    }
    return typed;
}

function validateEnumRanges() {
    const {invalid} = enumRangesPayload(enumRangesTyped());
    for (const key in enumRangeInputs) {
        const bad = invalid.includes(key);
        enumRangeInputs[key].row.classList.toggle("invalid", bad);
        for (const input of [enumRangeInputs[key].min, enumRangeInputs[key].max]) {
            input.setAttribute("aria-invalid", String(bad));
        }
    }
    const message = document.getElementById("enum-ranges-error");
    message.textContent = invalid.length === 0 ? "" :
        "Check " + invalid.map(k => PROPS.find(p => p.key === k).label).join(", ") +
        ": each bound must be a number, and min must not exceed max.";
    // The run button is in the shared markup, which gives it no id.
    const run = document.querySelector('#enum-modal [data-on-click="runEnumeration"]');
    if (run) run.disabled = invalid.length > 0;
}

function clearEnumRanges() {
    for (const key in enumRangeInputs) {
        enumRangeInputs[key].min.value = "";
        enumRangeInputs[key].max.value = "";
    }
    validateEnumRanges();
}

function buildEnumRanges() {
    const host = document.getElementById("enum-prop-ranges");
    if (!host) return;
    const bound = (p, end) => elem("input", {
        className: "enum-range-num",
        id: `enum-range-${p.key}-${end}`,
        attrs: {type: "number", step: FILTER_STEPS[p.key], placeholder: end,
                "aria-label": `${p.label} ${end}`},
        on: {input: () => validateEnumRanges()},
    });
    const rows = PROPS.map(p => {
        const min = bound(p, "min");
        const max = bound(p, "max");
        const row = elem("div", {className: "enum-range-row", dataset: {key: p.key}}, [
            elem("span", {className: "enum-range-label",
                          text: p.unit ? `${p.label} (${p.unit})` : p.label}),
            min, max,
        ]);
        enumRangeInputs[p.key] = {row, min, max};
        return row;
    });
    replaceChildren(host, elem("details", {className: "enum-ranges", id: "enum-ranges"}, [
        elem("summary", {text: "Property ranges (optional)"}),
        elem("p", {className: "enum-step-hint enum-ranges-hint",
                   text: "Products outside these ranges are discarded and " +
                         "sampling continues. The Total possible count ignores them."}),
        ...rows,
        elem("p", {className: "enum-ranges-error", id: "enum-ranges-error",
                   attrs: {role: "alert"}}),
        elem("button", {className: "enum-ranges-clear", id: "enum-ranges-clear",
                        text: "Clear", attrs: {type: "button"},
                        on: {click: () => clearEnumRanges()}}),
    ]));
}

buildEnumRanges();

// View Structures: added order, or any property either way. A sort id is
// "<key>_desc" / "<key>_asc"; the value is the molecule's own record, as
// /calculate_bulk_props and /enumerate_props return it. Cards show only the
// structure until a panel is sorted by a property.
configureStructureGallery({
    sorts: [{id: "added", label: "Order added", value: null, dir: "asc"}].concat(
        ...PROPS.map(p => [
            {id: `${p.key}_desc`, label: `${p.label}, high to low`,
             value: (m) => m[p.key], dir: "desc"},
            {id: `${p.key}_asc`,  label: `${p.label}, low to high`,
             value: (m) => m[p.key], dir: "asc"},
        ])),
    cardLines:  () => [],
    metricLine: (m, sortId) => {
        const p = PROPS.find(q => sortId === `${q.key}_desc` || sortId === `${q.key}_asc`);
        if (!p) return null;
        const v = m[p.key];
        if (typeof v !== "number" || !Number.isFinite(v)) return `${p.label}: n/a`;
        return `${p.label}: ${v.toFixed(p.dp)}${p.unit ? " " + p.unit : ""}`;
    },
});

let rGroupSelections = {
    1: { source: "building_blocks", groups: {}, modes: {}, selectedGroups: new Set(), excludeFg: [] },
    2: { source: "building_blocks", groups: {}, modes: {}, selectedGroups: new Set(), excludeFg: [] },
    3: { source: "building_blocks", groups: {}, modes: {}, selectedGroups: new Set(), excludeFg: [] },
};

// ── Helpers ──────────────────────────────────────────────────────────
// ── Redraw scheduling ────────────────────────────────────────────────
// A native <input type="color"> fires `change` repeatedly while the user
// drags inside the picker dialog (Chrome/Edge do not wait for the dialog to
// close), and range inputs fire `input` on every pixel of travel. Binding
// either straight to a full redraw meant one Plotly rebuild of the entire
// background trace per event, which saturates the main thread and freezes
// the browser window. Coalesce each burst into a single trailing redraw.
const REDRAW_DEBOUNCE_MS = 120;

const updatePlotsDebounced = debounce(updatePlots, REDRAW_DEBOUNCE_MS);

// ── Actions ──────────────────────────────────────────────────────────
// The handlers this page's data-on-<event> markup names, bound by
// actions.js. Each adapter takes (event, el, arg): el is the element
// carrying the attribute, arg its data-arg or null.
registerActions({
    addManualSmiles:         () => addManualSmiles(),
    addManualSmilesOnEnter:  (event) => {
        if (event.key === "Enter") { event.preventDefault(); addManualSmiles(); }
    },
    cancelEnumeration:       () => cancelEnumeration(),
    clearCycle:              () => clearCycle(),
    closeEnumeration:        () => closeEnumeration(),
    closeKetcher:            () => closeKetcher(),
    closeStructureGallery:   () => closeStructureGallery(),
    confirmNo:               () => confirmNo(),
    confirmYes:              () => confirmYes(),
    deselectAllProps:        () => toggleAllProps(false),
    exportAllPDF:            () => exportAllPDF(),
    exportAllPNG:            () => exportAllPNG(),
    exportAllSVG:            () => exportAllSVG(),
    exportCombined:          (event, el, arg) => exportCombined(arg),
    extractScaffold:         () => extractScaffold(),
    handleCSVLoad:           (event) => handleCSVLoad(event),
    handleSavedCycleLoad:    (event) => handleSavedCycleLoad(event),
    loadCycleCSV:            () => loadCycleCSV(),
    loadLibrariesForRGroup:  (event, el, arg) => {
        const rNum = Number(arg);
        if (arg === null || !Number.isInteger(rNum) || rNum < 1) {
            console.error(`actions: loadLibrariesForRGroup needs a number, got "${arg}"`);
            return;
        }
        loadLibrariesForRGroup(rNum);
    },
    loadSavedCycle:          () => loadSavedCycle(),
    openEnumeration:         () => openEnumeration(),
    openKetcher:             () => openKetcher(),
    openStructureGallery:    () => openStructureGallery(),
    rangeThenUpdateGridLayout: (event, el) => { updateRangeVal(el); updateGridLayout(); },
    rangeThenUpdatePlots:    (event, el) => { updateRangeVal(el); updatePlotsDebounced(); },
    runEnumeration:          () => runEnumeration(),
    saveCycle:               () => saveCycle(),
    selectAllProps:          () => toggleAllProps(true),
    selectCycle:             (event, el, arg) => {
        const num = Number(arg);
        if (arg === null || !Number.isInteger(num) || num < 1) {
            console.error(`actions: selectCycle needs a number, got "${arg}"`);
            return;
        }
        selectCycle(num);
    },
    selectRandomSampling:    () => setEnumSampling("random"),
    selectSeededSampling:    () => setEnumSampling("seeded"),
    switchDataset:           () => switchDataset(),
    updateCycleName:         () => updateCycleName(),
    updatePlots:             () => updatePlots(),
    updatePlotsDebounced:    () => updatePlotsDebounced(),
    updateProductCount:      () => updateProductCount(),
    useKetcherStructure:     () => useKetcherStructure(),
    validateEnumSeed:        () => validateEnumSeed(),
});

function showSpinner(id) {
    document.getElementById(id).classList.add("visible");
}

function hideSpinner(id) {
    document.getElementById(id).classList.remove("visible");
}

// ── Confirmation dialog ──────────────────────────────────────────────
// ── Cycle management ─────────────────────────────────────────────────
// ── Molecule list ────────────────────────────────────────────────────
// ── Ketcher ──────────────────────────────────────────────────────────
// ketcher.js gets the structure out; this decides what to do with it.
async function getSmilesFromKetcher() {
    try {
        const smiles = await readKetcherSmiles();
        if (smiles === null) return;

        closeKetcher();
        await addSmilesToCycle([{ smiles, name: `Molecule ${cycles[selectedCycle-1].molecules.length + 1}` }]);
    } catch(e) {
        alert("Could not get SMILES from Ketcher: " + e.message);
    }
}

async function addManualSmiles() {
    const input  = document.getElementById("manual-smiles-input");
    const smiles = input.value.trim();
    if (!smiles) {
        alert("Enter a SMILES string first");
        return;
    }

    const name = `Molecule ${cycles[selectedCycle-1].molecules.length + 1}`;
    await addSmilesToCycle([{ smiles, name }]);
    input.value = "";
}

// ── Add molecules to cycle ───────────────────────────────────────────
async function addSmilesToCycle(smilesList) {
    showSpinner("calc-spinner");
    setStatus("", "");

    try {
        const res = await fetch("/calculate_bulk_props", {
            method: "POST",
            headers: { "Content-Type": "application/json" },
            body: JSON.stringify({
                smiles_list: smilesList.map(m => m.smiles),
                names_list:  smilesList.map(m => m.name)
            })
        });

        if (!res.ok) {
            const err = await res.json();
            setStatus(err.error || "The properties could not be calculated. " +
                                   "Check the structure and try again.",
                      "error");
            return;
        }

        const data = await res.json();
        let added = 0;
        const failed = [];

        for (const mol of data.results) {
            if (!mol.ok) failed.push(mol);
            if (mol.ok) {
                cycles[selectedCycle - 1].molecules.push({
                    name:           mol.name,
                    smiles:         mol.smiles,
                    date_added:     formatDate(),
                    MW:             mol.MW,
                    clogP:          mol.clogP,
                    QED:            mol.QED,
                    aromatic_rings: mol.aromatic_rings,
                    rot_bonds:      mol.rot_bonds,
                    TPSA:           mol.TPSA,
                    Fsp3:           mol.Fsp3,
                    HBD:            mol.HBD,
                    HBA:            mol.HBA,
                    bertz:          mol.bertz,
                });
                added++;
            }
        }

        const addedMsg = `✅ Added ${added} molecule${added !== 1 ? "s" : ""} to ${cycles[selectedCycle-1].name}`;
        if (added === 0 && failed.length > 0) {
            setStatus(describeSkipped(failed), "error");
        } else if (failed.length > 0) {
            // Partial success: neutral styling, so it does not read as green.
            setStatus(`${addedMsg}. ${describeSkipped(failed)}`, "partial");
        } else {
            setStatus(addedMsg, "ok");
        }
        renderMolList();
        updatePlots();

    } catch(e) {
        setStatus("Connection error. Is the server running?", "error");
    } finally {
        hideSpinner("calc-spinner");
    }
}

// ── Load CSV ─────────────────────────────────────────────────────────
// This page words its messages differently from pmi and umap, and does not
// refuse a file with no valid SMILES: an empty list goes to the server, which
// reports "Added 0 molecules".
async function handleCSVLoad(event) {
    // Already the right shape; now the shared helper so every page pairs,
    // filters and names identically.
    const upload = await readCsvUpload(event, {limit: MAX_CSV_ROWS});
    if (!upload) return;
    const smilesList = upload.molecules;

    await addSmilesToCycle(smilesList);
    event.target.value = "";
}

// ── Load saved cycle ─────────────────────────────────────────────────
async function handleSavedCycleLoad(event) {
    const upload = await readCsvUpload(event, {level: "rows", limit: MAX_CSV_ROWS});
    if (!upload) return;
    const {file, rows} = upload;

    // Case-insensitive header lookup
    const key = {};
    for (const name of ["name", "smiles", "date_added", "MW", "clogP", "QED",
                        "aromatic_rings", "rot_bonds", "TPSA", "Fsp3", "HBD",
                        "HBA", "bertz", "seed"]) {
        key[name] = findCsvColumn(rows, name.toLowerCase());
    }
    // Each row under the saved column names, whatever their case in the file.
    const canonical = raw => Object.fromEntries(
        Object.keys(key).map(name => [name, key[name] ? raw[key[name]] : undefined]));

    const hasProps = key.MW !== undefined;

    if (hasProps) {
        cycles[selectedCycle - 1].molecules = [];
        for (const row of rows.map(canonical)) {
            if (!row.smiles) continue;
            cycles[selectedCycle - 1].molecules.push({
                name:           row.name || "Unknown",
                smiles:         row.smiles,
                date_added:     row.date_added || formatDate(),
                // parseFiniteNumber, not `parseFloat(...) || null`: 0 is
                // falsy, so every zero would load as null. A molecule with
                // no rotatable bonds, no H-bond donors or no aromatic rings
                // would then vanish from those distributions, and rigid,
                // aliphatic compounds are precisely the ones that score zero,
                // so the loss would skew the plots rather than just thin them.
                MW:             parseFiniteNumber(row.MW),
                clogP:          parseFiniteNumber(row.clogP),
                QED:            parseFiniteNumber(row.QED),
                aromatic_rings: parseFiniteNumber(row.aromatic_rings),
                rot_bonds:      parseFiniteNumber(row.rot_bonds),
                TPSA:           parseFiniteNumber(row.TPSA),
                Fsp3:           parseFiniteNumber(row.Fsp3),
                HBD:            parseFiniteNumber(row.HBD),
                HBA:            parseFiniteNumber(row.HBA),
                bertz:          parseFiniteNumber(row.bertz),
                // A seeded run's seed, kept as provenance; blank otherwise.
                seed:           parseFiniteNumber(row.seed) ?? undefined,
            });
        }
        setStatus(`✅ Loaded ${cycles[selectedCycle-1].molecules.length} molecules`, "ok");
        renderMolList();
        updatePlots();
    } else {
        const smilesList = pairCsvMolecules(rows, key.smiles, key.name);
        cycles[selectedCycle - 1].molecules = [];
        await addSmilesToCycle(smilesList);
    }

    const filename = file.name.replace(/\.csv$/i, "");
    cycles[selectedCycle - 1].name = filename;
    document.getElementById("cycle-name").value = filename;
    document.getElementById(`tab-${selectedCycle}`).textContent = filename;

    event.target.value = "";
}

// ── Dataset switching ────────────────────────────────────────────────
async function loadDataset(key) {
    try {
        const res  = await fetch(`/dataset_props/${key}`);
        bgData = await res.json();
        updatePlots();
    } catch(e) {
        console.error("Error loading dataset:", e);
    }
}

// ── Property toggles ─────────────────────────────────────────────────
function getActiveProps() {
    return PROPS.filter(p => checked(`prop-${p.key}`));
}

function toggleAllProps(state) {
    PROPS.forEach(p => {
        document.getElementById(`prop-${p.key}`).checked = state;
    });
    updatePlots();
}

// ── Grid layout ──────────────────────────────────────────────────────
function updateGridLayout() {
    const numCols   = parseInt(val("num-cols"));
    const plotWidth = parseInt(val("plot-width"));
    const grid = document.getElementById("plots-grid");
    grid.style.gridTemplateColumns = `repeat(${numCols}, ${plotWidth}px)`;

    // Tell Plotly to reflow to the new container size
    getActiveProps().forEach(p => {
        const el = document.getElementById(`plot-${p.key}`);
        if (el) Plotly.Plots.resize(el);
    });
}

// ── Plot rendering ───────────────────────────────────────────────────
function updatePlots() {
    saveCycleUIToState();

    const activeProps   = getActiveProps();
    const mode          = val("display-mode");
    const plotType      = val("plot-type");
    const numCols       = parseInt(val("num-cols"));
    const plotHeight    = parseInt(val("plot-height"));
    const plotWidth     = parseInt(val("plot-width"));
    const font          = val("font-family");
    const titleSize     = parseInt(val("title-size"));
    const axisSize      = parseInt(val("axis-size"));
    const tickSize      = parseInt(val("tick-size"));
    const showLegend    = checked("show-legend");
    const showCycleN    = checked("show-cycle-n");
    const showGridlines = checked("show-gridlines");
    const axisLineOpts  = readAxisLineControls();
    const plotBg        = val("plot-bg");
    const paperBg       = val("paper-bg");
    const bgColour      = val("bg-colour");
    const bgOpacity     = parseFloat(val("bg-opacity"));

    const grid = document.getElementById("plots-grid");
    grid.style.gridTemplateColumns = `repeat(${numCols}, ${plotWidth}px)`;

    // Build list of cycle traces to show
    const activeCycles = cycles.filter(c => c.show && c.molecules.length > 0);

    // The selected cycle's range filter, for the limits drawn on each plot.
    const filterCycle = currentCycle();
    const filterState = propFilterState(filterCycle);

    // Determine which divs we need
    const neededIds = activeProps.map(p => `plot-cell-${p.key}`);

    // Remove any cells for deselected props
    Array.from(grid.children).forEach(child => {
        if (!neededIds.includes(child.id)) grid.removeChild(child);
    });

    // Add missing cells
    activeProps.forEach(p => {
        if (!document.getElementById(`plot-cell-${p.key}`)) {
            const cell = document.createElement("div");
            cell.className = "plot-cell";
            cell.id = `plot-cell-${p.key}`;

            const binRow = document.createElement("div");
            binRow.id = `bin-row-${p.key}`;
            binRow.style.cssText = "display:flex;align-items:center;gap:6px;margin-bottom:4px;font-size:11px;color:#555;";

            // The bin input's handler was generated as an onchange="..."
            // attribute with the property key spliced into a JS string
            // literal. It is now a listener that closes over the key.
            const binInput = elem("input", {
                id: `bin-${p.key}`,
                attrs: {
                    type: "number", value: binSizes[p.key],
                    min: "0.1", max: "1000", step: "0.1",
                },
                style: {
                    width: "70px", padding: "2px 4px", border: "1px solid #ddd",
                    borderRadius: "4px", fontSize: "11px",
                },
                on: {change: (event) => {
                    binSizes[p.key] = parseFloat(event.target.value);
                    updatePlots();
                }},
            });
            replaceChildren(binRow, [
                elem("label", {text: "Bin size", style: {minWidth: "50px"}}),
                binInput,
            ]);
            cell.appendChild(binRow);

            const inner = document.createElement("div");
            inner.id = `plot-${p.key}`;
            inner.style.height = plotHeight + "px";
            cell.appendChild(inner);
            grid.appendChild(cell);
        } else {
            document.getElementById(`plot-${p.key}`).style.height = plotHeight + "px";
        }

        const binControlRow = document.getElementById(`bin-row-${p.key}`);
        if (binControlRow) binControlRow.style.display = plotType === "histogram" ? "flex" : "none";
    });

    // Render each property
    activeProps.forEach(p => {
        const divId = `plot-${p.key}`;
        const traces = [];

        const bgValues = bgCleanValues(p.key);
        const showBg   = checked("show-bg") &&
                         (mode === "bg_only" || mode === "side_by_side" || mode === "overlaid");
        const showCyc  = mode === "cycle_only" || mode === "side_by_side" || mode === "overlaid";

        if (plotType === "histogram") {
            if (showBg && bgValues.length > 0) {
                traces.push({
                    x:    bgValues,
                    type: "histogram",
                    name: val("dataset-name"),
                    xbins: { size: binSizes[p.key] },
                    marker: { color: hexToRgba(bgColour, bgOpacity) },
                    ...(mode === "overlaid" ? { opacity: bgOpacity } : {})
                });
            }

            if (showCyc) {
                activeCycles.forEach(c => {
                    const vals = c.molecules.map(m => m[p.key]).filter(v => v !== null && v !== undefined);
                    if (vals.length === 0) return;
                    traces.push({
                        x:    vals,
                        type: "histogram",
                        name: cyclePlotLabel(plotlyPlainText(c.name),
                                             `n=${c.molecules.length}`, showCycleN),
                        xbins: { size: binSizes[p.key] },
                        marker: { color: hexToRgba(c.colour, c.opacity) },
                        ...(mode === "overlaid" ? { opacity: c.opacity } : {})
                    });
                });
            }

        } else if (plotType === "box") {
            if (showBg && bgValues.length > 0) {
                traces.push({
                    y:    bgValues,
                    type: "box",
                    name: val("dataset-name"),
                    marker: { color: hexToRgba(bgColour, bgOpacity) },
                    boxmean: true
                });
            }

            if (showCyc) {
                activeCycles.forEach(c => {
                    const vals = c.molecules.map(m => m[p.key]).filter(v => v !== null && v !== undefined);
                    if (vals.length === 0) return;
                    traces.push({
                        y:    vals,
                        type: "box",
                        name: cyclePlotLabel(plotlyPlainText(c.name),
                                             `n=${c.molecules.length}`, showCycleN),
                        marker: { color: hexToRgba(c.colour, c.opacity) },
                        boxmean: true
                    });
                });
            }

        } else if (plotType === "violin") {
            if (showBg && bgValues.length > 0) {
                traces.push({
                    y:    bgValues,
                    type: "violin",
                    name: val("dataset-name"),
                    fillcolor: hexToRgba(bgColour, bgOpacity),
                    line: { color: bgColour },
                    box: { visible: true },
                    meanline: { visible: true }
                });
            }

            if (showCyc) {
                activeCycles.forEach(c => {
                    const vals = c.molecules.map(m => m[p.key]).filter(v => v !== null && v !== undefined);
                    if (vals.length === 0) return;
                    traces.push({
                        y:    vals,
                        type: "violin",
                        name: cyclePlotLabel(plotlyPlainText(c.name),
                                             `n=${c.molecules.length}`, showCycleN),
                        fillcolor: hexToRgba(c.colour, c.opacity),
                        line: { color: c.colour },
                        box: { visible: true },
                        meanline: { visible: true }
                    });
                });
            }
        }

        const barMode = mode === "overlaid" ? "overlay" :
                        mode === "side_by_side" ? "group" : "";

        const titleLabel = p.unit ? `${p.label} (${p.unit})` : p.label;

        // Axis lines. The axes autorange, so the "zero" lines are added once
        // Plotly has chosen the range; on a box or violin plot the category
        // x axis puts the Y line on the left edge.
        const margin      = { l: 50, r: 20, t: 40, b: 50 };
        const plotPxW     = document.getElementById(divId).clientWidth || plotWidth;
        const filterLines = propFilterShapes(p.key, plotType, filterState, filterCycle.colour);
        const axisLines   = axisLineLayout({
            ...axisLineOpts,
            plotWidth:  plotPxW - margin.l - margin.r,
            plotHeight: plotHeight - margin.t - margin.b,
        });

        Plotly.react(divId, traces, {
            paper_bgcolor: paperBg,
            plot_bgcolor:  plotBg,
            barmode:       barMode,
            title: {
                text: `<b>${titleLabel}</b>`,
                font: { size: titleSize, family: font }
            },
            xaxis: {
                tickfont: { size: tickSize, family: font },
                title: { text: plotType === "histogram" ? titleLabel : "", font: { size: axisSize, family: font } },
                automargin: true,
                showgrid: showGridlines,
                gridcolor: "#e0e0e0",
                zeroline: false,
                ...axisLines.xaxis
            },
            yaxis: {
                tickfont: { size: tickSize, family: font },
                title: { text: plotType === "histogram" ? "Count" : titleLabel, font: { size: axisSize, family: font } },
                automargin: true,
                showgrid: showGridlines,
                gridcolor: "#e0e0e0",
                zeroline: false,
                ...axisLines.yaxis
            },
            legend: {
                font: { size: tickSize, family: font },
                bgcolor: "white",
                bordercolor: "#ccc",
                borderwidth: 1
            },
            showlegend: showLegend,
            margin,
            height: plotHeight,
            shapes: filterLines,
        }, { responsive: true }).then(gd => addAutorangedZeroLines(gd, axisLineOpts, filterLines));
    });

    renderPropFilterCard();
}

// ── Property range filter ────────────────────────────────────────────
// prop-filters.js decides what a set of ranges keeps; this builds the card,
// draws the limits on the plots and removes what fails.

// Each cycle's ranges, keyed by the cycle object as the gallery sort is, for
// the session. Per property {min, max}, where null is an end the user has
// left at the extreme: it follows the cycle's extent as molecules are added,
// while a narrowed end keeps the user's value.
const propFilterByCycle = new Map();

// What the card is currently built for, so a redraw while a handle is being
// dragged updates the inputs in place instead of rebuilding them under it.
let propFilterView = {cycle: null, sig: null, rows: {}, summary: null, apply: null};

function propFilterStored(c) {
    if (!propFilterByCycle.has(c)) propFilterByCycle.set(c, {});
    return propFilterByCycle.get(c);
}

// Per property {extent, bounds, range}: the cycle's extent, the sliders'
// bounds, and the range in force (null where no molecule has a value).
function propFilterState(c) {
    const stored = propFilterStored(c);
    const state = {};
    for (const p of PROPS) {
        const extent = propExtent(c.molecules, p.key);
        const bounds = sliderBounds(extent, FILTER_STEPS[p.key]);
        state[p.key] = {extent, bounds, range: effectiveRange(stored[p.key], bounds)};
    }
    return state;
}

function propFilterSummary(c) {
    const state = propFilterState(c);
    const ranges = {}, extents = {};
    for (const p of PROPS) {
        if (!state[p.key].range) continue;
        ranges[p.key]  = state[p.key].range;
        extents[p.key] = state[p.key].extent;
    }
    return {state, ...rangeSummary(c.molecules, ranges, extents)};
}

function setPropFilterBound(key, end, value) {
    const c  = currentCycle();
    const st = propFilterState(c)[key];
    if (st.bounds && Number.isFinite(value)) {
        const v = Math.min(st.bounds.max, Math.max(st.bounds.min, value));
        let {min, max} = st.range;
        // Moving one handle past the other carries the other with it.
        if (end === "min") { min = v; if (max < min) max = min; }
        else               { max = v; if (min > max) min = max; }
        // An end that no longer narrows goes back to following the extent.
        propFilterStored(c)[key] = {
            min: min <= st.extent.min ? null : min,
            max: max >= st.extent.max ? null : max,
        };
    }
    syncPropFilterCard(propFilterSummary(c), false);
    updatePlotsDebounced();
}

function resetPropFilter(key) {
    delete propFilterStored(currentCycle())[key];
    updatePlots();
}

function resetAllPropFilters() {
    propFilterByCycle.delete(currentCycle());
    updatePlots();
}

function applyPropFilter() {
    const c = currentCycle();
    const n = propFilterSummary(c).remove.length;
    if (n === 0) return;
    showConfirm(
        "Apply Filter",
        `Remove ${n} compound${n === 1 ? "" : "s"} from ${c.name}? This cannot be undone.`,
        () => {
            // The same path a delete takes: the cycle's molecules, then the
            // list and the page's redraw. Recomputed here so what is removed
            // is what the ranges exclude now.
            const {keep, remove} = propFilterSummary(c);
            c.molecules = keep.map(i => c.molecules[i]);
            propFilterByCycle.delete(c);
            renderMolList();
            afterCycleMutation();
            setStatus(`Removed ${remove.length} compound${remove.length === 1 ? "" : "s"} ` +
                      `outside the property ranges from ${c.name}`, "ok");
        }
    );
}

function propFilterBound(p, st, end) {
    const attrs = {
        min: st.bounds.min, max: st.bounds.max, step: FILTER_STEPS[p.key],
        "aria-label": `${p.label} ${end}`,
    };
    const set = (event) => setPropFilterBound(p.key, end, parseFloat(event.target.value));
    const slider = elem("input", {
        className: "prop-filter-slider",
        attrs: {type: "range", ...attrs},
        on: {input: set},
    });
    const number = elem("input", {
        className: "prop-filter-num",
        attrs: {type: "number", ...attrs},
        on: {change: set},
    });
    return {slider, number, node: elem("div", {className: "prop-filter-bound"}, [
        elem("span", {className: "prop-filter-end", text: end}), slider, number,
    ])};
}

function buildPropFilterCard(body, c, state, sig) {
    propFilterView = {cycle: c, sig, rows: {}, summary: null, apply: null};
    if (c.molecules.length === 0) {
        replaceChildren(body, elem("p", {className: "prop-filter-empty",
                                         text: "No compounds in this cycle"}));
        return;
    }
    const rows = PROPS.map(p => {
        const st    = state[p.key];
        const label = elem("span", {className: "prop-filter-label",
                                    text: p.unit ? `${p.label} (${p.unit})` : p.label});
        if (!st.bounds) {
            return elem("div", {className: "prop-filter-row", dataset: {key: p.key}}, [
                elem("div", {className: "prop-filter-head"}, [label]),
                elem("p", {className: "prop-filter-none", text: "No values in this cycle"}),
            ]);
        }
        const min = propFilterBound(p, st, "min");
        const max = propFilterBound(p, st, "max");
        const row = elem("div", {className: "prop-filter-row", dataset: {key: p.key}}, [
            elem("div", {className: "prop-filter-head"}, [
                label,
                elem("button", {className: "prop-filter-reset", text: "Reset",
                                on: {click: () => resetPropFilter(p.key)}}),
            ]),
            min.node, max.node,
        ]);
        propFilterView.rows[p.key] = {row, min, max};
        return row;
    });
    propFilterView.summary = elem("p", {className: "prop-filter-summary",
                                        id: "prop-filter-summary"});
    propFilterView.apply = elem("button", {
        className: "btn btn-danger", id: "prop-filter-apply",
        on: {click: () => applyPropFilter()},
    });
    replaceChildren(body, [
        ...rows,
        propFilterView.summary,
        elem("button", {className: "btn btn-info", id: "prop-filter-reset-all",
                        text: "Reset all", on: {click: () => resetAllPropFilters()}}),
        propFilterView.apply,
    ]);
}

// Put the inputs at the ranges in force, and with withSummary the summary
// line and the Apply button, which follow the plots' debounce.
function syncPropFilterCard(s, withSummary) {
    for (const key in propFilterView.rows) {
        const {row, min, max} = propFilterView.rows[key];
        const st = s.state[key];
        if (!st.range) continue;
        for (const [bound, v] of [[min, st.range.min], [max, st.range.max]]) {
            bound.slider.value = v;
            bound.number.value = v;
        }
        row.classList.toggle("narrowed", isNarrowed(st.range, st.extent));
    }
    if (!withSummary || !propFilterView.summary) return;
    const total = s.keep.length + s.remove.length;
    const n     = s.remove.length;
    propFilterView.summary.textContent =
        `${s.keep.length} of ${total} within ranges; ${n} would be removed` +
        (s.missing > 0 ? ` (${s.missing} ${s.missing === 1 ? "has" : "have"} ` +
                         "no value for a narrowed property)" : "");
    propFilterView.apply.textContent = `Apply filter (remove ${n})`;
    propFilterView.apply.disabled = n === 0;
}

function renderPropFilterCard() {
    const body = document.getElementById("prop-filter-body");
    if (!body) return;
    const c   = currentCycle();
    const s   = propFilterSummary(c);
    // Rebuilt only when the cycle or a slider's bounds change.
    const sig = c.molecules.length + "|" +
                PROPS.map(p => JSON.stringify(s.state[p.key].bounds)).join("|");
    if (propFilterView.cycle !== c || propFilterView.sig !== sig) {
        buildPropFilterCard(body, c, s.state, sig);
    }
    syncPropFilterCard(s, true);
}

// The selected cycle's limits on a property's plot, as dashed lines in the
// cycle's colour along the property's axis: vertical on a histogram, where
// the property is x, horizontal on a box or violin plot, where it is y.
function propFilterShapes(key, plotType, state, colour) {
    const st = state[key];
    if (!st.range || !isNarrowed(st.range, st.extent)) return [];
    const line = {color: colour, width: 1, dash: "dash"};
    return [st.range.min, st.range.max].map(v => plotType === "histogram"
        ? {type: "line", xref: "x", yref: "paper", x0: v, x1: v, y0: 0, y1: 1, line}
        : {type: "line", xref: "paper", yref: "y", x0: 0, x1: 1, y0: v, y1: v, line});
}

// ── Export ───────────────────────────────────────────────────────────
// Per-plot exports. The element id and filename are arguments to the
// shared helpers in plot-export.js, so this page cannot drift away from
// the other two the way the UMAP page's PDF export once did.
function propsPlotId(p)   { return `plot-${p.key}`; }
function propsFilename(p) { return safeFilename("props_" + p.key, "", "properties"); }

function exportAllPNG() {
    getActiveProps().forEach((p, i) => setTimeout(
        () => runExport(() => exportPlotPNG(propsPlotId(p), propsFilename(p)), "PNG"),
        i * 300,
    ));
}

function exportAllSVG() {
    getActiveProps().forEach((p, i) => setTimeout(
        () => runExport(() => exportPlotSVG(propsPlotId(p), propsFilename(p)), "SVG"),
        i * 300,
    ));
}

async function exportAllPDF() {
    for (const p of getActiveProps()) {
        await runExport(() => exportPlotPDF(propsPlotId(p), propsFilename(p)), "PDF");
        await new Promise(resolve => setTimeout(resolve, 300));
    }
}
async function exportCombined(fmt) {
    const activeProps = getActiveProps();
    const svgs = [];
    for (const p of activeProps) {
        svgs.push(await plotToSvgText(propsPlotId(p)));
    }
    const cols = parseInt(val("num-cols"));
    const res = await fetch("/combine_svgs", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ svgs, format: fmt, filename: "properties_combined", cols })
    });
    if (!res.ok) {
        let detail = "";
        try { detail = (await res.json()).error || ""; } catch (e) {}
        alert("Combined export failed: " + (detail || `server returned ${res.status}`));
        return;
    }
    const blob = await res.blob();
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    // Built from literals: the ternary already narrows fmt to two known
    // extensions, so no value reaches the filename by interpolation.
    a.download = "properties_combined." + (fmt === "pdf" ? "pdf" : "png");
    a.click();
}

// ── Init ─────────────────────────────────────────────────────────────
async function init() {
    // Only the info text varies by deployment profile on this page; reading
    // /app_config here also keeps every tool page on the same startup.
    loadAppConfig().then((config) => configureActionInfo({profile: config.profile}));
    updateGridLayout();
    await populateDatasetOptions();
    await loadDataset(currentDataset);
    selectCycle(1);
}

document.addEventListener("DOMContentLoaded", init);
