// ── State ────────────────────────────────────────────────────────────
let bgData            = { npr1: [], npr2: [], smiles: [] };
let top5Verts        = null;
let top10Verts        = null;
let pendingSmiles     = null;
let pointSelected     = false;

// datasets.js owns the picker; this page owns loading a dataset's contents.
// autoLoad preserves this page's startup order: populating the dropdown is
// what triggers the first load, where the other two load explicitly.
configureDatasets({
    load: (key) => loadDataset(key),
    autoLoad: true,
});

// Cycle data structure
// cycles.js owns the cycle model; this declares what this page's UI offers.
configureCycles({
    appearance: [
        {key: "size",  input: "cycle-size",  label: "cycle-size-val"},
        {key: "alpha", input: "cycle-alpha", label: "cycle-alpha-val"},
    ],
    defaults:   {size: 10, alpha: 0.8},
    redraw:     () => updatePlot(),
    csvHeaders: ["name", "smiles", "npr1", "npr2", "npr_sd", "dist_rod",
                 "dist_disc", "dist_sphere", "conformers", "pmi_method",
                 "seed", "date_added"],
    // The record calls it `confs`; the saved file calls it `conformers`,
    // which is what someone reading the CSV in Excel needs to see.
    // pmi_method and seed are saved under their own names; seed is blank
    // for anything but a seeded enumeration.
    // npr_sd is blank for a molecule with no SD. The dist_* columns are
    // derived from the plotted coordinates at export time, so they follow
    // the record's own pmi_method, and are never stored on the record.
    csvValue:   (m, header) => {
        if (header === "conformers") return m.confs;
        if (header === "npr_sd") return roundMetric(m.npr_sd, 4);
        if (header.startsWith("dist_")) {
            const corner = header.slice("dist_".length);
            return roundMetric(nprCornerDistances(m.npr1, m.npr2)?.[corner], 4);
        }
        return m[header];
    },
    fileSuffix: "_pmi.csv",
});

// ── Functional group exclusions ──────────────────────────────────────
// fg-filters.js owns the exclusion catalogue and panel; this page owns the
// R-group state the ticks are stored in.
configureFgFilters({})
    .then(catalogue => {
        for (const rNum of [1, 2, 3]) mountFgExclusionPanel(rNum, catalogue);
    })
    .catch(err => console.error("Functional group filters unavailable:", err));

// enumeration.js owns the modal and the run; this page's cap is the server's
// MAX_PMI_PRODUCTS, since every product is conformer-scored. It is set per
// profile, so these are the web values, which every server accepts, until
// applyAppConfig() has read the real cap (applyPmiProductCap). It
// posts to /enumerate with the chosen calculation method (runEnumeration
// adds the sampling seed), keeps each product's NPR values and redraws the
// triangle.
configureEnumeration({
    maxProducts:     200,
    defaultProducts: 200,
    endpoint:        "/enumerate",
    buildPayload: (rGroups, numProducts) => ({
        scaffold_smiles: scaffoldSmiles,
        r_groups:        rGroups,
        max_products:    numProducts,
        ...currentPmiRequest()
    }),
    onResults: (data, run) => {
        // Add results to current cycle, as many as it has room for
        const c = cycles[selectedCycle - 1];
        const {records, warning} = fitToPmiCycle(c, data.results);
        for (const mol of records) {
            c.molecules.push({
                name:       mol.name,
                smiles:     mol.smiles,
                npr1:       mol.npr1,
                npr2:       mol.npr2,
                npr_sd:     mol.npr_sd ?? null,
                confs:      mol.num_confs,
                pmi_method: mol.pmi_method,
                // The seed of a seeded run; Random leaves it unrecorded.
                seed:       run.seed ?? undefined,
                date_added: formatDate()
            });
        }

        // Surface exactly what was returned vs requested.
        const requested = data.requested ?? data.successful;
        let statusMsg =
            `✅ Added ${records.length} of ${requested} requested products to ${c.name}`;
        const extras = [];
        if (data.failed)     extras.push(`${data.failed} failed`);
        if (data.duplicates) extras.push(`${data.duplicates} duplicates skipped`);
        if (extras.length)   statusMsg += ` (${extras.join(", ")})`;
        if (data.hit_target === false) {
            statusMsg +=
                `. Could not reach ${requested}; the chosen fragments and ` +
                `scaffold may have limited valid, unique combinations.`;
        }
        if (warning) statusMsg += `. ⚠️ ${warning}.`;
        return statusMsg;
    },
    afterRun: () => updatePlot(),
});

// Confirmation callback

// Enumeration state
let scaffoldSmiles = null;
let rGroupSelections = {
    1: { source: "building_blocks", groups: {}, modes: {}, excludeFg: [] },
    2: { source: "building_blocks", groups: {}, modes: {}, excludeFg: [] },
    3: { source: "building_blocks", groups: {}, modes: {}, excludeFg: [] }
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

const updatePlotDebounced = debounce(updatePlot, REDRAW_DEBOUNCE_MS);

// ── Actions ──────────────────────────────────────────────────────────
// The handlers this page's data-on-<event> markup names, bound by
// actions.js. Each adapter takes (event, el, arg): el is the element
// carrying the attribute, arg its data-arg or null.
registerActions({
    addManualSmiles:         () => addManualSmiles(),
    addManualSmilesOnEnter:  (event) => {
        if (event.key === "Enter") { event.preventDefault(); addManualSmiles(); }
    },
    addShapeToCycle:         () => addShapeToCycle(),
    cancelEnumeration:       () => cancelEnumeration(),
    cancelPmiCalc:           () => cancelPmiCalc(),
    cancelShapeEnum:         () => cancelShapeEnum(),
    clearClickAnnotation:    () => clearClickAnnotation(),
    clearCycle:              () => clearCycle(),
    closeEnumeration:        () => closeEnumeration(),
    closeKetcher:            () => closeKetcher(),
    closeShapeEnum:          () => closeShapeEnum(),
    closeStructureGallery:   () => closeStructureGallery(),
    confirmNo:               () => confirmNo(),
    confirmYes:              () => confirmYes(),
    extractScaffold:         () => extractScaffold(),
    extractScaffoldForShape: () => extractScaffoldForShape(),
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
    onShapePlotNChange:      () => onShapePlotNChange(),
    openEnumeration:         () => openEnumeration(),
    openKetcher:             () => openKetcher(),
    openShapeEnum:           () => { if (most3dEnabled()) openShapeEnum(); },
    openStructureGallery:    () => openStructureGallery(),
    rangeThenUpdatePlot:     (event, el) => { updateRangeVal(el); updatePlotDebounced(); },
    resetAxes:               () => resetAxes(),
    runEnumeration:          () => runEnumeration(),
    runShapeEnum:            () => runShapeEnum(),
    saveCycle:               () => saveCycle(),
    savePDF:                 () => savePDF(),
    savePNG:                 () => savePNG(),
    saveSVG:                 () => saveSVG(),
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
    updatePlot:              () => updatePlot(),
    updatePlotDebounced:     () => updatePlotDebounced(),
    updateProductCount:      () => updateProductCount(),
    useKetcherStructure:     () => useKetcherStructure(),
    validateEnumSeed:        () => validateEnumSeed(),
});

// ── Confirmation dialog ──────────────────────────────────────────────
// ── Cycle management ─────────────────────────────────────────────────
// ── Molecule list ────────────────────────────────────────────────────
// ── Ketcher integration ──────────────────────────────────────────────
// ketcher.js gets the structure out; this decides what to do with it.
async function getSmilesFromKetcher() {
    try {
        const smiles = await readKetcherSmiles();
        if (smiles === null) return;

        closeKetcher();
        await addSmilesToCycle(smiles, `Molecule ${cycles[selectedCycle-1].molecules.length + 1}`);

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
    await addSmilesToCycle(smiles, name);
    input.value = "";
}

// ── Add molecule to cycle ────────────────────────────────────────────
async function addSmilesToCycle(smiles, name) {
    // A full cycle is refused before the server scores anything.
    const full = fitToPmiCycle(cycles[selectedCycle - 1], [smiles]).warning;
    if (full) {
        alert(full + ".");
        return;
    }
    try {
        const res = await fetch("/calculate_pmi", {
            method: "POST",
            headers: { "Content-Type": "application/json" },
            body: JSON.stringify({ smiles, name, ...currentPmiRequest() })
        });

        if (!res.ok) {
            const err = await res.json();
            alert(err.error || "The shape coordinates could not be " +
                               "calculated. Check the structure and try again.");
            return;
        }

        const data = await res.json();

        // Checked again: another add may have filled the cycle meanwhile.
        const {warning} = fitToPmiCycle(cycles[selectedCycle - 1], [smiles]);
        if (warning) {
            alert(warning + ".");
            return;
        }
        cycles[selectedCycle - 1].molecules.push({
            name,
            smiles,
            npr1:       data.npr1,
            npr2:       data.npr2,
            npr_sd:     data.npr_sd ?? null,
            // The method the server scored with, not the toggle's current
            // value: the two differ the moment the user switches mid-run.
            confs:      data.num_confs,
            pmi_method: data.pmi_method,
            date_added: formatDate()
        });

        renderMolList();
        updatePlot();

    } catch(e) {
        alert("Connection error. Is the server running?");
    }
}

// ── Load previously saved cycle ──────────────────────────────────────
// ── Load saved PMI cycle (reads pre-calculated NPR1/NPR2, plots instantly) ──
async function handleSavedCycleLoad(event) {
    const upload = await readCsvUpload(event, {level: "rows", limit: pmiCap()});
    if (!upload) return;
    const {file, rows} = upload;

    // Case-insensitive header lookup
    const npr1Key = findCsvColumn(rows, "npr1");
    const npr2Key = findCsvColumn(rows, "npr2");
    const smiKey  = findCsvColumn(rows, "smiles");
    const nameKey = findCsvColumn(rows, "name");
    const dateKey = findCsvColumn(rows, "date_added");
    const confKey = findCsvColumn(rows, "conformers")
                 || findCsvColumn(rows, "num_confs");
    const methodKey = findCsvColumn(rows, "pmi_method");
    const seedKey   = findCsvColumn(rows, "seed");
    const sdKey     = findCsvColumn(rows, "npr_sd");

    // No pre-calculated coords: fall back to recalculating from SMILES
    if (!(npr1Key && npr2Key)) {
        if (!smiKey) {
            alert("CSV has neither NPR1/NPR2 nor a 'smiles' column");
            event.target.value = "";
            return;
        }
        return handleCSVLoad(event);   // recalculate from SMILES
    }

    // Pre-calculated coords: load and plot instantly, no recalculation
    cycles[selectedCycle - 1].molecules = [];
    const loadedRecords = [];
    rows.forEach((r, i) => {
        const npr1 = parseFloat(r[npr1Key]);
        const npr2 = parseFloat(r[npr2Key]);
        if (isNaN(npr1) || isNaN(npr2)) return;
        // A file saved before the column existed, or a blank cell, leaves the
        // SD missing; it is shown as missing, never recalculated.
        const npr_sd = sdKey ? parseFloat(r[sdKey]) : NaN;
        loadedRecords.push({
            name:       (nameKey ? r[nameKey] : "") || `Molecule ${i + 1}`,
            smiles:     smiKey ? r[smiKey] : "",
            npr1,
            npr2,
            npr_sd:     Number.isFinite(npr_sd) ? npr_sd : null,
            // Kept when the file records it. A file written before the column
            // existed leaves confs undefined, which the hover reports as
            // "not recorded" rather than assuming the default.
            confs:      confKey ? parseFiniteNumber(r[confKey]) ?? undefined
                                : undefined,
            // A file saved before the pmi_method column existed was all
            // lowest-energy, so its conformer count says which method it was
            // (savedPmiMethod). A file with the column is taken at its word.
            pmi_method: savedPmiMethod(methodKey ? r[methodKey] : undefined,
                                       confKey ? r[confKey] : undefined),
            seed:       seedKey ? parseFiniteNumber(r[seedKey]) ?? undefined
                                : undefined,
            date_added: (dateKey ? r[dateKey] : "") || formatDate(),
        });
    });
    // The file replaces the cycle, and the upload was already cut to the
    // cap, so this only bites if the two ever disagree.
    const {records: kept, warning: capWarning} =
        fitToPmiCycle(cycles[selectedCycle - 1], loadedRecords);
    cycles[selectedCycle - 1].molecules.push(...kept);
    const loaded = kept.length;

    if (loaded === 0) {
        alert("No valid NPR1/NPR2 values found in CSV file");
        event.target.value = "";
        return;
    }

    // Rename cycle to the loaded file
    const filename = file.name.replace(/\.csv$/i, "");
    cycles[selectedCycle - 1].name = filename;
    document.getElementById("cycle-name").value = filename;
    document.getElementById(`tab-${selectedCycle}`).textContent = filename;

    renderMolList();
    updatePlot();

    event.target.value = "";
    if (capWarning) alert(capWarning + ".");
}

let bulkPmiAbort = null;

function showPmiSpinner(total) {
    document.getElementById("pmi-spinner-text").textContent =
        `Calculating PMI… 0 / ${total}`;
    document.getElementById("pmi-spinner-overlay").style.display = "flex";
}
function updatePmiSpinner(done, total) {
    document.getElementById("pmi-spinner-text").textContent =
        `Calculating PMI… ${done} / ${total}`;
}
function hidePmiSpinner() {
    document.getElementById("pmi-spinner-overlay").style.display = "none";
    bulkPmiAbort = null;
}
function cancelPmiCalc() {
    if (bulkPmiAbort) bulkPmiAbort.abort();
}

async function handleCSVLoad(event) {
    // Pair each SMILES with its name, filter the pairs once, and only then
    // derive the two arrays. Filtering the SMILES alone left the names
    // unfiltered, so a single blank row shifted every later name onto the
    // wrong molecule.
    const upload = await readCsvUpload(event, {limit: pmiCap()});
    if (!upload) return;
    const molecules = upload.molecules;

    // A full cycle is refused before the server scores anything. One with
    // some room still scores the whole upload, so a failure does not cost a
    // place; the excess is dropped when the results are committed.
    if (cycles[selectedCycle - 1].molecules.length >= pmiCap()) {
        event.target.value = "";
        alert(fitToPmiCycle(cycles[selectedCycle - 1], molecules).warning + ".");
        return;
    }

    bulkPmiAbort = new AbortController();
    showPmiSpinner(molecules.length);

    const collected = [];   // accumulated batch results (kept even if cancelled)
    let cancelled = false;
    let streamError = null; // a type:"error" frame's message, if one arrived

    try {
        const res = await fetch("/calculate_bulk_pmi_stream", {
            method: "POST",
            headers: { "Content-Type": "application/json" },
            body: JSON.stringify({
                smiles_list: smilesOf(molecules),
                names_list:  namesOf(molecules),
                ...currentPmiRequest(),
            }),
            signal: bulkPmiAbort.signal,
        });

        // readNdjson checks the status first. An error response is a single
        // JSON object, not a stream of JSON lines, so reading it as NDJSON
        // used to surface a parse error instead of the server's message.
        await readNdjson(res, (msg) => {
            if (msg.type === "progress") {
                collected.push(...msg.batch);
                updatePmiSpinner(msg.processed, msg.total);
            } else if (msg.type === "complete") {
                cancelled = msg.cancelled;
            } else if (msg.type === "error") {
                // Terminal heavy-pool frame (busy or timed out). The batches
                // already collected are still committed below.
                streamError = msg.error || "the server stopped the run";
            }
        }, "Bulk PMI calculation failed");
    } catch (e) {
        if (e.name === "AbortError") {
            cancelled = true;   // fall through and keep what was already scored
        } else {
            hidePmiSpinner();
            event.target.value = "";
            alert("Error processing CSV: " + e.message);
            return;
        }
    }

    // Commit whatever was scored (full run or up to the cancel point), as
    // many as the cycle has room for.
    let added = 0;
    const failed = [];
    const {records: fitting, warning: capWarning} = fitToPmiCycle(
        cycles[selectedCycle - 1], collected.filter(mol => mol.ok));
    const admitted = new Set(fitting);
    for (const mol of collected) {
        if (mol.ok && !admitted.has(mol)) continue;
        if (mol.ok) {
            cycles[selectedCycle - 1].molecules.push({
                name:       mol.name,
                smiles:     mol.smiles,
                npr1:       mol.npr1,
                npr2:       mol.npr2,
                npr_sd:     mol.npr_sd ?? null,
                confs:      mol.num_confs,
                pmi_method: mol.pmi_method,
                date_added: formatDate()
            });
            added++;
        } else {
            failed.push(mol);
        }
    }
    renderMolList();
    updatePlot();

    hidePmiSpinner();
    event.target.value = "";
    alert(bulkLoadSummary({
        added, total: molecules.length, target: cycles[selectedCycle - 1].name,
        cancelled, error: streamError, failed,
    }) + (capWarning ? `\n${capWarning}.` : ""));
}

// ── Dataset switching ────────────────────────────────────────────────
// The background points and both spherical triangles come from the same
// background set, the one selected in the conformer settings card.
async function loadDataset(key) {
    const myReq = ++backgroundReqSeq;   // a newer load supersedes this one

    // A set this dataset does not have is never asked for: fall back first,
    // and say so, rather than draw nothing.
    const wanted = selectedBackgroundMethod;
    if (!availableBackgroundMethods().includes(wanted)) {
        const fallback = fallbackBackgroundMethod(availableBackgroundMethods(),
                                                  appConfig.default_background_method);
        if (fallback && fallback !== wanted) {
            selectedBackgroundMethod = fallback;
            showBackgroundNote(
                `${pmiMethodLabel(wanted)} is not precomputed for this ` +
                `dataset; showing ${pmiMethodLabel(fallback)}.`);
        }
    }
    renderBackgroundModes();

    const method = selectedBackgroundMethod;
    const query  = `?pmi_method=${encodeURIComponent(method)}`;
    try {
        const res = await fetch(`/dataset/${key}${query}`);
        if (myReq !== backgroundReqSeq) return;
        if (!res.ok) {
            let err = {};
            try { err = await res.json(); } catch (e) {}
            if (myReq !== backgroundReqSeq) return;
            // The catalogue said the file was there but the server has no
            // such set: fall back once to one it does have.
            const fallback = err.missing_variant
                ? fallbackBackgroundMethod(offeredBackgroundMethods(err.available_pmi_methods),
                                           appConfig.default_background_method)
                : null;
            if (fallback && fallback !== method) {
                selectedBackgroundMethod = fallback;
                showBackgroundNote(
                    `${pmiMethodLabel(method)} is not precomputed for this ` +
                    `dataset; showing ${pmiMethodLabel(fallback)}.`);
                return loadDataset(key);
            }
            alert(err.error || "The background dataset could not be loaded. " +
                               "Choose another from the dataset menu.");
            return;
        }
        const data = await res.json();

        const triRes5  = await fetch(`/top5_triangle/${key}${query}`);
        const triData5 = await triRes5.json();

        const triRes10  = await fetch(`/top10_triangle/${key}${query}`);
        const triData10 = await triRes10.json();
        if (myReq !== backgroundReqSeq) return;

        bgData     = data;
        top5Verts  = triData5.vertices;
        top10Verts = triData10.vertices;
        loadedBackgroundMethod = data.pmi_method || method;

        updatePlot();
    } catch(e) {
        console.error("Error loading dataset:", e);
    }
}

// ── Reset axes ───────────────────────────────────────────────────────
function resetAxes() {
    document.getElementById("x-min").value = "-0.10";
    document.getElementById("x-max").value = "1.10";
    document.getElementById("y-min").value = "0.40";
    document.getElementById("y-max").value = "1.10";
    updatePlot();
}

// ── Triangle shape helper ────────────────────────────────────────────
function makeTriangleShape(verts, fillColour, fillAlpha, lineColour, lineWidth) {
    const p = verts;
    return {
        type: "path",
        path: `M ${p[0][0]},${p[0][1]} L ${p[1][0]},${p[1][1]} L ${p[2][0]},${p[2][1]} Z`,
        fillcolor: hexToRgba(fillColour, fillAlpha),
        line: { color: lineColour, width: lineWidth },
        layer: "below"
    };
}

// ── Update plot ──────────────────────────────────────────────────────
function updatePlot() {
    saveCycleUIToState();
    renderConformerMixedNote();

    const font       = val("font-family");
    const titleSize  = parseInt(val("title-size"));
    const titleText  = checked("show-title") ? val("title-text") : "";
    const axisSize   = parseInt(val("axis-size"));
    const legendSize = parseInt(val("legend-size"));
    const cornerSize = parseInt(val("corner-size"));
    const tickSize   = parseInt(val("tick-size"));

    const titleX     = parseFloat(val("title-x"));
    const titleY     = parseFloat(val("title-y"));
    const rodX       = parseFloat(val("rod-x"));
    const rodY       = parseFloat(val("rod-y"));
    const discX      = parseFloat(val("disc-x"));
    const discY      = parseFloat(val("disc-y"));
    const sphereX    = parseFloat(val("sphere-x"));
    const sphereY    = parseFloat(val("sphere-y"));

    const xMin       = parseFloat(val("x-min"));
    const xMax       = parseFloat(val("x-max"));
    const yMin       = parseFloat(val("y-min"));
    const yMax       = parseFloat(val("y-max"));

    const showAxisLabels = checked("show-axis-labels");
    const showLegend     = checked("show-legend");
    const showCycleN     = checked("show-cycle-n");
    const showConformerTag = checked("show-conformer-tag");
    const showCorners    = checked("show-corners");
    const showTicks      = checked("show-ticks");

    const traces      = [];
    const shapes      = [];
    const annotations = [];

    // Main PMI triangle
    if (checked("show-main-tri")) {
        shapes.push(makeTriangleShape(
            [[0.0,1.0],[0.5,0.5],[1.0,1.0]],
            val("main-tri-fill"), 1.0,
            val("main-tri-colour"),
            parseFloat(val("main-tri-width"))
        ));
    }

    // Top 5% triangle
    if (top5Verts && checked("show-top5")) {
        shapes.push(makeTriangleShape(
            top5Verts,
            val("top5-fill"),
            parseFloat(val("top5-alpha")),
            val("top5-colour"),
            parseFloat(val("top5-width"))
        ));
    }

    // Top 10% triangle
    if (top10Verts && checked("show-top10")) {
        shapes.push(makeTriangleShape(
            top10Verts,
            val("top10-fill"),
            parseFloat(val("top10-alpha")),
            val("top10-colour"),
            parseFloat(val("top10-width"))
        ));
    }

    // Corner labels
    if (showCorners) {
        annotations.push(
            { x: rodX, y: rodY,
              text: checked("corner-bold") ? `<b>${val("rod-text")}</b>` : val("rod-text"),
              showarrow: false, font: { size: cornerSize, family: font },
              xanchor: "center" },
            { x: discX, y: discY,
              text: checked("corner-bold") ? `<b>${val("disc-text")}</b>` : val("disc-text"),
              showarrow: false, font: { size: cornerSize, family: font },
              xanchor: "center" },
            { x: sphereX, y: sphereY,
              text: checked("corner-bold") ? `<b>${val("sphere-text")}</b>` : val("sphere-text"),
              showarrow: false, font: { size: cornerSize, family: font },
              xanchor: "center" }
        );
    }

    // Axis labels, a fixed distance in px from the axes at any plot size
    if (showAxisLabels) {
        const labelPos = axisLabelPlacement({
            xlabelX: parseFloat(val("xlabel-x")),
            xlabelY: parseFloat(val("xlabel-y")),
            ylabelX: parseFloat(val("ylabel-x")),
            ylabelY: parseFloat(val("ylabel-y")),
            axisSize, tickSize, showTicks,
        });
        annotations.push(
            { ...labelPos.xlabel,
              text: checked("axis-bold") ? `<b>${val("xlabel-text")}</b>` : val("xlabel-text"),
              showarrow: false,
              font: { size: axisSize, family: font },
              xref: "paper", yref: "paper" },
            { ...labelPos.ylabel,
              text: checked("axis-bold") ? `<b>${val("ylabel-text")}</b>` : val("ylabel-text"),
              showarrow: false,
              font: { size: axisSize, family: font },
              xref: "paper", yref: "paper",
              textangle: -90 }
        );
    }

    // Background dataset
    if (checked("show-bca") && bgData.npr1.length > 0) {
        const bcaColour = val("bca-colour");
        const bcaAlpha  = parseFloat(val("bca-alpha"));
        const bcaSize   = parseFloat(val("bca-size"));

        traces.push({
            x: bgData.npr1,
            y: bgData.npr2,
            mode: "markers",
            type: "scatter",
            name: val("dataset-name"),
            text: bgHoverText(),
            hovertemplate: "%{text}<extra></extra>",
            marker: {
                color: hexToRgba(bcaColour, bcaAlpha),
                size: bcaSize,
                line: { width: 0 }
            },
            // Explicit identity per background point, so a click never has to
            // recover the SMILES from the rendered hover text.
            customdata: (bgData.smiles || []).map(s => ({
                cycleIdx: -1, molIdx: -1, smiles: s,
            })),
        });
    }

    // Cycles
    for (let i = 0; i < 4; i++) {
        const c = cycles[i];
        if (!c.show || c.molecules.length === 0) continue;

        traces.push({
            x: c.molecules.map(m => m.npr1),
            y: c.molecules.map(m => m.npr2),
            mode: "markers",
            type: "scatter",
            // A null default id matches no method, so a ticked toggle names
            // the default method too rather than leaving it silent.
            name: cyclePlotLabel(
                plotlyPlainText(showConformerTag
                    ? cycleLegendName(c.name, c.molecules, null) : c.name),
                `n=${c.molecules.length}`, showCycleN),
            text: c.molecules.map(m =>
                `NPR1: ${m.npr1}<br>` +
                `NPR2: ${m.npr2}<br>` +
                `SMILES: ${m.smiles}<br>` +
                conformerHoverText(m.pmi_method)
            ),
            hovertemplate: "%{text}<extra></extra>",
            marker: {
                color: hexToRgba(c.colour, c.alpha),
                size: c.size,
                line: { width: 0 }
            },
            // Identity travels with the point: which cycle, which molecule in
            // it, and the SMILES. Two molecules at the same NPR coordinates
            // are therefore still distinguishable on click.
            customdata: c.molecules.map((m, idx) => ({
                cycleIdx: i, molIdx: idx, smiles: m.smiles,
            })),
        });
    }

    // The margins follow the font sizes and label offsets. The floor is the
    // old fixed margin: b:75 with #xlabel-y -0.09 keeps the x-axis label
    // inside the plot, clear of the tick labels, at both fitted sizes
    // (1366x768, 1920x1080), at the page's default sizes and offsets, which
    // are the reference. At those the margins are exactly the floor; larger
    // fonts, or a label pushed further out, grow them so nothing is clipped.
    // The label offsets are fixed in pixels (axisLabelOffsets), so the
    // margins do not depend on the plot's size.
    const plotW     = parseInt(val("plot-width"));
    const plotH     = parseInt(val("plot-height"));
    const xlabelY   = parseFloat(val("xlabel-y"));
    const marginOpts = {
        titleSize, axisSize, tickSize,
        xlabelY,
        ylabelX: parseFloat(val("ylabel-x")),
        showTitle: titleText !== "", showAxisLabels, showTicks,
        floor:     { l:70, r:20, t:60, b:75 },
        reference: { titleSize: 28, axisSize: 20, tickSize: 12,
                     xlabelY: -0.09, ylabelX: -0.04 },
    };
    // The legend's room widens (outside) or deepens (below) the figure by
    // what the legend adds, so the plotting area keeps its size. At the
    // default size and "outside" the room is 0: the plot is as it was.
    const legendPos = val("legend-position");
    const plainMargin = plotMargins(marginOpts);
    const legendExtra = legendRoom({
        show: showLegend, position: legendPos,
        size: legendSize, referenceSize: 18,
        names: traces.map(t => t.name),
        textWidth: (text, size) => measureTextWidth(text, size, font),
        paperWidth: plotW - plainMargin.l - plainMargin.r,
    });
    const margin    = plotMargins({...marginOpts, legendRoom: legendExtra});
    const figW      = plotW + legendExtra.r;
    const figH      = plotH + legendExtra.b;
    // Axis lines: the ranges are set here, so the zero lines need no redraw.
    const axisLines = axisLineLayout({
        ...readAxisLineControls(),
        ticks: showTicks,
        xRange: [xMin, xMax], yRange: [yMin, yMax],
        plotWidth:  figW - margin.l - margin.r,
        plotHeight: figH - margin.t - margin.b,
    });
    shapes.push(...axisLines.shapes);

    // Layout
    Plotly.react("pmi-plot", traces, {
        paper_bgcolor: val("paper-bg"),
        plot_bgcolor:  val("plot-bg"),
        font: { family: font },
        title: {
            text: titleText,
            font: { size: titleSize, family: font },
            x: titleX,
            y: titleY
        },
        xaxis: {
            range: [xMin, xMax],
            showgrid: false,
            zeroline: false,
            tickfont: { size: tickSize, family: font },
            showticklabels: showTicks,
            ...axisLines.xaxis
        },
        yaxis: {
            range: [yMin, yMax],
            showgrid: false,
            zeroline: false,
            tickfont: { size: tickSize, family: font },
            showticklabels: showTicks,
            ...axisLines.yaxis
        },
        legend: {
            font: { size: legendSize, family: font },
            bgcolor: "white",
            bordercolor: "#cccccc",
            borderwidth: 1,
            ...legendPlacement(legendPos, {
                xlabelY, axisSize, showAxisLabels, tickSize, showTicks,
                paperHeight: figH - margin.t - margin.b,
            })
        },
        showlegend: showLegend,
        shapes,
        annotations: clickAnnotation
            ? [...annotations, clickAnnotation]
            : annotations,
        margin,
        width:  figW,
        height: figH
    }, { responsive: true });
}

// ── Export plot ──────────────────────────────────────────
// All three formats go through the shared helpers in plot-export.js,
// which take the plot's element id and a filename. Keeping the id in
// one place per page is the point: the UMAP page's PDF export used to
// name "pmi-plot" here, an element that exists only on the PMI page.
const PLOT_ID       = "pmi-plot";
const PLOT_FILENAME = "pmi_plot";

// ── Click handler for points ─────────────────────────────────────────
let clickAnnotation  = null;
let clickedCycleIdx  = -1;
let clickedMolIdx    = -1;
let clickedSmiles    = "";

// plot-click.js owns the click handler and panel; this page supplies its axes.
// The NPR triangle is bounded, so the annotation flips side to stay inside it.
configurePlotClick({
    xField: "npr1", yField: "npr2",
    xLabel: "NPR1", yLabel: "NPR2",
    formatCoord: (v) => v.toFixed(3),
    arrowOffset: (x, y) => ({ ax: x > 0.5 ? -80 : 60, ay: y < 0.7 ? 40 : -40 }),
    extraInfo: (ctx) => clickMetricRows(ctx),
});

// ── Selected Point metrics ───────────────────────────────────────────
// The corner distances and conformer SD appear here, in the panel, and never
// on the plot or in hover text. A background point has no record behind it,
// so its distances come from the clicked coordinates and it has no SD.
function clickMetricRow(label, value) {
    return elem("div", {className: "click-metric-row"}, [
        elem("span", {text: label}),
        elem("span", {text: value}),
    ]);
}

/** What the SD describes, worded by the record's aggregate: under "lowest"
 *  the plotted point is one conformer, so the spread is not its error bar. */
function clickSdNote(m) {
    if (!m || typeof m.npr_sd !== "number" || !Number.isFinite(m.npr_sd)) {
        return "Not available for this point.";
    }
    const n = Number.isFinite(m.confs) ? `${m.confs} ` : "";
    const method = pmiMethod(m.pmi_method);
    if (method && method.aggregate === "mean") {
        return `Spread of the ${n}conformers around the plotted mean.`;
    }
    if (method && method.aggregate === "lowest") {
        return `Spread of all ${n}conformers. The plotted point is the ` +
               "lowest-energy conformer, so this is not an error bar on it.";
    }
    return `Spread of all ${n}conformers.`;
}

function clickMetricRows(ctx) {
    const m = ctx.cycleIdx >= 0
        ? lookupCycleMolecule(cycles, {
              cycleIdx: ctx.cycleIdx, molIdx: ctx.molIdx,
              isCycle: ctx.molIdx >= 0,
          })
        : null;
    const d = m ? nprCornerDistances(m.npr1, m.npr2)
                : nprCornerDistances(ctx.x, ctx.y);
    return [
        clickMetricRow("Distance to rod",    formatMetric(d?.rod, 3)),
        clickMetricRow("Distance to disc",   formatMetric(d?.disc, 3)),
        clickMetricRow("Distance to sphere", formatMetric(d?.sphere, 3)),
        clickMetricRow("Conformer SD",       formatMetric(m?.npr_sd, 4)),
        elem("div", {className: "click-metric-note", text: clickSdNote(m)}),
    ];
}

// ── Most-3D (shape-focused) single-R-group enumeration ───────────────
let shapeController = null;                            // aborts an in-flight request
let shapeAllResults = [];                              // every scored product, most-3D first
let shapeGroups     = {};                              // cached grouped building-block libraries
const shapeSel = { selectedGroups: new Set(), modes: {} };  // {libKey: {group, mode, count}}

function shapeTargetName() {
    return (cycles[selectedCycle - 1] || {}).name || `Cycle ${selectedCycle}`;
}
function updateShapeAddLabel() {
    const n   = document.getElementById("shape-plot-n").value;
    const btn = document.getElementById("shape-add-btn");
    if (btn) btn.textContent = `➕ Add top ${n} to ${shapeTargetName()}`;
}

function openShapeEnum() {
    document.getElementById("shape-enum-modal").style.display = "flex";
    document.getElementById("shape-close-done").style.display =
        shapeAllResults.length > 0 ? "block" : "none";
    if (scaffoldSmiles) {
        document.getElementById("shape-scaffold-display").textContent = scaffoldSmiles;
    }
    // If a scoring run already exists, keep the add controls available so the
    // same results can be added to another cycle without re-enumerating.
    document.getElementById("shape-add-wrap").style.display =
        shapeAllResults.length > 0 ? "block" : "none";
    updateShapeAddLabel();
    loadShapeLibraries();
    updateShapeCount();
}

function closeShapeEnum() {
    if (shapeController) { shapeController.abort(); shapeController = null; }
    document.getElementById("shape-enum-modal").style.display = "none";
}

function cancelShapeEnum() {
    if (shapeController) { shapeController.abort(); shapeController = null; }
}

// Mirror of extractScaffold() but targets the Most-3D modal's display.
// Mirror of extractScaffold() but targets the Most-3D modal's display.
async function extractScaffoldForShape() {
    captureKetcherScaffold((smiles) => {
        scaffoldSmiles = smiles;
        document.getElementById("shape-scaffold-display").textContent = smiles;
        const other = document.getElementById("scaffold-display");
        if (other) other.textContent = smiles;   // keep the other modal in sync
    });
}

async function loadShapeLibraries() {
    const container = document.getElementById("shape-bb-content");
    // Don't wipe an existing selection when reopening the modal.
    if (Object.keys(shapeGroups).length > 0) { renderShapeGroups(); return; }
    replaceChildren(container, elem("div", {
        className: "loading-text", text: "Loading building blocks…",
    }));
    try {
        const res  = await fetch("/fragment_libraries/building_blocks");
        const data = await res.json();
        if (data.type !== "grouped") {
            replaceChildren(container, elem("div", {
                className: "loading-text loading-error", text: "Unexpected library format",
            }));
            return;
        }
        shapeGroups = data.groups;
        renderShapeGroups();
    } catch (e) {
        replaceChildren(container, elem("div", {
            className: "loading-text loading-error", text: "Error loading building blocks",
        }));
        console.error(e);
    }
}

function renderShapeGroups() {
    const container = document.getElementById("shape-bb-content");
    clearNode(container);

    const groupBox = document.createElement("div");
    groupBox.className = "bb-groups-container";
    groupBox.appendChild(elem("div", {
        className: "bb-groups-intro", text: "Select building block types (multiple allowed):",
    }));

    Object.keys(shapeGroups).sort().forEach(groupName => {
        const tag = document.createElement("span");
        tag.className = "bb-group-tag";
        tag.textContent = groupName;
        if (shapeSel.selectedGroups.has(groupName)) tag.classList.add("selected");

        tag.addEventListener("click", () => {
            if (tag.classList.contains("selected")) {
                tag.classList.remove("selected");
                shapeSel.selectedGroups.delete(groupName);
                Object.keys(shapeSel.modes)
                    .filter(k => k.startsWith(groupName + "::"))
                    .forEach(k => delete shapeSel.modes[k]);
            } else {
                tag.classList.add("selected");
                shapeSel.selectedGroups.add(groupName);
            }
            renderShapeModes();
            updateShapeCount();
        });
        groupBox.appendChild(tag);
    });

    container.appendChild(groupBox);
    renderShapeModes();
}

function renderShapeModes() {
    const container = document.getElementById("shape-bb-content");
    container.querySelectorAll(".bb-modes-container, .shape-mode-header, .guidance-box")
             .forEach(el => el.remove());

    Array.from(shapeSel.selectedGroups).sort().forEach(groupName => {
        const header = document.createElement("div");
        header.className = "shape-mode-header";
        header.style.cssText =
            "font-size:11px;font-weight:bold;color:#2c3e50;margin-top:12px;margin-bottom:4px;";
        header.textContent = `${groupName} (select one reaction class):`;
        container.appendChild(header);

        const modeBox = document.createElement("div");
        modeBox.className = "bb-modes-container";

        (shapeGroups[groupName] || []).forEach(mode => {
            const tag = document.createElement("div");
            tag.className = "bb-mode-tag";
            if (shapeSel.modes[mode.key]) tag.classList.add("selected");
            replaceChildren(tag, [
                elem("span", {
                    className: "mode-name",
                    text: `${mode.icon || ""} ${mode.mode}`,
                }),
                elem("span", {className: "mode-desc"}, [
                    `${mode.description} `,
                    elem("span", {className: "mode-count", text: `(${mode.count})`}),
                ]),
            ]);

            // One reaction class in total: picking a new one replaces any
            // previous pick, in this group or another, so re-render the tags.
            tag.addEventListener("click", () => {
                if (shapeSel.modes[mode.key]) {
                    delete shapeSel.modes[mode.key];
                } else {
                    shapeSel.modes = {};
                    shapeSel.modes[mode.key] =
                        { group: groupName, mode: mode.mode, count: mode.count };
                }
                renderShapeModes();
                updateShapeCount();
            });
            modeBox.appendChild(tag);
        });
        container.appendChild(modeBox);
    });
}

function updateShapeCount() {
    let total = 0;
    for (const k in shapeSel.modes) total += (shapeSel.modes[k].count || 0);

    const info = document.getElementById("shape-pool-info");
    const btn  = document.getElementById("shape-run-btn");

    document.getElementById("shape-plot-n-val").textContent =
        document.getElementById("shape-plot-n").value;

    if (total === 0) {
        info.textContent = "Select a reaction class.";
        info.style.color = "#888";
        btn.disabled = true;
        return;
    }

    // Upper bound before de-duplication: building blocks shared across modes
    // collapse to one product, so the true pool may be a little smaller.
    if (total > 5000) {
        info.textContent =
            `≈ ${total.toLocaleString()} building blocks, above the 5,000 ` +
            `exhaustive-scoring limit. Narrow the selection.`;
        info.style.color = "#e74c3c";
        btn.disabled = true;
    } else if (total > 1500) {
        info.textContent =
            `≈ ${total.toLocaleString()} building blocks: exhaustive 3D scoring ` +
            `may take several minutes.`;
        info.style.color = "#e67e22";
        btn.disabled = false;
    } else {
        info.textContent =
            `≈ ${total.toLocaleString()} building blocks will be enumerated and 3D-scored.`;
        info.style.color = "#888";
        btn.disabled = false;
    }
}

function onShapePlotNChange() {
    document.getElementById("shape-plot-n-val").textContent =
        document.getElementById("shape-plot-n").value;
    updateShapeAddLabel();
}

async function runShapeEnum() {
    if (!scaffoldSmiles) { alert("Please draw a scaffold with one R group first."); return; }
    const libraries = Object.keys(shapeSel.modes);
    if (libraries.length === 0) { alert("Select a reaction class."); return; }

    // A fresh run replaces any previous scoring results.
    shapeAllResults = [];
    document.getElementById("shape-add-wrap").style.display = "none";
    document.getElementById("shape-close-done").style.display = "none";

    const status = document.getElementById("shape-status");
    status.textContent = "Enumerating and 3D-scoring every product…";

    const wrap  = document.getElementById("shape-progress-wrap");
    const bar   = document.getElementById("shape-progress-bar");
    const label = document.getElementById("shape-progress-label");
    wrap.style.display = "block";
    bar.style.width = "0%"; bar.style.background = "var(--shape-accent)";
    label.textContent = "Starting…";

    shapeController = new AbortController();
    try {
        const res = await fetch("/enumerate_shape", {
            method:  "POST",
            headers: { "Content-Type": "application/json" },
            signal:  shapeController.signal,
            body:    JSON.stringify({ scaffold_smiles: scaffoldSmiles, libraries,
                                      ...currentPmiRequest() })
        });

        if (!res.ok) {
            let detail = "";
            try { detail = (await res.json()).error || ""; } catch (e) {}
            wrap.style.display = "none";
            status.textContent = "Error: " + (detail || `server returned ${res.status}`);
            return;
        }

        const reader = res.body.getReader();
        const dec    = new TextDecoder();
        let buffer = "", data = null, streamError = null;

        read: while (true) {
            const { done, value } = await reader.read();
            if (done) break;
            buffer += dec.decode(value, { stream: true });
            const lines = buffer.split("\n");
            buffer = lines.pop();
            for (const line of lines) {
                if (!line.trim()) continue;
                let msg;
                try { msg = JSON.parse(line); } catch (e) { continue; }
                if (msg.type === "progress") {
                    const pct = msg.total ? (msg.processed / msg.total) * 100 : 0;
                    bar.style.width = pct.toFixed(1) + "%";
                    label.textContent =
                        `${msg.processed} / ${msg.total} scored (${msg.successful} valid)`;
                } else if (msg.type === "complete") {
                    data = msg;
                } else if (msg.type === "error") {
                    // Terminal heavy-pool frame (busy or timed out), carrying
                    // its message in `error`. Nothing after it is read.
                    streamError = msg.error || "the server stopped the run";
                    reader.cancel().catch(() => {});
                    break read;
                }
            }
        }

        if (streamError !== null || !data) {
            wrap.style.display = "none";
            status.textContent = streamError !== null
                ? "Error: " + streamError
                : "Enumeration ended unexpectedly: no result returned.";
            return;
        }

        bar.style.width = "100%"; bar.style.background = "#27ae60";
        label.textContent = `✅ Done: ${data.successful} scored, ${data.failed} failed`;
        setTimeout(() => { wrap.style.display = "none"; }, 3000);

        shapeAllResults = data.results || [];   // already sorted most-3D first
        if (shapeAllResults.length === 0) {
            status.textContent =
                "No valid products were produced from the selected building blocks.";
            return;
        }

        const extras = [];
        if (data.failed)     extras.push(`${data.failed} failed`);
        if (data.duplicates) extras.push(`${data.duplicates} duplicates skipped`);
        status.textContent =
            `Scored ${data.successful} products` +
            (extras.length ? ` (${extras.join(", ")})` : "") +
            ". Choose how many and add them to a cycle.";

        updateShapeAddLabel();
        document.getElementById("shape-add-wrap").style.display = "block";
        document.getElementById("shape-close-done").style.display = "block";

    } catch (err) {
        wrap.style.display = "none";
        if (err.name === "AbortError") {
            status.textContent = "Enumeration cancelled.";
        } else {
            status.textContent = "Error: " + err.message;
            console.error(err);
        }
    } finally {
        shapeController = null;
    }
}

function addShapeToCycle() {
    if (shapeAllResults.length === 0) return;
    const n   = parseInt(document.getElementById("shape-plot-n").value);
    const top = shapeAllResults.slice(0, n);
    const c   = cycles[selectedCycle - 1];

    const seen = new Set(c.molecules.map(m => m.smiles));
    let skipped = 0;
    const fresh = [];
    for (const r of top) {
        if (seen.has(r.smiles)) { skipped++; continue; }
        seen.add(r.smiles);
        fresh.push(r);
    }
    // Best-scored first, so the ones that do not fit are the least 3D.
    const {records, warning} = fitToPmiCycle(c, fresh);
    let added = 0;
    for (const r of records) {
        c.molecules.push({
            name:       r.name,
            smiles:     r.smiles,
            npr1:       r.npr1,
            npr2:       r.npr2,
            npr_sd:     r.npr_sd ?? null,
            confs:      r.num_confs,
            pmi_method: r.pmi_method,
            date_added: formatDate()
        });
        added++;
    }

    renderMolList();
    updatePlot();

    const parts = [`Added ${added} to ${c.name}`];
    if (skipped) parts.push(`${skipped} already present`);
    document.getElementById("shape-status").textContent =
        parts.join(", ") + "." + (warning ? ` ⚠️ ${warning}.` : "");
    updateShapeAddLabel();
}

// ── Structure gallery ────────────────────────────────────────────────
// structure-gallery.js draws the modal; the page supplies PMI's sorts (the
// NPR corner distances and the conformer SD, from npr-metrics.js) and what a
// card says.
configureStructureGallery({
    sorts: GALLERY_SORTS.map(s => gallerySortSpec(s.id)),
    cardLines: (m) => {
        const npr1 = (typeof m.npr1 === "number") ? m.npr1.toFixed(3) : m.npr1;
        const npr2 = (typeof m.npr2 === "number") ? m.npr2.toFixed(3) : m.npr2;
        return [`NPR1 ${npr1} · NPR2 ${npr2}`];
    },
    metricLine: (m, sortId) => {
        const metric = GALLERY_SORTS.find(s => s.id === sortId)?.metric;
        if (!metric) return null;
        const {label, dp} = GALLERY_METRIC_LABELS[metric];
        return `${label}: ${formatMetric(galleryMetric(m, sortId), dp)}`;
    },
});


// ── Initialise ───────────────────────────────────────────────────────
// ── Conformer settings: calculation method and background set ────────
// The calculation method applies to PMI calculated from now on. Changing it
// never recomputes points that are already plotted: a cycle's molecules keep
// the method they were actually measured with, which is what makes the
// legend tag and the per-point hover honest. cycleConformerTag() then
// reports a cycle that holds more than one. The plot legend names every
// cycle's method, the default included, while "Show conformer method" is
// ticked, and no method at all while it is not.
let selectedPmiMethod = PMI_DEFAULT_METHOD;

// What this deployment offers (/app_config, via app-config.js): which
// methods each row shows, which it selects on load, and whether Most 3D
// Products exists. Until init() has read it, and for good if the fetch
// fails, it is the web profile's options, which the server never refuses.
// The legend's silent default stays PMI_DEFAULT_METHOD, the published
// setting, whatever the profile: a figure made with another method is
// tagged with it.
let appConfig = APP_CONFIG_FALLBACK;

/** The calculation methods this deployment offers that the page can label. */
function offeredPmiMethods() {
    return appConfig.pmi_methods.filter(id => pmiMethod(id));
}

/** `methods` less any background set this deployment does not serve. */
function offeredBackgroundMethods(methods) {
    if (!Array.isArray(methods)) return [];
    return methods.filter(id => appConfig.background_methods.includes(id) && pmiMethod(id));
}

// The product slider's starting value where the cap allows it: the
// published default for an enumeration run on this page.
const PMI_DEFAULT_PRODUCTS = 500;

/**
 * The most molecules one PMI cycle, enumeration run or CSV upload may hold:
 * the server's MAX_PMI_PRODUCTS, from /app_config. The web value
 * (MAX_CSV_ROWS_PMI) if the config does not carry a usable one.
 */
function pmiCap() {
    const cap = appConfig.max_products && appConfig.max_products.pmi;
    return Number.isInteger(cap) && cap >= 1 ? cap : MAX_CSV_ROWS_PMI;
}

/** Size the product slider to the cap; it starts at min(500, cap). */
function applyPmiProductCap() {
    const slider = document.getElementById("num-products");
    const cap = pmiCap();
    // Max before value, as configureEnumeration does.
    slider.max = String(cap);
    slider.defaultValue = String(Math.min(PMI_DEFAULT_PRODUCTS, cap));
    document.getElementById("num-products-val").textContent = slider.value;
}

/**
 * The leading `records` that fit in cycle `c` under the cap, in their
 * order, and the warning naming what did not ("" when everything fits).
 * Every path that adds to a PMI cycle goes through this.
 */
function fitToPmiCycle(c, records) {
    const cap = pmiCap();
    const {fit, dropped} = cycleRoom(c.molecules.length, records.length, cap);
    return {
        records: records.slice(0, fit),
        warning: dropped ? cycleCapMessage(c.name, cap, dropped) : "",
    };
}

function most3dEnabled() {
    return appConfig.features.most_3d === true;
}

/** Show the Most 3D Products button only when the deployment offers it. */
function applyMost3dFeature() {
    for (const btn of document.querySelectorAll(".most-3d-btn")) {
        btn.classList.toggle("feature-off", !most3dEnabled());
    }
}

/** Read /app_config and select its defaults, before anything is drawn. */
async function applyAppConfig() {
    appConfig = await loadAppConfig();
    const offered = offeredPmiMethods();
    if (offered.length === 0) appConfig = APP_CONFIG_FALLBACK;
    configureActionInfo({profile: appConfig.profile});
    selectedPmiMethod = offeredPmiMethods().includes(appConfig.default_pmi_method)
        ? appConfig.default_pmi_method : offeredPmiMethods()[0];
    selectedBackgroundMethod = appConfig.default_background_method;
    applyMost3dFeature();
    applyPmiProductCap();
}

// The background set is chosen on its own: which precomputed file draws the
// background cloud (/dataset/{key}?pmi_method=...). It is independent of the
// calculation method, and the mixed note says so when the two differ.
// loadedBackgroundMethod is what the plotted background actually is, which
// only changes once a load has succeeded. backgroundReqSeq discards a
// response that a newer switch has superseded, so a quick second click
// cannot leave one set plotted under the other's highlighted pill.
let selectedBackgroundMethod = PMI_DEFAULT_BACKGROUND_METHOD;
let loadedBackgroundMethod   = null;
let backgroundReqSeq         = 0;

/** The method fields to send with the next PMI request. */
function currentPmiRequest() {
    const method = pmiMethod(selectedPmiMethod);
    return { num_confs: method.num_confs, aggregate: method.aggregate };
}

/**
 * The background methods the current dataset has on disk, from /datasets.
 * A catalogue without the field (an older server) offers every method and
 * leaves the loader's 404 fallback to correct it.
 */
function availableBackgroundMethods() {
    const info = datasetInfo[currentDataset];
    return offeredBackgroundMethods(info && Array.isArray(info.pmi_methods)
        ? info.pmi_methods : PMI_METHODS.map(m => m.id));
}

/**
 * Warn about what the plot cannot show. Two molecules measured with
 * different methods are not a like-for-like shape comparison, and neither
 * are molecules and a background computed differently; both are invisible
 * on the plot, where they are all just points.
 */
function renderConformerMixedNote() {
    const host = document.getElementById("conformer-mixed-note");
    if (!host) return;
    clearNode(host);

    const notes = [];
    if (cycleConformerTag(currentCycle().molecules) === "Mixed") {
        notes.push("This cycle mixes results from different calculation " +
                   "methods. Recalculate for a like-for-like comparison.");
    }
    const mismatch = backgroundMismatchNote(selectedPmiMethod, loadedBackgroundMethod);
    if (mismatch) notes.push(mismatch);

    for (const text of notes) {
        host.appendChild(elem("p", {
            text,
            style: {fontSize: "11px", color: "#b9770e", background: "#fef5e7",
                    border: "1px solid #f5cba7", borderRadius: "4px",
                    padding: "6px 8px", margin: "0 0 6px 0"},
        }));
    }
}

/** Show (or with "" clear) a note under the background row. */
function showBackgroundNote(text) {
    const host = document.getElementById("background-note");
    if (!host) return;
    clearNode(host);
    if (!text) return;
    // A warning must never sit unseen inside a closed card.
    const card = document.getElementById("conformer-card");
    if (card) card.open = true;
    host.appendChild(elem("p", {
        text,
        style: {fontSize: "11px", color: "#b9770e", background: "#fef5e7",
                border: "1px solid #f5cba7", borderRadius: "4px",
                padding: "6px 8px", margin: "6px 0 0 0"},
    }));
}

/**
 * Fill one method row with a pill per method the deployment offers
 * (`offered`, a list of ids; `defaultId` is the one marked "(default)").
 * `available(id)` greys out a method that cannot be chosen, with
 * `unavailableTitle` as its tooltip; `onPick(id)` runs when an available,
 * unselected pill is clicked.
 */
function renderMethodRow(hostId, offered, defaultId, selectedId, available,
                         unavailableTitle, onPick) {
    const host = document.getElementById(hostId);
    if (!host) return;
    clearNode(host);

    for (const method of PMI_METHODS.filter(m => offered.includes(m.id))) {
        const isAvailable = available(method.id);
        const selected    = method.id === selectedId;
        host.appendChild(elem("span", {
            className: selected ? "lib-tag selected" : "lib-tag",
            text:  method.label,
            title: isAvailable ? pmiMethodTooltip(method.id, defaultId) : unavailableTitle,
            style: isAvailable ? {} : {opacity: "0.4", cursor: "not-allowed"},
            attrs: { role: "button", "aria-pressed": String(selected),
                     "aria-disabled": String(!isAvailable),
                     "data-method": method.id },
            on: { click: () => {
                if (!isAvailable || selected) return;
                onPick(method.id);
            } },
        }));
    }
}

function renderConformerModes() {
    renderMethodRow("conformer-modes", offeredPmiMethods(),
        appConfig.default_pmi_method, selectedPmiMethod, () => true, "",
        (id) => {
            selectedPmiMethod = id;
            renderConformerModes();
            renderConformerMixedNote();
        });

    // Keep the choice readable while the card is closed.
    const summary = document.getElementById("conformer-summary");
    if (summary) summary.textContent = pmiMethodLabel(selectedPmiMethod) || "";
}

function renderBackgroundModes() {
    const available = availableBackgroundMethods();
    renderMethodRow("background-modes", offeredBackgroundMethods(PMI_METHODS.map(m => m.id)),
        appConfig.default_background_method, selectedBackgroundMethod,
        (id) => available.includes(id),
        "Not precomputed for this dataset, so it cannot be drawn as the background",
        (id) => {
            selectedBackgroundMethod = id;
            showBackgroundNote("");
            renderBackgroundModes();
            if (currentDataset) loadDataset(currentDataset);
        });
}

async function init() {
    await applyAppConfig();
    renderConformerModes();
    renderBackgroundModes();
    // Size the plot to its panel once, before the first render. Not on
    // window resize: after load the sliders are the user's. Guarded so a
    // sizing failure (e.g. a stale cached ui-utils.js without the helper)
    // leaves the slider defaults and never blocks the first render.
    try {
        fitPlotSlidersToPanel(document.querySelector(".plot-panel"),
                              "plot-width", "plot-height", 0);
    } catch (err) {
        console.warn("Could not fit the plot to its panel; using slider defaults.", err);
    }
    await populateDatasetOptions();
    selectCycle(1);

    // Attach click handler
    document.getElementById("pmi-plot").on("plotly_click", handlePlotClick);

    // Click on empty plot area clears annotation
    document.getElementById("pmi-plot").on("plotly_clickannotation", clearClickAnnotation);
    document.getElementById("pmi-plot").on("plotly_doubleclick", clearClickAnnotation);
}

document.addEventListener("DOMContentLoaded", init);
