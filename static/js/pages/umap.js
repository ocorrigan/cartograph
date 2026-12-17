// ── State ────────────────────────────────────────────────────────────
let bgData            = { umap1: [], umap2: [], smiles: [] };
let umapReqSeq        = 0;   // increments per loadDataset and calculateJointUMAP call; guards against out-of-order responses
let pointSelected     = false;
let umapIsStale       = false;
// What this deployment offers (/app_config); the web fallback until it arrives.
let appConfig         = APP_CONFIG_FALLBACK;

// datasets.js owns the picker; this page owns loading a dataset's contents,
// including the request-sequence guard that discards a superseded response.
configureDatasets({
    load: (key) => loadDataset(key),
});

// Cycle data structure
// cycles.js owns the cycle model; this declares what this page's UI offers.
// afterMutate keeps the "embedding is stale" banner in step with the molecule
// set: this page's plot is a joint UMAP fit, so changing the molecules
// invalidates the coordinates until Recalculate is pressed.
configureCycles({
    appearance: [
        {key: "size",  input: "cycle-size",  label: "cycle-size-val"},
        {key: "alpha", input: "cycle-alpha", label: "cycle-alpha-val"},
    ],
    defaults:   {size: 10, alpha: 0.8},
    redraw:     () => updatePlot(),
    afterMutate: () => {
        if (cycles.some(c => c.molecules.length > 0)) {
            markUMAPStale();
        } else {
            clearUMAPStale();
        }
    },
    // seed is blank for anything but a seeded enumeration.
    csvHeaders: ["name", "smiles", "umap1", "umap2", "seed", "date_added"],
    fileSuffix: "_umap.csv",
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
// product slider, where it posts, and what it does with the products: they
// wait, unembedded, for the next Recalculate UMAP.
configureEnumeration({
    maxProducts:     1000,
    defaultProducts: 500,
    // /enumerate_umap, not /enumerate: this page plots Morgan fingerprints,
    // which are 2D, so it asks only for structures. The PMI route would
    // spend a conformer ensemble per product and drop any product it could
    // not embed in 3D: valid molecules quietly missing from the map.
    endpoint:        "/enumerate_umap",
    onResults: (data, run) => {
        // As many as the cycle has room for.
        const {records, warning} = fitToUmapCycle(cycles[selectedCycle - 1], data.results);
        records.forEach((mol) => {
            cycles[selectedCycle - 1].molecules.push({
                name:       mol.name,
                smiles:     mol.smiles,
                umap1:      null,
                umap2:      null,
                // The seed of a seeded run; Random leaves it unrecorded.
                seed:       run.seed ?? undefined,
                date_added: formatDate(),
            });
        });
        let statusMsg = `✅ Added ${records.length} products to ${cycles[selectedCycle-1].name}. Press Recalculate UMAP to update plot`;
        if (warning) statusMsg += `. ⚠️ ${warning}.`;
        return statusMsg;
    },
    afterRun: () => markUMAPStale(),
});

// View Structures: added order only, and a card names its molecule when it
// has a name. UMAP coordinates are a layout, not a per-molecule value worth
// sorting by.
configureStructureGallery({
    sorts:      [{id: "added", label: "Order added", value: null, dir: "asc"}],
    cardLines:  (m) => m.name ? [m.name] : [],
    metricLine: () => null,
});

// Confirmation callback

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
    calculateJointUMAP:      () => calculateJointUMAP(),
    cancelEnumeration:       () => cancelEnumeration(),
    clearAnchor:             () => clearAnchor(),
    clearClickAnnotation:    () => clearClickAnnotation(),
    clearCycle:              () => clearCycle(),
    closeEnumeration:        () => closeEnumeration(),
    closeKetcher:            () => closeKetcher(),
    closeStructureGallery:   () => closeStructureGallery(),
    confirmNo:               () => confirmNo(),
    confirmYes:              () => confirmYes(),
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
    markUMAPStale:           () => markUMAPStale(),
    openEnumeration:         () => openEnumeration(),
    openKetcher:             () => openKetcher(),
    openStructureGallery:    () => openStructureGallery(),
    rangeThenUpdatePlot:     (event, el) => { updateRangeVal(el); updatePlotDebounced(); },
    runEnumeration:          () => runEnumeration(),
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
    updateTanimotoStrip:     () => updateTanimotoStrip(),
    useKetcherStructure:     () => useKetcherStructure(),
    validateEnumSeed:        () => validateEnumSeed(),
});

// ── Stale state management ───────────────────────────────────────────
function markUMAPStale() {
    umapIsStale = true;
    const btn    = document.getElementById("recalculate-btn");
    const msg    = document.getElementById("umap-stale-msg");
    const banner = document.getElementById("stale-banner");
    if (btn)    { btn.style.background = "#e67e22"; btn.textContent = "⚠️ Recalculate UMAP"; }
    if (msg)    { msg.style.display = "block"; }
    if (banner) { banner.style.display = "block"; }
    refreshEmbedFailureNotice();
}

function clearUMAPStale() {
    umapIsStale = false;
    const btn    = document.getElementById("recalculate-btn");
    const msg    = document.getElementById("umap-stale-msg");
    const banner = document.getElementById("stale-banner");
    if (btn)    { btn.style.background = "#27ae60"; btn.textContent = "✅ UMAP Up to Date"; }
    if (msg)    { msg.style.display = "none"; }
    if (banner) { banner.style.display = "none"; }
    refreshEmbedFailureNotice();
}

// Molecules that could not be fingerprinted stay in their cycles, flagged,
// but are not plotted. The recalculation's status line saying so is soon
// overwritten, so this notice persists beside the stale message instead.
// Refreshed from markUMAPStale()/clearUMAPStale(), which every change to the
// molecule set and every recalculation already ends in.
function refreshEmbedFailureNotice() {
    const stale = document.getElementById("umap-stale-msg");
    if (!stale) return;
    let notice = document.getElementById("umap-embed-failed-msg");
    if (!notice) {
        notice = elem("p", {
            id: "umap-embed-failed-msg",
            style: {fontSize: "11px", color: "#e67e22", marginTop: "4px", display: "none"},
        });
        stale.after(notice);
    }
    const {failed, total} = countEmbedFailures(cycles);
    notice.textContent = failed > 0
        ? `⚠️ ${failed} of ${total} molecules could not be placed on the map (marked ⚠ in the cycle list)`
        : "";
    notice.style.display = failed > 0 ? "block" : "none";
}

// ── Confirmation dialog ──────────────────────────────────────────────
// ── Cycle management ─────────────────────────────────────────────────
// ── Molecule list ────────────────────────────────────────────────────
// ── Cycle capacity ───────────────────────────────────────────────────
// Each UMAP cycle holds at most the server's MAX_CYCLE_MOLECULES, and one
// recalculation sends at most MAX_UMAP_TOTAL_MOLECULES across all cycles,
// both from /app_config. The web fallback's value when the config does not
// carry a usable one.
function umapCap(key) {
    const cap = appConfig.max_products && appConfig.max_products[key];
    return Number.isInteger(cap) && cap >= 1 ? cap : APP_CONFIG_FALLBACK.max_products[key];
}

/**
 * The leading `records` that fit in cycle `c` under the per-cycle cap, in
 * their order, and the warning naming what did not ("" when everything
 * fits). Every path that adds to a UMAP cycle goes through this.
 */
function fitToUmapCycle(c, records) {
    const cap = umapCap("umap_cycle");
    const {fit, dropped} = cycleRoom(c.molecules.length, records.length, cap);
    return {
        records: records.slice(0, fit),
        warning: dropped ? cycleCapMessage(c.name, cap, dropped) : "",
    };
}

// ── Ketcher integration ──────────────────────────────────────────────
// ketcher.js gets the structure out; this decides what to do with it.
async function getSmilesFromKetcher() {
    try {
        const smiles = await readKetcherSmiles();
        if (smiles === null) return;

        closeKetcher();

        const full = fitToUmapCycle(cycles[selectedCycle - 1], [smiles]).warning;
        if (full) {
            alert(full + ".");
            return;
        }
        const name = `Molecule ${cycles[selectedCycle-1].molecules.length + 1}`;
        cycles[selectedCycle - 1].molecules.push({
            name,
            smiles,
            umap1:      null,
            umap2:      null,
            date_added: formatDate(),
        });

        renderMolList();
        markUMAPStale();

    } catch(e) {
        alert("Could not get SMILES from Ketcher: " + e.message);
    }
}

function addManualSmiles() {
    const input  = document.getElementById("manual-smiles-input");
    const smiles = input.value.trim();
    if (!smiles) {
        alert("Enter a SMILES string first");
        return;
    }
    const full = fitToUmapCycle(cycles[selectedCycle - 1], [smiles]).warning;
    if (full) {
        alert(full + ".");
        return;
    }

    const name = `Molecule ${cycles[selectedCycle-1].molecules.length + 1}`;
    cycles[selectedCycle - 1].molecules.push({
        name,
        smiles,
        umap1:      null,
        umap2:      null,
        date_added: formatDate(),
    });

    renderMolList();
    markUMAPStale();
    input.value = "";
}

// ── Joint UMAP recalculation ─────────────────────────────────────────
// `previousNeighbours` is passed only by applyLayoutChange(): the layout that
// was selected before the click, restored if this refit fails so the
// highlighted pill never claims a layout the plot was not built with.
async function calculateJointUMAP(previousNeighbours) {
    const allCycleSmiles = [];
    const allCycleNames  = [];
    const cycleMap       = [];

    for (let i = 0; i < 4; i++) {
        for (const mol of cycles[i].molecules) {
            allCycleSmiles.push(mol.smiles);
            allCycleNames.push(mol.name);
            cycleMap.push({cycleIdx: i, molecule: mol});
        }
    }

    if (allCycleSmiles.length === 0) {
        alert("No molecules in any cycle. Add some molecules first.");
        return;
    }

    // The server refuses more than this in one call; say so here instead.
    const totalCap = umapCap("umap_total");
    if (allCycleSmiles.length > totalCap) {
        const text = `Your cycles hold ${allCycleSmiles.length} molecules, but one ` +
                     `UMAP calculation on this server is limited to ${totalCap} ` +
                     `across all cycles. Remove some molecules and recalculate.`;
        if (previousNeighbours !== undefined) {
            selectedNeighbours = previousNeighbours;
            renderLayoutModes();
        }
        setStatus(text, "error");
        alert(text);
        return;
    }

    const myReq = ++umapReqSeq;   // claim a ticket for this request
    showBusyOverlay("Computing fingerprints and running UMAP…");

    // A refit started by a layout switch that did not complete puts the
    // previous layout back, so the pills still describe the plot on screen.
    const revertLayout = () => {
        if (previousNeighbours === undefined) return;
        selectedNeighbours = previousNeighbours;
        renderLayoutModes();
        const text = "Layout change failed: layout left unchanged at " +
                     (neighbourLabel(previousNeighbours) || `n = ${previousNeighbours}`);
        showLayoutNote(text + ".");
        setStatus(text, "error");
    };

    const btn     = document.getElementById("recalculate-btn");
    // The stale banner's Recalculate UMAP link runs this same function, so
    // it is disabled and re-enabled with the button.
    const bannerLink = document.querySelector("#stale-banner .stale-banner-link");
    const wrap    = document.getElementById("umap-progress-wrap");
    const label   = document.getElementById("umap-progress-label");

    // Disable button and show spinner
    if (btn)   { btn.disabled = true; btn.style.opacity = "0.5"; }
    if (bannerLink) { bannerLink.disabled = true; }
    if (wrap)  { wrap.style.display = "block"; }
    if (label) { label.textContent = "Computing fingerprints & running UMAP..."; }

    setStatus("Running joint UMAP embedding...", "");

    // "Cycle only" embeds just the cycle molecules (no background dataset),
    // hitting /calculate_cycle_only_umap. Unticked = the normal joint fit
    // against the background via /calculate_joint_umap.
    const cycleOnly = document.getElementById("cycle-only-umap")?.checked;

    try {
        const endpoint = cycleOnly ? "/calculate_cycle_only_umap"
                                   : "/calculate_joint_umap";
        const payload  = cycleOnly
            ? { cycle_smiles: allCycleSmiles, cycle_names: allCycleNames,
                n_neighbors: currentNeighbours() }
            : { dataset_key: currentDataset,
                cycle_smiles: allCycleSmiles, cycle_names: allCycleNames,
                n_neighbors: currentNeighbours() };

        const res = await fetch(endpoint, {
            method:  "POST",
            headers: { "Content-Type": "application/json" },
            body:    JSON.stringify(payload),
        });

        if (myReq !== umapReqSeq) return;   // superseded: discard

        if (!res.ok) {
            const err = await res.json();
            alert(err.error || "The chemical-space projection could not be " +
                               "calculated. Try again in a moment.");
            revertLayout();
            return;
        }

        if (label) label.textContent = "Embedding complete, updating plot...";
        setBusyMessage("Embedding complete, updating plot…");

        const data = await res.json();
        if (myReq !== umapReqSeq) return;   // re-check after the second await

        // Merge before touching any state: a molecule that could not be
        // embedded stays in its cycle, flagged, rather than being deleted.
        // If the response does not line up with what was sent, leave the
        // cycles exactly as they were.
        let merged;
        try {
            merged = mergeEmbeddingResults(cycleMap, data.cycle, 4);
        } catch (mergeErr) {
            alert("UMAP response could not be matched to the cycle molecules: " + mergeErr.message);
            setStatus("Recalculation failed: cycles left unchanged", "error");
            revertLayout();
            return;
        }

        // The highlighted pill follows what the server fitted, not the
        // last click.
        if (Number.isFinite(data.n_neighbors_requested)) {
            selectedNeighbours = data.n_neighbors_requested;
        }
        renderLayoutModes();

        // What the fit actually used. A small molecule set clamps n_neighbors
        // below the request, and the plot label has to report the number the
        // embedding was built with, not the one that was asked for.
        activeLayoutLabel = umapLayoutLabel(data.n_neighbors_requested,
                                            data.n_neighbors_used);

        // Cycle-only returns no background block: blank it so nothing plots.
        bgData = data.background
            ? { umap1:  data.background.umap1,
                umap2:  data.background.umap2,
                smiles: data.background.smiles }
            : { umap1: [], umap2: [], smiles: [] };

        for (let i = 0; i < 4; i++) {
            cycles[i].molecules = merged[i];
        }

        const failedMols = merged.flat().filter(m => m.embedFailed);
        const nFailed = typeof data.n_failed_cycle === "number"
            ? data.n_failed_cycle
            : failedMols.length;
        let failureText = "";
        if (nFailed > 0) {
            const shown = failedMols.slice(0, 5)
                .map(m => `${m.name || m.smiles} (${m.embedError})`);
            const more = failedMols.length > 5
                ? ` and ${failedMols.length - 5} more` : "";
            failureText =
                `UMAP complete. ${nFailed} molecule(s) could not be embedded ` +
                `and were kept in their cycles but not plotted: ` +
                `${shown.join("; ")}${more}`;
        }
        setStatus(
            nFailed > 0
                ? failureText
                : (cycleOnly
                    ? `Cycle-only UMAP complete: ${data.n_cycle} molecules embedded`
                    : `Joint UMAP complete: ${data.n_cycle} molecules embedded with ${data.n_background} background`),
            nFailed > 0 ? "error" : "ok"
        );

        clearUMAPStale();
        renderMolList();
        updatePlot();
        // Awaited so the busy overlay stays up until the strip is current too.
        if (anchorSmiles) await updateTanimotoStrip();

    } catch(e) {
        alert("Connection error. Is the server running?");
        setStatus("Recalculation failed", "error");
        if (myReq === umapReqSeq) revertLayout();
    } finally {
        // Always re-enable button and hide spinner
        if (btn)  { btn.disabled = false; btn.style.opacity = "1"; }
        if (bannerLink) { bannerLink.disabled = false; }
        if (wrap) { wrap.style.display = "none"; }
        hideBusyOverlay();
    }
}

// ── Load CSV file of SMILES ──────────────────────────────────────────
async function handleCSVLoad(event) {
    // Same pairing as every other bulk path: build the {smiles, name} objects,
    // let the filter drop whole objects, and read the fields off the survivors.
    const upload = await readCsvUpload(event, {limit: MAX_CSV_ROWS});
    if (!upload) return;
    const {records: fitting, warning: capWarning} =
        fitToUmapCycle(cycles[selectedCycle - 1], upload.molecules);
    for (const m of fitting) {
        cycles[selectedCycle - 1].molecules.push({
            name:       m.name,
            smiles:     m.smiles,
            umap1:      null,
            umap2:      null,
            date_added: formatDate(),
        });
    }

    renderMolList();
    markUMAPStale();
    event.target.value = "";
    if (capWarning) alert(capWarning + ".");
}

// ── Load previously saved cycle ──────────────────────────────────────
async function handleSavedCycleLoad(event) {
    const upload = await readCsvUpload(event, {level: "rows", limit: MAX_CSV_ROWS});
    if (!upload) return;
    const {file, rows} = upload;

    // Case-insensitive header lookup
    const umap1Key = findCsvColumn(rows, "umap1");
    const umap2Key = findCsvColumn(rows, "umap2");
    const smiKey   = findCsvColumn(rows, "smiles");
    const nameKey  = findCsvColumn(rows, "name");
    const dateKey  = findCsvColumn(rows, "date_added");
    const seedKey  = findCsvColumn(rows, "seed");
    const cell     = (row, key) => key ? row[key] : undefined;
    // A seeded run's seed, kept as provenance; blank otherwise.
    const seedOf   = row => parseFiniteNumber(cell(row, seedKey)) ?? undefined;

    // Check if it has pre-calculated UMAP1/UMAP2
    const hasUMAP = umap1Key !== undefined;
    const loadedRecords = [];

    if (hasUMAP) {
        // Load instantly: coords already calculated
        // Every row with a SMILES is kept. A row saved without coordinates
        // (a molecule that was never embedded, or failed to embed) loads with
        // null coordinates and is simply un-embedded until the next
        // recalculation; it is not dropped.
        cycles[selectedCycle - 1].molecules = [];
        for (const row of rows) {
            const smiles = cell(row, smiKey) || "";
            if (smiles.trim() === "") continue;
            const umap1 = parseFiniteNumber(cell(row, umap1Key));
            const umap2 = parseFiniteNumber(cell(row, umap2Key));
            const hasCoords = umap1 !== null && umap2 !== null;
            loadedRecords.push({
                name:       cell(row, nameKey) || "Unknown",
                smiles,
                umap1:      hasCoords ? umap1 : null,
                umap2:      hasCoords ? umap2 : null,
                seed:       seedOf(row),
                date_added: cell(row, dateKey) || formatDate()
            });
        }
        // Saved coords are from a previous session: mark stale so user
        // knows a joint recalculation is needed for accurate positioning
        markUMAPStale();
    } else {
        // No UMAP coords: add to cycle and mark stale
        cycles[selectedCycle - 1].molecules = [];
        const rows2 = rows.filter(r => {
            const s = cell(r, smiKey) || "";
            return s.trim() !== "";
        });
        rows2.forEach((r, i) => {
            loadedRecords.push({
                name:       cell(r, nameKey) || `Molecule ${i + 1}`,
                smiles:     cell(r, smiKey) || "",
                umap1:      null,
                umap2:      null,
                seed:       seedOf(r),
                date_added: cell(r, dateKey) || formatDate(),
            });
        });
        markUMAPStale();
    }
    // The file replaces the cycle, and the upload was already cut to
    // MAX_CSV_ROWS, so this only bites if the two ever disagree.
    const {records: kept, warning: capWarning} =
        fitToUmapCycle(cycles[selectedCycle - 1], loadedRecords);
    cycles[selectedCycle - 1].molecules.push(...kept);

    // Update cycle name to filename
    const filename = file.name.replace(/\.csv$/i, "");
    cycles[selectedCycle - 1].name = filename;
    document.getElementById("cycle-name").value = filename;
    document.getElementById(`tab-${selectedCycle}`).textContent = filename;

    renderMolList();
    updatePlot();

    event.target.value = "";
    if (capWarning) alert(capWarning + ".");
}

async function loadDataset(key) {
    const myReq = ++umapReqSeq;   // claim a ticket for this request
    showBusyOverlay("Loading dataset…");
    try {
        const res = await fetch(
            `/dataset_umap/${key}?n_neighbors=${currentNeighbours()}`);
        if (myReq !== umapReqSeq) return;   // a newer request superseded this one: discard
        if (!res.ok) {
            const err = await res.json();
            // The layout was simply never precomputed for this dataset. Say
            // so and fall back to the default rather than leaving an empty
            // plot with no explanation.
            if (err.missing_variant) {
                availableNeighbours = err.available_n_neighbors
                                      || [UMAP_DEFAULT_NEIGHBOURS];
                const wanted = currentNeighbours();
                selectedNeighbours = UMAP_DEFAULT_NEIGHBOURS;
                renderLayoutModes();
                showLayoutNote(
                    `${neighbourLabel(wanted) || `n = ${wanted}`} is not ` +
                    `precomputed for this dataset; showing ` +
                    `${neighbourLabel(UMAP_DEFAULT_NEIGHBOURS)}.`);
                return loadDataset(key);
            }
            alert(err.error || "The background dataset could not be loaded. " +
                               "Choose another from the dataset menu.");
            return;
        }
        const data = await res.json();
        if (myReq !== umapReqSeq) return;   // re-check after the second await
        // Re-checked on every load: a different dataset has a different set
        // of precomputed layouts.
        availableNeighbours = data.available_n_neighbors
                              || [UMAP_DEFAULT_NEIGHBOURS];
        // The highlighted pill follows the layout that was served.
        if (Number.isFinite(data.n_neighbors)) selectedNeighbours = data.n_neighbors;
        renderLayoutModes();
        // A background-only view is exactly the layout that was served: no
        // fit ran, so there is nothing to clamp.
        activeLayoutLabel = neighbourLabel(data.n_neighbors);
        bgData = {
            umap1:  data.umap1,
            umap2:  data.umap2,
            smiles: data.smiles,
        };

        // If any cycles have molecules the background coords are now from
        // a non-joint embedding, so mark stale
        const anyCycleMolecules = cycles.some(c => c.molecules.length > 0);
        if (anyCycleMolecules) {
            markUMAPStale();
        } else {
            clearUMAPStale();
        }

        updatePlot();
    } catch(e) {
        console.error("Error loading dataset:", e);
        alert("Error loading UMAP data. Is the server running?");
    } finally {
        hideBusyOverlay();
    }
}

// ── Update plot ──────────────────────────────────────────────────────
function updatePlot() {
    saveCycleUIToState();

    const font       = val("font-family");
    const titleSize  = parseInt(val("title-size"));
    const baseTitle  = checked("show-title") ? val("title-text") : "";
    // The layout is part of what the plot is, not decoration: two layouts of
    // the same molecules look different and are not interchangeable. It rides
    // on the title so it survives into an exported image.
    const titleText  = baseTitle && activeLayoutLabel
        ? `${baseTitle} - ${activeLayoutLabel}`
        : baseTitle;
    const axisSize   = parseInt(val("axis-size"));
    const legendSize = parseInt(val("legend-size"));
    const tickSize   = parseInt(val("tick-size"));

    const titleX     = parseFloat(val("title-x"));
    const titleY     = parseFloat(val("title-y"));

    const showAxisLabels = checked("show-axis-labels");
    const showLegend     = checked("show-legend");
    const showCycleN     = checked("show-cycle-n");
    const showTicks      = checked("show-ticks");
    const showGridlines  = checked("show-gridlines");

    const traces      = [];
    const annotations = [];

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
    if (checked("show-bca") && bgData.umap1 && bgData.umap1.length > 0) {
        const bcaColour = val("bca-colour");
        const bcaAlpha  = parseFloat(val("bca-alpha"));
        const bcaSize   = parseFloat(val("bca-size"));

        traces.push({
            x: bgData.umap1,
            y: bgData.umap2,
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

        // Un-embedded molecules (null coordinates) stay in the arrays so that
        // customdata's molIdx keeps matching the cycle; Plotly skips null x/y.
        const isEmbedded = m => Number.isFinite(m.umap1) && Number.isFinite(m.umap2);
        const nEmbedded  = c.molecules.filter(isEmbedded).length;
        const countText  = nEmbedded === c.molecules.length
            ? `n=${c.molecules.length}`
            : `n=${nEmbedded} of ${c.molecules.length}`;

        traces.push({
            x: c.molecules.map(m => m.umap1),
            y: c.molecules.map(m => m.umap2),
            mode: "markers",
            type: "scatter",
            name: cyclePlotLabel(plotlyPlainText(c.name), countText, showCycleN),
            text: c.molecules.map(m =>
                (isEmbedded(m)
                    ? `UMAP1: ${m.umap1}<br>` +
                      `UMAP2: ${m.umap2}<br>`
                    : `Not embedded<br>`) +
                `SMILES: ${m.smiles}`
            ),
            hovertemplate: "%{text}<extra></extra>",
            marker: {
                color: hexToRgba(c.colour, c.alpha),
                size: c.size,
                line: { width: 0 }
            },
            // Identity travels with the point: which cycle, which molecule in
            // it, and the SMILES. Two molecules at the same coordinates are
            // therefore still distinguishable on click.
            customdata: c.molecules.map((m, idx) => ({
                cycleIdx: i, molIdx: idx, smiles: m.smiles,
            })),
        });
    }

    // Axis lines. The axes autorange, so the "zero" lines are added once
    // Plotly has chosen the range (addAutorangedZeroLines, below).
    // The margins follow the font sizes and label offsets. The floor is the
    // old fixed margin: b:75 with #xlabel-y -0.09 keeps the x-axis label
    // inside the plot, clear of the tick labels, at both fitted sizes
    // (1366x768, 1920x1080), at the page's default sizes and offsets, which
    // are the reference. At those the margins are exactly the floor; larger
    // fonts, or a label pushed further out, grow them so nothing is clipped.
    // The label offsets are fixed in pixels (axisLabelOffsets), so the
    // margins do not depend on the plot's size.
    const plotW         = parseInt(val("plot-width"));
    const plotH         = parseInt(val("plot-height"));
    const xlabelY       = parseFloat(val("xlabel-y"));
    const marginOpts    = {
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
    const legendPos     = val("legend-position");
    const plainMargin   = plotMargins(marginOpts);
    const legendExtra   = legendRoom({
        show: showLegend, position: legendPos,
        size: legendSize, referenceSize: 18,
        names: traces.map(t => t.name),
        textWidth: (text, size) => measureTextWidth(text, size, font),
        paperWidth: plotW - plainMargin.l - plainMargin.r,
    });
    const margin        = plotMargins({...marginOpts, legendRoom: legendExtra});
    const figW          = plotW + legendExtra.r;
    const figH          = plotH + legendExtra.b;
    const axisLineOpts  = readAxisLineControls();
    const axisLines     = axisLineLayout({
        ...axisLineOpts,
        plotWidth:  figW - margin.l - margin.r,
        plotHeight: figH - margin.t - margin.b,
    });

    // Layout
    Plotly.react("umap-plot", traces, {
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
            showgrid: showGridlines,
            gridcolor: "#e0e0e0",
            zeroline: false,
            tickfont: { size: tickSize, family: font },
            showticklabels: showTicks,
            ...axisLines.xaxis
        },
        yaxis: {
            showgrid: showGridlines,
            gridcolor: "#e0e0e0",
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
        annotations: clickAnnotation
            ? [...annotations, clickAnnotation]
            : annotations,
        shapes: [],
        margin,
        width:  figW,
        height: figH
    }, { responsive: true }).then(gd => addAutorangedZeroLines(gd, axisLineOpts, []));
}

// ── Export plot ──────────────────────────────────────────
// All three formats go through the shared helpers in plot-export.js,
// which take the plot's element id and a filename. Keeping the id in
// one place per page is the point: the UMAP page's PDF export used to
// name "pmi-plot" here, an element that exists only on the PMI page.
const PLOT_ID       = "umap-plot";
const PLOT_FILENAME = "umap_plot";

// ── Click handler for points ─────────────────────────────────────────
let clickAnnotation  = null;
let clickedCycleIdx  = -1;
let clickedMolIdx    = -1;
let clickedSmiles    = "";

// plot-click.js owns the click handler and panel; this page supplies its axes,
// the Tanimoto anchor button, and the stale mark after a delete.
configurePlotClick({
    xField: "umap1", yField: "umap2",
    xLabel: "UMAP1", yLabel: "UMAP2",
    formatCoord: (v) => v.toFixed(3),
    arrowOffset: () => ({ ax: 60, ay: -40 }),
    extraButtons: (smiles) => [elem("button", {
        className: "btn anchor-btn",
        text: "🎯 Set as Tanimoto anchor",
        on: {click: () => setAnchor(smiles)},
    })],
    afterDelete: () => {
        const anyCycleMolecules = cycles.some(c => c.molecules.length > 0);
        if (anyCycleMolecules) {
            markUMAPStale();
        } else {
            clearUMAPStale();
        }
    },
});

// ── Tanimoto similarity strip ─────────────────────────────────────────
let anchorSmiles       = null;
let stripClickAttached = false;
// Per strip trace, per point: the main-plot identity it was drawn from.
let stripPointIds      = [];

function setAnchor(smiles) {
    if (!smiles) return;
    anchorSmiles = smiles;
    document.getElementById("tanimoto-strip-wrap").style.display = "block";
    setStatus("Anchor set: computing Tanimoto similarities…", "ok");
    updateTanimotoStrip().then(rendered => {
        // The plot fills the panel, so the strip sits below the fold. Bring
        // it into view once it has rendered for this anchor, only here,
        // not on Refresh or the update after a recalculation, which call
        // updateTanimotoStrip() directly.
        if (rendered && anchorSmiles === smiles) {
            document.getElementById("tanimoto-strip-wrap")
                .scrollIntoView({ behavior: "smooth", block: "nearest" });
        }
    });
}

function clearAnchor() {
    anchorSmiles = null;
    document.getElementById("tanimoto-strip-wrap").style.display = "none";
    try { Plotly.purge("tanimoto-strip"); } catch (e) {}
}

// Gather every molecule currently drawn on the UMAP, grouped exactly as the
// UMAP traces are (background + each shown cycle) so colours/legend match.
function collectPlottedGroups() {
    const groups = [];

    if (checked("show-bca") && bgData.smiles && bgData.smiles.length > 0) {
        const dname = val("dataset-name");
        groups.push({
            name:   dname,
            colour: val("bca-colour"),
            alpha:  parseFloat(val("bca-alpha")),
            size:   parseFloat(val("bca-size")),
            smiles: bgData.smiles.slice(),
            names:  bgData.smiles.map((s, i) => `${dname} #${i + 1}`),
            // The main-plot point each strip point stands for. bgData itself
            // is kept so a strip drawn against an older dataset is caught.
            ids:    bgData.smiles.map((s, i) => ({
                bg: bgData, bgIdx: i, cycleIdx: -1, molIdx: -1, smiles: s,
            }))
        });
    }

    for (let i = 0; i < 4; i++) {
        const c = cycles[i];
        if (!c.show || c.molecules.length === 0) continue;
        groups.push({
            name:   cyclePlotLabel(plotlyPlainText(c.name),
                                   `n=${c.molecules.length}`,
                                   checked("show-cycle-n")),
            colour: c.colour,
            alpha:  c.alpha,
            size:   c.size,
            smiles: c.molecules.map(m => m.smiles),
            names:  c.molecules.map((m, j) => `${plotlyPlainText(c.name)} #${j + 1}`),
            // The molecule object itself, not just its index or SMILES: the
            // same SMILES can sit in a cycle twice, and a delete shifts indices.
            ids:    c.molecules.map((m, j) => ({
                molecule: m, cycleIdx: i, molIdx: j, smiles: m.smiles,
            }))
        });
    }
    return groups;
}

async function updateTanimotoStrip() {
    if (!anchorSmiles) return;

    const groups = collectPlottedGroups();
    const allSmiles = [];
    groups.forEach(g => g.smiles.forEach(s => allSmiles.push(s)));

    if (allSmiles.length === 0) {
        setStatus("No molecules plotted to compare against the anchor", "error");
        return false;
    }

    // Nested inside calculateJointUMAP()'s overlay this only changes the
    // message; the depth counter keeps it one continuous overlay.
    showBusyOverlay(`Computing Tanimoto similarity for ${allSmiles.length} molecules…`);
    try {
        return await renderTanimotoStrip(groups, allSmiles);
    } finally {
        hideBusyOverlay();
    }
}

// Fetch the similarities and draw the strip. Returns true once it is drawn.
async function renderTanimotoStrip(groups, allSmiles) {
    let sims;
    try {
        const res = await fetch("/tanimoto_to_anchor", {
            method:  "POST",
            headers: { "Content-Type": "application/json" },
            body:    JSON.stringify({ anchor_smiles: anchorSmiles, smiles_list: allSmiles })
        });
        if (!res.ok) {
            let detail = "";
            try { detail = (await res.json()).error || ""; } catch (e) {}
            setStatus("Tanimoto error: " + (detail || res.status), "error");
            return false;
        }
        sims = (await res.json()).similarity;
    } catch (e) {
        setStatus("Tanimoto request failed: " + e.message, "error");
        return false;
    }

    // Split the flat similarity array back into the per-group traces.
    const traces = [];
    const traceIds = [];
    let offset = 0;
    for (const g of groups) {
        const xs = [], ys = [], cd = [], txt = [], ids = [];
        for (let k = 0; k < g.smiles.length; k++) {
            const sim = sims[offset + k];
            if (sim === null || sim === undefined) continue;
            xs.push(sim);
            ys.push(0.15 + Math.random() * 0.7);          // cosmetic jitter only
            cd.push(g.smiles[k]);
            ids.push(g.ids[k]);
            txt.push(`${g.names[k]}<br>Tanimoto: ${sim.toFixed(3)}<br>${g.smiles[k]}`);
        }
        offset += g.smiles.length;
        if (xs.length === 0) continue;
        traceIds.push(ids);
        traces.push({
            x: xs, y: ys,
            mode: "markers", type: "scatter",
            name: g.name,
            text: txt,
            customdata: cd,
            hovertemplate: "%{text}<extra></extra>",
            marker: { color: hexToRgba(g.colour, g.alpha), size: g.size, line: { width: 0 } }
        });
    }

    Plotly.react("tanimoto-strip", traces, {
        paper_bgcolor: val("paper-bg"),
        plot_bgcolor:  val("plot-bg"),
        font: { family: val("font-family") },
        xaxis: {
            range: [-0.02, 1.02],
            dtick: 0.25,
            title: { text: "Tanimoto similarity to anchor", font: { size: parseInt(val("axis-size")) } },
            zeroline: false,
            tickfont: { size: parseInt(val("tick-size")) }
        },
        yaxis: { range: [0, 1], showticklabels: false, showgrid: false, zeroline: false },
        showlegend: false,
        shapes: [{
            type: "line", x0: 1, x1: 1, y0: 0, y1: 1,
            line: { color: "#5c5b5b", width: 1, dash: "dot" }
        }],
        annotations: [{
            x: 1, y: 1.02, xref: "x", yref: "paper",
            text: "anchor", showarrow: false, xanchor: "right",
            font: { size: 11, family: val("font-family") }
        }],
        margin: { l: 20, r: 20, t: 20, b: 50 },
        height: 200
    }, { responsive: true });
    stripPointIds = traceIds;
    showStripMessage("");

    if (!stripClickAttached) {
        document.getElementById("tanimoto-strip").on("plotly_click", handleStripClick);
        stripClickAttached = true;
    }

    const nShown = traces.reduce((a, t) => a + t.x.length, 0);
    setStatus(`Tanimoto strip updated: ${nShown} molecule(s) scored against the anchor`, "ok");
    return true;
}

// A strip click selects the molecule as a click on the main plot would; only
// the click panel's "Set as Tanimoto anchor" button moves the anchor.
function handleStripClick(data) {
    if (!data.points || data.points.length === 0) return;
    const sp    = data.points[0];
    const ids   = stripPointIds[sp.curveNumber];
    const id    = ids ? ids[pointIndexOf(sp)] : null;
    const point = mainPlotPointFor(id);
    if (point === "not-embedded") {
        clearClickAnnotation();
        showStripMessage("That molecule is not on the UMAP plot yet. Press Recalculate UMAP.");
        return;
    }
    if (!point) {
        clearClickAnnotation();
        showStripMessage("The UMAP plot has changed since the strip was drawn. Press Refresh to update the strip.");
        return;
    }
    showStripMessage("");
    handlePlotClick({ points: [point] });
}

// The page has no #status line, so setStatus() alone would not be seen; the
// message goes on the strip too. An empty message hides it.
function showStripMessage(msg) {
    const el = document.getElementById("tanimoto-strip-msg");
    el.textContent = msg;
    el.hidden      = !msg;
    if (msg) setStatus(msg, "error");
}

// The main plot's own point for a strip point's identity, in the shape Plotly
// hands handlePlotClick, or null when the identity no longer resolves. It is
// read off the live figure, so a plot redrawn since the strip cannot be
// matched to the wrong molecule: the molecule (or background dataset) must be
// the same object and the point's customdata must agree with it.
function mainPlotPointFor(id) {
    if (!id) return null;
    const gd = document.getElementById("umap-plot");
    if (!gd || !Array.isArray(gd.data)) return null;

    let cycleIdx = -1, molIdx = -1, p;
    if (id.molecule) {
        const c = cycles[id.cycleIdx];
        molIdx = c ? c.molecules.indexOf(id.molecule) : -1;
        if (molIdx < 0) return null;
        cycleIdx = id.cycleIdx;
        p = molIdx;
    } else {
        if (id.bg !== bgData) return null;
        p = id.bgIdx;
    }

    for (let curve = 0; curve < gd.data.length; curve++) {
        const t  = gd.data[curve];
        const cd = Array.isArray(t.customdata) ? t.customdata[p] : null;
        if (!cd || cd.cycleIdx !== cycleIdx || cd.molIdx !== molIdx ||
            cd.smiles !== id.smiles) continue;
        const x = t.x[p], y = t.y[p];
        if (!Number.isFinite(x) || !Number.isFinite(y)) return "not-embedded";
        return { x, y, customdata: cd, curveNumber: curve, pointNumber: p, data: t };
    }
    return null;
}

// ── R Group Enumeration ──────────────────────────────────────────────
let scaffoldSmiles = null;
let rGroupSelections = {
    1: { source: "building_blocks", groups: {}, modes: {}, excludeFg: [] },
    2: { source: "building_blocks", groups: {}, modes: {}, excludeFg: [] },
    3: { source: "building_blocks", groups: {}, modes: {}, excludeFg: [] }
};

// ── Initialise ───────────────────────────────────────────────────────
// ── Layout toggle ────────────────────────────────────────────────────
// Which n_neighbors the plot uses. The background-only view switches to the
// matching precomputed file; a view with cycle molecules has to refit, since
// the joint embedding is one fit_transform over background and cycle
// molecules together and cannot be assembled from two separate layouts.
let selectedNeighbours = UMAP_DEFAULT_NEIGHBOURS;

// How the current plot's layout should be described. A background-only view
// is simply the selected layout; a fit reports what it actually used, which
// can be clamped below the request.
let activeLayoutLabel = null;

// Which layouts the current dataset actually has on disk, from the last
// /dataset_umap response. Empty until the first load; the default is always
// assumed available because {stem}_umap.csv is the dataset.
let availableNeighbours = [UMAP_DEFAULT_NEIGHBOURS];

/** The neighbourhood size to send with the next request. */
function currentNeighbours() {
    return selectedNeighbours;
}

function showLayoutNote(text) {
    const host = document.getElementById("layout-note");
    if (!host) return;
    clearNode(host);
    if (!text) return;
    // A warning must never sit unseen inside a closed card.
    const card = document.getElementById("layout-card");
    if (card) card.open = true;
    host.appendChild(elem("p", {
        text,
        style: {fontSize: "11px", color: "#b9770e", background: "#fef5e7",
                border: "1px solid #f5cba7", borderRadius: "4px",
                padding: "6px 8px", margin: "6px 0 0 0"},
    }));
}

function renderLayoutModes() {
    const host = document.getElementById("layout-modes");
    if (!host) return;
    clearNode(host);

    for (const mode of UMAP_NEIGHBOUR_MODES) {
        // A layout with no precomputed file cannot be shown behind cycle
        // molecules either: the joint fit needs the background coordinates
        // to come from the same layout.
        const available = availableNeighbours.includes(mode.value);
        const selected  = mode.value === selectedNeighbours;
        const classes   = ["lib-tag"];
        if (selected)   classes.push("selected");

        host.appendChild(elem("span", {
            className: classes.join(" "),
            text:  mode.label,
            title: available ? mode.tooltip : "Not precomputed for this dataset",
            style: available ? {} : {opacity: "0.4", cursor: "not-allowed"},
            attrs: {role: "button", "aria-pressed": String(selected),
                    "aria-disabled": String(!available)},
            on: {click: () => {
                // Locked while a fit or load is running, before any state
                // changes, so the pill cannot drift from the plot.
                if (isBusy()) return;
                if (!available || selected) return;
                const previous = selectedNeighbours;
                selectedNeighbours = mode.value;
                showLayoutNote("");
                renderLayoutModes();
                applyLayoutChange(previous);
            }},
        }));
    }

    // Keep the choice readable while the card is closed.
    const summary = document.getElementById("layout-summary");
    if (summary) summary.textContent = neighbourLabel(currentNeighbours()) || "";
}

/**
 * React to the user picking a different layout.
 *
 * With cycle molecules plotted the fit has to be re-run: the plot is a joint
 * embedding, not a background the cycles are drawn over. The fit and the
 * background load both hold the full-page busy overlay while they run, and
 * the pills ignore clicks while isBusy(), so a second layout change cannot
 * start before the first has finished; the early return here is a second
 * line of defence. `previousNeighbours` is the layout before the click: a
 * refit that fails restores it, so the highlighted pill always matches the
 * plot.
 */
function applyLayoutChange(previousNeighbours) {
    if (isBusy()) return;
    const anyCycleMolecules = cycles.some(c => c.molecules.length > 0);
    if (!anyCycleMolecules) {
        loadDataset(currentDataset);
        return;
    }
    calculateJointUMAP(previousNeighbours);
}

async function init() {
    // Only the info text varies by deployment profile on this page; reading
    // /app_config here also keeps every tool page on the same startup.
    loadAppConfig().then((config) => {
        appConfig = config;
        configureActionInfo({profile: config.profile});
    });
    renderLayoutModes();
    clearUMAPStale();
    // Size the plot to its panel once, before the first render. Not on
    // window resize: after load the sliders are the user's. The stale banner
    // sits above the plot, so its height is reserved if it is showing; the
    // Tanimoto strip is hidden at load and is not. Guarded so a sizing
    // failure (e.g. a stale cached ui-utils.js without the helper) leaves the
    // slider defaults and never blocks the first render.
    try {
        const banner = document.getElementById("stale-banner");
        fitPlotSlidersToPanel(document.querySelector(".plot-panel"),
                              "plot-width", "plot-height",
                              banner && banner.offsetParent !== null ? banner.offsetHeight : 0);
    } catch (err) {
        console.warn("Could not fit the plot to its panel; using slider defaults.", err);
    }
    await populateDatasetOptions();
    await loadDataset(currentDataset);
    selectCycle(1);

    // Attach click handler
    document.getElementById("umap-plot").on("plotly_click", handlePlotClick);

    // Click on empty plot area clears annotation
    document.getElementById("umap-plot").on("plotly_clickannotation", clearClickAnnotation);
    document.getElementById("umap-plot").on("plotly_doubleclick", clearClickAnnotation);
}

document.addEventListener("DOMContentLoaded", init);
