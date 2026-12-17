/*
 * enumeration.js: the R-group enumeration modal.
 *
 * Shared by pmi, umap and properties: opening and closing the modal, the
 * library pickers (loadLibrariesForRGroup and the three renderers),
 * updateProductCount, and running and cancelling an enumeration.
 *
 * Loaded by pmi.html, umap.html and properties.html in <head>, directly
 * before structure-gallery.js. It has no load-time dependencies: nothing here runs until a page
 * calls in, and all three pages call every function.
 *
 * Each page calls configureEnumeration() once, from its page script:
 *
 *   configureEnumeration({
 *       maxProducts:     500,          // #num-products max
 *       defaultProducts: 500,          // #num-products starting value
 *       endpoint:        "/enumerate", // where runEnumeration posts
 *       buildPayload:    (rGroups, numProducts) => ({...}),
 *       onResults:       (data) => "✅ Added ...",
 *       afterRun:        () => updatePlot(),
 *       progressNote:    (msg) => "",
 *   });
 *
 *   - maxProducts: the product slider's maximum. Default null, which leaves
 *     the markup's max alone. pmi 200 (the web MAX_PMI_PRODUCTS; the page
 *     resizes the slider to the server's cap from /app_config once read),
 *     umap 1000, properties 1000.
 *   - defaultProducts: the slider's starting value. Default null, which leaves
 *     the markup's value alone. pmi 200 (then min(500, cap)), umap 500,
 *     properties 200.
 *   - endpoint: the streaming route runEnumeration posts to. Required; no
 *     default. pmi /enumerate, umap /enumerate_umap, properties
 *     /enumerate_props. All three stream the same NDJSON frames.
 *   - buildPayload(rGroups, numProducts): the request body. The default
 *     sends scaffold_smiles (the page's scaffoldSmiles), r_groups and
 *     max_products; pmi adds num_confs and aggregate. runEnumeration adds
 *     `seed` to whatever it returns: null for Random, the typed seed for
 *     Seeded (the Sampling row, below).
 *   - onResults(data, run): called with the complete frame of a successful
 *     run, after the bar finishes, and run = {seed}, the seed the run sent.
 *     It adds data.results to the current cycle in the page's own record
 *     shape and returns the status text to show; runEnumeration appends
 *     "Random" or "Seeded (n)". Required; no default.
 *   - afterRun(): called last, after renderMolList(). pmi updatePlot, umap
 *     markUMAPStale, properties updatePlots. Default does nothing.
 *   - progressNote(msg): text appended to the progress label for each
 *     progress frame, after "n / target molecules". Default "", which
 *     leaves the label as it was; properties reports the products its
 *     property ranges discarded.
 *
 * The values are each page's own. The modal's markup is the same on every
 * page, so it carries pmi's max, value and label (500, 500, "500"), and
 * configureEnumeration supplies the page's own, label included. The server's MAX_PMI_PRODUCTS and MAX_PRODUCTS are the real limits
 * and are not read from here.
 *
 * Dependencies, resolved at call time:
 *   - openEnumeration shows #enum-modal, hides #enum-close-btn and calls
 *     loadLibrariesForRGroup.
 *   - extractScaffold calls captureKetcherScaffold from ketcher.js, writes the
 *     page's scaffoldSmiles and calls updateProductCount.
 *   - startProgressBar and finishProgressBar use only #enum-progress-wrap,
 *     #enum-progress-bar and #enum-progress-label. finishProgressBar's two
 *     colours (#27ae60 when done, #2980b9 on reset) are the same on every
 *     page, so they are not a page colour.
 *   - The pickers and updateProductCount read and write the page's
 *     rGroupSelections, and use the modal's element ids: r{N}-source,
 *     r{N}-content, r{N}-count, use-r{N}, num-products, num-products-val and
 *     enum-combo-count. loadLibrariesForRGroup fetches
 *     /fragment_libraries/{source}. They build DOM with safe-dom.js (elem,
 *     clearNode, replaceChildren), and updateProductCount calls
 *     refreshFgKeptCount from fg-filters.js.
 *   - runEnumeration reads the page's scaffoldSmiles and rGroupSelections,
 *     the use-r{N} and r{N}-source controls and #num-products, calls
 *     fgPayload from fg-filters.js, drives #enum-status, #enum-close-btn and
 *     the progress bar, and calls renderMolList from cycles.js. Each run
 *     keeps its own AbortController; enumerationController, declared here,
 *     is the one in flight.
 *   - cancelEnumeration and closeEnumeration abort and clear
 *     enumerationController; closeEnumeration also hides #enum-modal.
 *   - configureEnumeration writes #num-products' max and value, then
 *     #num-products-val's text from the slider's value.
 *
 *   - setEnumSampling and validateEnumSeed drive the Sampling row:
 *     #enum-sampling-random, #enum-sampling-seeded, #enum-seed-wrap and
 *     #enum-seed. runEnumeration reads the seed through
 *     currentEnumSampling.
 *
 * Pure helpers, also exported for use in Node:
 *   - selectedFragmentCount(selection, sourceKey)
 *   - productCombos(counts, numProducts)
 *   - parseEnumSeed(text), enumSamplingLabel(seed)
 */

const enumerationConfig = {
    maxProducts: null,
    defaultProducts: null,
    endpoint: null,
    buildPayload: (rGroups, numProducts) => ({
        scaffold_smiles: scaffoldSmiles,
        r_groups:        rGroups,
        max_products:    numProducts
    }),
    onResults: null,
    afterRun: () => {},
    progressNote: () => "",
};

function configureEnumeration(config) {
    Object.assign(enumerationConfig, config || {});

    // Max before value, so a starting value above the old max is not
    // clamped. defaultValue sets the value attribute, exactly as the markup
    // does: a slider the browser has restored to the user's last setting
    // keeps that setting.
    const slider = document.getElementById("num-products");
    if (enumerationConfig.maxProducts !== null) {
        slider.max = String(enumerationConfig.maxProducts);
    }
    if (enumerationConfig.defaultProducts !== null) {
        slider.defaultValue = String(enumerationConfig.defaultProducts);
    }
    // The shared markup's label is pmi's; show this page's value instead.
    document.getElementById("num-products-val").textContent = slider.value;
}

// ── Open ──────────────────────────────────────────────────────────────
function openEnumeration() {
    document.getElementById("enum-modal").style.display = "flex";
    document.getElementById("enum-close-btn").style.display = "none";
    loadLibrariesForRGroup(1);
    loadLibrariesForRGroup(2);
    loadLibrariesForRGroup(3);
}

// ketcher.js runs the capture; this says where the scaffold goes.
async function extractScaffold() {
    captureKetcherScaffold((smiles) => {
        scaffoldSmiles = smiles;
        document.getElementById("scaffold-display").textContent = smiles;
        updateProductCount();
    });
}

// ── Progress Bar ────────────────────────────────────────────────
function startProgressBar() {
    document.getElementById("enum-progress-wrap").style.display = "block";
    document.getElementById("enum-progress-bar").style.width    = "0%";
    document.getElementById("enum-progress-label").textContent  = "Starting...";
}

function finishProgressBar(successful, failed) {
    const bar = document.getElementById("enum-progress-bar");
    bar.style.width      = "100%";
    bar.style.background = "#27ae60";
    document.getElementById("enum-progress-label").textContent =
        `✅ Done: ${successful} succeeded, ${failed} failed`;
    setTimeout(() => {
        document.getElementById("enum-progress-wrap").style.display = "none";
        bar.style.width      = "0%";
        bar.style.background = "#2980b9";
    }, 3000);
}

// ── Run and close ─────────────────────────────────────────────────────
// The run in flight, if any. runEnumeration aborts it before starting
// another; cancelEnumeration and closeEnumeration abort it.
let enumerationController = null;

function closeEnumeration() {
    if (enumerationController) {
        enumerationController.abort();   // stop the server-side work
        enumerationController = null;
    }
    document.getElementById("enum-modal").style.display = "none";
}

async function runEnumeration() {
    if (!scaffoldSmiles) {
        alert("Please draw a scaffold first");
        return;
    }

    const useR1 = document.getElementById("use-r1").checked;
    const useR2 = document.getElementById("use-r2").checked;
    const useR3 = document.getElementById("use-r3").checked;

    if (!useR1 && !useR2 && !useR3) {
        alert("Please select at least one R group");
        return;
    }

    // Show loading status
    document.getElementById("enum-status").textContent =
        "Loading fragment libraries...";

    const rGroups = [];

    // Build R groups with fetched fragments
    for (const rNum of [1, 2, 3]) {
        const useR = document.getElementById(`use-r${rNum}`).checked;
        if (!useR) continue;

        const sourceKey = document.getElementById(`r${rNum}-source`).value;
        const selection = rGroupSelections[rNum];

        const libraryKeys = [];

        if (sourceKey === "building_blocks") {
            // Collect selected mode keys (just the keys, not the objects)
            for (const modeKey in selection.modes) {
                libraryKeys.push(modeKey);  // Push the key itself, not the value
            }
        } else {
            // Collect selected group names
            libraryKeys.push(...Object.keys(selection.groups));
        }

        if (libraryKeys.length === 0) continue;

        rGroups.push({
            position: rNum,
            source: sourceKey,
            libraries: libraryKeys,
            exclude_fg: fgPayload(rGroupSelections, rNum)
        });
    }

    if (rGroups.length === 0) {
        alert("Please select at least one fragment library");
        return;
    }

    const numProducts = parseInt(document.getElementById("num-products").value);

    // Random sends seed null, the server's unseeded default. Seeded sends
    // the typed seed, which must be a whole number in range: an invalid one
    // stops the run here rather than being rounded into a different seed.
    const sampling = currentEnumSampling();
    if (!sampling.ok) {
        document.getElementById("enum-status").textContent =
            `Seed must be a whole number from 0 to ${ENUM_SEED_MAX}.`;
        return;
    }
    const seed = sampling.seed;

    document.getElementById("enum-status").textContent =
        "Enumerating products...";
    startProgressBar();

    // A run still in flight is aborted first: only one run listens at a
    // time, and Cancel always reaches the run that does.
    if (enumerationController) enumerationController.abort();
    const controller = new AbortController();
    enumerationController = controller;

    try {
        const res = await fetch(enumerationConfig.endpoint, {
            method:  "POST",
            headers: { "Content-Type": "application/json" },
            signal:  controller.signal,
            body:    JSON.stringify({
                ...enumerationConfig.buildPayload(rGroups, numProducts),
                seed,
            })
        });

        if (!res.ok) {
            // The body's `error` (the app's own errors), else FastAPI's
            // `detail`: a 422 validation body carries only that.
            let detail = "";
            try {
                const body = await res.json();
                detail = body.error
                    || (typeof body.detail === "string" ? body.detail
                        : body.detail != null ? JSON.stringify(body.detail) : "");
            } catch (e) {
                if (e.name === "AbortError") throw e;   // cancelled: the catch says so
            }
            document.getElementById("enum-progress-wrap").style.display = "none";
            document.getElementById("enum-status").textContent =
                "Error: " + (detail || `server returned ${res.status}`);
            return;
        }

        const reader  = res.body.getReader();
        const decoder = new TextDecoder();
        let   buffer  = "";
        let   data    = null;

        read: while (true) {
            const { done, value } = await reader.read();
            if (done) break;
            buffer += decoder.decode(value, { stream: true });
            const lines = buffer.split("\n");
            buffer = lines.pop();

            for (const line of lines) {
                if (!line.trim()) continue;
                let msg;
                try {
                    msg = JSON.parse(line);
                } catch (err) {
                    console.warn("Skipping unparseable stream line:", line);
                    continue;
                }

                if (msg.type === "progress") {
                    const pct = (msg.successful / msg.target) * 100;
                    document.getElementById("enum-progress-bar").style.width = pct + "%";
                    const note = enumerationConfig.progressNote(msg);
                    document.getElementById("enum-progress-label").textContent =
                        `${msg.successful} / ${msg.target} molecules` +
                        (note ? ` · ${note}` : "");

                } else if (msg.type === "complete") {
                    data = msg;
                } else if (msg.type === "error") {
                    // Terminal heavy-pool frame (busy or timed out), carrying
                    // its message in `error`; shown below. Nothing after it
                    // is read.
                    data = msg;
                    reader.cancel().catch(() => {});
                    break read;
                }
            }
        }

        // A cancel throws AbortError, so a stream that ends without a
        // complete or error frame was cut off server-side.
        if (!data) {
            document.getElementById("enum-progress-wrap").style.display = "none";
            document.getElementById("enum-status").textContent =
                "Enumeration ended unexpectedly: no result was returned. " +
                "Check the server console and try again.";
            return;
        }

        // An error frame, or a complete frame that reports an error.
        if (data.error) {
            document.getElementById("enum-progress-wrap").style.display = "none";
            document.getElementById("enum-status").textContent = "Error: " + data.error;
            return;
        }

        finishProgressBar(data.successful, data.failed);

        // The page adds the products to its cycle and says what it added;
        // the run's seed (null for Random) is passed for its provenance, and
        // the status says how the products were sampled.
        document.getElementById("enum-status").textContent =
            `${enumerationConfig.onResults(data, {seed})} · ` +
            enumSamplingLabel(seed);
        document.getElementById("enum-close-btn").style.display = "block";

        renderMolList();
        enumerationConfig.afterRun();

    } catch(e) {
        // Replaced by a newer run, which now owns the status and the bar.
        if (enumerationController && enumerationController !== controller) return;
        document.getElementById("enum-progress-wrap").style.display = "none";
        document.getElementById("enum-status").textContent =
            e.name === "AbortError"
                ? "⛔ Enumeration cancelled"
                : "Connection error: " + e.message;
    } finally {
        if (enumerationController === controller) enumerationController = null;
    }
}

// ── Cancel ────────────────────────────────────────────────────────────
function cancelEnumeration() {
    // Abort the in-flight enumeration request but leave the modal open.
    // runEnumeration() above handles the AbortError in its catch
    // block: it hides the progress bar and says the run was cancelled.
    // runEnumeration also clears its own controller in its finally, if it
    // is still the current one; clearing it here first changes nothing
    // there.
    if (enumerationController) {
        enumerationController.abort();
        enumerationController = null;
    }
}

// ── Library pickers ───────────────────────────────────────────────────
async function loadLibrariesForRGroup(rNum) {
    const sourceKey = document.getElementById(`r${rNum}-source`).value;
    const container = document.getElementById(`r${rNum}-content`);

    replaceChildren(container, elem("div", {className: "loading-text", text: "Loading..."}));

    try {
        const res = await fetch(`/fragment_libraries/${sourceKey}`);
        const data = await res.json();

        if (data.type === "grouped") {
            // Building blocks - two-level selection
            renderBuildingBlockSelector(rNum, data.groups);
        } else {
            // Functional groups - flat list
            renderFunctionalGroupSelector(rNum, data.libraries);
        }

        updateProductCount();

    } catch(e) {
        replaceChildren(container, elem("div", {
            className: "loading-text loading-error", text: "Error loading libraries",
        }));
        console.error(e);
    }
}

function renderBuildingBlockSelector(rNum, groups) {
    const container = document.getElementById(`r${rNum}-content`);

    // Store for this R group
    if (!rGroupSelections[rNum].groups) rGroupSelections[rNum].groups = {};
    if (!rGroupSelections[rNum].modes) rGroupSelections[rNum].modes = {};
    if (!rGroupSelections[rNum].selectedGroups) rGroupSelections[rNum].selectedGroups = new Set();

    // Create group selector
    const groupContainer = document.createElement("div");
    groupContainer.className = "bb-groups-container";
    groupContainer.appendChild(elem("div", {
        className: "bb-groups-intro", text: "Select building block types (multiple allowed):",
    }));

    const groupNames = Object.keys(groups).sort();
    groupNames.forEach(groupName => {
        const tag = document.createElement("span");
        tag.className = "bb-group-tag";
        tag.textContent = groupName;
        tag.dataset.group = groupName;
        tag.dataset.r = rNum;

        tag.addEventListener("click", () => {
            // Toggle selection
            const wasSelected = tag.classList.contains("selected");

            if (!wasSelected) {
                // Select this group
                tag.classList.add("selected");
                rGroupSelections[rNum].selectedGroups.add(groupName);
                renderBuildingBlockModes(rNum, groups);
            } else {
                // Deselect this group
                tag.classList.remove("selected");
                rGroupSelections[rNum].selectedGroups.delete(groupName);

                // Remove all modes for this group
                const modesToDelete = [];
                for (const key in rGroupSelections[rNum].modes) {
                    if (key.startsWith(groupName + "::")) {
                        modesToDelete.push(key);
                    }
                }
                modesToDelete.forEach(key => delete rGroupSelections[rNum].modes[key]);

                renderBuildingBlockModes(rNum, groups);
            }

            updateProductCount();
        });

        groupContainer.appendChild(tag);
    });

    clearNode(container);
    container.appendChild(groupContainer);

    // Render modes for any already selected groups
    if (rGroupSelections[rNum].selectedGroups.size > 0) {
        renderBuildingBlockModes(rNum, groups);
    }
}

function renderBuildingBlockModes(rNum, groups) {
    const container = document.getElementById(`r${rNum}-content`);

    // Remove existing mode containers
    container.querySelectorAll(".bb-modes-container, .guidance-box").forEach(el => el.remove());

    const selectedGroups = Array.from(rGroupSelections[rNum].selectedGroups).sort();

    if (selectedGroups.length === 0) return;

    // Create a modes container for each selected group
    selectedGroups.forEach((groupName, groupIdx) => {
        const modes = groups[groupName];

        // Group header
        const groupHeader = document.createElement("div");
        groupHeader.className = "bb-group-header";
        groupHeader.textContent = `${groupName} (select modes, multiple allowed):`;
        container.appendChild(groupHeader);

        // Create modes container
        const modeContainer = document.createElement("div");
        modeContainer.className = "bb-modes-container";

        modes.forEach(mode => {
            const tag = document.createElement("div");
            tag.className = "bb-mode-tag";
            tag.dataset.key = mode.key;
            tag.dataset.group = groupName;
            tag.dataset.r = rNum;

            // Mode labels and descriptions come from the fragment-library CSVs
            // and their metadata, so they are data, not authored markup.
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

            // Check if this mode is already selected
            if (rGroupSelections[rNum].modes[mode.key]) {
                tag.classList.add("selected");
            }

            tag.addEventListener("click", () => {
                // Toggle selection
                const wasSelected = tag.classList.contains("selected");

                if (!wasSelected) {
                    tag.classList.add("selected");
                    rGroupSelections[rNum].modes[mode.key] = {
                        groupName: groupName,
                        modeKey: mode.key,
                        count: mode.count
                    };

                    // Show guidance if available
                    if (mode.guidance) {
                        const guidanceBox = document.createElement("div");
                        guidanceBox.className = "guidance-box visible";
                        // <strong> is intended static markup; the three
                        // interpolated values are CSV-derived data.
                        replaceChildren(guidanceBox, [
                            "⚠️ ",
                            elem("strong", {text: `${groupName} - ${mode.mode}:`}),
                            ` ${mode.guidance}`,
                        ]);
                        guidanceBox.dataset.modeKey = mode.key;
                        container.appendChild(guidanceBox);
                    }
                } else {
                    tag.classList.remove("selected");
                    delete rGroupSelections[rNum].modes[mode.key];

                    // Remove guidance for this mode
                    // Matched on the dataset property rather than by
                    // splicing a CSV-derived key into a CSS selector,
                    // where a quote would break out of [attr="..."].
                    const guidanceBox = Array.from(
                        container.querySelectorAll(".guidance-box")
                    ).find(node => node.dataset.modeKey === mode.key);
                    if (guidanceBox) guidanceBox.remove();
                }

                updateProductCount();
            });

            modeContainer.appendChild(tag);
        });

        container.appendChild(modeContainer);
    });
}

function renderFunctionalGroupSelector(rNum, libraries) {
    const container = document.getElementById(`r${rNum}-content`);

    // Reset selections
    rGroupSelections[rNum].groups = {};
    rGroupSelections[rNum].modes = {};

    clearNode(container);

    libraries.forEach(lib => {
        const tag = document.createElement("span");
        tag.className = "lib-tag";
        tag.textContent = `${lib.name} (${lib.count})`;
        tag.dataset.lib = lib.name;
        tag.dataset.r = rNum;

        tag.addEventListener("click", () => {
            tag.classList.toggle("selected");

            if (tag.classList.contains("selected")) {
                rGroupSelections[rNum].groups[lib.name] = lib.count;
            } else {
                delete rGroupSelections[rNum].groups[lib.name];
            }

            updateProductCount();
        });

        container.appendChild(tag);
    });
}

// ── Product count ───────────────────────────────────────────────────
// How many fragments one R group offers: the summed counts of its selected
// building-block modes, or of its selected functional-group libraries.
function selectedFragmentCount(selection, sourceKey) {
    let count = 0;

    if (sourceKey === "building_blocks") {
        // Count from all selected modes
        for (const modeKey in selection.modes) {
            const modeData = selection.modes[modeKey];
            if (modeData && modeData.count) {
                count += modeData.count;
            }
        }
    } else {
        // Count from selected groups
        for (const groupName in selection.groups) {
            count += selection.groups[groupName];
        }
    }

    return count;
}

// The combinations the counted R groups allow, and how many of them a run
// will generate. An R group with nothing selected is left out of the
// product rather than zeroing it.
function productCombos(counts, numProducts) {
    let totalCombos = 1;
    let anySelected = false;

    for (const count of counts) {
        if (count > 0) {
            totalCombos *= count;
            anySelected  = true;
        }
    }

    return { totalCombos, anySelected, sampled: Math.min(totalCombos, numProducts) };
}

function updateProductCount() {
    const numProducts = parseInt(document.getElementById("num-products").value);
    document.getElementById("num-products-val").textContent = numProducts;

    // Count selected fragments for each R group
    const counts = [];

    for (const rNum of [1, 2, 3]) {
        const useR = document.getElementById(`use-r${rNum}`).checked;
        if (!useR) continue;

        const sourceKey = document.getElementById(`r${rNum}-source`).value;
        const count = selectedFragmentCount(rGroupSelections[rNum], sourceKey);

        document.getElementById(`r${rNum}-count`).textContent =
            count > 0 ? `${count} fragments selected` : "none selected";

        counts.push(count);
    }

    const { totalCombos, anySelected, sampled } = productCombos(counts, numProducts);
    document.getElementById("enum-combo-count").textContent =
        anySelected
            ? `Total possible: ${totalCombos.toLocaleString()} (will generate ${sampled.toLocaleString()})`
            : "Select at least one library for each R group";

    // Every library change passes through here, so the kept counts follow.
    for (const rNum of [1, 2, 3]) refreshFgKeptCount(rNum);
}

// ── Sampling: Random or Seeded ───────────────────────────────────────
// Enumeration is unseeded by default: each run draws a fresh random sample.
// Seeded is an opt-in for that run only. The server gives each R position
// its own stream from (seed, R label), so the same seed and the same
// R-group libraries draw the same building blocks at each R position, on
// any scaffold. The markup (#enum-sampling-random, #enum-sampling-seeded,
// #enum-seed-wrap, #enum-seed) is part of the shared #enum-modal, and each
// page registers the same three adapters for it.

/** The largest seed the server accepts (cartograph/config.py ENUM_SEED_MAX). */
const ENUM_SEED_MAX = 4294967295;

/** "random" or "seeded": the Sampling row's current choice. */
let enumSamplingMode = "random";

/**
 * A typed seed as an integer, or null if it is not a whole number from 0 to
 * ENUM_SEED_MAX. Pure. Only plain digits are accepted, so "4.5", "1e3",
 * "-1" and "" are all refused rather than coerced into some other seed.
 */
function parseEnumSeed(text) {
    const s = String(text ?? "").trim();
    if (!/^\d+$/.test(s)) return null;
    const n = Number(s);
    return Number.isSafeInteger(n) && n <= ENUM_SEED_MAX ? n : null;
}

/** How a run was sampled, for the status line. Pure. */
function enumSamplingLabel(seed) {
    return seed === null || seed === undefined ? "Random" : `Seeded (${seed})`;
}

/**
 * The seed the next run sends: {ok: true, seed: null} for Random,
 * {ok: true, seed: n} for a valid Seeded entry, {ok: false} otherwise.
 */
function currentEnumSampling() {
    if (enumSamplingMode !== "seeded") return {ok: true, seed: null};
    const seed = parseEnumSeed(document.getElementById("enum-seed").value);
    return seed === null ? {ok: false} : {ok: true, seed};
}

/** Select Random or Seeded, and show the seed input only for Seeded. */
function setEnumSampling(mode) {
    enumSamplingMode = mode === "seeded" ? "seeded" : "random";
    for (const [id, value] of [["enum-sampling-random", "random"],
                               ["enum-sampling-seeded", "seeded"]]) {
        const pill = document.getElementById(id);
        pill.classList.toggle("selected", enumSamplingMode === value);
        pill.setAttribute("aria-pressed", String(enumSamplingMode === value));
    }
    document.getElementById("enum-seed-wrap").hidden = enumSamplingMode !== "seeded";
    validateEnumSeed();
}

/** Mark the seed input invalid while it holds something that is not a seed. */
function validateEnumSeed() {
    const input = document.getElementById("enum-seed");
    const valid = enumSamplingMode !== "seeded" || parseEnumSeed(input.value) !== null;
    input.setAttribute("aria-invalid", String(!valid));
    input.title = valid ? "" : `A whole number from 0 to ${ENUM_SEED_MAX}`;
}

if (typeof module !== "undefined" && module.exports) {
    module.exports = {
        enumerationConfig, configureEnumeration,
        selectedFragmentCount, productCombos,
        ENUM_SEED_MAX, parseEnumSeed, enumSamplingLabel,
    };
}
