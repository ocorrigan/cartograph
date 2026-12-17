/*
 * action-info.js: the small "i" buttons beside the main action buttons on the
 * tool pages, and the modal that explains what each action does.
 *
 * A page opts an element in by giving it data-info="<key>", where <key> names
 * an entry in ACTION_INFO below. At DOMContentLoaded every such element gets
 * an icon: a <button> is wrapped in a flex row with the icon beside it (the
 * button node itself is moved, never cloned, so its id and listeners survive);
 * a collapsible <details> card has it appended to its <summary>; any other
 * element has the icon appended as its last child.
 *
 * The explainer text is authored here as plain strings and reaches the page
 * only through elem() and replaceChildren() from safe-dom.js, so it is set as
 * textContent and never parsed as markup. The same rule holds for every other
 * first-party script: no markup strings are assembled or assigned anywhere,
 * which a reader can check by grep. The modal
 * title always comes from the entry, never from the button's label, because
 * some labels are rewritten at runtime.
 *
 * An entry may also carry `webBody`, shown instead of `body` when the page is
 * running under the web deployment profile. Until the page reports its
 * profile the module assumes "web", the same safe direction as
 * APP_CONFIG_FALLBACK: never describe options the server may not offer.
 *
 * configureActionInfo(config) options:
 *   profile  "full" or "web"; anything else is warned about and treated as
 *            "web". Each tool page passes /app_config's profile once
 *            loadAppConfig() resolves. A modal already open is not re-rendered.
 *
 * Depends on safe-dom.js, which must be loaded first.
 */

// One entry per data-info key. Keys are lower-hyphen-case, each on its own
// line as a double-quoted string followed by `: {`. `body` is an array of plain-text paragraphs, each
// rendered as its own <p>. The optional `webBody` has the same shape and
// replaces `body` under the web profile. Entry format:
//
//     "draw-structure": {
//         title: "Add Single Molecule",
//         body: ["First paragraph.", "Optional second paragraph."],
//         webBody: ["Optional: shown instead of body under the web profile."],
//     },
const ACTION_INFO = {
    // ── Adding molecules (shared across the tool pages) ──────────────────
    "draw-structure": {
        title: "Add Single Molecule",
        body: [
            "Opens a structure editor where you can draw a molecule by hand.",
            "When you click Use This Structure, the molecule is added to the cycle that is currently selected.",
        ],
    },
    "add-smiles": {
        title: "Add SMILES",
        body: [
            "Paste or type a SMILES string, a line of text that describes a molecule's structure, into the box, then click + or press Enter.",
            "The molecule is added to the cycle that is currently selected.",
        ],
    },
    "load-csv": {
        title: "Load CSV File",
        body: [
            "Adds the molecules from a CSV file to the cycle that is currently selected, keeping any molecules already in it.",
            "The file needs a column headed smiles. If it also has a column headed name, those names are kept with the molecules.",
        ],
    },
    "enumerate": {
        title: "Add A Molecule Library",
        body: [
            "Builds new molecules from a core structure. You draw the scaffold with its variable positions marked as R groups, choose fragment libraries or building blocks for each position, and set how many products you want.",
            "Each run picks a fresh random selection of the possible combinations, skips duplicates, and adds the products to the cycle that is currently selected.",
            "Choose Seeded under Sampling to make the selection repeatable: the same seed and the same R-group libraries give the same building blocks at each R position, so different scaffolds can be compared directly.",
        ],
    },

    // ── Viewing structures (shared) ──────────────────────────────────────
    "view-structures": {
        title: "View Structures",
        body: [
            "Opens a gallery showing the structure of every molecule in your cycles, grouped by cycle. Each cycle can be sorted by the values this page shows.",
            "It is for viewing only and changes nothing.",
        ],
    },

    // ── PMI page only ────────────────────────────────────────────────────
    "pmi-conformers": {
        title: "Advanced: conformer settings",
        body: [
            "Calculation method sets how your molecules' 3D shapes are found. 10 or 30 is the number of conformers searched; 10 runs roughly three times faster. Lowest energy uses the single lowest-energy conformer. Ensemble average is the mean NPR over all converged conformers, less sensitive to which single conformer happens to be lowest in energy.",
            "Background set chooses which precomputed version of the background dataset is drawn, with the same four methods. 30 · lowest energy is the published protocol of the original background datasets. Methods a dataset has not been precomputed with are greyed out.",
            "Both start at 30 · ensemble average. Cycles are labelled in the legend with the method they were calculated with, and a note appears when your molecules and the background use different methods.",
        ],
        webBody: [
            "Calculation method sets how your molecules' 3D shapes are found. This online version searches 10 conformers per molecule. Lowest energy uses the single lowest-energy conformer. Ensemble average is the mean NPR over all converged conformers, less sensitive to which single conformer happens to be lowest in energy.",
            "Background set chooses which precomputed version of the background dataset is drawn, with the same two methods. Methods a dataset has not been precomputed with are greyed out. The background datasets' published protocol, 30 · lowest energy, and the other 30-conformer methods are available when Cartograph is run locally.",
            "Both start at 10 · ensemble average. Cycles are labelled in the legend with the method they were calculated with, and a note appears when your molecules and the background use different methods.",
        ],
    },
    "most-3d-products": {
        title: "Most 3D Products",
        body: [
            "Finds the most three-dimensional products for a scaffold with a single R group. You pick a single reaction class; one product is made from each building block in it, its 3D shape is calculated, and the products are ranked by how close they sit to the sphere corner of the plot.",
            "You choose how many of the top-ranked products to add to the current cycle; any already in that cycle are skipped.",
        ],
    },

    // ── UMAP page only ───────────────────────────────────────────────────
    "umap-layout": {
        title: "Layout",
        body: [
            "Sets how many neighbours UMAP considers for each molecule. Local (5) keeps close analogues together but splits the map into many small clusters. Global (30) gives a smoother overall picture. Balanced (15) is the standard setting used for the background datasets.",
            "Whichever layout you choose, nearby points are similar molecules, but the distance between separate clusters has no chemical meaning.",
        ],
    },
    "recalculate-umap": {
        title: "Recalculate UMAP",
        body: [
            "Builds a new chemical space map from the molecules in all four cycles together with the current background dataset, fitted in a single calculation so every point sits in the same map.",
            "Molecules you add or change are not placed on the map until you press this. If Cycle only is ticked, only your cycle molecules are mapped, without the background.",
            "Each cycle holds up to 1000 molecules; any beyond that are not added, and you are told how many.",
            "Points close together have similar structures; the distances between separate clusters do not carry chemical meaning.",
        ],
    },
    "load-saved-cycle-umap": {
        title: "Load Saved Cycle",
        body: [
            "Reopens a CSV file made with Save Cycle to CSV. The molecules replace those already in the current cycle, and the cycle is renamed after the file.",
            "Map positions saved in the file came from an earlier calculation, so press Recalculate UMAP to place the molecules in the current map.",
        ],
    },

    // ── Saving, loading and clearing a cycle (shared) ────────────────────
    "save-cycle": {
        title: "Save Cycle to CSV",
        body: [
            "Downloads the molecules in the current cycle as a CSV file named after the cycle, together with the values calculated for them.",
            "You can reopen the file later with Load Saved Cycle.",
        ],
    },
    "load-saved-cycle": {
        title: "Load Saved Cycle",
        body: [
            "Reopens a CSV file made with Save Cycle to CSV, reading each molecule's saved values from the file instead of recalculating them.",
            "The molecules replace those already in the current cycle, and the cycle is renamed after the file.",
        ],
    },
    "clear-cycle": {
        title: "Clear This Cycle",
        body: [
            "Removes every molecule from the current cycle once you confirm. The cycle keeps its name and colour, and the other cycles are not affected.",
            "This cannot be undone, so save the cycle first if you may want the molecules back.",
        ],
    },

    // ── Plot settings ────────────────────────────────────────────────────
    "apply-settings": {
        title: "Apply Settings",
        body: [
            "Redraws the plot with the current settings from the panel. Most settings also take effect on their own as soon as you change them.",
            "Only the plot's appearance is refreshed; no molecules are recalculated.",
        ],
    },
    "reset-axes": {
        title: "Reset Axes",
        body: [
            "Sets the X and Y axis ranges back to their defaults and redraws the plot, bringing the whole rod–disc–sphere triangle back into view. No other settings are changed.",
        ],
    },

    // ── Exporting the plot (shared) ──────────────────────────────────────
    "export-svg": {
        title: "Save Plot as SVG",
        body: [
            "Downloads the plot, as it currently looks, as an SVG file.",
            "SVG is a vector format: it stays sharp at any size and can be edited in vector drawing software.",
        ],
    },
    "export-png": {
        title: "Save Plot as PNG",
        body: [
            "Downloads the plot, as it currently looks, as a PNG image rendered at a higher resolution than on screen.",
            "PNG suits slides and documents, but it is made of pixels, so it blurs if enlarged a long way.",
        ],
    },
    "export-pdf": {
        title: "Save Plot as PDF",
        body: [
            "Downloads the plot, as it currently looks, as a PDF file, a vector format suited to printing and figures for publication.",
            "The conversion to PDF is done by the Cartograph server rather than in your browser.",
        ],
    },

    // ── Properties page only ─────────────────────────────────────────────
    // This page draws one plot per property rather than a single plot, so it
    // has its own Apply and its own exports instead of the shared ones above.
    "apply-properties": {
        title: "Apply",
        body: [
            "Redraws every property plot with the current font and style settings. Most settings also take effect on their own as soon as you change them.",
            "Only the plots' appearance is refreshed; no properties are recalculated.",
        ],
    },
    "select-all-props": {
        title: "Select All",
        body: [
            "Ticks every property in the list so a plot is shown for each, then redraws the plots.",
        ],
    },
    "deselect-all-props": {
        title: "Deselect All",
        body: [
            "Unticks every property in the list, hiding all the plots. Tick individual properties to show them again.",
        ],
    },
    "property-filter": {
        title: "Filter by property range",
        body: [
            "Sets a minimum and maximum for each property, for the cycle that is currently selected. The sliders start at the lowest and highest values in the cycle, so nothing is filtered until you move one. Only properties you have narrowed filter; a compound with no value for a narrowed property counts as outside it.",
            "The line under the sliders says how many compounds are inside every range and how many would be removed, and each narrowed property's plot shows its limits as dashed lines. Background datasets are never filtered.",
            "Apply filter removes the compounds outside the ranges from the cycle once you confirm. This cannot be undone, so save the cycle first if you may want them back.",
        ],
    },
    "export-all-png": {
        title: "All as PNG",
        body: [
            "Downloads each property plot currently shown as its own PNG image, one after another.",
            "Your browser may ask whether to allow several downloads at once.",
        ],
    },
    "export-all-svg": {
        title: "All as SVG",
        body: [
            "Downloads each property plot currently shown as its own SVG file, a vector format that stays sharp at any size.",
            "Your browser may ask whether to allow several downloads at once.",
        ],
    },
    "export-all-pdf": {
        title: "All as PDF",
        body: [
            "Downloads each property plot currently shown as its own PDF file. The conversion to PDF is done by the Cartograph server.",
            "Your browser may ask whether to allow several downloads at once.",
        ],
    },
    "export-combined-png": {
        title: "Combined PNG",
        body: [
            "Joins all the property plots currently shown into one PNG image, using the same number of columns as on screen, and downloads it. The plots are combined by the Cartograph server.",
        ],
    },
    "export-combined-pdf": {
        title: "Combined PDF",
        body: [
            "Joins all the property plots currently shown into one PDF, using the same number of columns as on screen, and downloads it. The plots are combined by the Cartograph server.",
        ],
    },
};

// The modal is built on first open and reused after that.
let actionInfoOverlay = null;
let actionInfoTitle   = null;
let actionInfoBody    = null;
let actionInfoClose   = null;
let actionInfoTrigger = null;   // the icon that opened the modal; focus returns here

// The deployment profile the text is written for; see configureActionInfo.
let actionInfoProfile = "web";

/** Set the page's deployment profile. Anything but "full" or "web" is
 *  reported and treated as "web". */
function configureActionInfo(config) {
    const profile = (config || {}).profile;
    if (profile === "full" || profile === "web") {
        actionInfoProfile = profile;
    } else {
        console.warn(`action-info: unknown profile ${JSON.stringify(profile)}; using "web"`);
        actionInfoProfile = "web";
    }
}

/** The paragraphs to show for `entry` under `profile`: its webBody under the
 *  web profile when it has one, otherwise its body. */
function actionInfoBodyFor(entry, profile) {
    if (profile === "web" && entry.webBody) return entry.webBody;
    return entry.body;
}

function actionInfoEntry(key) {
    return Object.prototype.hasOwnProperty.call(ACTION_INFO, key) ? ACTION_INFO[key] : null;
}

function actionInfoIsOpen() {
    return actionInfoOverlay !== null && actionInfoOverlay.classList.contains("action-info-open");
}

function makeActionInfoIcon(key, entry) {
    return elem("button", {
        className: "action-info-btn",
        text: "i",
        title: "What does this do?",
        attrs: {type: "button", "aria-label": "About: " + entry.title},
        on: {click: (evt) => {
            evt.stopPropagation();
            // Inside a <summary> the click would otherwise also fold or
            // unfold the card. A type="button" has no default of its own.
            evt.preventDefault();
            showActionInfo(key, evt.currentTarget);
        }},
    });
}

/** Place an icon beside every [data-info] element on the page. A key with no
 *  ACTION_INFO entry is reported and skipped rather than breaking the page. */
function initActionInfo() {
    for (const target of document.querySelectorAll("[data-info]")) {
        const key = target.getAttribute("data-info");
        const entry = actionInfoEntry(key);
        if (!entry) {
            console.warn(`action-info: no ACTION_INFO entry for data-info key "${key}"`);
            continue;
        }
        const icon = makeActionInfoIcon(key, entry);

        if (target.tagName === "BUTTON") {
            const row = elem("div", {className: "action-info-row"});
            target.parentNode.insertBefore(row, target);
            row.appendChild(target);   // moves the existing node
            row.appendChild(icon);
        } else if (target.tagName === "DETAILS" && target.querySelector(":scope > summary")) {
            // A collapsible card: the icon goes in the always-visible header,
            // not at the end of a body that is hidden while the card is closed.
            target.querySelector(":scope > summary").appendChild(icon);
        } else {
            target.appendChild(icon);
        }
    }
}

function buildActionInfoModal() {
    actionInfoClose = elem("button", {
        className: "action-info-close",
        text: String.fromCharCode(215),   // multiplication sign, as in start.html's modal
        attrs: {type: "button", "aria-label": "Close"},
        on: {click: closeActionInfo},
    });
    actionInfoTitle = elem("div", {className: "action-info-title", id: "action-info-title"});
    actionInfoBody  = elem("div", {className: "action-info-body"});

    const box = elem("div", {
        className: "action-info-box",
        attrs: {role: "dialog", "aria-modal": "true", "aria-labelledby": "action-info-title"},
    }, [actionInfoClose, actionInfoTitle, actionInfoBody]);

    actionInfoOverlay = elem("div", {
        className: "action-info-overlay",
        on: {click: (evt) => { if (evt.target === actionInfoOverlay) closeActionInfo(); }},
    }, box);

    document.body.appendChild(actionInfoOverlay);
}

/** Open the explainer for `key`. `triggerEl` receives focus again on close. */
function showActionInfo(key, triggerEl) {
    const entry = actionInfoEntry(key);
    if (!entry) {
        console.warn(`action-info: no ACTION_INFO entry for "${key}"`);
        return;
    }
    if (!actionInfoOverlay) buildActionInfoModal();

    replaceChildren(actionInfoTitle, String(entry.title));
    replaceChildren(actionInfoBody, [].concat(actionInfoBodyFor(entry, actionInfoProfile) || []).map(
        (paragraph) => elem("p", {text: paragraph})
    ));

    actionInfoTrigger = triggerEl || null;
    actionInfoOverlay.classList.add("action-info-open");
    actionInfoClose.focus();
}

function closeActionInfo() {
    if (!actionInfoIsOpen()) return;
    actionInfoOverlay.classList.remove("action-info-open");

    const trigger = actionInfoTrigger;
    actionInfoTrigger = null;
    if (trigger && typeof trigger.focus === "function") trigger.focus();
}

// Guarded so the module can be loaded in Node, where there is no DOM.
if (typeof document !== "undefined") {
    document.addEventListener("keydown", (evt) => {
        if (evt.key === "Escape" && actionInfoIsOpen()) closeActionInfo();
    });

    document.addEventListener("DOMContentLoaded", initActionInfo);
}

if (typeof module !== "undefined" && module.exports) {
    module.exports = {ACTION_INFO, actionInfoBodyFor};
}
