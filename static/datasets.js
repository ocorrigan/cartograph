/*
 * datasets.js: the background-dataset dropdown.
 *
 * Owns the list of background datasets a tool can plot behind its own
 * molecules: fetching the catalogue from /datasets, filling the picker,
 * remembering which one is selected and what it is called, and reacting when
 * the user picks a different one.
 *
 * What it does not own is loading a dataset's contents. Each tool needs
 * different data from a different endpoint (/dataset/{key} for the PMI
 * triangle, /dataset_umap/{key} for the embedding, /dataset_props/{key} for
 * the descriptor histograms) and stores the result in a different shape.
 * More to the point, the UMAP page's loader carries a request-sequence guard
 * that discards a response superseded by a newer switch, which the other two
 * do not need and must not silently acquire. So the page keeps its loader and
 * hands it over as `load`; this module calls it and stays out of the way.
 *
 *   configureDatasets({
 *       load: (key) => loadDataset(key),   // the page's own loader
 *       autoLoad: true,                    // load the first entry on populate
 *   });
 *
 * `autoLoad` reflects a real difference in how the pages start up. The PMI
 * page populates the dropdown and lets that trigger the first load; the UMAP
 * and Properties pages populate, then load explicitly from init(). Both
 * orderings are preserved rather than unified, because changing when the first
 * fetch happens is a behaviour change, not a move.
 *
 * Dependencies: ui-utils.js (val) and safe-dom.js (clearNode). Load after
 * both.
 */

const datasetConfig = {
    load: async () => {},
    autoLoad: false,
    selectId: "dataset-select",
    nameId: "dataset-name",
};

/** key -> pretty label, populated from /datasets. */
let datasetLabels = {};

/** key -> everything /datasets says about it (label, count, and whatever
 *  else a page needs, such as the PMI page's pmi_methods). Kept whole so a
 *  page reads its own fields without this module knowing about them. */
let datasetInfo = {};

/** The key currently selected in the dropdown. */
let currentDataset = null;

function configureDatasets(config) {
    Object.assign(datasetConfig, config || {});
}

/**
 * Fetch the catalogue and fill the picker.
 *
 * Records every key's label so the name field can be set without reading it
 * back out of the DOM, selects the first entry, and (when the page asked for
 * it) triggers the first load.
 */
async function populateDatasetOptions() {
    const sel = document.getElementById(datasetConfig.selectId);
    try {
        const res = await fetch("/datasets");
        const data = await res.json();

        datasetLabels = {};
        datasetInfo = {};
        clearNode(sel);
        for (const [key, info] of Object.entries(data)) {
            datasetLabels[key] = info.label;
            datasetInfo[key] = info;
            const opt = document.createElement("option");
            opt.value = key;
            opt.textContent = info.label;
            sel.appendChild(opt);
        }

        currentDataset = Object.keys(data)[0] || null;
        if (currentDataset) sel.value = currentDataset;
        document.getElementById(datasetConfig.nameId).value =
            datasetLabels[currentDataset] || "";

        if (datasetConfig.autoLoad && currentDataset) {
            await switchDataset();
        }
    } catch (e) {
        console.error("Error loading dataset list:", e);
        alert("Error loading dataset list. Is the server running?");
    }
}

/** React to the user picking a different dataset. */
async function switchDataset() {
    currentDataset = val(datasetConfig.selectId);
    document.getElementById(datasetConfig.nameId).value =
        datasetLabels[currentDataset] || currentDataset;
    await datasetConfig.load(currentDataset);
}

if (typeof module !== "undefined" && module.exports) {
    module.exports = {
        datasetConfig, configureDatasets,
        populateDatasetOptions, switchDataset,
    };
}
