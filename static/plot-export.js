/*
 * plot-export.js: one implementation of "save this plot" for all three tools.
 *
 * The element id and filename are arguments rather than literals baked into
 * per-page copies, and resolvePlot() throws when the id is not on the page:
 * a wrong id fails loudly on the first click instead of producing nothing and
 * leaving the button looking fine.
 *
 * Depends on safe-dom.js for safeFilename().
 *
 * saveSVG, savePNG and savePDF are the export buttons' handlers on pmi and
 * umap. Dependencies: the page's
 * PLOT_ID and PLOT_FILENAME constants, read at call time; pmi and umap define
 * both. Properties loads this module but defines neither and never calls the
 * three; its export buttons use its own functions.
 */

const PLOT_EXPORT_PNG_SCALE = 2;

/**
 * The plot container, or an error naming what was asked for. Passing the
 * resolved node to Plotly (rather than the id string) means a typo is caught
 * here, with a message that says which id was missing and which page it was
 * on, instead of inside Plotly.
 */
function resolvePlot(elementId) {
    const node = document.getElementById(elementId);
    if (!node) {
        throw new Error(
            `No plot element "${elementId}" on this page. ` +
            `Available plots: ${listPlotIds().join(", ") || "none"}`
        );
    }
    return node;
}

/** Ids of the Plotly containers currently on the page, for the error above. */
function listPlotIds() {
    // .js-plotly-plot is what Plotly adds to a container it has rendered, so
    // this lists the plots that actually exist rather than every id that
    // happens to contain "plot" (the width/height sliders, for instance).
    return Array.from(document.querySelectorAll(".js-plotly-plot, [id$='-plot']"))
        .map(node => node.id)
        .filter(Boolean);
}

/** Width/height from the page's sliders, when it has them. */
function plotExportSize() {
    const width  = parseInt((document.getElementById("plot-width")  || {}).value, 10);
    const height = parseInt((document.getElementById("plot-height") || {}).value, 10);
    const size = {};
    if (Number.isFinite(width))  size.width  = width;
    if (Number.isFinite(height)) size.height = height;
    return size;
}

/** Hand a blob to the browser as a download named `filename`. */
function downloadBlob(blob, filename) {
    const url = URL.createObjectURL(blob);
    const anchor = document.createElement("a");
    anchor.href = url;
    anchor.download = filename;
    document.body.appendChild(anchor);
    anchor.click();
    anchor.remove();
    // Revoking synchronously can cancel the download before the browser has
    // read the blob; defer it to the next task.
    setTimeout(() => URL.revokeObjectURL(url), 0);
}

/**
 * Export a plot as SVG or PNG. Plotly writes the file itself.
 *
 *   exportPlotImage("umap-plot", "umap_plot", "svg")
 */
function exportPlotImage(elementId, filename, format, options) {
    const settings = Object.assign(
        {format: format, filename: safeFilename(filename, "", "plot")},
        plotExportSize(),
        format === "png" ? {scale: PLOT_EXPORT_PNG_SCALE} : {},
        options || {}
    );
    return Plotly.downloadImage(resolvePlot(elementId), settings);
}

function exportPlotSVG(elementId, filename, options) {
    return exportPlotImage(elementId, filename, "svg", options);
}

function exportPlotPNG(elementId, filename, options) {
    return exportPlotImage(elementId, filename, "png", options);
}

/**
 * Render a plot to SVG source text.
 *
 * Shared by the PDF export and by the properties page's combined export,
 * which sends many plots to /combine_svgs at once; both need the same
 * "render this element, then decode what Plotly hands back" step.
 */
async function plotToSvgText(elementId, options) {
    const settings = Object.assign(
        {format: "svg"}, plotExportSize(), options || {}
    );
    const dataUri = await Plotly.toImage(resolvePlot(elementId), settings);

    // Plotly returns a URL-encoded SVG data URI (not base64), so decode it
    // with decodeURIComponent; atob() throws on this content.
    return decodeURIComponent(dataUri.split(",")[1]);
}

/**
 * Export a plot as PDF, by rendering it to SVG in the browser and converting
 * it server-side. Returns true on success, false if the export was reported
 * to the user and abandoned.
 */
async function exportPlotPDF(elementId, filename, options) {
    const svgText = await plotToSvgText(elementId, options);

    const form = new FormData();
    form.append("svg", svgText);
    form.append("filename", safeFilename(filename, "", "plot"));

    const res = await fetch("/svg_to_pdf", {method: "POST", body: form});
    if (!res.ok) {
        let detail = "";
        try { detail = (await res.json()).error || ""; } catch (e) {}
        alert(`PDF export failed for ${filename}: ` +
              (detail || `server returned ${res.status}`));
        return false;
    }

    downloadBlob(await res.blob(), safeFilename(filename, ".pdf", "plot"));
    return true;
}

/** Wrap an export so a thrown error reaches the user rather than the console
 *  only. A silently broken export button is what this file exists to stop. */
async function runExport(action, label) {
    try {
        await action();
    } catch (e) {
        alert(`${label} export error: ${e.message}`);
    }
}

/**
 * The size the plot was drawn at, when it has one. pmi and umap widen or
 * deepen the figure past the sliders to make room for a large legend, so an
 * export at the sliders' size would squeeze the plotting area again. At the
 * default legend settings this is the sliders' size.
 */
function renderedPlotSize(elementId) {
    const layout = resolvePlot(elementId).layout || {};
    const size = {};
    if (Number.isFinite(layout.width))  size.width  = layout.width;
    if (Number.isFinite(layout.height)) size.height = layout.height;
    return size;
}

// ── Export button handlers ────────────────────────────────────────────
// Used by pmi and umap. They read the page's PLOT_ID and
// PLOT_FILENAME when a button is clicked.
function saveSVG() {
    runExport(() => exportPlotSVG(PLOT_ID, PLOT_FILENAME, renderedPlotSize(PLOT_ID)), "SVG");
}

function savePNG() {
    runExport(() => exportPlotPNG(PLOT_ID, PLOT_FILENAME, renderedPlotSize(PLOT_ID)), "PNG");
}

function savePDF() {
    runExport(() => exportPlotPDF(PLOT_ID, PLOT_FILENAME, renderedPlotSize(PLOT_ID)), "PDF");
}

if (typeof module !== "undefined" && module.exports) {
    module.exports = {
        resolvePlot, listPlotIds, plotExportSize, renderedPlotSize, downloadBlob,
        exportPlotImage, exportPlotSVG, exportPlotPNG, exportPlotPDF,
        plotToSvgText, runExport,
    };
}
