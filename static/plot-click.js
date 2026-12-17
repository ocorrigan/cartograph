/*
 * plot-click.js: identifying which record a Plotly click landed on.
 *
 * The PMI and UMAP pages used to work this out by searching:
 *
 *     for (let i = 0; i < 4; i++)
 *       for (let j = 0; j < cycles[i].molecules.length; j++)
 *         if (Math.abs(molecules[j].npr1 - point.x) < 0.0001 && ...)
 *
 * A coordinate search cannot distinguish two molecules at the same
 * coordinates, and identical PMI coordinates are not a corner case: NPR1/NPR2
 * come from an inertia tensor, so enantiomers, conformational twins and any
 * pair of similarly shaped molecules land on the same point. The search always
 * returned the *first* match, so clicking the second of an overlapping pair
 * copied the wrong SMILES and deleted the wrong molecule.
 *
 * Background points were worse: their SMILES was recovered by splitting the
 * rendered hover string on "<br>" and taking the last piece, which depended on
 * the hover format never changing and on no name containing a line break.
 *
 * Every point this app draws carries its own identity in `customdata`.
 * Plotly resolves customdata per point before handing it to the handler, so
 * data.points[0].customdata is the record that was clicked, overlapping or
 * not. curveNumber and pointNumber are kept alongside it as the trace-relative
 * address, for the cases where a caller needs to tell two stacked points apart
 * or to re-read the trace it came from.
 *
 * Loaded by pmi.html and umap.html, which call configurePlotClick() once, at top level
 * of their page script:
 *
 *   configurePlotClick({
 *       xField: "npr1", yField: "npr2",    // bgData's coordinate arrays
 *       xLabel: "NPR1", yLabel: "NPR2",    // hover and annotation labels
 *       formatCoord: (v) => `${v}`,        // a clicked coordinate, as shown
 *       arrowOffset: (x, y) => ({ax, ay}), // where the annotation sits
 *       extraButtons: (smiles) => [],      // page-only panel buttons
 *       extraInfo: (ctx) => [],            // page-only panel rows, given
 *                                          // {cycleIdx, molIdx, smiles, x, y}
 *       afterDelete: () => {},             // after a point is deleted
 *   });
 *
 * The pages differ only in these. PMI's axes are the bounded NPR triangle, so
 * its annotation flips side to stay inside it; UMAP's range is arbitrary, so
 * its annotation sits at a fixed offset. UMAP adds the "Set as Tanimoto
 * anchor" button and marks the embedding stale after a delete. PMI fills
 * extraInfo with the point's corner distances and conformer SD; UMAP leaves
 * it empty, so its panel shows nothing extra.
 *
 * Dependencies, resolved at call time:
 *   - handlePlotClick, clearClickAnnotation and deletePointFromPlot write the
 *     page's clickAnnotation, clickedCycleIdx, clickedMolIdx, clickedSmiles
 *     and pointSelected, read its cycles, and call its updatePlot.
 *   - bgHoverText reads the page's bgData.
 *   - clearNode, elem and replaceChildren from safe-dom.js; val, setStatus
 *     and showConfirm from ui-utils.js; renderMolList from cycles.js. Load
 *     after all three.
 *   - The Copy button's class, .click-copy-btn, is in plot-common.css.
 */

const plotClickConfig = {
    xField: "x",
    yField: "y",
    xLabel: "X",
    yLabel: "Y",
    formatCoord: (v) => `${v}`,
    arrowOffset: () => ({ ax: 60, ay: -40 }),
    extraButtons: () => [],
    extraInfo: () => [],
    afterDelete: () => {},
};

function configurePlotClick(config) {
    Object.assign(plotClickConfig, config || {});
}

/** The index of a point within its trace. Plotly names this `pointNumber` for
 *  scatter traces and `pointIndex` for some others; box/violin traces report
 *  `pointNumbers` for a bin. */
function pointIndexOf(point) {
    if (!point) return -1;
    if (Number.isInteger(point.pointNumber)) return point.pointNumber;
    if (Number.isInteger(point.pointIndex)) return point.pointIndex;
    if (Array.isArray(point.pointNumbers) && point.pointNumbers.length) {
        return point.pointNumbers[0];
    }
    return -1;
}

/**
 * Normalise a clicked Plotly point into a record identity.
 *
 * Returns {cycleIdx, molIdx, smiles, curveNumber, pointNumber, isCycle}.
 * A cycle point carries its cycle and molecule index; a background point
 * carries only its SMILES and reports cycleIdx/molIdx of -1. Nothing is
 * inferred from the point's coordinates or from its hover text.
 */
function resolveClickedPoint(point) {
    if (!point) return null;

    const identity = {
        cycleIdx:    -1,
        molIdx:      -1,
        smiles:      "",
        curveNumber: Number.isInteger(point.curveNumber) ? point.curveNumber : -1,
        pointNumber: pointIndexOf(point),
        isCycle:     false,
    };

    const custom = point.customdata;
    if (typeof custom === "string") {
        // The Tanimoto strip labels its points with the SMILES alone.
        identity.smiles = custom;
    } else if (custom && typeof custom === "object") {
        if (Number.isInteger(custom.cycleIdx)) identity.cycleIdx = custom.cycleIdx;
        if (Number.isInteger(custom.molIdx))   identity.molIdx   = custom.molIdx;
        if (typeof custom.smiles === "string") identity.smiles   = custom.smiles;
    }

    identity.isCycle = identity.cycleIdx >= 0 && identity.molIdx >= 0;
    return identity;
}

/**
 * The molecule a cycle-point identity refers to, or null.
 *
 * customdata is rebuilt on every redraw, so its indices are current, but a
 * click can still arrive against a plot that has not been redrawn since a
 * delete. Looking the molecule up (rather than trusting the SMILES carried in
 * customdata) keeps the panel and the data in step, and returns null instead
 * of acting on a molecule that is no longer there.
 */
function lookupCycleMolecule(cycles, identity) {
    if (!identity || !identity.isCycle || !cycles) return null;
    const cycle = cycles[identity.cycleIdx];
    if (!cycle || !Array.isArray(cycle.molecules)) return null;
    return cycle.molecules[identity.molIdx] || null;
}

/**
 * The identity plus the SMILES to act on, resolved against live cycle data.
 * A cycle molecule's own SMILES wins over the copy in customdata; a background
 * point uses what its customdata carries.
 */
function resolveClickedMolecule(cycles, point) {
    const identity = resolveClickedPoint(point);
    if (!identity) return null;

    const molecule = lookupCycleMolecule(cycles, identity);
    if (identity.isCycle && !molecule) {
        // Stale indices: treat it as a plain point rather than acting on the
        // wrong molecule.
        return Object.assign({}, identity, {
            cycleIdx: -1, molIdx: -1, isCycle: false, molecule: null,
        });
    }
    return Object.assign({}, identity, {
        molecule: molecule,
        smiles: molecule ? molecule.smiles : identity.smiles,
    });
}

// ── Click state and clipboard ─────────────────────────────────────────
// Used by pmi and umap. clearClickAnnotation resets the page's
// click state; see the header for what each one needs.
function clearClickAnnotation() {
    clickAnnotation  = null;
    clickedCycleIdx  = -1;
    clickedMolIdx    = -1;
    clickedSmiles    = "";
    pointSelected    = false;

    document.getElementById("click-action-panel").style.display    = "none";
    clearNode(document.getElementById("click-action-buttons"));
    clearNode(document.getElementById("click-extra-info"));
    document.getElementById("mol-structure-canvas").style.visibility = "hidden";

    updatePlot();
}

// ── Click handling ────────────────────────────────────────────────────
// What differs between pmi and umap is carried by configurePlotClick();
// see the header.

/** "X: x<br>Y: y", plus the SMILES and the panel hint when there is one. */
function clickLabelText(x, y, smiles) {
    const cfg = plotClickConfig;
    let labelText = `${cfg.xLabel}: ${cfg.formatCoord(x)}<br>` +
                    `${cfg.yLabel}: ${cfg.formatCoord(y)}`;
    if (smiles) {
        labelText += `<br>SMILES: ${smiles}` +
                     `<br><b>[Use panel buttons to act]</b>`;
    }
    return labelText;
}

function handlePlotClick(data) {
    if (!data.points || data.points.length === 0) {
        clearClickAnnotation();
        return;
    }

    // The clicked point carries its own identity. data.points[0] is the point
    // Plotly resolved under the cursor, and its customdata was picked out by
    // pointNumber before we saw it, so two molecules sharing coordinates stay
    // distinguishable. The coordinate search this replaced always matched the
    // first molecule within 0.0001, whichever one was actually clicked.
    const point = data.points[0];
    const x     = point.x;
    const y     = point.y;

    const clicked   = resolveClickedMolecule(cycles, point);
    clickedCycleIdx = clicked ? clicked.cycleIdx : -1;
    clickedMolIdx   = clicked ? clicked.molIdx   : -1;
    clickedSmiles   = clicked ? clicked.smiles   : "";

    const labelText = clickLabelText(x, y, clickedSmiles);

    pointSelected = true;

    // Show action buttons in the left panel
    updateClickPanel(clickedCycleIdx, clickedMolIdx, clickedSmiles, {x, y});

    // Store annotation for updatePlot to use
    const offset = plotClickConfig.arrowOffset(x, y);
    clickAnnotation = {
        x:             x,
        y:             y,
        text:          labelText,
        showarrow:     true,
        arrowhead:     2,
        ax:            offset.ax,
        ay:            offset.ay,
        bgcolor:       "white",
        bordercolor:   clickedCycleIdx >= 0 ? cycles[clickedCycleIdx].colour : "#5c5b5b",
        borderwidth:   2,
        borderpad:     6,
        font:          { size: 11, family: val("font-family") },
        align:         "left"
    };

    updatePlot();
}

function updateClickPanel(cycleIdx, molIdx, smiles, coords) {
    const panel  = document.getElementById("click-action-panel");
    const btns   = document.getElementById("click-action-buttons");
    const canvas = document.getElementById("mol-structure-canvas");
    // Optional: a page whose panel lacks it simply shows no extra rows.
    const info   = document.getElementById("click-extra-info");

    if (cycleIdx < 0 && !smiles) {
        // A click can now replace an existing selection, so drop the previous
        // point's buttons rather than leaving them in the hidden panel.
        panel.style.display     = "none";
        canvas.style.visibility = "hidden";
        clearNode(btns);
        if (info) clearNode(info);
        return;
    }

    panel.style.display = "block";

    // The SMILES is captured by the listener closure and never appears in
    // markup: interpolated into an attribute, a SMILES holding a quote or a
    // trailing backslash could break out of it.
    const buttons = [];

    if (smiles) {
        buttons.push(elem("button", {
            className: "btn btn-info click-copy-btn",
            text: "📋 Copy SMILES",
            on: {click: () => copyToClipboard(smiles)},
        }));
        buttons.push(...plotClickConfig.extraButtons(smiles));
    } else {
        canvas.style.visibility = "hidden";
    }

    if (cycleIdx >= 0) {
        buttons.push(elem("button", {
            className: "btn btn-danger",
            text: "🗑 Delete this point",
            on: {click: () => deletePointFromPlot(cycleIdx, molIdx)},
        }));
    }

    replaceChildren(btns, buttons);

    if (info) {
        replaceChildren(info, plotClickConfig.extraInfo({
            cycleIdx: cycleIdx,
            molIdx:   molIdx,
            smiles:   smiles,
            x:        coords ? coords.x : undefined,
            y:        coords ? coords.y : undefined,
        }));
    }

    if (smiles) {
        canvas.style.visibility = "visible";
        canvas.src = `/mol_image?smiles=${encodeURIComponent(smiles)}`;
    }
}

// ── Delete point from plot ────────────────────────────────────────────
function deletePointFromPlot(cycleIdx, molIdx) {
    showConfirm(
        "Delete Point",
        `Remove "Molecule" from ${cycles[cycleIdx].name}?`,
        () => {
            cycles[cycleIdx].molecules.splice(molIdx, 1);
            clearClickAnnotation();
            renderMolList();
            plotClickConfig.afterDelete();
            updatePlot();
        }
    );
}

// ── Background hover text ────────────────────────────────────────────
// Hover strings for the background trace are expensive to build (a template
// literal plus two toFixed() calls per molecule) and do not change between
// redraws. Build them once per loaded dataset and reuse them thereafter.
let bgHoverCache = { src: null, text: [] };

/** One hover string per background molecule: both coordinates, then the SMILES. */
function hoverTextFor(bg) {
    const cfg = plotClickConfig;
    const xs = bg[cfg.xField];
    const ys = bg[cfg.yField];
    return bg.smiles.map((s, i) =>
        `${cfg.xLabel}: ${xs[i].toFixed(3)}<br>` +
        `${cfg.yLabel}: ${ys[i].toFixed(3)}<br>${s}`
    );
}

function bgHoverText() {
    if (!bgData.smiles) return [];
    if (bgHoverCache.src !== bgData.smiles) {
        bgHoverCache = {
            src:  bgData.smiles,
            text: hoverTextFor(bgData)
        };
    }
    return bgHoverCache.text;
}

// ── Copy to clipboard ────────────────────────────────────────────────
function copyToClipboard(text) {
    navigator.clipboard.writeText(text).then(() => {
        setStatus("SMILES copied to clipboard!", "ok");
    }).catch(() => {
        const el = document.createElement("textarea");
        el.value = text;
        document.body.appendChild(el);
        el.select();
        document.execCommand("copy");
        document.body.removeChild(el);
        setStatus("SMILES copied to clipboard!", "ok");
    });
}

if (typeof module !== "undefined" && module.exports) {
    module.exports = {
        pointIndexOf, resolveClickedPoint, lookupCycleMolecule,
        resolveClickedMolecule,
        plotClickConfig, configurePlotClick, clickLabelText, hoverTextFor,
        handlePlotClick, updateClickPanel,
    };
}
