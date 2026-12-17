/*
 * ui-utils.js: the small, general-purpose UI helpers every tool page uses.
 *
 * This module owns four unrelated-but-tiny concerns that all three pages need
 * and none of them owns:
 *
 *   - reading form controls   (val, checked)
 *   - the status line          (setStatus)
 *   - range-slider labels      (updateRangeVal)
 *   - fitting a plot's size sliders to its panel (fitRangeValue,
 *     fitPlotSlidersToPanel)
 *   - assorted formatting and timing (debounce, formatDate, hexToRgba,
 *     cyclePlotLabel)
 *   - optional axis lines on a plot (readAxisLineControls, axisLineLayout,
 *     addAutorangedZeroLines)
 *   - axis labels held at a fixed distance from the axes (axisLabelOffsets,
 *     axisLabelPlacement, axisLabelBox)
 *   - margins that follow a plot's font sizes and label offsets (plotMargins)
 *   - where the legend sits and the room it needs (legendRoom,
 *     legendPlacement, measureTextWidth, estimateTextWidth)
 *   - the front half of a CSV upload (readCsvUpload): reading the chosen
 *     file, the shared checks and their messages, and clearing the input
 *   - the confirmation modal   (showConfirm, confirmYes, confirmNo)
 *   - the full-page busy overlay (showBusyOverlay, setBusyMessage,
 *     hideBusyOverlay, isBusy)
 *
 * It is deliberately separate from safe-dom.js. That module is named for a
 * security property (never building markup from data), and everything in it
 * exists to uphold it. These helpers have no such invariant; mixing them in
 * would blur what safe-dom.js is for.
 *
 * The confirmation modal keeps its pending callback here rather than on each
 * page, so `confirmYes` has something to call. The element ids are constants
 * rather than parameters because all three pages use the same markup; if a
 * page ever needs different ids, override CONFIRM_IDS before first use rather
 * than threading ids through every call site.
 *
 * Loaded by pmi.html, umap.html and properties.html. Takes no config.
 * Dependencies: readCsvUpload calls parseCSV, capCsvRows, checkCsvUpload and
 * CSV_UPLOAD_MESSAGES from csv-values.js, and buildBusyOverlay calls elem
 * from safe-dom.js. Both are resolved at call time, so csv-values.js may
 * load after this module, as it does on every page.
 */

/** Value of a form control by id. */
function val(id) { return document.getElementById(id).value; }

/** Checked state of a checkbox by id. */
function checked(id) { return document.getElementById(id).checked; }

/**
 * Write the page's status line. `type` is "ok", "error", or anything else for
 * neutral. Silently does nothing on a page with no #status element.
 */
function setStatus(msg, type) {
    const el = document.getElementById("status");
    if (!el) return;
    el.textContent = msg;
    el.className = type === "ok" ? "status-ok" :
                   type === "error" ? "status-error" : "";
}

/** Mirror a range input's value into its adjacent "<id>-val" label. */
function updateRangeVal(el) {
    const v = document.getElementById(el.id + "-val");
    if (v) v.textContent = el.value;
}

/**
 * The largest value a range slider can take that fits in `available` pixels:
 * clamped to [min, max] and snapped down onto the slider's step grid, which
 * starts at `min` as it does for <input type="range">. Down rather than to
 * the nearest step, so the result never overflows the space it was fitted
 * to. A zero, negative or non-finite `available` gives `min`. Pure.
 */
function fitRangeValue(available, min, max, step) {
    const s = step > 0 ? step : 1;
    if (!Number.isFinite(available) || available <= min) return min;
    const capped  = Math.min(available, max);
    const snapped = min + Math.floor((capped - min) / s) * s;
    // Floating steps can land a hair off the grid; round to the step's
    // precision so the slider shows a clean number.
    const decimals = (String(s).split(".")[1] || "").length;
    return Number(snapped.toFixed(decimals));
}

/**
 * One line saying which molecules a bulk route refused, and why. `rows` are
 * the failed result rows (each with the server's `error` text); at most
 * `limit` are listed, and the rest are counted. Returns "" when nothing
 * failed. Pure: the caller decides where the text goes.
 */
function describeSkipped(rows, limit = 5) {
    if (!rows || rows.length === 0) return "";
    const n = rows.length;
    const shown = rows.slice(0, limit).map(row =>
        `${row.name || row.smiles}: ${row.error || "no reason given"}`);
    const more = n > limit ? ` and ${n - limit} more` : "";
    return `${n} molecule${n !== 1 ? "s" : ""} skipped: ${shown.join("; ")}${more}`;
}

/**
 * The alert text at the end of a streamed bulk load: how many of `total`
 * were added to `target`, whether the user cancelled, the reason the server
 * stopped the stream early (`error`, from a `type: "error"` frame; null or
 * "" when it did not), and the describeSkipped line for `failed`. Pure: the
 * caller shows it.
 */
function bulkLoadSummary({added, total, target, cancelled = false,
                          error = null, failed = []}) {
    const lines = [`Added ${added} of ${total} molecules to ${target}` +
                   (cancelled ? " (cancelled early)" : "")];
    if (error) lines.push(`Stopped early: ${error}`);
    const skipped = describeSkipped(failed);
    if (skipped) lines.push(skipped);
    return lines.join("\n");
}

/**
 * Set a plot's width and height sliders so the plot fills `panelEl`, minus
 * its padding, `reservedPx` of height for siblings drawn above the plot, and
 * 2px of slack so no scrollbar appears. The labels are updated through
 * updateRangeVal. Nothing else is touched: callers re-render the plot
 * themselves. Called once at page load, never on window resize, so the
 * sliders stay the user's to change afterwards.
 */
function fitPlotSlidersToPanel(panelEl, widthInputId, heightInputId, reservedPx) {
    if (!panelEl) return;
    const style = getComputedStyle(panelEl);
    const padX  = parseFloat(style.paddingLeft) + parseFloat(style.paddingRight);
    const padY  = parseFloat(style.paddingTop)  + parseFloat(style.paddingBottom);
    const SLACK = 2;
    const room = {
        [widthInputId]:  panelEl.clientWidth  - padX - SLACK,
        [heightInputId]: panelEl.clientHeight - padY - (reservedPx || 0) - SLACK,
    };
    for (const id of [widthInputId, heightInputId]) {
        const input = document.getElementById(id);
        if (!input) continue;
        input.value = String(fitRangeValue(
            room[id],
            parseFloat(input.min),
            parseFloat(input.max),
            parseFloat(input.step) || 1));
        updateRangeVal(input);
    }
}

/** Call `fn` only once `ms` have passed without another call. */
function debounce(fn, ms) {
    let timer = null;
    return function (...args) {
        clearTimeout(timer);
        timer = setTimeout(() => fn.apply(this, args), ms);
    };
}

/**
 * A cycle's label as a plot draws it (legend entry, or category label under
 * a box or violin): `name`, then " (countText)" unless `showCount` is false.
 * `name` is used as given, so callers pass it already made plain for Plotly;
 * `countText` is e.g. "n=200" or "n=180 of 200". Pure.
 */
function cyclePlotLabel(name, countText, showCount = true) {
    return showCount ? `${name} (${countText})` : name;
}

/** Today as YYYY-MM-DD, the format the cycle CSVs store. */
function formatDate() {
    return new Date().toISOString().slice(0, 10);
}

/**
 * The front half every CSV loader shares: read the file chosen in
 * `event.target`, parse it, and check it with checkCsvUpload (csv-values.js)
 * as far as `options.level` asks. When there is no file, or a check fails,
 * the check's message is shown (from CSV_UPLOAD_MESSAGES, or
 * `options.messages` where the page words it differently), the input is
 * cleared, and the result is null: the loader just returns. Otherwise the
 * result is {file, rows, smilesCol, nameCol, molecules}, and the loader
 * clears the input itself once its own pipeline is done. Clearing on every
 * path means choosing the same file again still fires a change.
 *
 * `options.limit` caps the rows (MAX_CSV_ROWS or MAX_CSV_ROWS_PMI from
 * csv-values.js). A longer file is not refused: its first `limit` rows go
 * through the checks and on to the loader, and the warning is shown once the
 * checks pass. This is the one place the cap is applied; pages only pass it.
 */
async function readCsvUpload(event, options) {
    const opts  = options || {};
    const input = event.target;
    const file  = input.files[0];
    if (!file) {
        input.value = "";
        return null;
    }

    const capped = capCsvRows(parseCSV(await file.text()), opts.limit);
    const rows   = capped.rows;
    const check  = checkCsvUpload(rows, opts.level);
    if (check.problem) {
        const messages = Object.assign({}, CSV_UPLOAD_MESSAGES, opts.messages);
        alert(messages[check.problem]);
        input.value = "";
        return null;
    }
    if (capped.warning) alert(capped.warning);
    return {
        file,
        rows,
        smilesCol: check.smilesCol,
        nameCol:   check.nameCol,
        molecules: check.molecules,
        warning:   capped.warning,
    };
}

/** "#rrggbb" plus an alpha to a CSS rgba() string. */
function hexToRgba(hex, alpha) {
    const r = parseInt(hex.slice(1, 3), 16);
    const g = parseInt(hex.slice(3, 5), 16);
    const b = parseInt(hex.slice(5, 7), 16);
    return `rgba(${r},${g},${b},${alpha})`;
}

// ── Axis lines ───────────────────────────────────────────────────────
// A single X and a single Y axis line, like a chart frame; not gridlines.
// The colour is Plotly's default axis text colour, which no page overrides.
const AXIS_LINE_COLOUR = "#444";
// How far the bracketed lines sit from the plotting area, in pixels.
const AXIS_LINE_BRACKET_GAP_PX = 10;

/** The axis-line controls every tool page has: {on, style, width}. */
function readAxisLineControls() {
    return {
        on:    checked("show-axis-lines"),
        style: val("axis-line-style"),
        width: parseFloat(val("axis-line-width")),
    };
}

/**
 * What axis lines add to a plot's layout: {xaxis, yaxis, shapes}, to be
 * merged into the page's own xaxis and yaxis and appended to its shapes.
 * Off gives empty additions, so the plot is exactly as without them. Pure.
 *
 *   on, style, width   from readAxisLineControls()
 *   colour             defaults to AXIS_LINE_COLOUR
 *   ticks              false leaves tick marks as they are (pmi's Show ticks)
 *   xRange, yRange     the visible [low, high] of each axis, for "zero" only;
 *                      null (a category axis, or not known yet) puts that
 *                      line on the low edge
 *   plotWidth, plotHeight  the plotting area in pixels, for "bracket" only
 *
 * "corner" is Plotly's own axis line on both axes: it lies on the edges of
 * the plotting area, so the two meet at the corner of whatever range is
 * shown and follow any change of range. "zero" draws shapes through x = 0
 * and y = 0, or on the low edge for an axis whose range leaves 0 out.
 * "bracket" shrinks each axis's domain by a small gap at its low end and pins
 * the other axis to the outer edge, so the lines sit just off the plotting
 * area and do not meet; ticks stay attached and the result survives export.
 */
function axisLineLayout(opts) {
    const none = {xaxis: {}, yaxis: {}, shapes: []};
    if (!opts || !opts.on) return none;
    const width  = opts.width;
    const colour = opts.colour || AXIS_LINE_COLOUR;
    const tick = opts.ticks === false ? {} : {
        ticks: "outside", ticklen: 5, tickwidth: width, tickcolor: colour,
    };
    const line = {showline: true, mirror: false, linewidth: width, linecolor: colour};

    if (opts.style === "zero") {
        const holdsZero = r => Array.isArray(r) &&
            Math.min(r[0], r[1]) <= 0 && 0 <= Math.max(r[0], r[1]);
        const seg = {type: "line", line: {color: colour, width}, layer: "below"};
        const yLine = holdsZero(opts.xRange)
            ? {xref: "x", x0: 0, x1: 0}
            : {xref: "paper", x0: 0, x1: 0};
        const xLine = holdsZero(opts.yRange)
            ? {yref: "y", y0: 0, y1: 0}
            : {yref: "paper", y0: 0, y1: 0};
        return {
            xaxis: {...tick},
            yaxis: {...tick},
            shapes: [
                {...seg, ...yLine, yref: "paper", y0: 0, y1: 1},
                {...seg, ...xLine, xref: "paper", x0: 0, x1: 1},
            ],
        };
    }

    if (opts.style === "bracket") {
        const gap = px => px > 0 ? Math.min(AXIS_LINE_BRACKET_GAP_PX / px, 0.2) : 0.02;
        return {
            xaxis: {...line, ...tick, domain: [gap(opts.plotWidth), 1],
                    anchor: "free", position: 0},
            yaxis: {...line, ...tick, domain: [gap(opts.plotHeight), 1],
                    anchor: "free", position: 0},
            shapes: [],
        };
    }

    return {xaxis: {...line, ...tick}, yaxis: {...line, ...tick}, shapes: []};
}

/**
 * For an autoranged plot in the "zero" style: once Plotly has drawn `gd`,
 * read the range it chose and add the zero lines to `baseShapes` (the shapes
 * the page drew). Added afterwards, and only where 0 is already in range, so
 * the lines never stretch the autorange. Does nothing for any other style.
 */
function addAutorangedZeroLines(gd, opts, baseShapes) {
    if (!opts || !opts.on || opts.style !== "zero") return;
    const fl = gd._fullLayout;
    const range = ax => ax && ax.type !== "category" ? ax.range : null;
    const extra = axisLineLayout({
        ...opts, xRange: range(fl.xaxis), yRange: range(fl.yaxis),
    }).shapes;
    Plotly.relayout(gd, {shapes: [...(baseShapes || []), ...extra]});
}

// ── Axis labels ──────────────────────────────────────────────────────
// The axis-label position sliders (#xlabel-x, #xlabel-y, #ylabel-x,
// #ylabel-y) keep their paper-fraction values, but a value is read as a
// fraction of this fixed plotting area, not the current one, so it names a
// distance in pixels and a label holds its place when the plot is resized.
// It is the plotting area Plotly draws at the defaults the offsets were tuned
// at: the 1100 x 750 slider default less the floor margins
// {l:70, r:20, t:60, b:75} is 1010 x 615, and the default legend, outside
// on the right, then pushes Plotly's right margin out to 280, leaving 750.
const AXIS_LABEL_REFERENCE_PAPER = {width: 750, height: 615};
// The axis-label font size the offsets were tuned at (#axis-size's default).
const AXIS_LABEL_REFERENCE_SIZE = 20;

/** An axis label's box across its line, px, as Plotly sizes it to anchor
 *  the label: the text line (about 1.15 x the font size, descender
 *  included) and its border and pad, 2px a side, rounded. 26px at size 20
 *  and 51px at 42 in Arial; the formula gives 26 and 51.3. */
function axisLabelBox(size) {
    return 1.15 * size + 3;
}

/**
 * Where the axis labels sit, in px out from the edges of the plotting area.
 * Pure: the plot's size plays no part.
 *
 *   xlabelY, ylabelX   #xlabel-y and #ylabel-x
 *   axisSize           the axis-label font size, px
 *   tickSize, showTicks   the tick labels, which the x label stays below
 *
 * The x label hangs from a fixed top edge: where its lower edge sits at the
 * reference font size, which is where Plotly put it when it anchored the
 * label by its lower edge (its "auto" anchor for a paper y below 1/3), less
 * that size's box. At the reference size the label is therefore exactly
 * where it always was, and a larger font grows it downward, away from the
 * tick labels, instead of upward into them. The top edge never rises above
 * the tick labels (about 1.2 x their size) and a 2px gap, so the label
 * stacks below them.
 * The rotated y label is centred on its offset at the reference size and
 * likewise grows outward from a fixed inner edge.
 *
 * Returns {xTop, xBottom, yInner, yOuter}.
 */
function axisLabelOffsets(opts) {
    const ref = AXIS_LABEL_REFERENCE_PAPER;
    const refBox = axisLabelBox(AXIS_LABEL_REFERENCE_SIZE);
    const box    = axisLabelBox(opts.axisSize);
    const tickReach = opts.showTicks ? 1.2 * opts.tickSize + 2 : 0;
    const xTop   = Math.max(tickReach + 2, -opts.xlabelY * ref.height - refBox);
    const yInner = -opts.ylabelX * ref.width - refBox / 2;
    return {xTop, xBottom: xTop + box, yInner, yOuter: yInner + box};
}

/**
 * The axis-label annotations' placement keys for the plot being drawn,
 * `xlabel` and `ylabel`, to spread into the page's annotations. Pure. Each
 * label is pinned in paper coordinates to its axis (the x label to the
 * bottom edge, centred; the y label to the left edge, centred) and moved
 * from there by `xshift` and `yshift`, in px: out from the axis by
 * axisLabelOffsets, and along it by its slider (#xlabel-x, #ylabel-y) read
 * as a distance from the centre, scaled by the reference plotting area, so
 * the default 0.5 stays centred at every size. Plotly applies the shifts
 * after it has laid the plot out, so they hold in the plotting area it
 * actually draws, which an outside legend narrows by an amount only Plotly
 * knows.
 *
 *   xlabelX, xlabelY, ylabelX, ylabelY   the four sliders
 *   axisSize, tickSize, showTicks        as for axisLabelOffsets
 */
function axisLabelPlacement(opts) {
    const ref = AXIS_LABEL_REFERENCE_PAPER;
    const off = axisLabelOffsets(opts);
    return {
        xlabel: {x: 0.5, xshift: (opts.xlabelX - 0.5) * ref.width,
                 y: 0,   yshift: -off.xTop,
                 xanchor: "center", yanchor: "top"},
        ylabel: {x: 0,   xshift: -off.yInner,
                 y: 0.5, yshift: (opts.ylabelY - 0.5) * ref.height,
                 xanchor: "right", yanchor: "middle"},
    };
}

/**
 * A plot's margins {l, r, t, b} for the font sizes and label offsets in
 * force. Pure. Every side starts at `floor`, the margins tuned for the
 * settings in `reference`, and grows by however much further out than at
 * those settings the outermost element on that side now reaches, so at the
 * reference settings the result is exactly `floor`, at any plot size, and a
 * margin never shrinks below it.
 *
 *   titleSize, axisSize, tickSize   the font sizes, px
 *   xlabelY, ylabelX     the axis labels' offsets (#xlabel-y, #ylabel-x),
 *                        read as axisLabelOffsets reads them
 *   showTitle, showAxisLabels, showTicks   a hidden element reaches nowhere
 *   floor                {l, r, t, b}
 *   reference            {titleSize, axisSize, tickSize, xlabelY, ylabelX},
 *                        everything shown
 *
 * The reaches are measured from the edge of the plotting area:
 *   bottom  the x tick labels, about 1.2 x their size; the x label's lower
 *           edge (axisLabelOffsets), which sits below the tick labels, so
 *           its offset and its own height both push the margin out
 *   left    the y tick labels, about 1.4 x their size (three characters,
 *           "0.6"); the rotated y label's outer edge, likewise
 *   top     the title, whose lower edge comes down by its size
 * The offsets are fixed in pixels, so the plot's size plays no part and the
 * margins and the plotting area do not depend on each other. Corner labels
 * (PMI's ROD, DISC, SPHERE) sit inside the plotting area and cost nothing.
 *
 *   legendRoom           optional {r, b} from legendRoom(), added to the right
 *                        and bottom margins; the page grows the figure by the
 *                        same amount, so the plotting area keeps its size
 */
function plotMargins(opts) {
    const floor  = opts.floor;
    const reach = s => {
        const label = axisLabelOffsets(s);
        return {
            b: Math.max(s.showTicks ? 1.2 * s.tickSize + 2 : 0,
                        s.showAxisLabels ? label.xBottom + 2 : 0),
            l: Math.max(s.showTicks ? 1.4 * s.tickSize + 1 : 0,
                        s.showAxisLabels ? label.yOuter + 1 : 0),
            t: s.showTitle ? s.titleSize : 0,
        };
    };
    const now  = reach(opts);
    const ref  = reach({...opts, ...opts.reference,
                        showTitle: true, showAxisLabels: true, showTicks: true});
    // The small tolerance keeps float noise from rounding up to a whole pixel.
    const grow = side => Math.max(0, Math.ceil(now[side] - ref[side] - 1e-9));
    const room = opts.legendRoom || {r: 0, b: 0};
    return {
        l: floor.l + grow("l"),
        r: floor.r + room.r,
        t: floor.t + grow("t"),
        b: floor.b + grow("b") + room.b,
    };
}

// The legend positions offered by #legend-position, in the select's order.
const LEGEND_POSITIONS = ["outside", "inside-right", "inside-left", "below"];
// Plotly's legend geometry that does not scale with the font: the gap for the
// marker before each entry's text, the padding round the items, the border.
const LEGEND_TEXT_GAP_PX = 40;
const LEGEND_ITEM_GAP_PX = 5;
// Extra pixels on every legend allowance, so an estimate errs wide.
const LEGEND_SLACK_PX    = 6;

/** A text's width in px, without a DOM: 0.65 x the font size per character,
 *  wider than the average character of Arial, Times or Courier. */
function estimateTextWidth(text, size) {
    return 0.65 * size * String(text).length;
}

let textMeasureCanvas = null;

/** A text's width in px as the browser draws it in `family` at `size`,
 *  from a canvas; the estimate above where there is no canvas. */
function measureTextWidth(text, size, family) {
    try {
        textMeasureCanvas = textMeasureCanvas || document.createElement("canvas");
        const ctx = textMeasureCanvas.getContext("2d");
        ctx.font = `${size}px "${family}"`;
        return ctx.measureText(String(text)).width;
    } catch (e) {
        return estimateTextWidth(text, size);
    }
}

/**
 * The room {r, b} in px a legend needs beyond the margins, so that the figure
 * grows by it rather than the plotting area shrinking. Pure, given a pure
 * `textWidth`.
 *
 *   show          false (or no entries) costs nothing
 *   position      one of LEGEND_POSITIONS
 *   size          the legend font size, px
 *   referenceSize the size the right margin was tuned at (#legend-size's
 *                 default)
 *   names         the legend entries' text
 *   textWidth     (text, size) => px; defaults to estimateTextWidth
 *   paperWidth    the plotting area's width, px, for "below"'s rows
 *
 * "outside" is Plotly's own placement, right of the plotting area, which
 * pushes the right margin out by the legend's width. The room is how much
 * wider the widest entry is than at `referenceSize`, so at that size it is 0
 * and the figure is exactly as before; above it the figure widens by the
 * growth and the plotting area stays put. Below it the room is 0 and the
 * plotting area widens a little, as it always has. No slack here: Plotly's
 * own push always fits the legend, so an error in the estimate only moves
 * the plotting area's width by that error, and cannot clip the legend.
 * "inside-right" and "inside-left" sit within the plotting area: no room.
 * "below" is a horizontal legend under the x label: the room is its height,
 * entries packed into rows as wide as the plotting area, each row 1.4 x the
 * font size plus the item padding, Plotly's being 1.3 x.
 */
function legendRoom(opts) {
    const none = {r: 0, b: 0};
    if (!opts || !opts.show || !opts.names || opts.names.length === 0) return none;
    const textWidth = opts.textWidth || estimateTextWidth;
    const size      = opts.size;

    if (opts.position === "outside") {
        const widest = s => Math.max(...opts.names.map(n => textWidth(n, s)));
        if (!(size > opts.referenceSize)) return none;
        const growth = widest(size) - widest(opts.referenceSize);
        return {r: Math.max(0, Math.ceil(growth - 1e-9)), b: 0};
    }

    if (opts.position === "below") {
        const avail = Math.max(1, opts.paperWidth || 0);
        let rows = 1, used = 0;
        for (const n of opts.names) {
            const w = LEGEND_TEXT_GAP_PX + textWidth(n, size) + 2 * LEGEND_ITEM_GAP_PX;
            if (used > 0 && used + w > avail) { rows += 1; used = 0; }
            used += w;
        }
        const rowH = 1.4 * size + 6;
        return {r: 0, b: Math.ceil(rows * rowH + 4 * LEGEND_ITEM_GAP_PX) + 2 * LEGEND_SLACK_PX};
    }

    return none;
}

/**
 * The legend's placement keys, to spread into the page's `legend` layout.
 * Pure. "outside" adds nothing, so Plotly's default placement is untouched.
 * The inside positions are anchored by their outer corner at 2% in from the
 * plotting area's top corner. "below" is horizontal and centred, its top
 * just under whatever is lowest under the x axis: the x label, whose lower
 * edge axisLabelOffsets gives, or the tick labels.
 *
 *   xlabelY, axisSize, showAxisLabels, tickSize, showTicks   as for plotMargins
 *   paperHeight   the plotting area's height, px
 */
function legendPlacement(position, opts) {
    if (position === "inside-right") {
        return {x: 0.98, y: 0.98, xanchor: "right", yanchor: "top"};
    }
    if (position === "inside-left") {
        return {x: 0.02, y: 0.98, xanchor: "left", yanchor: "top"};
    }
    if (position === "below") {
        const paperH = Math.max(1, opts.paperHeight);
        const below  = Math.max(
            opts.showTicks ? 1.2 * opts.tickSize + 7 : 5,
            opts.showAxisLabels ? axisLabelOffsets(opts).xBottom + 2 : 0,
        ) + LEGEND_SLACK_PX;
        return {orientation: "h", x: 0.5, xanchor: "center",
                y: -below / paperH, yanchor: "top"};
    }
    return {};
}

// ── Confirmation modal ───────────────────────────────────────────────
const CONFIRM_IDS = {
    modal:   "confirm-modal",
    title:   "confirm-title",
    message: "confirm-message",
};

let confirmCallback = null;

/** Show the confirmation modal; `callback` runs if the user confirms. */
function showConfirm(title, message, callback) {
    document.getElementById(CONFIRM_IDS.title).textContent   = title;
    document.getElementById(CONFIRM_IDS.message).textContent = message;
    confirmCallback = callback;
    document.getElementById(CONFIRM_IDS.modal).style.display = "flex";
}

function confirmYes() {
    document.getElementById(CONFIRM_IDS.modal).style.display = "none";
    if (confirmCallback) confirmCallback();
    confirmCallback = null;
}

function confirmNo() {
    document.getElementById(CONFIRM_IDS.modal).style.display = "none";
    confirmCallback = null;
}

// ── Busy overlay ─────────────────────────────────────────────────────
// A full-page, input-blocking overlay for work whose result the controls
// underneath depend on (a UMAP fit, a Tanimoto strip). Calls are
// depth-counted, so an operation that awaits another one that also shows
// the overlay keeps a single continuous overlay: only the outermost hide
// removes it.
//
// The spinner is animated with the Web Animations API and every style is set
// through element.style, so the helper depends on no page CSS. z-index sits
// above every other layer the pages use (modals 1000–4000, the PMI page's
// 10000, Plotly's modebar).
const BUSY_Z_INDEX = 20000;

let busyDepth = 0;
let busyOverlay = null;     // the overlay element, created on first use
let busyMessageEl = null;
let busyInerted = [];       // body children this overlay made inert

/**
 * The busy depth after one `"show"` or `"hide"`. Never below zero, so a
 * stray extra hide cannot leave the counter owing a show. Pure.
 */
function nextBusyDepth(depth, action) {
    const d = Number.isFinite(depth) && depth > 0 ? Math.floor(depth) : 0;
    if (action === "show") return d + 1;
    if (action === "hide") return Math.max(0, d - 1);
    return d;
}

function buildBusyOverlay() {
    const spinner = elem("div", {style: {
        width: "40px", height: "40px", boxSizing: "border-box",
        border: "4px solid #e0e0e0", borderTopColor: "#27ae60",
        borderRadius: "50%", margin: "0 auto 12px auto",
    }});
    if (typeof spinner.animate === "function") {
        spinner.animate(
            [{transform: "rotate(0deg)"}, {transform: "rotate(360deg)"}],
            {duration: 800, iterations: Infinity, easing: "linear"});
    }
    busyMessageEl = elem("div", {
        className: "busy-overlay-message",
        style: {fontSize: "13px", color: "#333", textAlign: "center"},
    });
    const card = elem("div", {
        attrs: {role: "status", "aria-live": "polite"},
        style: {
            background: "#fff", borderRadius: "8px", padding: "20px 28px",
            boxShadow: "0 4px 16px rgba(0, 0, 0, 0.2)", maxWidth: "420px",
        },
    }, [spinner, busyMessageEl]);
    return elem("div", {
        id: "busy-overlay",
        style: {
            position: "fixed", inset: "0", background: "rgba(0, 0, 0, 0.35)",
            zIndex: String(BUSY_Z_INDEX), display: "flex",
            alignItems: "center", justifyContent: "center",
            pointerEvents: "auto", cursor: "wait",
        },
    }, [card]);
}

/**
 * Show the busy overlay with `message`, or, if it is already showing, just
 * update the message. Every call must be matched by one hideBusyOverlay().
 */
function showBusyOverlay(message) {
    busyDepth = nextBusyDepth(busyDepth, "show");
    if (!busyOverlay) busyOverlay = buildBusyOverlay();
    busyMessageEl.textContent = message || "Working…";
    if (busyOverlay.parentNode === document.body) return;

    // Make everything else on the page unreachable by pointer, keyboard and
    // assistive technology. Children that were already inert stay inert on
    // hide; the rest get their state back.
    busyInerted = [];
    for (const child of Array.from(document.body.children)) {
        if (child.hasAttribute("inert")) continue;
        child.setAttribute("inert", "");
        busyInerted.push(child);
    }
    document.body.setAttribute("aria-busy", "true");
    document.body.appendChild(busyOverlay);
}

/** Change the overlay's message. Does nothing if it is not showing. */
function setBusyMessage(message) {
    if (busyDepth > 0 && busyMessageEl) busyMessageEl.textContent = message;
}

/** Release one showBusyOverlay(); the overlay goes when the last is released. */
function hideBusyOverlay() {
    busyDepth = nextBusyDepth(busyDepth, "hide");
    if (busyDepth > 0 || !busyOverlay || !busyOverlay.parentNode) return;
    busyOverlay.parentNode.removeChild(busyOverlay);
    for (const child of busyInerted) child.removeAttribute("inert");
    busyInerted = [];
    document.body.removeAttribute("aria-busy");
}

/** True while any showBusyOverlay() is unreleased. */
function isBusy() {
    return busyDepth > 0;
}

if (typeof module !== "undefined" && module.exports) {
    module.exports = {
        val, checked, setStatus, updateRangeVal, debounce, formatDate,
        hexToRgba, showConfirm, confirmYes, confirmNo, CONFIRM_IDS,
        fitRangeValue, fitPlotSlidersToPanel, describeSkipped,
        bulkLoadSummary, nextBusyDepth, showBusyOverlay, setBusyMessage, hideBusyOverlay,
        isBusy, readCsvUpload, cyclePlotLabel, plotMargins,
        AXIS_LABEL_REFERENCE_PAPER, AXIS_LABEL_REFERENCE_SIZE, axisLabelBox,
        axisLabelOffsets, axisLabelPlacement,
        LEGEND_POSITIONS, estimateTextWidth, measureTextWidth, legendRoom,
        legendPlacement,
    };
}
