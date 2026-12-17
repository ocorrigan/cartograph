/*
 * fg-filters.js: the per-R-group "Exclude functional groups" panel.
 *
 * For each R group the user can tick functional groups to exclude. The server
 * drops any fragment containing a ticked group before it draws its random
 * sample, so the sample stays full-sized. This module owns the catalogue
 * (fetched once from /fg_filters), the panel, and the debounced kept-count
 * request to /fragment_counts. The page owns its R-group state and decides
 * when to rebuild a panel, so it hands over what it needs:
 *
 *   configureFgFilters({});                       // fetches the catalogue
 *   const panel = buildFgExclusionPanel(rNum, {
 *       catalogue: fgCatalogue,
 *       selected:  rGroupSelections[rNum].excludeFg,
 *       onChange:  (ids) => { rGroupSelections[rNum].excludeFg = ids; ... },
 *   });
 *
 * The first half is pure: it takes arrays and returns arrays or strings. No
 * DOM, no fetch, no page state, so it also runs in Node. The second half builds DOM with safe-dom.js
 * only; a SMARTS string or note reaches the page through textContent and
 * setAttribute, never as markup.
 *
 * Dependencies: safe-dom.js (elem), api.js (ensureOk). Load after both.
 *
 * pmi, umap and properties all load this module and call
 * mountFgExclusionPanel and refreshFgKeptCount. They also depend on the page, resolved at call time:
 * both read the page's rGroupSelections (mountFgExclusionPanel's onChange
 * writes its excludeFg), and refreshFgKeptCount reads the r{n}-source select.
 */

// ── Pure state ───────────────────────────────────────────────────────

/** Known ids only, first occurrence kept, in the order given. */
function fgNormalise(ids, catalogue) {
    const known = new Set((catalogue || []).map(g => g.id));
    const out = [];
    for (const id of ids || []) {
        if (known.has(id) && !out.includes(id)) out.push(id);
    }
    return out;
}

/** The exclude_fg array for one R group's request body; [] when none. */
function fgPayload(state, rNum) {
    const selection = state ? state[rNum] : null;
    return selection && Array.isArray(selection.excludeFg)
        ? selection.excludeFg.slice()
        : [];
}

/** "Excluding 2: Aryl halide, Alkyl halide", or null when nothing is ticked. */
function fgSummary(ids, catalogue) {
    if (!ids || ids.length === 0) return null;
    const labels = new Map((catalogue || []).map(g => [g.id, g.label]));
    return `Excluding ${ids.length}: ${ids.map(id => labels.get(id) || id).join(", ")}`;
}

/** [{category, groups}] with categories in first-appearance order. */
function fgGroupByCategory(catalogue) {
    const order = [];
    const byCategory = new Map();
    for (const group of catalogue || []) {
        if (!byCategory.has(group.category)) {
            byCategory.set(group.category, []);
            order.push(group.category);
        }
        byCategory.get(group.category).push(group);
    }
    return order.map(category => ({ category, groups: byCategory.get(category) }));
}

/** "812 of 1,040 fragments kept". */
function fgKeptText(kept, total) {
    const n = (x) => Number(x).toLocaleString("en-GB");
    return `${n(kept)} of ${n(total)} fragments kept`;
}

// ── DOM ──────────────────────────────────────────────────────────────

const fgConfig = {
    catalogueUrl: "/fg_filters",
    countsUrl:    "/fragment_counts",
    debounceMs:   300,
};

/** The catalogue as /fg_filters returned it, once loaded; null before. */
let fgCatalogue = null;
let fgCatalogueVersion = null;
let fgCataloguePromise = null;

/**
 * Merge the page's settings and fetch the catalogue. Returns a promise for
 * the catalogue; repeated calls share one fetch, and a failed fetch can be
 * retried.
 */
function configureFgFilters(config) {
    Object.assign(fgConfig, config || {});
    return loadFgCatalogue();
}

function loadFgCatalogue() {
    if (!fgCataloguePromise) {
        fgCataloguePromise = fetch(fgConfig.catalogueUrl)
            .then(res => ensureOk(res, "Could not load the functional group list"))
            .then(res => res.json())
            .then(data => {
                fgCatalogue = data.groups;
                fgCatalogueVersion = data.version;
                return fgCatalogue;
            })
            .catch(err => {
                fgCataloguePromise = null;
                throw err;
            });
    }
    return fgCataloguePromise;
}

/**
 * A collapsed <details class="fg-exclude"> holding one checkbox per group,
 * grouped by category, a Clear button and a .fg-kept line for the count.
 * onChange receives the ticked ids, in catalogue order, after every change.
 */
function buildFgExclusionPanel(rNum, options) {
    const opts = options || {};
    const catalogue = opts.catalogue || [];
    const onChange = opts.onChange || (() => {});
    const initial = new Set(fgNormalise(opts.selected, catalogue));

    const count = elem("span", { className: "fg-count" });
    const boxes = [];
    const body = elem("div", { className: "fg-body" });

    for (const { category, groups } of fgGroupByCategory(catalogue)) {
        const section = elem("div", { className: "fg-category" }, [
            elem("div", { className: "fg-category-name", text: category }),
        ]);
        for (const group of groups) {
            const box = elem("input", {
                attrs: { type: "checkbox", value: group.id },
                on: { change: sync },
            });
            box.checked = initial.has(group.id);
            boxes.push(box);
            section.appendChild(elem("label", {
                className: "fg-option",
                title: group.note ? `${group.smarts}\n${group.note}` : group.smarts,
            }, [box, ` ${group.label}`]));
        }
        body.appendChild(section);
    }

    const clear = elem("button", {
        className: "fg-clear",
        text: "Clear",
        attrs: { type: "button" },
        on: { click: () => {
            boxes.forEach(box => { box.checked = false; });
            sync();
        } },
    });
    body.appendChild(elem("div", { className: "fg-footer" }, [
        clear,
        elem("span", { className: "fg-kept" }),
    ]));

    const panel = elem("details", {
        className: "fg-exclude",
        dataset: { rgroup: rNum },
    }, [elem("summary", {}, ["Exclude functional groups", count]), body]);

    function ticked() {
        return boxes.filter(box => box.checked).map(box => box.value);
    }
    function render(ids) {
        count.textContent = ids.length ? ` (${ids.length})` : "";
        panel.setAttribute("title", fgSummary(ids, catalogue) || "");
    }
    function sync() {
        const ids = ticked();
        render(ids);
        onChange(ids);
    }

    render(ticked());
    fgPanels[rNum] = panel;
    return panel;
}

/** rNum -> the most recently built panel for that R group. */
const fgPanels = {};

const fgCountTimers = {};
const fgCountSeq = {};

/**
 * Debounced: after fgConfig.debounceMs of quiet, ask the server how many of
 * this R group's fragments survive its exclusions and write the answer into
 * its panel's .fg-kept. A response overtaken by a newer request is dropped.
 * With no libraries or no exclusions the line clears and nothing is sent.
 */
function scheduleFgKeptCount(rNum, request) {
    clearTimeout(fgCountTimers[rNum]);
    const seq = (fgCountSeq[rNum] || 0) + 1;
    fgCountSeq[rNum] = seq;

    const write = (text) => {
        const panel = fgPanels[rNum];
        const kept = panel ? panel.querySelector(".fg-kept") : null;
        if (kept && fgCountSeq[rNum] === seq) kept.textContent = text;
    };

    // Nothing to count without libraries, and nothing worth a request
    // without exclusions: every fragment is kept.
    if (!request || !request.libraries || request.libraries.length === 0
            || !request.exclude_fg || request.exclude_fg.length === 0) {
        write("");
        return;
    }
    fgCountTimers[rNum] = setTimeout(async () => {
        try {
            const res = await fetch(fgConfig.countsUrl, {
                method: "POST",
                headers: { "Content-Type": "application/json" },
                body: JSON.stringify({
                    source:     request.source,
                    libraries:  request.libraries,
                    exclude_fg: request.exclude_fg || [],
                }),
            });
            await ensureOk(res, "Could not count fragments");
            const data = await res.json();
            write(fgKeptText(data.kept, data.total));
        } catch (err) {
            write(err.message);
        }
    }, fgConfig.debounceMs);
}

// ── Panel and kept count ──────────────────────────────────────────────
// Used by pmi, umap and properties. They read and write the page's
// rGroupSelections; see the header.
// One panel per R group, mounted directly below r{n}-content rather than
// inside it, because both library renderers clear that container. The ticks
// live in rGroupSelections[rNum].excludeFg, which the renderers never reset,
// so exclusions deliberately survive a change of library or source.
function mountFgExclusionPanel(rNum, catalogue) {
    const panel = buildFgExclusionPanel(rNum, {
        catalogue,
        selected: rGroupSelections[rNum].excludeFg,
        onChange: (ids) => {
            rGroupSelections[rNum].excludeFg = ids;
            refreshFgKeptCount(rNum);
        },
    });
    document.getElementById(`r${rNum}-content`).after(panel);
}

function refreshFgKeptCount(rNum) {
    const sourceKey = document.getElementById(`r${rNum}-source`).value;
    const selection = rGroupSelections[rNum];
    const libraries = sourceKey === "building_blocks"
        ? Object.keys(selection.modes || {})
        : Object.keys(selection.groups || {});
    scheduleFgKeptCount(rNum, {
        source:     sourceKey,
        libraries,
        exclude_fg: fgPayload(rGroupSelections, rNum),
    });
}

if (typeof module !== "undefined" && module.exports) {
    module.exports = {
        fgNormalise, fgPayload, fgSummary, fgGroupByCategory, fgKeptText,
    };
}
