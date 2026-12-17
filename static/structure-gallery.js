/*
 * structure-gallery.js: the View Structures modal: one collapsible panel per
 * non-empty cycle, each with its own sort, showing a /mol_image card per
 * molecule. What a card says under its image, and what a panel can be sorted
 * by, are the page's; everything else is here.
 *
 * A sort is a view: galleryOrderBy returns indices into the cycle's molecules
 * and never reorders them, because plot clicks find a molecule by its index
 * in cycle.molecules.
 *
 * Options (configureStructureGallery, once per page):
 *   sorts       [{id, label, value(m) -> number|null, dir: "asc"|"desc"}].
 *               The first entry is the default. An entry without a value
 *               function keeps the order the molecules were added in. With a
 *               single sort the panel shows no sort control.
 *   cardLines   (m) => [string, ...]: the lines always shown under the image.
 *   metricLine  (m, sortId) => string|null: an extra line on a panel sorted
 *               by sortId, or null for none.
 *
 * Globals: configureStructureGallery, galleryOrderBy, GALLERY_PAGE_SIZE,
 * openStructureGallery, closeStructureGallery, renderStructureGallery.
 * Dependencies: safe-dom.js (elem, replaceChildren, cssColour) and cycles.js
 * (cycles), at call time. Loaded by pmi.html, umap.html and properties.html
 * directly after enumeration.js. galleryOrderBy is pure and also runs in
 * Node.
 */

const structureGalleryConfig = {
    sorts:      [{id: "added", label: "Order added", value: null, dir: "asc"}],
    cardLines:  () => [],
    metricLine: () => null,
};

function configureStructureGallery(config) {
    Object.assign(structureGalleryConfig, config || {});
}

/**
 * Indices into molecules in display order for sort. Molecules without a
 * value go last whichever the direction; ties, and the missing tail, keep
 * their original order. A sort without a value function is added order.
 */
function galleryOrderBy(molecules, sort) {
    const idx = molecules.map((_, i) => i);
    if (!sort || typeof sort.value !== "function") return idx;
    const values = molecules.map(m => {
        const v = sort.value(m);
        return (typeof v === "number" && Number.isFinite(v)) ? v : null;
    });
    const sign = sort.dir === "desc" ? -1 : 1;
    return idx.sort((a, b) => {
        const va = values[a], vb = values[b];
        if (va === null || vb === null) {
            if (va === null && vb === null) return a - b;
            return va === null ? 1 : -1;
        }
        return (va - vb) * sign || a - b;
    });
}

function openStructureGallery() {
    renderStructureGallery();
    document.getElementById("structure-gallery-modal").style.display = "flex";
}

function closeStructureGallery() {
    document.getElementById("structure-gallery-modal").style.display = "none";
}

// Each cycle's View Structures sort, keyed by the cycle object rather than its
// index so that deleting a cycle cannot hand its choice to the next one. It
// lasts for the session; re-opening the modal keeps it.
const gallerySortByCycle = new Map();

// A large cycle shows this many cards until "Show all" is pressed: every card
// fetches its own /mol_image.
const GALLERY_PAGE_SIZE = 100;

function gallerySortFor(c) {
    const sorts = structureGalleryConfig.sorts;
    const id    = gallerySortByCycle.get(c);
    return sorts.find(s => s.id === id) || sorts[0];
}

function galleryCard(m, sortId) {
    const src  = "/mol_image?smiles=" + encodeURIComponent(m.smiles) +
                 "&width=180&height=140";
    const children = [
        elem("img", {attrs: {loading: "lazy", src: src, alt: "structure"}}),
    ];
    for (const line of structureGalleryConfig.cardLines(m)) {
        children.push(elem("div", {className: "npr", text: line}));
    }
    // The sorted-on metric is shown only on a panel sorted by it, so the
    // default view stays exactly as it was.
    const metric = structureGalleryConfig.metricLine(m, sortId);
    if (metric !== null && metric !== undefined) {
        children.push(elem("div", {className: "npr gallery-metric", text: metric}));
    }
    return elem("div", {className: "gallery-card"}, children);
}

// Fills one panel's grid in the cycle's current sort. The order is a list of
// indices into c.molecules; the molecules themselves are never reordered.
function renderGalleryGrid(grid, c, showAll) {
    const sort  = gallerySortFor(c);
    const order = galleryOrderBy(c.molecules, sort);
    const shown = showAll ? order : order.slice(0, GALLERY_PAGE_SIZE);
    const parts = shown.map(i => galleryCard(c.molecules[i], sort.id));
    if (shown.length < order.length) {
        parts.push(elem("button", {
            className: "btn gallery-show-all",
            text: `Show all ${order.length}`,
            on: {click: () => renderGalleryGrid(grid, c, true)},
        }));
    }
    replaceChildren(grid, parts);
}

function renderStructureGallery() {
    const body  = document.getElementById("structure-gallery-body");
    const sorts = structureGalleryConfig.sorts;
    const parts = [];

    for (let i = 0; i < cycles.length; i++) {
        const c = cycles[i];
        if (!c.molecules.length) continue;

        const grid = elem("div", {className: "gallery-grid"});
        // The cycle name and colour are both user-supplied, so they go
        // through elem() and are never concatenated into markup.
        const panel = [
            elem("summary", {className: "gallery-cycle-header"}, [
                elem("span", {
                    className: "gallery-swatch",
                    style: {background: cssColour(c.colour)},
                }),
                `${c.name} (${c.molecules.length})`,
            ]),
        ];
        // A single sort is no choice, so the control is left out.
        if (sorts.length > 1) {
            const select = elem("select", {
                className: "gallery-sort",
                attrs: {"aria-label": `Sort ${c.name}`},
                on: {change: (e) => {
                    gallerySortByCycle.set(c, e.target.value);
                    renderGalleryGrid(grid, c, false);
                }},
            }, sorts.map(s => elem("option", {
                attrs: {value: s.id}, text: s.label,
            })));
            select.value = gallerySortFor(c).id;
            panel.push(elem("div", {className: "gallery-toolbar"}, [
                elem("label", {}, ["Sort ", select]),
            ]));
        }
        panel.push(grid);

        parts.push(elem("details", {
            className: "gallery-cycle-panel", attrs: {open: ""},
        }, panel));
        renderGalleryGrid(grid, c, false);
    }

    replaceChildren(body, parts.length ? parts : elem("p", {
        text: "No molecules in any cycle yet.",
        style: {fontSize: "12px", color: "#aaa", textAlign: "center", padding: "20px"},
    }));
}

if (typeof module !== "undefined" && module.exports) {
    module.exports = {galleryOrderBy, GALLERY_PAGE_SIZE};
}
