/*
 * safe-dom.js: DOM construction helpers for the Cartograph frontend.
 *
 * Everything a person or a loaded CSV controls (cycle names, molecule SMILES,
 * fragment-library labels, building-block descriptions) reaches the page
 * through these helpers. They build real DOM nodes: text goes in via
 * textContent and attributes via setAttribute, so a value is never parsed as
 * markup and a listener is never expressed as an attribute string.
 *
 * There is deliberately no HTML-escaping function here. Escaping has to be
 * re-derived for every context it lands in (element text, attribute value,
 * URL, CSS, JS string), and getting it right in one place says nothing about
 * the next. The page this replaced had exactly that failure: it escaped single
 * quotes before interpolating a SMILES into an onclick="..." attribute, which
 * did nothing about the double quote that ends the attribute. Not building
 * markup out of strings removes the question rather than answering it.
 */

/**
 * Create an element.
 *
 *   elem("span", {className: "mol-name", text: smiles, title: smiles})
 *   elem("button", {text: "Delete", on: {click: () => remove(i)}})
 *
 * `text` sets textContent, `title`/`attrs` set attributes, `on` registers
 * listeners, `style` assigns individual CSS properties, and `children` are
 * appended (strings become text nodes). No argument is ever interpreted as
 * HTML.
 */
function elem(tag, options, children) {
    const node = document.createElement(tag);
    const opts = options || {};

    if (opts.className) node.className = opts.className;
    if (opts.id)        node.id        = opts.id;

    if (opts.text !== undefined && opts.text !== null) {
        node.textContent = String(opts.text);
    }
    if (opts.title !== undefined && opts.title !== null) {
        node.setAttribute("title", String(opts.title));
    }
    if (opts.style) {
        for (const prop in opts.style) node.style[prop] = opts.style[prop];
    }
    if (opts.dataset) {
        for (const key in opts.dataset) node.dataset[key] = String(opts.dataset[key]);
    }
    if (opts.attrs) {
        for (const name in opts.attrs) {
            const value = opts.attrs[name];
            if (value !== undefined && value !== null) {
                node.setAttribute(name, String(value));
            }
        }
    }
    if (opts.on) {
        for (const evt in opts.on) node.addEventListener(evt, opts.on[evt]);
    }

    const kids = children === undefined ? [] : [].concat(children);
    for (const child of kids) {
        if (child === null || child === undefined || child === false) continue;
        node.appendChild(
            typeof child === "string" ? document.createTextNode(child) : child
        );
    }
    return node;
}

/** Remove every child of a node. Used instead of innerHTML = "" so that
 *  innerHTML is never assigned (start.js has the one documented exception),
 *  a rule a reader can check by grep. */
function clearNode(node) {
    while (node && node.firstChild) node.removeChild(node.firstChild);
}

/** Replace a node's contents with the given children. */
function replaceChildren(node, children) {
    clearNode(node);
    for (const child of [].concat(children)) {
        if (child === null || child === undefined || child === false) continue;
        node.appendChild(
            typeof child === "string" ? document.createTextNode(child) : child
        );
    }
    return node;
}

/**
 * Validate a CSS colour by asking the browser, rather than by pattern.
 * An unparseable value leaves the probe's property empty, in which case the
 * fallback is used. Keeps an attacker-supplied cycle colour from becoming an
 * arbitrary CSS declaration or a url(...) that phones home.
 */
function cssColour(value, fallback) {
    const probe = document.createElement("span");
    probe.style.color = String(value === null || value === undefined ? "" : value);
    return probe.style.color ? String(value) : (fallback || "#888888");
}

// < > : " / \ | ? *  -- given as code points so no escape sequence is needed.
const UNSAFE_FILENAME_CODES = new Set([60, 62, 58, 34, 47, 92, 124, 63, 42]);

function safeFilename(base, suffix, fallback) {
    let cleaned = "";
    for (const ch of String(base === null || base === undefined ? "" : base)) {
        const code = ch.charCodeAt(0);
        if (code < 32 || code === 127) continue;   // control characters
        cleaned += UNSAFE_FILENAME_CODES.has(code) ? "_" : ch;
    }
    const name = cleaned
        .replace(/\s+/g, "_")
        .replace(/^[.\s_]+/, "")                   // no leading dot: hidden / traversal
        .replace(/[.\s_]+$/, "")
        .slice(0, 80);
    return (name || fallback || "download") + (suffix || "");
}

/**
 * Neutralise a string that is about to be handed to Plotly as a trace name,
 * hover label, axis title or annotation.
 *
 * This is NOT an HTML escaper. Plotly does not render these into HTML; it
 * parses its own small markup dialect (<b>, <i>, <br>, <span style>, <a href>)
 * and emits SVG tspans. Producing HTML entities would be doubly wrong: it
 * would not stop the dialect, and Plotly decodes entities, so "&lt;" would
 * come back as "<" anyway. The characters that open a tag in that dialect are
 * removed instead, which is the only thing that reliably keeps a cycle name
 * from becoming markup in the legend.
 */
function plotlyPlainText(value) {
    return String(value === null || value === undefined ? "" : value)
        .replace(/[<>]/g, "");
}

// Exported for the Node test runner; harmless in the browser.
if (typeof module !== "undefined" && module.exports) {
    module.exports = {
        elem, clearNode, replaceChildren, cssColour, safeFilename, plotlyPlainText,
    };
}
