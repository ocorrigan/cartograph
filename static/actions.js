/*
 * actions.js: binds data-on-<event> attributes in the page markup to
 * handlers the page registers by name.
 *
 * The pages' static markup says what an element does when it is used, as an
 * attribute naming an action. This module connects each such attribute to a
 * JavaScript function, without the markup holding any JavaScript itself.
 * That is what lets the Content Security Policy leave 'unsafe-inline' out of
 * script-src: an inline on*= handler is script, an attribute naming an action
 * is data.
 *
 * Loaded by all four pages: pmi.html, umap.html and properties.html directly
 * after safe-dom.js, and start.html at the end of its <head>. It has no
 * dependencies.
 *
 * The attribute grammar
 * ---------------------
 *   <button data-on-click="saveCycle">
 *   <button data-on-click="selectCycle" data-arg="2">
 *
 * The attribute is data-on-<event>, where <event> is one of ACTION_EVENTS
 * (click, change, input, keydown), and its value is a bare action name, a
 * JavaScript identifier. An optional data-arg carries one static string.
 * There is no expression syntax: nothing in the markup is evaluated, and a
 * name is resolved only through the registry, never as a property of the
 * global object.
 *
 * Markup only. Elements built in JS take their listeners from
 * elem(..., {on: {...}}) in safe-dom.js; app code never creates a data-on-*
 * attribute, and never assigns .onclick or any other .on<event> property.
 *
 * Registering actions
 * -------------------
 * Each page script calls registerActions() once, near its top, with every
 * action its markup uses, including those that call shared-module functions:
 *
 *   registerActions({
 *       saveCycle:   () => saveCycle(),
 *       selectCycle: (event, el, arg) => selectCycle(Number(arg)),
 *       rangeThenUpdatePlot: (event, el) => { updateRangeVal(el); updatePlotDebounced(); },
 *   });
 *
 * Every entry is an adapter, (event, el, arg) => ..., with the same inputs an
 * inline handler would have: `el` is the element carrying the attribute (an
 * inline handler's `this`), `event` the event, and `arg` the data-arg string
 * or null. A page function is never registered
 * directly, because it would receive (event, el, arg) as its arguments. The
 * adapter converts arg when the function wants a number or a boolean.
 *
 * A name can be registered once only; a second registration throws. Shared
 * modules register nothing: the page owns its markup, so it owns the list.
 *
 * Why a registry rather than configure*()
 * ---------------------------------------
 * The other shared modules take a config object with defaults, because they
 * own behaviour and a page adjusts it. This module owns no behaviour: every
 * action is the page's. There are no defaults to override, only names to
 * add, so the page hands over a name -> adapter map and the module refuses a
 * name twice instead of letting a later call silently replace it.
 *
 * Binding
 * -------
 * bindActions() adds one listener per element and event, with
 * addEventListener on the element itself. It does not delegate to document.
 * That keeps inline-handler semantics exactly: the handler runs on the same
 * element, in the same bubbling order, so event.stopPropagation() in a child's
 * handler still stops its parent's (start.html's info icon inside a clickable
 * card), and event.target === el still tells a backdrop click from a click on
 * the modal inside it. A document listener would run only after the event had
 * left both. Binding twice is harmless: each element remembers the events it
 * is bound for.
 *
 * The listener looks the action name up when the event fires, so the order of
 * registration and binding does not matter. An unregistered name logs a
 * console.error and does nothing. A handler's return value is ignored and its
 * exceptions propagate, as an inline handler's do.
 *
 * At load the module registers bindActions(document) for DOMContentLoaded.
 * It loads in <head>, before every page's own script, so its listener runs
 * before each page's DOMContentLoaded init. missingActions() lists any
 * attribute whose name is not registered.
 */

const ACTION_EVENTS = ["click", "change", "input", "keydown"];

const ACTION_ATTR_PREFIX = "data-on-";
const ACTION_NAME_PATTERN = /^[A-Za-z_$][\w$]*$/;
const ACTION_SELECTOR = ACTION_EVENTS.map(e => "[" + ACTION_ATTR_PREFIX + e + "]").join(",");

function isValidActionName(name) {
    return typeof name === "string" && ACTION_NAME_PATTERN.test(name);
}

/** "data-on-click" -> "click"; null for anything not in ACTION_EVENTS. */
function eventFromAttribute(attrName) {
    if (typeof attrName !== "string" || !attrName.startsWith(ACTION_ATTR_PREFIX)) return null;
    const event = attrName.slice(ACTION_ATTR_PREFIX.length);
    return ACTION_EVENTS.includes(event) ? event : null;
}

/**
 * A registry of action name -> handler. register(map) checks every entry
 * before adding any, and throws an Error on an invalid name, a handler that
 * is not a function or a name already registered. lookup(name) returns the
 * handler, or null.
 */
function createActionRegistry() {
    const handlers = new Map();
    return {
        register(map) {
            if (map === null || typeof map !== "object") {
                throw new Error("actions: registerActions takes an object of name -> handler");
            }
            const names = Object.keys(map);
            for (const name of names) {
                if (!isValidActionName(name)) {
                    throw new Error(`actions: "${name}" is not a valid action name`);
                }
                if (typeof map[name] !== "function") {
                    throw new Error(`actions: the handler for "${name}" is not a function`);
                }
                if (handlers.has(name)) {
                    throw new Error(`actions: "${name}" is already registered`);
                }
            }
            for (const name of names) handlers.set(name, map[name]);
        },
        lookup(name) {
            return handlers.has(name) ? handlers.get(name) : null;
        },
    };
}

// The page's one registry.
const pageActions = createActionRegistry();

function registerActions(map) {
    pageActions.register(map);
}

// Element -> Set of the events it already has a listener for.
const boundActionEvents = new WeakMap();

function elementsWithActions(root) {
    const found = [];
    if (root.nodeType === 1 && root.matches(ACTION_SELECTOR)) found.push(root);
    for (const el of root.querySelectorAll(ACTION_SELECTOR)) found.push(el);
    return found;
}

function runAction(event, el, evt) {
    const name = el.getAttribute(ACTION_ATTR_PREFIX + event);
    const handler = pageActions.lookup(name);
    if (!handler) {
        console.error(`actions: no handler registered for ${event} action "${name}"`);
        return;
    }
    handler(evt, el, el.getAttribute("data-arg"));
}

/** Bind root (if it is an element) and every descendant carrying a data-on-* attribute. */
function bindActions(root = document) {
    for (const el of elementsWithActions(root)) {
        let bound = boundActionEvents.get(el);
        if (!bound) {
            bound = new Set();
            boundActionEvents.set(el, bound);
        }
        for (const event of ACTION_EVENTS) {
            if (!el.hasAttribute(ACTION_ATTR_PREFIX + event) || bound.has(event)) continue;
            bound.add(event);
            el.addEventListener(event, (evt) => runAction(event, el, evt));
        }
    }
}

/** [{event, name}] for every data-on-* attribute under root whose name is not registered. */
function missingActions(root = document) {
    const missing = [];
    for (const el of elementsWithActions(root)) {
        for (const event of ACTION_EVENTS) {
            const name = el.getAttribute(ACTION_ATTR_PREFIX + event);
            if (name !== null && !pageActions.lookup(name)) missing.push({event, name});
        }
    }
    return missing;
}

if (typeof document !== "undefined") {
    document.addEventListener("DOMContentLoaded", () => bindActions(document));
}

if (typeof module !== "undefined" && module.exports) {
    module.exports = {
        ACTION_EVENTS, isValidActionName, eventFromAttribute, createActionRegistry,
    };
}
