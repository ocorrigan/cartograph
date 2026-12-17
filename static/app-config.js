/*
 * app-config.js: what this deployment offers, from /app_config.
 *
 * The server runs under one of two profiles (CARTOGRAPH_PROFILE): `full`, the
 * private download, offers every PMI method and Most 3D Products; `web`, the
 * hosted version, offers only the 10-conformer methods and no Most 3D
 * Products. The server enforces the profile on every route. This module only
 * lets a page mirror it, so it never offers a choice the server would refuse.
 *
 *   const config = await loadAppConfig();
 *   config.pmi_methods             // ["c10_lowest", "c10_mean", ...]
 *   config.default_pmi_method      // "c30_mean" (full) or "c10_mean" (web)
 *   config.background_methods, config.default_background_method
 *   config.features.most_3d        // boolean
 *   config.max_products            // {enumerate, pmi, shape, umap_cycle,
 *                                  //  umap_total}: the server's caps
 *
 * If the fetch fails, or the answer is not usable, the page gets
 * APP_CONFIG_FALLBACK: the web profile's options. That is the safe direction:
 * a page on a full server loses some choices until it reloads, but a page on
 * a web server never offers a method the server would refuse.
 *
 * The fetch happens once per page; later calls share the same promise.
 * normaliseAppConfig() is pure and can be checked in Node without a browser.
 *
 * Dependencies: none. Load after api.js.
 */

/** The web profile's options, used whenever /app_config cannot be read. */
const APP_CONFIG_FALLBACK = Object.freeze({
    profile: "web",
    pmi_methods: Object.freeze(["c10_lowest", "c10_mean"]),
    default_pmi_method: "c10_mean",
    background_methods: Object.freeze(["c10_lowest", "c10_mean"]),
    default_background_method: "c10_mean",
    features: Object.freeze({ most_3d: false }),
    // The web profile's caps (cartograph/config.py: MAX_PRODUCTS, the web
    // MAX_PMI_PRODUCTS, MAX_SHAPE_PRODUCTS, and for UMAP MAX_CYCLE_MOLECULES
    // per cycle and MAX_UMAP_TOTAL_MOLECULES across all cycles), so a page
    // that cannot read its config never offers more than a web server accepts.
    max_products: Object.freeze({
        enumerate: 1000, pmi: 200, shape: 5000,
        umap_cycle: 1000, umap_total: 5000,
    }),
});

/** A non-empty list of strings, or null. */
function stringList(value) {
    if (!Array.isArray(value) || value.length === 0) return null;
    return value.every((v) => typeof v === "string") ? value.slice() : null;
}

/**
 * A usable config from a raw /app_config body, or the fallback.
 *
 * All or nothing: a body whose method lists, defaults or features are
 * missing or inconsistent (a default that is not in its own list) is not
 * half-trusted, because mixing its answers with the fallback's could offer
 * a method neither profile meant.
 */
function normaliseAppConfig(raw) {
    if (!raw || typeof raw !== "object") return APP_CONFIG_FALLBACK;
    const pmiMethods = stringList(raw.pmi_methods);
    const backgroundMethods = stringList(raw.background_methods);
    const features = raw.features;
    if (!pmiMethods || !backgroundMethods
        || !pmiMethods.includes(raw.default_pmi_method)
        || !backgroundMethods.includes(raw.default_background_method)
        || !features || typeof features !== "object"
        || typeof features.most_3d !== "boolean") {
        return APP_CONFIG_FALLBACK;
    }
    return {
        profile: typeof raw.profile === "string" ? raw.profile : "",
        pmi_methods: pmiMethods,
        default_pmi_method: raw.default_pmi_method,
        background_methods: backgroundMethods,
        default_background_method: raw.default_background_method,
        features: { most_3d: features.most_3d },
        max_products: raw.max_products && typeof raw.max_products === "object"
            ? raw.max_products : APP_CONFIG_FALLBACK.max_products,
    };
}

let appConfigPromise = null;

/** Fetch /app_config once; resolves to a normalised config, never rejects. */
function loadAppConfig() {
    if (!appConfigPromise) {
        appConfigPromise = (async () => {
            try {
                const res = await fetch("/app_config", { cache: "no-cache" });
                if (!res.ok) throw new Error(`HTTP ${res.status}`);
                const config = normaliseAppConfig(await res.json());
                if (config === APP_CONFIG_FALLBACK) {
                    console.warn("/app_config was not usable; offering the web options.");
                }
                return config;
            } catch (err) {
                console.warn("Could not load /app_config; offering the web options.", err);
                return APP_CONFIG_FALLBACK;
            }
        })();
    }
    return appConfigPromise;
}

if (typeof module !== "undefined" && module.exports) {
    module.exports = { APP_CONFIG_FALLBACK, normaliseAppConfig, loadAppConfig };
}
