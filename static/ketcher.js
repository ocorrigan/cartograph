/*
 * ketcher.js: the structure-editor subsystem.
 *
 * Owns the modal that hosts the Ketcher editor and the boundary between this
 * application and the editor running inside it. Its whole job is to get a
 * structure *out* of Ketcher; what a page then does with that structure
 * (append it to a cycle, set it as an enumeration scaffold, fill a different
 * modal's display) is the page's business and is supplied as a callback.
 *
 * The iframe contract
 * -------------------
 * Ketcher is served from /static/ketcher/ on this same origin, so the contract
 * is direct property access rather than a postMessage protocol: the editor
 * publishes a `ketcher` object on its own window once it has finished booting,
 * and `frame.contentWindow.ketcher.getSmiles()` returns a promise for the
 * current structure. Two things follow, and both are handled here:
 *
 *   - The object is absent until Ketcher has booted. A click that lands early
 *     gets an explanatory alert rather than a TypeError.
 *   - An empty canvas returns an empty string, not an error, so "nothing
 *     drawn" has to be checked explicitly.
 *
 * Same-origin access is what makes this work, and is why the app's Content
 * Security Policy allows framing from 'self' (see server.py). If Ketcher ever
 * moves to another origin this contract becomes a postMessage protocol and
 * this module is the only place that has to change.
 *
 * What a caller gets back
 * -----------------------
 * `readKetcherSmiles()` resolves to a SMILES string, or to null when the
 * editor was not ready or the canvas was empty, having already told the user
 * why. A null means "handled, do nothing", not "an error you must report".
 *
 * The Use button
 * --------------
 * The modal's primary button always calls `useKetcherStructure()`. By default
 * that runs the page's own `getSmilesFromKetcher()`. `captureKetcherScaffold()`
 * switches it, for one successful use, to handing the structure to a scaffold
 * callback instead. The mode lives in this module, not in the button's
 * `onclick`, so the button has exactly one handler however it is bound.
 */

const KETCHER_IDS = {
    modal: "ketcher-modal",
    frame: "ketcher-frame",
};

// The modal's primary button, and the label it carries when it is doing its
// default job of handing a drawn structure to the page.
const KETCHER_USE_BUTTON = "#ketcher-modal .btn-success";
const KETCHER_DEFAULT_LABEL = "Use This Structure";

function openKetcher() {
    document.getElementById(KETCHER_IDS.modal).style.display = "flex";
}

function closeKetcher() {
    document.getElementById(KETCHER_IDS.modal).style.display = "none";
}

/**
 * The structure currently on the Ketcher canvas.
 *
 * Resolves to a SMILES string, or to null when the editor has not booted or
 * nothing has been drawn; in both cases the user has already been told.
 * `waitMessage` tailors the not-ready wording for callers that want it.
 */
async function readKetcherSmiles(waitMessage) {
    const frame = document.getElementById(KETCHER_IDS.frame);
    const ketcher = frame && frame.contentWindow && frame.contentWindow.ketcher;

    if (!ketcher) {
        alert(waitMessage || "Ketcher not ready. Please wait a moment and try again.");
        return null;
    }

    const smiles = await ketcher.getSmiles();
    if (!smiles || smiles.trim() === "") {
        alert("No structure drawn. Please draw a molecule first.");
        return null;
    }
    return smiles;
}

// The scaffold callback waiting for the Use button, or null when the button
// is doing its default job. Set by captureKetcherScaffold, read and cleared by
// useKetcherStructure.
let pendingKetcherScaffold = null;

/**
 * Re-purpose the modal's primary button to capture a scaffold.
 *
 * Opens the editor, relabels the button, and makes the next use of the button
 * (`useKetcherStructure`) read the structure and hand it to
 * `onScaffold(smiles)`. The button is then restored to its default label and
 * its default job, which is the page's own `getSmilesFromKetcher`.
 *
 * The mode is held here, in `pendingKetcherScaffold`, rather than by swapping
 * the button's handler: the button always calls `useKetcherStructure`, which
 * picks the path. The restore is deliberately to a fixed label and the default
 * path rather than to whatever the button was doing on entry. Capturing and
 * replaying the previous state would misbehave when this is invoked twice
 * without an intervening completion: the second call would capture the
 * *scaffold* state as the thing to restore, and the button would never find
 * its way back. Here a second call only replaces the pending callback.
 */
function captureKetcherScaffold(onScaffold, label) {
    openKetcher();

    const btn = document.querySelector(KETCHER_USE_BUTTON);
    btn.textContent = label || "Use as Scaffold";
    pendingKetcherScaffold = onScaffold;
}

/**
 * What the modal's primary button does when clicked.
 *
 * With a scaffold capture pending, reads the structure, hands it to the
 * pending callback, closes the editor and restores the button's label; the
 * capture stays pending if nothing was read or the callback threw, so the
 * user can try again. Otherwise it is the page's own `getSmilesFromKetcher`.
 * Returns the promise of whichever path ran.
 */
function useKetcherStructure() {
    const onScaffold = pendingKetcherScaffold;
    if (onScaffold === null) return window.getSmilesFromKetcher();

    const btn = document.querySelector(KETCHER_USE_BUTTON);
    return (async () => {
        try {
            const smiles = await readKetcherSmiles("Ketcher not ready. Please wait.");
            if (smiles === null) return;

            onScaffold(smiles);
            closeKetcher();

            btn.textContent = KETCHER_DEFAULT_LABEL;
            pendingKetcherScaffold = null;
        } catch (e) {
            alert("Error getting scaffold: " + e.message);
        }
    })();
}

if (typeof module !== "undefined" && module.exports) {
    module.exports = {
        KETCHER_IDS, KETCHER_DEFAULT_LABEL,
        openKetcher, closeKetcher, readKetcherSmiles, captureKetcherScaffold,
        useKetcherStructure,
    };
}
