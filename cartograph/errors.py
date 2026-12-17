"""User-facing error text, and the server-side log that backs it.

Every message a chemist can see answers three questions in a sentence or two:
what failed (naming the operation and the offending input), why it probably
failed, and what to do next. Exception class names, file paths and tracebacks
are not part of that answer — they go to the log instead, where the person who
can act on them will look.

The wire contract is unchanged and is not this module's to alter: a refused
request answers ``{"error": "<message>"}`` at its existing status code, and a
streaming endpoint emits ``{"type": "error", "reason": ..., "error": ...}``.
Only the prose inside ``error`` is written here.

`logger` is the one the routes report to. No handler is attached: under
uvicorn the root logger already has one, and configuring logging from a
library module would take that decision away from whoever deploys this.
"""

import logging

from cartograph.config import ALLOWED_ELEMENTS, DATA_DIR

logger = logging.getLogger("cartograph")

# A SMILES long enough to identify the molecule, short enough to sit inside a
# sentence without pushing the advice off the end of a dialog.
SMILES_PREVIEW_LEN = 60


def short_smiles(smiles, limit=SMILES_PREVIEW_LEN):
    """The head of a SMILES, ellipsised, for quoting back in a message.

    Whitespace is stripped first so that a stray newline from a pasted CSV
    cell cannot break the sentence it is quoted into.
    """
    text = " ".join(str(smiles or "").split())
    if len(text) <= limit:
        return text
    return text[:limit] + "…"


def molecule_label(smiles, index=None):
    """Name the molecule a message is about: 'Molecule 3 (C1CC(=O…)'.

    `index` is the zero-based position in the list the user submitted; it is
    reported one-based, because the list the user is looking at starts at 1.
    Callers that have no list — a single-molecule route — omit it and get
    'This molecule (…)'.
    """
    preview = short_smiles(smiles)
    name = "This molecule" if index is None else f"Molecule {index + 1}"
    return f"{name} ({preview})" if preview else name


def unknown_dataset_message(key, available, what="background dataset"):
    """'No X called K is loaded' — and what the reader can do about it.

    Two readers can reach this: someone driving the API with a key they made
    up, and whoever runs the server after dropping a new trio into the data
    directory. Listing what *is* loaded serves the first; naming the directory
    serves the second, and it is the same directory the README tells them to
    use, not an internal path.
    """
    quoted = f"'{key}'" if key else "that key"
    if available:
        names = ", ".join(str(name) for name in sorted(available))
        return (f"No {what} called {quoted} is loaded. Available right now: "
                f"{names}. Choose one of those, or add the missing CSV trio "
                f"to {DATA_DIR}/ and restart the server.")
    return (f"No {what} called {quoted} is loaded, and none is available. "
            f"Add a CSV trio to {DATA_DIR}/ and restart the server.")


# Full names for elements a drawn scaffold might plausibly carry outside
# ALLOWED_ELEMENTS. A symbol missing from here is named by its symbol alone.
ELEMENT_NAMES = {
    "B":  "boron",     "Se": "selenium",  "Te": "tellurium", "As": "arsenic",
    "Sb": "antimony",  "Bi": "bismuth",   "Ge": "germanium", "Sn": "tin",
    "Al": "aluminium", "Ga": "gallium",   "Li": "lithium",   "Na": "sodium",
    "K":  "potassium", "Mg": "magnesium", "Ca": "calcium",   "Zn": "zinc",
    "Cu": "copper",    "Fe": "iron",      "Co": "cobalt",    "Ni": "nickel",
    "Pd": "palladium", "Pt": "platinum",  "Ru": "ruthenium", "Rh": "rhodium",
    "Ir": "iridium",   "Ag": "silver",    "Au": "gold",      "Hg": "mercury",
}


def _join_words(words, conjunction="and"):
    """'a', 'a and b', 'a, b and c'."""
    words = list(words)
    if len(words) <= 1:
        return "".join(words)
    return f"{', '.join(words[:-1])} {conjunction} {words[-1]}"


def disallowed_scaffold_message(symbols):
    """Why a scaffold holding elements outside the policy cannot be enumerated.

    `symbols` is the sorted list disallowed_elements() returns. Boron gets
    its own advice because it is almost always a boronic acid or ester the
    chemist meant as a coupling handle; anything else gets the general fix.
    The supported list is read from ALLOWED_ELEMENTS, never written out here.
    """
    symbols = list(symbols)
    labelled = _join_words(
        f"{ELEMENT_NAMES[s]} ({s})" if s in ELEMENT_NAMES else s
        for s in symbols)
    named = _join_words((ELEMENT_NAMES.get(s, s) for s in symbols), "or")

    parts = [
        f"This scaffold contains {labelled}, so it can't be enumerated.",
        f"Cartograph calculates 3D shape with the MMFF94 force field, which "
        f"has no parameters for {named}, so every product built on this "
        f"scaffold would be rejected.",
    ]
    others = [s for s in symbols if s != "B"]
    if "B" in symbols:
        parts.append(
            "Boronic acids and esters are usually a coupling handle rather "
            "than part of the final molecule: replace that group with an "
            "attachment point and choose its fragments from a library instead.")
    if others:
        group, it = (("that group", "it") if len(others) == 1
                     else ("those groups", "them"))
        if "B" in symbols:
            parts.append(
                f"For {_join_words(ELEMENT_NAMES.get(s, s) for s in others)}, "
                f"remove or replace {group}, or draw the scaffold without {it}.")
        else:
            parts.append(
                f"Remove or replace {group}, or draw the scaffold without {it}.")
    parts.append(
        f"Supported elements: {', '.join(sorted(ALLOWED_ELEMENTS))}.")
    return " ".join(parts)
