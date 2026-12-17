"""Functional group exclusion filters for enumeration.

The catalogue lives in cartograph/data/fg_filters.json so a class can be added
or its SMARTS corrected without touching code. Every entry must carry the same
five fields and a SMARTS that compiles; a malformed file is a startup error
rather than a silently half-loaded catalogue.

Matching is done on capped_mol(), which replaces every attachment wildcard
with CARBON, not hydrogen, so the SMARTS sees the environment the fragment
will have once it is coupled to the scaffold. A fragment written `*OC` is an
ether in the product; hydrogen capping would make it methanol and wrongly
flag it as an alcohol. A free hydroxyl written `*O` is still an alcohol.
This is deliberately separate from cap_attachment_points() in
cartograph.standardise, which caps with hydrogen to describe the fragment as
a standalone structure.

Depends on RDKit only.
"""

import functools
import hashlib
import json
import os
import sys
import threading

from rdkit import Chem, rdBase

import cartograph

FG_FILTER_FIELDS = ("id", "label", "category", "smarts", "note")
FG_FILTERS_DATA = os.path.join(
    os.path.dirname(os.path.abspath(cartograph.__file__)),
    "data",
    "fg_filters.json",
)


def _read_catalogue(path):
    """Parse and validate the catalogue file. Returns id -> entry, in file
    order, each entry carrying its compiled SMARTS under "query"."""
    with open(path, encoding="utf-8") as fh:
        entries = json.load(fh)
    if not isinstance(entries, list) or not entries:
        raise ValueError(f"{path}: expected a non-empty list of entries")
    catalogue = {}
    for entry in entries:
        if not isinstance(entry, dict):
            raise ValueError(f"{path}: contains a non-object entry")
        missing = [k for k in FG_FILTER_FIELDS if k not in entry]
        if missing:
            raise ValueError(
                f"{path}: entry {entry.get('id')!r} is missing {missing}"
            )
        fg_id = entry["id"]
        if not isinstance(fg_id, str) or not fg_id:
            raise ValueError(f"{path}: entry has an empty or non-string id")
        if fg_id in catalogue:
            raise ValueError(f"{path}: duplicate id {fg_id!r}")
        query = Chem.MolFromSmarts(entry["smarts"]) if isinstance(entry["smarts"], str) else None
        if query is None:
            raise ValueError(
                f"{path}: entry {fg_id!r} has an uncompilable SMARTS "
                f"{entry['smarts']!r}"
            )
        catalogue[fg_id] = {
            "label":    entry["label"],
            "category": entry["category"],
            "smarts":   entry["smarts"],
            "note":     entry["note"],
            "query":    query,
        }
    return catalogue


@functools.lru_cache(maxsize=1)
def load_fg_catalogue():
    """id -> {"label", "category", "smarts", "note", "query"}, in file order.
    Cached; raises ValueError if the file is malformed."""
    return _read_catalogue(FG_FILTERS_DATA)


@functools.lru_cache(maxsize=1)
def catalogue_hash():
    """First 12 hex digits of the sha256 of the catalogue file's bytes. Recorded
    with results so an exclusion can be traced to the SMARTS that applied it."""
    with open(FG_FILTERS_DATA, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()[:12]


def public_catalogue():
    """The catalogue as a JSON-safe list, in file order, without the compiled
    queries."""
    return [
        {"id": fg_id, **{k: v for k, v in entry.items() if k != "query"}}
        for fg_id, entry in load_fg_catalogue().items()
    ]


def capped_mol(smiles):
    """Parse a fragment SMILES and replace every wildcard with carbon, so SMARTS
    matching sees the product's environment. None on any failure.

    The SMILES is parsed as-is: fragments are already standardised and must
    not be re-standardised here."""
    try:
        blocker = rdBase.BlockLogs()  # noqa: F841 - unparseable input is expected
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None
        rw = Chem.RWMol(mol)
        for atom in rw.GetAtoms():
            if atom.GetAtomicNum() == 0:
                atom.SetAtomicNum(6)
                atom.SetIsotope(0)
                atom.SetAtomMapNum(0)
                atom.SetFormalCharge(0)
                atom.SetNoImplicit(False)
        Chem.SanitizeMol(rw)
        return rw.GetMol()
    except Exception:
        return None


def matching_fg_ids(smiles):
    """The ids of every catalogue entry whose SMARTS matches the carbon-capped
    fragment, or None if the fragment cannot be parsed."""
    mol = capped_mol(smiles)
    if mol is None:
        return None
    return frozenset(
        fg_id for fg_id, entry in load_fg_catalogue().items()
        if mol.HasSubstructMatch(entry["query"])
    )


def fragment_is_excluded(smiles, exclude_ids):
    """True if the fragment contains any excluded group. Fails closed: a
    fragment that cannot be parsed is excluded."""
    return is_excluded(matching_fg_ids(smiles), exclude_ids)


# ── Per-library memo ─────────────────────────────────────────────────
# Matching a whole library against the catalogue is the only costly step, and
# its answer depends only on the library and the catalogue, never on which
# groups a request excludes. So each library is matched once, on the first
# request that needs it, and every later request filters from the memo.
# In memory only: the libraries are loaded once at startup, and keying on
# catalogue_hash() means an edited catalogue can never be served stale
# matches from a previous one.
_LIBRARY_MATCHES = {}
_LIBRARY_MATCHES_LOCK = threading.Lock()


def library_fg_ids(source_key, library_key, fragments):
    """matching_fg_ids() for every fragment in one library, as a tuple aligned
    with `fragments`. Built once per (source, library, catalogue) under a lock,
    so concurrent requests never match the same library twice."""
    key = (source_key, library_key, catalogue_hash())
    with _LIBRARY_MATCHES_LOCK:
        matches = _LIBRARY_MATCHES.get(key)
        if matches is None:
            matches = tuple(matching_fg_ids(frag["smiles"]) for frag in fragments)
            _LIBRARY_MATCHES[key] = matches
    return matches


def is_excluded(matched, exclude_ids):
    """fragment_is_excluded() on an already computed match set. Fails closed:
    None, an unparseable fragment, is excluded."""
    return matched is None or not matched.isdisjoint(exclude_ids)


SELF_TEST_FRAGMENTS = (
    "*OC", "*O", "*CO", "*c1ccc(Br)cc1", "*CCBr", "*C(F)(F)F",
    "*c1ccc(C(=O)O)cc1", "*N", "*NC(C)=O", "*c1ccc(N)cc1", "*C=O",
    "*[N+](=O)[O-]", "*N(=O)=O", "[1*]c1ccccc1", "[*:1]c1ccccc1",
    "not_a_smiles",
)


def _self_test():
    catalogue = load_fg_catalogue()
    print(f"catalogue {catalogue_hash()}: {len(catalogue)} groups compiled")
    for smiles in SELF_TEST_FRAGMENTS:
        matched = matching_fg_ids(smiles)
        shown = "unparseable" if matched is None else ", ".join(sorted(matched)) or "-"
        print(f"  {smiles:<22} {shown}")


if __name__ == "__main__":
    if "--self-test" in sys.argv[1:]:
        _self_test()
    else:
        print("usage: python -m cartograph.fg_filters --self-test")
