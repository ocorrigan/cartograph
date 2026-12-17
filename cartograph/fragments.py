"""Fragment library sources, building block metadata and startup loading.

FRAGMENT_SOURCES is filled in place by the loop at the foot of this module,
so every importer sees the same populated dictionary.
"""

import json
import os

import cartograph
from cartograph.fragment_cache import load_fragment_file


# ── Fragment library sources with metadata ───────────────────────────
FRAGMENT_SOURCES = {
    "small": {
        "folder": "Fragment_Libraries/functional_group_libraries_small",
        "label": "Functional Groups (Small ~150)",
        "libraries": {}
    },
    "big": {
        "folder": "Fragment_Libraries/functional_group_libraries_big",
        "label": "Functional Groups (Large 1000s)",
        "libraries": {}
    },
    "building_blocks": {
        "folder": "Fragment_Libraries/building_block_libraries",
        "label": "Building Blocks (By Reactivity)",
        "libraries": {},
        "metadata": {}  # Will store reactivity info
    }
}

# Building block metadata for grouping and guidance
# The table itself lives in cartograph/data/building_blocks.json so a library
# can be added or relabelled without touching code. Every entry must carry the
# same five fields the loader consumes; a malformed file is a startup error
# rather than a silently half-loaded set of libraries.
BUILDING_BLOCK_FIELDS = ("file", "mode", "description", "guidance", "icon")
BUILDING_BLOCK_DATA = os.path.join(
    os.path.dirname(os.path.abspath(cartograph.__file__)),
    "data",
    "building_blocks.json",
)


def load_building_block_groups(path=BUILDING_BLOCK_DATA):
    """Read the building block metadata table, validating every entry.

    Returns the same {group name: [entry, ...]} mapping the literal used to
    hold. Each entry carries exactly BUILDING_BLOCK_FIELDS; description,
    guidance and icon may be null, file and mode may not.
    """
    with open(path, encoding="utf-8") as fh:
        groups = json.load(fh)
    if not isinstance(groups, dict):
        raise ValueError(f"{path}: expected an object of group name -> entries")
    for group_name, entries in groups.items():
        if not isinstance(entries, list) or not entries:
            raise ValueError(f"{path}: {group_name!r} must be a non-empty list")
        for entry in entries:
            if not isinstance(entry, dict):
                raise ValueError(f"{path}: {group_name!r} contains a non-object entry")
            missing = [k for k in BUILDING_BLOCK_FIELDS if k not in entry]
            unexpected = [k for k in entry if k not in BUILDING_BLOCK_FIELDS]
            if missing or unexpected:
                raise ValueError(
                    f"{path}: {group_name!r} entry {entry.get('file')!r} is missing "
                    f"{missing} and has unexpected keys {unexpected}"
                )
            if not entry["file"] or not entry["mode"]:
                raise ValueError(
                    f"{path}: {group_name!r} has an entry with an empty file or mode"
                )
    return groups


BUILDING_BLOCK_GROUPS = load_building_block_groups()

# Load all fragment sources
for source_key, source_info in FRAGMENT_SOURCES.items():
    folder = source_info["folder"]
    if os.path.exists(folder):
        for filename in os.listdir(folder):
            if filename.endswith(".csv"):
                filepath = os.path.join(folder, filename)
                valid = load_fragment_file(filepath)
                if valid is None:
                    continue
                
                # For building blocks, store with full metadata
                if source_key == "building_blocks":
                    # Find which group this file belongs to
                    for group_name, modes in BUILDING_BLOCK_GROUPS.items():
                        for mode_info in modes:
                            if mode_info["file"] == filename:
                                lib_key = f"{group_name}::{mode_info['mode']}"
                                source_info["libraries"][lib_key] = valid
                                source_info["metadata"][lib_key] = {
                                    "group": group_name,
                                    "mode": mode_info["mode"],
                                    "description": mode_info["description"],
                                    "guidance": mode_info["guidance"],
                                    "icon": mode_info["icon"],
                                    "count": len(valid)
                                }
                                print(f"Loaded {source_key}/{lib_key}: {len(valid)} fragments")
                                break
                else:
                    # For functional groups, use simple naming
                    name = filename.replace(".csv", "").replace("_", " ").title()
                    source_info["libraries"][name] = valid
                    print(f"Loaded {source_key}/{name}: {len(valid)} fragments")
    else:
        print(f"Warning: {folder} not found")
