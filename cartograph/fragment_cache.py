"""Content-addressed cache for validated fragment libraries.

The
tunables it reads - the cache directory, the on/off switch and the two
version numbers - live in cartograph.config, which is the single place they
may be changed.
"""

import hashlib
import json
import os
import tempfile

import rdkit
from rdkit import Chem

from cartograph.config import (
    CACHE_SCHEMA_VERSION,
    FRAGMENT_CACHE_DIR,
    USE_FRAGMENT_CACHE,
    VALIDATION_POLICY_VERSION,
)
from cartograph.io_utils import safe_read_csv


# ── Fragment validation cache ────────────────────────────────────────
# Validating every fragment SMILES with RDKit at startup is slow: the shipped
# libraries hold ~132,000 rows and a cold parse takes ~18 s, against ~0.1 s to
# read the cache. That is worth caching, and worth nothing else: this directory
# is disposable generated state. Deleting it is always safe, it is never a
# source of truth, and it is deliberately NOT in source control — a cache built
# against a different RDKit, or under an older validation rule, would otherwise
# be distributed as though it were data.
#
# Entries are keyed on a SHA-256 of the file's bytes, combined with the cache
# schema version, the validation-policy version and the RDKit version. A key
# of (size, int(mtime)) would miss an edit that keeps the file the same length
# within the same whole second — a one-character SMILES swap, say — and serve
# the stale fragment list indefinitely; nor could it see a change of RDKit
# that alters which SMILES parse.

# Bump when the *shape* of a cache record changes.

# Bump when the validation rule changes — what counts as a usable fragment —
# without the record shape changing. Both versions are part of the key, so a
# bump invalidates every entry without anyone needing to clear the directory.


def _validation_fingerprint():
    """Everything outside the file's own bytes that can change the answer."""
    return (f"schema={CACHE_SCHEMA_VERSION}"
            f";policy={VALIDATION_POLICY_VERSION}"
            f";rdkit={rdkit.__version__}")


def _file_content_hash(filepath):
    """SHA-256 of a file's bytes, read in chunks so a large CSV is not held in
    memory twice. Returns None if the file cannot be read."""
    digest = hashlib.sha256()
    try:
        with open(filepath, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                digest.update(chunk)
    except OSError:
        return None
    return digest.hexdigest()


def _cache_key(content_hash):
    """One value covering the file contents and every version that affects how
    they are interpreted. Any difference in any component misses the cache."""
    material = f"{_validation_fingerprint()};content={content_hash}"
    return hashlib.sha256(material.encode("utf-8")).hexdigest()


def _cache_path_for(filepath):
    safe = filepath.replace("/", "__").replace("\\", "__").replace(os.sep, "__")
    return os.path.join(FRAGMENT_CACHE_DIR, safe + ".json")


def _discard_cache_entry(cache_file):
    """Remove an unusable entry so it is not re-read on every start. A corrupt
    file left in place costs a full re-parse every time and never heals."""
    try:
        os.unlink(cache_file)
    except OSError:
        pass


def _read_cache_entry(cache_file, expected_key):
    """The cached fragment list, or None to force a fresh parse.

    Truncated, empty or otherwise unreadable JSON is treated as a miss and the
    file is deleted, so a damaged entry is rebuilt rather than trusted."""
    try:
        with open(cache_file, "r", encoding="utf-8") as fh:
            entry = json.load(fh)
    except (OSError, ValueError, UnicodeDecodeError):
        _discard_cache_entry(cache_file)
        return None

    if not isinstance(entry, dict):
        _discard_cache_entry(cache_file)
        return None
    if entry.get("key") != expected_key:
        return None                 # stale, not corrupt; the write replaces it

    valid = entry.get("valid")
    if not isinstance(valid, list):
        _discard_cache_entry(cache_file)
        return None
    return valid


def _write_cache_entry(cache_file, payload):
    """Write an entry atomically, and skip the write when the file already
    holds exactly this content.

    Atomic because the previous version opened the destination with mode "w",
    truncating it before writing: an interrupted start left a truncated JSON
    file behind. A temp file plus os.replace means a reader sees either the old
    entry or the new one, never a partial one. Returns True if it wrote."""
    serialised = json.dumps(payload, ensure_ascii=False, sort_keys=True)

    try:
        with open(cache_file, "r", encoding="utf-8") as fh:
            if fh.read() == serialised:
                return False        # unchanged; leave the file and its mtime alone
    except (OSError, ValueError, UnicodeDecodeError):
        pass

    try:
        os.makedirs(FRAGMENT_CACHE_DIR, exist_ok=True)
        fd, tmp_path = tempfile.mkstemp(dir=FRAGMENT_CACHE_DIR,
                                        prefix=".tmp-", suffix=".json")
        try:
            with os.fdopen(fd, "w", encoding="utf-8") as fh:
                fh.write(serialised)
                fh.flush()
                os.fsync(fh.fileno())
            os.replace(tmp_path, cache_file)   # atomic on POSIX and Windows
            return True
        except Exception:
            try:
                os.unlink(tmp_path)
            except OSError:
                pass
            return False
    except Exception:
        return False                # a cache write must never break startup


def load_fragment_file(filepath):
    """
    Return a list of validated {name, smiles} dicts for one fragment CSV, or
    None if the file is missing / unreadable / empty / has no valid molecules.

    Uses a content-addressed on-disk cache; see the notes above the constants.
    """
    content_hash = _file_content_hash(filepath)
    if content_hash is None:
        return None

    key = _cache_key(content_hash)
    cache_file = _cache_path_for(filepath)

    if USE_FRAGMENT_CACHE and os.path.exists(cache_file):
        cached = _read_cache_entry(cache_file, key)
        if cached is not None:
            return cached           # a hit writes nothing at all

    df = safe_read_csv(filepath, required_cols=["name", "smiles"])
    if df is None:
        return None

    valid = []
    for _, row in df.iterrows():
        smi = row["smiles"]
        if Chem.MolFromSmiles(smi) is not None:
            valid.append({"name": str(row["name"]), "smiles": str(smi)})

    if not valid:
        return None

    if USE_FRAGMENT_CACHE:
        _write_cache_entry(cache_file, {
            "key":            key,
            "schema":         CACHE_SCHEMA_VERSION,
            "policy":         VALIDATION_POLICY_VERSION,
            "rdkit":          rdkit.__version__,
            "content_sha256": content_hash,
            "source":         filepath,
            "valid":          valid,
        })

    return valid
