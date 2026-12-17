"""
cartograph.io_utils - reading input and shaping refusals.

Defensive CSV reading for the data files loaded at startup, filename
sanitising for Content-Disposition headers, and the bounded request-body
reader the export endpoints use so a body is never buffered past its limit.
"""

import os
import re

import pandas as pd
from fastapi.responses import JSONResponse

from cartograph.config import MAX_DOWNLOAD_NAME


def safe_read_csv(path, required_cols=None, **kwargs):
    """
    Read a CSV defensively. Returns a DataFrame, or None if the file is
    missing, unreadable, empty, or lacks required columns. Never raises —
    a single bad data file must not crash server startup.
    """
    if not os.path.exists(path):
        print(f"Warning: {path} not found; skipping")
        return None
    try:
        df = pd.read_csv(path, **kwargs)
    except Exception as e:
        print(f"Warning: failed to read {path} ({e}); skipping")
        return None
    if df.empty:
        print(f"Warning: {path} is empty; skipping")
        return None
    if required_cols:
        missing = [c for c in required_cols if c not in df.columns]
        if missing:
            print(f"Warning: {path} missing columns {missing}; skipping")
            return None
    return df

def _sanitize_filename(name):
    """
    Make a name safe to interpolate into a Content-Disposition header.

    Removes quotes, path separators and control characters (CR/LF especially —
    they would split the header), then trims leading and trailing dots so the
    result cannot read as a relative path or a hidden file, and bounds the
    length. Mirrors safeFilename() in static/safe-dom.js, which does the same
    job for names the browser generates. Falls back to a default if nothing
    usable is left.
    """
    cleaned = re.sub(r'[\x00-\x1f\x7f"/\\:*?<>|]', "", str(name))
    cleaned = re.sub(r"\s+", "_", cleaned).strip("._ ")
    return cleaned[:MAX_DOWNLOAD_NAME] or "download"

# ── SVG export hardening ─────────────────────────────────────────────
def _too_large(message):
    """Every size refusal on the export endpoints answers the same way, so a
    client can treat 413 as 'you sent too much' without parsing prose."""
    return JSONResponse(status_code=413, content={"error": message})

async def read_body_limited(request, limit):
    """
    Buffer a request body, refusing to hold more than `limit` bytes.

    Returns (body_bytes, None) or (None, JSONResponse). Reading the stream in
    chunks and stopping at the limit is the point: request.json() and
    request.form() both materialise the entire body first, so any check written
    after them has already lost. A Content-Length that is absent or lies is
    handled too, because this counts what actually arrives.
    """
    declared = request.headers.get("content-length")
    if declared is not None:
        try:
            if int(declared) > limit:
                return None, _too_large(
                    f"Request body exceeds the {limit}-byte limit"
                )
        except ValueError:
            return None, _too_large("Malformed Content-Length header")

    chunks, total = [], 0
    async for chunk in request.stream():
        total += len(chunk)
        if total > limit:
            return None, _too_large(f"Request body exceeds the {limit}-byte limit")
        chunks.append(chunk)
    return b"".join(chunks), None
