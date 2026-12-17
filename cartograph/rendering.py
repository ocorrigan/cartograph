"""Molecule drawing and SVG export: rasterising, sizing and validation.

The size
and pixel ceilings this module enforces are in cartograph.config, and are
the documented deployment limits - a hosted instance is sized by them.

Everything here is CPU-bound and belongs on a heavy worker, never inline in
an async handler.
"""

import io
import math
import re

import cairosvg
from fastapi.responses import JSONResponse

from cartograph.config import (
    COMBINE_SCALE,
    MAX_SVG_BYTES,
    MAX_SVG_DIM,
    MAX_SVG_PIXELS,
)
from cartograph.io_utils import _too_large
from cartograph.standardise import ANALYSIS, FRAGMENT, prepared_mol


def _render_mol_svg(smiles, width, height):
    """RDKit depiction. Runs on a heavy worker: coordinate generation and
    drawing are C++ calls that would otherwise block the event loop, and the
    gallery fires one request per structure."""
    from rdkit.Chem.Draw import rdMolDraw2D
    from rdkit.Chem import rdDepictor

    # Drawn from the standardised structure so the picture matches the
    # numbers beside it. A fragment is capped with hydrogen rather than
    # refused: the gallery has to be able to show a building block, and a
    # bare wildcard drawn as a star is not a depiction of anything.
    mol, _ = prepared_mol(smiles, ANALYSIS)
    if mol is None:
        mol, _ = prepared_mol(smiles, FRAGMENT)
    if mol is None:
        return None

    rdDepictor.SetPreferCoordGen(True)
    rdDepictor.Compute2DCoords(mol)

    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    drawer.drawOptions().addStereoAnnotation = True
    drawer.drawOptions().addAtomIndices = False
    drawer.drawOptions().bondLineWidth = 1.5
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


# ── SVG rendering (all of it on heavy workers) ───────────────────────
def _svg_to_pdf_bytes(svg_text):
    """One SVG to PDF. CairoSVG is a C library; this must not run inline."""
    return cairosvg.svg2pdf(bytestring=svg_text.encode("utf-8"))


def _combine_svgs_sync(svgs, sizes, cols, cell_w, cell_h, canvas_w, canvas_h, fmt):
    """
    Rasterise each SVG, tile them, and return (bytes, media_type).

    Renders one tile at a time, pasting and closing it immediately, so peak
    memory is the canvas plus a single tile rather than the canvas plus every
    tile — Pillow images hold their buffer until closed.
    """
    from PIL import Image

    combined = None
    try:
        combined = Image.new("RGB", (canvas_w, canvas_h), "white")
        for idx, (svg, (width, height)) in enumerate(zip(svgs, sizes)):
            # Explicit output size: CairoSVG is told exactly what was
            # validated instead of being left to scale the declared size.
            png_bytes = cairosvg.svg2png(
                bytestring=svg.encode("utf-8"),
                output_width=max(1, math.ceil(width * COMBINE_SCALE)),
                output_height=max(1, math.ceil(height * COMBINE_SCALE)),
            )
            with Image.open(io.BytesIO(png_bytes)) as tile:
                rgb = tile.convert("RGB") if tile.mode != "RGB" else tile
                try:
                    combined.paste(rgb, ((idx % cols) * cell_w, (idx // cols) * cell_h))
                finally:
                    if rgb is not tile:
                        rgb.close()
            del png_bytes

        buf = io.BytesIO()
        if fmt == "pdf":
            from reportlab.pdfgen import canvas as pdf_canvas
            from reportlab.lib.utils import ImageReader
            combined.save(buf, format="PNG")
            buf.seek(0)
            buf_pdf = io.BytesIO()
            page = pdf_canvas.Canvas(buf_pdf,
                                     pagesize=(combined.width, combined.height))
            page.drawImage(ImageReader(buf), 0, 0, combined.width, combined.height)
            page.save()
            return buf_pdf.getvalue(), "application/pdf"

        combined.save(buf, format="PNG")
        return buf.getvalue(), "image/png"
    finally:
        if combined is not None:
            combined.close()


# CSS absolute length units, in px. Percentages are deliberately absent: they
# are relative to a viewport this SVG does not have, so a percentage width is
# treated as "no intrinsic size" and resolved from the viewBox instead.
_CSS_UNITS_PX = {
    "":   1.0,
    "px": 1.0,
    "pt": 96.0 / 72.0,
    "pc": 16.0,
    "in": 96.0,
    "cm": 96.0 / 2.54,
    "mm": 96.0 / 25.4,
    "q":  96.0 / 101.6,
}

# The root <svg> element, found by a bounded scan of the document's head
# rather than by parsing it. Parsing to read two attributes would mean handing
# an untrusted document to an XML parser before we know how big it is, which
# is how entity-expansion ("billion laughs") turns a small body into a large
# allocation. A regex over the first slice does bounded work and cannot expand
# anything. CairoSVG still parses the document, but only once it has passed
# the size and geometry checks below.
_SVG_HEAD_BYTES = 65_536
_SVG_ROOT_RE = re.compile(r"<svg\b[^>]*>", re.IGNORECASE)
_SVG_ATTR_RE = re.compile(
    r"""\b(width|height|viewBox)\s*=\s*(?:"([^"]*)"|'([^']*)')""",
    re.IGNORECASE,
)
_LENGTH_RE = re.compile(r"^\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)\s*([a-z%]*)\s*$",
                        re.IGNORECASE)


def _parse_css_length(value):
    """One SVG length in px, or None if it is missing, relative, malformed,
    non-finite or not positive."""
    if not value:
        return None
    match = _LENGTH_RE.match(value)
    if not match:
        return None
    try:
        number = float(match.group(1))
    except ValueError:
        return None
    if not math.isfinite(number) or number <= 0:
        return None
    factor = _CSS_UNITS_PX.get(match.group(2).lower())
    if factor is None:              # '%' and any unknown unit
        return None
    size = number * factor
    return size if math.isfinite(size) and size > 0 else None


def svg_pixel_size(svg_text):
    """
    The intrinsic size of an SVG in CSS px, as (width, height, None), or
    (None, None, error_message) if it cannot be trusted.

    Prefers the width/height attributes and falls back to the viewBox, which
    is what a renderer does. An SVG with neither is unbounded — it would be
    rasterised at whatever default the renderer picks, so it is refused rather
    than guessed at.
    """
    head = svg_text[:_SVG_HEAD_BYTES]
    root = _SVG_ROOT_RE.search(head)
    if root is None:
        return None, None, "Not an SVG document, or its root element is too far in"

    attrs = {}
    for match in _SVG_ATTR_RE.finditer(root.group(0)):
        name = match.group(1).lower()
        attrs[name] = match.group(2) if match.group(2) is not None else match.group(3)

    width  = _parse_css_length(attrs.get("width"))
    height = _parse_css_length(attrs.get("height"))

    if width is None or height is None:
        view_box = attrs.get("viewbox")
        if not view_box:
            return None, None, (
                "SVG declares no usable width/height and no viewBox, so it has "
                "no bounded size"
            )
        parts = re.split(r"[\s,]+", view_box.strip())
        if len(parts) != 4:
            return None, None, "SVG viewBox is malformed"
        try:
            vb_width, vb_height = float(parts[2]), float(parts[3])
        except ValueError:
            return None, None, "SVG viewBox is malformed"
        if not (math.isfinite(vb_width) and math.isfinite(vb_height)):
            return None, None, "SVG viewBox is malformed"
        if vb_width <= 0 or vb_height <= 0:
            return None, None, "SVG viewBox has a non-positive size"
        width  = width  if width  is not None else vb_width
        height = height if height is not None else vb_height

    return width, height, None


def validate_svg(svg_text, index=None):
    """
    Check one SVG's byte size and declared geometry.

    Returns (width, height, None) or (None, None, JSONResponse). Nothing here
    rasterises: the whole point is to know how big the output would be before
    allocating any of it.
    """
    label = "SVG" if index is None else f"SVG {index + 1}"

    if not isinstance(svg_text, str):
        return None, None, JSONResponse(
            status_code=400, content={"error": f"{label} is not a string"}
        )

    byte_len = len(svg_text.encode("utf-8"))
    if byte_len > MAX_SVG_BYTES:
        return None, None, _too_large(
            f"{label} is {byte_len} bytes, above the {MAX_SVG_BYTES}-byte limit"
        )

    width, height, error = svg_pixel_size(svg_text)
    if error is not None:
        return None, None, JSONResponse(status_code=400, content={"error": f"{label}: {error}"})

    if width > MAX_SVG_DIM or height > MAX_SVG_DIM:
        return None, None, _too_large(
            f"{label} declares {width:.0f}x{height:.0f} px; the limit is "
            f"{MAX_SVG_DIM} px on an edge"
        )
    if width * height > MAX_SVG_PIXELS:
        return None, None, _too_large(
            f"{label} declares {width * height:.0f} pixels, above the "
            f"{MAX_SVG_PIXELS}-pixel limit"
        )
    return width, height, None
