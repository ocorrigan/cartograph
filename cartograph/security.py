"""
cartograph.security - the response headers a hosted deployment needs.

Owns the two Content-Security-Policies and the middleware that attaches them
along with the other defensive headers. server.py registers the middleware;
the policy text and the decision about which one applies live here.
"""

from fastapi import Request


# ── Security headers ─────────────────────────────────────────────────
# Defence in depth for a hosted deployment. The app's own pages get as strict
# a policy as their structure allows; the vendored Ketcher bundle gets its own,
# looser one because it is third-party code we do not modify.
#
# The pages have no inline <script> blocks and no inline on*= handlers: the
# markup names actions through data-on-* attributes, which static/actions.js
# binds. So script-src is 'self' alone, and the browser refuses any injected
# inline script, event handler or javascript: URL. That makes this header a
# real second line of defence behind the DOM-building in static/safe-dom.js.
# style-src keeps 'unsafe-inline' because the pages still carry style=""
# attributes and the vendored Plotly injects <style> elements; injected CSS
# cannot run script. What the rest of the policy buys: script can only be
# fetched from this origin, XHR/fetch cannot reach another origin to
# exfiltrate, plugins and <base> are refused, and the page can only be framed
# by itself.
CSP_APP = "; ".join([
    "default-src 'self'",
    # Plotly is vendored under static/vendor/, so no third-party script host
    # is needed; see the note in each page's head.
    "script-src 'self'",
    "style-src 'self' 'unsafe-inline'",
    # data: for canvas/Ketcher exports, blob: for the CSV and PDF downloads.
    "img-src 'self' data: blob:",
    "font-src 'self' data:",
    "connect-src 'self'",
    # The structure editor is framed from this same origin.
    "frame-src 'self'",
    "worker-src 'self' blob:",
    "frame-ancestors 'self'",
    "base-uri 'none'",
    "form-action 'self'",
    "object-src 'none'",
])

# Ketcher is a bundled third-party React app. It uses new Function() and
# WebAssembly, so it needs 'unsafe-eval'; scoping that to its own path keeps it
# out of the policy the app's own pages run under.
CSP_KETCHER = "; ".join([
    "default-src 'self'",
    "script-src 'self' 'unsafe-inline' 'unsafe-eval' 'wasm-unsafe-eval'",
    "style-src 'self' 'unsafe-inline'",
    "img-src 'self' data: blob:",
    "font-src 'self' data:",
    "connect-src 'self' data: blob:",
    "worker-src 'self' blob:",
    "frame-ancestors 'self'",
    "base-uri 'none'",
    "object-src 'none'",
])


async def security_headers(request: Request, call_next):
    response = await call_next(request)

    is_ketcher = request.url.path.startswith("/static/ketcher")
    response.headers["Content-Security-Policy"] = CSP_KETCHER if is_ketcher else CSP_APP

    # Stop a browser from second-guessing a declared Content-Type. Matters
    # most for /mol_image, which returns image/svg+xml: sniffed as a document
    # an SVG is a scripting context, and served as an image it is not.
    response.headers["X-Content-Type-Options"] = "nosniff"

    # SAMEORIGIN, not DENY: the app frames its own Ketcher page. The modern
    # equivalent is frame-ancestors above; this covers browsers that predate it.
    response.headers["X-Frame-Options"] = "SAMEORIGIN"
    response.headers["Referrer-Policy"] = "same-origin"
    response.headers["Cross-Origin-Opener-Policy"] = "same-origin"

    # StaticFiles sends validators (ETag, Last-Modified) but no freshness
    # policy, so a browser guesses one and can pair a new page with a stale
    # script for hours after a deploy. no-cache means revalidate, not don't
    # store: with the ETag an unchanged file costs a 304, and a changed one is
    # never served stale. Vendor files carry their version in the filename, so
    # they can be immutable; upgrading Plotly means a new filename.
    # API routes are left alone.
    path = request.url.path
    if path.startswith("/static/vendor/"):
        response.headers["Cache-Control"] = "public, max-age=31536000, immutable"
    elif path.startswith("/static/"):
        response.headers["Cache-Control"] = "no-cache"
    return response
