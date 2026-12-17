"""
cartograph — the Cartograph backend, split into modules by concern.

server.py is the FastAPI application: it owns the routes, the request
models and the middleware registrations. Everything that is not a route lives
here, and server.py imports what it needs from these modules.
"""

__version__ = "1.0.0"
