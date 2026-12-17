#!/bin/sh
# run-web.sh - start Cartograph with the web (hosted) profile.
#
# Only the 10-conformer PMI methods, no Most 3D Products, and at most two
# heavy workers. Run from the repository root: paths such as
# Background_Datasets/ are resolved relative to the working directory.
# PORT defaults to 7860.

CARTOGRAPH_PROFILE=web CARTOGRAPH_WORKERS=2 exec uvicorn server:app --host 0.0.0.0 --port ${PORT:-7860}
