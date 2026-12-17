# run-full.ps1 - start Cartograph with the full (download) profile.
#
# Every PMI method, Most 3D Products, and CARTOGRAPH_WORKERS heavy workers
# (6 when unset). Run from the repository root inside the cartograph conda
# environment: paths such as Background_Datasets/ are resolved relative to
# the working directory.

$env:CARTOGRAPH_PROFILE = "full"
uvicorn server:app
