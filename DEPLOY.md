# Deploying Cartograph

## Build and run locally

Needs Docker (Docker Desktop on Windows). From the repository root:

```bash
docker build -t cartograph .
docker run --rm -p 7860:7860 cartograph
```

Open <http://localhost:7860>. The image runs the **web** profile by default
(10-conformer PMI methods, no Most 3D Products, 2 heavy workers). For the full
profile:

```bash
docker run --rm -p 7860:7860 -e CARTOGRAPH_PROFILE=full -e CARTOGRAPH_WORKERS=4 cartograph
```

The first build takes several minutes. It solves the conda environment and
then warms `fragment_cache/` inside the image. Later builds reuse the
environment layer unless `environment.yml` changes.

What goes into the image is set by `.dockerignore`, which lists what is
allowed in. Anything not listed there stays out.

## PMI reproducibility in the image

Run the reproducibility gate inside the container on each architecture that
will serve results (for example x86 locally and ARM on a server):

```bash
docker run --rm cartograph python Background_Datasets/precompute_datasets.py \
  --pmi-variants --files chembl_approved_drugs_1500.csv --limit 20 --out-dir /tmp/gate
```

Exit code 0 means every row matched `{stem}_pmi.csv` at 4 dp; exit code 2
means it did not, and the output lists the rows that differ.

## The hosted stack

`compose.yaml` runs two containers:

- **app:** the Cartograph image, web profile, listening only on
  `127.0.0.1:7860` with a read-only filesystem. Uvicorn's access log is off
  (`UVICORN_ACCESS_LOG=false`) because it records full URLs, including the
  SMILES in `/mol_image?smiles=…`.
- **caddy:** Caddy built with the
  [caddy-ratelimit](https://github.com/mholt/caddy-ratelimit) plugin
  (`deploy/caddy.Dockerfile`), on the host network, so it sees visitors' real
  addresses and reaches the app on 127.0.0.1, the only address uvicorn trusts
  `X-Forwarded-For` from.

`deploy/Caddyfile` provides:

| | |
|---|---|
| HTTPS | Certificate fetched and renewed automatically for `CARTOGRAPH_DOMAIN`; HTTP redirects to HTTPS; HSTS |
| Access | `CARTOGRAPH_ACCESS=private` (the default) asks for a username and password; `public` is open. Private with no password set refuses everyone |
| Internal routes | `/heavy_stats`, `/docs`, `/redoc`, `/openapi.json` answer 404 |
| Request size | Bodies over 20 MB refused with 413 (the app's own limit is 16 MB) |
| Rate limits | Per address: 120 POSTs a minute (all heavy work), 1,200 other non-static requests a minute; over the limit is 429 with `Retry-After` |
| Streaming | `flush_interval -1`, so NDJSON progress lines arrive as they are written |
| Compression | Static files only (Ketcher's 24 MB bundle goes out as about 7 MB) |
| Access log | `/data/logs/access.log` in the `caddy_data` volume, 14 days; `smiles` removed from query strings, IP addresses truncated, Referer dropped |

The rate limits need the plugin build of Caddy; a quick burst of requests
confirms they are active.

### Settings

```bash
cp deploy/env.example deploy/.env
docker run --rm caddy:2.11 caddy hash-password --plaintext 'a-password'
```

Put the domain, access mode, username and hash in `deploy/.env`. Keep the
single quotes around the hash: without them Compose reads its `$` signs as
variables and corrupts it. `deploy/.env` is gitignored.

## Server setup (Oracle Cloud, ARM)

Ports 80 and 443 must be open in both Oracle's security list and the
server's own iptables rules before Caddy can get a certificate.

## Updating a running deployment

```bash
deploy/deploy.sh             # git pull, rebuild, restart, wait until healthy
deploy/deploy.sh --rollback  # back to the image from the previous deploy
```

The script keeps the previous image as `cartograph:previous`. A rollback
changes the running image only, not the code checkout.

## Environment variables

| Variable | Image default | Notes |
|---|---|---|
| `CARTOGRAPH_PROFILE` | `web` | `web` or `full` |
| `CARTOGRAPH_WORKERS` | `2` | Clamped to 2 under `web` |
| `PORT` | `7860` | Port uvicorn listens on inside the container |
| `NUMBA_CACHE_DIR` | `/tmp/numba-cache` | Needed by umap-learn; must be writable |

The rest (`CARTOGRAPH_MAX_QUEUE`, `CARTOGRAPH_HEAVY_TIMEOUT`, …) are documented
in the README and can be passed with `-e`.
