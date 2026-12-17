#!/bin/sh
# deploy.sh - update the hosted Cartograph on the server.
#
#   deploy/deploy.sh             pull, rebuild, restart, wait until healthy
#   deploy/deploy.sh --rollback  go back to the image from the last deploy
#
# Run from anywhere on the server; it works from the repository root.
# Needs Docker with the compose plugin, and deploy/.env (see env.example).

set -eu
cd "$(dirname "$0")/.."

if [ ! -f deploy/.env ]; then
    echo "deploy/.env is missing: copy deploy/env.example to deploy/.env and fill it in." >&2
    exit 1
fi

wait_healthy() {
    # The image's HEALTHCHECK polls /app_config. Allow 5 minutes.
    id=$(docker compose ps -q app)
    i=0
    while [ $i -lt 60 ]; do
        status=$(docker inspect -f '{{.State.Health.Status}}' "$id" 2>/dev/null || echo starting)
        if [ "$status" = healthy ]; then
            echo "app is healthy"
            return 0
        fi
        i=$((i + 1))
        sleep 5
    done
    echo "app did not become healthy; recent logs:" >&2
    docker compose logs --tail 40 app >&2
    return 1
}

if [ "${1:-}" = "--rollback" ]; then
    if ! docker image inspect cartograph:previous >/dev/null 2>&1; then
        echo "no cartograph:previous image to roll back to" >&2
        exit 1
    fi
    docker tag cartograph:previous cartograph:latest
    docker compose up -d --no-build app
    wait_healthy
    echo "rolled back to the previous image; the code checkout is unchanged"
    exit 0
fi

git pull --ff-only

# Keep the running image so --rollback has something to return to.
if docker image inspect cartograph:latest >/dev/null 2>&1; then
    docker tag cartograph:latest cartograph:previous
fi

docker compose build
docker compose up -d
wait_healthy

# Remove dangling layers left by the rebuild (not tagged images).
docker image prune -f >/dev/null
echo "deployed $(git rev-parse --short HEAD)"
