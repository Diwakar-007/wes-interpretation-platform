#!/usr/bin/env bash
# Container entry point: fetch the annotation bundle, start the web app, pre-run the demo case.
set -euo pipefail
: "${BUNDLE_REPO:?Set the BUNDLE_REPO variable in the Space settings (e.g. your-name/exomelens-data)}"

PY=/opt/conda/envs/wesapp/bin/python
echo "[start] downloading annotation bundle from $BUNDLE_REPO"
"$PY" /app/deploy/space/fetch_bundle.py "$BUNDLE_REPO" "$WES_DATA"

# Pre-run the demo once in the background so the first visitor sees a finished result
(
  for _ in $(seq 60); do curl -sf http://127.0.0.1:7860/api/health >/dev/null && break; sleep 2; done
  curl -sf -X POST http://127.0.0.1:7860/api/demo >/dev/null && echo "[start] demo job queued"
) &

echo "[start] starting web app"
exec /opt/conda/envs/wesapp/bin/uvicorn app.main:app --app-dir /app/web --host 0.0.0.0 --port 7860 \
     --proxy-headers --forwarded-allow-ips='*'
