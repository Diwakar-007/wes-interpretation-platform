#!/usr/bin/env bash
# Re-export the static showcase and check every file the frontend requests (optionally keep serving it).
# Usage: bash deploy/static/serve_local.sh [--keep]    -> http://localhost:8020
set -uo pipefail
cd "$(dirname "$0")/../.."
PY=$HOME/miniforge3/envs/wesapp/bin/python
$PY deploy/static/export_site.py || exit 1
SITE=$HOME/ngs-data/deploy/site
$PY -m http.server 8020 --directory "$SITE" > /dev/null 2>&1 &
PID=$!
sleep 1
for p in "" app.js app.css api/config.json api/jobs.json \
         api/jobs/5c1a00000001/job.json api/jobs/5c1a00000001/results.json api/jobs/5c1a00000001/report.pdf \
         api/jobs/b60020000001/report.html api/jobs/cf0000000001/variants.tsv \
         api/jobs/7a1000000001/results.json; do
  echo "$(curl -s -o /dev/null -w '%{http_code}' "localhost:8020/$p")  /$p"
done
grep -c EXOMELENS_STATIC "$SITE/index.html" | sed 's/^/static flag in index.html: /'
if [ "${1:-}" = "--keep" ]; then echo "serving http://localhost:8020 (Ctrl+C to stop)"; wait $PID; else kill $PID; fi
