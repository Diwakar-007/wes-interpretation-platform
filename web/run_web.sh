#!/usr/bin/env bash
# Starts the web app.  Usage: bash web/run_web.sh            -> http://localhost:8000
#                             bash web/run_web.sh test       -> run API tests
set -euo pipefail
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate wesapp
cd "$(dirname "$0")"
if [ "${1:-}" = "test" ]; then
  shift
  python -m pytest -q tests "$@"
else
  exec uvicorn app.main:app --host 0.0.0.0 --port "${PORT:-8000}"
fi
