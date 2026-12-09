#!/usr/bin/env bash
# Re-export the static showcase, publish it to Hugging Face and check the live URL.
# Usage: bash deploy/static/release.sh
set -euo pipefail
cd "$(dirname "$0")/../.."
PY=$HOME/miniforge3/envs/wesapp/bin/python
$PY deploy/static/export_site.py | tail -1
$PY deploy/publish.py static | tail -1
sleep 15
bash deploy/static/check_live.sh
