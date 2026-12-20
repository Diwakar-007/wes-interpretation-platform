#!/usr/bin/env bash
# Build the showcase examples and print a summary of each.
set -euo pipefail
cd "$(dirname "$0")/../.."
PY=$HOME/miniforge3/envs/wesapp/bin/python
$PY deploy/static/make_examples.py "$@" 2>&1 | grep -E '^(==|  \[|examples|Traceback|  File|[A-Za-z]+Error)' || true
for id in cf0000000001 b60020000001 5c1a00000001 7a1000000001; do
  f=$HOME/ngs-data/deploy/examples/jobs/$id/output/result.acmg.json
  [ -f "$f" ] || continue
  echo "## $id"
  $PY deploy/static/inspect_case.py "$f" 3 | sed -n '1,8p;/All P/,$p'
done
