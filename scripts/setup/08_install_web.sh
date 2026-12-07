#!/usr/bin/env bash
# Adds the web app libraries (FastAPI, Uvicorn) to the 'wesapp' environment.
set -euo pipefail
source "$HOME/miniforge3/etc/profile.d/conda.sh"
mamba install -y -q -n wesapp -c conda-forge fastapi uvicorn python-multipart httpx
conda activate wesapp
python -c "import fastapi, uvicorn; print('fastapi', fastapi.__version__, '| uvicorn', uvicorn.__version__)"
