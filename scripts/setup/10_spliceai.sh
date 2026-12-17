#!/usr/bin/env bash
# SpliceAI (Jaganathan et al. 2019, Cell 176:535) run locally on CPU, in its own conda env.
# Illumina's precomputed genome-wide scores need a BaseSpace login and ~80 GB, so instead the pipeline scores only
# the variants where a splice prediction can change the classification (see wesinterp spliceai-select).
#   bash scripts/setup/10_spliceai.sh
set -euo pipefail
source "$HOME/miniforge3/etc/profile.d/conda.sh"
ENV=spliceai
if ! conda env list | grep -q "^$ENV "; then
  conda create -y -n "$ENV" -c conda-forge -c bioconda python=3.10 pysam=0.22 pip
fi
conda activate "$ENV"
# SpliceAI 1.3.1 uses the Keras 2 API: TensorFlow 2.15 is the last release that ships it.
# spliceai imports pkg_resources, which setuptools removed in v81.
pip install --quiet "tensorflow-cpu==2.15.1" "spliceai==1.3.1" "setuptools<81"
python - <<'EOF'
import importlib.metadata as m
print("spliceai", m.version("spliceai"), "| tensorflow", m.version("tensorflow-cpu"))
EOF
echo "SpliceAI=1.3.1 (local CPU scoring, GENCODE v24 annotation bundled with the package)" > "$HOME/ngs-data/annotation/SPLICEAI_VERSION.txt"
