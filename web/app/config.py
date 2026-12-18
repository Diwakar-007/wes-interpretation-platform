"""Paths and settings. Override the data folder with the WES_DATA environment variable.

Every path can also be overridden individually (used by the hosted Docker image, see deploy/space/).
"""

import os
from pathlib import Path

HOME = Path.home()
REPO = Path(__file__).resolve().parents[2]
DATA = Path(os.environ.get("WES_DATA", HOME / "ngs-data"))


def _path(env: str, default: Path) -> Path:
    return Path(os.environ[env]) if os.environ.get(env) else default


WEB_DIR = _path("WES_WEB_DIR", DATA / "web")
JOBS_DIR = WEB_DIR / "jobs"
DB_PATH = WEB_DIR / "jobs.db"

ANNOTATION = _path("WES_ANNOTATION", DATA / "annotation")
FASTA = _path("WES_FASTA", DATA / "refs" / "GRCh38" / "Homo_sapiens_assembly38.fasta")
HPO_DIR = ANNOTATION / "hpo"
LOEUF = ANNOTATION / "gnomad" / "gnomad.v4.1.constraint_metrics.tsv"
CLINVAR_VCF = ANNOTATION / "clinvar" / "clinvar.chr.vcf.gz"
CLINVAR_INDEX = ANNOTATION / "clinvar" / "clinvar_protein_index.tsv.gz"
VEP_CACHE = ANNOTATION / "vep_cache"
VEP_PLUGINS = ANNOTATION / "vep_plugins"
ALPHAMISSENSE = ANNOTATION / "alphamissense" / "AlphaMissense_hg38.tsv.gz"
REVEL = ANNOTATION / "revel" / "revel_grch38_chr.tsv.gz"

CONDA = _path("WES_CONDA", HOME / "miniforge3")
VEP_ENV = CONDA / "envs" / "vep"
APP_ENV = CONDA / "envs" / "wesapp"
NGS_ENV = CONDA / "envs" / "ngs"
SPLICEAI_ENV = CONDA / "envs" / "spliceai"
SPLICEAI_SCRIPT = REPO / "scripts" / "run_spliceai.sh"
NEXTFLOW = HOME / ".local" / "bin" / "nextflow"
PIPELINE_DIR = REPO / "pipeline"
NF_WORK_DIR = DATA / "work"

DEFAULT_BED = PIPELINE_DIR / "assets" / "chr21.bed"
DEMO_VCF = PIPELINE_DIR / "assets" / "known_variants_check.vcf"
DEMO = {
    "sample_id": "DEMO_CF",
    "sex": "Not provided",
    "indication": "Recurrent chest infections and poor weight gain since infancy; elevated sweat chloride.",
    "hpo_terms": "HP:0002110,HP:0001738,HP:0012236",
}

VEP_FORKS = int(os.environ.get("WES_VEP_FORKS", "4"))

# SpliceAI (CPU, ~75 variants/min with 3 workers): WES_SPLICEAI=auto (default: on if the env exists), 1 or 0
_SPLICEAI = os.environ.get("WES_SPLICEAI", "auto")
SPLICEAI = _SPLICEAI == "1" or (_SPLICEAI == "auto" and (SPLICEAI_ENV / "bin" / "python").exists())
SPLICEAI_WORKERS = int(os.environ.get("WES_SPLICEAI_WORKERS", "3"))

# CNVs (FASTQ jobs only: they need read depth): ExomeDepth against a reference panel of the same capture kit.
# WES_CNV=auto (default: on if the env and panel exist), 1 or 0. A sample from another kit fails the panel's
# correlation QC and its CNV calls are not reported.
CNV_ENV = CONDA / "envs" / "cnv"
CNV_PANEL = _path("WES_CNV_PANEL", ANNOTATION / "cnv" / "panel_agilent_v5")
CNV_TARGETS = ANNOTATION / "cnv" / "mane_cds_exons.bed"
_CNV = os.environ.get("WES_CNV", "auto")
CNV = _CNV == "1" or (_CNV == "auto" and (CNV_ENV / "bin" / "Rscript").exists()
                      and (CNV_PANEL / "panel.tsv").exists() and CNV_TARGETS.exists())

# ---------------------------------------------------------------- public (hosted) mode
# WES_PUBLIC=1 turns the app into a shared demo server: VCF uploads only, size limits, a
# private per-browser job list, a cached demo result and automatic deletion of old jobs.
PUBLIC = os.environ.get("WES_PUBLIC", "") == "1"
MAX_VCF_MB = int(os.environ.get("WES_MAX_VCF_MB", "40"))
MAX_VARIANTS = int(os.environ.get("WES_MAX_VARIANTS", "150000"))
MAX_QUEUED = int(os.environ.get("WES_MAX_QUEUED", "5"))
JOB_TTL_HOURS = float(os.environ.get("WES_JOB_TTL_HOURS", "24"))
# Text shown in the UI about how the hosted annotation differs from a full local install
ANNOTATION_NOTE = os.environ.get("WES_ANNOTATION_NOTE", "")
