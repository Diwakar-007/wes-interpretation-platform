"""Paths and settings. Override the data folder with the WES_DATA environment variable."""

import os
from pathlib import Path

HOME = Path.home()
REPO = Path(__file__).resolve().parents[2]
DATA = Path(os.environ.get("WES_DATA", HOME / "ngs-data"))

WEB_DIR = Path(os.environ.get("WES_WEB_DIR", DATA / "web"))
JOBS_DIR = WEB_DIR / "jobs"
DB_PATH = WEB_DIR / "jobs.db"

ANNOTATION = DATA / "annotation"
FASTA = DATA / "refs" / "GRCh38" / "Homo_sapiens_assembly38.fasta"
HPO_DIR = ANNOTATION / "hpo"
LOEUF = ANNOTATION / "gnomad" / "gnomad.v4.1.constraint_metrics.tsv"
CLINVAR_VCF = ANNOTATION / "clinvar" / "clinvar.chr.vcf.gz"
CLINVAR_INDEX = ANNOTATION / "clinvar" / "clinvar_protein_index.tsv.gz"
VEP_CACHE = ANNOTATION / "vep_cache"
VEP_PLUGINS = ANNOTATION / "vep_plugins"
ALPHAMISSENSE = ANNOTATION / "alphamissense" / "AlphaMissense_hg38.tsv.gz"
REVEL = ANNOTATION / "revel" / "revel_grch38_chr.tsv.gz"

CONDA = HOME / "miniforge3"
VEP_ENV = CONDA / "envs" / "vep"
APP_ENV = CONDA / "envs" / "wesapp"
NGS_ENV = CONDA / "envs" / "ngs"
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

VEP_FORKS = 4
