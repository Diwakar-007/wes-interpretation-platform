# Shared settings for the GIAB HG002 benchmark (sourced by the other scripts).
GIAB_DIR="$HOME/ngs-data/validation/giab"
RAW="$GIAB_DIR/raw"
TRUTH="$GIAB_DIR/truth"
REGIONS="$GIAB_DIR/regions"
FASTQ="$GIAB_DIR/fastq"
BENCH="$GIAB_DIR/benchmark"
RUN_DIR="$HOME/ngs-data/runs/giab_hg002"
REF="$HOME/ngs-data/refs/GRCh38/Homo_sapiens_assembly38.fasta"

GIAB_FTP="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab"
# HG002 exome: Oslo University Hospital, Agilent SureSelect Human All Exon v5, HiSeq 2500 2x125 bp
EXOME_BAM_URL="$GIAB_FTP/data/AshkenazimTrio/HG002_NA24385_son/OsloUniversityHospital_Exome/151002_7001448_0359_AC7F6GANXX_Sample_HG002-EEogPU_v02-KIT-Av5_AGATGTAC_L008.posiSrt.markDup.bam"
TRUTH_URL="$GIAB_FTP/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38"
TRUTH_VCF="HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
TRUTH_BED="HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
MANE_DIR_URL="https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current"

HAPPY_IMAGE="jmcdani20/hap.py:v0.3.12"
TARGET_READ_PAIRS=30000000      # downsample to ~30 M pairs (~100x mean target depth), laptop-friendly
SEED=42

source "$HOME/miniforge3/etc/profile.d/conda.sh"
