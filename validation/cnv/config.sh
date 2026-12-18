# Shared settings for the CNV reference panel and validation (sourced by the other scripts).
# Panel: the GIAB exomes sequenced with HG002 (Oslo University Hospital, Agilent SureSelect v5,
# HiSeq 2500, same flowcell lane). ExomeDepth needs references from the same kit and batch.
source "$(dirname "${BASH_SOURCE[0]}")/../giab/config.sh"
CNV_DIR="${CNV_DIR:-$HOME/ngs-data/validation/cnv}"
PANEL_RAW="$CNV_DIR/raw"
PANEL_FASTQ="$CNV_DIR/fastq"
PANEL_RUN="$HOME/ngs-data/runs/giab_panel"
CNV_PANEL="${CNV_PANEL:-$HOME/ngs-data/annotation/cnv/panel_agilent_v5}"    # ExomeDepth reference panel (--cnv_panel)
OSLO="$GIAB_FTP/data"
# sample  sex  path under $OSLO
PANEL_SAMPLES=(
  "HG003 Male AshkenazimTrio/HG003_NA24149_father/OsloUniversityHospital_Exome/151002_7001448_0359_AC7F6GANXX_Sample_HG003-EEogPU_v02-KIT-Av5_TCTTCACA_L008.posiSrt.markDup.bam"
  "HG004 Female AshkenazimTrio/HG004_NA24143_mother/OsloUniversityHospital_Exome/151002_7001448_0359_AC7F6GANXX_Sample_HG004-EEogPU_v02-KIT-Av5_CCGAAGTA_L008.posiSrt.markDup.bam"
  "HG005 Male ChineseTrio/HG005_NA24631_son/OsloUniversityHospital_Exome/151002_7001448_0359_AC7F6GANXX_Sample_HG005-EEogPU_v02-KIT-Av5_CGCATACA_L008.posiSrt.markDup.bam"
)
