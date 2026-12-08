#!/usr/bin/env bash
# Check that the slim VEP cache gives the same annotation as the full cache.
# Annotates N ClinVar variants of one chromosome with both caches and diffs the CSQ fields.
# Usage: bash deploy/compare_cache.sh [chrom=21] [n=1000] [slim cache root=~/ngs-data/deploy/bundle/annotation/vep_cache]
set -euo pipefail
CHR=${1:-21}; N=${2:-1000}
SLIM=${3:-$HOME/ngs-data/deploy/bundle/annotation/vep_cache}
FULL=$HOME/ngs-data/annotation/vep_cache
FASTA=$HOME/ngs-data/refs/GRCh38/Homo_sapiens_assembly38.fasta
T=$HOME/ngs-data/deploy/compare; mkdir -p "$T"
# shellcheck disable=SC1091
source "$HOME/miniforge3/etc/profile.d/conda.sh"; conda activate vep

# every k-th ClinVar record of the chromosome, INFO stripped
bcftools view -H -r "chr$CHR" "$HOME/ngs-data/annotation/clinvar/clinvar.chr.vcf.gz" \
  | awk -v n="$N" 'NR % 7 == 0 && c < n {c++; OFS="\t"; $8="."; print}' > "$T/body.txt"
{ printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'; cat "$T/body.txt"; } > "$T/in.vcf"

run() {   # $1 cache dir, $2 output
  nice -n 19 vep --input_file "$T/in.vcf" --format vcf --output_file "$2" --tab --force_overwrite --no_stats \
    --offline --cache --dir_cache "$1" --cache_version 116 --assembly GRCh38 --fasta "$FASTA" \
    --hgvs --symbol --mane --check_existing --af_gnomade --af_gnomadg --max_af \
    --flag_pick_allele_gene --pick_order mane_select,canonical,appris,tsl,biotype,ccds,rank,length \
    --fields Uploaded_variation,Location,Allele,SYMBOL,Consequence,HGVSc,Existing_variation,gnomADe_AF,gnomADg_AF,MAX_AF,CLIN_SIG,PICK
}
run "$FULL" "$T/full.tsv"
run "$SLIM" "$T/slim.tsv"
grep -v '^#' "$T/full.tsv" | sort > "$T/full.s"; grep -v '^#' "$T/slim.tsv" | sort > "$T/slim.s"
echo "variants: $(wc -l < "$T/in.vcf") lines in, annotation rows: full=$(wc -l < "$T/full.s") slim=$(wc -l < "$T/slim.s")"
# frequency columns (8-10) and consequence/HGVS (4-6) must match; Existing_variation (7) may lose bare rsIDs
diff <(cut -f1-6,8-11 "$T/full.s") <(cut -f1-6,8-11 "$T/slim.s") > "$T/diff.txt" && echo "IDENTICAL: consequence, HGVS, gnomAD AF, MAX_AF, ClinVar" \
  || { echo "DIFFERENCES: $(grep -c '^<' "$T/diff.txt") rows"; head -20 "$T/diff.txt"; }
echo "rows where only Existing_variation differs: $(diff <(cut -f7 "$T/full.s") <(cut -f7 "$T/slim.s") | grep -c '^<' || true)"
