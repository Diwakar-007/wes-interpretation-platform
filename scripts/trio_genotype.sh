#!/usr/bin/env bash
# Joint-genotype a trio from the pipeline's per-sample gVCFs (GATK CombineGVCFs + GenotypeGVCFs), so the parents
# get a genotype (with depth and GQ) at every site where any of the three has a variant.
#   bash scripts/trio_genotype.sh proband.g.vcf.gz father.g.vcf.gz mother.g.vcf.gz intervals.bed reference.fasta out.vcf.gz
# Then classify the proband with:  wesinterp classify ... --trio out.vcf.gz --proband P --father F --mother M
# Conda env 'ngs' (GATK 4, bcftools). ~10 minutes for an exome trio on a laptop.
set -euo pipefail
[ $# -eq 6 ] || { sed -n 2,6p "$0"; exit 1; }
P=$1; F=$2; M=$3; BED=$4; FASTA=$5; OUT=$6
TMP=$(mktemp -d "${OUT%.vcf.gz}.tmp.XXXX")
trap 'rm -rf "$TMP"' EXIT
# same 100 bp padding as the pipeline's calling intervals (params.interval_padding), so every proband call is covered
PAD=${PAD:-100}
gatk --java-options -Xmx4g CombineGVCFs -R "$FASTA" -L "$BED" -ip "$PAD" -V "$P" -V "$F" -V "$M" \
    -O "$TMP/combined.g.vcf.gz"
gatk --java-options -Xmx4g GenotypeGVCFs -R "$FASTA" -L "$BED" -ip "$PAD" -V "$TMP/combined.g.vcf.gz" \
    -O "$TMP/trio.vcf.gz"
# split multi-allelic sites and left-align, as the single-sample pipeline does, so keys match
bcftools norm -m -any -f "$FASTA" -Oz -o "$OUT" "$TMP/trio.vcf.gz"
bcftools index -t -f "$OUT"
echo "trio VCF: $OUT ($(bcftools view -H "$OUT" | wc -l) records; samples $(bcftools query -l "$OUT" | tr '\n' ' '))"
