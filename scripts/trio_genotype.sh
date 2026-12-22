#!/usr/bin/env bash
# Joint-genotype a trio from the pipeline's per-sample gVCFs, so the parents get a genotype (with depth and GQ) at
# every site where any of the three has a variant.
#   bash scripts/trio_genotype.sh proband.g.vcf.gz father.g.vcf.gz mother.g.vcf.gz intervals.bed reference.fasta out.vcf.gz
# Then classify the proband with:  wesinterp classify ... --trio out.vcf.gz --proband P --father F --mother M
# HaplotypeCaller gVCFs (the default caller): GATK CombineGVCFs + GenotypeGVCFs, ~10 minutes for an exome trio.
# DeepVariant gVCFs (--caller deepvariant, *.dv.g.vcf.gz): GLnexus (Docker), a few minutes. Its DeepVariant
# preset, not DeepVariantWES: the WES preset drops low-quality alleles seen in one sample only, which loses de novo
# variants (validation/trio). Override with GLNEXUS_CONFIG. The caller is read from the gVCF headers; all three must
# come from the same one.
# Conda env 'ngs' (GATK 4, bcftools).
set -euo pipefail
[ $# -eq 6 ] || { sed -n 2,11p "$0"; exit 1; }
P=$1; F=$2; M=$3; BED=$4; FASTA=$5; OUT=$6
TMP=$(mktemp -d "${OUT%.vcf.gz}.tmp.XXXX")
trap 'rm -rf "$TMP"' EXIT
# same 100 bp padding as the pipeline's calling intervals (params.interval_padding), so every proband call is covered
PAD=${PAD:-100}
GLNEXUS_IMAGE=${GLNEXUS_IMAGE:-ghcr.io/dnanexus-rnd/glnexus:v1.4.1}
GLNEXUS_CONFIG=${GLNEXUS_CONFIG:-DeepVariant}

# not grep -q: it exits at the first match, bcftools gets SIGPIPE and pipefail turns the match into a failure
caller() { if bcftools view -h "$1" | grep '^##DeepVariant_version' > /dev/null; then echo deepvariant; else echo gatk; fi; }
C=$(caller "$P")
for g in "$F" "$M"; do
  [ "$(caller "$g")" = "$C" ] || { echo "error: $P is a $C gVCF but $g is not; joint-call gVCFs from one caller" >&2; exit 1; }
done

if [ "$C" = gatk ]; then
  gatk --java-options -Xmx4g CombineGVCFs -R "$FASTA" -L "$BED" -ip "$PAD" -V "$P" -V "$F" -V "$M" \
      -O "$TMP/combined.g.vcf.gz"
  gatk --java-options -Xmx4g GenotypeGVCFs -R "$FASTA" -L "$BED" -ip "$PAD" -V "$TMP/combined.g.vcf.gz" \
      -O "$TMP/trio.vcf.gz"
else
  # GLnexus reads the gVCFs and the BED inside the container: copy them into one mounted folder
  awk -v p="$PAD" 'BEGIN{OFS="\t"} !/^(#|track|browser)/ {s=$2-p; if (s<0) s=0; print $1, s, $3+p}' "$BED" \
    | sort -k1,1V -k2,2n | bedtools merge > "$TMP/regions.bed"
  for i in P F M; do
    src=${!i}; cp "$src" "$TMP/$i.g.vcf.gz"
    if [ -e "$src.tbi" ]; then cp "$src.tbi" "$TMP/$i.g.vcf.gz.tbi"; else bcftools index -t "$TMP/$i.g.vcf.gz"; fi
  done
  docker run --rm -u "$(id -u):$(id -g)" -v "$TMP:/work" -w /work "$GLNEXUS_IMAGE" \
    glnexus_cli --config "$GLNEXUS_CONFIG" --bed /work/regions.bed --mem-gbytes "${GLNEXUS_MEM_GB:-4}" \
      --threads "${GLNEXUS_THREADS:-4}" /work/P.g.vcf.gz /work/F.g.vcf.gz /work/M.g.vcf.gz \
    > "$TMP/trio.bcf" 2> "$TMP/glnexus.log" || { tail -20 "$TMP/glnexus.log" >&2; exit 1; }
  bcftools view -Oz -o "$TMP/trio.vcf.gz" "$TMP/trio.bcf"
fi
# split multi-allelic sites and left-align, as the single-sample pipeline does, so keys match
bcftools norm -m -any -f "$FASTA" -Oz -o "$OUT" "$TMP/trio.vcf.gz"
bcftools index -t -f "$OUT"
echo "trio VCF ($C): $OUT ($(bcftools view -H "$OUT" | wc -l) records; samples $(bcftools query -l "$OUT" | tr '\n' ' '))"
