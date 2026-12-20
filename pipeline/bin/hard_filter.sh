#!/usr/bin/env bash
# Hard filters for a single-sample exome VCF. Failing variants are kept, tagged in FILTER; multi-allelic sites are
# split and indels left-aligned.
#   hard_filter.sh <in.vcf.gz> <reference.fasta> <out.vcf.gz>
#
# Thresholds were tuned on the GIAB HG002 exome and tested on HG003, HG004 and HG005 (validation/giab/filters):
# F1 0.958-0.962 -> 0.969-0.973 for SNVs and 0.871-0.905 -> 0.886-0.926 for indels on the held-out samples,
# against GATK's generic hard filters. Compared with those, SOR > 3 and MQ < 40 are dropped for SNVs (in these exomes
# they removed more true than false calls), QD is raised, and heterozygous calls with a low alternate-allele
# fraction are filtered (AB: most false calls with no true variant at the site).
set -euo pipefail
in=$1; fasta=$2; out=$3
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

gatk SelectVariants -V "$in" -select-type SNP -O "$tmp/snps.vcf.gz"
gatk SelectVariants -V "$in" -select-type INDEL -select-type MIXED -O "$tmp/indels.vcf.gz"

gatk VariantFiltration -V "$tmp/snps.vcf.gz" -O "$tmp/snps.filt.vcf.gz" \
    -filter "QD < 3.5"              --filter-name "QD3.5" \
    -filter "QUAL < 30.0"           --filter-name "QUAL30" \
    -filter "FS > 60.0"             --filter-name "FS60" \
    -filter "MQRankSum < -5.0"      --filter-name "MQRankSum-5" \
    -filter "ReadPosRankSum < -8.0" --filter-name "ReadPosRankSum-8"

gatk VariantFiltration -V "$tmp/indels.vcf.gz" -O "$tmp/indels.filt.vcf.gz" \
    -filter "QD < 4.5"               --filter-name "QD4.5" \
    -filter "QUAL < 80.0"            --filter-name "QUAL80" \
    -filter "FS > 200.0"             --filter-name "FS200" \
    -filter "MQRankSum < -5.5"       --filter-name "MQRankSum-5.5" \
    -filter "ReadPosRankSum < -20.0" --filter-name "ReadPosRankSum-20"

gatk MergeVcfs -I "$tmp/snps.filt.vcf.gz" -I "$tmp/indels.filt.vcf.gz" -O "$tmp/merged.vcf.gz"

# split, left-align, then the allele-balance filter on heterozygous calls (alt reads / (ref + alt reads))
bcftools norm -m -any -f "$fasta" -Ou "$tmp/merged.vcf.gz" \
  | bcftools filter -m+ -s AB0.2 -Ou \
      -e 'TYPE="snp" && GT="het" && FMT/AD[0:1] < 0.2 * (FMT/AD[0:0] + FMT/AD[0:1])' \
  | bcftools filter -m+ -s AB0.25 -Oz -o "$out" \
      -e 'TYPE!="snp" && GT="het" && FMT/AD[0:1] < 0.25 * (FMT/AD[0:0] + FMT/AD[0:1])'
bcftools index -t -f "$out"
