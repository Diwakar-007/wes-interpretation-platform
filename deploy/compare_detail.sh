#!/usr/bin/env bash
# After compare_cache.sh: are the variants whose annotation differs all outside the exon window?
set -euo pipefail
T=$HOME/ngs-data/deploy/compare
BED=${1:-$HOME/ngs-data/deploy/bundle/regions/ensembl116_exons_pad100.bed}
BEDTOOLS=$HOME/miniforge3/envs/ngs/bin/bedtools
# variants with any difference in columns 1-6,8-11
{ diff <(cut -f1-6,8-11 "$T/full.s") <(cut -f1-6,8-11 "$T/slim.s") || true; } | grep '^[<>]' | cut -c3- | cut -f2 | sort -u \
  | sed 's/^chr//; s/[:-]/\t/g' | awk 'BEGIN{OFS="\t"} {e=(NF>=3?$3:$2); print $1,$2-1,e}' | sort -k1,1 -k2,2n > "$T/diff_sites.bed"
echo "distinct differing sites: $(wc -l < "$T/diff_sites.bed")"
echo "  of which inside exons +/-100 bp: $("$BEDTOOLS" intersect -u -a "$T/diff_sites.bed" -b "$BED" | wc -l)"
"$BEDTOOLS" intersect -u -a "$T/diff_sites.bed" -b "$BED" | head -5
# what do the Existing_variation-only differences lose?
paste <(cut -f7 "$T/full.s") <(cut -f7 "$T/slim.s") | awk -F'\t' '$1!=$2' \
  | awk -F'\t' '{n=split($1,a,","); for(i=1;i<=n;i++) if(index(","$2",", ","a[i]",")==0) {p=a[i]; sub(/[0-9]+$/,"",p); c[p]++}} END{for(k in c) print "  lost ID prefix " k ": " c[k]}'
