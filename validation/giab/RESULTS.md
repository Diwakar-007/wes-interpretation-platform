# GIAB HG002 benchmark

Run completed 2026-12-08. Reproduce with `bash validation/giab/run_all.sh` (about 4 h on a 4-core laptop: FASTQ conversion to hap.py took 3 h 46 min).

## Setup

| | |
|---|---|
| Sample | HG002 (NA24385), GIAB Ashkenazi son |
| Data | Oslo University Hospital exome: Agilent SureSelect Human All Exon v5, HiSeq 2500, 2×125 bp, hg19 BAM converted back to FASTQ |
| Downsampling | 39.86% of reads (`samtools view --subsample 0.3986 --subsample-seed 42`), about 30 M read pairs |
| Pipeline | This repository, from FASTQ: fastp → BWA-MEM → MarkDuplicates → BQSR → HaplotypeCaller (scattered gVCF) → GenotypeGVCFs → GATK hard filters |
| Calling intervals | MANE Select CDS ±10 bp (37.2 Mb) |
| Truth | GIAB v4.2.1 GRCh38 small variants |
| Evaluation region | MANE CDS ±10 bp ∩ GIAB high-confidence regions, chr1–22 (34.4 Mb) |
| Comparison | hap.py v0.3.12 (`--pass-only`) |
| Coverage | 91.7% of evaluated bases ≥ 20x (mosdepth, MAPQ ≥ 20) |

## Results

| Region | Type | TP | FN | FP | Recall | Precision | F1 |
|---|---|---:|---:|---:|---:|---:|---:|
| Evaluated CDS | SNV | 21,122 | 1,304 | 408 | 0.9419 | 0.9810 | 0.9611 |
| | Indel | 703 | 112 | 102 | 0.8626 | 0.8736 | 0.8681 |
| CDS ≥ 20x | SNV | 19,612 | 354 | 301 | 0.9823 | 0.9849 | 0.9836 |
| | Indel | 563 | 23 | 65 | 0.9608 | 0.8968 | 0.9277 |

## Error profile

From hap.py `extended.csv`, made with `python validation/giab/error_profile.py <benchmark dir>`:

| Region | Type | FP: genotype error | FP: allele error | FP: site has no true variant | FN: missed entirely |
|---|---|---:|---:|---:|---:|
| Evaluated CDS | SNV | 52 | 23 | 333 | 1,252 |
| | Indel | 16 | 27 | 59 | 96 |
| CDS ≥ 20x | SNV | 16 | 17 | 268 | 338 |
| | Indel | 6 | 17 | 42 | 17 |

## Interpretation

- **Recall is limited by coverage.** Restricting to ≥ 20x removes 73% of the SNV false negatives. The evaluation
  region is all MANE coding exons, not the v5 kit's own targets (the kit's GRCh38 BED needs a vendor login), so
  poorly captured exons count against recall.
- **Most false positives are calls at sites with no true variant.** Genotype and allele errors are rare. The query Ti/Tv ratio (2.44) is
  below the truth set (3.15), which marks the extra calls as artifacts. They pass because the pipeline uses
  GATK hard filters: VQSR needs many samples. Possible next steps: a CNN or DeepVariant-style model filter, or
  tighter QD/FS thresholds tuned on this benchmark (with a second sample held out to avoid overfitting).
- Results are for a 2015 exome at moderate depth. A modern capture at 100x would score higher with the same pipeline.

The tables above are for the GATK default hard filters the pipeline used until 2026-12-20. Both suggested next steps
were done; results below.

## Tuned hard filters (2026-12-20)

`validation/giab/filters/`: `01_label.sh` runs hap.py without `--pass-only` on four GIAB exomes from the same kit
(HG002 above; HG003, HG004, HG005 processed by this pipeline for the CNV panel) to label every call; `02_tune.py`
tunes the thresholds by coordinate ascent on HG002 only; `03_apply.sh` re-filters all four with the pipeline's own
script (`pipeline/bin/hard_filter.sh`) and benchmarks the PASS calls. Evaluation region per sample: MANE CDS ±10 bp ∩
that sample's GIAB v4.2.1 benchmark region, chr1–22.

| Sample | Type | TP | FN | FP | Recall | Precision | F1 |
|---|---|---:|---:|---:|---:|---:|---:|
| HG002 (tuning) | SNV | 21,416 | 1,010 | 246 | 0.9550 | 0.9886 | 0.9715 |
| | Indel | 687 | 128 | 44 | 0.8429 | 0.9400 | 0.8888 |
| HG003 | SNV | 21,309 | 947 | 227 | 0.9575 | 0.9895 | 0.9732 |
| | Indel | 644 | 128 | 42 | 0.8342 | 0.9388 | 0.8834 |
| HG004 | SNV | 21,291 | 1,018 | 224 | 0.9544 | 0.9896 | 0.9717 |
| | Indel | 659 | 110 | 37 | 0.8570 | 0.9469 | 0.8997 |
| HG005 | SNV | 21,231 | 1,129 | 206 | 0.9495 | 0.9904 | 0.9695 |
| | Indel | 606 | 80 | 23 | 0.8834 | 0.9636 | 0.9217 |
| HG002, CDS ≥ 20x | SNV | 19,738 | 228 | 122 | 0.9886 | 0.9939 | 0.9912 |
| | Indel | 557 | 29 | 32 | 0.9505 | 0.9459 | 0.9482 |

F1 with the GATK default filters on the same regions: SNV 0.961 / 0.962 / 0.961 / 0.958 and indel 0.871 / 0.871 /
0.893 / 0.905 (HG002 / HG003 / HG004 / HG005); HG002 ≥ 20x SNV 0.984, indel 0.928. The thresholds generalise: every
held-out sample improves by about +0.011 SNV F1 and +0.007 to +0.017 indel F1.

## DeepVariant (2026-12-20)

`validation/giab/deepvariant/run_deepvariant.sh`: DeepVariant 1.6.1, WES model, CPU, 4 shards, on the same final
BAMs, calling region MANE CDS ±10 bp padded by 100 bp; same evaluation regions as above.

| Sample | Type | TP | FN | FP | Recall | Precision | F1 | Run time |
|---|---|---:|---:|---:|---:|---:|---:|---|
| HG002 | SNV | 21,585 | 841 | 100 | 0.9625 | 0.9954 | 0.9787 | 57 min |
| | Indel | 727 | 88 | 28 | 0.8920 | 0.9635 | 0.9264 | |
| HG003 | SNV | 21,450 | 806 | 98 | 0.9638 | 0.9955 | 0.9794 | 62 min |
| | Indel | 695 | 77 | 28 | 0.9003 | 0.9616 | 0.9299 | |
| HG004 | SNV | 21,479 | 830 | 114 | 0.9628 | 0.9947 | 0.9785 | 70 min |
| | Indel | 695 | 74 | 23 | 0.9038 | 0.9687 | 0.9351 | |
| HG005 | SNV | 21,432 | 928 | 88 | 0.9585 | 0.9959 | 0.9768 | 49 min |
| | Indel | 628 | 58 | 14 | 0.9155 | 0.9784 | 0.9459 | |

Run times overlap with other jobs on the same 8-core laptop (hap.py runs in parallel), so they are approximate.

DeepVariant beats the tuned hard filters on every sample, for SNVs and even more for indels, with fewer false
positives and fewer misses. Cost on this laptop: about an hour per exome on 4 cores, and the calling step peaked at
6.8 GB of memory. It is available as `--caller deepvariant`; GATK stays the default because trio joint genotyping
(`scripts/trio_genotype.sh`) needs HaplotypeCaller gVCFs.
