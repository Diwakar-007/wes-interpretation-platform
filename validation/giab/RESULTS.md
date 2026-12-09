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
