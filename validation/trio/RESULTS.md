# Trio validation: GIAB Ashkenazi trio against truth

HG002 (son), HG003 (father), HG004 (mother): Agilent SureSelect v5 exomes processed by this pipeline, joint-genotyped
with `scripts/trio_genotype.sh`, and scored against the GIAB v4.2.1 benchmark of all three.

```bash
bash validation/trio/dv_trio.sh      # DeepVariant gVCFs (~50 min per sample) + GLnexus trio
bash validation/trio/evaluate.sh     # scores the GATK trio and, if present, the DeepVariant trio
```

## Method

- **Region.** The intersection of the three samples' evaluation BEDs (GIAB benchmark ∩ MANE coding exons ± 10 bp),
  33.74 Mb.
- **Truth de novo.** In HG002's truth VCF and in neither parent's truth VCF, after splitting and left-aligning: 13
  variants. In GIAB cell lines some of these will be cell-line mutations rather than germline de novo variants. For a
  caller test that makes no difference.
- **Labels.** Each proband PASS call gets the label `wesinterp.trio.inheritance()` gives it, before the gnomAD and
  20 bp cluster filters. Those filters need annotation, and here they would only remove calls.

## Results

| | GATK trio | DeepVariant trio (GLnexus `DeepVariant`) | DeepVariant trio (GLnexus `DeepVariantWES`) |
|---|---:|---:|---:|
| Proband PASS calls | 21,817 | 21,869 | 21,869 |
| of which true | 21,665 (99.3%) | 21,826 (99.8%) | 21,826 |
| Proband calls absent from the trio VCF | 0 | 66 | 241 (201 true) |
| Both parents | 12,388 | 12,253 | 12,253 |
| Paternal / maternal | 4,340 / 4,341 | 4,300 / 4,316 | 4,297 / 4,316 |
| Unknown | 728 (3.3%) | 982 (4.5%) | 989 (4.5%) |
| De novo called | 15 | 14 | 10 |
| True de novo found (of 13) | 12 | 12 | 9 |
| False de novo | 3 | 2 | 1 |
| Mendelian-error labels (true) | 5 (0) | 4 (0) | 4 (0) |
| Joint genotyping | 6.4 min | 1 min | 1 min |

DeepVariant: 53, 49 and 47 min for HG002, HG003 and HG004 (WES model, 4 shards, peak ~6.8 GB).

- **Same de novo calls.** GATK and DeepVariant (with the `DeepVariant` preset) find the same 12 true de novo variants,
  including DNMT3A p.Cys911Tyr (chr2:25234286 C>T). Both miss chr15:42147333 G>T: the mother has 4–5 reads, below the
  10-read minimum, so it is labelled unknown. False calls: GATK chr13:77070719, chr19:32999710 and chr2:232380227;
  DeepVariant chr12:106247519 and chr19:54222452.
- **Why GLnexus's exome preset was not used.** `DeepVariantWES` has stricter allele-quality thresholds for keeping
  an allele than the whole-genome preset. An allele called in one sample only, as a de novo variant is, must pass
  them on that sample's quality alone. The preset dropped 241 proband PASS calls (175 with QUAL < 20), 201 of them
  true. That included 3 of the 13 true de novo variants: chr19:45217677, chr2:240895786 and chr5:38511959, at QUAL
  24–34. The whole-genome preset (`DeepVariant`) keeps them, for one more false de novo call.
  `DeepVariant_unfiltered` gave the same de novo results as `DeepVariant`. `DeepVariantWES_MED_DP` needs gVCFs whose
  reference blocks all carry MED_DP, and these do not.
- **Why DeepVariant has more unknowns.** DeepVariant gives lower genotype qualities than GATK. 412 of its proband calls
  are below GQ 20 in the joint call, against 199 for GATK. For hom-ref parent calls with ≥ 10 reads, 45% have GQ 20–49
  (GATK: 3%; nearly all of GATK's are ≥ 50). The GQ ≥ 20 bar is the same for both callers; it was not tuned to this test set.
- **Reproducibility.** `scripts/trio_genotype.sh` on the same gVCFs gives the same genotypes as these validation trios:
  GATK 100,495 records, DeepVariant 93,677, 0 differing lines. It refuses to mix gVCFs from the two callers.
