# ExomeLens: WES interpretation platform

[![CI](https://github.com/Diwakar-007/wes-interpretation-platform/actions/workflows/ci.yml/badge.svg)](https://github.com/Diwakar-007/wes-interpretation-platform/actions/workflows/ci.yml)

ExomeLens is an end-to-end germline whole-exome sequencing (WES) platform. You can upload **FASTQ or VCF** files and add the patient's
phenotypes as **HPO terms**. It then produces an **ACMG/AMP-classified, phenotype-ranked variant list** and a **clinical-style PDF
report**, all through a web interface.

The platform is built to run on a 16 GB laptop and validated against public truth sets (see [Validation](#validation)).

**Live showcase: https://gainknowledge-exomelens.static.hf.space.** These are pre-computed results on real data:
the GIAB HG002 exome, the same exome with a spiked pathogenic SCN1A variant and a Dravet-like phenotype (SCN1A
ranks first out of 104,762 variants), and a cystic fibrosis demo. Live upload runs locally; see [deploy/](deploy/README.md).

> Research and portfolio project. **Not for clinical use.**

![Results for HG002 with a spiked SCN1A variant: SCN1A ranks first for the given phenotype](docs/img/results-spiked-scn1a.png)

<details>
<summary>More screenshots</summary>

| | |
|---|---|
| ![Showcase home](docs/img/showcase-home.png) | ![ACMG evidence panel for SCN1A p.Arg1245Ter](docs/img/evidence-panel-scn1a.png) |
| Showcase home | ACMG evidence panel (each variant has a shareable link) |
| ![CFTR variant where ACMG and ClinVar disagree](docs/img/clinvar-disagreement-cftr.png) | ![Phone layout](docs/img/phone-results.png) |
| A call where the engine and ClinVar disagree is flagged | Phone layout |

</details>

## What it does

```
FASTQ ─► fastp ─► bwa mem ─► MarkDuplicates ─► BQSR ─► HaplotypeCaller (gVCF, scattered) ─► hard filters ─► VEP ─► SpliceAI
                                                   │                                                     │   (rare variants)
                                                   └─► exon read counts ─► ExomeDepth CNV calls ──┐      ▼
     HPO phenotypes ─► phenotype similarity (Resnik) ─┐                                           ▼
                                                      ├─► ACMG engine (variants + CNVs) ─► ranked candidates ─► PDF report
                         annotated variants ──────────┘
```

| Layer | Implementation |
|---|---|
| **Pipeline** (`pipeline/`) | Nextflow DSL2, GATK4 best practices on GRCh38, scattered HaplotypeCaller with hard filters tuned on GIAB exomes (or DeepVariant with `--caller deepvariant`), mosdepth + MultiQC QC |
| **Annotation** | Ensembl VEP 116 (offline, MANE Select picking), gnomAD v4.1, ClinVar, REVEL, AlphaMissense, gnomAD constraint; SpliceAI scored locally for rare non-null variants (~1,700 per exome, ~25 min on CPU) |
| **CNVs** (`cnv/`) | ExomeDepth read-depth calls on MANE Select coding exons against a same-kit reference panel (GIAB Agilent v5 exomes); chrX against same-sex references; calls withheld when the sample does not match the panel (correlation < 0.97) |
| **ACMG engine** (`interpretation/`) | Python package `wesinterp`: 11 automated criteria with ClinGen SVI refinements, Tavtigian 2020 point system; CNVs scored with the ACMG/ClinGen CNV standards (Riggs 2020, sections 2–3) |
| **Phenotype ranking** | HPO ontology parser; Resnik information-content similarity; inheritance- and zygosity-aware gene scores |
| **Report** | Jinja2 + WeasyPrint PDF: primary findings, evidence tables, carrier findings, QC, methods, limitations |
| **Web app** (`web/`) | FastAPI + SQLite job queue + background worker; vanilla-JS single-page UI (upload, HPO autocomplete, results, evidence drawer) |

How the components connect, with diagrams of the pipeline, the ACMG engine and the validation harness:
[docs/architecture.md](docs/architecture.md).

### ACMG criteria automated

| Criterion | Rule |
|---|---|
| PVS1 | Null variant (nonsense, frameshift, canonical splice, start-lost) where **LoF is a known disease mechanism**: ClinGen haploinsufficiency 3 / autosomal recessive 30, ≥ 3 other pathogenic truncating ClinVar variants (leave-one-out), or gnomAD LOEUF < 0.6. Downgraded for last-exon truncations (NMD escape), start-lost, and indels confined to a UTR splice site |
| PS1 / PM5 | Same amino-acid change / different change at the same residue as a ClinVar P/LP missense variant (excluding the variant itself). **PM5_Strong** when ≥ 2 other different changes at the residue are P/LP |
| PP2 | Missense variant in a gene where ClinVar holds ≥ 20 P/LP missense variants and ≤ 10% of its classified missense variants are B/LB (leave-one-out) |
| PM1 | Hotspot: ClinVar P/LP missense at ≥ 4 other residues within ±5 amino acids, and no benign missense in that window |
| PM2_Supporting | Absent from gnomAD, or popmax AF below an **inheritance-aware** cut-off scaled to gnomAD v4: 0.01% for recessive genes, 0.001% otherwise |
| PM4 / BP3 | In-frame indel or stop-loss / in-frame indel inside a tandem repeat of the reference (1–6 bp unit, ≥ 4 copies, ≥ 12 bp), which gets BP3 instead of PM4. Genes whose coding repeat expansions cause disease (PHOX2B, ARX, HTT, ATXNs, …) are exempt |
| PP3 / BP4 | REVEL with Pejaver 2022 calibrated thresholds (Supporting / Moderate / Strong) for missense (AlphaMissense with the Bergquist 2025 thresholds is an option; see validation); **SpliceAI** (Walker 2023): ≥ 0.2 → PP3_Supporting, ≤ 0.1 → BP4_Supporting for intronic and splice-region variants, except donor +3..+6 and the polypyrimidine tract. Missense BP4 also needs SpliceAI ≤ 0.1 |
| BA1 / BS1 | Popmax AF > 5% / above an **inheritance-aware** threshold (recessive 2%, dominant 0.1%); the ClinGen **BA1 exception list** (HFE p.Cys282Tyr, GJB2 p.Val37Ile, …) is exempt |
| BP7 | Synonymous with SpliceAI ≤ 0.1, or outside the splice region when unscored |

For 91 genes with a released ClinGen expert-panel (VCEP) specification, BA1, BS1 and PM2 use that panel's
cut-offs instead. For 132 genes, PM5_Strong and PP2 are given only where the panel allows them (see
[Validation](#acmg-engine-vs-clinvar-expert-panels)).

In **trio mode** (below), PM6 and PM3 are added too. Other criteria that need case-level or literature data (PS2
confirmed de novo, PS3/BS3 functional, PS4, PP1 segregation) are left for the analyst. The report says so. When ClinVar holds an **expert-panel or practice-guideline (3–4★)** classification
of the exact variant, it is reported instead, with the automated call shown next to it. This is how CFTR p.Phe508del is
reported as pathogenic: its decisive evidence is functional and case-level, so the rules alone reach only VUS. The
validation below measures the automated rules only.

### CNV classification

Exon-level CNVs are scored with the gene-content and dosage sections of the ACMG/ClinGen CNV standards (Riggs et al.
2020). The strongest single gene counts, plus the number of genes:

| Evidence | Points |
|---|---|
| Complete deletion of a ClinGen haploinsufficient gene (HI 3) / duplication of a triplosensitive gene (TS 3) | 1.00 |
| HI 3 gene: 5′ deletion including the start codon, or intragenic out-of-frame deletion (PVS1) | 0.90 |
| HI 3 gene: intragenic in-frame deletion (0.30 if < 10% of the protein), 3′ deletion (scored conservatively) | 0.45 |
| HI 3 gene: last coding exon only | 0.30 |
| Gene predicted haploinsufficient (LOEUF < 0.35), complete or LoF deletion | 0.15 |
| Deletion of 25–34 / ≥ 35 genes; duplication of 35–49 / ≥ 50 genes | 0.45 / 0.90 |

≥ 0.99 is pathogenic, 0.90–0.98 likely pathogenic, anything else VUS. There is no CNV population database here, so
no CNV is called benign. Recessive genes are not dosage-scored: a homozygous (or male hemizygous) deletion of one, or a
heterozygous deletion with a second variant in the same gene, is flagged for the analyst instead.

### Trio mode

With the parents' gVCFs, the three samples are genotyped jointly over the capture targets ± 100 bp
(`scripts/trio_genotype.sh`: GATK CombineGVCFs + GenotypeGVCFs for HaplotypeCaller gVCFs, GLnexus for DeepVariant
gVCFs; the caller is read from the gVCF headers). Every proband variant then gets an inheritance label: paternal,
maternal, both parents, de novo, Mendelian error or unknown.

| Rule | Detail |
|---|---|
| De novo | Both parents confidently homozygous reference (GQ ≥ 20, depth ≥ 10, at most 1 alt read); proband allele balance 0.2–0.8; gnomAD popmax < 0.1%; no other apparent de novo within 20 bp (clusters are misaligned reads) |
| PM6 (Moderate) | De novo variant (parentage not confirmed) in a gene whose phenotype match to the patient's HPO terms is ≥ 0.6. Without HPO terms, no PM6 |
| PM3 | Recessive gene (AR, XLR): in trans with a pathogenic variant = Moderate, with a likely pathogenic one = Supporting (ClinGen SVI 2019). The partner's class is taken before PM3 is added |
| Ranking | Two variants in an AR gene from different parents rank as compound heterozygous; from the same parent (in cis) they are ranked down |
| Edge cases | A homozygous proband with only one carrier parent is reported as a Mendelian error (possible deletion or uniparental disomy); a son's chrX variants come from the mother |

```bash
bash scripts/trio_genotype.sh proband.g.vcf.gz father.g.vcf.gz mother.g.vcf.gz targets.bed GRCh38.fa trio.vcf.gz
wesinterp classify --vcf proband.vep.vcf.gz ... --sex Male \
    --trio trio.vcf.gz --proband HG002 --father HG003 --mother HG004
```

In the web app, upload the joint trio VCF and open "Trio analysis" to enter the father's and mother's sample IDs (the
Sample ID field is the child's). The app checks that all three names are in the VCF header and annotates only the child's
variant sites. The results page then shows the inheritance counts, the Mendelian-error rate (flagged above 2%), and an
inheritance column you can sort and search ("de novo"). The showcase includes the GIAB Ashkenazi trio as an example.

## Validation

### ACMG engine vs ClinVar expert panels

[`validation/acmg/`](validation/acmg/RESULTS.md): **22,672** variants reviewed by a ClinGen expert panel or in a practice guideline
(3–4★), plus a 9,000-variant 2★ sample. The engine never sees ClinVar's classification of the variant being tested:
the input VCF is stripped, VEP runs without the ClinVar track, and PS1/PM5/PVS1 leave the variant itself out.

| ClinVar (3–4★) \ ExomeLens | P/LP | VUS | B/LB |
|---|---:|---:|---:|
| **P/LP** (12,845) | **9,899** | 2,928 | 18 |
| **VUS** (4,083) | 442 | 3,190 | 451 |
| **B/LB** (5,744) | 8 | 1,427 | **4,309** |

- **Precision for P/LP: 95.7%** (98.2% on the 2★ sample). When the engine calls a variant pathogenic, an expert panel
  agrees. Most of the rest are expert-panel VUS rather than benign variants.
- **Sensitivity for P/LP: 77.1%** overall (78.0% on the 2★ sample), **93.7%** for truncating variants, 48.1% for missense.
- **Benign variants called B/LB: 75.0%** (71.6% on the 2★ sample).
- **Serious errors are rare:** out of 18,589 variants, 18 pathogenic variants were called benign and 8 benign variants
  were called pathogenic.

**What validation changed.** The first version gated PVS1 on gnomAD LOEUF alone, which gave **10.4%** sensitivity.
Validation showed that PVS1 never fired for BRCA1/2, CFTR, PAH or MLH1. These are recessive or adult-onset genes, so
their carriers aren't depleted in gnomAD, and LOEUF measures population intolerance rather than disease mechanism.
Replacing it with ClinGen dosage curations and ClinVar truncating-variant evidence raised sensitivity to **71.2%**
and precision from 89.1% to 97.3%.

**What a real exome changed.** ClinVar truth sets are mostly clean SNVs. Running the real HG002 exome showed false
PVS1 calls on indels in repeats next to splice sites. VEP computes the consequence at the left-aligned position,
where the deletion touches the +1/+2 splice site, but the equivalent 3′-shifted change (the HGVS) leaves the site
intact. Requiring the HGVS change to reach ±1/2 cut HG002's Likely pathogenic calls from 10 to 6, and precision
went from 97.3% to **97.4%**. Two other rules were tried and rejected because validation showed they discarded
expert-panel pathogenic variants: excluding 5′UTR-intron splice sites, and excluding exonic-HGVS splice calls.

The same exome also called a 32 bp homozygous deletion in an NPRL3 5′UTR splice site Likely pathogenic (ClinVar:
benign). It changes no coding base, so PVS1 now drops to Moderate for indels confined to a UTR. Single-base
changes at UTR splice sites keep full strength, because expert panels classify most of them pathogenic (GJB2
c.-22-2A>C, GAA c.-32-2A>G). No validation variant changed, and HG002 is down to 5 Likely pathogenic calls.

**Missense.** A ClinVar-derived hotspot rule (PM1) raised missense sensitivity from 26.1% to **37.3%**
(2★ sample: 21.7% to 28.1%). It cost one more benign→pathogenic error, and 111 more expert-panel VUS were called
P/LP, so precision went from 97.4% to 96.4%. Looser versions that let a few benign variants into the window gained
another 1–2 points of sensitivity but added two more benign→pathogenic errors, so they were rejected.

A missing-data bug was costing more. VEP's REVEL plugin only fills in the score for the Ensembl transcripts listed in
the REVEL file, which comes from an older Ensembl release. When the MANE Select transcript is newer, it gets no score,
even though REVEL scores the genomic change and not the transcript. This left 21% of missense variants without PP3 or
BP4 (for example, PPT1 p.Leu222Pro, with REVEL 0.985 on four other transcripts). The engine now reuses the score from
a transcript with the same amino-acid change. Missense sensitivity rose from 37.4% to **42.2%** and missense benign
calls from 44.3% to 48.2%. One new benign→pathogenic error appeared: SCN1A p.Gly908Ser, with REVEL 0.978 next to
pathogenic changes at the same residue.

Missense variants stay hard for any annotation-only tool: their strongest evidence (functional assays, segregation,
case counts) isn't in the VCF.

**PM5_Strong and PP2.** After the REVEL fix, 741 missed expert-panel pathogenic missense variants sat at 5 points, one
short of Likely pathogenic. The most common pattern was PM2_Supporting + PM5 + PP3_Moderate. Two standard rules were
added. PM5 becomes Strong when at least two other changes at the residue are pathogenic, as the ClinGen RASopathy,
SCN and BRCA1/2 panels allow. PP2 applies in genes where ClinVar's missense variants are mostly pathogenic, with the
variant itself left out. Most expert panels mark PP2 *not applicable* for their genes (123 of 132), and 46 don't allow
PM5 at Strong. So for the 132 genes with a released specification, the upgrades follow the panel, read from the CSpec
registry ([`build_missense_table.py`](validation/vcep/build_missense_table.py)).

| | Missense P/LP found | All P/LP found | Precision | Benign → P/LP | P/LP → benign |
|---|---:|---:|---:|---:|---:|
| Expert set, before | 42.4% | 75.5% | 95.9% | 8 | 18 |
| Expert set, after | **48.1%** | **77.1%** | 95.7% | 8 | 18 |
| 2★ sample, before | 33.0% | 74.5% | 98.6% | 0 | 7 |
| 2★ sample, after | **47.0%** | **78.0%** | 98.2% | 0 | 7 |

The gain is largest in genes without a panel (expert set 34.0% → 49.5%, 2★ 29.8% → 45.0%). The cost is 39 more
expert-panel VUS and 12 more 2★ VUS called Likely pathogenic, and 3 expert-panel benign variants moved from benign to
VUS. No benign↔pathogenic error was added. Tested and not used:
- PP2 in every gene, ignoring the panels: in LDLR alone it called 48 expert-panel VUS Likely pathogenic while gaining
  37 pathogenic variants; across all genes precision fell to 94.9%.
- A looser PP2 (≤ 20% benign) would add 3 more points on the 2★ sample (47.0% → 50.2%) for 0.2 points of precision.
  It was left at 10%, closer to ACMG's "low rate of benign missense variation".
- Also removing PM5 where a panel marks it not applicable (GCK, HNF1A, FBN1, …): missense sensitivity dropped (2★:
  47.0% → 45.3%), with no precision gain on the 2★ sample.

On the real HG002 exome, the change adds one Likely pathogenic call at exactly 6 points: DNMT3A p.Cys911Tyr
(PM2_Supporting + PP2 + PP3_Strong, REVEL 0.936). ClinVar lists it as a VUS. The GIAB truth set confirms it, and
both parents lack it, so it is a real de novo variant in a person with no reported disease.

**Splicing.** SpliceAI scores (17,862 rare variants, computed locally on CPU with a batched scorer that matches the
official CLI) raised benign→B/LB from 47.8% to **51.3%** (2★ sample: 54.8% to 58.3%), mostly on intronic variants
(75.6% to 91.4%). Requiring SpliceAI ≤ 0.1 before REVEL can give BP4 cut missense pathogenic→benign errors from 12
to 5. The first version also gave BP4 at near-splice positions, which doubled splice-region benign sensitivity but
called 5 expert-panel pathogenic variants benign, among them GAA c.-32-13T>G (the commonest adult Pompe allele) and
RPE65 c.11+5G>A. SpliceAI is known to under-call these positions, so a low score there no longer counts as BP4. The
remaining SpliceAI misses are deep-intronic pseudoexon variants (e.g. VPS13B c.4224+655C>T), a known blind spot.

**Rarity (PM2).** PM2 fired on 2,125 expert-panel benign variants and 2,052 of them ended as VUS, mostly because its
+1 cancelled their benign evidence (1,375 had only PM2 + BP7). The SVI's 0.01% cut-off dates from gnomAD v2; gnomAD v4 has ~6× more alleles, so 0.01%
now means ~160 observed alleles. Lowering it to 0.001%, while keeping 0.01% for recessive genes (their pathogenic
alleles have common healthy carriers), raised benign→B/LB from 51.3% to **63.2%** (2★: 58.3% to 70.8%; synonymous
35% to 62%). Expert-panel pathogenic→benign errors stayed at 7 (2★: 5 to 6, a deep-intronic variant whose PM2
no longer offsets a SpliceAI BP4), and 5 expert-panel P/LP calls of 12,845 became VUS.
Two alternatives were rejected: the recessive cut-off for genes with both dominant and recessive disorders recovered
4 of those 5 but lost 494 correct benign calls, and dropping PM2 next to BP7 gained more but added 3 pathogenic→benign errors.

**Gene-specific rules (ClinGen VCEPs).** For 91 genes, BA1, BS1 and PM2 use the cut-offs of the released ClinGen
expert-panel specifications instead of the generic ones: BA1 at 0.05% for the RASopathy genes, 0.1% for TP53 and
the cardiomyopathy genes, 1.5% for PAH, and so on. The table was built from the ClinGen Criteria Specification
Registry (CSpec), and `validation/vcep/check_table.py` checks every value against the registry's text (a deliberately
wrong value, a % slip and a wrong version were all caught). Most panels set BA1/BS1 on gnomAD's *filtering* allele
frequency (FAF), the 95% lower bound that ignores variants seen once or twice in a small population. VEP reports
only frequencies, so the FAF is estimated from each population's allele number. On the expert-panel set,
benign→B/LB rose from 64.3% to **75.1%** (missense 48.2% to 65.1%), with sensitivity and precision unchanged.

Two parts of the specifications were left out after validation:
- ENIGMA's BRCA1/2 BS1_Supporting is set on gnomAD's non-cancer subset. gnomAD v4 as annotated here includes
  cancer cohorts, and the rule fired on 34 pathogenic BRCA variants.
- Moderate-strength PM2 (LDLR, the mitochondrial-disease genes) comes with gene-specific limits on PP3 that are not
  implemented here. Combined with the generic REVEL calibration it called 49 expert-panel VUS in LDLR likely
  pathogenic, so PM2 stays at Supporting, with the panel's cut-off.

The cost is 11 more expert-panel pathogenic variants called benign (7 to 18). Most are common hypomorphic or founder
alleles in recessive genes that the panels handle case by case: GAA c.-32-13T>G (0.74%, the commonest adult Pompe
allele), HBB c.92+5G>C (a β-thalassaemia allele, popmax 0.75%), CAPN3 c.1746-20C>G, SGCA p.Ala107Val.
DNM2 p.Arg465Trp gets BS1 from 2 gnomAD alleles, because the DNM2 specification sets BS1 at a FAF of 1.5 × 10⁻⁷.
In a real report these variants are shown with the expert-panel classification (see above), but a new variant with
the same profile would not be. The gain is partly circular: 68% of the expert-panel benign variants are in VCEP genes
and were classified by those same panels. The 2★ sample, with only 147 benign variants in VCEP genes, moved from
71.2% to 71.6%. `wesinterp classify --no-vcep` turns the gene-specific rules off.

**Repeats (PM4/BP3).** ACMG gives PM4 only to in-frame indels outside repeats. A reference-based tandem-repeat check
moves in-frame indels in poly-Ala/Gln/Pro tracts (FOXG1, MECP2, CDH1, …) from PM4 to BP3: PM4 precision went from
70.9% to **78.1%** and benign in-frame indels called B/LB from 19% to **50%**. The two expert-panel pathogenic
variants inside such repeats (VWF p.Lys1408del, HNF4A p.Leu319dup) moved to VUS, not benign. Genes whose coding
repeat expansions cause disease (PHOX2B, ARX, HTT, …) keep the old rule, since ACMG limits BP3 to repeats without a
known function.

**AlphaMissense instead of REVEL: tested, not adopted.** ClinGen has calibrated AlphaMissense thresholds (Bergquist et
al. 2025: PP3 ≥ 0.792 / 0.906 / 0.990, BP4 ≤ 0.169 / 0.099). On the same expert-panel set (measured before
PM5_Strong and PP2 were added):

| PP3/BP4 for missense | Precision (P/LP calls) | Pathogenic called benign | Missense pathogenic found | Missense benign found |
|---|---:|---:|---:|---:|
| REVEL (default) | 95.9% | 18 | 42.4% | 65.1% |
| AlphaMissense | 96.7% | **29** | 31.9% | 76.8% |
| REVEL, AlphaMissense where REVEL has no score | 95.9% | 19 | 43.0% | 65.8% |

AlphaMissense makes more benign calls, but pathogenic missense variants called benign double (11 → 22). That is the
error that matters most in a diagnostic report. The fallback adds one such error and lowers 2★ agreement slightly
(70.7% → 70.2%). Both calibrations used ClinVar, so neither comparison is fully independent of this test set. REVEL stays
the default; `--missense-predictor alphamissense|revel_am` selects the others.

### Variant calling vs GIAB HG002

[`validation/giab/`](validation/giab/): the HG002 exome (Agilent SureSelect v5, HiSeq 2×125 bp, downsampled to 30 M read
pairs), run through the full pipeline from FASTQ and compared with the **GIAB v4.2.1** truth set using **hap.py**. The evaluated region is the
MANE Select coding exons ±10 bp within the GIAB high-confidence regions (34.4 Mb).

With the pipeline's current filters (tuned on GIAB exomes, below):

| Region | Type | Recall | Precision | F1 | F1 with the GATK default filters |
|---|---|---:|---:|---:|---:|
| All evaluated CDS (34.4 Mb) | SNV | 0.955 | 0.989 | 0.972 | 0.961 |
| | Indel | 0.843 | 0.940 | 0.889 | 0.868 |
| CDS with ≥ 20x coverage (91.7% of bases) | SNV | **0.989** | **0.994** | **0.991** | 0.984 |
| | Indel | **0.951** | **0.946** | **0.948** | 0.928 |

Full results: [validation/giab/RESULTS.md](validation/giab/RESULTS.md).

- **Missed variants are mostly a coverage problem.** With the default filters, 1,252 SNVs were missed outright
  across all coverage; with the ≥ 20x restriction only 338 remained. The 2015 capture kit, downsampling and scoring
  all MANE coding exons (not only the kit's targets) leave 8% of the evaluated bases under 20x.
- **The default filters let through calls at sites with no true variant** (268 of 301 SNV false positives at
  ≥ 20x), with a low Ti/Tv ratio (2.44 vs 3.15 in the truth set). VQSR needs more samples than one exome, so the hard
  filters were tuned instead.

**Tuned hard filters.** [`validation/giab/filters/`](validation/giab/filters/) labels every call of four GIAB
exomes with hap.py (HG002 plus HG003, HG004, HG005: the same Agilent v5 kit, processed by this pipeline), tunes
the thresholds by coordinate ascent on HG002 only, and checks them on the other three. The result
([`pipeline/bin/hard_filter.sh`](pipeline/bin/hard_filter.sh)): SNPs QD < 3.5, QUAL < 30, FS > 60, MQRankSum < −5,
ReadPosRankSum < −8, heterozygous allele balance < 0.2; indels QD < 4.5, QUAL < 80, FS > 200, MQRankSum < −5.5,
ReadPosRankSum < −20, allele balance < 0.25. SOR and MQ are no longer used: the tuning
found HG002's F1 higher without them.

| Sample | SNV F1, GATK default → tuned | Indel F1, GATK default → tuned |
|---|---|---|
| HG002 (tuning) | 0.961 → 0.972 | 0.871 → 0.889 |
| HG003 (held out) | 0.962 → 0.973 | 0.871 → 0.883 |
| HG004 (held out) | 0.961 → 0.972 | 0.893 → 0.900 |
| HG005 (held out, Chinese trio) | 0.958 → 0.970 | 0.905 → 0.922 |

(These are hap.py runs on each sample's CDS ∩ GIAB benchmark region; the HG002 baseline differs from the table above
in the third decimal because the per-sample region is built slightly differently.) The gain holds on every held-out
sample. SNV false positives roughly halve and SNV recall also rises. For
indels, false positives drop by about 60% while a few more true indels are filtered. In the HG002 example this
removed three likely-pathogenic calls that rested on 2 alternate reads out of 7–9 (C7, KCNQ5, KDM6A).

**DeepVariant (optional).** `--caller deepvariant` runs DeepVariant 1.6.1 (WES model, Docker) instead of
HaplotypeCaller + filters:

| Sample | SNV F1: GATK tuned / DeepVariant | Indel F1: GATK tuned / DeepVariant |
|---|---|---|
| HG002 | 0.972 / **0.979** | 0.889 / **0.926** |
| HG003 | 0.973 / **0.979** | 0.883 / **0.930** |
| HG004 | 0.972 / **0.979** | 0.900 / **0.935** |
| HG005 | 0.970 / **0.977** | 0.922 / **0.946** |

DeepVariant is more accurate on every sample, mostly through precision (HG002: 100 SNV false positives vs 246). It
costs about twice the CPU time (49–70 min per exome on 4 cores; 57 min for HG002, vs about 25 min of wall time for the HaplotypeCaller
shards), and its calling step peaked at 6.8 GB of memory, which is tight on an 8 GB WSL setup. GATK stays the default
for that cost. Trio mode works with either caller (see the trio results below).

### CNV calling on GIAB exomes

[`validation/cnv/`](validation/cnv/RESULTS.md): four Agilent SureSelect v5 exomes from the same sequencing lane
(HG002, its parents HG003 and HG004, and the unrelated HG005). All four are downsampled to the same depth and run
through this pipeline. Each sample is called against the other three (leave-one-out). The autosomal correlation with
the reference is 0.995–0.996 for every sample, well above the 0.97 QC cut-off.

**Sensitivity on simulated CNVs.** Heterozygous deletions and duplications of 1–5 coding exons were planted in HG002's
real exon counts, 100 per scenario:

| Exons | Deletions detected | Duplications detected |
|---|---:|---:|
| 1 | 45% | 24% |
| 2 | 81% | 56% |
| 3 | **94%** | 73% |
| 5 | **98%** | **94%** |

Calls on the planted events covered exactly the planted exons for 44–91% of deletions and 19–62% of duplications. One
extra call was made across all 800 events. Coverage matters most for small events: single-exon deletions are found 79%
of the time in the best-covered third of exons, but only 20% in the worst-covered third.

**Real CNVs.** Each sample has 91–164 calls. All four have calls at well-known common CNV genes: GSTM1, CFHR1/CFHR3,
UGT2B28 and APOBEC3B in every sample, plus UGT2B17, LCE3B/C and LPA in some. HG004 and HG005 have read ratios near zero
(0.08–0.16) at GSTM1 and UGT2B17, which is consistent with the common homozygous null genotypes. In HG002, 19% of
autosomal calls are also called in a parent, against 6% in the unrelated HG005. All 164 of HG002's CNVs are classified
as VUS, as expected for a healthy person.

**What this means.** Multi-exon deletions are detected reliably. Single exons and small duplications are not: a negative
result does not rule them out, and single-exon calls are flagged for confirmation (MLPA or qPCR). Most of HG002's calls
are not seen in either parent. Many fall in segmental duplications and gene families (olfactory receptors, KIR, TRIM).
They are best read as noise from a panel of only three references. A larger panel from the same kit would remove most
of them.

Validating also found two bugs, both now fixed:
- ExomeDepth sometimes reports a call with a negative Bayes factor, meaning the read depth does not support it. One
  example was a "deletion" of KIR2DL4/KIR3DL1 in HG002 at a read ratio of 1.06. Such calls are now dropped.
- A copy-number estimate of 0 could appear next to a "heterozygous deletion" flag. The copy number and the flag now use
  the same cut-off.

### Trio on the GIAB Ashkenazi trio

HG002 (son) with HG003 (father) and HG004 (mother), each processed by this pipeline. Joint genotyping took 7 minutes.
The results cover HG002's 64,620 variants:

| Inheritance | Variants |
|---|---|
| From both parents | 31,602 |
| Maternal | 11,855 |
| Paternal | 11,303 |
| Unknown: low parental coverage, or proband genotype not confident in the joint call | 9,774 |
| Mendelian error | 56 |
| De novo | 30 |

- **Mendelian consistency.** 186 errors in 58,833 confident autosomal sites (0.32%). This includes sites called
  homozygous in HG002 where only one parent carries the variant, mostly allelic dropout or small deletions.
- **De novo.** A typical exome carries about one true coding de novo mutation. 30 candidates is still more than that.
  All have good parental coverage (10–90 reads, at most 1 alt read); some will be cell-line mutations in the GIAB lines, the
  rest artifacts. Before the gnomAD filter there were 113: the other 83 were common variants (up to 71% allele
  frequency) missed in a parent, many in hard-to-map genes (HLA, MUC4, FAM186A, TAS2R14, GOLGA6L2). The cluster filter
  removed none here beyond those, but it is kept for rare clustered calls. A de novo call is a candidate to confirm by
  Sanger sequencing, which is why PM6 is used rather than PS2.
- **Effect on classification.** No change to HG002's classifications without HPO terms (no PM6) and no PM3 (no recessive
  gene with a second, pathogenic variant in trans), as expected for a healthy individual.

**Against GIAB truth, GATK vs DeepVariant.** [`validation/trio/`](validation/trio/RESULTS.md) scores both trios in
the region all three GIAB benchmarks cover, within coding exons ± 10 bp (33.7 Mb). A true de novo is a variant in
HG002's truth set and in neither parent's. There are 13, among them the DNMT3A p.Cys911Tyr likely-pathogenic call above.
The labels are counted before the gnomAD and cluster filters.

| | GATK trio | DeepVariant + GLnexus trio |
|---|---:|---:|
| Proband PASS calls (true) | 21,817 (21,665) | 21,869 (21,826) |
| True de novo found | 12 of 13 | 12 of 13 |
| False de novo calls | 3 | 2 |
| Mendelian-error labels (none true) | 5 | 4 |
| Unknown inheritance | 3.3% | 4.5% |
| Joint genotyping time | 6.4 min | 1 min (+ 47–53 min DeepVariant per sample) |

Both find the same 12 de novo variants. Both miss chr15:42147333, where the mother has only 4–5 reads. DeepVariant
has more unknowns because it gives lower genotype qualities: 412 of its proband calls fall below the GQ ≥ 20 bar
(GATK: 199). The bar was not lowered for one caller. GLnexus's whole-exome preset (`DeepVariantWES`) did worse. It drops
low-quality alleles seen in only one sample, which removed 241 proband calls (201 of them real) and 3 true de novo
variants: 9 of 13 found, 1 false. The script therefore uses the `DeepVariant` preset (`GLNEXUS_CONFIG` overrides
it). `scripts/trio_genotype.sh` reproduces both validation trios exactly (0 differing genotypes).

### Tests

The CI runs on every push: 123 tests for the ACMG engine, CNV classification, trio inheritance, HPO ranking and report, 20 web API tests, and `nextflow lint`.

## Quick start (Ubuntu / WSL2)

```bash
# tools and environments
bash scripts/setup/01_install_tools.sh          # Miniforge, conda env 'ngs', Nextflow
bash scripts/setup/03_download_grch38.sh        # GRCh38 + BWA index + BQSR known sites (~11 GB)
bash scripts/setup/04_install_vep.sh
bash scripts/setup/05_download_annotation.sh    # VEP cache, ClinVar, REVEL, AlphaMissense, gnomAD constraint, HPO (~40 GB)
bash scripts/setup/06_setup_interpretation.sh   # wesapp env + ClinVar indexes
bash scripts/setup/09_pvs1_resources.sh         # ClinGen dosage + ClinVar truncating-variant index
bash scripts/setup/08_install_web.sh
bash scripts/setup/10_spliceai.sh               # optional: 'spliceai' env; pipeline and web app use it when present
bash scripts/setup/11_cnv.sh                    # optional: 'cnv' env (ExomeDepth) + coding-exon targets
bash validation/cnv/01_panel.sh && bash validation/cnv/02_panel_counts.sh   # CNV reference panel (~28 GB download)

# web app -> http://localhost:8000  (try "Run demo case")
bash web/run_web.sh

# command line: pipeline on an exome
nextflow run pipeline/main.nf -profile grch38,conda \
    --input samples.csv --intervals capture_targets.bed --outdir results/ \
    --cnv_panel ~/ngs-data/annotation/cnv/panel_agilent_v5      # optional: CNVs (same capture kit only)

# command line: classify an annotated VCF
wesinterp classify --vcf sample.vep.vcf.gz --out sample.acmg.tsv --json sample.acmg.json \
    --loeuf gnomad.v4.1.constraint_metrics.tsv --clinvar-index clinvar_protein_index.tsv.gz \
    --hpo-dir hpo/ --hpo-terms HP:0002110,HP:0001738 --candidates candidates.tsv
```

Samplesheet columns: `sample,fastq_1,fastq_2,sex,indication,hpo_terms` (HPO terms separated by `;`).

## Repository layout

| Folder | Contents |
|---|---|
| `pipeline/` | Nextflow pipeline: modules, subworkflows, profiles (`test`, `test_grch38`, `grch38`, `conda`) |
| `interpretation/` | `wesinterp` Python package: VCF reader, ACMG criteria and classifier, CNV classification, HPO, prioritisation, report |
| `cnv/` | Exon targets from MANE (`make_targets.py`), ExomeDepth counting and calling (R) |
| `web/` | FastAPI app, job queue, runner, static UI, API tests |
| `validation/` | GIAB benchmark (`giab/`), ClinVar ACMG validation (`acmg/`), CNV panel and validation (`cnv/`), trio against GIAB truth (`trio/`), ClinGen VCEP tables (`vcep/`) |
| `deploy/` | Static showcase export and Hugging Face publishing |
| `docs/` | [Architecture diagrams](docs/architecture.md), screenshots |
| `envs/` | Conda environments: `ngs-tools.yml` (env `ngs`), `vep`, `wesapp`, `cnv`. The `spliceai` env is created by `scripts/setup/10_spliceai.sh` |
| `scripts/` | Installation and data download (`setup/`), batched SpliceAI scorer, trio joint genotyping (`trio_genotype.sh`) |

Data lives outside the repository in `~/ngs-data/` (references, annotation, runs, web jobs).

## Design for a laptop

The target machine is a 4-core / 16 GB laptop, with WSL2 limited to 8 GB (with more, Windows pages WSL's memory out and BWA slows to a crawl):
- HaplotypeCaller is scattered over balanced interval shards, with memory capped per task.
- Classic `bwa mem` is used, with process labels sized for 8 threads.
- All annotation is offline: VEP cache, tabix-indexed plugin files and local ClinVar indexes.
- A single background worker in the web app makes sure that only one analysis uses the CPU at a time.

## Limitations

- CNVs are exon-level read-depth calls: they need a reference panel of the same capture kit (only Agilent SureSelect v5 is
  provided, from 3 GIAB exomes), miss balanced and non-coding events, and are unreliable for single exons (45% of
  single-exon deletions and 24% of single-exon duplications detected in simulation). Without a
  population CNV database, common benign CNVs are reported as VUS. VCF uploads cannot be analysed for CNVs.
- No structural-variant, mitochondrial or repeat-expansion analysis.
- SpliceAI runs on CPU (~75 variants a minute) and is optional (`--spliceai false` in the pipeline, `WES_SPLICEAI=0` in the web app); the hosted demo has no SpliceAI, so there non-canonical splice variants get no PP3.
- SpliceAI misses deep-intronic pseudoexon variants, so a low score cannot rule out a splicing effect there.
- Gene-specific ClinGen VCEP rules are applied only to allele frequency (BA1, BS1, PM2; 91 genes) and to which PM5
  and PP2 strengths are allowed (132 genes). Their changes to PVS1, PP3, PM1 and other criteria are not, and the
  filtering allele frequency is estimated rather than read from gnomAD.
- Joint trio genotyping runs on the command line from the parents' gVCFs (the web app takes the resulting VCF). De
  novo calls are candidates, not confirmed (no PS2), and segregation in larger families (PP1) is not scored. A de
  novo variant where a parent has fewer than 10 reads is labelled unknown, not de novo (1 of 13 true ones in GIAB).

## Author

Diwakar ([@Diwakar-007](https://github.com/Diwakar-007)), bioinformatician. Built as a portfolio project in clinical genomics.
