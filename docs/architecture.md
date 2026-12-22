# Architecture

How the parts of ExomeLens fit together. The [README](../README.md) has the details and the validation.

## System overview

```mermaid
flowchart LR
    user([Browser]) -->|upload FASTQ or VCF + HPO terms| api[FastAPI app<br/>web/app/main.py]
    api --> db[(SQLite job queue<br/>web/app/jobs.py)]
    db --> worker[Background worker<br/>one job at a time]
    worker --> runner{runner.py}
    runner -->|FASTQ job| nf[Nextflow pipeline<br/>pipeline/main.nf]
    runner -->|VCF job| vcf[normalise → VEP → SpliceAI]
    nf --> engine
    vcf --> engine[wesinterp classify<br/>ACMG engine + HPO ranking]
    engine --> rep[wesinterp report<br/>Jinja2 + WeasyPrint PDF]
    engine --> res[result JSON / TSV]
    res --> api
    rep --> api
    api -->|results table, evidence drawer, PDF| user
```

A single worker keeps to one analysis at a time, so a 4-core / 16 GB laptop is never oversubscribed. The VCF path
uses the same VEP settings as the pipeline (`runner.vep_command` mirrors `pipeline/modules/vep.nf`). A FASTQ job and
an uploaded VCF therefore get identical annotation.

## Pipeline (FASTQ → annotated VCF)

```mermaid
flowchart TD
    fq[FASTQ pairs] --> fastp --> bwa[bwa mem] --> md[MarkDuplicates] --> bqsr[BQSR]
    bqsr --> caller{caller}
    caller -->|default| hc[HaplotypeCaller gVCF<br/>scattered over interval shards] --> gg[GenotypeGVCFs] --> hf[tuned hard filters]
    caller -->|DeepVariant option| dv[DeepVariant WES model<br/>Docker]
    hf --> vep[VEP 116 offline<br/>gnomAD v4.1, ClinVar, REVEL, AlphaMissense]
    dv --> vep
    vep --> sai[SpliceAI on rare non-null variants]
    bqsr --> cov[read counts per coding exon] --> ed[ExomeDepth CNV calls<br/>same-kit reference panel]
    bqsr --> qc[fastp / FastQC / mosdepth / bcftools stats] --> mqc[MultiQC]
    sai --> acmg[ACMG classify]
    ed --> acmg
    acmg --> report[PDF report]
```

Modules live in `pipeline/modules/`, one process per file. The shard count (`scatter_count`) and the per-process CPU
and memory caps are in `pipeline/nextflow.config`; the reference profiles are in `pipeline/conf/`.

## ACMG engine (`interpretation/src/wesinterp`)

```mermaid
flowchart TD
    in[VEP-annotated VCF] --> reader[vcf_reader.py<br/>MANE Select consequence, gnomAD, REVEL, SpliceAI]
    res[(resources.py<br/>ClinVar protein index, ClinGen dosage,<br/>LOEUF, VCEP tables)] --> criteria
    reader --> criteria[acmg/criteria.py<br/>PVS1, PS1/PM5, PM1, PM2, PM4/BP3, PP2,<br/>PP3/BP4, BA1, BS1, BP7]
    vcep[acmg/vcep.py<br/>gene-specific expert-panel rules] --> criteria
    criteria --> cls[acmg/classifier.py<br/>Tavtigian points → P / LP / VUS / LB / B<br/>3–4★ ClinVar class reported when present,<br/>automated call kept alongside]
    trio[trio.py<br/>inheritance labels, PM6, PM3] --> cls
    cnvin[ExomeDepth calls] --> cnv[cnv.py<br/>Riggs 2020 gene-content scoring]
    cls --> rank[prioritize.py<br/>Resnik HPO similarity, inheritance- and zygosity-aware]
    cnv --> rank
    hpo[hpo/<br/>ontology + gene annotations] --> rank
    rank --> out[ranked candidates TSV / JSON] --> pdf[report/ → PDF]
```

Each criterion is a function `(variant, context) → Evidence | None` in `criteria.py`, listed in `ALL_RULES`, and
thresholds live in a frozen `config.Thresholds` dataclass. Adding or changing a rule means writing one function, adding
one test in `interpretation/tests/` and rerunning `validation/acmg`.

## Validation harness (`validation/`)

```mermaid
flowchart LR
    subgraph acmg [validation/acmg]
        cv[ClinVar 3–4★ + 2★ sample] --> strip[strip annotations,<br/>VEP without ClinVar] --> classify[wesinterp classify<br/>leave-one-out ClinVar evidence] --> m1[confusion matrix,<br/>per-criterion precision]
    end
    subgraph giab [validation/giab]
        ex[GIAB HG002–HG005 exomes] --> pipe[full pipeline] --> happy[hap.py vs GIAB v4.2.1] --> m2[SNV / indel F1;<br/>filter tuning, held out]
    end
    subgraph trio [validation/trio]
        tr[HG002 + HG003 + HG004] --> jg[GATK or DeepVariant + GLnexus<br/>joint genotyping] --> m3[de novo recall vs truth]
    end
    subgraph cnv [validation/cnv]
        sim[simulated exon CNVs] --> ed[ExomeDepth leave-one-out] --> m4[sensitivity by size]
    end
```

## Deployment

```mermaid
flowchart LR
    local[Local install<br/>web/run_web.sh] -->|live FASTQ / VCF analysis| you([you])
    jobs[(pre-computed example jobs)] --> export[deploy/static/export_site.py] --> hf[Hugging Face static Space<br/>public showcase]
    bundle[deploy/build_bundle.sh<br/>annotation bundle, HF dataset] --> space[Docker Space: live VCF upload<br/>deploy/space, needs HF PRO]
```

The public showcase is static: pre-computed results for GIAB HG002, the spiked SCN1A case, the GIAB trio and a
cystic fibrosis demo. Live analysis needs the ~50 GB of references and annotation, so it runs locally.
