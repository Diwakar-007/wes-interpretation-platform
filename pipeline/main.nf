#!/usr/bin/env nextflow
/*
 * Germline WES pipeline: FASTQ -> filtered, normalised VCF
 *   PREPARE_INTERVALS : pad capture targets, split into shards
 *   PREPROCESS        : FastQC, fastp, bwa mem, MarkDuplicates, BQSR
 *   CALL_VARIANTS     : HaplotypeCaller (gVCF, scattered) -> GenotypeGVCFs -> hard filters -> bcftools norm
 *   VEP_ANNOTATE      : Ensembl VEP + ClinVar + AlphaMissense + REVEL (only if --vep_cache is set)
 *   SPLICEAI          : SpliceAI for rare non-null variants (--spliceai auto|true|false; auto = if the env exists)
 *   CNV_COUNTS/CALL   : exon CNVs with ExomeDepth against a same-kit reference panel (only if --cnv_panel is set)
 *   ACMG_CLASSIFY     : ACMG classification (variants + CNVs) + HPO-based gene ranking (only if --hpo_dir is set)
 *   REPORT            : HTML + PDF report per sample
 *   QC                : mosdepth coverage + MultiQC report
 */

include { PREPARE_INTERVALS } from './modules/prepare_intervals'
include { VEP_ANNOTATE      } from './modules/vep'
include { SPLICEAI          } from './modules/spliceai'
include { ACMG_CLASSIFY     } from './modules/acmg_classify'
include { CNV_COUNTS; CNV_CALL } from './modules/cnv'
include { REPORT            } from './modules/report'
include { MOSDEPTH          } from './modules/mosdepth'
include { MULTIQC           } from './modules/multiqc'
include { PREPROCESS        } from './subworkflows/preprocess'
include { CALL_VARIANTS     } from './subworkflows/call_variants'

workflow {
    main:
    if (!params.input)       { error "Missing --input (samplesheet CSV)" }
    if (!params.fasta)       { error "Missing --fasta (reference genome)" }
    if (!params.known_sites) { error "Missing --known_sites (BQSR VCFs)" }
    if (!params.intervals)   { error "Missing --intervals (capture target BED)" }

    // ---------- inputs ----------
    ch_reads = channel.fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            // optional columns: sex, indication, hpo_terms (separated by ';' inside the CSV cell)
            def meta = [id: row.sample,
                        sex: row.sex ?: '',
                        indication: row.indication ?: '',
                        hpo_terms: (row.hpo_terms ?: '').replace(';', ',')]
            tuple(meta,
                  file(row.fastq_1, checkIfExists: true),
                  file(row.fastq_2, checkIfExists: true))
        }

    // ---------- reference files (value channels: reused by every task) ----------
    ch_fasta     = channel.value(file(params.fasta, checkIfExists: true))
    ch_fai       = channel.value(file("${params.fasta}.fai", checkIfExists: true))
    ch_dict      = channel.value(file(params.fasta.replaceFirst(/\.(fa|fasta)$/, '.dict'), checkIfExists: true))
    ch_bwa_index = channel.value(files("${params.fasta}.{amb,ann,bwt,pac,sa,alt}"))
    ch_bed       = channel.value(file(params.intervals, checkIfExists: true))

    def known_vcfs = params.known_sites.tokenize(',')
    ch_known     = channel.value(known_vcfs.collect { f -> file(f, checkIfExists: true) })
    ch_known_tbi = channel.value(known_vcfs.collect { f -> file("${f}.tbi", checkIfExists: true) })

    // ---------- workflow ----------
    PREPARE_INTERVALS(ch_bed, ch_fasta, ch_fai, ch_dict)

    PREPROCESS(ch_reads, ch_fasta, ch_fai, ch_dict, ch_bwa_index,
               ch_known, ch_known_tbi, PREPARE_INTERVALS.out.padded)

    CALL_VARIANTS(PREPROCESS.out.bam, ch_fasta, ch_fai, ch_dict,
                  PREPARE_INTERVALS.out.scattered, PREPARE_INTERVALS.out.padded)

    MOSDEPTH(PREPROCESS.out.bam, ch_bed)

    ch_qc = PREPROCESS.out.qc.mix(CALL_VARIANTS.out.qc, MOSDEPTH.out.qc)

    // `--vep_cache false` on the command line arrives as the string 'false' in recent Nextflow versions
    if (params.vep_cache && params.vep_cache.toString() != 'false') {
        VEP_ANNOTATE(
            CALL_VARIANTS.out.vcf, ch_fasta, ch_fai,
            channel.value(file(params.vep_cache, checkIfExists: true)),
            channel.value(file(params.vep_plugins, checkIfExists: true)),
            channel.value(tuple(file(params.clinvar, checkIfExists: true), file("${params.clinvar}.tbi", checkIfExists: true))),
            channel.value(tuple(file(params.alphamissense, checkIfExists: true), file("${params.alphamissense}.tbi", checkIfExists: true))),
            channel.value(tuple(file(params.revel, checkIfExists: true), file("${params.revel}.tbi", checkIfExists: true)))
        )
        ch_qc = ch_qc.mix(VEP_ANNOTATE.out.report)

        if (params.hpo_dir) {
            def use_spliceai = params.spliceai.toString() == 'true' ||
                (params.spliceai.toString() == 'auto' && file("${params.conda_dir}/envs/spliceai/bin/python").exists())
            def ch_classify
            if (use_spliceai) {
                SPLICEAI(VEP_ANNOTATE.out.vcf, channel.value(file("${projectDir}/../scripts", checkIfExists: true)))
                ch_classify = VEP_ANNOTATE.out.vcf.join(SPLICEAI.out.vcf)
            } else {
                def no_splice = file("${projectDir}/assets/NO_SPLICEAI", checkIfExists: true)
                ch_classify = VEP_ANNOTATE.out.vcf.map { meta, vcf, tbi -> tuple(meta, vcf, tbi, no_splice) }
            }
            def ch_cnv_targets
            if (params.cnv_panel) {
                def ch_cnv_scripts = channel.value(file("${projectDir}/../cnv", checkIfExists: true))
                ch_cnv_targets = channel.value(file(params.cnv_targets, checkIfExists: true))
                CNV_COUNTS(PREPROCESS.out.bam, ch_cnv_targets, ch_cnv_scripts)
                CNV_CALL(CNV_COUNTS.out.counts,
                         channel.value(file(params.cnv_panel, checkIfExists: true)), ch_cnv_scripts)
                ch_classify = ch_classify.join(CNV_CALL.out.calls)
            } else {
                def no_cnv = file("${projectDir}/assets/NO_CNV", checkIfExists: true)
                def no_qc  = file("${projectDir}/assets/NO_CNV_QC", checkIfExists: true)
                ch_cnv_targets = channel.value(file("${projectDir}/assets/NO_CNV_TARGETS", checkIfExists: true))
                ch_classify = ch_classify.map { meta, vcf, tbi, splice -> tuple(meta, vcf, tbi, splice, no_cnv, no_qc) }
            }
            ACMG_CLASSIFY(
                ch_classify,
                channel.value(file(params.loeuf, checkIfExists: true)),
                channel.value(file(params.clinvar_index, checkIfExists: true)),
                channel.value(file(params.hpo_dir, checkIfExists: true)),
                ch_fasta, ch_fai, ch_cnv_targets
            )
            // gather each sample's classification + QC files (joined on the sample's meta map)
            ch_report_input = ACMG_CLASSIFY.out.json
                .join(MOSDEPTH.out.report_qc)
                .join(PREPROCESS.out.md_metrics)
                .join(CALL_VARIANTS.out.stats)
            REPORT(ch_report_input)
        }
    }

    MULTIQC(ch_qc.collect())
}
