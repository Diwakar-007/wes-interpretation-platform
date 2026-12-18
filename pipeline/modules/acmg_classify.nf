// ACMG classification + phenotype-driven gene ranking (wesinterp), with CNV classification when CNVs were called
process ACMG_CLASSIFY {
    tag "${meta.id}"
    label 'process_low'
    publishDir path: { "${params.outdir}/${meta.id}/interpretation" }, mode: 'copy'

    input:
    // spliceai: assets/NO_SPLICEAI when not run; cnv, cnv_qc: assets/NO_CNV, NO_CNV_QC when CNVs were not called
    tuple val(meta), path(vcf), path(tbi), path(spliceai), path(cnv), path(cnv_qc)
    path loeuf
    path clinvar_index
    path hpo_dir
    path fasta          // tandem-repeat check for PM4/BP3
    path fai
    path cnv_targets    // gene models for CNV frame analysis (assets/NO_CNV_TARGETS when not used)

    output:
    tuple val(meta), path("${meta.id}.acmg.json"), emit: json
    path "${meta.id}.acmg.tsv",       emit: tsv
    path "${meta.id}.candidates.tsv", emit: candidates
    path "${meta.id}.cnv_classified.tsv", optional: true, emit: cnv

    script:
    def terms = meta.hpo_terms ?: (params.hpo_terms ?: '')
    def splice = spliceai.name == 'NO_SPLICEAI' ? '' : "--spliceai ${spliceai}"
    def cnv_args = cnv.name == 'NO_CNV' ? '' :
        "--cnv ${cnv} --cnv-qc ${cnv_qc} --cnv-out ${meta.id}.cnv_classified.tsv" +
        (cnv_targets.name == 'NO_CNV_TARGETS' ? '' : " --cnv-targets ${cnv_targets}")
    """
    wesinterp classify \\
        --vcf ${vcf} \\
        --loeuf ${loeuf} \\
        --clinvar-index ${clinvar_index} \\
        --hpo-dir ${hpo_dir} \\
        --hpo-terms "${terms}" ${splice} ${cnv_args} \\
        --sex "${meta.sex ?: ''}" \\
        --fasta ${fasta} \\
        --out ${meta.id}.acmg.tsv \\
        --json ${meta.id}.acmg.json \\
        --candidates ${meta.id}.candidates.tsv
    """
}
