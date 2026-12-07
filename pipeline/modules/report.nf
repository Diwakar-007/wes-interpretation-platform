// HTML + PDF report. QC files are arranged in the folder layout `wesinterp report` expects.
process REPORT {
    tag "${meta.id}"
    label 'process_low'
    publishDir path: { "${params.outdir}/${meta.id}/report" }, mode: 'copy'

    input:
    tuple val(meta), path(json), path(mosdepth), path(md_metrics), path(bcftools_stats)

    output:
    tuple val(meta), path("${meta.id}.report.pdf"), emit: pdf
    path "${meta.id}.report.html", emit: html

    script:
    def sex        = (meta.sex ?: 'Not provided').replace('"', "'")
    def indication = (meta.indication ?: (params.indication ?: '')).replace('"', "'")
    """
    mkdir -p sample/qc/mosdepth sample/qc/markduplicates sample/qc/bcftools
    cp -L ${mosdepth} sample/qc/mosdepth/
    cp -L ${md_metrics} sample/qc/markduplicates/
    cp -L ${bcftools_stats} sample/qc/bcftools/

    wesinterp report \\
        --json ${json} \\
        --out-html ${meta.id}.report.html \\
        --out-pdf ${meta.id}.report.pdf \\
        --sample-id ${meta.id} \\
        --sex "${sex}" \\
        --indication "${indication}" \\
        --sample-dir sample
    """
}
