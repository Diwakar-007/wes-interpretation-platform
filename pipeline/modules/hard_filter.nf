// Hard filters (VQSR needs many samples, so single exomes use hard filters), tuned on GIAB exomes; then split
// multi-allelic sites and left-align indels so annotation is consistent. Failing variants are kept but tagged in
// the FILTER column. The commands are in pipeline/bin/hard_filter.sh, shared with validation/giab/filters.
process HARD_FILTER {
    tag "${meta.id}"
    label 'process_low'
    publishDir path: { "${params.outdir}/${meta.id}/vcf" }, mode: 'copy'

    input:
    tuple val(meta), path(vcf), path(tbi)
    path fasta
    path fai
    path dict

    output:
    tuple val(meta), path("${meta.id}.filtered.vcf.gz"), path("${meta.id}.filtered.vcf.gz.tbi"), emit: vcf

    script:
    """
    hard_filter.sh ${vcf} ${fasta} ${meta.id}.filtered.vcf.gz
    """
}
