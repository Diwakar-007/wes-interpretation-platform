// ACMG classification + phenotype-driven gene ranking (wesinterp)
process ACMG_CLASSIFY {
    tag "${meta.id}"
    label 'process_low'
    publishDir path: { "${params.outdir}/${meta.id}/interpretation" }, mode: 'copy'

    input:
    tuple val(meta), path(vcf), path(tbi), path(spliceai)   // spliceai: assets/NO_SPLICEAI when not run
    path loeuf
    path clinvar_index
    path hpo_dir
    path fasta          // tandem-repeat check for PM4/BP3
    path fai

    output:
    tuple val(meta), path("${meta.id}.acmg.json"), emit: json
    path "${meta.id}.acmg.tsv",       emit: tsv
    path "${meta.id}.candidates.tsv", emit: candidates

    script:
    def terms = meta.hpo_terms ?: (params.hpo_terms ?: '')
    def splice = spliceai.name == 'NO_SPLICEAI' ? '' : "--spliceai ${spliceai}"
    """
    wesinterp classify \\
        --vcf ${vcf} \\
        --loeuf ${loeuf} \\
        --clinvar-index ${clinvar_index} \\
        --hpo-dir ${hpo_dir} \\
        --hpo-terms "${terms}" ${splice} \\
        --fasta ${fasta} \\
        --out ${meta.id}.acmg.tsv \\
        --json ${meta.id}.acmg.json \\
        --candidates ${meta.id}.candidates.tsv
    """
}
