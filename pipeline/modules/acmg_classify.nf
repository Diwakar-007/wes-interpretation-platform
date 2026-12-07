// ACMG classification + phenotype-driven gene ranking (wesinterp)
process ACMG_CLASSIFY {
    tag "${meta.id}"
    label 'process_low'
    publishDir path: { "${params.outdir}/${meta.id}/interpretation" }, mode: 'copy'

    input:
    tuple val(meta), path(vcf), path(tbi)
    path loeuf
    path clinvar_index
    path hpo_dir

    output:
    tuple val(meta), path("${meta.id}.acmg.json"), emit: json
    path "${meta.id}.acmg.tsv",       emit: tsv
    path "${meta.id}.candidates.tsv", emit: candidates

    script:
    def terms = meta.hpo_terms ?: (params.hpo_terms ?: '')
    """
    wesinterp classify \\
        --vcf ${vcf} \\
        --loeuf ${loeuf} \\
        --clinvar-index ${clinvar_index} \\
        --hpo-dir ${hpo_dir} \\
        --hpo-terms "${terms}" \\
        --out ${meta.id}.acmg.tsv \\
        --json ${meta.id}.acmg.json \\
        --candidates ${meta.id}.candidates.tsv
    """
}
