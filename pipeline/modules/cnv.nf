// Exon-level CNV calling with ExomeDepth (runs only when --cnv_panel is set; conda env `cnv`, scripts/setup/11_cnv.sh)

// Read counts per MANE Select coding exon
process CNV_COUNTS {
    tag "${meta.id}"
    label 'process_low'
    publishDir path: { "${params.outdir}/${meta.id}/cnv" }, mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path targets        // BED from cnv/make_targets.py
    path cnv_scripts    // the repo's cnv/ folder

    output:
    tuple val(meta), path("${meta.id}.counts.tsv"), emit: counts

    script:
    """
    Rscript ${cnv_scripts}/exomedepth_counts.R --bam ${bam} --targets ${targets} --out ${meta.id}.counts.tsv
    """
}

// Calls against the reference panel (panel.tsv + counts of same-kit exomes); the sample itself is left out
process CNV_CALL {
    tag "${meta.id}"
    label 'process_medium'
    publishDir path: { "${params.outdir}/${meta.id}/cnv" }, mode: 'copy'

    input:
    tuple val(meta), path(counts)
    path panel
    path cnv_scripts

    output:
    tuple val(meta), path("${meta.id}.cnv.tsv"), path("${meta.id}.cnv_qc.tsv"), emit: calls

    script:
    """
    Rscript ${cnv_scripts}/exomedepth_call.R --test ${counts} --sample ${meta.id} --sex "${meta.sex ?: ''}" \\
        --panel ${panel} --out ${meta.id}.cnv.tsv --qc ${meta.id}.cnv_qc.tsv
    """
}
