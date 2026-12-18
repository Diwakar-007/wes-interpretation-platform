// SpliceAI splicing predictions for the rare, non-null variants of a VEP-annotated VCF
// (candidates chosen by `wesinterp spliceai-select`; scoring by scripts/spliceai_batch.py, which matches
// the official CLI). Runs on CPU in the `spliceai` conda env: roughly 75 variants a minute on 6 cores.
process SPLICEAI {
    tag "${meta.id}"
    publishDir path: { "${params.outdir}/${meta.id}/vcf" }, mode: 'copy', pattern: '*.spliceai.vcf.gz'

    input:
    tuple val(meta), path(vcf), path(tbi)
    path scripts        // the repo's scripts/ folder (run_spliceai.sh + spliceai_batch.py)

    output:
    tuple val(meta), path("${meta.id}.spliceai.vcf.gz"), emit: vcf

    script:
    def workers = Math.max(1, (task.cpus / 2) as int)
    """
    SPLICEAI_WORKERS=${workers} SPLICEAI_THREADS=2 WES_FASTA=${params.fasta} WES_CONDA=${params.conda_dir} \\
        bash ${scripts}/run_spliceai.sh ${vcf} spliceai
    mv spliceai/spliceai.vcf.gz ${meta.id}.spliceai.vcf.gz
    """
}
