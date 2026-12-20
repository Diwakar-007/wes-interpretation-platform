// DeepVariant (WES model, CPU) as an alternative to HaplotypeCaller + hard filters: `--caller deepvariant`.
// On four GIAB exomes it beat GATK with tuned hard filters on SNV and indel F1 (validation/giab/deepvariant).
// Runs the official Docker image (Docker must be available); the staged BAM and reference are mounted by their real
// paths, because Nextflow stages inputs as symlinks. RefCall records (no variant) are dropped; the rest is split
// and left-aligned like the GATK branch, so annotation sees the same kind of VCF. The gVCF is DeepVariant's own and
// is not used by scripts/trio_genotype.sh (GATK joint genotyping needs HaplotypeCaller gVCFs).
process DEEPVARIANT {
    tag "${meta.id}"
    label 'process_high'
    publishDir path: { "${params.outdir}/${meta.id}/vcf" }, mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path fasta
    path fai
    path dict
    path padded     // padded.interval_list from PREPARE_INTERVALS

    output:
    tuple val(meta), path("${meta.id}.filtered.vcf.gz"), path("${meta.id}.filtered.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path("${meta.id}.dv.g.vcf.gz"), path("${meta.id}.dv.g.vcf.gz.tbi"), emit: gvcf

    script:
    """
    # interval_list (1-based, closed) -> BED
    grep -v '^@' ${padded} | awk 'BEGIN{OFS="\\t"} {print \$1, \$2 - 1, \$3}' > regions.bed
    # BQSR writes the BAM and its .bai side by side, so mounting the BAM's real folder brings the index along
    bam_real=\$(readlink -f ${bam}); ref_real=\$(readlink -f ${fasta})
    [ -e "\${bam_real%.bam}.bai" ] || [ -e "\${bam_real}.bai" ] || { echo "no index next to \$bam_real" >&2; exit 1; }
    mkdir -p dv
    docker run --rm -u "\$(id -u):\$(id -g)" \\
        -v "\$(dirname "\$bam_real"):/bam:ro" \\
        -v "\$(dirname "\$ref_real"):/ref:ro" -v "\$PWD:/work" \\
        ${params.deepvariant_image} /opt/deepvariant/bin/run_deepvariant \\
            --model_type=WES --ref="/ref/\$(basename "\$ref_real")" \\
            --reads="/bam/\$(basename "\$bam_real")" \\
            --regions=/work/regions.bed --num_shards=${task.cpus} \\
            --output_vcf=/work/dv/${meta.id}.dv.vcf.gz --output_gvcf=/work/${meta.id}.dv.g.vcf.gz \\
            --intermediate_results_dir=/work/dv/tmp
    bcftools view -e 'FILTER="RefCall"' -Ou dv/${meta.id}.dv.vcf.gz \\
        | bcftools norm -m -any -f ${fasta} -Oz -o ${meta.id}.filtered.vcf.gz
    bcftools index -t ${meta.id}.filtered.vcf.gz
    rm -rf dv/tmp
    """
}
