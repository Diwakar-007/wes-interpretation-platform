// Align to the reference and coordinate-sort.
// -K fixes the batch size so results are identical regardless of thread count.
// -Y uses soft-clipping for supplementary alignments (GATK best practice).
// Sorting runs after bwa exits instead of in a pipe: bwa holds a 5.6 GB index, and a concurrent sort (+1.7 GB) pushed
// a 16 GB laptop into host paging, which slows bwa's random index access ~100x.
process BWA_MEM {
    tag "${meta.id}"
    label 'process_high'

    input:
    tuple val(meta), path(r1), path(r2)
    path fasta
    path fai
    path bwa_index

    output:
    tuple val(meta), path("${meta.id}.sorted.bam"), emit: bam

    script:
    def read_group = "@RG\\tID:${meta.id}\\tSM:${meta.id}\\tPL:ILLUMINA\\tLB:${meta.id}"
    """
    set -o pipefail
    bwa mem -K 100000000 -Y -t ${task.cpus} -R '${read_group}' ${fasta} ${r1} ${r2} \\
        | samtools view -1 -o ${meta.id}.unsorted.bam -
    samtools sort -@ ${task.cpus} -m 768M -o ${meta.id}.sorted.bam ${meta.id}.unsorted.bam
    rm ${meta.id}.unsorted.bam
    """
}
