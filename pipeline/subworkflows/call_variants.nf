// BAM -> filtered, normalised VCF.
//   --caller gatk (default): scattered HaplotypeCaller gVCFs -> merged gVCF -> GenotypeGVCFs -> tuned hard filters
//   --caller deepvariant:    DeepVariant WES model (Docker)
include { HAPLOTYPECALLER } from '../modules/haplotypecaller'
include { MERGE_GVCFS     } from '../modules/merge_gvcfs'
include { GENOTYPE_GVCFS  } from '../modules/genotype_gvcfs'
include { HARD_FILTER     } from '../modules/hard_filter'
include { DEEPVARIANT     } from '../modules/deepvariant'
include { BCFTOOLS_STATS  } from '../modules/bcftools_stats'

workflow CALL_VARIANTS {
    take:
    bam          // tuple(meta, bam, bai)
    fasta
    fai
    dict
    scattered    // list of interval_list shards
    padded       // padded.interval_list (whole calling region)

    main:
    def ch_vcf = null
    if (params.caller == 'deepvariant') {
        DEEPVARIANT(bam, fasta, fai, dict, padded)
        ch_vcf = DEEPVARIANT.out.vcf
    } else if (params.caller == 'gatk') {
        // one HaplotypeCaller task per (sample, shard), then gather the shards of each sample
        ch_hc_input = bam.combine(scattered.flatten())
        HAPLOTYPECALLER(ch_hc_input, fasta, fai, dict)
        MERGE_GVCFS(HAPLOTYPECALLER.out.gvcf.groupTuple(), dict)
        GENOTYPE_GVCFS(MERGE_GVCFS.out.gvcf, fasta, fai, dict)
        HARD_FILTER(GENOTYPE_GVCFS.out.vcf, fasta, fai, dict)
        ch_vcf = HARD_FILTER.out.vcf
    } else {
        error("--caller must be 'gatk' or 'deepvariant' (got '${params.caller}')")
    }
    BCFTOOLS_STATS(ch_vcf, fasta)

    emit:
    vcf   = ch_vcf                 // tuple(meta, vcf.gz, tbi)
    qc    = BCFTOOLS_STATS.out.stats
    stats = BCFTOOLS_STATS.out.stats_tuple
}
