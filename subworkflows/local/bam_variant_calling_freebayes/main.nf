//
// FREEBAYES variant calling
//
// For all modules here:
// A when clause condition is defined in the conf/modules.config to determine if the module should be run

include { FREEBAYES_ROUND_GQ                         } from '../../../modules/local/freebayes_round_gq'
include { BCFTOOLS_SORT                              } from '../../../modules/nf-core/bcftools/sort'
include { FREEBAYES                                  } from '../../../modules/nf-core/freebayes'
include { GATK4_MERGEVCFS as MERGE_FREEBAYES         } from '../../../modules/nf-core/gatk4/mergevcfs'
include { HTSLIB_BGZIPTABIX as TABIX_VC_FREEBAYES      } from '../../../modules/nf-core/htslib/bgziptabix'
include { HTSLIB_BGZIPTABIX as TABIX_VC_FREEBAYES_FILT } from '../../../modules/nf-core/htslib/bgziptabix'
include { VCFLIB_VCFFILTER                           } from '../../../modules/nf-core/vcflib/vcffilter'

workflow BAM_VARIANT_CALLING_FREEBAYES {
    take:
    ch_cram      // channel: [mandatory] [ meta, cram1, crai1, cram2, crai2 ] or [ meta, cram, crai, [], [] ]
    ch_dict      // channel: [mandatory] [ meta, dict ]
    ch_fasta     // channel: [mandatory] [ meta, fasta ]
    ch_fasta_fai // channel: [mandatory] [ meta, fasta_fai ]
    ch_intervals // channel: [mandatory] [ intervals, num_intervals ] or [ [], 0 ] if no intervals

    main:
    // Combine cram and intervals for spread and gather strategy
    cram_intervals = ch_cram.combine(ch_intervals)
        // Move num_intervals to meta map and reorganize channel for FREEBAYES module
        .map{ meta, cram1, crai1, cram2, crai2, intervals, num_intervals -> [ meta + [ num_intervals:num_intervals ], cram1, crai1, cram2, crai2, intervals ]}

    FREEBAYES(cram_intervals, ch_fasta, ch_fasta_fai, [[id:'null'], []], [[id:'null'], []], [[id:'null'], []])

    BCFTOOLS_SORT(FREEBAYES.out.vcf)

    bcftools_vcf_out = BCFTOOLS_SORT.out.vcf.branch { meta, _vcf ->
        paired: meta.num_intervals > 1 && meta.normal_id != null && meta.tumor_id != null
        intervals: meta.num_intervals > 1
        no_intervals: meta.num_intervals <= 1
    }

    // MergeVcfs can declare GQ as Integer while copying fractional sample values.
    FREEBAYES_ROUND_GQ(bcftools_vcf_out.paired)
    vcf_to_merge = bcftools_vcf_out.intervals
        .mix(FREEBAYES_ROUND_GQ.out.vcf)
        .map { meta, vcf -> [groupKey(meta, meta.num_intervals), vcf] }
        .groupTuple()
    MERGE_FREEBAYES(vcf_to_merge, ch_dict)

    // Only when no_intervals
    TABIX_VC_FREEBAYES(bcftools_vcf_out.no_intervals.map{ meta, vcf -> [ meta, vcf, [], [] ] }, 'compress', true, '')

    // Mix intervals and no_intervals channels together, including the tabix index
    merged_vcf_with_tbi = MERGE_FREEBAYES.out.vcf
        .join(MERGE_FREEBAYES.out.tbi, by: [0])
        .map{ meta, vcf, tbi -> [ meta - meta.subMap('num_intervals') + [ variantcaller:'freebayes' ], vcf, tbi ] }

    no_intervals_with_tbi = bcftools_vcf_out.no_intervals
        .join(TABIX_VC_FREEBAYES.out.index, by: [0])
        .map{ meta, vcf, tbi -> [ meta - meta.subMap('num_intervals') + [ variantcaller:'freebayes' ], vcf, tbi ] }

    // Final channel with VCF and its index
    ch_vcf = merged_vcf_with_tbi.mix(no_intervals_with_tbi)

    VCFLIB_VCFFILTER(ch_vcf)

    vcf_filtered = VCFLIB_VCFFILTER.out.vcf

    // Index the filtered VCFs
    TABIX_VC_FREEBAYES_FILT(vcf_filtered.map{ meta, vcf -> [ meta, vcf, [], [] ] }, 'compress', true, '')

    emit:
    vcf_unfiltered = ch_vcf // channel: [ meta, vcf, tbi ]

    // Use the QUAL filtered vcfs for the next steps
    vcf = vcf_filtered                         // channel: [ meta, vcf ]
    tbi = TABIX_VC_FREEBAYES_FILT.out.index    // channel: [ meta, tbi ]
}
