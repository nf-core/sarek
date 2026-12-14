//
// ANNOTATION
//

include { BCFTOOLS_ANNOTATE                             } from '../../../modules/nf-core/bcftools/annotate'
include { ENSEMBLVEP_VEP                                } from '../../../modules/nf-core/ensemblvep/vep'
include { ENSEMBLVEP_VEP as VCF_ANNOTATE_MERGE          } from '../../../modules/nf-core/ensemblvep/vep'
include { VCF_ANNOTATE_SNPEFF                           } from '../../nf-core/vcf_annotate_snpeff'
include { SNPSIFT_ANNMEM                                } from '../../../modules/nf-core/snpsift/annmem'

workflow VCF_ANNOTATE_ALL {
    take:
    vcf                        // channel: [ val(meta), vcf ]
    fasta
    tools                      // Mandatory, list of tools to apply
    snpeff_db
    snpeff_cache
    vep_genome
    vep_species
    vep_cache_version
    vep_cache
    vep_extra_files
    bcftools_annotations
    bcftools_annotations_index
    bcftools_columns
    bcftools_header_lines
    snpsift_db                  // channel: [[databases], [tbis], [vardbs], [fields], [prefixes]]

    main:
    vcf_ann = channel.empty()
    tab_ann = channel.empty()
    json_ann = channel.empty()

    if ('bcfann' in tools) {
        BCFTOOLS_ANNOTATE(
            vcf.map { meta, vcf_ -> [meta, vcf_, []] }.combine(bcftools_annotations).combine(bcftools_annotations_index).combine(bcftools_columns).combine(bcftools_header_lines).map{meta, vcf_, index, ann, ann_index, cols, header -> [meta, vcf_, index, ann, ann_index, cols, header, []]}
        )

        vcf_ann = vcf_ann.mix(BCFTOOLS_ANNOTATE.out.vcf.join(BCFTOOLS_ANNOTATE.out.index, failOnDuplicate: true, failOnMismatch: true))
    }

    if ('merge' in tools || 'snpeff' in tools) {
        VCF_ANNOTATE_SNPEFF(vcf, snpeff_db, snpeff_cache)

        vcf_ann = vcf_ann.mix(VCF_ANNOTATE_SNPEFF.out.vcf_tbi)
    }

    if ('merge' in tools) {
        vcf_ann_for_merge = VCF_ANNOTATE_SNPEFF.out.vcf_tbi.map { meta, vcf_, _tbi -> [meta, vcf_, []] }
        VCF_ANNOTATE_MERGE(vcf_ann_for_merge, vep_genome, vep_species, vep_cache_version, vep_cache, fasta, vep_extra_files, [[], []])

        vcf_ann = vcf_ann.mix(VCF_ANNOTATE_MERGE.out.vcf.join(VCF_ANNOTATE_MERGE.out.tbi, failOnDuplicate: true, failOnMismatch: true))
    }

    if ('vep' in tools) {
        vcf_for_vep = vcf.map { meta, vcf_ -> [meta, vcf_, []] }
        ENSEMBLVEP_VEP(vcf_for_vep, vep_genome, vep_species, vep_cache_version, vep_cache, fasta, vep_extra_files, [[], []])

        vcf_ann = vcf_ann.mix(ENSEMBLVEP_VEP.out.vcf.join(ENSEMBLVEP_VEP.out.tbi, failOnDuplicate: true, failOnMismatch: true))
        tab_ann = tab_ann.mix(ENSEMBLVEP_VEP.out.tab)
        json_ann = json_ann.mix(ENSEMBLVEP_VEP.out.json)
    }

    // SnpSift runs on all final annotated outputs
    // If no other annotators were used, fall back to original vcf
    if ('snpsift' in tools) {
        def has_other_annotators = ['merge', 'snpeff', 'vep', 'bcfann'].any { tool -> tool in tools }
        def snpsift_input = 'merge' in tools
            ? VCF_ANNOTATE_MERGE.out.vcf.map { meta, vcf_ -> [meta, vcf_, []] }
            : (has_other_annotators ? vcf_ann.map { meta, vcf_, _tbi -> [meta, vcf_, []] } : vcf.map { meta, vcf_ -> [meta, vcf_, []] })

        SNPSIFT_ANNMEM(snpsift_input, snpsift_db)
        // Multiple upstream annotators share meta, so include output filename in join key
        vcf_ann = vcf_ann.mix(
            SNPSIFT_ANNMEM.out.vcf
                .map { meta, vcf_ -> [meta, vcf_.name, vcf_] }
                .join(
                    SNPSIFT_ANNMEM.out.tbi.map { meta, tbi -> [meta, tbi.baseName, tbi] },
                    by: [0, 1],
                    failOnDuplicate: true,
                    failOnMismatch: true,
                )
                .map { meta, _name, vcf_, tbi -> [meta, vcf_, tbi] }
        )
    }

    emit:
    vcf_ann  // channel: [ val(meta), vcf.gz, vcf.gz.tbi ]
    tab_ann
    json_ann
}
