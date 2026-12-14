//
// CONTROLFREEC somatc variant calling
//
// For all modules here:
// A when clause condition is defined in the conf/modules.config to determine if the module should be run

include { CONTROLFREEC_FREEC              as FREEC_SOMATIC       } from '../../../modules/nf-core/controlfreec/freec/main'
include { CONTROLFREEC_ASSESSSIGNIFICANCE as ASSESS_SIGNIFICANCE } from '../../../modules/nf-core/controlfreec/assesssignificance/main'
include { CONTROLFREEC_FREEC2BED          as FREEC2BED           } from '../../../modules/nf-core/controlfreec/freec2bed/main'
include { CONTROLFREEC_FREEC2CIRCOS       as FREEC2CIRCOS        } from '../../../modules/nf-core/controlfreec/freec2circos/main'
include { CONTROLFREEC_MAKEGRAPH2         as MAKEGRAPH2           } from '../../../modules/nf-core/controlfreec/makegraph2/main'

workflow BAM_VARIANT_CALLING_SOMATIC_CONTROLFREEC {
    take:
    controlfreec_input       // channel: [mandatory] [meta, pileup_normal, pileup_tumor, [], [], [], []]
    fasta                    // channel: [mandatory]
    fasta_fai                // channel: [mandatory]
    dbsnp                    // channel: [mandatory]
    dbsnp_tbi                // channel: [mandatory]
    chr_files                // channel: [mandatory]
    mappability              // channel: [mandatory]
    intervals_bed            // channel: [optional]  Contains a bed file of all intervals combined provided with the cram input(s). Should be empty for WGS

    main:

    FREEC_SOMATIC(controlfreec_input, fasta, fasta_fai, [], dbsnp, dbsnp_tbi, chr_files, mappability, intervals_bed, [])

    // WGS emits both normal and tumour files; _info.txt is only written for the tumour sample
    tumor_outputs = FREEC_SOMATIC.out.info
        .join(FREEC_SOMATIC.out.CNV, failOnDuplicate: true, failOnMismatch: true)
        .join(FREEC_SOMATIC.out.ratio, failOnDuplicate: true, failOnMismatch: true)
        .join(FREEC_SOMATIC.out.BAF, failOnDuplicate: true, failOnMismatch: true)
        .map { meta, info, cnv, ratio, baf ->
            def prefix = info.name.replaceFirst('_info\\.txt$', '')
            [
                meta,
                selectTumorFile(cnv, "${prefix}_CNVs", 'CNVs', meta),
                selectTumorFile(ratio, "${prefix}_ratio.txt", 'Ratio', meta),
                selectTumorFile(baf, "${prefix}_BAF.txt", 'BAF', meta),
            ]
        }
        .multiMap { meta, cnv, ratio, baf ->
            assess_significance: [meta, cnv, ratio]
            ratio: [meta, ratio]
            makegraph: [meta, ratio, baf]
        }

    ASSESS_SIGNIFICANCE(tumor_outputs.assess_significance)
    FREEC2BED(tumor_outputs.ratio)
    FREEC2CIRCOS(tumor_outputs.ratio)
    MAKEGRAPH2(tumor_outputs.makegraph)
}

def selectTumorFile(files, expected_name, label, meta) {
    def file_list = files instanceof List ? files : [files]
    def tumor_file = file_list.find { file -> file.name == expected_name }
    if (!tumor_file) {
        error("${label} tumour file '${expected_name}' not found for sample ${meta.id}")
    }
    return tumor_file
}
