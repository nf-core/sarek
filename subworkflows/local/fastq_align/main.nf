//
// MAPPING
//

include { BWAMEM2_MEM            } from '../../../modules/nf-core/bwamem2/mem'
include { BWAMEM3_MEM            } from '../../../modules/nf-core/bwamem3/mem'
include { BWA_MEM as BWAMEM1_MEM } from '../../../modules/nf-core/bwa/mem'
include { DRAGMAP_ALIGN          } from '../../../modules/nf-core/dragmap/align'
include { SENTIEON_BWAMEM        } from '../../../modules/nf-core/sentieon/bwamem'

workflow FASTQ_ALIGN {
    take:
    reads // channel: [mandatory] meta, reads
    index // channel: [mandatory] index
    sort  // boolean: [mandatory] true -> sort, false -> don't sort
    fasta
    fasta_fai
    aligner // string: [mandatory] aligner used to map the reads

    main:

    reports = channel.empty()

    // Only the selected aligner gets reads
    BWAMEM1_MEM(reads.filter { _meta, _reads -> aligner == 'bwa-mem' }, index, [[id:'no_fasta'], []], sort)
    BWAMEM2_MEM(reads.filter { _meta, _reads -> aligner == 'bwa-mem2' }, index, [[id:'no_fasta'], []], sort)
    BWAMEM3_MEM(reads.filter { _meta, _reads -> aligner == 'bwa-mem3' }, index, [[id:'no_fasta'], []], sort, false) // bwa-mem3 uses the bwa-mem2 index
    DRAGMAP_ALIGN(reads.filter { _meta, _reads -> aligner == 'dragmap' }, index, [[id:'no_fasta'], []], sort)
    // The sentieon-bwamem-module does sorting as part of the conversion from sam to bam.
    SENTIEON_BWAMEM(reads.filter { _meta, _reads -> aligner == 'sentieon-bwamem' }, index, fasta, fasta_fai)

    // Get the bam files from the aligner
    // Only one aligner is run
    bam = channel.empty()
    bam = bam.mix(BWAMEM1_MEM.out.bam)
    bam = bam.mix(BWAMEM2_MEM.out.bam)
    bam = bam.mix(BWAMEM3_MEM.out.aligned)
    bam = bam.mix(DRAGMAP_ALIGN.out.bam)
    bam = bam.mix(SENTIEON_BWAMEM.out.bam_and_bai.map{ meta, bam_file, _bai -> [ meta, bam_file ] })

    bai = SENTIEON_BWAMEM.out.bam_and_bai.map{ meta, _bam_file, bai -> [ meta, bai ] }

    // Gather reports of all tools used
    reports = reports.mix(DRAGMAP_ALIGN.out.log)

    emit:
    bam      // channel: [ [meta], bam ]
    bai      // channel: [ [meta], bai ]
    reports
}
