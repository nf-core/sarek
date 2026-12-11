include { GATK4_CNNSCOREVARIANTS      as CNNSCOREVARIANTS               } from '../../../modules/nf-core/gatk4/cnnscorevariants/main'
include { GATK4_FILTERVARIANTTRANCHES as FILTERVARIANTTRANCHES          } from '../../../modules/nf-core/gatk4/filtervarianttranches/main'

workflow VCF_VARIANT_FILTERING_HAPLOTYPECALLER {

    take:
    vcf                    // channel: [ meta, vcf, tbi ]
    fasta                  // channel: [ meta, fasta ]
    fasta_fai              // channel: [ meta, fasta_fai ]
    dict                   // channel: [ meta, dict ]
    intervals_bed_combined // channel: intervals/target regions in one file unzipped, no_intervals.bed if no_intervals
    known_sites_indels
    known_sites_indels_tbi
    known_sites_snps
    known_sites_snps_tbi

    main:
    fasta_     = fasta.map{ _meta, fasta_file -> [ fasta_file ] }
    fasta_fai_ = fasta_fai.map{ _meta, fasta_fai_file -> [ fasta_fai_file ] }
    dict_      = dict.map{ _meta, dict_file -> [ dict_file ] }
    // FilterVariantTranches uses every known site as a resource
    known_sites     = known_sites_indels.concat(known_sites_snps).flatten().unique().collect()
    known_sites_tbi = known_sites_indels_tbi.concat(known_sites_snps_tbi).flatten().unique().collect()

    // FilterVariantTranches fails when no SNP or indel record carries a CNN score
    // The check runs in map, because branch hides its error() message behind an InvocationTargetException
    vcf_branch = vcf
        .map { meta, vcf_, tbi -> [ meta, vcf_, tbi, hasSnpOrIndel(vcf_) ] }
        .branch { meta, vcf_, tbi, has_snp_or_indel ->
            to_filter: has_snp_or_indel
                return [ meta, vcf_, tbi ]
            skip: true
                return [ meta, vcf_, tbi ]
        }
    vcf_branch.skip.subscribe { meta, _vcf, _tbi -> log.warn("${meta.id} (${meta.variantcaller}): VCF has no SNP or indel records, skipping CNNScoreVariants and FilterVariantTranches") }

    // Don't scatter/gather by intervals, because especially for small regions (targeted or WGS), it easily fails with 0 SNPS in region
    cnn_in = vcf_branch.to_filter.combine(intervals_bed_combined).map{ meta, vcf_, tbi, intervals -> [ meta, vcf_, tbi, [], intervals ] }

    CNNSCOREVARIANTS(cnn_in, fasta_, fasta_fai_, dict_, [], [])

    FILTERVARIANTTRANCHES(CNNSCOREVARIANTS.out.vcf.join(CNNSCOREVARIANTS.out.tbi, failOnDuplicate: true, failOnMismatch: true).combine(intervals_bed_combined), known_sites, known_sites_tbi, fasta_, fasta_fai_, dict_)

    filtered_vcf = FILTERVARIANTTRANCHES.out.vcf
        .mix(vcf_branch.skip.map{ meta, vcf_, _tbi -> [ meta, vcf_ ] })
        // remove no longer necessary field: num_intervals
        .map{ meta, vcf_ -> [ meta - meta.subMap('num_intervals'), vcf_ ] }

    filtered_tbi = FILTERVARIANTTRANCHES.out.tbi
        .mix(vcf_branch.skip.map{ meta, _vcf, tbi -> [ meta, tbi ] })
        // remove no longer necessary field: num_intervals
        .map{ meta, tbi -> [ meta - meta.subMap('num_intervals'), tbi ] }


    emit:
    filtered_vcf
    filtered_tbi

}

// True when any ALT allele of a record is a SNP or an indel, so unusual ALT alleles run the filter rather than skip it
def hasSnpOrIndel(vcf) {
    def advice = 'Check the output of the variant calling step for this sample, or delete the file and re-run with -resume.'
    def line_number = 0
    def malformed = false
    def found = false
    try {
        found = vcf.withInputStream { raw ->
            def buffered = new BufferedInputStream(raw)
            // On JDK < 23, GZIPInputStream only reads the next BGZF block if available() > 0, which S3 streams often report as 0
            def all_blocks = [ read: { -> buffered.read() }, available: { -> 1 } ] as InputStream
            new java.util.zip.GZIPInputStream(all_blocks).newReader().withCloseable { reader ->
                reader.lines().anyMatch { line ->
                    line_number += 1
                    if (line.startsWith('#') || line.isBlank()) {
                        return false
                    }
                    def fields = line.split('\t', 6)
                    // error() cannot be thrown from inside the stream, so stop here and report below
                    malformed = fields.size() < 5
                    if (malformed) {
                        return true
                    }
                    def ref = fields[3]
                    // '.' also excludes single breakends such as G. and .G
                    return fields[4].tokenize(',').any { alt ->
                        !alt.contains('.') && alt != '*' && !alt.startsWith('<') && !alt.contains('[') && !alt.contains(']') && (alt.length() != ref.length() || ref.length() == 1)
                    }
                }
            }
        }
    } catch (java.io.IOException | java.io.UncheckedIOException e) {
        error("VCF ${vcf.toUriString()} is truncated or is not a valid bgzipped VCF (${e.message}). ${advice}")
    }
    if (malformed) {
        error("VCF ${vcf.toUriString()}: line ${line_number} has fewer than 5 tab-separated fields. ${advice}")
    }
    return found
}
