// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process GATK4_FILTERVARIANTTRANCHES {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ce/ce8f4142326abbb74e28b97633a200b09439c54480803343b1cf13dc19e51ae5/data'
        : 'community.wave.seqera.io/library/gatk4-lite:4.7.0.0--79918b8b2632f4b1'}"

    input:
    tuple val(meta), path(vcf), path(tbi), path(intervals)
    path resources
    path resources_index
    path fasta
    path fai
    path dict

    output:
    tuple val(meta), path("*.vcf.gz"), emit: vcf
    tuple val(meta), path("*.vcf.gz.tbi"), emit: tbi
    tuple val(meta), path("*.filtervarianttranches.log"), emit: log, optional: true
    tuple val("${task.process}"), val('gatk4'), eval("gatk --version | sed -n '/GATK.*v/s/.*v//p'"), topic: versions, emit: versions_gatk4

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def resource_list = resources.collect { resource -> "--resource ${resource}" }.join(' ')

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK FilterVariantTranches] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.mega * 0.8).intValue()
    }
    """
    # tee keeps stderr live and in a log for the grep below; PIPESTATUS gives the GATK status with or without pipefail
    { gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        FilterVariantTranches \\
        --variant ${vcf} \\
        ${resource_list} \\
        --output ${prefix}.filtered.vcf.gz \\
        --tmp-dir . \\
        ${args} \\
        2>&1 1>&3 | tee gatk_stderr.log >&2; status=\${PIPESTATUS[0]}; } 3>&1 || true

    if [ \$status -ne 0 ]; then
        # GATK raises these when the scores or resources leave nothing to filter; any other error fails the task
        reason=\$(grep -F -m 1 \\
            -e 'VCF contains no variants or no variants with INFO score key' \\
            -e 'Neither SNP nor indel resource contains variants overlapping input' \\
            -e 'SNPs are present in input VCF, but cannot be filtered' \\
            -e 'Indels are present in input VCF, but cannot be filtered' \\
            gatk_stderr.log || true)
        if [ -z "\$reason" ]; then
            exit \$status
        fi
        # This message also means a wrong --info-key, so accept it only for a VCF without records
        if [[ "\$reason" == *'VCF contains no variants'* ]] && [ "\$(gzip -dcf ${vcf} | grep -vc '^#' || true)" -gt 0 ]; then
            exit \$status
        fi
        # GATK rejects the whole VCF when only one type has no match, so flag that type and filter the rest
        case "\$reason" in
            *'SNPs are present'*) type=SNP; expression='vc.isSNP()' ;;
            *'Indels are present'*) type=INDEL; expression='vc.isIndel()' ;;
            *) type=''; expression=true ;;
        esac
        echo "FilterVariantTranches cannot filter \${type:-any} records, they are kept with FILTER FilterVariantTranchesNotApplied. GATK: \${reason#*Bad input: }" \\
            | tee ${prefix}.filtervarianttranches.log >&2
        rm -f ${prefix}.filtered.vcf.gz*
        gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
            VariantFiltration \\
            --variant ${vcf} \\
            --output ${prefix}.filtered.vcf.gz \\
            --filter-name FilterVariantTranchesNotApplied \\
            --filter-expression "\$expression" \\
            --tmp-dir .

        if [ -n "\$type" ]; then
            gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
                SelectVariants \\
                --variant ${prefix}.filtered.vcf.gz \\
                --select-type-to-include \$type \\
                --output flagged.vcf \\
                --tmp-dir .
            gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
                SelectVariants \\
                --variant ${prefix}.filtered.vcf.gz \\
                --select-type-to-exclude \$type \\
                --output filterable.vcf \\
                --tmp-dir .
            gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
                FilterVariantTranches \\
                --variant filterable.vcf \\
                ${resource_list} \\
                --output filtered.vcf \\
                --tmp-dir . \\
                ${args}
            gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
                MergeVcfs \\
                --INPUT filtered.vcf \\
                --INPUT flagged.vcf \\
                --OUTPUT ${prefix}.filtered.vcf.gz \\
                --TMP_DIR .
        fi
    fi
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}
