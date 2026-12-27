process FREEBAYES_ROUND_GQ {
    tag "${meta.id}"
    label 'process_single'
    label 'process_low_memory'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/pysam:0.24.1--py312hf5ad864_0'
        : 'quay.io/biocontainers/pysam:0.24.1--py312hf5ad864_0'}"

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("${prefix}.gq.vcf.gz"), emit: vcf
    tuple val("${task.process}"), val('pysam'), eval("python3 -c 'import pysam; print(pysam.__version__)'"), topic: versions, emit: versions_pysam

    script:
    prefix = task.ext.prefix ?: vcf.baseName
    """
    python3 - "${vcf}" "${prefix}.gq.vcf.gz" <<'PY'
    import sys
    from decimal import Decimal, ROUND_HALF_UP

    from pysam import BGZFile


    def round_gq(line):
        if line.startswith(b"##FORMAT=<ID=GQ,"):
            return line.replace(b",Type=Float,", b",Type=Integer,", 1)
        if line.startswith(b"#"):
            return line

        fields = line.split(b"\\t")
        keys = fields[8].split(b":")
        if b"GQ" not in keys:
            return line

        index = keys.index(b"GQ")
        for column in range(9, len(fields)):
            sample = fields[column].split(b":")
            if index >= len(sample) or sample[index] == b".":
                continue
            value = Decimal(sample[index].decode("ascii"))
            if not value.is_finite() or value < 0 or value > 2147483647:
                raise ValueError(f"Invalid FreeBayes GQ: {value}")
            sample[index] = str(int(value.to_integral_value(rounding=ROUND_HALF_UP))).encode("ascii")
            fields[column] = b":".join(sample)
        return b"\\t".join(fields)


    # Parsing the whole record as typed VCF would lose precision in other fields.
    with BGZFile(sys.argv[1], "rb") as source, BGZFile(sys.argv[2], "wb") as target:
        for record in source:
            target.write(round_gq(record) + b"\\n")
    PY
    """

    stub:
    prefix = task.ext.prefix ?: vcf.baseName
    """
    echo "" | gzip > ${prefix}.gq.vcf.gz
    """
}
