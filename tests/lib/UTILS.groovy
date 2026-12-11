// Helper functions for pipeline tests

class UTILS {

    public static def getAssertions = { Map args ->
        // Mandatory, as we always need an outdir
        def outdir = args.outdir

        // Get scenario and extract all properties dynamically
        def scenario = args.scenario ?: [:]

        // Pass down workflow for std capture
        def workflow = args.workflow

        // These strings are not stable and should be ignored
        def snapshot_ignore_list = [
            "Check script",
            "Creating env using",
            "Downloading plugin",
            "Got an interrupted exception while taking agent result",
            "Pulling Singularity image",
            "Staging foreign file",
            "Unable to resume cached task",
            "Unable to stage foreign file",
        ]

        // stable_name: All files + folders in ${outdir}/ with a stable name
        def stable_name = getAllFilesFromPath(outdir, relative: true, includeDir: true, ignore: ['pipeline_info/*.{html,json,txt}'])
        // stable_content: All files in ${outdir}/ with stable content
        def stable_content = getAllFilesFromPath(outdir, ignoreFile: 'tests/.nftignore', ignore: [scenario.ignoreFiles])
        // bam_files: All bam files
        def bam_files = getAllFilesFromPath(outdir, include: ['**/*.bam'], ignore: [scenario.ignoreFiles])
        // cram_files: All cram files
        def cram_files = getAllFilesFromPath(outdir, include: ['**/*.cram'], ignore: [scenario.ignoreFiles])
        // Fasta file for cram verification with nft-bam
        def fasta_base = 'https://raw.githubusercontent.com/nf-core/test-datasets/modules/data/'
        def fasta = fasta_base + 'genomics/homo_sapiens/genome/genome.fasta'
        // txt_files: MuSE txt files
        def txt_files = getAllFilesFromPath(outdir, include: ['**/*.MuSE.txt'])
        // vcf_files: All vcf files
        def vcf_files = getAllFilesFromPath(outdir, include: ['**/*.vcf{,.gz}'], ignore: [scenario.ignoreFiles])
        // freebayes_unfiltered: vcf files from freebayes without quality filtering
        def freebayes_unfiltered = getAllFilesFromPath(outdir, include: ['**/*.freebayes.vcf.gz'])
        // varlociraptor vcf
        def varlociraptor_vcf = getAllFilesFromPath(outdir, include: ['**/*.varlociraptor.{vcf}{,.gz}'])
        // freec_configs: Control-FREEC config files
        def freec_configs = getAllFilesFromPath(outdir, include: ['**/controlfreec/*/config.txt'])

        def assertion = []
        // getAllFilesFromPath returns relative paths (strings), so this resolves to an absolute path
        def absolutePath = { file -> file.toString().startsWith('/') ? file.toString() : "${outdir}/${file}" }

        if (!scenario.failure) {
            assertion.add(workflow.trace.succeeded().size())
            assertion.add(removeFromYamlMap("${outdir}/pipeline_info/nf_core_sarek_software_mqc_versions.yml", "Workflow")?: 'No versions')
        }

        // At least always pipeline_info/ is created and stable
        // Opt out for failing runs where parallel tasks may publish before the run is cancelled
        if (!scenario.ignoreFileListing) {
            assertion.add(stable_name)
        }

        if (!scenario.stub) {
            assertion.add(stable_content.isEmpty() ? 'No stable content' : stable_content.collect { file -> path(absolutePath(file)) })
            assertion.add(bam_files.isEmpty() ? 'No BAM files' : bam_files.collect { file -> file.tokenize('/').last() + ":md5," + bam(absolutePath(file)).readsMD5 })
            assertion.add(cram_files.isEmpty() ? 'No CRAM files' : cram_files.collect { file -> file.tokenize('/').last() + ":md5," + cram(absolutePath(file), fasta).readsMD5 })
            if (scenario.include_muse_txt) {
                // It will skip the first line of the txt file
                assertion.add(txt_files.isEmpty() ? 'No TXT files' : txt_files.collect { file -> file.tokenize('/').last() + ":md5," + path(absolutePath(file)).readLines().drop(2).join('\n').md5() })
            }
            if (scenario.include_freec_sex) {
                // config.txt is in .nftignore (absolute paths), so only the `sex` line of each config is snapshotted
                assertion.add(freec_configs.isEmpty() ? 'No Control-FREEC config files' : freec_configs.collect { file -> file.tokenize('/')[-2] + ":" + (path(absolutePath(file)).readLines().find { it ==~ /^sex\s*=.*/ } ?: 'no sex line') })
            }
            if (scenario.include_freebayes_unfiltered) {
                // It will only print the vcf summary to avoid differing md5sums because of small differences in QUAL score
                assertion.add(freebayes_unfiltered.isEmpty() ? 'No Freebayes unfiltered VCF files' : freebayes_unfiltered.collect { file -> [ file.tokenize('/').last(), path(absolutePath(file)).vcf.summary ] })
            }
            if (scenario.vcf_sample_check) {
                // bcftools and freebayes VCFs of a sample must carry the same sample name (#1528)
                def sample_cols = { String tool -> getAllFilesFromPath(outdir, include: ['**/*.' + tool + '.vcf.gz']).collect { file -> path(absolutePath(file)).linesGzip.find { it.startsWith('#CHROM') }.split('\t').drop(9).join(',') } }
                assert sample_cols('bcftools') && sample_cols('bcftools') == sample_cols('freebayes')
                assertion.add(sample_cols('bcftools'))
            }
            if (scenario.concat_sources) {
                // Each concatenated germline VCF must hold the records of every caller, named by INFO SOURCE (#2200)
                def concat_vcfs = getAllFilesFromPath(outdir, include: ['**/concat/**/*.germline.vcf.gz'])
                def sources = concat_vcfs.collect { file -> [ file.tokenize('/').last(), path(absolutePath(file)).vcf.variants.collect { it.getAttributeAsString('SOURCE', '') }.unique().sort() ] }
                assert concat_vcfs && sources.every { it[1].size() == scenario.concat_sources }
                assertion.add(sources)
            }
            if (scenario.no_vcf_md5sum) {
                // Will print the summary instead of the md5sum for vcf files
                assertion.add(vcf_files.isEmpty() ? 'No VCF files' : vcf_files.collect { file -> [ file.tokenize('/').last(), path(absolutePath(file)).vcf.summary ] })
            } else {
                assertion.add(vcf_files.isEmpty() ? 'No VCF files' : vcf_files.collect { file -> file.tokenize('/').last() + ":md5," + path(absolutePath(file)).vcf.variantsMD5 })
                if (scenario.include_varlociraptor_vcf) {
                    // It will use the summary method to extract the vcf file content
                    assertion.add(varlociraptor_vcf.isEmpty() ? 'No Varlociraptor VCF files' : varlociraptor_vcf.collect { file -> file.tokenize('/').last() + ":summary," + path(absolutePath(file)).vcf.summary })
                }
            }

            // Check for specific VCF header fields if requested
            if (scenario.vcf_header_check) {
                assertion.add(vcf_files.isEmpty() ? 'No VCF files' : vcf_files.collect { file -> file.tokenize('/').last() + ":header.contains(${scenario.vcf_header_check})," + path(absolutePath(file)).vcf.header.toString().contains(scenario.vcf_header_check) })
            }
        }

        // If we have a snapshot options in scenario then we allow to capture either stderr, stdout or both
        // With options to include specific stings
        def workflow_std = []
        // Otherwise, we always capture stdout and stderr for any WARN message
        // Both have additional possibilities to ignore some strings
        def filter_args = [ignore: snapshot_ignore_list + (scenario.snapshot_ignore ?: [])]

        workflow_std = workflow.stderr + workflow.stdout
        filter_args.include = ["WARN"]

        assertion.add(filterNextflowOutput(workflow_std, filter_args) ?: "No warnings")

        if (scenario.snapshot) {
            workflow_std = scenario.snapshot.split(',')
                .findAll { it in ['stderr', 'stdout'] }
                .collect { workflow."$it" }
                .flatten()

            filter_args.remove('include')

            if (scenario.snapshot_include) {
                filter_args.include = [scenario.snapshot_include]
            }

            assertion.add(filterNextflowOutput(workflow_std, filter_args) ?: "No content")
        }

        return assertion
    }

    public static def getTest = { scenario ->
        // This function returns a closure that will be used to run the test and the assertion
        // It will create tags or options based on the scenario

        return {
            // If the test is for a gpu, we add the gpu tag
            // Otherwise, we add the cpu tag
            // If the tests has no conda incompatibilities
            // then we append "_conda" to the cpu/gpu tag
            // If the test is for a stub, we add options -stub
            // And we append "_stub" to the cpu/gpu tag

            // All options should be:
            // gpu (this is the default for gpu)
            // cpu (this is the default for tests without conda)
            // sentieon (this is the default for sentieon without conda)
            // gpu_conda (this should never happen)
            // cpu_conda (this is the default for tests with conda compatibility)
            // sentieon_conda (this is the default for sentieon with conda compatibility)
            // gpu_stub
            // cpu_stub
            // sentieon_stub
            // gpu_conda_stub (this should never happen)
            // cpu_conda_stub
            // sentieon_conda_stub

            tag "pipeline"
            tag "pipeline_sarek"

            options "-output-dir ${outputDir}${scenario.stub ? ' -stub' : ''}"

            def tag_prefix = scenario.gpu ? "gpu" : scenario.sentieon ? "sentieon" : "cpu"
            tag "${tag_prefix}${!scenario.no_conda ? '_conda' : ''}${scenario.stub ? '_stub' : ''}"

            // If a tag is provided, add it to the test
            if (scenario.tag) {
                tag scenario.tag
            }

            // Add automatic failure tag if it's a scenario supposed to fail
            if (scenario.failure) {
                tag "failure"
            }

            when {
                params {
                    // Mandatory, as we always need an outdir
                    outdir = "${outputDir}"
                    // Apply scenario-specific params
                    scenario.params.each { key, value ->
                        delegate."$key" = value
                    }
                }
            }

            then {
                // Assert failure/success, and fails early so we don't pollute console with massive diffs
                if (scenario.failure) {
                    assert workflow.failed
                } else {
                    assert workflow.success
                }
                assertAll(
                    { assert snapshot(
                        // All assertions based on the scenario
                        *UTILS.getAssertions(
                            outdir: params.outdir,
                            scenario: scenario,
                            workflow: workflow
                        )
                    ).match() },
                    // variantcalled.csv is the input to restart at --step annotate
                    { if (!scenario.stub && !scenario.failure) {
                        def variantcalled_csv = new File("${params.outdir}/csv/variantcalled.csv")
                        if (variantcalled_csv.exists()) {
                            def missing_vcfs = variantcalled_csv.readLines().drop(1).findAll { it }.collect { it.tokenize(',').last() }.findAll { !new File(it).exists() }
                            assert missing_vcfs.isEmpty() : "VCFs listed in csv/variantcalled.csv do not exist: ${missing_vcfs}"
                        }
                    } }
                )
            }
            cleanup {
                if (System.getenv('NFT_CLEANUP')) {
                    println ""
                    println "CLEANUP"
                    println "Set NFT_CLEANUP to false to disable."
                    println "The following folders will be deleted:"
                    println "- ${workDir}"

                    new File("${workDir}").deleteDir()
                }
            }
        }
    }
}
