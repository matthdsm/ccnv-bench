//
// Subworkflow with functionality specific to the matthdsm/ccnv-bench pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

include { UTILS_NFSCHEMA_PLUGIN } from '../../nf-core/utils_nfschema_plugin'
include { samplesheetToList } from 'plugin/nf-schema'
include { completionSummary } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

workflow PIPELINE_INITIALISATION {
    take:
    version // boolean: Display version and exit
    validate_params // boolean: Boolean whether to validate parameters against the schema at runtime
    _monochrome_logs // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir //  string: The output directory where the results will be saved
    input //  string: Path to input samplesheet
    help // boolean: Display help message and exit
    help_full // boolean: Show the full help message
    show_hidden // boolean: Show hidden parameters in the help message

    main:

    def ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE(
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1,
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //

    def command = "nextflow run ${workflow.manifest.name} -profile docker --mode <train|predict> --input samplesheet.json --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN(
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        "",
        "",
        command,
        null,
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE(
        nextflow_cli_args
    )

    //
    // Custom validation for pipeline parameters
    //
    validateInputParameters()

    //
    // Create channel from input file provided through params.input
    //
    def raw_rows = samplesheetToList(input, "${projectDir}/assets/schema_input.json")
    def validated_rows = validateInputSamplesheet(raw_rows)
    def ch_samplesheet = channel.fromList(validated_rows)

    emit:
    samplesheet = ch_samplesheet
    versions = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

workflow PIPELINE_COMPLETION {
    take:
    monochrome_logs // boolean: Disable ANSI colour codes in log output

    main:

    //
    // Completion email and summary
    //
    workflow.onComplete {

        completionSummary(monochrome_logs)
    }

    workflow.onError {
        logErrorSummary()
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */
//
// Log pipeline error details
//
def logErrorSummary() {
    log.error("Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting")
    if (workflow?.errorMessage) {
        log.error("Error message: ${workflow.errorMessage}")
    }
    if (workflow?.errorReport) {
        log.error("Error report:\n${workflow.errorReport}")
    }
}
//
// Check and validate pipeline parameters
//
def validateInputParameters() {
    genomeExistsError()

    if (!(params.mode in ['train', 'predict'])) {
        error("Invalid or missing --mode '${params.mode}'. Must be 'train' or 'predict'.")
    }

    if (params.mode == 'predict') {
        def missing_models = [
            '--wcx_model': params.wcx_model,
            '--ccnv_model': params.ccnv_model,
            '--preface_model': params.preface_model,
        ].findAll { entry -> !entry.value }.keySet()
        if (missing_models) {
            error("Mode 'predict' requires pre-trained models: ${missing_models.join(', ')}")
        }
        if (params.mappability || params.gc) {
            log.warn("Parameters --mappability and --gc are used only in 'train' mode and are not forwarded to CCNV_PREDICT (which uses tracks embedded in --ccnv_model).")
        }
    }

    if (params.mode == 'train' && (params.wcx_model || params.ccnv_model || params.preface_model)) {
        log.warn("Pre-trained model parameters (--wcx_model, --ccnv_model, --preface_model) are ignored in 'train' mode.")
    }

    if (params.fasta) {
        def fai_path = params.fasta_fai ?: "${params.fasta}.fai"
        if (!file(fai_path).exists()) {
            error("FASTA index not found at '${fai_path}'; run 'samtools faidx' or provide --fasta_fai.")
        }
    }

    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba', 'singularity', 'apptainer', 'podman', 'shifter', 'charliecloud']).size() >= 1) {
        log.warn("Only Docker (-profile docker) is supported by this pipeline.")
    }
}

//
// Validate and normalise samplesheet entries for BAM/CRAM inputs
//
def validateInputSamplesheet(raw_rows) {
    def reserved_ids = ['reference', 'wisecondorx_reference', 'ccnv_reference', 'preface_model']
    def seen_read_names = []

    def validated_rows = raw_rows.collect { row ->
        def meta = row[0]
        def reads = row[1]
        def reads_index = row[2]
        def sample_id = meta.id?.toString()

        if (sample_id in reserved_ids) {
            error("Sample ID '${sample_id}' conflicts with reserved pipeline reference identifier.")
        }

        def reads_name = reads.name
        def index_name = reads_index.name
        if (reads_name.endsWith('.bam')) {
            if (!(index_name == "${reads_name}.bai" || index_name == "${reads_name}.csi")) {
                error("BAM input '${reads_name}' for sample '${sample_id}' must be paired with '${reads_name}.bai' or '${reads_name}.csi' (got '${index_name}').")
            }
        }
        else if (reads_name.endsWith('.cram')) {
            if (index_name != "${reads_name}.crai") {
                error("CRAM input '${reads_name}' for sample '${sample_id}' must be paired with '${reads_name}.crai' (got '${index_name}').")
            }
            if (!params.fasta) {
                error("CRAM input '${reads_name}' for sample '${sample_id}' requires --fasta.")
            }
        }
        else {
            error("Unsupported alignment format '${reads_name}' for sample '${sample_id}'. Expected .bam or .cram.")
        }

        if (params.mode == 'train') {
            if (reads_name in seen_read_names) {
                error("Duplicate alignment filename '${reads_name}' in train mode causes a staging collision in PREFACE_TRAIN. Rename or symlink files to unique basenames.")
            }
            seen_read_names.add(reads_name)
        }

        def clean_meta = [id: sample_id]
        if (params.mode == 'train') {
            def raw_sex = meta.sex instanceof String ? meta.sex.trim().toUpperCase() : null
            if (raw_sex in ['M', 'F']) {
                clean_meta.sex = raw_sex
            }
        }

        [clean_meta, reads, reads_index]
    }

    if (params.mode == 'train') {
        def n_total = validated_rows.size()
        def n_male = validated_rows.count { row -> row[0].sex == 'M' }
        def n_female = validated_rows.count { row -> row[0].sex == 'F' }
        def n_unlabelled = n_total - n_male - n_female
        log.info("Cohort summary (train mode): total=${n_total}, sex=M:${n_male}, sex=F:${n_female}, unlabelled:${n_unlabelled}")
        if (n_total < 10) {
            log.warn("Cohort has ${n_total} sample(s); WisecondorX newref and ccnv reference require at least 10 samples.")
        }
        else if (n_total < 100) {
            log.warn("Cohort has ${n_total} sample(s); PREFACE defaults to --nfeat 50 and requires at least 50 male fetuses (typically >=100 mixed NIPS samples).")
        }
    }

    return validated_rows
}
//
// Get attribute from genome config file e.g. fasta
//
def getGenomeAttribute(attribute) {
    if (params.genomes && params.genome && params.genomes.containsKey(params.genome)) {
        if (params.genomes[params.genome].containsKey(attribute)) {
            return params.genomes[params.genome][attribute]
        }
    }
    return null
}

//
// Exit pipeline if incorrect --genome key provided
//
def genomeExistsError() {
    if (params.genomes && params.genome && !params.genomes.containsKey(params.genome)) {
        def error_string = "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n" + "  Genome '${params.genome}' not found in any config files provided to the pipeline.\n" + "  Currently, the available genome keys are:\n" + "  ${params.genomes.keySet().join(", ")}\n" + "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
        error(error_string)
    }
}
