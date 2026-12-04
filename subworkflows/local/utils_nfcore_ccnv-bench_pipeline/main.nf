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
    version            // boolean: Display version and exit
    validate_params    // boolean: Validate parameters against nextflow_schema.json
    _monochrome_logs   // boolean: Disable coloured log outputs
    nextflow_cli_args  // array: Positional Nextflow CLI args
    outdir             // string: Output directory path
    benchmark_manifest // string: Optional path to benchmark_manifest.yaml
    pairs_manifest     // string: Path to pairs_manifest.tsv
    help               // boolean: Display help message and exit
    help_full          // boolean: Show full help message
    show_hidden        // boolean: Show hidden parameters in help message

    main:

    def ch_versions = channel.empty()

    UTILS_NEXTFLOW_PIPELINE(
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1,
    )

    def command = "nextflow run ${workflow.manifest.name} -profile docker --pairs_manifest pairs_manifest.tsv --ccnv_nips_ref <NIPS.ccnv> --ccnv_punc_ref <PUNC.ccnv> --wcx_nips_ref <NIPS.npz> --wcx_punc_ref <PUNC.npz> --outdir <OUTDIR>"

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

    UTILS_NFCORE_PIPELINE(
        nextflow_cli_args
    )

    def cfg = validateAndResolveConfig(benchmark_manifest)
    def raw_pairs = samplesheetToList(pairs_manifest, "${projectDir}/assets/schema_pairs.json")
    def validated = validatePairsManifest(raw_pairs, cfg)

    def ch_manifest_cfg = channel.value(cfg)
    def ch_pairs_nips = channel.fromList(validated.pairs_nips)
    def ch_pairs_puncture = channel.fromList(validated.pairs_puncture)

    emit:
    manifest_cfg   = ch_manifest_cfg
    pairs_nips     = ch_pairs_nips
    pairs_puncture = ch_pairs_puncture
    versions       = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

workflow PIPELINE_COMPLETION {
    take:
    monochrome_logs

    main:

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

def logErrorSummary() {
    log.error("Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting")
    if (workflow?.errorMessage) {
        log.error("Error message: ${workflow.errorMessage}")
    }
    if (workflow?.errorReport) {
        log.error("Error report:\n${workflow.errorReport}")
    }
}

def isResolvedString(val) {
    if (val == null) {
        return false
    }
    def text = val.toString().trim()
    return text.length() > 0 && !text.toUpperCase().startsWith('<TBD')
}

def resolveIntParam(cli_val, manifest_val, fallback_val, label) {
    def raw = isResolvedString(cli_val) ? cli_val : (isResolvedString(manifest_val) ? manifest_val : fallback_val)
    try {
        def parsed = raw instanceof Number ? raw.intValue() : Integer.parseInt(raw.toString().trim())
        if (parsed <= 0) {
            error("Parameter '${label}' must be positive (got ${parsed}).")
        }
        return parsed
    }
    catch (NumberFormatException _e) {
        error("Parameter '${label}' must be an integer (got '${raw}').")
    }
}

def resolveFloatParam(cli_val, manifest_val, fallback_val, label) {
    def raw = isResolvedString(cli_val) ? cli_val : (isResolvedString(manifest_val) ? manifest_val : fallback_val)
    try {
        return raw instanceof Number ? raw.doubleValue() : Double.parseDouble(raw.toString().trim())
    }
    catch (NumberFormatException _e) {
        error("Parameter '${label}' must be numeric (got '${raw}').")
    }
}

def resolveRequiredPath(cli_val, manifest_val, label) {
    def raw = isResolvedString(cli_val) ? cli_val.toString().trim() : (isResolvedString(manifest_val) ? manifest_val.toString().trim() : null)
    if (!raw) {
        error("Missing required pre-built reference '${label}'. Provide via CLI parameter or benchmark_manifest.yaml.")
    }
    file(raw, checkIfExists: true)
    return raw
}

def pinContainerImage(image, digest) {
    if (!isResolvedString(image)) {
        return null
    }
    def img = image.toString().trim()
    if (isResolvedString(digest) && !img.contains('@sha256:')) {
        def d = digest.toString().trim()
        def sha = d.startsWith('sha256:') ? d : "sha256:${d}"
        return "${img}@${sha}"
    }
    return img
}

def validateAndResolveConfig(benchmark_manifest_path) {
    genomeExistsError()

    def manifest = [:]
    if (isResolvedString(benchmark_manifest_path)) {
        def manifest_file = file(benchmark_manifest_path, checkIfExists: true)
        manifest = new groovy.yaml.YamlSlurper().parse(manifest_file.toPath())
        if (!(manifest instanceof Map)) {
            error("Invalid benchmark manifest '${benchmark_manifest_path}': expected top-level YAML mapping.")
        }
        if (manifest.ccnv_params?.prenatal_twins_flag == true) {
            error("Blinding invariant violated: ccnv_params.prenatal_twins_flag must be false.")
        }
    }

    def singleton_only = manifest.study?.singleton_only != null ? (manifest.study.singleton_only as boolean) : false

    def ccnv_nips_ref = resolveRequiredPath(params.ccnv_nips_ref, manifest.references?.ccnv_nips, '--ccnv_nips_ref / references.ccnv_nips')
    def ccnv_punc_ref = resolveRequiredPath(params.ccnv_punc_ref, manifest.references?.ccnv_puncture, '--ccnv_punc_ref / references.ccnv_puncture')
    def wcx_nips_ref = resolveRequiredPath(params.wcx_nips_ref, manifest.references?.wcx_nips, '--wcx_nips_ref / references.wcx_nips')
    def wcx_punc_ref = resolveRequiredPath(params.wcx_punc_ref, manifest.references?.wcx_puncture, '--wcx_punc_ref / references.wcx_puncture')

    def fasta_path = isResolvedString(params.fasta)
        ? params.fasta.toString().trim()
        : (isResolvedString(manifest.tracks?.gc_fasta) ? manifest.tracks.gc_fasta.toString().trim() : null)
    def fasta_fai_path = null
    if (fasta_path) {
        file(fasta_path, checkIfExists: true)
        if (isResolvedString(params.fasta_fai)) {
            file(params.fasta_fai, checkIfExists: true)
            fasta_fai_path = params.fasta_fai.toString().trim()
        }
        else if (file("${fasta_path}.fai").exists()) {
            fasta_fai_path = "${fasta_path}.fai"
        }
    }

    def min_mapq = resolveIntParam(null, manifest.ccnv_params?.min_mapq, 1, 'ccnv_params.min_mapq')
    def min_mappability = resolveFloatParam(null, manifest.ccnv_params?.min_mappability, 0.5, 'ccnv_params.min_mappability')
    def penalty = resolveFloatParam(null, manifest.ccnv_params?.penalty, 1.0, 'ccnv_params.penalty')
    def z_threshold = resolveFloatParam(null, manifest.ccnv_params?.z_threshold, 3.0, 'ccnv_params.z_threshold')
    def wcx_z_threshold = (isResolvedString(params.wcx_zscore) || isResolvedString(manifest.wisecondorx_params?.z_threshold))
        ? resolveFloatParam(params.wcx_zscore, manifest.wisecondorx_params?.z_threshold, 5.0, '--wcx_zscore / wisecondorx_params.z_threshold')
        : null

    def vcf_stratum_nips = manifest.ccnv_params?.vcf_policy?.stratum_nips != null ? (manifest.ccnv_params.vcf_policy.stratum_nips as boolean) : true
    def vcf_punc = manifest.ccnv_params?.vcf_policy?.control_cv_and_puncture != null ? (manifest.ccnv_params.vcf_policy.control_cv_and_puncture as boolean) : false
    def allowed_verdicts = (manifest.ccnv_params?.require_ref_qc_overall_verdict_in ?: ['PASS', 'WARN']).collect { v -> v.toString() }

    def ccnv_container = isResolvedString(params.ccnv_container)
        ? params.ccnv_container.toString().trim()
        : (pinContainerImage(manifest.containers?.ccnv_image, manifest.containers?.ccnv_image_digest) ?: 'ghcr.io/matthdsm/ccnv:1.3.0')
    def wcx_container = isResolvedString(params.wcx_container)
        ? params.wcx_container.toString().trim()
        : (pinContainerImage(manifest.containers?.wisecondorx_image, manifest.containers?.wisecondorx_image_digest) ?: 'ghcr.io/centerformedicalgeneticsghent/wisecondorx:1.3.3')

    log.info(
        "Benchmark configuration resolved: ccnv_nips_ref=${file(ccnv_nips_ref).name}, ccnv_punc_ref=${file(ccnv_punc_ref).name}, " +
        "wcx_nips_ref=${file(wcx_nips_ref).name}, wcx_punc_ref=${file(wcx_punc_ref).name}"
    )

    return [
        singleton_only: singleton_only,
        ccnv_nips_ref: ccnv_nips_ref,
        ccnv_punc_ref: ccnv_punc_ref,
        wcx_nips_ref: wcx_nips_ref,
        wcx_punc_ref: wcx_punc_ref,
        fasta: fasta_path,
        fasta_fai: fasta_fai_path,
        min_mapq: min_mapq,
        min_mappability: min_mappability,
        penalty: penalty,
        z_threshold: z_threshold,
        wcx_z_threshold: wcx_z_threshold,
        ccnv_container: ccnv_container,
        wcx_container: wcx_container,
        vcf_stratum_nips: vcf_stratum_nips,
        vcf_punc: vcf_punc,
        allowed_verdicts: allowed_verdicts,
    ]
}

def hasFile(val) {
    return val != null && !(val instanceof Collection && val.isEmpty()) && val.toString().trim().length() > 0
}

def checkAlignmentPair(sample_id, reads, reads_index, cfg, needs_extract) {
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
        if (needs_extract && (!cfg.fasta || !cfg.fasta_fai)) {
            error("CRAM input '${reads_name}' for sample '${sample_id}' requires an indexed reference FASTA (--fasta with sibling .fai or --fasta_fai).")
        }
    }
    else {
        error("Unsupported alignment format '${reads_name}' for sample '${sample_id}'. Expected .bam or .cram.")
    }
}

def resolveSampleInputs(sample_id, label, raw_reads, raw_index, raw_ccnv, raw_npz, cfg) {
    def has_reads = hasFile(raw_reads)
    def has_index = hasFile(raw_index)
    def has_ccnv = hasFile(raw_ccnv)
    def has_npz = hasFile(raw_npz)

    if (has_reads != has_index) {
        error("${label} '${sample_id}' must provide both alignment and index paths together, or omit both when pre-converted.")
    }
    if (!has_ccnv && !has_reads) {
        error("${label} '${sample_id}' lacks both .ccnv path and alignment path; provide pre-converted .ccnv or paired-end BAM/CRAM.")
    }
    if (!has_npz && !has_reads) {
        error("${label} '${sample_id}' lacks both .npz path and alignment path; provide pre-converted .npz or paired-end BAM/CRAM.")
    }

    def needs_extract = !has_npz || !has_ccnv
    if (has_reads) {
        checkAlignmentPair(sample_id, raw_reads, raw_index, cfg, needs_extract)
    }

    return [
        has_reads: has_reads,
        has_ccnv: has_ccnv,
        has_npz: has_npz,
        reads_arg: has_reads ? raw_reads : [],
        index_arg: has_reads ? raw_index : [],
        ccnv_arg: has_ccnv ? raw_ccnv : [],
        npz_arg: has_npz ? raw_npz : [],
    ]
}

def validatePairsManifest(raw_pairs, cfg) {
    def reserved_ids = ['reference', 'wisecondorx_reference', 'ccnv_reference', 'ccnv_nips_ref', 'ccnv_puncture_ref', 'wcx_nips_ref', 'wcx_puncture_ref'] as Set
    def sample_ids = [] as Set
    def pairs_nips = []
    def pairs_puncture = []
    def n_nips_ccnv = 0
    def n_nips_npz = 0
    def n_punc_ccnv = 0
    def n_punc_npz = 0
    def exec_meta = [
        ccnv_container: cfg.ccnv_container,
        wcx_container: cfg.wcx_container,
        min_mapq: cfg.min_mapq,
        min_mappability: cfg.min_mappability,
        penalty: cfg.penalty,
        z_threshold: cfg.z_threshold,
        wcx_z_threshold: cfg.wcx_z_threshold,
    ]

    raw_pairs.each { row ->
        def meta = row[0]
        def nips_reads = row.size() > 1 ? row[1] : []
        def nips_index = row.size() > 2 ? row[2] : []
        def nips_ccnv = row.size() > 3 ? row[3] : []
        def nips_npz = row.size() > 4 ? row[4] : []
        def punc_reads = row.size() > 5 ? row[5] : []
        def punc_index = row.size() > 6 ? row[6] : []
        def punc_ccnv = row.size() > 7 ? row[7] : []
        def punc_npz = row.size() > 8 ? row[8] : []

        def pair_id = meta.pair_id.toString()
        def preg_id = meta.pregnancy_id.toString()
        def nips_id = meta.nips_sample_id.toString()
        def punc_id = meta.puncture_sample_id.toString()
        def gestation = meta.gestation.toString()

        if (cfg.singleton_only && gestation != 'singleton') {
            error("Singleton-only invariant violated for pair '${pair_id}': gestation='${gestation}'.")
        }

        [pair_id, nips_id, punc_id].each { sid ->
            if (sid in reserved_ids) {
                error("Identifier '${sid}' conflicts with reserved pipeline reference identifier.")
            }
        }
        if (!sample_ids.add(nips_id)) {
            error("Duplicate NIPS sample identifier '${nips_id}' in pairs_manifest.")
        }
        if (!sample_ids.add(punc_id)) {
            error("Duplicate puncture sample identifier '${punc_id}' in pairs_manifest (or collision with NIPS sample_id).")
        }

        def nips_in = resolveSampleInputs(nips_id, "NIPS pair sample", nips_reads, nips_index, nips_ccnv, nips_npz, cfg)
        def punc_in = resolveSampleInputs(punc_id, "Puncture pair sample", punc_reads, punc_index, punc_ccnv, punc_npz, cfg)

        if (nips_in.has_ccnv) { n_nips_ccnv += 1 }
        if (nips_in.has_npz) { n_nips_npz += 1 }
        if (punc_in.has_ccnv) { n_punc_ccnv += 1 }
        if (punc_in.has_npz) { n_punc_npz += 1 }

        pairs_nips.add([
            [
                id: nips_id,
                sample_id: nips_id,
                pair_id: pair_id,
                pregnancy_id: preg_id,
                stratum: meta.stratum.toString(),
                gestation: gestation,
                tissue: 'nips',
                vcf_enabled: cfg.vcf_stratum_nips,
            ] + exec_meta,
            nips_in.reads_arg,
            nips_in.index_arg,
            nips_in.ccnv_arg,
            nips_in.npz_arg,
        ])
        pairs_puncture.add([
            [
                id: punc_id,
                sample_id: punc_id,
                pair_id: pair_id,
                pregnancy_id: preg_id,
                stratum: meta.stratum.toString(),
                puncture_tissue: meta.puncture_tissue.toString(),
                gestation: gestation,
                tissue: 'puncture',
                vcf_enabled: cfg.vcf_punc,
            ] + exec_meta,
            punc_in.reads_arg,
            punc_in.index_arg,
            punc_in.ccnv_arg,
            punc_in.npz_arg,
        ])
    }

    log.info(
        "Validated benchmark pairs: count=${pairs_nips.size()} " +
        "(nips_pre_ccnv=${n_nips_ccnv}, nips_pre_npz=${n_nips_npz}, " +
        "punc_pre_ccnv=${n_punc_ccnv}, punc_pre_npz=${n_punc_npz})"
    )

    return [
        pairs_nips: pairs_nips,
        pairs_puncture: pairs_puncture,
    ]
}

def getGenomeAttribute(attribute) {
    if (params.genomes && params.genome && params.genomes.containsKey(params.genome)) {
        if (params.genomes[params.genome].containsKey(attribute)) {
            return params.genomes[params.genome][attribute]
        }
    }
    return null
}

def genomeExistsError() {
    if (params.genomes && params.genome && !params.genomes.containsKey(params.genome)) {
        def error_string = "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n" + "  Genome '${params.genome}' not found in any config files provided to the pipeline.\n" + "  Currently, the available genome keys are:\n" + "  ${params.genomes.keySet().join(", ")}\n" + "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
        error(error_string)
    }
}
