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
    benchmark_manifest // string: Path to benchmark_manifest.yaml
    pairs_manifest     // string: Path to pairs_manifest.tsv
    controls_manifest  // string: Path to controls_manifest.tsv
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

    def command = "nextflow run ${workflow.manifest.name} -profile docker --benchmark_manifest benchmark_manifest.yaml --pairs_manifest pairs_manifest.tsv --controls_manifest controls_manifest.tsv --outdir <OUTDIR>"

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
    def raw_controls = samplesheetToList(controls_manifest, "${projectDir}/assets/schema_controls.json")
    def validated = validateBenchmarkManifests(raw_pairs, raw_controls, cfg)

    def ch_manifest_cfg = channel.value(cfg)
    def ch_pairs_nips = channel.fromList(validated.pairs_nips)
    def ch_pairs_puncture = channel.fromList(validated.pairs_puncture)
    def ch_controls_nips = channel.fromList(validated.controls_nips)
    def ch_controls_blood = channel.fromList(validated.controls_blood)
    def ch_controls_manifest_file = channel.value(file(controls_manifest, checkIfExists: true))

    emit:
    manifest_cfg           = ch_manifest_cfg
    pairs_nips             = ch_pairs_nips
    pairs_puncture         = ch_pairs_puncture
    controls_nips          = ch_controls_nips
    controls_blood         = ch_controls_blood
    controls_manifest_file = ch_controls_manifest_file
    versions               = ch_versions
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
    if (!isResolvedString(raw)) {
        error("Missing required integer parameter '${label}' (still unset or '<TBD...>').")
    }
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

def resolveFloatParam(manifest_val, fallback_val, label) {
    def raw = isResolvedString(manifest_val) ? manifest_val : fallback_val
    try {
        return raw instanceof Number ? raw.doubleValue() : Double.parseDouble(raw.toString().trim())
    }
    catch (NumberFormatException _e) {
        error("Parameter '${label}' must be numeric (got '${raw}').")
    }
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

    if (!isResolvedString(benchmark_manifest_path)) {
        error("Missing required --benchmark_manifest YAML file.")
    }
    def manifest_file = file(benchmark_manifest_path, checkIfExists: true)
    def manifest = new groovy.yaml.YamlSlurper().parse(manifest_file.toPath())

    if (!(manifest instanceof Map)) {
        error("Invalid benchmark manifest '${benchmark_manifest_path}': expected top-level YAML mapping.")
    }
    if (manifest.study?.singleton_only == false) {
        error("Twin exclusion invariant violated: benchmark_manifest study.singleton_only cannot be false.")
    }
    if (manifest.study?.allow_cma == true) {
        error("Truth modality invariant violated: benchmark_manifest study.allow_cma cannot be true.")
    }
    if (manifest.ccnv_params?.prenatal_twins_flag == true) {
        error("Blinding invariant violated: ccnv_params.prenatal_twins_flag must be false.")
    }

    def cv_mode = (params.cv_mode ?: '5fold').toString().trim()
    if (!(cv_mode in ['5fold', 'holdout_80_20', 'none'])) {
        error("Unsupported --cv_mode '${cv_mode}'. Expected '5fold', 'holdout_80_20', or 'none'.")
    }

    def b_wx_nips = resolveIntParam(
        params.wx_nips_binsize,
        manifest.wisecondorx_params?.clinical_bin_size_nips ?: manifest.arms?.arm_1?.wx_nips_bin_size,
        null,
        '--wx_nips_binsize / wisecondorx_params.clinical_bin_size_nips',
    )
    def b_wx_punc = resolveIntParam(
        params.wx_punc_binsize,
        manifest.wisecondorx_params?.clinical_bin_size_punc ?: manifest.arms?.arm_1?.wx_punc_bin_size,
        null,
        '--wx_punc_binsize / wisecondorx_params.clinical_bin_size_punc',
    )
    def min_prenatal_bp = Math.max(100000, b_wx_nips)
    def arm2_prenatal_binsize = ((min_prenatal_bp + b_wx_nips - 1).intdiv(b_wx_nips)) * b_wx_nips

    def fasta_path = isResolvedString(params.fasta) ? params.fasta : (isResolvedString(manifest.tracks?.gc_fasta) ? manifest.tracks.gc_fasta.toString().trim() : null)
    def gc_path = isResolvedString(params.gc) ? params.gc : fasta_path
    def map_path = isResolvedString(params.mappability) ? params.mappability : (isResolvedString(manifest.tracks?.mappability_bigwig) ? manifest.tracks.mappability_bigwig.toString().trim() : null)

    if (!gc_path) {
        error("Missing reference FASTA/GC track: specify --fasta / --gc or tracks.gc_fasta in benchmark_manifest.yaml.")
    }
    if (!map_path) {
        error("Missing mappability BigWig track: specify --mappability or tracks.mappability_bigwig in benchmark_manifest.yaml.")
    }

    file(gc_path, checkIfExists: true)
    file(map_path, checkIfExists: true)

    def fasta_fai_path = null
    if (fasta_path) {
        file(fasta_path, checkIfExists: true)
        if (params.fasta_fai) {
            file(params.fasta_fai, checkIfExists: true)
            fasta_fai_path = params.fasta_fai
        }
        else if (file("${fasta_path}.fai").exists()) {
            fasta_fai_path = "${fasta_path}.fai"
        }
    }

    def gc_index_path = null
    if (params.gc_index) {
        file(params.gc_index, checkIfExists: true)
        gc_index_path = params.gc_index
    }
    else {
        gc_index_path = ['.fai', '.tbi', '.csi'].findResult { ext ->
            def candidate = file("${gc_path}${ext}")
            candidate.exists() ? candidate.toString() : null
        }
    }

    def cv_folds = resolveIntParam(null, manifest.control_cv?.folds, 5, 'control_cv.folds')
    def cv_seed = resolveIntParam(null, manifest.control_cv?.seed, 42, 'control_cv.seed')
    def min_per_sex = resolveIntParam(null, manifest.control_cv?.min_per_sex_per_train_fold, 5, 'control_cv.min_per_sex_per_train_fold')
    def min_mapq = resolveIntParam(null, manifest.ccnv_params?.min_mapq, 1, 'ccnv_params.min_mapq')
    def min_mappability = resolveFloatParam(manifest.ccnv_params?.min_mappability, 0.5, 'ccnv_params.min_mappability')
    def penalty = resolveFloatParam(manifest.ccnv_params?.penalty, 1.0, 'ccnv_params.penalty')
    def z_threshold = resolveFloatParam(manifest.ccnv_params?.z_threshold, 3.0, 'ccnv_params.z_threshold')

    def vcf_stratum_nips = manifest.ccnv_params?.vcf_policy?.stratum_nips != null ? (manifest.ccnv_params.vcf_policy.stratum_nips as boolean) : true
    def vcf_ctrl_punc = manifest.ccnv_params?.vcf_policy?.control_cv_and_puncture != null ? (manifest.ccnv_params.vcf_policy.control_cv_and_puncture as boolean) : false
    def allowed_verdicts = (manifest.ccnv_params?.require_ref_qc_overall_verdict_in ?: ['PASS', 'WARN']).collect { v -> v.toString() }
    def ccnv_container = isResolvedString(params.ccnv_container)
        ? params.ccnv_container.toString().trim()
        : (pinContainerImage(manifest.containers?.ccnv_image, manifest.containers?.ccnv_image_digest) ?: 'ghcr.io/matthdsm/ccnv:latest')
    def wcx_container = isResolvedString(params.wcx_container)
        ? params.wcx_container.toString().trim()
        : pinContainerImage(manifest.containers?.wisecondorx_image, manifest.containers?.wisecondorx_image_digest)
    def wcx_z_threshold = isResolvedString(manifest.wisecondorx_params?.z_threshold)
        ? resolveFloatParam(manifest.wisecondorx_params?.z_threshold, 5.0, 'wisecondorx_params.z_threshold')
        : null

    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba', 'podman', 'shifter', 'charliecloud']).size() >= 1) {
        log.warn("Docker or Apptainer/Singularity with OCI GHCR containers is recommended for this benchmark pipeline.")
    }

    log.info("Benchmark configuration resolved: cv_mode=${cv_mode}, b_wx_nips=${b_wx_nips}, b_wx_punc=${b_wx_punc}, arm2_prenatal_binsize=${arm2_prenatal_binsize}")

    return [
        cv_mode: cv_mode,
        b_wx_nips: b_wx_nips,
        b_wx_punc: b_wx_punc,
        arm1_nips_binsize: 5000,
        arm1_prenatal_binsize: 100000,
        arm1_punc_binsize: 5000,
        arm2_prenatal_binsize: arm2_prenatal_binsize,
        cv_folds: cv_folds,
        cv_seed: cv_seed,
        min_per_sex: min_per_sex,
        min_mapq: min_mapq,
        min_mappability: min_mappability,
        penalty: penalty,
        z_threshold: z_threshold,
        wcx_z_threshold: wcx_z_threshold,
        ccnv_container: ccnv_container,
        wcx_container: wcx_container,
        vcf_stratum_nips: vcf_stratum_nips,
        vcf_ctrl_punc: vcf_ctrl_punc,
        allowed_verdicts: allowed_verdicts,
        fasta: fasta_path,
        fasta_fai: fasta_fai_path,
        mappability: map_path,
        gc: gc_path,
        gc_index: gc_index_path,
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

def resolveSampleInputs(sample_id, label, target_bw, raw_reads, raw_index, raw_ccnv, raw_arm2_ccnv, raw_npz, cfg) {
    def has_reads = hasFile(raw_reads)
    def has_index = hasFile(raw_index)
    def has_ccnv = hasFile(raw_ccnv)
    def has_arm2_ccnv = hasFile(raw_arm2_ccnv)
    def has_npz = hasFile(raw_npz)

    if (has_reads != has_index) {
        error("${label} '${sample_id}' must provide both alignment and index paths together, or omit both when pre-converted.")
    }
    if (!has_ccnv && !has_reads) {
        error("${label} '${sample_id}' lacks both 5 kb .ccnv path and alignment path; provide pre-converted .ccnv or paired-end BAM/CRAM.")
    }
    if (!has_npz && !has_reads) {
        error("${label} '${sample_id}' lacks both .npz path and alignment path; provide pre-converted .npz or paired-end BAM/CRAM.")
    }
    if ((target_bw % 5000 != 0) && !has_arm2_ccnv && !has_reads) {
        error("${label} '${sample_id}' omits both arm2 .ccnv path and alignment path, one of which is required when clinical bin size ${target_bw} bp is not divisible by 5000 bp.")
    }

    def needs_extract = !has_npz || !has_ccnv || (!has_arm2_ccnv && (target_bw % 5000 != 0))
    if (has_reads) {
        checkAlignmentPair(sample_id, raw_reads, raw_index, cfg, needs_extract)
    }

    def staged_ccnv_name = has_ccnv ? raw_ccnv.name : "${sample_id}.ccnv"
    def staged_arm2_ccnv_name = has_arm2_ccnv ? raw_arm2_ccnv.name : ((target_bw % 5000 == 0) ? staged_ccnv_name : "${sample_id}.ccnv")
    def staged_npz_name = has_npz ? raw_npz.name : "${sample_id}.npz"

    if (staged_npz_name ==~ /^wcx_(nips|puncture)_.*\.npz$/) {
        error("Pre-converted .npz basename '${staged_npz_name}' for '${sample_id}' matches reserved WisecondorX reference pattern 'wcx_<tissue>_*.npz'.")
    }
    if (staged_ccnv_name ==~ /^ccnv_(nips|puncture)_arm[12]_.*\.ccnv$/) {
        error("Pre-converted .ccnv basename '${staged_ccnv_name}' for '${sample_id}' matches reserved ccnv reference pattern 'ccnv_<tissue>_arm<1|2>_*.ccnv'.")
    }
    if (staged_arm2_ccnv_name ==~ /^ccnv_(nips|puncture)_arm[12]_.*\.ccnv$/) {
        error("Pre-converted arm2 .ccnv basename '${staged_arm2_ccnv_name}' for '${sample_id}' matches reserved ccnv reference pattern 'ccnv_<tissue>_arm<1|2>_*.ccnv'.")
    }

    return [
        has_reads: has_reads,
        has_ccnv: has_ccnv,
        has_arm2_ccnv: has_arm2_ccnv,
        has_npz: has_npz,
        reads_arg: has_reads ? raw_reads : [],
        index_arg: has_reads ? raw_index : [],
        ccnv_arg: has_ccnv ? raw_ccnv : [],
        arm2_ccnv_arg: has_arm2_ccnv ? raw_arm2_ccnv : [],
        npz_arg: has_npz ? raw_npz : [],
        staged_ccnv_name: staged_ccnv_name,
        staged_arm2_ccnv_name: staged_arm2_ccnv_name,
        staged_npz_name: staged_npz_name,
    ]
}

def validateBenchmarkManifests(raw_pairs, raw_controls, cfg) {
    def reserved_ids = ['reference', 'wisecondorx_reference', 'ccnv_reference'] as Set
    def eval_ids = [] as Set
    def sample_ids = [] as Set
    def pairs_nips = []
    def pairs_puncture = []
    def n_pair_nips_ccnv = 0
    def n_pair_nips_npz = 0
    def n_pair_punc_ccnv = 0
    def n_pair_punc_npz = 0
    def exec_meta = [
        ccnv_container: cfg.ccnv_container,
        wcx_container: cfg.wcx_container,
        b_wx_nips: cfg.b_wx_nips,
        b_wx_punc: cfg.b_wx_punc,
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
        def nips_arm2_ccnv = row.size() > 5 ? row[5] : []
        def punc_reads = row.size() > 6 ? row[6] : []
        def punc_index = row.size() > 7 ? row[7] : []
        def punc_ccnv = row.size() > 8 ? row[8] : []
        def punc_npz = row.size() > 9 ? row[9] : []
        def punc_arm2_ccnv = row.size() > 10 ? row[10] : []

        def pair_id = meta.pair_id.toString()
        def preg_id = meta.pregnancy_id.toString()
        def nips_id = meta.nips_sample_id.toString()
        def punc_id = meta.puncture_sample_id.toString()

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

        eval_ids.addAll([pair_id, preg_id, nips_id, punc_id])
        def nips_in = resolveSampleInputs(nips_id, "NIPS pair sample", cfg.b_wx_nips, nips_reads, nips_index, nips_ccnv, nips_arm2_ccnv, nips_npz, cfg)
        def punc_in = resolveSampleInputs(punc_id, "Puncture pair sample", cfg.b_wx_punc, punc_reads, punc_index, punc_ccnv, punc_arm2_ccnv, punc_npz, cfg)

        if (nips_in.has_ccnv) { n_pair_nips_ccnv += 1 }
        if (nips_in.has_npz) { n_pair_nips_npz += 1 }
        if (punc_in.has_ccnv) { n_pair_punc_ccnv += 1 }
        if (punc_in.has_npz) { n_pair_punc_npz += 1 }

        pairs_nips.add([
            [
                id: nips_id,
                sample_id: nips_id,
                pair_id: pair_id,
                pregnancy_id: preg_id,
                stratum: meta.stratum.toString(),
                tissue: 'nips',
                role: 'pair',
                has_reads: nips_in.has_reads,
                has_arm2_ccnv: nips_in.has_arm2_ccnv,
                vcf_enabled: cfg.vcf_stratum_nips,
            ] + exec_meta,
            nips_in.reads_arg,
            nips_in.index_arg,
            nips_in.ccnv_arg,
            nips_in.arm2_ccnv_arg,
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
                tissue: 'puncture',
                role: 'pair',
                has_reads: punc_in.has_reads,
                has_arm2_ccnv: punc_in.has_arm2_ccnv,
                vcf_enabled: cfg.vcf_ctrl_punc,
            ] + exec_meta,
            punc_in.reads_arg,
            punc_in.index_arg,
            punc_in.ccnv_arg,
            punc_in.arm2_ccnv_arg,
            punc_in.npz_arg,
        ])
    }

    def controls_nips = []
    def controls_blood = []
    def nips_ccnv_names = [] as Set
    def blood_ccnv_names = [] as Set
    def nips_arm2_ccnv_names = [] as Set
    def blood_arm2_ccnv_names = [] as Set
    def nips_npz_names = [] as Set
    def blood_npz_names = [] as Set
    def n_ctrl_nips_ccnv = 0
    def n_ctrl_nips_npz = 0
    def n_ctrl_blood_ccnv = 0
    def n_ctrl_blood_npz = 0
    def n_quarantined = 0

    raw_controls.each { row ->
        def meta = row[0]
        def raw_reads = row.size() > 1 ? row[1] : []
        def raw_index = row.size() > 2 ? row[2] : []
        def raw_ccnv = row.size() > 3 ? row[3] : []
        def raw_npz = row.size() > 4 ? row[4] : []
        def raw_arm2_ccnv = row.size() > 5 ? row[5] : []
        def cid = meta.id.toString()
        def donor_id = meta.donor_id.toString()
        def cohort = meta.cohort.toString()

        if (cid in reserved_ids) {
            error("Control ID '${cid}' conflicts with reserved pipeline reference identifier.")
        }
        if (cid in eval_ids || donor_id in eval_ids) {
            error("Train-test leakage detected: control_id '${cid}' / donor_id '${donor_id}' overlaps evaluation pair/pregnancy/sample IDs.")
        }
        if (!sample_ids.add(cid)) {
            error("Control ID '${cid}' duplicates another sample/control identifier.")
        }

        def raw_q = meta.quarantined
        def is_quarantined = (raw_q instanceof Boolean) ? raw_q : raw_q?.toString()?.trim()?.toLowerCase() in ['true', '1', 'yes']
        if (is_quarantined) {
            n_quarantined += 1
            return
        }

        def target_bw = cohort == 'negative_nips' ? cfg.b_wx_nips : cfg.b_wx_punc
        def ctrl_in = resolveSampleInputs(cid, "Control (${cohort})", target_bw, raw_reads, raw_index, raw_ccnv, raw_arm2_ccnv, raw_npz, cfg)

        if (cohort == 'negative_nips') {
            if (!nips_ccnv_names.add(ctrl_in.staged_ccnv_name)) {
                error("Duplicate .ccnv basename '${ctrl_in.staged_ccnv_name}' in negative_nips controls causes staging collision in CCNV_REFERENCE / ASSIGN_CV_FOLDS.")
            }
            if (!nips_arm2_ccnv_names.add(ctrl_in.staged_arm2_ccnv_name)) {
                error("Duplicate arm2 .ccnv basename '${ctrl_in.staged_arm2_ccnv_name}' in negative_nips controls causes staging collision in CCNV_REFERENCE.")
            }
            if (!nips_npz_names.add(ctrl_in.staged_npz_name)) {
                error("Duplicate .npz basename '${ctrl_in.staged_npz_name}' in negative_nips controls causes staging collision in WISECONDORX_NEWREF.")
            }
            if (ctrl_in.has_ccnv) { n_ctrl_nips_ccnv += 1 }
            if (ctrl_in.has_npz) { n_ctrl_nips_npz += 1 }
            controls_nips.add([
                [
                    id: cid,
                    sample_id: cid,
                    donor_id: donor_id,
                    cohort: cohort,
                    tissue: 'nips',
                    role: 'control_cv',
                    stratum: 'control_cv',
                    has_reads: ctrl_in.has_reads,
                    has_arm2_ccnv: ctrl_in.has_arm2_ccnv,
                    vcf_enabled: cfg.vcf_ctrl_punc,
                ] + exec_meta,
                ctrl_in.reads_arg,
                ctrl_in.index_arg,
                ctrl_in.ccnv_arg,
                ctrl_in.arm2_ccnv_arg,
                ctrl_in.npz_arg,
            ])
        }
        else if (cohort == 'blood_swgs') {
            if (!blood_ccnv_names.add(ctrl_in.staged_ccnv_name)) {
                error("Duplicate .ccnv basename '${ctrl_in.staged_ccnv_name}' in blood_swgs controls causes staging collision in CCNV_REFERENCE / ASSIGN_CV_FOLDS.")
            }
            if (!blood_arm2_ccnv_names.add(ctrl_in.staged_arm2_ccnv_name)) {
                error("Duplicate arm2 .ccnv basename '${ctrl_in.staged_arm2_ccnv_name}' in blood_swgs controls causes staging collision in CCNV_REFERENCE.")
            }
            if (!blood_npz_names.add(ctrl_in.staged_npz_name)) {
                error("Duplicate .npz basename '${ctrl_in.staged_npz_name}' in blood_swgs controls causes staging collision in WISECONDORX_NEWREF.")
            }
            if (ctrl_in.has_ccnv) { n_ctrl_blood_ccnv += 1 }
            if (ctrl_in.has_npz) { n_ctrl_blood_npz += 1 }
            controls_blood.add([
                [
                    id: cid,
                    sample_id: cid,
                    donor_id: donor_id,
                    cohort: cohort,
                    tissue: 'puncture',
                    role: 'control_cv',
                    stratum: 'control_cv',
                    has_reads: ctrl_in.has_reads,
                    has_arm2_ccnv: ctrl_in.has_arm2_ccnv,
                    vcf_enabled: cfg.vcf_ctrl_punc,
                ] + exec_meta,
                ctrl_in.reads_arg,
                ctrl_in.index_arg,
                ctrl_in.ccnv_arg,
                ctrl_in.arm2_ccnv_arg,
                ctrl_in.npz_arg,
            ])
        }
    }

    log.info(
        "Validated benchmark inputs: pairs=${pairs_nips.size()} (nips_pre_ccnv=${n_pair_nips_ccnv}, nips_pre_npz=${n_pair_nips_npz}, " +
        "punc_pre_ccnv=${n_pair_punc_ccnv}, punc_pre_npz=${n_pair_punc_npz}), " +
        "negative_nips_controls=${controls_nips.size()} (pre_ccnv=${n_ctrl_nips_ccnv}, pre_npz=${n_ctrl_nips_npz}), " +
        "blood_swgs_controls=${controls_blood.size()} (pre_ccnv=${n_ctrl_blood_ccnv}, pre_npz=${n_ctrl_blood_npz}), " +
        "quarantined_excluded=${n_quarantined}"
    )

    if (controls_nips.size() < 2 * cfg.min_per_sex || controls_blood.size() < 2 * cfg.min_per_sex) {
        log.warn("One or both control cohorts contain fewer than ${2 * cfg.min_per_sex} clean controls; ASSIGN_CV_FOLDS will enforce per-fold sex minimums.")
    }

    return [
        pairs_nips: pairs_nips,
        pairs_puncture: pairs_puncture,
        controls_nips: controls_nips,
        controls_blood: controls_blood,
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
