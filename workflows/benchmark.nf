/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

include { CCNV_EXTRACT as CCNV_EXTRACT_5KB } from '../modules/nf-core/ccnv/extract'
include { CCNV_EXTRACT as CCNV_EXTRACT_ARM2_NIPS } from '../modules/nf-core/ccnv/extract'
include { CCNV_EXTRACT as CCNV_EXTRACT_ARM2_PUNC } from '../modules/nf-core/ccnv/extract'
include { CCNV_REFERENCE } from '../modules/nf-core/ccnv/reference'
include { CCNV_REF_QC } from '../modules/local/ccnv/refqc'
include { CCNV_PREDICT } from '../modules/nf-core/ccnv/predict'
include { WISECONDORX_CONVERT } from '../modules/nf-core/wisecondorx/convert'
include { WISECONDORX_NEWREF } from '../modules/nf-core/wisecondorx/newref'
include { WISECONDORX_PREDICT } from '../modules/nf-core/wisecondorx/predict'
include { ASSIGN_CV_FOLDS } from '../modules/local/benchmark/assign_cv_folds'

def hasArtifact(val) {
    return val != null && !(val instanceof Collection && val.isEmpty()) && val.toString().trim().length() > 0
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
RUN BENCHMARK WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

workflow BENCHMARK {
    take:
    ch_manifest_cfg       // value channel: resolved configuration map
    ch_pairs_nips         // channel: [ meta, reads_or_empty, idx_or_empty, ccnv_or_empty, arm2_ccnv_or_empty, npz_or_empty ]
    ch_pairs_puncture     // channel: [ meta, reads_or_empty, idx_or_empty, ccnv_or_empty, arm2_ccnv_or_empty, npz_or_empty ]
    ch_controls_nips      // channel: [ meta, reads_or_empty, idx_or_empty, ccnv_or_empty, arm2_ccnv_or_empty, npz_or_empty ]
    ch_controls_blood     // channel: [ meta, reads_or_empty, idx_or_empty, ccnv_or_empty, arm2_ccnv_or_empty, npz_or_empty ]
    ch_controls_manifest  // value channel: controls_manifest.tsv
    ch_fasta_fai          // value channel: [ meta, fasta, fai ]
    ch_mappability        // value channel: [ meta, bw ]
    ch_gc                 // value channel: [ meta, gc, gc_index ]

    main:

    //
    // 1. Single-pass extraction across pairs and controls (reusing pre-converted .ccnv and .npz inputs)
    //
    def ch_controls_all = ch_controls_nips.mix(ch_controls_blood)
    def ch_samples_all = ch_pairs_nips.mix(ch_pairs_puncture, ch_controls_all)

    def ch_wcx_to_convert = ch_samples_all
        .filter { _meta, _reads, _idx, _ccnv5, _ccnv2, npz -> !hasArtifact(npz) }
        .map { meta, reads, idx, _ccnv5, _ccnv2, _npz -> [meta, reads, idx] }
    def ch_wcx_pre = ch_samples_all
        .filter { _meta, _reads, _idx, _ccnv5, _ccnv2, npz -> hasArtifact(npz) }
        .map { meta, _reads, _idx, _ccnv5, _ccnv2, npz -> [meta, npz] }

    WISECONDORX_CONVERT(ch_wcx_to_convert, ch_fasta_fai)
    def ch_wcx_npz = WISECONDORX_CONVERT.out.npz.mix(ch_wcx_pre)

    def ch_ccnv_to_extract = ch_samples_all
        .filter { _meta, _reads, _idx, ccnv5, _ccnv2, _npz -> !hasArtifact(ccnv5) }
        .map { meta, reads, idx, _ccnv5, _ccnv2, _npz -> [meta, reads, idx] }
    def ch_ccnv_pre = ch_samples_all
        .filter { _meta, _reads, _idx, ccnv5, _ccnv2, _npz -> hasArtifact(ccnv5) }
        .map { meta, _reads, _idx, ccnv5, _ccnv2, _npz -> [meta, ccnv5] }

    CCNV_EXTRACT_5KB(ch_ccnv_to_extract, ch_fasta_fai)
    def ch_ccnv_5kb = CCNV_EXTRACT_5KB.out.ccnv.mix(ch_ccnv_pre)

    // Arm 2 .ccnv: prefer explicit pre-converted arm2 .ccnv, else reuse 5 kb .ccnv when B_WX % 5000 == 0, else extract at B_WX
    def ch_ccnv_arm2_pre = ch_samples_all
        .filter { meta, _reads, _idx, _ccnv5, ccnv2, _npz -> meta.has_arm2_ccnv && hasArtifact(ccnv2) }
        .map { meta, _reads, _idx, _ccnv5, ccnv2, _npz -> [meta, ccnv2] }

    def ch_arm2_nips_extract_in = ch_samples_all
        .combine(ch_manifest_cfg)
        .filter { meta, _reads, _idx, _ccnv5, _ccnv2, _npz, cfg ->
            meta.tissue == 'nips' && !meta.has_arm2_ccnv && cfg.b_wx_nips % 5000 != 0
        }
        .map { meta, reads, idx, _ccnv5, _ccnv2, _npz, _cfg -> [meta, reads, idx] }
    CCNV_EXTRACT_ARM2_NIPS(ch_arm2_nips_extract_in, ch_fasta_fai)

    def ch_arm2_punc_extract_in = ch_samples_all
        .combine(ch_manifest_cfg)
        .filter { meta, _reads, _idx, _ccnv5, _ccnv2, _npz, cfg ->
            meta.tissue == 'puncture' && !meta.has_arm2_ccnv && cfg.b_wx_punc % 5000 != 0
        }
        .map { meta, reads, idx, _ccnv5, _ccnv2, _npz, _cfg -> [meta, reads, idx] }
    CCNV_EXTRACT_ARM2_PUNC(ch_arm2_punc_extract_in, ch_fasta_fai)

    def ch_ccnv_arm2_reused = ch_ccnv_5kb
        .combine(ch_manifest_cfg)
        .filter { meta, _ccnv, cfg ->
            def target_bw = meta.tissue == 'nips' ? cfg.b_wx_nips : cfg.b_wx_punc
            !meta.has_arm2_ccnv && target_bw % 5000 == 0
        }
        .map { meta, ccnv, _cfg -> [meta, ccnv] }

    def ch_ccnv_arm2 = ch_ccnv_arm2_pre.mix(
        ch_ccnv_arm2_reused,
        CCNV_EXTRACT_ARM2_NIPS.out.ccnv,
        CCNV_EXTRACT_ARM2_PUNC.out.ccnv,
    )

    //
    // 2. Pre-CV sex inference and deterministic stratified CV splits per cohort
    //
    def ch_assign_in = ch_ccnv_5kb
        .filter { meta, _ccnv -> meta.role == 'control_cv' }
        .map { meta, ccnv -> [meta.cohort, ccnv] }
        .groupTuple(by: 0)
        .combine(ch_controls_manifest)
        .combine(ch_manifest_cfg)
        .map { cohort, ccnvs, manifest_file, cfg ->
            [
                [
                    id: cohort,
                    cohort: cohort,
                    ccnv_container: cfg.ccnv_container,
                    cv_mode: cfg.cv_mode,
                    cv_folds: cfg.cv_folds,
                    cv_seed: cfg.cv_seed,
                    min_per_sex: cfg.min_per_sex,
                ],
                manifest_file,
                ccnvs,
            ]
        }

    ASSIGN_CV_FOLDS(ch_assign_in)

    //
    // 3. Join all extracted/pre-converted artifacts per control and build split descriptors
    //
    def ch_ctrl_joined = ch_controls_all
        .map { meta, _reads, _idx, _pre_c5, _pre_c2, _pre_n -> [meta.sample_id, meta] }
        .join(ch_wcx_npz.filter { m, _npz -> m.role == 'control_cv' }.map { m, npz -> [m.sample_id, npz] }, by: 0)
        .join(ch_ccnv_5kb.filter { m, _c -> m.role == 'control_cv' }.map { m, c -> [m.sample_id, c] }, by: 0)
        .join(ch_ccnv_arm2.filter { m, _c -> m.role == 'control_cv' }.map { m, c -> [m.sample_id, c] }, by: 0)
        .map { sid, meta, npz, arm1_ccnv, arm2_ccnv ->
            [
                meta.cohort,
                [
                    control_id: sid,
                    cohort: meta.cohort,
                    tissue: meta.tissue,
                    npz: npz,
                    arm1_ccnv: arm1_ccnv,
                    arm2_ccnv: arm2_ccnv,
                ],
            ]
        }
        .groupTuple(by: 0)

    def ch_cohort_bundles = ch_ctrl_joined
        .join(ASSIGN_CV_FOLDS.out.cv_folds.map { m, f -> [m.cohort, f] }, by: 0)
        .join(ASSIGN_CV_FOLDS.out.control_sex.map { m, f -> [m.cohort, f] }, by: 0)
        .combine(ch_manifest_cfg)
        .map { cohort, records, folds_tsv, sex_tsv, cfg ->
            def sex_map = [:]
            sex_tsv.splitCsv(header: true, sep: '\t').each { r ->
                sex_map[r.control_id] = [sex: r.inferred_cv_sex]
            }
            def enriched = records
                .sort { a, b -> a.control_id <=> b.control_id }
                .collect { rec ->
                    def s = sex_map[rec.control_id]
                    if (!s) {
                        error("Missing inferred sex entry for control '${rec.control_id}' in ${sex_tsv.name}")
                    }
                    rec + s
                }
            def tissue = cohort == 'negative_nips' ? 'nips' : 'puncture'
            def fold_rows = folds_tsv.splitCsv(header: true, sep: '\t')
            [cohort, tissue, enriched, fold_rows, cfg]
        }

    def ch_splits = ch_cohort_bundles.flatMap { cohort, tissue, enriched, fold_rows, cfg ->
        def splits = [
            [
                cohort: cohort,
                tissue: tissue,
                split: 'full',
                is_cv: false,
                train_records: enriched,
                test_records: [],
                cfg: cfg,
            ]
        ]
        if (cfg.cv_mode == '5fold') {
            def fold_names = fold_rows.collect { row -> row.fold }.unique().sort()
            fold_names.each { fname ->
                def test_ids = fold_rows.findAll { row -> row.fold == fname }.collect { row -> row.control_id } as Set
                splits.add([
                    cohort: cohort,
                    tissue: tissue,
                    split: fname,
                    is_cv: true,
                    train_records: enriched.findAll { rec -> !(rec.control_id in test_ids) },
                    test_records: enriched.findAll { rec -> rec.control_id in test_ids },
                    cfg: cfg,
                ])
            }
        }
        else if (cfg.cv_mode == 'holdout_80_20') {
            def test_ids = fold_rows.findAll { row -> row.role == 'test' }.collect { row -> row.control_id } as Set
            splits.add([
                cohort: cohort,
                tissue: tissue,
                split: 'holdout_80_20',
                is_cv: true,
                train_records: enriched.findAll { rec -> !(rec.control_id in test_ids) },
                test_records: enriched.findAll { rec -> rec.control_id in test_ids },
                cfg: cfg,
            ])
        }
        splits
    }

    //
    // 4. Reference builds across WisecondorX and CCNV (Arm 1 & Arm 2 + ref-qc gate)
    //
    def ch_wcx_ref_in = ch_splits.map { sp ->
        def binsize = sp.tissue == 'nips' ? sp.cfg.b_wx_nips : sp.cfg.b_wx_punc
        def meta = [
            id: "wcx_${sp.tissue}_${sp.split}",
            tissue: sp.tissue,
            split: sp.split,
            binsize: binsize,
            wcx_container: sp.cfg.wcx_container,
        ]
        [meta, sp.train_records.collect { rec -> rec.npz }]
    }
    WISECONDORX_NEWREF(ch_wcx_ref_in)

    def ch_ccnv_ref_specs = ch_splits.flatMap { sp ->
        ['arm1', 'arm2'].collect { arm ->
            def binsize = arm == 'arm1' ? 5000 : (sp.tissue == 'nips' ? sp.cfg.b_wx_nips : sp.cfg.b_wx_punc)
            def prenatal_binsize = arm == 'arm1' ? sp.cfg.arm1_prenatal_binsize : sp.cfg.arm2_prenatal_binsize
            def ccnvs = sp.train_records.collect { rec -> arm == 'arm1' ? rec.arm1_ccnv : rec.arm2_ccnv }
            def meta = [
                id: "ccnv_${sp.tissue}_${arm}_${sp.split}",
                tissue: sp.tissue,
                arm: arm,
                split: sp.split,
                binsize: binsize,
                prenatal_binsize: prenatal_binsize,
                ccnv_container: sp.cfg.ccnv_container,
                min_mappability: sp.cfg.min_mappability,
                allowed_verdicts: sp.cfg.allowed_verdicts,
            ]
            [meta.id, meta, ccnvs]
        }
    }

    def ch_ccnv_sheets = ch_ccnv_ref_specs
        .collectFile { ref_id, _meta, ccnvs ->
            def rows = ccnvs.collect { ccnv -> [filepath: ccnv.name] }
            ["${ref_id}_ccnv_samplesheet.json", groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(rows)) + "\n"]
        }
        .map { sheet -> [sheet.baseName.replaceFirst(/_ccnv_samplesheet$/, ''), sheet] }

    def ch_ccnv_ref_in = ch_ccnv_ref_specs
        .join(ch_ccnv_sheets, by: 0)
        .map { _ref_id, meta, ccnvs, sheet ->
            [meta, sheet, ccnvs, [], []]
        }

    CCNV_REFERENCE(ch_ccnv_ref_in, ch_mappability, ch_gc)
    CCNV_REF_QC(CCNV_REFERENCE.out.ccnv)

    //
    // 5. Predictions: Stratum 1/2 pairs against 'full' refs + held-out CV controls
    //
    def ch_cv_test_items = ch_splits
        .filter { sp -> sp.is_cv }
        .flatMap { sp ->
            sp.test_records.collect { rec -> [sp.tissue, sp.split, rec, sp.cfg] }
        }

    // 5a. WisecondorX predictions
    def ch_pair_wcx_in = ch_wcx_npz
        .filter { meta, _npz -> meta.role == 'pair' }
        .map { meta, npz -> [meta.tissue, 'full', meta + [split: 'full'], npz] }
    def ch_cv_wcx_in = ch_cv_test_items.map { tissue, split, rec, cfg ->
        def meta = [
            id: "${rec.control_id}__${tissue}__${split}",
            sample_id: rec.control_id,
            role: 'control_cv',
            stratum: 'control_cv',
            tissue: tissue,
            split: split,
            wcx_container: cfg.wcx_container,
            wcx_z_threshold: cfg.wcx_z_threshold,
        ]
        [tissue, split, meta, rec.npz]
    }
    def ch_wcx_ref_keyed = WISECONDORX_NEWREF.out.npz.map { rmeta, rnpz ->
        [rmeta.tissue, rmeta.split, rmeta, rnpz]
    }
    def ch_wcx_pred_synced = ch_pair_wcx_in.mix(ch_cv_wcx_in)
        .combine(ch_wcx_ref_keyed, by: [0, 1])
        .multiMap { _tissue, split, smeta, npz, rmeta, rnpz ->
            def final_meta = smeta + [id: "${smeta.sample_id}__${smeta.tissue}__${split}"]
            sample: [final_meta, npz]
            ref: [rmeta, rnpz]
        }
    WISECONDORX_PREDICT(ch_wcx_pred_synced.sample, ch_wcx_pred_synced.ref, [[:], []])

    // 5b. CCNV predictions (consuming ref-qc gated references)
    def ch_pair_ccnv_arm1 = ch_ccnv_5kb
        .filter { meta, _ccnv -> meta.role == 'pair' }
        .map { meta, ccnv -> [meta.tissue, 'arm1', 'full', meta + [split: 'full', arm: 'arm1'], ccnv] }
    def ch_pair_ccnv_arm2 = ch_ccnv_arm2
        .filter { meta, _ccnv -> meta.role == 'pair' }
        .map { meta, ccnv -> [meta.tissue, 'arm2', 'full', meta + [split: 'full', arm: 'arm2'], ccnv] }
    def ch_cv_ccnv_items = ch_cv_test_items.flatMap { tissue, split, rec, cfg ->
        def cv_exec_meta = [
            ccnv_container: cfg.ccnv_container,
            min_mappability: cfg.min_mappability,
            penalty: cfg.penalty,
            z_threshold: cfg.z_threshold,
            vcf_enabled: cfg.vcf_ctrl_punc,
        ]
        [
            [
                tissue,
                'arm1',
                split,
                [
                    id: "${rec.control_id}__${tissue}__${split}__arm1",
                    sample_id: rec.control_id,
                    role: 'control_cv',
                    stratum: 'control_cv',
                    tissue: tissue,
                    split: split,
                    arm: 'arm1',
                ] + cv_exec_meta,
                rec.arm1_ccnv,
            ],
            [
                tissue,
                'arm2',
                split,
                [
                    id: "${rec.control_id}__${tissue}__${split}__arm2",
                    sample_id: rec.control_id,
                    role: 'control_cv',
                    stratum: 'control_cv',
                    tissue: tissue,
                    split: split,
                    arm: 'arm2',
                ] + cv_exec_meta,
                rec.arm2_ccnv,
            ],
        ]
    }
    def ch_ccnv_ref_gated_keyed = CCNV_REF_QC.out.ccnv.map { rmeta, rccnv ->
        [rmeta.tissue, rmeta.arm, rmeta.split, rmeta, rccnv]
    }
    def ch_ccnv_pred_synced = ch_pair_ccnv_arm1.mix(ch_pair_ccnv_arm2, ch_cv_ccnv_items)
        .combine(ch_ccnv_ref_gated_keyed, by: [0, 1, 2])
        .multiMap { _tissue, arm, split, smeta, ccnv, rmeta, rccnv ->
            def final_meta = smeta + [id: "${smeta.sample_id}__${smeta.tissue}__${split}__${arm}"]
            sample: [final_meta, [], [], ccnv]
            ref: [rmeta, rccnv]
        }
    CCNV_PREDICT(ch_ccnv_pred_synced.sample, ch_ccnv_pred_synced.ref, [[:], [], []], [[:], []], [[:], [], []])

    emit:
    cv_folds        = ASSIGN_CV_FOLDS.out.cv_folds
    control_sex     = ASSIGN_CV_FOLDS.out.control_sex
    wcx_reference   = WISECONDORX_NEWREF.out.npz
    wcx_ref_qc      = WISECONDORX_NEWREF.out.qc_json
    ccnv_reference  = CCNV_REF_QC.out.ccnv
    ccnv_ref_qc     = CCNV_REF_QC.out.qc_json
    wcx_aberrations = WISECONDORX_PREDICT.out.aberrations_bed
    wcx_segments    = WISECONDORX_PREDICT.out.segments_bed
    wcx_bins        = WISECONDORX_PREDICT.out.bins_bed
    wcx_statistics  = WISECONDORX_PREDICT.out.chr_statistics
    ccnv_calls      = CCNV_PREDICT.out.calls_bed
    ccnv_segments   = CCNV_PREDICT.out.segments_bed
    ccnv_bins       = CCNV_PREDICT.out.bins_bed
    ccnv_calls_vcf  = CCNV_PREDICT.out.calls_vcf
    ccnv_qc         = CCNV_PREDICT.out.qc_json
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */
