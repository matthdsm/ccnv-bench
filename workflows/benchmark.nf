/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

include { CCNV_EXTRACT } from '../modules/nf-core/ccnv/extract'
include { CCNV_REF_QC } from '../modules/nf-core/ccnv/refqc'
include { CCNV_PREDICT } from '../modules/nf-core/ccnv/predict'
include { WISECONDORX_CONVERT } from '../modules/nf-core/wisecondorx/convert'
include { WISECONDORX_PREDICT } from '../modules/nf-core/wisecondorx/predict'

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
    ch_pairs_nips     // channel: [ meta, reads_or_empty, idx_or_empty, ccnv_or_empty, npz_or_empty ]
    ch_pairs_puncture // channel: [ meta, reads_or_empty, idx_or_empty, ccnv_or_empty, npz_or_empty ]
    ch_ccnv_refs      // channel: [ rmeta, ccnv_ref ] (tissue: 'nips' | 'puncture')
    ch_wcx_refs       // channel: [ rmeta, npz_ref ] (tissue: 'nips' | 'puncture')
    ch_fasta_fai      // value channel: [ meta, fasta, fai ]

    main:

    //
    // 1. Optional single-pass extraction/conversion for samples missing pre-converted .ccnv / .npz
    //
    def ch_samples = ch_pairs_nips.mix(ch_pairs_puncture)

    def ch_wcx_to_convert = ch_samples
        .filter { _meta, _reads, _idx, _ccnv, npz -> !hasArtifact(npz) }
        .map { meta, reads, idx, _ccnv, _npz -> [meta, reads, idx] }
    def ch_wcx_pre = ch_samples
        .filter { _meta, _reads, _idx, _ccnv, npz -> hasArtifact(npz) }
        .map { meta, _reads, _idx, _ccnv, npz -> [meta, npz] }

    WISECONDORX_CONVERT(ch_wcx_to_convert, ch_fasta_fai)
    def ch_wcx_npz = WISECONDORX_CONVERT.out.npz.mix(ch_wcx_pre)

    def ch_ccnv_to_extract = ch_samples
        .filter { _meta, _reads, _idx, ccnv, _npz -> !hasArtifact(ccnv) }
        .map { meta, reads, idx, _ccnv, _npz -> [meta, reads, idx] }
    def ch_ccnv_pre = ch_samples
        .filter { _meta, _reads, _idx, ccnv, _npz -> hasArtifact(ccnv) }
        .map { meta, _reads, _idx, ccnv, _npz -> [meta, ccnv] }

    CCNV_EXTRACT(ch_ccnv_to_extract, ch_fasta_fai)
    def ch_ccnv = CCNV_EXTRACT.out.ccnv.mix(ch_ccnv_pre)

    //
    // 2. Audit pre-built ccnv references and enforce overall_verdict gate in pipeline
    //
    CCNV_REF_QC(ch_ccnv_refs)

    def ch_ccnv_refs_gated = ch_ccnv_refs
        .join(CCNV_REF_QC.out.qc_json, by: 0)
        .map { rmeta, rccnv, qc_json ->
            def qc_data = new groovy.json.JsonSlurper().parse(qc_json)
            def verdict = qc_data?.overall_verdict?.toString()
            def allowed = (rmeta.allowed_verdicts ?: ['PASS', 'WARN']).collect { v -> v.toString() }
            if (!(verdict in allowed)) {
                error("CCNV_REF_QC failed gate for '${rmeta.id}' (${qc_json.name}): overall_verdict='${verdict}' not in ${allowed}")
            }
            [rmeta.tissue, rmeta, rccnv]
        }

    //
    // 3. Blinded predictions across WisecondorX and ccnv against pre-built references
    //
    def ch_wcx_pred_synced = ch_wcx_npz
        .map { smeta, npz -> [smeta.tissue, smeta, npz] }
        .combine(ch_wcx_refs.map { rmeta, rnpz -> [rmeta.tissue, rmeta, rnpz] }, by: 0)
        .multiMap { _tissue, smeta, npz, rmeta, rnpz ->
            sample: [smeta, npz]
            ref: [rmeta, rnpz]
        }
    WISECONDORX_PREDICT(ch_wcx_pred_synced.sample, ch_wcx_pred_synced.ref, [[:], []])

    def ch_ccnv_pred_synced = ch_ccnv
        .map { smeta, ccnv -> [smeta.tissue, smeta, ccnv] }
        .combine(ch_ccnv_refs_gated, by: 0)
        .multiMap { _tissue, smeta, ccnv, rmeta, rccnv ->
            sample: [smeta, [], [], ccnv]
            ref: [rmeta, rccnv]
        }
    CCNV_PREDICT(ch_ccnv_pred_synced.sample, ch_ccnv_pred_synced.ref, [[:], [], []], [[:], []], [[:], [], []])

    emit:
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
