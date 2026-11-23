/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

include { CCNV_EXTRACT } from '../modules/nf-core/ccnv/extract'
include { CCNV_PREDICT } from '../modules/nf-core/ccnv/predict'
include { PREFACE_PREDICT } from '../modules/local/preface/predict'
include { WISECONDORX_CONVERT } from '../modules/nf-core/wisecondorx/convert'
include { WISECONDORX_PREDICT } from '../modules/nf-core/wisecondorx/predict'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
RUN PREDICT WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

workflow PREDICT {
    take:
    ch_samplesheet // channel: [ meta, reads, reads_index ]
    ch_fasta_fai // [ meta, fasta, fai ]
    ch_wcx_model // [ meta, npz ]
    ch_ccnv_model // [ meta, ccnv ]
    ch_preface_model // [ meta, onnx ]

    main:

    WISECONDORX_CONVERT(ch_samplesheet, ch_fasta_fai)
    CCNV_EXTRACT(ch_samplesheet, ch_fasta_fai)

    WISECONDORX_PREDICT(WISECONDORX_CONVERT.out.npz, ch_wcx_model, [[:], []])
    PREFACE_PREDICT(ch_samplesheet, ch_preface_model, ch_fasta_fai)

    def ch_ccnv_predict_in = CCNV_EXTRACT.out.ccnv.map { meta, ccnv -> [meta, [], [], ccnv] }
    CCNV_PREDICT(ch_ccnv_predict_in, ch_ccnv_model, [[:], [], []], [[:], []], [[:], [], []])

    emit:
    wcx_aberrations = WISECONDORX_PREDICT.out.aberrations_bed // channel: [ meta, bed ]
    wcx_segments = WISECONDORX_PREDICT.out.segments_bed // channel: [ meta, bed ]
    wcx_bins = WISECONDORX_PREDICT.out.bins_bed // channel: [ meta, bed ]
    wcx_statistics = WISECONDORX_PREDICT.out.chr_statistics // channel: [ meta, txt ]
    ccnv_calls = CCNV_PREDICT.out.calls_bed // channel: [ meta, bed.gz, idx ]
    ccnv_segments = CCNV_PREDICT.out.segments_bed // channel: [ meta, bed.gz, idx ]
    ccnv_bins = CCNV_PREDICT.out.bins_bed // channel: [ meta, bed.gz, idx ]
    ccnv_qc = CCNV_PREDICT.out.qc_json // channel: [ meta, json ]
    preface_predictions = PREFACE_PREDICT.out.predict_json // channel: [ meta, json ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */
