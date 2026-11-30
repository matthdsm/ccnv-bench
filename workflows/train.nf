/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

include { CCNV_EXTRACT } from '../modules/nf-core/ccnv/extract'
include { CCNV_REFERENCE } from '../modules/nf-core/ccnv/reference'
include { WISECONDORX_CONVERT } from '../modules/nf-core/wisecondorx/convert'
include { WISECONDORX_NEWREF } from '../modules/nf-core/wisecondorx/newref'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
RUN TRAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

workflow TRAIN {
    take:
    ch_samplesheet // channel: [ meta, reads, reads_index ]
    ch_fasta_fai // [ meta, fasta, fai ]
    ch_mappability // [ meta, bw ]
    ch_gc // [ meta, gc, gc_index ]

    main:

    WISECONDORX_CONVERT(ch_samplesheet, ch_fasta_fai)
    CCNV_EXTRACT(ch_samplesheet, ch_fasta_fai)

    def ch_cohort_wcx = WISECONDORX_CONVERT.out.npz
        .toSortedList { a, b -> a[0].id <=> b[0].id }
        .map { items ->
            [[id: 'wisecondorx_reference'], items.collect { row -> row[1] }]
        }
    WISECONDORX_NEWREF(ch_cohort_wcx)

    def ch_ccnv_sorted = CCNV_EXTRACT.out.ccnv.toSortedList { a, b -> a[0].id <=> b[0].id }

    def ch_ccnv_sheet = ch_ccnv_sorted
        .map { items ->
            def rows = items.collect { row ->
                def meta = row[0]
                def ccnv = row[1]
                meta.sex ? [filepath: ccnv.name, sex: meta.sex] : [filepath: ccnv.name]
            }
            groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(rows))
        }
        .collectFile(name: 'ccnv_samplesheet.json', newLine: true)

    def ch_cohort_ccnv = ch_ccnv_sorted
        .map { items -> [items.collect { row -> row[1] }] }
        .combine(ch_ccnv_sheet)
        .map { ccnvs, sheet ->
            [[id: 'ccnv_reference'], sheet, ccnvs, [], []]
        }
    CCNV_REFERENCE(ch_cohort_ccnv, ch_mappability, ch_gc)

    emit:
    wcx_reference = WISECONDORX_NEWREF.out.npz // channel: [ meta, npz ]
    wcx_qc = WISECONDORX_NEWREF.out.qc_json // channel: [ meta, json ]
    ccnv_reference = CCNV_REFERENCE.out.ccnv // channel: [ meta, ccnv ]
    ccnv_qc = CCNV_REFERENCE.out.qc_json // channel: [ meta, json ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */
