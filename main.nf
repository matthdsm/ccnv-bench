#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
matthdsm/ccnv-bench
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Github : https://github.com/matthdsm/ccnv-bench
----------------------------------------------------------------------------------------
 */

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

include { TRAIN } from './workflows/train'
include { PREDICT } from './workflows/predict'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_ccnv-bench_pipeline'
include { PIPELINE_COMPLETION } from './subworkflows/local/utils_nfcore_ccnv-bench_pipeline'
include { getGenomeAttribute } from './subworkflows/local/utils_nfcore_ccnv-bench_pipeline'
include { softwareVersionsToYAML } from './subworkflows/nf-core/utils_nfcore_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
GENOME PARAMETER VALUES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

params.fasta = params.fasta ?: getGenomeAttribute('fasta')

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

//
// WORKFLOW: Run main analysis pipeline depending on type of input
//
workflow MATTHDSM_CCNVBENCH {
    take:
    samplesheet // channel: samplesheet read in from --input

    main:

    def ch_fasta_fai = params.fasta
        ? channel.value(
            [[id: 'fasta'], file(params.fasta, checkIfExists: true), file(params.fasta_fai ?: "${params.fasta}.fai", checkIfExists: true)]
        )
        : channel.value([[:], [], []])

    if (params.mode == 'train') {
        def ch_mappability = params.mappability
            ? channel.value(
                [[id: 'mappability'], file(params.mappability, checkIfExists: true)]
            )
            : channel.value([[:], []])

        def ch_gc
        if (params.gc) {
            def gc_file = file(params.gc, checkIfExists: true)
            def gc_idx = params.gc_index
                ? file(params.gc_index, checkIfExists: true)
                : (['.fai', '.tbi', '.csi'].findResult { ext ->
                    def candidate = file("${params.gc}${ext}")
                    candidate.exists() ? candidate : null
                } ?: [])
            ch_gc = channel.value([[id: 'gc'], gc_file, gc_idx])
        }
        else {
            ch_gc = ch_fasta_fai
        }

        TRAIN(
            samplesheet,
            ch_fasta_fai,
            ch_mappability,
            ch_gc,
        )
    }
    else if (params.mode == 'predict') {
        def ch_wcx_model = channel.value([[id: 'wcx_model'], file(params.wcx_model, checkIfExists: true)])
        def ch_ccnv_model = channel.value([[id: 'ccnv_model'], file(params.ccnv_model, checkIfExists: true)])
        def ch_preface_model = channel.value([[id: 'preface_model'], file(params.preface_model, checkIfExists: true)])

        PREDICT(
            samplesheet,
            ch_fasta_fai,
            ch_wcx_model,
            ch_ccnv_model,
            ch_preface_model,
        )
    }
    else {
        error("Unsupported mode: '${params.mode}'. Expected 'train' or 'predict'.")
    }

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [process[process.lastIndexOf(':') + 1..-1], "  ${tool}: ${version}"]
        }
        .groupTuple(by: 0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    softwareVersionsToYAML(topic_versions.versions_file)
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: 'ccnv-bench_software_' + 'versions.yml',
            sort: true,
            newLine: true,
        )
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

workflow {
    //
    // SUBWORKFLOW: Run initialisation tasks
    //
    PIPELINE_INITIALISATION(
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.input,
        params.help,
        params.help_full,
        params.show_hidden,
    )

    //
    // WORKFLOW: Run main workflow
    //
    MATTHDSM_CCNVBENCH(
        PIPELINE_INITIALISATION.out.samplesheet
    )
    //
    // SUBWORKFLOW: Run completion tasks
    //
    PIPELINE_COMPLETION(
        params.monochrome_logs
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */
