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

include { BENCHMARK } from './workflows/benchmark'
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

workflow MATTHDSM_CCNVBENCH {
    take:
    manifest_cfg
    pairs_nips
    pairs_puncture

    main:

    def ch_fasta_fai = manifest_cfg.map { cfg ->
        cfg.fasta
            ? [[id: 'fasta'], file(cfg.fasta, checkIfExists: true), cfg.fasta_fai ? file(cfg.fasta_fai, checkIfExists: true) : []]
            : [[:], [], []]
    }

    def ch_ccnv_refs = manifest_cfg.flatMap { cfg ->
        [
            [
                [
                    id: 'ccnv_nips_ref',
                    tissue: 'nips',
                    ccnv_container: cfg.ccnv_container,
                    allowed_verdicts: cfg.allowed_verdicts,
                ],
                file(cfg.ccnv_nips_ref, checkIfExists: true),
            ],
            [
                [
                    id: 'ccnv_puncture_ref',
                    tissue: 'puncture',
                    ccnv_container: cfg.ccnv_container,
                    allowed_verdicts: cfg.allowed_verdicts,
                ],
                file(cfg.ccnv_punc_ref, checkIfExists: true),
            ],
        ]
    }

    def ch_wcx_refs = manifest_cfg.flatMap { cfg ->
        [
            [
                [
                    id: 'wcx_nips_ref',
                    tissue: 'nips',
                    wcx_container: cfg.wcx_container,
                ],
                file(cfg.wcx_nips_ref, checkIfExists: true),
            ],
            [
                [
                    id: 'wcx_puncture_ref',
                    tissue: 'puncture',
                    wcx_container: cfg.wcx_container,
                ],
                file(cfg.wcx_punc_ref, checkIfExists: true),
            ],
        ]
    }

    BENCHMARK(
        pairs_nips,
        pairs_puncture,
        ch_ccnv_refs,
        ch_wcx_refs,
        ch_fasta_fai,
    )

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
    PIPELINE_INITIALISATION(
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.benchmark_manifest,
        params.pairs_manifest,
        params.help,
        params.help_full,
        params.show_hidden,
    )

    MATTHDSM_CCNVBENCH(
        PIPELINE_INITIALISATION.out.manifest_cfg,
        PIPELINE_INITIALISATION.out.pairs_nips,
        PIPELINE_INITIALISATION.out.pairs_puncture,
    )

    PIPELINE_COMPLETION(
        params.monochrome_logs
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */
