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
    controls_nips
    controls_blood
    controls_manifest_file

    main:

    def ch_fasta_fai = manifest_cfg.map { cfg ->
        cfg.fasta
            ? [[id: 'fasta'], file(cfg.fasta, checkIfExists: true), cfg.fasta_fai ? file(cfg.fasta_fai, checkIfExists: true) : []]
            : [[:], [], []]
    }.first()

    def ch_mappability = manifest_cfg.map { cfg ->
        cfg.mappability
            ? [[id: 'mappability'], file(cfg.mappability, checkIfExists: true)]
            : [[:], []]
    }.first()

    def ch_gc = manifest_cfg.map { cfg ->
        cfg.gc
            ? [[id: 'gc'], file(cfg.gc, checkIfExists: true), cfg.gc_index ? file(cfg.gc_index, checkIfExists: true) : []]
            : [[:], [], []]
    }.first()

    BENCHMARK(
        manifest_cfg.first(),
        pairs_nips,
        pairs_puncture,
        controls_nips,
        controls_blood,
        controls_manifest_file.first(),
        ch_fasta_fai,
        ch_mappability,
        ch_gc,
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
        params.controls_manifest,
        params.help,
        params.help_full,
        params.show_hidden,
    )

    MATTHDSM_CCNVBENCH(
        PIPELINE_INITIALISATION.out.manifest_cfg,
        PIPELINE_INITIALISATION.out.pairs_nips,
        PIPELINE_INITIALISATION.out.pairs_puncture,
        PIPELINE_INITIALISATION.out.controls_nips,
        PIPELINE_INITIALISATION.out.controls_blood,
        PIPELINE_INITIALISATION.out.controls_manifest_file,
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
