process PREFACE_TRAIN {
    tag "${meta.id}"
    label 'process_high'

    container 'quay.io/cmgg/preface:0.2.0'

    input:
    tuple val(meta), path(samplesheet), path(reads), path(reads_index)
    tuple val(meta2), path(fasta), path(fasta_index)

    output:
    tuple val(meta), path("*.onnx"), emit: preface_model
    tuple val(meta), path("*.samplesheet.{yaml,yml,json}"), emit: samplesheet, optional: true
    tuple val(meta), path("*.training_statistics.txt"), emit: training_stats, optional: true
    tuple val(meta), path("*.ffy_statistics.txt"), emit: ffy_stats, optional: true
    tuple val(meta), path("*.overall_performance.png"), emit: overall_plot, optional: true
    tuple val(meta), path("*.FFX.png"), emit: ffx_plot, optional: true
    tuple val(meta), path("*.training_repeats"), emit: training_repeats, optional: true
    tuple val("${task.process}"), val('preface'), eval("preface --version"), topic: versions, emit: versions_preface

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def reference_arg = fasta ? "--reference ${fasta}" : ""

    """
    preface train all \\
        --samplesheet ${samplesheet} \\
        --prefix ${prefix} \\
        --cpus ${task.cpus} \\
        --device cpu \\
        ${reference_arg} \\
        ${args}
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    echo ${args}

    touch ${prefix}.onnx
    touch ${prefix}.samplesheet.json
    touch ${prefix}.training_statistics.txt
    touch ${prefix}.overall_performance.png
    touch ${prefix}.FFX.png
    mkdir -p ${prefix}.training_repeats
    """
}
