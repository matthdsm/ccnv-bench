process PREFACE_PREDICT {
    tag "${meta.id}"
    label 'process_medium'

    container 'quay.io/cmgg/preface:0.2.0'

    input:
    tuple val(meta), path(reads), path(reads_index)
    tuple val(meta2), path(preface_onnx)
    tuple val(meta3), path(fasta), path(fasta_index)

    output:
    tuple val(meta), path("*.json"), emit: predict_json
    tuple val("${task.process}"), val('preface'), eval("preface --version"), topic: versions, emit: versions_preface

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def reference_arg = fasta ? "--reference ${fasta}" : ""

    """
    preface predict \\
        --infile ${reads} \\
        --model ${preface_onnx} \\
        --prefix ${prefix} \\
        --device cpu \\
        ${reference_arg} \\
        ${args}
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    echo ${args}
    touch ${prefix}.json
    """
}
