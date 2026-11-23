process PREFACE_PREDICT {
    tag "$meta.id"
    label 'process_medium'

    container 'quay.io/cmgg/preface:latest'

    input:
        tuple val(meta), path(reads), path(reads_index), path(preface_onnx)
        tuple val(meta2), path(fasta), path(fasta_index)

    output:
    tuple val(meta), path("*.json"), emit: predict_json
    
    tuple val("${task.process}"), val('preface'), eval("preface --version"), topic: versions, emit: versions_preface

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def fasta_arg = fasta ? "--fasta $fasta" : ""
    
    """
    preface predict \
        --infile $reads \
        --model $preface_onnx \
        --prefix $prefix \
        $fasta_arg \
        $args
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    
    """
    echo $args
    touch ${prefix}.json
    
    """
}
