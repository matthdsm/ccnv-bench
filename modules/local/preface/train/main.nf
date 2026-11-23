process PREFACE_TRAIN {
    tag "$meta.id"
    label 'process_high'

    container 'quay.io/cmgg/preface:latest'

    input:
        tuple val(meta), path(samplesheet), path(reads), path(reads_index)
        tuple val(meta2), path(fasta), path(fasta_index)

    output:
    tuple val(meta), path("*.onnx"), emit: preface_model
    
    tuple val("${task.process}"), val('preface'), eval("preface --version"), topic: versions, emit: versions_preface

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def fasta_arg = fasta ? "--fasta $fasta" : ""
    
    """
    preface train all\
        --samplesheet $samplesheet \
        --prefix $prefix \
        $fasta_arg \
        $args
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    
    """
    echo $args
    touch ${prefix}.onnx
    
    """
}
