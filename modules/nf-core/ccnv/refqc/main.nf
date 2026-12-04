process CCNV_REF_QC {
    tag "$meta.id"
    label 'process_single'

    container "ghcr.io/matthdsm/ccnv:1.3.0"

    input:
    tuple val(meta), path(reference_ccnv)

    output:
    tuple val(meta), path("*_qc.json"), emit: qc_json
    tuple val("${task.process}"), val('ccnv'), eval("ccnv --version 2>&1 | sed 's/ccnv //'"), topic: versions, emit: versions_ccnv

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    ccnv ref-qc \\
        ${reference_ccnv} \\
        --prefix ${prefix} \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf '{"overall_verdict": "PASS"}\n' > ${prefix}.ccnv.ref_qc.json
    """
}
