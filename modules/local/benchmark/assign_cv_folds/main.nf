process ASSIGN_CV_FOLDS {
    tag "${meta.cohort}"
    label 'process_low'

    container "${task.ext.container ?: 'ghcr.io/matthdsm/ccnv:latest'}"

    input:
    tuple val(meta), path(controls_manifest), path(ccnv_files)

    output:
    tuple val(meta), path("cv_folds_${meta.cohort}.tsv"), emit: cv_folds
    tuple val(meta), path("control_sex_${meta.cohort}.tsv"), emit: control_sex
    tuple val("${task.process}"), val('ccnv'), eval("ccnv --version 2>&1 | sed 's/ccnv //'"), topic: versions, emit: versions_ccnv

    script:
    def args = task.ext.args ?: ''
    """
    assign_cv_folds.py \\
        --controls-manifest ${controls_manifest} \\
        --cohort ${meta.cohort} \\
        --ccnv-dir . \\
        --outdir . \\
        ${args}
    """

    stub:
    """
    printf "control_id\tcohort\tinferred_cv_sex\tfold\trole\n" > cv_folds_${meta.cohort}.tsv
    printf "control_id\tdonor_id\tcohort\tinferred_cv_sex\ty_auto_ratio\tsex_source\n" > control_sex_${meta.cohort}.tsv
    """
}
