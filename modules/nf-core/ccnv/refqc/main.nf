process CCNV_REF_QC {
    tag "$meta.id"
    label 'process_single'

    container "https://ghcr.io/centerformedicalgeneticsghent/wisecondorx:1.3.3"

    input:
    tuple val(meta), path(reference_ccnv)

    output:
    tuple val(meta), path(reference_ccnv), emit: ccnv
    tuple val(meta), path("*_qc.json"), emit: qc_json
    tuple val("${task.process}"), val('ccnv'), eval("ccnv --version 2>&1 | sed 's/ccnv //'"), topic: versions, emit: versions_ccnv

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def allowed = (task.ext.allowed_verdicts ?: ['PASS', 'WARN']) as List
    """
    ccnv ref-qc \\
        ${reference_ccnv} \\
        --prefix ${prefix} \\
        ${args}

    python3 - "${prefix}_qc.json" ${allowed.join(' ')} <<'PY'
import json
import sys

qc_path = sys.argv[1]
allowed = set(sys.argv[2:])
with open(qc_path, encoding="utf-8") as handle:
    qc_data = json.load(handle)

verdict = qc_data.get("overall_verdict")
if verdict not in allowed:
    sys.stderr.write(
        f"CCNV_REF_QC failed gate for {qc_path}: overall_verdict={verdict!r} not in {sorted(allowed)}\\n"
    )
    sys.exit(1)
PY
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf '{"overall_verdict": "PASS"}\n' > ${prefix}_qc.json
    """
}
