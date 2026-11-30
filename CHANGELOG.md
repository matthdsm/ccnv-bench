# matthdsm/ccnv-bench: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0dev - [unreleased]

Initial release of matthdsm/ccnv-bench, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- Manifest-driven `BENCHMARK` workflow accepting `--benchmark_manifest`, `--pairs_manifest` (`assets/schema_pairs.json`), and `--controls_manifest` (`assets/schema_controls.json`)
- Direct ingestion of pre-converted `.ccnv` (`5 kb` plus optional Arm 2 `B_WX` `*_arm2_ccnv_path` / `arm2_ccnv_path`) and `WisecondorX` `.npz` files across both `pairs_manifest.tsv` and `controls_manifest.tsv`, bypassing alignment extraction per sample and tool when provided
- Dual-arm reference building and inference (`Arm 1` `5 kb` vs. `Arm 2` matched `B_WX`, reusing single-pass `5 kb` `.ccnv` extractions or extracting directly when non-divisible by `5,000 bp`)
- Pre-CV sex inference and stratified `5fold` / `holdout_80_20` / `none` splitting (`ASSIGN_CV_FOLDS` + `bin/assign_cv_folds.py`)
- Reference QC verdict gating (`CCNV_REF_QC`) requiring `overall_verdict` in `{"PASS", "WARN"}` before prediction
- Default `ghcr.io/matthdsm/ccnv:latest` container configuration and freeze-time `@sha256` digest pinning support via `benchmark_manifest.yaml`
- NIPS `train` and `predict` pipeline workflows across `WisecondorX` and `ccnv`
- Parameter and BAM/CRAM samplesheet validation (`assets/schema_input.json` and `nextflow_schema.json`) with optional fetal `sex` in `train` mode
- Patch for `nf-core/wisecondorx/newref` to emit optional `*_qc.json` reference QC reports
- Separate output publishing under `<outdir>/reference/<tool>/` for `train` and `<outdir>/<sample>/<tool>/` for `predict`

### `Fixed`

- Synchronised `nextflow.config` and `nextflow_schema.json` parameters and removed stale FASTQ boilerplate in `PIPELINE_INITIALISATION`
- Patched `nf-core/wisecondorx/convert` metadata and tests to match the combined `[meta, fasta, fasta_fai]` input tuple
- Fixed channel arities, deterministic cohort sorting, and `WISECONDORX_CONVERT` thread limiting (`--threads ${task.cpus}`)

### `Dependencies`

### `Deprecated`
