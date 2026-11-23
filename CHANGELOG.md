# matthdsm/ccnv-bench: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0dev - [unreleased]

Initial release of matthdsm/ccnv-bench, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- NIPS `train` and `predict` pipeline workflows across `WisecondorX`, `PREFACE`, and `ccnv`
- Parameter and BAM/CRAM samplesheet validation (`assets/schema_input.json` and `nextflow_schema.json`) with optional fetal `sex` in `train` mode
- Local `PREFACE_TRAIN` and `PREFACE_PREDICT` modules with metadata (`meta.yml`) and full diagnostic output emission
- Patch for `nf-core/wisecondorx/newref` to emit optional `*_qc.json` reference QC reports
- Separate output publishing under `<outdir>/reference/<tool>/` for `train` and `<outdir>/<sample>/<tool>/` for `predict`

### `Fixed`

- Synchronised `nextflow.config` and `nextflow_schema.json` parameters and removed stale FASTQ boilerplate in `PIPELINE_INITIALISATION`
- Fixed `PREFACE_TRAIN` and `PREFACE_PREDICT` CLI flags (`--reference`, `--cpus`, `--device cpu`) and bash line continuations
- Patched `nf-core/wisecondorx/convert` metadata and tests to match the combined `[meta, fasta, fasta_fai]` input tuple
- Fixed channel arities, deterministic cohort sorting, and `WISECONDORX_CONVERT` thread limiting (`--threads ${task.cpus}`)

### `Dependencies`

### `Deprecated`
