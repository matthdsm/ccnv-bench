# matthdsm/ccnv-bench: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0dev - [unreleased]

Initial release of matthdsm/ccnv-bench, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- Pure `BENCHMARK` workflow evaluating paired NIPS and puncture cohorts against pre-built `ccnv` (`.ccnv`) and `WisecondorX` (`.npz`) references via `--pairs_manifest` (`assets/schema_pairs.json`) and optional `--benchmark_manifest`
- Direct ingestion of pre-converted `.ccnv` and `WisecondorX` `.npz` files in `pairs_manifest.tsv`, running `CCNV_EXTRACT` or `WISECONDORX_CONVERT` only when pre-converted profiles are omitted
- Reference QC verdict gating (`CCNV_REF_QC`) requiring `overall_verdict` in `{"PASS", "WARN"}` before `ccnv` prediction
- Default `ghcr.io/matthdsm/ccnv:1.3.0` and `ghcr.io/centerformedicalgeneticsghent/wisecondorx:1.3.3` container configuration and `@sha256` digest pinning via `benchmark_manifest.yaml`

### `Fixed`

- Synchronised `nextflow.config` and `nextflow_schema.json` parameters and removed legacy standalone `train`/`predict` workflows and in-pipeline reference building
- Fixed `CCNV_REF_QC` module path, container image, and `ccnv 1.3.0` stage-tagged `*.ccnv.ref_qc.json` output handling
- Patched `nf-core/wisecondorx/convert` metadata and tests to match the combined `[meta, fasta, fasta_fai]` input tuple

### `Dependencies`

### `Deprecated`
