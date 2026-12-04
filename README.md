# matthdsm/ccnv-bench

[![GitHub Actions CI Status](https://github.com/matthdsm/ccnv-bench/actions/workflows/nf-test.yml/badge.svg)](https://github.com/matthdsm/ccnv-bench/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/matthdsm/ccnv-bench/actions/workflows/linting.yml/badge.svg)](https://github.com/matthdsm/ccnv-bench/actions/workflows/linting.yml)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.4-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.2)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)

## Introduction

**matthdsm/ccnv-bench** is a pure Nextflow DSL2 benchmarking pipeline evaluating paired non-invasive prenatal screening (`NIPS`) plasma and confirmatory invasive puncture samples across `ccnv` and `WisecondorX` against pre-built references.

- **Pre-converted ingestion with optional extraction:** Accepts pre-converted `5 kb` `.ccnv` (`nips_ccnv_path`, `puncture_ccnv_path`) and `WisecondorX` `.npz` (`nips_npz_path`, `puncture_npz_path`) profiles directly, running `CCNV_EXTRACT` or `WISECONDORX_CONVERT` only for samples missing a pre-converted file.
- **Pre-built reference gating:** Consumes pre-built `ccnv` (`.ccnv`) and `WisecondorX` (`.npz`) references for NIPS and puncture compartments, auditing both `ccnv` references via `CCNV_REF_QC` (`overall_verdict` in `{"PASS", "WARN"}`) before inference.
- **Blinded four-way inference:** Runs `CCNV_PREDICT` (`--mode prenatal --no-twins` for NIPS; `--mode germline --sex autosomal` for puncture) and `WISECONDORX_PREDICT` (`--bed`) across all paired samples.

## Usage

> [!NOTE]
> New Nextflow and nf-core users can follow [this setup guide](https://nf-co.re/docs/get_started/environment_setup/overview) to install and configure Nextflow.

Supply `--pairs_manifest` (matching `assets/schema_pairs.json`) and pre-built references via CLI parameters or `--benchmark_manifest`:

```bash
nextflow run matthdsm/ccnv-bench \
   -profile docker \
   --pairs_manifest pairs_manifest.tsv \
   --ccnv_nips_ref GRCh38_nips_100kb_ref.ccnv \
   --ccnv_punc_ref GRCh38_germline_100kb_ref.ccnv \
   --wcx_nips_ref GRCh38_nips_100kb_ref.npz \
   --wcx_punc_ref GRCh38_germline_100kb_ref.npz \
   --fasta GRCh38-hs38d1.fa \
   --outdir results_benchmark
```

Optional overrides include `--benchmark_manifest`, `--fasta_fai`, `--wcx_zscore`, `--wcx_plot`, `--ccnv_container`, and `--wcx_container`. `--fasta` is required only when CRAM inputs require extraction or conversion.

> [!IMPORTANT]
> Default containers are `ghcr.io/matthdsm/ccnv:1.3.0` and `ghcr.io/centerformedicalgeneticsghent/wisecondorx:1.3.3` (overridden or `@sha256`-pinned via `containers.*` in `benchmark_manifest.yaml`).

### Output layout

Intermediate extracted sample files (`.npz` and sample `.ccnv`) are not published:

- `ref_qc/ccnv/<tissue>/` — `CCNV_REF_QC` audit JSON for supplied NIPS and puncture `ccnv` references.
- `predictions/<tissue>/<tool>/<sample_id>/` — Per-sample predictions (`<tissue>` in `nips`/`puncture`, `<tool>` in `ccnv`/`wisecondorx`).

## Credits

Matthias De Smet wrote `matthdsm/ccnv-bench`.

## Contributions and Support

To contribute to this pipeline, open an issue or pull request on GitHub.

## Citations

This pipeline uses code and infrastructure maintained by the [nf-core](https://nf-co.re) community under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
