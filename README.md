# matthdsm/ccnv-bench

[![GitHub Actions CI Status](https://github.com/matthdsm/ccnv-bench/actions/workflows/nf-test.yml/badge.svg)](https://github.com/matthdsm/ccnv-bench/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/matthdsm/ccnv-bench/actions/workflows/linting.yml/badge.svg)](https://github.com/matthdsm/ccnv-bench/actions/workflows/linting.yml)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.4-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.2)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)

## Introduction

**matthdsm/ccnv-bench** is a manifest-driven Nextflow DSL2 pipeline running the four-way paired non-invasive prenatal screening (`NIPS`) and confirmatory puncture benchmark across `WisecondorX` and `ccnv`.

- **Single-pass extraction & pre-converted ingestion:** Extracts `5 kb` `.ccnv` profiles (`CCNV_EXTRACT_5KB`) and `WisecondorX` `.npz` profiles (`WISECONDORX_CONVERT`) once per unique alignment across clinical pairs and non-quarantined controls, or reads pre-converted `.ccnv` and `.npz` files directly without requiring `BAM`/`CRAM` inputs. Both `pairs_manifest.tsv` (`nips_ccnv_path`, `nips_npz_path`, `puncture_ccnv_path`, `puncture_npz_path`, plus optional `nips_arm2_ccnv_path` / `puncture_arm2_ccnv_path` when `B_WX % 5000 != 0`) and `controls_manifest.tsv` (`ccnv_path`, `npz_path`, plus optional `arm2_ccnv_path` when `B_WX % 5000 != 0`) accept alignments, pre-converted profiles, or a mix per sample and tool.
- **Pre-CV sex inference and stratified CV:** `ASSIGN_CV_FOLDS` excludes `quarantined` controls, infers missing control sex from clean `5 kb` `chrY`/autosomal depth ratios, checks `GRCh38` contig equality, and produces deterministic `5`-fold (`5fold`) or `80/20` (`holdout_80_20`) sex-stratified splits (or `none` for full-cohort references only).
- **Dual-arm references with QC gating:** Builds full (`100%`) and CV-fold references across `WisecondorX` (`WISECONDORX_NEWREF`) and dual-arm `ccnv` (`Arm 1` `5 kb` vs. `Arm 2` matched `B_WX`; gated via `CCNV_REF_QC` checking `overall_verdict` in `{"PASS", "WARN"}`).
- **Blinded inference:** Evaluates Stratum 1/2 pairs against full references and held-out CV controls against fold references, keeping `ccnv` germline punctures scoped to autosomes, focal sex-chromosome structural variants, and binary sex.

## Usage

> [!NOTE]
> New Nextflow and nf-core users can follow [this setup guide](https://nf-co.re/docs/get_started/environment_setup/overview) to install and configure Nextflow.

Supply the three manifests defined by `benchmark_manifest_template.yaml`, `assets/schema_pairs.json`, and `assets/schema_controls.json`:

```bash
nextflow run matthdsm/ccnv-bench \
   -profile docker \
   --benchmark_manifest benchmark_manifest.yaml \
   --pairs_manifest pairs_manifest.tsv \
   --controls_manifest controls_manifest.tsv \
   --outdir results_benchmark
```

Optional overrides include `--cv_mode <5fold|holdout_80_20|none>`, `--wx_nips_binsize`, `--wx_punc_binsize`, `--fasta`, `--mappability`, `--gc`, `--wcx_plot`, `--ccnv_container`, and `--wcx_container`.

> [!WARNING]
> Pass pipeline parameters on the CLI or via Nextflow `-params-file`. Custom config files passed with `-c` configure execution settings _**except parameters**_; see [Nextflow parameter file docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

> [!IMPORTANT]
> `ccnv` processes default to `ghcr.io/matthdsm/ccnv:latest` (overridden or `@sha256`-pinned via `containers.*` in `benchmark_manifest.yaml`).

### Output layout

Intermediate extracted sample files (`.npz` and sample `.ccnv`) are not published:

- `metadata/` — `cv_folds_<cohort>.tsv` and `control_sex_<cohort>.tsv`.
- `reference/<tissue>/<split>/[<arm>/]<tool>/` — Built references and `*_qc.json` (`<tissue>` in `nips`/`puncture`, `<split>` in `full`/`fold_1..5`/`holdout_80_20`, `<arm>` in `arm1`/`arm2` for `ccnv`).
- `predictions/<role>/<tissue>/<split>/[<arm>/]<tool>/<sample_id>/` — Per-sample predictions (`<role>` in `pair`/`control_cv`), preventing filename collisions across arms and folds.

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
