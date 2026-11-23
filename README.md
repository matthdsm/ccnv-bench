# matthdsm/ccnv-bench

[![GitHub Actions CI Status](https://github.com/matthdsm/ccnv-bench/actions/workflows/nf-test.yml/badge.svg)](https://github.com/matthdsm/ccnv-bench/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/matthdsm/ccnv-bench/actions/workflows/linting.yml/badge.svg)](https://github.com/matthdsm/ccnv-bench/actions/workflows/linting.yml)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.4-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.2)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)

## Introduction

**matthdsm/ccnv-bench** is a Nextflow pipeline for non-invasive prenatal screening (NIPS) benchmarking across `WisecondorX`, `PREFACE`, and `ccnv`. The pipeline supports two modes: `train` builds cohort reference models, and `predict` runs per-sample CNV, fetal sex, and fetal fraction inference.

- In `train` mode, the pipeline converts input alignments with `WisecondorX` (`convert`) and `ccnv` (`extract`), then builds a 100 kb `WisecondorX` NIPT reference (`--nipt --binsize 100000`), a native prenatal `ccnv` reference (`--mode prenatal`), and a unified `PREFACE` ONNX model (`--binsize 100000 --ffy-binsize 5000`).
- In `predict` mode, the pipeline extracts per-sample `.npz` and `.ccnv` profiles first, then runs `WisecondorX`, `PREFACE`, and prenatal `ccnv` inference using pre-trained models.

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/get_started/environment_setup/overview) on how to set-up Nextflow.

Prepare a JSON, YAML, CSV, or TSV samplesheet matching `assets/schema_input.json`. An example JSON samplesheet (`assets/samplesheet.json`) looks like this:

```json
[
  {
    "sample": "SAMPLE_01",
    "reads": "/path/to/SAMPLE_01.cram",
    "reads_index": "/path/to/SAMPLE_01.cram.crai",
    "sex": "M"
  },
  {
    "sample": "SAMPLE_02",
    "reads": "/path/to/SAMPLE_02.cram",
    "reads_index": "/path/to/SAMPLE_02.cram.crai"
  }
]
```

The `sex` column records optional fetal sex (`M` or `F`). It applies only in `train` mode and is ignored in `predict` mode. All alignment files must use unique sample identifiers, and in `train` mode must use unique filenames to avoid staging collisions in `PREFACE`.

Run `train` mode to build cohort references and models (supplying `--fasta` for CRAM inputs, which also acts as the default `--gc` track for `ccnv` unless `--gc` is provided):

```bash
nextflow run matthdsm/ccnv-bench \
   -profile docker \
   --mode train \
   --input samplesheet.json \
   --fasta genome.fa \
   --mappability mappability.bw \
   --outdir results_train
```

Run `predict` mode using trained models from each tool:

```bash
nextflow run matthdsm/ccnv-bench \
   -profile docker \
   --mode predict \
   --input samplesheet.json \
   --fasta genome.fa \
   --wcx_model results_train/reference/wisecondorx/wisecondorx_reference.npz \
   --ccnv_model results_train/reference/ccnv/ccnv_reference.ccnv \
   --preface_model results_train/reference/preface/preface_model.onnx \
   --outdir results_predict
```

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

> [!IMPORTANT]
> Only Docker (`-profile docker`) is supported. Combine `-profile docker,emulate_amd64` on Apple Silicon hosts for `quay.io/cmgg/preface:0.2.0`.

### Output layout

Intermediate extracted files (`.npz` from `WISECONDORX_CONVERT` and `.ccnv` from `CCNV_EXTRACT`) are omitted from the published output directory.

- Train outputs publish under `<outdir>/reference/<tool>/` (`wisecondorx`, `ccnv`, and `preface`).
- Predict outputs publish under `<outdir>/<sample>/<tool>/` (`wisecondorx`, `ccnv`, and `preface`).

## Credits

matthdsm/ccnv-bench was originally written by Matthias De Smet.

## Contributions and Support

If you would like to contribute to this pipeline, please open an issue or pull request on GitHub.

## Citations

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
