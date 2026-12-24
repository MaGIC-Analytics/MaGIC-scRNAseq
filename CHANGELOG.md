# magic/scrnaseq: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v0.1.0dev - [unreleased]

Initial version of magic/scrnaseq, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- Every parameter of the pipeline, typed in `main.nf`, with its default in `nextflow.config` and
  its description in `nextflow_schema.json`.
- Six input schemas: `--input`, `--input_matrices`, `--sample_map`, `--metadata`, `--contrasts`,
  `--subsets`.
- Normalisation of the samplesheet (modality from the name ending, sample ID, chemistry, lanes,
  captures) and the start-up checks, reported in one message before any task.
- The workflow skeleton with the three entry modes, `DEMUX_OR_MERGE_SAMPLES` as a placeholder,
  and MultiQC; a test profile on placeholder inputs; CI with lint and nf-test in four shards.

### `Fixed`

### `Dependencies`

### `Deprecated`
