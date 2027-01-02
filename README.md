# magic/scrnaseq

## Introduction

**magic/scrnaseq** is the single-cell and single-nucleus RNA-seq pipeline of the Molecular and
Genomics Informatics Core (MaGIC) (Nextflow DSL2, built on nf-core components and the MaGIC
module library). It takes 10x Genomics data (3' and 5' gene expression, Flex, cell surface
protein, cell hashing, T- and B-cell receptor V(D)J) and Parse Biosciences data, from reads or
from matrices quantified elsewhere, to annotated, integrated cells and reports.

> [!IMPORTANT]
> **Under construction.** This version (0.1.0dev) takes 10x gene expression from reads (Cell
> Ranger 11, or STARsolo with `--aligner starsolo`) or from delivered matrices to samples with a
> QC decision for every cell: reference preparation, read QC (FastQC), contaminant screen
> (Kraken2, Bracken, Krona), counting, ambient-RNA removal, doublet calling and cell QC, with
> the `qc_doublets` bundle, a report of two pages and the MultiQC report. Integration, annotation and the steps after them do
> not exist yet. Flex, Parse, surface-protein, hashtag and V(D)J libraries, pools and a sample on
> several captures are not supported in this version: a run that has one stops at start-up. The
> parameters, the input tables and their rules are complete and documented below and in
> [docs/usage.md](docs/usage.md).

## Three ways in

Give exactly one of these; the run stops at start-up otherwise.

| Entry | Parameter | What it holds |
|---|---|---|
| Reads | `--input` | a samplesheet of FASTQ files, one row per lane of a library ([`assets/schema_input.json`](assets/schema_input.json)) |
| Matrices | `--input_matrices` | a table of count matrices quantified elsewhere: 10x `.h5`, 10x or GEO MTX folders, Parse `DGE_filtered` folders, `.h5ad` files or count tables ([`assets/schema_matrices.json`](assets/schema_matrices.json)) |
| A checkpoint | `--input_h5ad` | one AnnData file of cells that passed QC or were integrated, optionally with `--input_vdj_h5mu` and `--input_prot_h5ad` |

Optional tables: `--sample_map` splits capture pools into biological samples
([`assets/schema_sample_map.json`](assets/schema_sample_map.json)), `--metadata` and `--contrasts`
describe the design ([`assets/schema_metadata.json`](assets/schema_metadata.json),
[`assets/schema_contrasts.json`](assets/schema_contrasts.json)), `--subsets` names cell subsets to
analyse again ([`assets/schema_subsets.json`](assets/schema_subsets.json)).

## The samplesheet (`--input`)

Columns: `sample`, `fastq_1`, `fastq_2` (required), `modality`, `chemistry`, `feature_ref`,
`capture` (optional; a table without them is valid).

```csv
sample,fastq_1,fastq_2,modality,chemistry
PRJ042_S01_gex,fastq/PRJ042_S01_gex_S1_L001_R1_001.fastq.gz,fastq/PRJ042_S01_gex_S1_L001_R2_001.fastq.gz,auto,10x_5p
PRJ042_S01_gex,fastq/PRJ042_S01_gex_S1_L002_R1_001.fastq.gz,fastq/PRJ042_S01_gex_S1_L002_R2_001.fastq.gz,auto,10x_5p
PRJ042_S01_vdjt,fastq/PRJ042_S01_vdjt_S2_L001_R1_001.fastq.gz,fastq/PRJ042_S01_vdjt_S2_L001_R2_001.fastq.gz,auto,auto
```

The rules, applied in this order before any other check:

1. **Modality.** With `auto` (the default), a sample name ending in `_gex`, `_csp`, `_hto`,
   `_vdjt` or `_vdjb` sets the modality (`gex`, `csp`, `hto`, `vdj_t`, `vdj_b`); a name without
   one is `parse_wt` when its chemistry is a Parse value or the run uses split-pipe, and `gex`
   otherwise. Endings are matched exactly and in lowercase: `_GEX` is not an ending. A
   modality written in the table wins over the ending; a written `gex`, `csp`, `hto`, `vdj_t`
   or `vdj_b` beside a Parse chemistry stops the run.
2. **Sample ID.** The ending of the library's modality is removed: `PRJ042_S01_gex` and
   `PRJ042_S01_vdjt` above are two libraries of the sample `PRJ042_S01`. A name ending in the
   ending of another modality (`PRJ042_S03_csp` written as `gex`) stops the run.
3. **Chemistry.** `auto` (the default) means 10x Flex when `--flex_probe_set` or
   `--custom_probes_csv` is given, and is otherwise detected by Cell Ranger. Parse libraries
   need `parse_v1` to `parse_v4`, and a Parse run from FASTQ files needs `--parse_kit`. STARsolo
   needs a versioned 10x value (`10x_3p_v2`, `10x_3p_v3`, `10x_3p_v4`, `10x_5p_v2`,
   `10x_5p_v3`). A V(D)J library beside a gene-expression library of the same sample written
   with a 3' chemistry stops the run: Cell Ranger runs V(D)J only with 5' or Flex.
4. **Lanes.** Rows with the same sample, modality and capture are the lanes of one library; they
   must agree in `chemistry` and `feature_ref`. No FASTQ file may appear twice.
5. **Captures.** One capture per sample, unless the `capture` column names several: the capture
   ID is then `<sample>__<capture>`, at most 64 characters. With `--sample_map`, `sample` names
   the pool.

IDs match `^[A-Za-z0-9_.-]{1,64}$` and never contain `__`, which joins IDs. `fastq_1` and
`fastq_2` are read 1 and read 2 as delivered: for 10x, read 1 holds the barcode and UMI and read
2 the cDNA; for Parse it is the other way round. A `feature_ref` cell is allowed only on `csp`
and `hto` rows; `--feature_ref` sets the feature reference of the whole run for those rows.

The full rules, the matrix table, the sample map and the design tables are in
[docs/usage.md](docs/usage.md).

## Quick start

```bash
nextflow run MaGIC-Analytics/MaGIC-scRNAseq \
   -profile <docker/apptainer/.../institute> \
   --input samplesheet.csv \
   --genome <key of the site configuration> \
   --species human \
   --outdir <OUTDIR>
```

The species has no default: it comes from `--species`, else from the `--genome` entry, and a
run without either stops at start-up. It sets the gene-name patterns of mitochondrial and other
genes and the cell-cycle genes, so a wrong default would give wrong QC.

References, annotation atlases and STARsolo whitelists of a site are defined in its private
configuration and loaded with `-c`; an explicit parameter (`--fasta`, `--gtf`,
`--cellranger_index`, ...) wins over the `--genome` entry.

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

## Outputs

`secondary/<analysis_id>.qc_doublets/` (tables, figures, a notebook checkpoint and a manifest of the
cell QC and the doublet calls), `secondary/report/index.html` (the report; its notebooks are in
`secondary/notebooks/`; neither with `--skip_report`), `primary/web_summaries/` (Cell Ranger runs), `krona/`, `multiqc/`
and `pipeline_info/`, with the run summary `magic_summary.json` (see [docs/output.md](docs/output.md)).

## Tests

```bash
nf-test test --profile +docker --ci
```

The test profile (`-profile test`) uses a tiny set of real 10x 3' v3 reads from
[MaGIC-TestData](https://github.com/MaGIC-Analytics/MaGIC-TestData) (`scrnaseq/pbmc_tiny/`): two
samples of 200 cells, aligned with STARsolo against a mini genome and taken to the QC bundle on the
CPU in about a minute. The tests that need the local Cell Ranger image and a GPU
(`tests/workstation.nf.test`) run only with `MAGIC_VENDOR_TESTS=1` and `--profile +docker,gpu`. `MAGIC_TESTDATA_BASE` points at a
checkout of that repository. The fixture tables hold paths relative to their own folder, which
are resolved against the launch folder: the tests pass copies with resolved paths, and a plain
`-profile test` run passes start-up when launched from a folder where `fastq/` resolves (see [docs/usage.md](docs/usage.md#running-the-tests)).

## Credits

magic/scrnaseq is written by the Molecular and Genomics Informatics Core (MaGIC).

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

## Citations

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
