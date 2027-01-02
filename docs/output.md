# magic/scrnaseq: Output

## Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report, which summarizes results at the end of the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

This version (0.1.0dev) ends after the quality control of each sample: a run from reads or matrices
writes the QC bundle and, unless `--skip_report` is given, the report and its notebooks to `secondary/`, `multiqc/` and `pipeline_info/`; a run from FASTQ files with
the contaminant screen also `krona/`, and one with Cell Ranger `primary/web_summaries/`. Nothing
else is published unless a `--save_*` option asks for it: `--save_reference` publishes the reference
a run from FASTQ files prepares, `--save_qc_files` the FastQC, Kraken2 and Bracken files,
`--save_align_intermeds` the aligner's matrices and `--save_bam` its BAM files. The per-sample objects
are not published.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- [Reference](#reference) - The reference a run from FASTQ files prepares (with `--save_reference`)
- [Read QC](#read-qc) - FastQC on every library of a run from FASTQ files (with `--save_qc_files`)
- [Contaminant screen](#contaminant-screen) - Kraken2, Bracken and Krona on the cDNA read of each gene-expression library
- [STARsolo](#starsolo) - Matrices and BAM files of captures aligned with STARsolo (with `--save_align_intermeds` and `--save_bam`)
- [Cell Ranger](#cell-ranger) - Web summaries of captures aligned with Cell Ranger, and its matrices and BAM files (with `--save_align_intermeds` and `--save_bam`)
- [Cell QC and doublets](#cell-qc-and-doublets) - The bundle of the quality control and the doublet calls of all samples
- [Report and notebooks](#report-and-notebooks) - The pages of the results, and the notebooks they are made from
- [MultiQC](#multiqc) - Aggregate report describing results and QC from the whole pipeline
- [Pipeline information](#pipeline-information) - Report metrics generated during the workflow execution

### Reference

<details markdown="1">
<summary>Output files</summary>

- `reference/` (only with `--save_reference`)
  - `genome.gtf_filter.tsv`: per gene type, the genes and transcripts the filter kept and
    removed.
  - `genome.fa`, `genome.gtf`: the genome FASTA and the one final GTF (filtered unless
    `--skip_gtf_filter`, with the `--extra_fasta` records and their GTF records); written when an
    index is built or extra records are given.
  - `genome.notes.txt`: GTF attributes filled in and genes generated for extra records (also
    in the run's log).
  - `genes.tsv`: one row per gene of the final GTF: `gene_id_versioned`, `gene_id` (without
    version), `gene_symbol` (`gene_name`, else `gene_id`), `gene_type`, `chromosome`, `start`,
    `end`, `strand`, `is_exogenous`.
  - `genes_summary.json`: the number of genes, of exogenous features, of genes without
    `gene_name` and of gene symbols that several genes share.
  - `genes_notes.txt`: notes of the comparison of a given STAR index with the gene table, each
    starting with `info:` (genes left out of the table) or `warning:` (also in the run's log).
  - `exogenous_features.txt`: the exogenous feature IDs (added genes and `--exogenous_features`),
    without version, one per line.
  - `star/`: the STAR index, when one was built.
  - `cellranger/`: the Cell Ranger reference, when one was built.

</details>

The files can be registered as a reference of the site, so that later runs use the built
index.

### Read QC

<details markdown="1">
<summary>Output files</summary>

- `fastqc/` (only with `--save_qc_files`)
  - `<library>_lane<k>_R<r>_fastqc.html`, `<library>_lane<k>_R<r>_fastqc.zip`: the FastQC report
    of read `r` of lane `k` of a library. `<library>` is `<capture_id>_<modality>` (for example
    `PRJ042_S01_gex` beside `PRJ042_S01_csp`); lanes are numbered in their order in `--input`.

</details>

[FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) runs on every library of a
run from FASTQ files, one task per library on all its lane files and both reads. The reads are
not trimmed (the barcode read has a fixed layout) and are read where they are: lanes are never
concatenated or copied. In MultiQC the two reads of a lane fold under one row,
`<library>_lane<k>`.

### Contaminant screen

<details markdown="1">
<summary>Output files</summary>

- `krona/` (runs from FASTQ files, unless `--skip_kraken`)
  - `<library>.krona.html`: interactive Krona plot of the Kraken2 classification of a library's
    screened reads.
  - `kraken2_krona.html`: the same for all screened libraries in one file.
- `kraken2/` (only with `--save_qc_files`)
  - `<library>.kraken2.report.txt`: Kraken2 report.
- `bracken/` (only with `--save_qc_files`, for libraries where Bracken ran)
  - `<library>.tsv`: Bracken abundance table at `--bracken_level`.
  - `<library>.kraken2.report_bracken.txt`: Bracken's re-estimate in the Kraken2 report format.

</details>

Each gene-expression library (`gex`, `parse_wt`) is screened on its cDNA read: read 2 of 10x
libraries, read 1 of Parse libraries. Surface-protein, hashtag and V(D)J libraries are not
screened. One random subsample of `--kraken_subsample_n` reads (seeded with `--seed`) is drawn
from all lanes of the library together, without a pooled copy of the library: every read of the
library has the same chance to be drawn, whichever lane it is in. A library with fewer reads is
screened whole; a library without reads is not given to Kraken2 and is listed with 0 reads
screened. [Kraken2](https://github.com/DerrickWood/kraken2) classifies the subsample, and
[Bracken](https://github.com/jenniferlu717/Bracken) re-estimates the abundance at
`--bracken_level` where at least one taxon at that rank has 10 reads.

In MultiQC, the "Kraken screening, share of the library" table gives per library its sample,
lanes, reads screened, % classified and % unclassified, the reads of the cDNA read over all
lanes (the screened pool and the library), and the top five taxa with their reads, % of the
screened reads and % of the library (equal here, as the reads are not trimmed). Every
percentage is a share of the screened reads. The General Statistics table shows the top taxon
and its share.

### STARsolo

<details markdown="1">
<summary>Output files</summary>

- `align_matrices/` (only with `--save_align_intermeds`)
  - `<capture_id>.Solo.out/<feature>/raw/`, `<capture_id>.Solo.out/<feature>/filtered/`: the
    matrices of all barcodes of the whitelist and of the called cells, for the features
    `GeneFull_Ex50pAS` (exonic and intronic reads: the count matrix), `Gene` (exonic reads) and
    `Velocyto`. Each folder holds `barcodes.tsv.gz`, `features.tsv.gz` and `matrix.mtx.gz`
    (`Velocyto`: `spliced.mtx.gz`, `unspliced.mtx.gz` and `ambiguous.mtx.gz`). `filtered/` is
    missing when no cell was called.
  - `<capture_id>.Solo.out/<feature>/Summary.csv`, `Features.stats`, `UMIperCellSorted.txt`,
    `<capture_id>.Solo.out/Barcodes.stats`: STARsolo's figures.
- `alignments/` (only with `--save_bam`)
  - `<capture_id>.Aligned.sortedByCoord.out.bam`: the aligned reads, sorted by position, with
    the barcode and UMI as read (`CR`, `UR`) and corrected (`CB`, `UB`) and the gene (`GX`,
    `GN`). Unmapped reads are not in it, and no index is written.

</details>

[STARsolo](https://github.com/alexdobin/STAR/blob/2.7.11b/docs/STARsolo.md) aligns the
gene-expression library of each capture, corrects barcodes against the whitelist of its
chemistry, counts UMIs per gene and calls the cells (`EmptyDrops_CR`), all lanes together. The
cells of a capture are the barcodes of `GeneFull_Ex50pAS/filtered/`: STARsolo calls cells for
each feature on its own, so the other `filtered/` folders can hold other barcodes. Without
`--save_bam` no BAM is written at all. In MultiQC, STAR's section and the General Statistics
table show the mapped reads per capture.

### Cell Ranger

<details markdown="1">
<summary>Output files</summary>

- `primary/web_summaries/`
  - `<capture_id>.html`: Cell Ranger's own web summary of the capture.
- `align_matrices/` (only with `--save_align_intermeds`)
  - `<capture_id>.raw_feature_bc_matrix.h5`, `<capture_id>.filtered_feature_bc_matrix.h5`: the
    matrices of all barcodes and of the called cells.
- `alignments/` (only with `--save_bam`)
  - `<capture_id>.bam`, `<capture_id>.bam.bai`: the aligned reads and their index.

</details>

`cellranger count` aligns, counts and calls the cells of each capture that uses Cell Ranger. Its main
figures are a table in MultiQC.

### Cell QC and doublets

<details markdown="1">
<summary>Output files</summary>

- `secondary/<analysis_id>.qc_doublets/`
  - `manifest.json`: the status of the bundle, its options, the list of its files and the warnings
    of every step, each with the capture or sample it is about
    (`<code>:<capture or sample>[:<detail>]`).
  - `tables/<analysis_id>.<kind>.tsv`: `samples`, `attrition`, `thresholds`, `medians`,
    `metric_quantiles`, `clusters`, `markers` and `dropped_samples` per sample; `ambient`,
    `doublets`, `captures` and `capture_metrics` per capture.
  - `plots/<analysis_id>.<kind>.png` and `.pdf`: the figures of the QC and the doublet calls.
  - `data/<analysis_id>.checkpoint.h5ad`: every called cell with its QC metrics, gates, doublet calls and
    `keep`, its preliminary cluster and embedding, without a count matrix.

</details>

The bundle is one per analysis and holds every sample, the dropped ones too. `keep` is the decision
per cell: it passes every gate and, with `--doublet_action filter`, is no consensus doublet. The limit
that was applied to each sample, and whether it came from the preset, an option or the sample's own
distribution, is in `thresholds`. Clusters and embeddings are those of each sample alone, for
looking at its quality, and are not the ones of the integrated cells. [docs/usage.md](usage.md#ambient-rna-doublets-and-cell-qc) describes the steps.

### Report and notebooks

<details markdown="1">
<summary>Output files</summary>

- `secondary/report/` (not with `--skip_report`)
  - `index.html`: the file to open; it shows the page "Overview".
  - `00_summary.html`: the page "Overview": the headline numbers and warnings, the cells per sample, the
    status of every module, the settings, a draft of the methods text and the list of files.
  - `10_qc_doublets.html`: the page "QC": how the called cells became the kept ones: losses per gate,
    thresholds and where they come from, quality metrics, ambient RNA, doublet calls, preliminary
    embeddings.
- `secondary/notebooks/` (not with `--skip_report`)
  - `<stage>.qmd`, `<stage>.params.yml`: the notebook of each page, and the result folders it reads.
  - `_freeze/<stage>/`: its results as they were rendered.
  - `magic_conventions.yml`, `magic_notebook.py`, `magic_sc_qc_plots.py`: the limits, colors and texts of
    the pages, the helper and the figure code that the notebooks share.
  - `_quarto.yml`, `index.qmd`, `jupytext.toml`, `_magic_theme/`: the project of the report, with
    `_magic_theme/rebuild_report.sh`, which rebuilds `secondary/report/` from the frozen results.

</details>

Every page is one self-contained HTML file that opens without a network. Figures of single cells are
static; figures of samples and captures are interactive, with the static version folded under them.
Every number counts all cells. Above the limits of `magic_conventions.yml`, figures of single cells
draw a random sample of the cells, and the page says so. Figures with a panel per sample are split into tabs
of 12 samples, each with a PDF of its own in the bundle (`plots/<analysis_id>.<figure>.pdf`, then
`..._page2.pdf` and so on). A run in which every sample was dropped has a report too. A run from an `.h5ad`
file has none in this version.

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarizing all samples in your project. Most of the pipeline QC results are visualized in the report and further statistics are available in the report data directory.

Results generated by MultiQC collate pipeline QC from supported tools e.g. FastQC. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - `magic_summary.json`: the [summary of the run](#run-summary) for programs.
  - `magic_kernels.json`: the images the pages are rendered in, which also open the notebooks after the
    run; the file of this pipeline version, unchanged.
  - `failed_samples.tsv`: one row per sample that the cell QC dropped, tab-separated; only its
    header when no sample was dropped. Its columns, which readers take by header name:
    - `sample`: the sample;
    - `stage`: the step that dropped it (`qc`);
    - `reason`: why (`too_few_cells`);
    - `cells_called`: cells called by the aligner;
    - `cells_qc_pass`: cells that pass every gate;
    - `cells_kept`: those of them that are kept (with `--doublet_action filter`, no consensus doublet);
    - `min_cells_per_sample`: the minimum that the sample misses;
    - `largest_loss`: the gate that removed most cells;
    - `largest_loss_cells`: the cells that this gate removed.

    A run from reads or matrices that ends normally writes it; a run that fails does not.
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.

#### Run summary

`pipeline_info/magic_summary.json` is written once at the end of every run, also when every sample was
dropped and for a run from an `.h5ad` file. It is made for programs that announce or list runs; its format is
`assets/summary.schema.json` (version 2.0). It holds no path and no free text of a tool.

- `sample_count` and `qc`: the samples of the run, and how many are `pass`, `warn`, `fail` and `na`. A dropped
  sample counts in `n_fail` and in `n_dropped`.
- `samples`: per sample its `pipeline_status` (`ok` or `dropped_too_few_cells`), its `qc_status`, which is its
  worst flag (`fail` before `warn`, `na` and `pass`), its `flags` and its `metrics`. The flags are
  `cells_kept`, `genes_per_cell`, `umis_per_cell`, `mitochondrial_share` and `doublet_share`, `too_few_cells` for a
  dropped sample, and the warnings that the Overview page shows for the sample, by their code. The metrics
  add the aligner's figures and, where the contaminant screen ran, its three top taxa.
- `notice_metrics`: the headline figures, each with a `label` and a `display` text to print as they are. A figure
  of a step that this version does not have says `not run`, one without a value `no data`.
- `modules`: per analysis module `ok`, `empty` (ran without a result), `skipped` (a guard stopped it) or `not_run`, and why.
- `reports_expected`: the reports this run was meant to write.
- `cohort_summary`: cells called and kept, and the percentages of doublets and of cells that fail a gate.
- `omitted`: what was left out. At most 1,000 samples are listed, and fewer when the file would reach 2 MiB, those
  with the worst `qc_status` first; `omitted.samples` counts the others. Every figure of the run counts all
  samples, listed or not.

Medians are medians over the samples that were kept, of each sample's median over its kept cells; the
mitochondrial share is that of the called cells, before any filter. The figures and the values they are judged by are in
`assets/qc_metrics.yml`, and [`--qc_thresholds_json`](usage.md#the-flags-of-the-run-summary---qc_thresholds_json) replaces those values.
