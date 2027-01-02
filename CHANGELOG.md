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
- Normalization of the samplesheet (modality from the name ending, sample ID, chemistry, lanes,
  captures) and the start-up checks, reported in one message before any task.
- The workflow skeleton with the three entry modes, `DEMUX_OR_MERGE_SAMPLES` as a placeholder,
  and MultiQC; a test profile on placeholder inputs; CI with lint and nf-test in four shards.
- Reference preparation for runs from FASTQ files (`PREPARE_SC_REFERENCE`): the GTF filtered
  by biotype (gene records of kept genes shrunk to what remains), `--extra_fasta` records
  appended after the filter with their records from `--extra_gtf` or generated ones, the gene
  table `genes.tsv`, `exogenous_features.txt` and the STAR index; `--save_reference` publishes
  them to `reference/`. With given indices nothing is filtered or built: the gene table comes
  from the Cell Ranger reference's GTF, or from `--gtf` read through the biotype filter in
  memory and cut to the genes of a given STAR index; an index of unfiltered biotypes stops the
  run. A given STAR index needs a GTF at start-up. `--skip_gtf_filter` uses the GTF unfiltered. A `--genome` entry gives the STARsolo
  index in its field `starsolo_index`. The test profile uses the mini genome, GTF and transgene
  of the real tiny fixture.
- Read QC for runs from FASTQ files: FastQC on every library, one task per library on all its
  lane files and both reads, untrimmed; MultiQC names the reports `<library>_lane<k>_R<r>`
  (`<library>` is `<capture_id>_<modality>`) and folds the two reads of a lane into one row.
- Contaminant screen (`CONTAMINANT_SCREEN`, from magic-rnaseq): Kraken2, Bracken and Krona on
  one seeded subsample of the cDNA read of each gene-expression library (read 2 of 10x, read 1
  of Parse), drawn from all lanes together without a pooled copy (`POOLED_SUBSAMPLE`); `csp`,
  `hto` and V(D)J libraries are not screened; an empty library is listed with 0 reads screened.
  `KRAKEN_SCREEN_TABLE` gives per library its sample, lanes, reads screened, % classified and the
  top taxa as shares of the screened reads, in MultiQC. Krona plots in `krona/`; FastQC, Kraken2
  and Bracken files in `fastqc/`, `kraken2/` and `bracken/` with `--save_qc_files`. The test
  profile screens with the sarscov2 Kraken2 + Bracken test database of nf-core/test-datasets.
- STARsolo alignment (`QUANTIFY_STARSOLO`, `--aligner starsolo`) of 10x gene-expression libraries
  with a versioned chemistry: one task per capture on all its lanes, barcode, UMI length and
  strand by chemistry, counts for `GeneFull_Ex50pAS`, `Gene` and `Velocyto`, cells called with
  `EmptyDrops_CR`. A gzipped whitelist is unpacked once per run; a whitelist of two columns, and
  two files of one library with the same name, stop the run at start-up. `--save_align_intermeds`
  publishes the matrices to `align_matrices/`, `--save_bam` the BAM files to `alignments/`;
  without it no BAM is written. STAR's log is in the MultiQC report. The test profile aligns the
  reads of the real tiny fixture and finds its cells.
- Cell Ranger 11 route: the reference from the same final FASTA and GTF as the STAR index
  (`CELLRANGER_BUILDREF`), one `CELLRANGER_COUNT` task per capture on all its lanes, without a network,
  web summaries in `primary/web_summaries/`, its figures as a table in MultiQC. A chemistry that
  the reads contradict fails the run. In a stub run these processes use a small public image, because
  the vendor image is in no registry.
- Ingestion of STARsolo, Cell Ranger and delivered matrices (`MAGIC_INGEST_MATRICES`: 10x `.h5`,
  MTX folders, `.h5ad`, count tables) into the same objects. A STARsolo capture with fewer than half
  of its reads on the whitelist fails the run.
- Inputs this version cannot analyze stop the run at start-up as not supported: surface-protein,
  hashtag, V(D)J, Flex and Parse libraries, pools and a sample on several captures, from reads
  and from matrices.
- Ambient-RNA removal per capture (`REMOVE_AMBIENT`: CellBender, SoupX, DecontX or none by
  `--ambient_method`, with a reason for every capture without one) and doublet calls per capture
  (`CALL_DOUBLETS`: scDblFinder, DoubletDetection, and SOLO or Scrublet, with their consensus).
  `--cellbender_use_called_cells false` stops the run as not supported yet.
- `DEMUX_OR_MERGE_SAMPLES` makes the sample objects for captures that hold one sample.
- Cell QC per sample (`MAGIC_SC_QC`) and the `qc_doublets` bundle of the analysis in `secondary/`. A sample
  with too few cells left is dropped, listed in `pipeline_info/failed_samples.tsv` and in MultiQC,
  and the run goes on.
- The report in `secondary/report/`: an overview and a QC page, each a notebook rendered in the image of its
  analysis step, with the notebooks, their frozen results and the script that rebuilds the report in
  `secondary/notebooks/`. Figures with a panel per sample show every sample, in tabs of 12. `--skip_report` leaves both folders out.
- `assets/magic_kernels.json`, the images of the notebooks' kernels, copied to `pipeline_info/` in every run.
- The run summary `pipeline_info/magic_summary.json`, written at the end of every run: status and QC flags per
  sample, headline figures ready to print, and the status of every module (`assets/summary.schema.json`, version
  2.0). Its figures and their pass and warn values are in `assets/qc_metrics.yml`; `--qc_thresholds_json` replaces the
  values by metric, and a file with an unknown metric stops the run at start-up.
- The test profile runs from reads to the report on the CPU.

### `Changed`

- `--qc_min_genes` and `--qc_min_counts` have no default of their own: the `--assay_type` preset (200
  genes, 500 counts) applies unless they are given.
- `--min_cells_per_sample` is at least 1.
- MultiQC does not ask multiqc.info whether a newer version exists (`no_version_check` in
  `assets/multiqc_config.yml`): a run contacts no outside service for it.

### `Fixed`

### `Dependencies`

- MaGIC-Modules `cellranger/buildref` and `cellranger/count` (Cell Ranger 11.0.0), `sc/ingest`, `sc/cellbender`
  (CellBender 0.4.0), `sc/soupx`, `sc/decontx`, `sc/scdblfinder`, `sc/doubletspy`, `sc/doubletvote`,
  `sc/samples`, `sc/qc`, `sc/qcbundle`, `quarto/stage` and `quarto/assemble` (Quarto 1.11.9).
- nf-core modules `star/genomegenerate` (STAR 2.7.11b) and `untar`.
- nf-core modules `star/starsolo` (STAR 2.7.11b) and `gunzip`.
- nf-core modules `fastqc` (FastQC 0.13.0), `kraken2/kraken2` (Kraken2 2.17.2), `bracken/bracken` (Bracken 3.1),
  `krakentools/kreport2krona` (KrakenTools 1.2.1) and `krona/ktimporttext` (Krona 2.8.1).

### `Deprecated`
