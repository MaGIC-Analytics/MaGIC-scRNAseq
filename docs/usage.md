# magic/scrnaseq: Usage

## Introduction

magic/scrnaseq starts from reads (`--input`), from count matrices (`--input_matrices`) or from
one AnnData checkpoint (`--input_h5ad`); give exactly one. Every input table is validated against
its schema in `assets/`, and the pipeline then runs its start-up checks: a run that cannot
succeed stops before any task, with one message that lists every problem found.

This version (0.1.0dev) is under construction. A run from reads or matrices ends after the quality
control of each sample, its bundle, the report and MultiQC; a run from an `.h5ad` file ends after the start-up
checks and MultiQC. From reads, gene-expression libraries of 10x 3' and 5' captures are analysed (Cell
Ranger or STARsolo).

What the tables below describe and this version cannot analyse yet stops the run at start-up, with a
message that says "not supported in this version", before any task:

- from reads: `csp`, `hto`, `vdj_t` and `vdj_b` libraries, Flex and Parse captures, pools
  (`--sample_map`), and a sample on several captures;
- from matrices: hashed and other pooled deliveries, a filled `adt_matrix`, `hto_matrix`,
  `assignments` or `vdj_dir`, and the format `parse_dge`.

IDs (`sample`, `pool_id`, `capture`, `subset_id`, `--analysis_id`) match
`^[A-Za-z0-9_.-]{1,64}$` (a `capture` at most 32 characters, `--analysis_id` at most 40) and
never contain `__`, which joins IDs: `<sample>__<capture>` and `<analysis_id>__<subset_id>` are
each at most 64 characters. Names are data: a name that appears in a message passes a character
allow-list.

A relative path in a table is resolved against the folder the run is launched from.

## Reads: the samplesheet (`--input`)

CSV or TSV, one row per lane of a library.

| Column | Required | Values | Meaning |
|---|---|---|---|
| `sample` | yes | ID | biological sample, or the pool when `--sample_map` names it as a `pool_id` |
| `fastq_1` | yes | `.fastq.gz` or `.fq.gz` | read 1 as delivered: for 10x the cell barcode and UMI, for Parse the cDNA |
| `fastq_2` | yes | `.fastq.gz` or `.fq.gz` | read 2 as delivered: for 10x the cDNA, probe, feature-barcode or V(D)J read, for Parse the barcodes and UMI |
| `modality` | no | `auto` (default), `gex`, `vdj_t`, `vdj_b`, `csp`, `hto`, `parse_wt` | library type |
| `chemistry` | no | `auto` (default), `10x_3p`, `10x_5p`, `10x_3p_v2`, `10x_3p_v3`, `10x_3p_v4`, `10x_5p_v2`, `10x_5p_v3`, `10x_flex`, `parse_v1` to `parse_v4` | capture chemistry |
| `feature_ref` | no | `.csv` | feature reference of this `csp` or `hto` library; it replaces `--feature_ref` for it |
| `capture` | no | ID of at most 32 characters | capture of a sample loaded on more than one |

The chemistry values: `10x_3p_v2` is 3' v2, `10x_3p_v3` Next GEM 3' v3, `10x_3p_v4` GEM-X 3' v4,
`10x_5p_v2` Next GEM 5' v2, `10x_5p_v3` GEM-X 5' v3; `10x_3p` and `10x_5p` leave the version to
Cell Ranger; `10x_flex` is Flex (fixed RNA profiling); `parse_v1` to `parse_v4` are the Parse
Evercode chemistries.

### Normalisation, in order

1. **Modality.** With `auto`, a sample name ending in `_gex`, `_csp`, `_hto`, `_vdjt` or `_vdjb`
   has that modality (`_vdjt` is `vdj_t`, `_vdjb` is `vdj_b`). With no ending, `auto` is
   `parse_wt` when the row's chemistry is a Parse value (`parse_v1` to `parse_v4`) or the run
   uses `--aligner splitpipe`, and `gex` otherwise. The ending is matched exactly and in
   lowercase (`_GEX` is not an ending). A modality written in the table wins over the ending;
   a written `gex`, `csp`, `hto`, `vdj_t` or `vdj_b` beside a Parse chemistry stops the run.
2. **Sample ID.** If the name ends in the ending of its modality, the ending is removed, for
   `auto` and for a written modality alike. The ending of another modality is not removed and
   stops the run, naming the row.
3. **Chemistry.** `auto` means `10x_flex` when `--flex_probe_set` or `--custom_probes_csv` is
   given, and is otherwise left to Cell Ranger's detection.
4. **Lanes.** Rows with the same sample, modality and capture are the lanes of one library and
   are pooled without copying. Lanes that disagree in `chemistry` or `feature_ref` stop the run,
   naming the rows.
5. **Captures.** The capture ID is the sample when `capture` is empty, else
   `<sample>__<capture>`. With `--sample_map`, `sample` names the pool, and the capture ID is
   the pool (or `<pool>__<capture>`).

`--sample_map`, `--metadata` and every later check compare against these sample IDs.

```csv
sample,fastq_1,fastq_2,modality,chemistry
PRJ042_S03_gex,fastq/PRJ042_S03_gex_S3_L001_R1_001.fastq.gz,fastq/PRJ042_S03_gex_S3_L001_R2_001.fastq.gz,auto,auto
PRJ042_S03_csp,fastq/PRJ042_S03_csp_S4_L001_R1_001.fastq.gz,fastq/PRJ042_S03_csp_S4_L001_R2_001.fastq.gz,auto,auto
PRJ042_S03_vdjt,fastq/PRJ042_S03_vdjt_S5_L001_R1_001.fastq.gz,fastq/PRJ042_S03_vdjt_S5_L001_R2_001.fastq.gz,auto,auto
```

This is one sample, `PRJ042_S03`, with three libraries in one capture. Two captures of one
sample:

```csv
sample,fastq_1,fastq_2,capture
PRJ042_S04,fastq/PRJ042_S04_c1_S9_L001_R1_001.fastq.gz,fastq/PRJ042_S04_c1_S9_L001_R2_001.fastq.gz,c1
PRJ042_S04,fastq/PRJ042_S04_c1_S9_L002_R1_001.fastq.gz,fastq/PRJ042_S04_c1_S9_L002_R2_001.fastq.gz,c1
PRJ042_S04,fastq/PRJ042_S04_c2_S10_L001_R1_001.fastq.gz,fastq/PRJ042_S04_c2_S10_L001_R2_001.fastq.gz,c2
```

### Rules checked at start-up

- No FASTQ file appears twice: not in one column, not across the two columns, not twice in a row.
- A `feature_ref` cell is allowed only on `csp` and `hto` rows. `--feature_ref` attaches to `csp`
  and `hto` libraries only, and a run that has none of them refuses it. A `csp` or `hto` library
  on Cell Ranger needs a feature reference from one of the two.
- Parse libraries need `parse_v1` to `parse_v4`, and a Parse chemistry belongs to `parse_wt`
  rows. A Parse run from FASTQ files needs `--parse_kit`.
- **Species.** `--species` has no default: it comes from `--species`, else from the species
  of the `--genome` entry, and a run without either stops (in every entry mode, since the
  species sets the gene-name patterns of mitochondrial and other genes and the cell-cycle
  genes).
- A `vdj_t` or `vdj_b` library beside a gene-expression library of the same sample written with
  a 3' chemistry (`10x_3p`, `10x_3p_v2`, `10x_3p_v3`, `10x_3p_v4`) is refused: Cell Ranger runs
  V(D)J only with 5' or Flex. `auto` is allowed.
- **Aligner.** `--aligner auto` uses split-pipe for Parse libraries and Cell Ranger for 10x.
  `--aligner starsolo` takes gene-expression libraries with a versioned 10x chemistry only; it
  refuses `csp`, `hto`, `vdj_t`, `vdj_b`, Flex, Parse, `auto` and the generic `10x_3p` and
  `10x_5p`.
- **STARsolo whitelist.** Each library takes the site's whitelist of its chemistry
  (`params.starsolo_whitelists` in the site configuration), or `--starsolo_whitelist`, one file
  that overrides it and is allowed only when the run has one versioned chemistry. A library
  whose whitelist resolves from neither stops the run. A whitelist holds one barcode per line,
  gzipped (a name ending in `.gz`) or not; a file of two columns (a translation table) stops
  the run. STAR reads plain text only, so a gzipped list is unpacked once per run.
- **STARsolo.** Each capture is aligned and counted in one task, all lanes of its library
  together. Read 1 gives a barcode of 16 bases and a UMI of 10 (`10x_3p_v2`, `10x_5p_v2`) or 12
  bases (`10x_3p_v3`, `10x_3p_v4`, `10x_5p_v3`); bases after them are ignored. Read 2 is
  aligned, on the transcript's strand for 3' and on the other for 5' chemistries (5' libraries
  are counted from read 2 only). The count matrix is `GeneFull_Ex50pAS` (exons and introns), with
  `Gene` (exons) and `Velocyto` (spliced, unspliced, ambiguous) beside it, and the cells are
  called with `EmptyDrops_CR`. Barcode correction, UMI counting, read clipping and the
  alignment score follow STAR's settings for agreement with Cell Ranger. **The declared
  chemistry must be the true one: STARsolo does not detect it.** A capture in which fewer than
  half of the reads have a barcode of the whitelist stops the run with a sentence that says so:
  nearly all reads of a library match the right whitelist, and only a small share a wrong one, or
  a read 1 that is shorter than barcode and UMI (`10x_3p_v2` and `10x_5p_v2` share one list, so
  it does not tell these two apart). The FASTQ files of one library need different file
  names, also when they lie in different folders.
- **Cell Ranger.** Each capture is one `cellranger count` task on all its lanes. A versioned
  chemistry (`10x_3p_v3`, ...) is forced; `auto`, `10x_3p` and `10x_5p` are left to Cell Ranger's
  detection. The run fails, with one sentence that names the capture, when the detection
  contradicts a declared `10x_3p` or `10x_5p`, and when fewer than half of the reads have a valid
  barcode under a forced chemistry: the input table is then wrong. Cell Ranger's image is not in any registry; it
  is built from the vendor's release on the machine that runs it
  (`ghcr.io/magic-analytics/cellranger:11.0.0-1`). Its tasks run without a network.
- **References.** An unset aligner index is built when `--fasta` and `--gtf` resolve (as
  parameters or from the `--genome` entry). A `--genome` entry gives the STARsolo index in its
  field `starsolo_index`; its `star_index` field (a bulk RNA-seq index on an unfiltered GTF) is
  never used, and `--star_index` wins over the entry. A given STAR index needs a GTF
  (`--gtf`, genome field `gtf`; `--fasta` is not needed): the gene table and the check of the
  index are made from it, and without one the run stops at start-up. The run stops when neither the index of the aligner
  nor `--fasta` with `--gtf` resolves, when a `10x_flex` library on Cell Ranger has no
  `--flex_probe_set`, and when `vdj_t` or `vdj_b` libraries on Cell Ranger have neither
  `--cellranger_vdj_index` nor `--fasta` and `--gtf`. `--extra_fasta` needs `--fasta` and
  `--gtf`, and `--extra_gtf` needs `--extra_fasta`.
- **Reference preparation.** In a run from FASTQ files that builds an index, the GTF is
  filtered by biotype first: a gene is kept when at least one of its transcripts is
  protein-coding, lncRNA or an IG/TR gene or pseudogene type (gene and transcript type both) and
  is not a readthrough or PAR transcript; readthrough transcripts of kept genes are removed too,
  and the gene record of such a gene shrinks to the span of what remains. So readthrough
  transcripts and pseudogenes do not turn reads of a gene into multi-gene reads, which are not
  counted. `--skip_gtf_filter` uses the GTF as it is (needed for a GTF without `gene_type` or
  `gene_biotype` attributes, which otherwise stops the run). `--extra_fasta` records (transgenes, reporters) are appended to the
  genome after the filter and are never filtered; their GTF records come from `--extra_gtf`,
  or each record becomes one gene over its whole length (`gene_id` and `gene_name` the record's
  name, `gene_type` `protein_coding`). A record name or gene ID that the genome or GTF already
  has stops the run. One GTF serves every index and the gene table, so all aligners count the
  same genes. A given `--star_index` or `--cellranger_index` is used as it is, unless
  `--extra_fasta` is given: the index is then built again, and the log says so. When every
  aligner of the run has its index, nothing is filtered or built: the gene table comes from the
  Cell Ranger reference's own `genes/genes.gtf.gz`, or else from `--gtf`. Beside a given STAR
  index alone, `--gtf` is read through the same biotype filter in memory (unless
  `--skip_gtf_filter`), so the table equals the one of the run that built the index, and the
  table is cut to the genes of the index, with one information line giving the count of genes
  left out. An index that holds genes the filter removes (an index built for bulk RNA-seq, for
  example) stops the run, as do genes of the index that the GTF lacks. When the table also
  serves a Cell Ranger reference it is not cut, and genes the STAR index lacks are a warning. The added genes and
  the IDs listed in `--exogenous_features` are the exogenous features of the run.
- **Contaminant screen.** `--kraken_db` is required unless `--skip_kraken` is set; a local
  database must hold Bracken's `database<N>mers.kmer_distrib` for `--bracken_read_length` (a
  URL is not checked at start-up; an archive is checked after it is unpacked). Runs from
  matrices or an `.h5ad` file have no contaminant screen. The screen takes the cDNA read of
  each gene-expression library (read 2 of 10x libraries, `fastq_1` of Parse libraries) and one
  subsample of `--kraken_subsample_n` reads over all its lanes, seeded with `--seed`; `csp`,
  `hto`, `vdj_t` and `vdj_b` libraries are not screened. FastQC runs on every library.
  Bracken wants the database file nearest the length of the screened read: read 2 of a 10x 3' v3
  library is about 90 bases, for which the default `--bracken_read_length` 100 is the nearest of
  the usual files (50, 75, 100, 150, ...). Change the value when the cDNA read is far from 100
  bases.

## Matrices (`--input_matrices`)

CSV or TSV, one row per sample or pool.

| Column | Required | Values | Meaning |
|---|---|---|---|
| `sample` | yes | ID | sample, or the pool when `--sample_map` names it |
| `format` | yes | `10x_h5`, `10x_mtx`, `parse_dge`, `h5ad`, `counts_tsv` | format of the matrices |
| `filtered_matrix` | yes | file or folder | matrix of the called cells |
| `raw_matrix` | no | file or folder | matrix of every barcode; lets ambient RNA removal run |
| `chemistry` | no | the `--input` values without `auto`, and `unknown` (default) | chemistry of the data |
| `adt_matrix` | no | 10x `.h5`, MTX folder, or feature-by-cell `.tsv`/`.csv` (gzipped or not) | surface-protein counts kept apart |
| `hto_matrix` | no | the same forms | hashtag counts kept apart |
| `vdj_dir` | no | file or folder | Cell Ranger V(D)J outs folder, `filtered_contig_annotations.csv` or an AIRR table |
| `velocity_matrix` | no | file or folder | spliced and unspliced counts (`.loom` or a folder) |
| `assignments` | no | `.csv` | Cell Ranger's `assignment_confidence_table.csv` of a hashed pool |

- **MTX folders.** The files may carry any one prefix before `matrix.mtx`, `barcodes.tsv` and
  `features.tsv` (or the older `genes.tsv`), each gzipped or not; a folder holds exactly one such
  set, which is checked at start-up for every MTX folder of a `10x_mtx` row. GEO deliveries
  (`GSM..._matrix.mtx.gz`) are read as they are.
- **Parse.** `parse_dge` is one row per biological sample, pointing at that sample's
  `DGE_filtered` folder. A `--sample_map` with `parse_well` rows is refused with
  `--input_matrices`.
- **Genes.** The features are those of the delivery; no biotype filter is applied to them and no
  gene table is joined. Mitochondrial, ribosomal and haemoglobin genes are found by their
  symbols, so a delivery counted on an unfiltered GTF counts its mitochondrial rRNA and tRNA genes
  as mitochondrial, which a run from FASTQ files has removed. `--exogenous_features` names the
  exogenous genes.
- **Hashed pools.** A delivery is hashed when `--sample_map` has `hto` rows for its pool, or its
  `hto_matrix` is filled; it then needs both the `hto` sample map and `assignments`. Hashtags
  are recognised only this way, never by their feature type.
- No reference is required in this mode.

```csv
sample,format,filtered_matrix,assignments,chemistry
PRJ042_P01,10x_h5,matrices/PRJ042_P01.filtered_feature_bc_matrix.h5,matrices/PRJ042_P01.assignment_confidence_table.csv,10x_3p
```

## Ambient RNA, doublets and cell QC

Every capture goes through the same steps, whatever its source.

**Ambient RNA** (`--ambient_method`) gives denoised counts beside the raw ones, which stay as they
are. A capture without a method goes on with its raw counts, and the bundle says why.

| `--ambient_method` | Capture | Method |
|---|---|---|
| `auto` | 10x 3' or 5', `auto` or `unknown` chemistry, with every barcode | CellBender |
| `auto` | the same without a raw matrix | none (`no_raw_matrix`) |
| `auto` | 10x Flex | none (`default_skipped_chemistry`) |
| `auto` | Parse | DecontX |
| `cellbender`, `soupx` | any with every barcode; without a raw matrix | the method; none (`no_raw_matrix`) |
| `decontx` | any (without a raw matrix the ambient profile comes from the cells) | DecontX |
| `none` | any | none (`disabled`) |

A run from FASTQ files has every barcode; a delivery has them when `raw_matrix` is filled. For an
`h5ad` or `counts_tsv` delivery with a `raw_matrix`, `auto` needs the `chemistry` cell and stops the
run at start-up when it is `unknown`. A capture that is too poor for the method (too few cells or
empty droplets, or an estimate that fails) goes on without denoised counts, with a warning in the
bundle. CellBender keeps the aligner's cells; `--cellbender_use_called_cells false` is not supported
yet and stops the run.

**Doublets** are called on the raw counts of each capture by scDblFinder, DoubletDetection and SOLO
(Scrublet with `--use_gpu false` and for captures of fewer than 1,000 cells). A cell that at least two
of the three call is a consensus doublet: removed with `--doublet_action filter` (the default), kept
and marked with `flag`.

**Cell QC** fails a cell outside `--qc_nmads` median absolute deviations of its sample (counts, genes,
mitochondrial share) or outside a hard limit. The hard limits come from the preset of
`--assay_type`, and each can be replaced by its parameter, for every sample of the run:

| Parameter | `scrna` | `snrna` |
|---|---|---|
| `--qc_min_counts` | 500 | 500 |
| `--qc_min_genes` | 200 | 200 |
| `--qc_max_mito` | 20% | 2% |
| `--qc_max_ribo` | none | 2% |
| `--qc_max_hb` | 5% | 2% |

A sample that keeps fewer than `--min_cells_per_sample` cells (50; at least 1) is dropped: it is listed in
`pipeline_info/failed_samples.tsv`, in MultiQC and in the bundle, and the run goes on with the others.
When every sample is dropped the run still ends normally, and its log says so.

## The flags of the run summary (`--qc_thresholds_json`)

[`pipeline_info/magic_summary.json`](output.md#run-summary) calls each headline figure of the run, and the same figure of
each sample, `pass`, `warn` or `fail`. These flags inform; they remove no cell and no sample. The values they
are judged by come from the preset of `--assay_type`:

| Metric | Figure | `pass` | `warn` |
|---|---|---|---|
| `total_retained_singlets` | cells kept in the run | at least 1 | |
| `cells_per_sample_median` | cells kept per sample | at least 1000 | at least 500 |
| `genes_per_cell_median` | genes per kept cell | at least 1000 | at least 500 |
| `umis_per_cell_median` | UMIs per kept cell | at least 2000 | at least 1000 |
| `mito_pct_median` | mitochondrial share of the called cells | at most 10% (`snrna`: 1%) | at most 20% (`snrna`: 2%) |
| `doublet_pct_overall` | consensus doublets among the called cells | at most 12% | at most 20% |
| `scib_composite_score` | integration score, not computed in this version | | |

`--qc_thresholds_json` names a JSON file with other values, for the run and for every sample of it. A value
that is left out keeps the preset:

```json
{
  "genes_per_cell_median": { "pass": 800, "warn": 400 },
  "mito_pct_median": { "pass": 15 }
}
```

An unknown metric, a key other than `pass` and `warn`, a value that is no number, and a `warn` on the wrong side
of its `pass` stop the run at start-up.

## The report (`--skip_report`)

A run from reads or matrices ends with a report in `secondary/report/`, made from the result bundles
([docs/output.md](output.md#report-and-notebooks)). With `--skip_report` the pages are not
rendered, and neither `secondary/report/` nor `secondary/notebooks/` is published; the bundles,
MultiQC and everything else are the same. Resuming the run without it (`-resume`) renders the report
then, without any analysis step running again.

## A checkpoint (`--input_h5ad`)

One AnnData file of cells that passed QC, or were integrated (with `--skip_integration` its
embeddings are used as they are), optionally with `--input_vdj_h5mu` (V(D)J) and
`--input_prot_h5ad` (surface proteins); these two are used only with `--input_h5ad`. No
reference is required; with `--run_cnv true` and no `--gtf`, the genes' positions must be in the
file's gene annotation, which is checked when that step runs.

## Pools: the sample map (`--sample_map`)

| Column | Values | Meaning |
|---|---|---|
| `pool_id` | ID | a sample of `--input` (after the modality ending is removed) or of `--input_matrices` |
| `sample` | ID | biological sample; `--metadata` names these |
| `demux_type` | `flex_probe`, `hto`, `parse_well` | how the pool is split |
| `barcode_id` | text | Flex probe barcode (`BC001`), hashtag feature ID (`HTO_A`) or Parse wells (`A1-A12`, `B1:C6`; two rounds joined by `__`) |

Each pair of `pool_id` and `barcode_id` is unique. A sample may have several rows (several probe
barcodes, several well ranges); they are merged into one sample. A pool is split one way.

```csv
pool_id,sample,demux_type,barcode_id
PRJ042_P02,PRJ042_S01,flex_probe,BC001
PRJ042_P02,PRJ042_S01,flex_probe,BC002
PRJ042_P02,PRJ042_S02,flex_probe,BC003
```

## Design: metadata and contrasts

`--metadata`: `sample`, `condition` and any covariate columns, one row per biological sample.
It names exactly the samples of the run: the samples of `--sample_map` for pooled captures,
otherwise the samples of the input table after the modality ending is removed. Every design
variable is a categorical factor; values of a column used in a design match `^[A-Za-z0-9_.-]+$`.

`--contrasts` (requires `--metadata`): `contrast_id`, `variable`, `reference`, `target`, and
optional `formula` and `comparison`. Contrasts are never generated automatically; the variable
must be a metadata column and the levels must be its values.

## Subsets (`--subsets`)

`subset_id`, `obs_col`, `include_values` (semicolon-separated), and `reintegrate`
(default `true`), `run_pseudobulk` (default `true`), `run_trajectory` (default `false`), each
`true` or `false`.

## Annotation references

No annotation model or reference is built into the pipeline. Each of `--celltypist_model`,
`--singler_ref` (one file or several, comma separated), `--azimuth_ref` and `--popv_ref`
resolves from its parameter, else from the atlas entry `--sc_atlas` of the site configuration,
else from the site's entry `<species>_<tissue_type>` (`--species`, `--tissue_type`). An
annotator whose reference resolves to nothing does not run. Every local path among them must
exist.

popV also reads its three Cell Ontology files from one folder, `--popv_ontology`, which serves
every popV reference and is usually set by the site configuration; a given path must exist.
`--popv_mode` chooses popV's prediction mode: `fast` (the default) runs the methods that need no
rebuild over the reference; `inference` runs all of them and is far slower and needs much more
memory.

## Integration methods

`--integration_methods` is a comma-separated list from `unintegrated`, `harmony`, `scvi`,
`scanvi`, `totalvi`, `seurat_rpca` and `combat`.

## GPU

`--use_gpu true` (the default) runs GPU-capable steps on a GPU; with `--use_gpu false` they run
their CPU path and request no GPU. To switch a flag off on the command line, write it out:
`--use_gpu false`.

## Running the tests

```bash
nf-test test --profile +docker --ci
```

The test profile (`-profile test`) reads a tiny set of real 10x 3' v3 reads from MaGIC-TestData
(`scrnaseq/pbmc_tiny/`) through `MAGIC_TESTDATA_BASE` (a checkout of that repository), aligns
them with STARsolo and takes the cells to the QC bundle, on the CPU. Its QC limits, the length of the CellBender
training and the droplet numbers are for this data only (`conf/test.config` says why). The fixture tables hold paths relative to their own folder, and a relative
path in a samplesheet is resolved against the folder the run is launched from. The pipeline tests
therefore pass a copy of each table with its paths resolved. A plain
`nextflow run ... -profile test` passes the start-up checks when it is launched from a folder
where `fastq/` resolves to the fixture's (for example a link to it); launched elsewhere, the
samplesheet schema reports the missing files.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run magic/scrnaseq --input ./samplesheet.csv --outdir ./results  -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run magic/scrnaseq -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull magic/scrnaseq
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [magic/scrnaseq releases page](https://github.com/magic/scrnaseq/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
