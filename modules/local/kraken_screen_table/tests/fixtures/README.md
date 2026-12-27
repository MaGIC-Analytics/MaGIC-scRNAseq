# KRAKEN_SCREEN_TABLE module test fixtures

Public data only. The Kraken2 and Bracken files come from a positive control of the bulk RNA-seq
pipeline magic-rnaseq: yeast reads of nf-core/test-datasets plus, for `PRJ001_KPOS`, the
sarscov2 test reads, screened against the sarscov2 Kraken2 + Bracken test database of
nf-core/test-datasets. Opaque sample IDs. The tests name the libraries `<sample>_gex` and use
these reports as the screens of their cDNA subsamples.

| Path | Content |
|---|---|
| `kraken2/PRJ001_KPOS.kraken2.report.txt` | Kraken2 report: 3608 unclassified, 98 classified reads (rank S: Severe acute respiratory syndrome-related coronavirus) |
| `kraken2/PRJ001_S02.kraken2.report.txt` | Kraken2 report with the unclassified line only (3978 reads, nothing classified) |
| `bracken/PRJ001_KPOS.tsv` | Bracken abundance table (rank S) |

The subsample counts in `subsample/` are written by hand in the form POOLED_SUBSAMPLE writes:

| Path | Content |
|---|---|
| `subsample/PRJ001_KPOS_gex.subsample.json` | one lane of 100,000 reads; 3,706 reads subsampled |
| `subsample/PRJ001_S02_gex.subsample.json` | two lanes of 40,000 and 35,000 reads; 3,978 reads subsampled |
| `subsample/PRJ001_E01_gex.subsample.json` | one lane without reads; nothing subsampled |
| `subsample/PRJ001_BAD_gex.subsample.json` | two lanes of 10 and 5 reads with a `pool_reads` of 10 (inconsistent on purpose) |
