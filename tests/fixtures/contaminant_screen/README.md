# Contaminant-screen test fixtures

Small FASTQ fixtures for the `contaminant_screen` subworkflow tests (the same files as in the
magic-rnaseq repository). Commit pin of nf-core/test-datasets:
`K = eb0cbf73c3f103f8aeda9878ba200e92b4d045d8` (modules data, sarscov2 reads and Kraken2 + Bracken
database).

| File | Content | Derivation |
|---|---|---|
| `few_reads_1.fastq.gz` | The first 5 records of the public sarscov2 `test_1.fastq.gz`. They classify at rank `S` (5 reads), below Bracken's threshold of 10. | see below |
| `empty_1.fastq.gz` | A gzip stream of zero bytes: a valid `.gz` file without any FASTQ record. | see below |
| `positive_control_R2.fastq.gz` | The 5 records of `few_reads_1.fastq.gz` three times (15 records), the read names given the endings `_c1`, `_c2`, `_c3`: enough reads at rank `S` for Bracken, for the pipeline test of `--save_qc_files`. | see below |

```bash
K=eb0cbf73c3f103f8aeda9878ba200e92b4d045d8
curl -sfL -o test_1.fastq.gz https://raw.githubusercontent.com/nf-core/test-datasets/$K/data/genomics/sarscov2/illumina/fastq/test_1.fastq.gz
zcat test_1.fastq.gz | head -n 20 | gzip -n > few_reads_1.fastq.gz
printf '' | gzip -n > empty_1.fastq.gz
python3 - <<'PY'
import gzip
lines = gzip.open("few_reads_1.fastq.gz", "rt").read().splitlines()
recs = [lines[i:i + 4] for i in range(0, len(lines), 4)]
out = []
for c in (1, 2, 3):
    for r in recs:
        out += [r[0].split()[0] + "_c%d" % c, r[1], "+", r[3]]
with open("positive_control_R2.fastq.gz", "wb") as raw:
    with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as g:
        g.write(("\n".join(out) + "\n").encode("ascii"))
PY
```

The tests also read the two-lane libraries of `magic-testdata/scrnaseq/pbmc_tiny/fastq/` (through
`MAGIC_TESTDATA_BASE`) and, from nf-core/test-datasets at the commit the tests name, the sarscov2
Kraken2 + Bracken test database and the sarscov2 reads `test_1.fastq.gz` and `test_2.fastq.gz`.
