# POOLED_SUBSAMPLE module test fixtures

Synthetic FASTQ files, written with Python's `gzip` module (header time 0):

| File | Content |
|---|---|
| `lane1.fastq.gz` | 30 records `@lane1_read01` to `@lane1_read30`, 20 bases each |
| `lane2.fastq.gz` | 20 records `@lane2_read01` to `@lane2_read20`, 20 bases each |
| `empty.fastq.gz` | a gzip stream without any record |
| `five_lines.fastq.gz` | one record and the first line of a second one |
| `not_gzip.fastq.gz` | one plain-text record under a `.gz` name |

```python
import gzip
def rec(lane, i):
    seq = "ACGT"[(i + lane) % 4] * 20
    return "@lane%d_read%02d\n%s\n+\n%s\n" % (lane, i, seq, "F" * 20)
def write(name, text):
    with open(name, "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as out:
            out.write(text.encode("ascii"))
write("lane1.fastq.gz", "".join(rec(1, i) for i in range(1, 31)))
write("lane2.fastq.gz", "".join(rec(2, i) for i in range(1, 21)))
write("empty.fastq.gz", "")
write("five_lines.fastq.gz", rec(1, 1) + "@lane1_read02\n")
with open("not_gzip.fastq.gz", "w") as h:
    h.write(rec(1, 1))
```
