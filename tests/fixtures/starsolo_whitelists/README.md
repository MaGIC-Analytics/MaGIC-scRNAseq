# STARsolo whitelists: one column, two columns

Invented barcodes of 16 bases (four runs of four equal bases) that stand for a barcode list; none
is in a vendor's list.

| File | Content |
|---|---|
| `one_column.txt`, `one_column.txt.gz` | one barcode per line, plain and gzipped |
| `two_columns.txt`, `two_columns.txt.gz` | a second barcode after a tab on every line, the form of a translation table, which is not a whitelist |
| `not_gzip.txt.gz` | the plain one-column list under a name ending in `.gz` |
