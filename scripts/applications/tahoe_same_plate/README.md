# Same-plate similarity on plate 6 and plate 14 (docs/TAHOE_REPLICATES.md, section 6)

These scripts measure whether two different conditions are more similar when they were measured on the same plate.
They read the public pseudobulk differential-expression table of Tahoe-100M (Hugging Face dataset
`tahoebio/Tahoe-100M`, `metadata/pseudobulk_differential_expression`, 88.9 GB in 1,026 parquet files) and write
`fixtures/tahoe_same_plate_similarity.json`. They are not part of `reproduce.sh`.

The table is ordered by cell line, plate and drug, with 62,710 gene rows per comparison. The scripts fetch only the
byte ranges that hold plate 6 and plate 14: about 12.2 GB of data and about 3.6 GB of parquet footers. They need
`curl`, `numpy` and `pyarrow`.

```bash
W=/path/with/25GB/free && mkdir -p $W/tails
(cd $W/tails && seq 0 1025 | xargs -P 16 -n 1 /path/to/tail_one.sh)      # last 128 KB of every file
python discover.py $W/tails $W/summaries $W/segments.json                # row groups of plate 6 and plate 14
python extract.py $W/tails $W/summaries $W/segments.json $W/extract $W/ranges   # fold changes per comparison and gene
python same_plate_similarity.py $W/extract ../../../fixtures/tahoe_same_plate_similarity.json
```

`parquet_ranges.py` holds the shared helpers. `extract.py` checks every fetched range against the row arithmetic
(plate column and gene order) and stops if a comparison is incomplete.
