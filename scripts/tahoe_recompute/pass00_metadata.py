#!/usr/bin/env python
"""Pass 00 of the Tahoe-100M recompute: fetch the metadata tables (obs, sample, drug, cell line) from
Hugging Face (tahoebio/Tahoe-100M, folder metadata/) into $DATA_ROOT/tahoe_work/meta."""
import os
from huggingface_hub import snapshot_download
DATA_ROOT = os.environ.get("DATA_ROOT", "/mnt/hdd2/loc-tran")  # root of the raw and intermediate data (see docs/PIPELINE.md)

DST = os.environ.get("TAHOE_META_ROOT", os.path.join(DATA_ROOT, "tahoe_work/meta"))
os.makedirs(DST, exist_ok=True)
snapshot_download("tahoebio/Tahoe-100M", repo_type="dataset", allow_patterns=[f"metadata/{t}_metadata.parquet" for t in ("obs", "sample", "cell_line", "gene", "drug")], local_dir=DST)
print(sorted(os.listdir(os.path.join(DST, "metadata"))))
