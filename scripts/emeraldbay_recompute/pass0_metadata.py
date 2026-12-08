#!/usr/bin/env python
"""Pass 0 of the EmeraldBay recompute: fetch the dataset's metadata tables (cell line, drug, sample) from
Hugging Face (tahoebio/EmeraldBay, folder metadata/) into /mnt/hdd2/loc-tran/eb_work/meta."""
import os
from huggingface_hub import snapshot_download

DST = os.environ.get("EB_META_ROOT", "/mnt/hdd2/loc-tran/eb_work/meta")
os.makedirs(DST, exist_ok=True)
snapshot_download("tahoebio/EmeraldBay", repo_type="dataset", allow_patterns=["metadata/*"], local_dir=DST)
print(sorted(os.listdir(os.path.join(DST, "metadata"))))
