"""Download the annotation bundle (a private Hugging Face dataset) into the data folder.

Usage: python fetch_bundle.py <dataset repo id> <destination>
Needs HF_TOKEN (Space secret) with read access to the dataset.
"""

import os
import sys
import time

from huggingface_hub import snapshot_download

repo_id, dest = sys.argv[1], sys.argv[2]
t0 = time.time()
snapshot_download(repo_id=repo_id, repo_type="dataset", local_dir=dest,
                  token=os.environ.get("HF_TOKEN"), max_workers=8)
print(f"[fetch] bundle ready in {dest} ({time.time() - t0:.0f} s)", flush=True)
