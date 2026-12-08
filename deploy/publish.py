"""Publish the hosted demo to Hugging Face: annotation bundle (private dataset) + Docker Space.

Prerequisites (once):
    1. Free account at https://huggingface.co, then an access token with "write" role
       (Settings -> Access Tokens).
    2. hf auth login            (paste the token; it is stored in ~/.cache/huggingface)
    3. bash deploy/build_bundle.sh

Usage:
    python deploy/publish.py bundle     # upload ~8 GB bundle (resumable: just re-run if interrupted)
    python deploy/publish.py space      # create/update the Space, set its token secret and variables
    python deploy/publish.py status     # Space build/runtime state

Names default to <your-username>/exomelens-data and <your-username>/exomelens.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path

from huggingface_hub import HfApi, get_token

HERE = Path(__file__).resolve().parent
BUNDLE = Path(os.environ.get("BUNDLE_DIR", Path.home() / "ngs-data" / "deploy" / "bundle"))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("action", choices=["bundle", "space", "status"])
    ap.add_argument("--dataset", help="dataset repo id (default <user>/exomelens-data)")
    ap.add_argument("--space", help="space repo id (default <user>/exomelens)")
    args = ap.parse_args()

    api = HfApi()
    user = api.whoami()["name"]
    dataset = args.dataset or f"{user}/exomelens-data"
    space = args.space or f"{user}/exomelens"

    if args.action == "bundle":
        if not (BUNDLE / "MANIFEST.txt").exists():
            raise SystemExit(f"No finished bundle in {BUNDLE}. Run: bash deploy/build_bundle.sh")
        api.create_repo(dataset, repo_type="dataset", private=True, exist_ok=True)
        print(f"Uploading {BUNDLE} -> datasets/{dataset} (private). Resumable: re-run if interrupted.")
        if hasattr(api, "upload_large_folder"):          # huggingface_hub < 2
            api.upload_large_folder(repo_id=dataset, repo_type="dataset", folder_path=BUNDLE, num_workers=4)
        else:                                            # >= 2: 'hf upload' splits and resumes by itself
            hf = Path(sys.executable).parent / "hf"
            subprocess.run([str(hf), "upload", dataset, str(BUNDLE), ".", "--repo-type", "dataset",
                            "--commit-message", "Annotation bundle"], check=True)
        print("Bundle uploaded.")

    elif args.action == "space":
        api.create_repo(space, repo_type="space", space_sdk="docker", exist_ok=True)
        # The Space needs read access to the private dataset. A separate read-only token is safer:
        # export SPACE_HF_TOKEN=hf_... before running; otherwise your login token is used.
        token = os.environ.get("SPACE_HF_TOKEN") or get_token()
        api.add_space_secret(space, "HF_TOKEN", token)
        api.add_space_variable(space, "BUNDLE_REPO", dataset)
        api.upload_folder(repo_id=space, repo_type="space", folder_path=HERE / "space",
                          commit_message="Update ExomeLens Space")
        print(f"Space updated: https://huggingface.co/spaces/{space}")
        print(f"Live app (after the build, ~15 min): https://{space.replace('/', '-').lower()}.hf.space")

    else:
        rt = api.get_space_runtime(space)
        print(f"{space}: stage={rt.stage} hardware={rt.hardware}")


if __name__ == "__main__":
    main()
