# Hosted demo (Hugging Face Spaces)

## Live now: static showcase (free)

https://gainknowledge-exomelens.static.hf.space serves the same frontend from plain files: pre-computed example jobs
laid out like the API (`api/jobs/<id>/results.json`, ...). `app.js` switches to file paths when `index.html` sets
`window.EXOMELENS_STATIC`.

```bash
python deploy/static/make_examples.py      # demo, HG002, HG002 + spiked SCN1A, GIAB trio (reuses the GIAB pipeline output)
bash deploy/static/serve_local.sh --keep   # export + preview at http://localhost:8020
python deploy/publish.py static            # upload to the free static Space
bash deploy/static/check_live.sh
```

`bash deploy/static/release.sh` does the last three steps in one go (export, publish, check the live URL).

## Optional: live VCF upload (Docker Space, needs Hugging Face PRO)

Docker Spaces need a PRO subscription (about $9 a month). Everything below is built and tested; the annotation bundle is
already uploaded as a private dataset. Turn it on only when needed: `python deploy/publish.py space`.

The live version runs the **VCF → VEP → ACMG → HPO ranking → PDF** path on a free Hugging Face
Space (Docker, 2 vCPU, 16 GB RAM, 50 GB temporary disk). FASTQ analysis is local-only: alignment
needs a 5 GB BWA index and hours of CPU.

```
GitHub (code) ──git clone──▶ Space image (Dockerfile: conda envs vep + wesapp)
HF dataset (private, ~8 GB) ──snapshot_download at start──▶ /srv/wes/{annotation,refs}
```

## What differs from a local install

| | Local | Hosted |
|---|---|---|
| Input | FASTQ or VCF | VCF only (≤ 40 MB, ≤ 150k variants) |
| VEP cache | full (26 GB) | transcript models complete; known-variant records only within Ensembl 116 exons ±100 bp |
| Jobs | kept | deleted after 24 h; each browser sees only its own jobs |
| Demo case | run on click | pre-computed at start-up and shared |

Inside the exon ±100 bp window the slim cache gives the same frequencies, ClinVar status and
dbSNP IDs as the full cache. Records without a frequency or clinical significance are
dropped, so a few frequency-less rsIDs are not shown. Outside the window, variants have no
gnomAD frequency. The hosted site says so on the upload page.

## Steps

```bash
conda activate wesapp
pip install -U "huggingface_hub>=0.30"
hf auth login                               # token with "write" role from huggingface.co/settings/tokens

bash deploy/build_bundle.sh                 # ~1 h, builds ~/ngs-data/deploy/bundle
python deploy/publish.py bundle             # upload (resumable)
git push                                    # the Space builds from GitHub main
python deploy/publish.py space              # create the Space, set HF_TOKEN secret + BUNDLE_REPO
python deploy/publish.py status
```

The first build takes ~15 min (conda environments). Each cold start downloads the bundle
(1 to 3 min inside Hugging Face's network). Free Spaces sleep after 48 h without visitors and
wake on the next visit.

## Licences of redistributed data

The bundle is a **private** dataset that only the Space reads. REVEL is free for
non-commercial use; AlphaMissense is CC BY 4.0; ClinVar, gnomAD, Ensembl and the HPO
annotations are open with attribution.
