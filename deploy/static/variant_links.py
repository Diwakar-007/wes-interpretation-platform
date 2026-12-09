"""Print deep links (#/job/<id>/v/<key|gene>) for variants of interest in the showcase examples.
Usage: python variant_links.py [base url]"""
import json
import sys
from pathlib import Path
from urllib.parse import quote

BASE = sys.argv[1] if len(sys.argv) > 1 else "https://gainknowledge-exomelens.static.hf.space/"
SITE = Path.home() / "ngs-data" / "deploy" / "site" / "api" / "jobs"
WANTED = {"cf0000000001": ["CFTR"], "5c1a00000001": ["SCN1A"], "b60020000001": ["KDM6A", "F11"]}

for job, genes in WANTED.items():
    data = json.loads((SITE / job / "results.json").read_text())
    for v in data["variants"]:
        if v["gene"] in genes and v["classification"] != "Benign" and (v.get("hgvsp") or "").count("Ter") + \
                (1 if v["gene"] == "CFTR" else 0) > 0:
            key = f"{v['chrom']}-{v['pos']}-{v['ref']}-{v['alt']}|{v['gene']}"
            print(f"{v['gene']}\t{BASE}#/job/{job}/v/{quote(key, safe='')}")
