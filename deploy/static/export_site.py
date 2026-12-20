"""Export the static showcase site: the web frontend + pre-computed example results as plain files.

Layout mirrors the API so the same app.js works without a server (see staticPath() in app.js):
    index.html, app.js, app.css
    api/config.json, api/jobs.json
    api/jobs/<id>/job.json, results.json, report.pdf, report.html, variants.tsv

Usage (wesapp env):  python deploy/static/export_site.py   ->  $WES_DATA/deploy/site
"""

from __future__ import annotations

import json
import os
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
DATA = Path(os.environ.get("WES_DATA", Path.home() / "ngs-data"))
JOBS = DATA / "deploy" / "examples" / "jobs"
SITE = DATA / "deploy" / "site"
sys.path.insert(0, str(REPO / "web"))
from app.main import shown_results  # noqa: E402

EXAMPLES = [
    {"id": "5c1a00000001", "kicker": "Real exome · phenotype-driven",
     "title": "Finding one pathogenic variant in a real exome",
     "text": "The GIAB HG002 exome (104,762 variants) with one ClinVar-pathogenic SCN1A nonsense variant added and a "
             "Dravet-like phenotype (febrile and myoclonic seizures, status epilepticus, developmental delay). "
             "SCN1A ranks first."},
    {"id": "b60020000001", "kicker": "Real exome · no phenotype",
     "title": "A healthy person's exome (GIAB HG002)",
     "text": "Processed from raw FASTQ by the GATK pipeline. What a real exome looks like: about 100k variants, "
             "a handful of heterozygous carrier findings, nothing that explains a disease."},
    {"id": "7a1000000001", "kicker": "Real family · trio",
     "title": "A parent–child trio (GIAB Ashkenazi family)",
     "text": "HG002 analysed with both parents' exomes: every variant labelled as inherited from the father, the "
             "mother, both, or de novo, with a Mendelian-error check that the three samples really are a family."},
    {"id": "cf0000000001", "kicker": "Small demo",
     "title": "Cystic fibrosis demo case",
     "text": "Homozygous CFTR p.Phe508del with recurrent chest infections and elevated sweat chloride, plus three "
             "well-known variants (TP53, MTHFR). Shows how annotation-only ACMG rules treat textbook variants."},
]
VALIDATION = [
    "ACMG engine vs 22,672 ClinVar expert-panel variants: 95.9% precision and 75.5% sensitivity for pathogenic calls; "
    "75.1% of benign variants called benign; 8 benign variants called pathogenic, 18 pathogenic called benign.",
    "Variant calling vs GIAB HG002 truth (coding exons ≥ 20x), GATK with hard filters tuned on GIAB exomes: "
    "SNV F1 0.991, indel F1 0.948.",
    "CNV calling on GIAB exomes: 94–98% of simulated 3–5-exon deletions detected; single exons are less reliable "
    "(45% of deletions).",
    "Hosted annotation checked identical to the full VEP cache inside exons ± 100 bp.",
]


def main() -> None:
    if SITE.exists():
        shutil.rmtree(SITE)
    shutil.copytree(REPO / "web" / "static", SITE)
    index = (SITE / "index.html").read_text()
    index = index.replace('<script src="app.js"></script>',
                          '<script>window.EXOMELENS_STATIC = true;</script>\n  <script src="app.js"></script>')
    index = index.replace('<a href="#/" data-nav="new">New analysis</a>', '<a href="#/" data-nav="new">Examples</a>')
    (SITE / "index.html").write_text(index)

    api = SITE / "api"
    jobs = []
    for ex in EXAMPLES:
        src, dst = JOBS / ex["id"], api / "jobs" / ex["id"]
        dst.mkdir(parents=True)
        job = json.loads((src / "job.json").read_text())
        job["hpo_terms"] = [t for t in job["hpo_terms"].split(",") if t]
        job["has_report"] = (src / "output" / "report.pdf").exists()
        (dst / "job.json").write_text(json.dumps(job))
        jobs.append(job)
        data = shown_results(json.loads((src / "output" / "result.acmg.json").read_text()))
        # Keep page loads small: drop Benign variants unless they belong to a ranked candidate gene
        # (the full table stays downloadable as variants.tsv).
        cand = {(k, c["gene"]) for c in data.get("candidates", []) for k in c["variants"]}
        if len(data["variants"]) > 2000:
            data["variants"] = [v for v in data["variants"] if v["classification"] != "Benign"
                                or (f"{v['chrom']}-{v['pos']}-{v['ref']}-{v['alt']}", v["gene"]) in cand]
            data["benign_hidden"] = True
        (dst / "results.json").write_text(json.dumps(data, separators=(",", ":")))
        for name, target in (("report.pdf", "report.pdf"), ("report.html", "report.html"),
                             ("result.acmg.tsv", "variants.tsv")):
            shutil.copy(src / "output" / name, dst / target)
        print(f"{ex['id']}  {job['sample_id']:22s} {len(data['variants']):5d} of {data['total_records']} variants shown")
    (api / "jobs.json").write_text(json.dumps(jobs))
    (api / "config.json").write_text(json.dumps({
        "public": False, "static": True, "modes": [], "examples": EXAMPLES, "validation": VALIDATION}))
    size = sum(f.stat().st_size for f in SITE.rglob("*") if f.is_file())
    print(f"site: {SITE} ({size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
