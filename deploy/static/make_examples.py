"""Build the pre-computed example analyses shown on the static showcase site.

  cf0000000001  DEMO_CF             the web app's demo VCF (CFTR p.Phe508del homozygous + 3 known variants)
  b60020000001  HG002               real GIAB HG002 exome from this pipeline (healthy donor, no phenotype)
  5c1a00000001  HG002_SPIKED_SCN1A  HG002 + one spiked ClinVar-pathogenic SCN1A nonsense variant, Dravet-like HPO
  7a1000000001  HG002 (trio)        HG002 with parents HG003/HG004 from the joint trio VCF (inheritance, de novo, QC)

Each becomes a job folder (job.json, output/result.acmg.json, report.pdf/html, result.acmg.tsv) under
$WES_DATA/deploy/examples/jobs, using the web app's own code paths. For HG002 only the spiked record is
newly annotated (with the web app's VEP command); it is merged into the pipeline's existing VEP output.

Usage (wesapp env):  python deploy/static/make_examples.py [demo] [hg002] [spiked] [trio]
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
EXAMPLES = Path(os.environ.get("WES_DATA", Path.home() / "ngs-data")) / "deploy" / "examples"
os.environ["WES_WEB_DIR"] = str(EXAMPLES)          # job_dir() -> EXAMPLES/jobs/<id>
sys.path.insert(0, str(REPO / "web"))
from app import config as C  # noqa: E402
from app.runner import classify_and_report, job_dir, run_vcf_job, vep_command  # noqa: E402

RUN = C.DATA / "runs" / "giab_hg002" / "HG002"
# SpliceAI scores written by the pipeline's SPLICEAI step. The spiked SCN1A variant is a nonsense variant, which is
# not a SpliceAI candidate, so the HG002 scores cover the spiked case too.
SPLICEAI = RUN / "vcf" / "HG002.spliceai.vcf.gz"


def hg002_spliceai() -> Path | None:
    if SPLICEAI.exists():
        return SPLICEAI
    print(f"  note: {SPLICEAI} not found; classifying without SpliceAI", flush=True)
    return None

def hg002_cnv(work: Path) -> tuple[Path, Path] | None:
    """HG002's CNV calls against the GIAB panel, leaving HG002 itself out (as the pipeline's CNV_CALL does)."""
    counts = C.CNV_PANEL / "HG002.counts.tsv"
    if not (C.CNV and counts.exists()):
        print("  note: CNV panel or HG002 counts not found; no CNVs", flush=True)
        return None
    calls, qc = work / "HG002.cnv.tsv", work / "HG002.cnv_qc.tsv"
    subprocess.run([str(C.CNV_ENV / "bin" / "Rscript"), str(REPO / "cnv" / "exomedepth_call.R"), "--test", str(counts),
                    "--sample", "HG002", "--sex", "Male", "--panel", str(C.CNV_PANEL), "--out", str(calls),
                    "--qc", str(qc)], check=True)
    return calls, qc


BCFTOOLS = C.VEP_ENV / "bin" / "bcftools"
GIAB_NOTE = "Real GIAB HG002 (NA24385) exome processed by this pipeline from FASTQ."

JOBS = {
    "demo": {"id": "cf0000000001", "mode": "vcf", **C.DEMO},
    "hg002": {"id": "b60020000001", "mode": "fastq", "sample_id": "HG002", "sex": "Male",
              "indication": f"{GIAB_NOTE} Healthy donor, no phenotype given: shows what a real negative exome looks like "
                            "(carrier findings only).", "hpo_terms": ""},
    "spiked": {"id": "5c1a00000001", "mode": "fastq", "sample_id": "HG002_SPIKED_SCN1A", "sex": "Male",
               "indication": "Prolonged febrile seizures from 6 months, later myoclonic seizures and status epilepticus; "
                             f"developmental plateau and unsteady gait. [Showcase: {GIAB_NOTE} One ClinVar-pathogenic "
                             "SCN1A nonsense variant was added to test phenotype-driven ranking.]",
               "hpo_terms": "HP:0011172,HP:0032794,HP:0002133,HP:0001263,HP:0001251"},
    "trio": {"id": "7a1000000001", "mode": "vcf", "sample_id": "HG002", "sex": "Male",
             "indication": "Real GIAB Ashkenazi trio: HG002 (son) with HG003 (father) and HG004 (mother), each exome "
                           "processed by this pipeline and jointly genotyped (scripts/trio_genotype.sh). Healthy "
                           "family, no phenotype: shows inheritance labels, de novo filtering and Mendelian QC.",
             "hpo_terms": ""},
}
TRIO_VCF = C.DATA / "validation" / "trio" / "giab_trio.vcf.gz"
# SCN1A p.Arg1245Ter, ClinVar VCV000167639 (Pathogenic, multiple submitters, no conflicts)
SPIKE = "chr2\t166012255\t.\tG\tA\t612.64\tPASS\t.\tGT:AD:DP:GQ:PL\t0/1:21,19:40:99:620,0,650\n"


def out(cmd: list) -> str:
    return subprocess.run([str(c) for c in cmd], check=True, capture_output=True, text=True).stdout


def progress(step: str, frac: float) -> None:
    print(f"  [{frac:.0%}] {step}", flush=True)


def write_job(job: dict, started: float) -> None:
    rec = {**job, "created": started, "finished": time.time(), "status": "done", "step": "Complete",
           "progress": 1.0, "error": ""}
    (job_dir(job["id"]) / "job.json").write_text(json.dumps(rec, indent=1))


def fresh(job: dict) -> tuple[Path, Path, Path]:
    d = job_dir(job["id"])
    subprocess.run(["rm", "-rf", str(d)], check=True)
    for sub in ("input", "work", "output"):
        (d / sub).mkdir(parents=True)
    return d / "work", d / "output", d / "job.log"


def build_demo() -> None:
    job, t0 = JOBS["demo"], time.time()
    fresh(job)
    (job_dir(job["id"]) / "input" / "input.vcf").write_text(C.DEMO_VCF.read_text())
    run_vcf_job(job, progress)
    write_job(job, t0)


def build_hg002() -> None:
    job, t0 = JOBS["hg002"], time.time()
    work, o, log = fresh(job)
    classify_and_report(job, RUN / "vcf" / "HG002.vep.vcf.gz", o, log, progress, sample_dir=RUN,
                        spliceai=hg002_spliceai(), cnv=hg002_cnv(work))
    write_job(job, t0)


def build_spiked() -> None:
    job, t0 = JOBS["spiked"], time.time()
    work, o, log = fresh(job)
    header = out([BCFTOOLS, "view", "-h", RUN / "vcf" / "HG002.filtered.vcf.gz"])
    (work / "spike.vcf").write_text(header + SPIKE)
    subprocess.run([str(c) for c in vep_command(work / "spike.vcf", work / "spike.vep.vcf.gz", work / "spike_vep.html")],
                   check=True, env={**os.environ, "PATH": f"{C.VEP_ENV / 'bin'}:{os.environ['PATH']}"})

    def csq(vcf: Path) -> str:
        return next(x for x in out([BCFTOOLS, "view", "-h", vcf]).splitlines() if x.startswith("##INFO=<ID=CSQ"))
    if csq(work / "spike.vep.vcf.gz") != csq(RUN / "vcf" / "HG002.vep.vcf.gz"):
        raise SystemExit("CSQ layout differs between the pipeline VEP output and the web VEP command")
    merged = work / "merged.vcf"
    with open(merged, "w") as fh:
        subprocess.run([str(BCFTOOLS), "view", str(RUN / "vcf" / "HG002.vep.vcf.gz")], check=True, stdout=fh)
        fh.write(out([BCFTOOLS, "view", "-H", work / "spike.vep.vcf.gz"]))
    subprocess.run([str(BCFTOOLS), "sort", "-Oz", "-o", str(work / "merged.vep.vcf.gz"), str(merged)], check=True)
    merged.unlink()
    classify_and_report(job, work / "merged.vep.vcf.gz", o, log, progress, sample_dir=RUN, qc_sample="HG002",
                        spliceai=hg002_spliceai(), cnv=hg002_cnv(work))
    write_job(job, t0)


def build_trio() -> None:
    """HG002's pipeline VEP output with the joint GIAB trio VCF, through the web runner's trio path."""
    job, t0 = JOBS["trio"], time.time()
    work, o, log = fresh(job)
    if not TRIO_VCF.exists():
        raise SystemExit(f"{TRIO_VCF} not found: run scripts/trio_genotype.sh first (see README, Trio mode)")
    (job_dir(job["id"]) / "input" / "trio.json").write_text(json.dumps({"father": "HG003", "mother": "HG004"}))
    classify_and_report(job, RUN / "vcf" / "HG002.vep.vcf.gz", o, log, progress, sample_dir=RUN,
                        spliceai=hg002_spliceai(), trio=(TRIO_VCF, "HG002", "HG003", "HG004"))
    write_job(job, t0)


if __name__ == "__main__":
    wanted = sys.argv[1:] or ["demo", "hg002", "spiked", "trio"]
    for name in wanted:
        print(f"== {name} ({JOBS[name]['id']})", flush=True)
        {"demo": build_demo, "hg002": build_hg002, "spiked": build_spiked, "trio": build_trio}[name]()
    print(f"examples in {EXAMPLES / 'jobs'}")
