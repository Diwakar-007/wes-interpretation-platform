"""Runs an analysis job: VCF mode (normalise -> VEP -> ACMG -> report) or FASTQ mode (Nextflow).

Each job has its own folder:
    jobs/<id>/input/     uploaded files
    jobs/<id>/work/      intermediate files
    jobs/<id>/output/    result.acmg.json, result.acmg.tsv, candidates.tsv, report.pdf, report.html
    jobs/<id>/job.log    every command and its output
"""

from __future__ import annotations

import csv
import gzip
import json
import os
import re
import shutil
import subprocess
from collections.abc import Callable
from pathlib import Path

from . import config as C

Progress = Callable[[str, float], None]

# Nextflow process -> (label, progress) for FASTQ jobs
NF_STEPS = [
    ("FASTP", "Trimming reads", 0.05), ("BWA_MEM", "Aligning reads (BWA)", 0.10),
    ("MARKDUPLICATES", "Marking duplicates", 0.40), ("BQSR", "Recalibrating base qualities", 0.48),
    ("HAPLOTYPECALLER", "Calling variants (HaplotypeCaller)", 0.58), ("GENOTYPE_GVCFS", "Genotyping", 0.70),
    ("HARD_FILTER", "Filtering variants", 0.74), ("VEP_ANNOTATE", "Annotating variants (VEP)", 0.78),
    ("SPLICEAI", "Splicing predictions (SpliceAI)", 0.82),
    ("ACMG_CLASSIFY", "ACMG classification", 0.90), ("REPORT", "Generating report", 0.96),
]


def job_dir(job_id: str) -> Path:
    return C.JOBS_DIR / job_id


def _env(conda_env: Path | None, extra: dict | None = None) -> dict:
    env = os.environ.copy()
    if conda_env:
        env["PATH"] = f"{conda_env / 'bin'}:{env['PATH']}"
    env.update(extra or {})
    return env


def _run(cmd: list[str], log: Path, conda_env: Path | None = None, cwd: Path | None = None,
         extra_env: dict | None = None) -> None:
    with open(log, "a") as fh:
        fh.write("\n$ " + " ".join(str(c) for c in cmd) + "\n")
        fh.flush()
        result = subprocess.run([str(c) for c in cmd], stdout=fh, stderr=subprocess.STDOUT,
                                env=_env(conda_env, extra_env), cwd=cwd)
    if result.returncode != 0:
        raise RuntimeError(f"{Path(str(cmd[0])).name} failed (exit code {result.returncode}). See the job log.")


# ------------------------------------------------------------------ VCF mode

def _open_text(path: Path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path)


def prepare_vcf(src: Path, dst: Path, max_variants: int | None = None) -> int:
    """Copy the uploaded VCF as plain text, adding the 'chr' prefix if contigs are named 1, 2, ..., MT.
    Returns the number of variant lines. Raises ValueError above max_variants (hosted mode)."""
    def fix(chrom: str) -> str:
        if chrom.startswith("chr"):
            return chrom
        return "chrM" if chrom == "MT" else f"chr{chrom}"

    n = 0
    with _open_text(src) as fin, open(dst, "w") as fout:
        for line in fin:
            if line.startswith("##contig=<ID="):
                m = re.match(r"##contig=<ID=([^,>]+)(.*)", line)
                if m:
                    line = f"##contig=<ID={fix(m.group(1))}{m.group(2)}\n"
            elif not line.startswith("#") and line.strip():
                chrom, rest = line.split("\t", 1)
                line = f"{fix(chrom)}\t{rest}"
                n += 1
                if max_variants is not None and n > max_variants:
                    raise ValueError(f"The VCF has more than {max_variants:,} variants, the limit on the hosted "
                                     "demo. Keep only exonic variants (e.g. bcftools view -R exome.bed) "
                                     "or run the platform locally.")
            fout.write(line)
    if n == 0:
        raise ValueError("The uploaded VCF contains no variant lines.")
    return n


def vep_command(vcf_in: Path, vcf_out: Path, stats: Path) -> list:
    """Same settings as pipeline/modules/vep.nf."""
    return [
        "vep", "--input_file", vcf_in, "--format", "vcf",
        "--output_file", vcf_out, "--vcf", "--compress_output", "bgzip", "--force_overwrite",
        "--stats_file", stats,
        "--offline", "--cache", "--dir_cache", C.VEP_CACHE, "--cache_version", "116",
        "--assembly", "GRCh38", "--fasta", C.FASTA, "--fork", str(C.VEP_FORKS),
        "--hgvs", "--hgvsg", "--symbol", "--biotype", "--canonical", "--mane", "--numbers", "--protein",
        "--ccds", "--variant_class", "--domains",
        "--check_existing", "--af_gnomade", "--af_gnomadg", "--max_af",
        "--flag_pick_allele_gene", "--pick_order", "mane_select,canonical,appris,tsl,biotype,ccds,rank,length",
        "--custom", f"file={C.CLINVAR_VCF},short_name=ClinVar,format=vcf,type=exact,coords=0,"
                    "fields=CLNSIG%CLNREVSTAT%CLNDN%CLNSIGCONF",
        "--dir_plugins", C.VEP_PLUGINS,
        "--plugin", f"AlphaMissense,file={C.ALPHAMISSENSE}",
        "--plugin", f"REVEL,file={C.REVEL}",
    ]


def run_spliceai(vep_vcf: Path, work: Path, log: Path) -> Path:
    """Score the SpliceAI candidates of a VEP VCF (scripts/run_spliceai.sh); returns the scores VCF."""
    env = {"SPLICEAI_WORKERS": str(C.SPLICEAI_WORKERS), "SPLICEAI_THREADS": "2",
           "WES_FASTA": str(C.FASTA), "WES_CONDA": str(C.CONDA)}
    _run(["bash", C.SPLICEAI_SCRIPT, vep_vcf, work / "spliceai"], log, extra_env=env)
    return work / "spliceai" / "spliceai.vcf.gz"


def classify_and_report(job: dict, vep_vcf: Path, out: Path, log: Path, progress: Progress,
                        sample_dir: Path | None = None, qc_sample: str | None = None,
                        spliceai: Path | None = None, cnv: tuple[Path, Path] | None = None,
                        trio: tuple[Path, str, str, str] | None = None) -> None:
    """cnv: (calls, qc) from cnv/exomedepth_call.R, classified together with the small variants.
    trio: (joint VCF, proband, father, mother) sample names, for inheritance, PM6 and PM3."""
    progress("ACMG classification and gene ranking", 0.85)
    cmd = ["wesinterp", "classify", "--vcf", vep_vcf, "--loeuf", C.LOEUF, "--clinvar-index", C.CLINVAR_INDEX,
           "--hpo-dir", C.HPO_DIR, "--hpo-terms", job["hpo_terms"],
           "--out", out / "result.acmg.tsv", "--json", out / "result.acmg.json",
           "--candidates", out / "candidates.tsv", "--fasta", C.FASTA]
    if spliceai:
        cmd += ["--spliceai", spliceai]
    if cnv:
        cmd += ["--cnv", cnv[0], "--cnv-qc", cnv[1], "--cnv-targets", C.CNV_TARGETS, "--cnv-out", out / "cnv.tsv",
                "--sex", job["sex"] or ""]
    if trio:
        cmd += ["--trio", trio[0], "--proband", trio[1], "--father", trio[2], "--mother", trio[3]]
        if not cnv:
            cmd += ["--sex", job["sex"] or ""]
    _run(cmd, log, C.APP_ENV)
    progress("Generating report", 0.95)
    cmd = ["wesinterp", "report", "--json", out / "result.acmg.json",
           "--out-html", out / "report.html", "--out-pdf", out / "report.pdf",
           "--sample-id", job["sample_id"], "--sex", job["sex"] or "Not provided",
           "--indication", job["indication"] or ""]
    if sample_dir:
        cmd += ["--sample-dir", sample_dir]
    if qc_sample:
        cmd += ["--qc-sample", qc_sample]
    _run(cmd, log, C.APP_ENV)


def run_vcf_job(job: dict, progress: Progress) -> None:
    d = job_dir(job["id"])
    work, out, log = d / "work", d / "output", d / "job.log"
    work.mkdir(exist_ok=True)
    out.mkdir(exist_ok=True)

    progress("Checking and normalising VCF", 0.05)
    n = prepare_vcf(d / "input" / "input.vcf", work / "input.chr.vcf", C.MAX_VARIANTS if C.PUBLIC else None)
    with open(log, "a") as fh:
        fh.write(f"Uploaded VCF: {n} variant lines\n")
    _run(["bcftools", "norm", "-m", "-any", "-f", C.FASTA, "-c", "w", "-Oz",
          "-o", work / "input.norm.vcf.gz", work / "input.chr.vcf"], log, C.VEP_ENV)

    trio, annotate = None, work / "input.norm.vcf.gz"
    trio_file = d / "input" / "trio.json"
    if trio_file.exists():
        parents = json.loads(trio_file.read_text())
        names = [job["sample_id"], parents["father"], parents["mother"]]
        samples = vcf_samples(work / "input.norm.vcf.gz", log)
        missing = [s for s in names if s not in samples]
        if missing:
            raise ValueError(f"Trio analysis: the VCF has no sample {', '.join(missing)} "
                             f"(its samples: {', '.join(samples) or 'none'}). Sample IDs must match the VCF header.")
        progress("Trio: separating the proband's variants", 0.10)
        annotate = work / "proband.vcf.gz"       # proband's own variant sites only (-c 1: at least one alt allele)
        _run(["bcftools", "view", "-s", job["sample_id"], "-c", "1", "-Oz", "-o", annotate,
              work / "input.norm.vcf.gz"], log, C.VEP_ENV)
        trio = (work / "input.norm.vcf.gz", *names)

    progress("Annotating variants (VEP)", 0.15)
    _run(vep_command(annotate, work / "vep.vcf.gz", out / "vep_summary.html"), log, C.VEP_ENV)

    spliceai = None
    if C.SPLICEAI:
        progress("Splicing predictions (SpliceAI, rare variants only)", 0.40)
        spliceai = run_spliceai(work / "vep.vcf.gz", work, log)

    classify_and_report(job, work / "vep.vcf.gz", out, log, progress, spliceai=spliceai, trio=trio)


def vcf_samples(vcf: Path, log: Path) -> list[str]:
    """Sample names in a VCF header (bcftools query -l)."""
    result = subprocess.run(["bcftools", "query", "-l", str(vcf)], capture_output=True, text=True,
                            env=_env(C.VEP_ENV))
    if result.returncode != 0:
        with open(log, "a") as fh:
            fh.write(result.stderr)
        raise RuntimeError("Could not read the VCF's sample names. See the job log.")
    return result.stdout.split()


# ------------------------------------------------------------------ FASTQ mode

def run_fastq_job(job: dict, progress: Progress) -> None:
    d = job_dir(job["id"])
    inp, out, log = d / "input", d / "output", d / "job.log"
    out.mkdir(exist_ok=True)
    sheet = d / "samplesheet.csv"
    with open(sheet, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sample", "fastq_1", "fastq_2", "sex", "indication", "hpo_terms"])
        w.writerow([job["sample_id"], inp / "R1.fastq.gz", inp / "R2.fastq.gz", job["sex"],
                    job["indication"], job["hpo_terms"].replace(",", ";")])
    bed = inp / "targets.bed" if (inp / "targets.bed").exists() else C.DEFAULT_BED
    results = d / "nf_results"

    cmd = [C.NEXTFLOW, "run", C.PIPELINE_DIR / "main.nf", "-profile", "grch38,conda",
           "--input", sheet, "--intervals", bed, "--outdir", results,
           "-work-dir", C.NF_WORK_DIR, "-ansi-log", "false"]
    if C.CNV:
        cmd += ["--cnv_panel", C.CNV_PANEL, "--cnv_targets", C.CNV_TARGETS]
    progress("Starting Nextflow pipeline", 0.02)
    with open(log, "a") as fh:
        fh.write("\n$ " + " ".join(map(str, cmd)) + "\n")
        fh.flush()
        proc = subprocess.Popen([str(c) for c in cmd], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                text=True, env=_env(C.NGS_ENV), cwd=d)
        assert proc.stdout is not None
        for line in proc.stdout:
            fh.write(line)
            fh.flush()
            if "Submitted process >" in line:
                for name, label, frac in NF_STEPS:
                    if f":{name} " in line or f"> {name} " in line:
                        progress(label, frac)
        if proc.wait() != 0:
            raise RuntimeError(f"Nextflow pipeline failed (exit code {proc.returncode}). See the job log.")

    s = results / job["sample_id"]
    copies = {s / "interpretation" / f"{job['sample_id']}.acmg.json": out / "result.acmg.json",
              s / "interpretation" / f"{job['sample_id']}.acmg.tsv": out / "result.acmg.tsv",
              s / "interpretation" / f"{job['sample_id']}.candidates.tsv": out / "candidates.tsv",
              s / "interpretation" / f"{job['sample_id']}.cnv_classified.tsv": out / "cnv.tsv",
              s / "report" / f"{job['sample_id']}.report.pdf": out / "report.pdf",
              s / "report" / f"{job['sample_id']}.report.html": out / "report.html",
              results / "multiqc" / "multiqc_report.html": out / "multiqc_report.html"}
    for src, dst in copies.items():
        if src.exists():
            shutil.copy(src, dst)


def run_job(job: dict, progress: Progress) -> None:
    if job["mode"] == "vcf":
        run_vcf_job(job, progress)
    elif job["mode"] == "fastq":
        run_fastq_job(job, progress)
    else:
        raise ValueError(f"Unknown mode {job['mode']}")
