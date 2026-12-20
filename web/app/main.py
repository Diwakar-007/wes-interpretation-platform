"""FastAPI application: REST API under /api, single-page frontend served from /.

Run:  uvicorn app.main:app --port 8000   (from the web/ folder, in the 'wesapp' env)
"""

from __future__ import annotations

import json
import re
import shutil
import threading
import time
import traceback
from contextlib import asynccontextmanager
from pathlib import Path

from fastapi import FastAPI, File, Form, HTTPException, UploadFile
from fastapi.responses import FileResponse
from fastapi.staticfiles import StaticFiles

from . import config as C
from .jobs import JobStore, Runner, Worker
from .runner import job_dir, run_job

SAMPLE_RE = re.compile(r"^[A-Za-z0-9_-]{1,40}$")
HPO_RE = re.compile(r"^HP:\d{7}$")
STATIC = Path(__file__).resolve().parent.parent / "static"

# Consequences shown in the browser by default (a full exome has ~60k records; most are intronic)
SHOWN_CONSEQUENCES = {
    "stop_gained", "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant", "start_lost",
    "stop_lost", "missense_variant", "inframe_insertion", "inframe_deletion", "protein_altering_variant",
    "splice_region_variant", "splice_donor_5th_base_variant", "splice_donor_region_variant",
    "splice_polypyrimidine_tract_variant", "synonymous_variant",
}


class OntologyProvider:
    """Loads the HPO ontology once, on first use (takes ~2 s)."""

    def __init__(self, hpo_dir: Path):
        self.hpo_dir = hpo_dir
        self._ontology = None
        self._lock = threading.Lock()

    def get(self):
        with self._lock:
            if self._ontology is None:
                from wesinterp.hpo import load_ontology
                self._ontology = load_ontology(self.hpo_dir / "hp.obo")
            return self._ontology


class UploadTooLarge(Exception):
    pass


def _save_upload(upload: UploadFile, dest: Path, max_bytes: int | None = None) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    written = 0
    with open(dest, "wb") as fh:
        while chunk := upload.file.read(16 * 1024 * 1024):
            written += len(chunk)
            if max_bytes is not None and written > max_bytes:
                raise UploadTooLarge
            fh.write(chunk)


def _log_tail(job_id: str, n: int = 40) -> str:
    log = job_dir(job_id) / "job.log"
    if not log.exists():
        return ""
    with open(log, "rb") as fh:
        fh.seek(0, 2)
        size = fh.tell()
        fh.seek(max(0, size - 20000))
        lines = fh.read().decode(errors="replace").splitlines()
    return "\n".join(lines[-n:])


def _public(job: dict) -> dict:
    out = dict(job)
    out["hpo_terms"] = [t for t in job["hpo_terms"].split(",") if t]
    out["has_report"] = (job_dir(job["id"]) / "output" / "report.pdf").exists()
    trio = job_dir(job["id"]) / "input" / "trio.json"
    out["trio"] = json.loads(trio.read_text()) if trio.exists() else None
    return out


def shown_results(data: dict, all: bool = False) -> dict:
    """Variants shown in the browser: candidates, P/LP and protein-coding variants with a relevant
    consequence (a full exome has ~100k records, mostly intronic). `total_records` keeps the full count."""
    total = len(data["variants"])
    counts: dict[str, int] = {}
    for v in data["variants"]:
        counts[v["classification"]] = counts.get(v["classification"], 0) + 1
    data["class_counts"] = counts          # counts over ALL records, not just the ones sent to the browser
    if not all:
        in_candidates = {(k, c["gene"]) for c in data.get("candidates", []) for k in c["variants"]}
        data["variants"] = [
            v for v in data["variants"]
            if (f"{v['chrom']}-{v['pos']}-{v['ref']}-{v['alt']}", v["gene"]) in in_candidates
            or v["classification"] in ("Pathogenic", "Likely pathogenic")
            or (v.get("biotype") == "protein_coding" and set(v["consequence"]) & SHOWN_CONSEQUENCES)
        ]
    data["total_records"] = total
    return data


def purge_old_jobs(store: JobStore, ttl_hours: float, keep: set[str] = frozenset()) -> int:
    """Delete finished jobs (database row and files) older than ttl_hours. Returns the number removed."""
    removed = 0
    for job in store.older_than(time.time() - ttl_hours * 3600):
        if job["id"] in keep:
            continue
        shutil.rmtree(job_dir(job["id"]), ignore_errors=True)
        store.delete(job["id"])
        removed += 1
    return removed


def create_app(runner: Runner = run_job, db_path: Path | None = None,
               ontology: OntologyProvider | None = None, start_worker: bool = True,
               public: bool | None = None) -> FastAPI:
    store = JobStore(db_path or C.DB_PATH)
    worker = Worker(store, runner)
    onto = ontology or OntologyProvider(C.HPO_DIR)
    public = C.PUBLIC if public is None else public

    def current_demo() -> dict | None:
        """Most recent demo job that finished or is still on its way (public mode shares one demo result)."""
        for job in store.list(limit=1000):
            if job["sample_id"] == C.DEMO["sample_id"] and job["status"] in ("done", "running", "queued"):
                return job
        return None

    def janitor() -> None:
        while True:
            try:
                demo = current_demo()
                n = purge_old_jobs(store, C.JOB_TTL_HOURS, keep={demo["id"]} if demo else set())
                if n:
                    print(f"[janitor] removed {n} job(s) older than {C.JOB_TTL_HOURS} h", flush=True)
            except Exception:  # noqa: BLE001 - the janitor must never die
                traceback.print_exc()
            time.sleep(3600)

    @asynccontextmanager
    async def lifespan(_app: FastAPI):
        if start_worker:
            worker.start()
            if public:
                threading.Thread(target=janitor, name="janitor", daemon=True).start()
        yield

    app = FastAPI(title="WES Interpretation Platform", version="0.1.0", lifespan=lifespan)
    app.state.store, app.state.worker = store, worker

    def get_job_or_404(job_id: str) -> dict:
        if not re.fullmatch(r"[0-9a-f]{12}", job_id):
            raise HTTPException(404, "Job not found")
        job = store.get(job_id)
        if not job:
            raise HTTPException(404, "Job not found")
        return job

    # ---------------------------------------------------------------- API
    @app.get("/api/health")
    def health():
        return {"status": "ok", "queued": worker.queue.qsize()}

    @app.get("/api/config")
    def ui_config():
        return {"public": public, "modes": ["vcf"] if public else ["vcf", "fastq"],
                "max_vcf_mb": C.MAX_VCF_MB if public else None,
                "max_variants": C.MAX_VARIANTS if public else None,
                "job_ttl_hours": C.JOB_TTL_HOURS if public else None,
                "annotation_note": C.ANNOTATION_NOTE, "spliceai": C.SPLICEAI, "cnv": C.CNV and not public}

    @app.get("/api/hpo/search")
    def hpo_search(q: str, limit: int = 12):
        if len(q.strip()) < 2:
            return []
        return [{"id": tid, "name": name} for tid, name in onto.get().search(q, limit=min(limit, 30))]

    @app.post("/api/jobs", status_code=201)
    def create_job(
        mode: str = Form(...),
        sample_id: str = Form(...),
        sex: str = Form(""),
        indication: str = Form(""),
        hpo_terms: str = Form(""),
        vcf: UploadFile | None = File(None),
        fastq_1: UploadFile | None = File(None),
        fastq_2: UploadFile | None = File(None),
        bed: UploadFile | None = File(None),
        father_id: str = Form(""),
        mother_id: str = Form(""),
    ):
        if mode not in ("vcf", "fastq"):
            raise HTTPException(400, "mode must be 'vcf' or 'fastq'")
        father_id, mother_id = father_id.strip(), mother_id.strip()
        trio = bool(father_id or mother_id)
        if trio:
            if mode != "vcf":
                raise HTTPException(400, "Trio analysis needs a joint VCF of the three samples (VCF input)")
            if not (father_id and mother_id):
                raise HTTPException(400, "Trio analysis: give both the father's and the mother's sample IDs")
            if not (SAMPLE_RE.match(father_id) and SAMPLE_RE.match(mother_id)):
                raise HTTPException(400, "Parent sample IDs: 1-40 letters, digits, '_' or '-'")
            if len({sample_id, father_id, mother_id}) < 3:
                raise HTTPException(400, "Trio analysis: the three sample IDs must differ")
        if public and mode == "fastq":
            raise HTTPException(403, "FASTQ analysis is not available on the hosted demo. "
                                     "Run the pipeline locally (see the GitHub README).")
        if public and worker.queue.qsize() >= C.MAX_QUEUED:
            raise HTTPException(429, "The server is busy. Please try again in a few minutes.")
        if not SAMPLE_RE.match(sample_id):
            raise HTTPException(400, "Sample ID: 1-40 letters, digits, '_' or '-'")
        terms = [t.strip() for t in hpo_terms.split(",") if t.strip()]
        bad = [t for t in terms if not HPO_RE.match(t)]
        if bad:
            raise HTTPException(400, f"Invalid HPO term(s): {', '.join(bad)}")
        if mode == "vcf" and not vcf:
            raise HTTPException(400, "Upload a VCF file")
        if mode == "fastq" and not (fastq_1 and fastq_2):
            raise HTTPException(400, "Upload both FASTQ files (R1 and R2)")

        job = store.create(mode, sample_id, sex[:30], indication[:500], ",".join(terms))
        inp = job_dir(job["id"]) / "input"
        if mode == "vcf":
            try:
                _save_upload(vcf, inp / "input.vcf", C.MAX_VCF_MB * 1024 * 1024 if public else None)
            except UploadTooLarge:
                shutil.rmtree(job_dir(job["id"]), ignore_errors=True)
                store.delete(job["id"])
                raise HTTPException(413, f"The VCF is larger than {C.MAX_VCF_MB} MB. Compress it (.vcf.gz) "
                                         "or keep only exonic variants.") from None
            if trio:
                (inp / "trio.json").write_text(json.dumps({"father": father_id, "mother": mother_id}))
        else:
            _save_upload(fastq_1, inp / "R1.fastq.gz")
            _save_upload(fastq_2, inp / "R2.fastq.gz")
            if bed:
                _save_upload(bed, inp / "targets.bed")
        worker.submit(job["id"])
        return _public(store.get(job["id"]))

    @app.post("/api/demo", status_code=201)
    def create_demo():
        if public and (existing := current_demo()):
            return _public(existing)
        job = store.create("vcf", **C.DEMO)
        inp = job_dir(job["id"]) / "input"
        inp.mkdir(parents=True, exist_ok=True)
        shutil.copy(C.DEMO_VCF, inp / "input.vcf")
        worker.submit(job["id"])
        return _public(job)

    @app.get("/api/jobs")
    def list_jobs(ids: str = ""):
        if not public:
            return [_public(j) for j in store.list()]
        # Hosted mode: a browser only sees the jobs it created (their IDs are kept in localStorage)
        wanted = [i for i in ids.split(",") if re.fullmatch(r"[0-9a-f]{12}", i)][:100]
        return [_public(j) for j in store.get_many(wanted)]

    @app.get("/api/jobs/{job_id}")
    def get_job(job_id: str):
        job = _public(get_job_or_404(job_id))
        job["log_tail"] = _log_tail(job_id)
        return job

    @app.get("/api/jobs/{job_id}/results")
    def get_results(job_id: str, all: bool = False):
        get_job_or_404(job_id)
        path = job_dir(job_id) / "output" / "result.acmg.json"
        if not path.exists():
            raise HTTPException(404, "Results not ready")
        return shown_results(json.loads(path.read_text()), all)

    def _output_file(job_id: str, name: str, media: str):
        get_job_or_404(job_id)
        path = job_dir(job_id) / "output" / name
        if not path.exists():
            raise HTTPException(404, f"{name} not available")
        return FileResponse(path, media_type=media, filename=None if media == "text/html" else name)

    @app.get("/api/jobs/{job_id}/report.pdf")
    def report_pdf(job_id: str):
        job = get_job_or_404(job_id)
        resp = _output_file(job_id, "report.pdf", "application/pdf")
        resp.headers["Content-Disposition"] = f'inline; filename="{job["sample_id"]}_report.pdf"'
        return resp

    @app.get("/api/jobs/{job_id}/report.html")
    def report_html(job_id: str):
        return _output_file(job_id, "report.html", "text/html")

    @app.get("/api/jobs/{job_id}/variants.tsv")
    def variants_tsv(job_id: str):
        return _output_file(job_id, "result.acmg.tsv", "text/tab-separated-values")

    # ---------------------------------------------------------------- frontend
    if STATIC.exists():
        app.mount("/", StaticFiles(directory=STATIC, html=True), name="static")
    return app


app = create_app()
