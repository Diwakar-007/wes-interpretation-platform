"""API tests with a fake runner (no bioinformatics tools needed)."""

import json
import time

import pytest
from fastapi.testclient import TestClient

from app import config as C
from app.main import create_app


class FakeOntology:
    def get(self):
        class O:
            def search(self, q, limit=12):
                return [("HP:0001250", "Seizure")] if "seiz" in q.lower() else []
        return O()


def fake_runner(job, progress):
    progress("Doing things", 0.5)
    out = C.JOBS_DIR / job["id"] / "output"
    out.mkdir(parents=True, exist_ok=True)
    (out / "result.acmg.json").write_text(json.dumps({
        "patient_terms": [], "candidates": [],
        "variants": [
            {"chrom": "chr1", "pos": 1, "ref": "A", "alt": "T", "gene": "G", "biotype": "protein_coding",
             "consequence": ["missense_variant"], "classification": "Uncertain significance"},
            {"chrom": "chr1", "pos": 2, "ref": "A", "alt": "T", "gene": "G", "biotype": "protein_coding",
             "consequence": ["intron_variant"], "classification": "Uncertain significance"},
        ]}))
    (out / "report.pdf").write_bytes(b"%PDF-1.4 fake")
    if job["sample_id"] == "FAILME":
        raise RuntimeError("boom")


@pytest.fixture
def client(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "JOBS_DIR", tmp_path / "jobs")
    monkeypatch.setattr("app.runner.C.JOBS_DIR", tmp_path / "jobs")
    app = create_app(runner=fake_runner, db_path=tmp_path / "jobs.db", ontology=FakeOntology())
    with TestClient(app) as c:
        yield c


def _wait(client, job_id, timeout=5):
    end = time.time() + timeout
    while time.time() < end:
        job = client.get(f"/api/jobs/{job_id}").json()
        if job["status"] in ("done", "failed"):
            return job
        time.sleep(0.05)
    raise AssertionError("job did not finish")


def test_health(client):
    assert client.get("/api/health").json()["status"] == "ok"


def test_hpo_search(client):
    assert client.get("/api/hpo/search", params={"q": "seizure"}).json() == [{"id": "HP:0001250", "name": "Seizure"}]
    assert client.get("/api/hpo/search", params={"q": "s"}).json() == []


@pytest.mark.parametrize("data,files,msg", [
    ({"mode": "vcf", "sample_id": "bad id!"}, {"vcf": ("a.vcf", b"x")}, "Sample ID"),
    ({"mode": "vcf", "sample_id": "S1", "hpo_terms": "HP:1"}, {"vcf": ("a.vcf", b"x")}, "Invalid HPO"),
    ({"mode": "vcf", "sample_id": "S1"}, {}, "Upload a VCF"),
    ({"mode": "fastq", "sample_id": "S1"}, {"fastq_1": ("r1.fq.gz", b"x")}, "both FASTQ"),
    ({"mode": "bam", "sample_id": "S1"}, {}, "mode must be"),
])
def test_validation(client, data, files, msg):
    r = client.post("/api/jobs", data=data, files=files)
    assert r.status_code == 400 and msg in r.json()["detail"]


def test_job_lifecycle_and_results_filter(client):
    r = client.post("/api/jobs", data={"mode": "vcf", "sample_id": "S1", "hpo_terms": "HP:0001250"},
                    files={"vcf": ("a.vcf", b"##fileformat=VCFv4.2\n")})
    assert r.status_code == 201
    job = _wait(client, r.json()["id"])
    assert job["status"] == "done" and job["has_report"] and job["hpo_terms"] == ["HP:0001250"]
    res = client.get(f"/api/jobs/{job['id']}/results").json()
    assert len(res["variants"]) == 1 and res["total_records"] == 2       # intron variant hidden by default
    assert len(client.get(f"/api/jobs/{job['id']}/results", params={"all": True}).json()["variants"]) == 2
    assert client.get(f"/api/jobs/{job['id']}/report.pdf").content.startswith(b"%PDF")


def test_failed_job_records_error(client):
    r = client.post("/api/jobs", data={"mode": "vcf", "sample_id": "FAILME"}, files={"vcf": ("a.vcf", b"x")})
    job = _wait(client, r.json()["id"])
    assert job["status"] == "failed" and "boom" in job["error"]


def test_unknown_job_404(client):
    assert client.get("/api/jobs/doesnotexist").status_code == 404
    assert client.get("/api/jobs/../../etc").status_code == 404
