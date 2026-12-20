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
    ({"mode": "vcf", "sample_id": "S1", "father_id": "F1"}, {"vcf": ("a.vcf", b"x")}, "both the father"),
    ({"mode": "vcf", "sample_id": "S1", "father_id": "F1", "mother_id": "F1"}, {"vcf": ("a.vcf", b"x")}, "must differ"),
    ({"mode": "vcf", "sample_id": "S1", "father_id": "F 1", "mother_id": "M1"}, {"vcf": ("a.vcf", b"x")}, "Parent sample"),
    ({"mode": "fastq", "sample_id": "S1", "father_id": "F1", "mother_id": "M1"},
     {"fastq_1": ("r1.fq.gz", b"x"), "fastq_2": ("r2.fq.gz", b"x")}, "joint VCF"),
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
    assert res["class_counts"] == {"Uncertain significance": 2}           # counts cover hidden records too
    assert len(client.get(f"/api/jobs/{job['id']}/results", params={"all": True}).json()["variants"]) == 2
    assert client.get(f"/api/jobs/{job['id']}/report.pdf").content.startswith(b"%PDF")


def test_trio_job_records_parents(client):
    r = client.post("/api/jobs", data={"mode": "vcf", "sample_id": "KID", "father_id": "DAD", "mother_id": "MUM"},
                    files={"vcf": ("a.vcf", b"##fileformat=VCFv4.2\n")})
    assert r.status_code == 201
    job = _wait(client, r.json()["id"])
    assert job["trio"] == {"father": "DAD", "mother": "MUM"}
    r = client.post("/api/jobs", data={"mode": "vcf", "sample_id": "S1"}, files={"vcf": ("a.vcf", b"x")})
    assert _wait(client, r.json()["id"])["trio"] is None


def test_failed_job_records_error(client):
    r = client.post("/api/jobs", data={"mode": "vcf", "sample_id": "FAILME"}, files={"vcf": ("a.vcf", b"x")})
    job = _wait(client, r.json()["id"])
    assert job["status"] == "failed" and "boom" in job["error"]


def test_unknown_job_404(client):
    assert client.get("/api/jobs/doesnotexist").status_code == 404
    assert client.get("/api/jobs/../../etc").status_code == 404


# ------------------------------------------------------------------ hosted (public) mode

@pytest.fixture
def public_client(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "JOBS_DIR", tmp_path / "jobs")
    monkeypatch.setattr("app.runner.C.JOBS_DIR", tmp_path / "jobs")
    monkeypatch.setattr(C, "MAX_VCF_MB", 1)
    monkeypatch.setattr(C, "DEMO_VCF", _write(tmp_path / "demo.vcf", "##fileformat=VCFv4.2\n"))
    app = create_app(runner=fake_runner, db_path=tmp_path / "jobs.db", ontology=FakeOntology(), public=True)
    with TestClient(app) as c:
        yield c


def _write(path, text):
    path.write_text(text)
    return path


def _submit(client, sample="S1", content=b"##fileformat=VCFv4.2\n"):
    return client.post("/api/jobs", data={"mode": "vcf", "sample_id": sample}, files={"vcf": ("a.vcf", content)})


def test_public_config_and_fastq_blocked(public_client):
    cfg = public_client.get("/api/config").json()
    assert cfg["public"] is True and cfg["modes"] == ["vcf"]
    r = public_client.post("/api/jobs", data={"mode": "fastq", "sample_id": "S1"},
                           files={"fastq_1": ("r1.fq.gz", b"x"), "fastq_2": ("r2.fq.gz", b"x")})
    assert r.status_code == 403


def test_public_upload_size_limit(public_client):
    r = _submit(public_client, content=b"#" * (1024 * 1024 + 10))
    assert r.status_code == 413
    assert public_client.app.state.store.list() == []          # the rejected job leaves nothing behind


def test_public_job_list_is_per_browser(public_client):
    a = _submit(public_client, "A").json()["id"]
    b = _submit(public_client, "B").json()["id"]
    assert public_client.get("/api/jobs").json() == []         # nothing without IDs
    listed = public_client.get("/api/jobs", params={"ids": f"{a},nothex,../x"}).json()
    assert [j["id"] for j in listed] == [a]
    assert b not in {j["id"] for j in listed}


def test_public_demo_is_shared(public_client):
    first = public_client.post("/api/demo").json()["id"]
    _wait(public_client, first)
    assert public_client.post("/api/demo").json()["id"] == first


def test_purge_old_jobs(public_client):
    from app.main import purge_old_jobs
    from app.runner import job_dir
    store = public_client.app.state.store
    old = _wait(public_client, _submit(public_client, "OLD").json()["id"])
    keep = _wait(public_client, _submit(public_client, "KEEP").json()["id"])
    assert job_dir(old["id"]).exists()
    assert purge_old_jobs(store, ttl_hours=-1, keep={keep["id"]}) == 1
    assert store.get(old["id"]) is None and not job_dir(old["id"]).exists()
    assert store.get(keep["id"]) is not None
