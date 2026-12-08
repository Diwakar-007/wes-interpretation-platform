"""Job storage (SQLite) and a single background worker thread.

One job runs at a time: a laptop cannot run two exomes in parallel, and a queue is
simple to reason about. Jobs survive a server restart: queued jobs are re-queued and
jobs that were running are marked as interrupted.
"""

from __future__ import annotations

import queue
import sqlite3
import threading
import time
import traceback
import uuid
from collections.abc import Callable
from pathlib import Path

SCHEMA = """
CREATE TABLE IF NOT EXISTS jobs (
    id          TEXT PRIMARY KEY,
    created     REAL NOT NULL,
    finished    REAL,
    mode        TEXT NOT NULL,          -- 'vcf' or 'fastq'
    sample_id   TEXT NOT NULL,
    sex         TEXT DEFAULT '',
    indication  TEXT DEFAULT '',
    hpo_terms   TEXT DEFAULT '',        -- comma-separated HPO IDs
    status      TEXT NOT NULL,          -- queued / running / done / failed
    step        TEXT DEFAULT '',
    progress    REAL DEFAULT 0,
    error       TEXT DEFAULT ''
)
"""
FIELDS = ("finished", "status", "step", "progress", "error")


class JobStore:
    def __init__(self, db_path: Path):
        db_path.parent.mkdir(parents=True, exist_ok=True)
        self.db_path = db_path
        self._lock = threading.Lock()
        with self._conn() as c:
            c.execute(SCHEMA)

    def _conn(self) -> sqlite3.Connection:
        conn = sqlite3.connect(self.db_path, timeout=10)
        conn.row_factory = sqlite3.Row
        return conn

    def create(self, mode: str, sample_id: str, sex: str = "", indication: str = "", hpo_terms: str = "") -> dict:
        job_id = uuid.uuid4().hex[:12]
        with self._lock, self._conn() as c:
            c.execute("INSERT INTO jobs (id, created, mode, sample_id, sex, indication, hpo_terms, status, step) "
                      "VALUES (?, ?, ?, ?, ?, ?, ?, 'queued', 'Waiting in queue')",
                      (job_id, time.time(), mode, sample_id, sex, indication, hpo_terms))
        return self.get(job_id)

    def update(self, job_id: str, **fields) -> None:
        cols = [k for k in fields if k in FIELDS]
        if not cols:
            return
        with self._lock, self._conn() as c:
            c.execute(f"UPDATE jobs SET {', '.join(f'{k} = ?' for k in cols)} WHERE id = ?",
                      [fields[k] for k in cols] + [job_id])

    def get(self, job_id: str) -> dict | None:
        with self._conn() as c:
            row = c.execute("SELECT * FROM jobs WHERE id = ?", (job_id,)).fetchone()
        return dict(row) if row else None

    def list(self, limit: int = 100) -> list[dict]:
        with self._conn() as c:
            rows = c.execute("SELECT * FROM jobs ORDER BY created DESC LIMIT ?", (limit,)).fetchall()
        return [dict(r) for r in rows]

    def get_many(self, job_ids: list[str]) -> list[dict]:
        if not job_ids:
            return []
        with self._conn() as c:
            rows = c.execute(f"SELECT * FROM jobs WHERE id IN ({','.join('?' * len(job_ids))}) "
                             "ORDER BY created DESC", job_ids).fetchall()
        return [dict(r) for r in rows]

    def older_than(self, cutoff: float) -> list[dict]:
        with self._conn() as c:
            rows = c.execute("SELECT * FROM jobs WHERE created < ? AND status IN ('done', 'failed')",
                             (cutoff,)).fetchall()
        return [dict(r) for r in rows]

    def delete(self, job_id: str) -> None:
        with self._lock, self._conn() as c:
            c.execute("DELETE FROM jobs WHERE id = ?", (job_id,))


# runner(job, report_progress) -> None ; report_progress(step_label, fraction_0_to_1)
Runner = Callable[[dict, Callable[[str, float], None]], None]


class Worker:
    def __init__(self, store: JobStore, runner: Runner):
        self.store = store
        self.runner = runner
        self.queue: queue.Queue[str] = queue.Queue()
        self._thread: threading.Thread | None = None

    def start(self) -> None:
        if self._thread and self._thread.is_alive():
            return
        for job in self.store.list(limit=1000):
            if job["status"] == "running":
                self.store.update(job["id"], status="failed", error="Interrupted by a server restart",
                                  finished=time.time())
        for job in sorted(self.store.list(limit=1000), key=lambda j: j["created"]):
            if job["status"] == "queued":
                self.queue.put(job["id"])
        self._thread = threading.Thread(target=self._loop, name="job-worker", daemon=True)
        self._thread.start()

    def submit(self, job_id: str) -> None:
        self.queue.put(job_id)

    def _loop(self) -> None:
        while True:
            job_id = self.queue.get()
            job = self.store.get(job_id)
            if not job or job["status"] != "queued":
                continue
            self.store.update(job_id, status="running", step="Starting", progress=0.01)

            def report(step: str, fraction: float, _id: str = job_id) -> None:
                self.store.update(_id, step=step, progress=round(min(max(fraction, 0), 1), 3))

            try:
                self.runner(job, report)
                self.store.update(job_id, status="done", step="Complete", progress=1.0, finished=time.time())
            except Exception as exc:  # noqa: BLE001 - any failure must be recorded on the job
                traceback.print_exc()
                self.store.update(job_id, status="failed", error=str(exc)[:500], finished=time.time())
