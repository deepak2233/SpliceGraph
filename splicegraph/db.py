"""Transactional batch persistence shared by SQLite and PostgreSQL."""

from __future__ import annotations

import json
import sqlite3
import time
from collections import Counter
from contextlib import contextmanager
from pathlib import Path
from uuid import uuid4

SCHEMA_VERSION = 2
SCHEMA = (
    "CREATE TABLE IF NOT EXISTS schema_version (version INTEGER PRIMARY KEY)",
    """CREATE TABLE IF NOT EXISTS jobs (
       id TEXT PRIMARY KEY, owner TEXT NOT NULL, idem TEXT, request_hash TEXT NOT NULL,
       release_id TEXT NOT NULL, genome_build TEXT NOT NULL, tissue TEXT NOT NULL,
       assay TEXT NOT NULL, state TEXT NOT NULL CHECK(state IN ('queued','running','completed','failed')),
       total INTEGER NOT NULL, complete INTEGER NOT NULL DEFAULT 0,
       created_at DOUBLE PRECISION NOT NULL, available_at DOUBLE PRECISION NOT NULL,
       started_at DOUBLE PRECISION, finished_at DOUBLE PRECISION, lease_until DOUBLE PRECISION,
       lease_token TEXT, attempts INTEGER NOT NULL DEFAULT 0, error TEXT,
       budget INTEGER NOT NULL DEFAULT 20 CHECK(budget BETWEEN 1 AND 4000),
       assay_targets TEXT NOT NULL DEFAULT '[]', request_format INTEGER NOT NULL DEFAULT 2,
       UNIQUE(owner, idem))""",
    """CREATE TABLE IF NOT EXISTS job_items (
       job_id TEXT NOT NULL REFERENCES jobs(id) ON DELETE CASCADE,
       ordinal INTEGER NOT NULL, allele TEXT, input_error TEXT, result TEXT,
       bucket INTEGER, score DOUBLE PRECISION, PRIMARY KEY(job_id, ordinal))""",
    "CREATE INDEX IF NOT EXISTS ready_jobs ON jobs(state, available_at, lease_until)",
    "CREATE INDEX IF NOT EXISTS jobs_owner_created ON jobs(owner,created_at)",
    "CREATE INDEX IF NOT EXISTS results_rank ON job_items(job_id,bucket,score DESC,ordinal)",
    """CREATE TABLE IF NOT EXISTS research_observations (
       job_id TEXT NOT NULL, ordinal INTEGER NOT NULL, id TEXT NOT NULL,
       body TEXT NOT NULL, recorded_at DOUBLE PRECISION NOT NULL,
       PRIMARY KEY(job_id,ordinal,id),
       FOREIGN KEY(job_id,ordinal) REFERENCES job_items(job_id,ordinal) ON DELETE CASCADE)""",
)
BUCKETS = {"ranked": 0, "direct_review": 1, "manual_review": 2, "rejected": 3}


class JobConflict(Exception):
    pass


class JobQuota(Exception):
    pass


class LeaseLost(Exception):
    pass


class ObservationUnavailable(Exception):
    pass


class Database:
    def __init__(self, url):
        self.url = url
        self.postgres = url.startswith(("postgresql://", "postgres://"))
        if not self.postgres:
            if not url.startswith("sqlite:///") or not url[len("sqlite:///") :]:
                raise ValueError("Expected sqlite:///path or a PostgreSQL URL")
            self.path = Path(url[len("sqlite:///") :]).resolve()
            self.path.parent.mkdir(parents=True, exist_ok=True)

    @contextmanager
    def connect(self, *, write=False):
        if self.postgres:
            import psycopg
            from psycopg.rows import dict_row

            connection = psycopg.connect(self.url, autocommit=True, row_factory=dict_row, connect_timeout=5)
        else:
            connection = sqlite3.connect(self.path, timeout=8, isolation_level=None)
            connection.row_factory = sqlite3.Row
            connection.execute("PRAGMA foreign_keys=ON")
            connection.execute("PRAGMA busy_timeout=8000")
        begun = False
        try:
            if write:
                connection.execute("BEGIN" if self.postgres else "BEGIN IMMEDIATE")
                begun = True
            yield connection
            if write:
                connection.execute("COMMIT")
        except BaseException:
            if begun:
                connection.execute("ROLLBACK")
            raise
        finally:
            connection.close()

    def sql(self, conn, query, args=()):
        return conn.execute(query.replace("?", "%s") if self.postgres else query, args)

    def clock(self, conn):
        if not self.postgres:
            return time.time()
        return conn.execute(
            "SELECT EXTRACT(EPOCH FROM clock_timestamp())::double precision AS now"
        ).fetchone()["now"]

    def initialize(self):
        if not self.postgres:
            with self.connect() as connection:
                connection.execute("PRAGMA journal_mode=WAL")
        with self.connect(write=True) as conn:
            if self.postgres:
                conn.execute("SELECT pg_advisory_xact_lock(286180563)")
            for statement in SCHEMA:
                conn.execute(statement)
            versions = [row["version"] for row in conn.execute("SELECT version FROM schema_version")]
            if not versions:
                self.sql(conn, "INSERT INTO schema_version(version) VALUES(?)", (SCHEMA_VERSION,))
            elif versions == [1]:
                conn.execute("ALTER TABLE jobs ADD COLUMN budget INTEGER NOT NULL DEFAULT 20 CHECK(budget BETWEEN 1 AND 4000)")
                conn.execute("ALTER TABLE jobs ADD COLUMN assay_targets TEXT NOT NULL DEFAULT '[]'")
                conn.execute("ALTER TABLE jobs ADD COLUMN request_format INTEGER NOT NULL DEFAULT 1")
                self.sql(conn, "UPDATE schema_version SET version=?", (SCHEMA_VERSION,))
            elif versions != [SCHEMA_VERSION]:
                raise ValueError(f"Unsupported job database schema, expected {SCHEMA_VERSION}")

    def healthy(self):
        with self.connect() as conn:
            versions = [row["version"] for row in conn.execute("SELECT version FROM schema_version")]
            return versions == [SCHEMA_VERSION]

    def submit(self, owner, idem, request_hash, release, build, tissue, assay, variants, *,
               quota, budget=20, assay_targets=(), legacy_hash=None):
        with self.connect(write=True) as conn:
            if self.postgres:
                self.sql(conn, "SELECT pg_advisory_xact_lock(hashtext(?))", (owner,))
            issued = self.clock(conn)
            if idem is not None:
                job = self.sql(conn, "SELECT * FROM jobs WHERE owner=? AND idem=?", (owner, idem)).fetchone()
                if job is not None:
                    key = legacy_hash if job["request_format"] == 1 else request_hash
                    if job["request_hash"] != key:
                        raise JobConflict
                    return dict(job), False
            active = self.sql(
                conn,
                "SELECT count(*) AS n FROM jobs WHERE owner=? AND created_at>?",
                (owner, issued - 24 * 3600),
            ).fetchone()["n"]
            if active >= quota:
                raise JobQuota
            job_id = uuid4().hex
            self.sql(
                conn,
                """INSERT INTO jobs(id,owner,idem,request_hash,release_id,genome_build,tissue,assay,
                  state,total,created_at,available_at,budget,assay_targets,request_format)
                  VALUES(?,?,?,?,?,?,?,?,'queued',?,?,?,?,?,2)""",
                (
                    job_id,
                    owner,
                    idem,
                    request_hash,
                    release,
                    build,
                    tissue,
                    assay,
                    len(variants),
                    issued,
                    issued,
                    budget,
                    json.dumps(assay_targets, separators=(",", ":")),
                ),
            )
            query = "INSERT INTO job_items(job_id,ordinal,allele,input_error) VALUES(?,?,?,?)"
            rows = [(job_id, i, key, error) for i, (key, error) in enumerate(variants, 1)]
            with conn.cursor() if self.postgres else closing_cursor(conn) as cur:
                cur.executemany(query.replace("?", "%s") if self.postgres else query, rows)
            return dict(self.sql(conn, "SELECT * FROM jobs WHERE id=?", (job_id,)).fetchone()), True

    def by_key(self, owner, idem):
        if idem is None:
            return None
        with self.connect() as conn:
            row = self.sql(conn, "SELECT * FROM jobs WHERE owner=? AND idem=?", (owner, idem)).fetchone()
            return dict(row) if row is not None else None

    def get(self, owner, job_id):
        with self.connect() as conn:
            row = self.sql(conn, "SELECT * FROM jobs WHERE owner=? AND id=?", (owner, job_id)).fetchone()
            return dict(row) if row is not None else None

    def list(self, owner, limit):
        with self.connect() as conn:
            return [
                dict(row)
                for row in self.sql(
                    conn,
                    "SELECT * FROM jobs WHERE owner=? ORDER BY created_at DESC,id DESC LIMIT ?",
                    (owner, limit),
                )
            ]

    def results(self, owner, job_id, offset, limit, status=None):
        sql = """SELECT i.result, i.bucket, j.state, j.budget,
                   row_number() OVER (PARTITION BY i.bucket ORDER BY i.score DESC NULLS LAST,i.allele NULLS LAST,i.ordinal) AS rank
                 FROM job_items i JOIN jobs j ON i.job_id=j.id
                 WHERE j.id=? AND j.owner=? AND i.result IS NOT NULL"""
        count_sql = """SELECT count(*) AS n FROM job_items i JOIN jobs j ON i.job_id=j.id
                       WHERE j.id=? AND j.owner=? AND i.result IS NOT NULL"""
        params = [job_id, owner]
        if status:
            sql += " AND i.bucket=?"
            count_sql += " AND i.bucket=?"
            params.append(BUCKETS[status])
        sql += " ORDER BY i.bucket,i.score DESC NULLS LAST,i.allele NULLS LAST,i.ordinal LIMIT ? OFFSET ?"
        with self.connect() as conn:
            count = self.sql(conn, count_sql, params).fetchone()["n"]
            rows = []
            for row in self.sql(conn, sql, [*params, limit, offset]):
                rank = row["rank"] if row["bucket"] == BUCKETS["ranked"] else None
                slot = rank if rank and row["state"] == "completed" and rank <= row["budget"] else None
                rows.append({**json.loads(row["result"]), "rank": rank, "lab_slot": slot})
            return rows, count

    def allocation(self, owner, job_id, budget):
        with self.connect() as conn:
            counts = self.sql(conn, """SELECT COUNT(*) AS n FROM job_items i JOIN jobs j ON i.job_id=j.id
                WHERE i.job_id=? AND j.owner=? AND i.bucket=?""",
                              (job_id, owner, BUCKETS["ranked"])).fetchone()["n"]
        return {"budget": budget, "eligible": counts, "allocated": min(budget, counts),
                "unfilled": max(0, budget - counts)}

    def record_observation(self, owner, job_id, ordinal, observation_id, data):
        body = json.dumps(data, allow_nan=False, sort_keys=True, separators=(",", ":"))
        with self.connect(write=True) as conn:
            lock = " FOR UPDATE OF i" if self.postgres else ""
            target = self.sql(conn, """SELECT i.result FROM job_items i JOIN jobs j ON i.job_id=j.id
                WHERE i.job_id=? AND i.ordinal=? AND j.owner=? AND j.state='completed'""" + lock,
                              (job_id, ordinal, owner)).fetchone()
            if not target or not target["result"]:
                raise ObservationUnavailable
            variant = json.loads(target["result"])
            if variant["status"] == "rejected" or variant.get("reference_status") == "unavailable":
                raise ObservationUnavailable
            event = data.get("junction")
            chrom = str(variant["variant"]).split(":", 1)[0]
            if event and event["chrom"] != chrom:
                raise ObservationUnavailable
            existing = self.sql(conn, """SELECT body,recorded_at FROM research_observations
                WHERE job_id=? AND ordinal=? AND id=?""", (job_id, ordinal, observation_id)).fetchone()
            if existing:
                if existing["body"] != body:
                    raise JobConflict
                return existing["recorded_at"], False
            recorded_at = self.clock(conn)
            self.sql(conn, "INSERT INTO research_observations VALUES(?,?,?,?,?)",
                     (job_id, ordinal, observation_id, body, recorded_at))
            return recorded_at, True

    def observations(self, owner, job_id, limit, offset):
        with self.connect() as conn:
            return [dict(row) for row in self.sql(conn, """SELECT o.ordinal,o.id,o.body,o.recorded_at
                FROM research_observations o JOIN jobs j ON j.id=o.job_id
                WHERE j.id=? AND j.owner=? ORDER BY o.recorded_at,o.ordinal,o.id LIMIT ? OFFSET ?""",
                                                 (job_id, owner, limit, offset))]

    def claim(self, lease_seconds, max_attempts):
        with self.connect(write=True) as conn:
            now = self.clock(conn)
            self.sql(
                conn,
                """UPDATE jobs SET state='failed',error='worker_attempts_exhausted',
                        finished_at=?,lease_until=NULL,lease_token=NULL
                        WHERE state='running' AND lease_until<? AND attempts>=?""",
                (now, now, max_attempts),
            )
            query = """SELECT * FROM jobs WHERE
                       (state='queued' AND available_at<=?) OR (state='running' AND lease_until<?)
                       ORDER BY created_at,id LIMIT 1"""
            if self.postgres:
                query += " FOR UPDATE SKIP LOCKED"
            row = self.sql(conn, query, (now, now)).fetchone()
            if row is None:
                return None
            token = uuid4().hex
            self.sql(
                conn,
                """UPDATE jobs SET state='running',started_at=COALESCE(started_at,?),
                           lease_until=?,lease_token=?,attempts=attempts+1 WHERE id=?""",
                (now, now + lease_seconds, token, row["id"]),
            )
            job = dict(row)
            job.update(lease_token=token, attempts=row["attempts"] + 1)
            return job

    def pending(self, job_id, limit):
        with self.connect() as conn:
            return [
                dict(row)
                for row in self.sql(
                    conn,
                    "SELECT * FROM job_items WHERE job_id=? AND result IS NULL ORDER BY ordinal LIMIT ?",
                    (job_id, limit),
                )
            ]

    def lock_current_lease(self, conn, job):
        query = """SELECT lease_until,complete,total FROM jobs
                   WHERE id=? AND state='running' AND lease_token=?"""
        if self.postgres:
            query += " FOR UPDATE"
        row = self.sql(conn, query, (job["id"], job["lease_token"])).fetchone()
        now = self.clock(conn)
        if row is None or row["lease_until"] < now:
            raise LeaseLost
        return row, now

    def progress(self, job, results, lease_seconds):
        with self.connect(write=True) as conn:
            lease, now = self.lock_current_lease(conn, job)
            added = 0
            for result in results:
                added += self.sql(
                    conn,
                    """UPDATE job_items SET result=?,bucket=?,score=?
                            WHERE job_id=? AND ordinal=? AND result IS NULL""",
                    (
                        json.dumps(result, separators=(",", ":"), allow_nan=False),
                        BUCKETS[result["status"]],
                        result["ranking_score"],
                        job["id"],
                        result["ordinal"],
                    ),
                ).rowcount
            complete = lease["complete"] + added
            if complete == lease["total"]:
                self.sql(
                    conn,
                    """UPDATE jobs SET state='completed',complete=?,finished_at=?,error=NULL,
                                  lease_token=NULL,lease_until=NULL WHERE id=?""",
                    (complete, now, job["id"]),
                )
                return True
            self.sql(
                conn,
                "UPDATE jobs SET complete=?,lease_until=? WHERE id=?",
                (complete, now + lease_seconds, job["id"]),
            )
            if not added:
                raise RuntimeError("Job has no pending records and is incomplete")
            return False

    def fail(self, job, max_attempts, code):
        with self.connect(write=True) as conn:
            _, now = self.lock_current_lease(conn, job)
            exhausted = job["attempts"] >= max_attempts
            self.sql(
                conn,
                """UPDATE jobs SET state=?,available_at=?,finished_at=?,lease_until=NULL,
                             lease_token=NULL,error=? WHERE id=?""",
                (
                    "failed" if exhausted else "queued",
                    now + min(60, 2 ** job["attempts"]),
                    now if exhausted else None,
                    code,
                    job["id"],
                ),
            )

    def purge(self, days):
        if days < 1:
            raise ValueError("Retention days must be positive")
        with self.connect(write=True) as conn:
            return self.sql(
                conn,
                "DELETE FROM jobs WHERE state IN ('failed','completed') AND finished_at<?",
                (self.clock(conn) - days * 86400,),
            ).rowcount

    def metrics(self):
        with self.connect() as conn:
            states = {
                row["state"]: row["n"]
                for row in conn.execute("SELECT state,count(*) AS n FROM jobs GROUP BY state")
            }
            rows = list(
                conn.execute("""SELECT created_at,started_at,finished_at,total,release_id FROM jobs
                                  WHERE state='completed' ORDER BY finished_at DESC LIMIT 2000""")
            )
        states = Counter(states)
        counts = Counter(row["release_id"] for row in rows)
        queue = sorted(row["started_at"] - row["created_at"] for row in rows)
        duration = sorted(row["finished_at"] - row["started_at"] for row in rows)
        elapsed = sum(duration)
        return {
            "jobs_by_state": {k: states[k] for k in ("queued", "running", "completed", "failed")},
            "recent_completed_by_release": dict(counts),
            "completed_sample": len(rows),
            "p95_queue_seconds": queue[int(0.95 * (len(rows) - 1))] if rows else None,
            "p95_worker_seconds": duration[int(0.95 * (len(rows) - 1))] if rows else None,
            "items_per_worker_second": sum(row["total"] for row in rows) / elapsed if elapsed else None,
        }


@contextmanager
def closing_cursor(connection):
    cursor = connection.cursor()
    try:
        yield cursor
    finally:
        cursor.close()
