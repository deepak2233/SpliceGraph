"""HTTP entry points for the reviewer and research clients."""

from __future__ import annotations

import csv
import re
import time
from contextlib import asynccontextmanager
from datetime import datetime, timezone
from hashlib import sha256
from io import StringIO
from pathlib import Path
from secrets import token_urlsafe
from typing import Annotated, Literal
from uuid import uuid4

from fastapi import FastAPI, HTTPException, Query, Request, Response
from fastapi.responses import FileResponse, JSONResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, ConfigDict, Field, ValidationError, model_validator
from starlette.concurrency import run_in_threadpool

from . import __version__
from .config import Keys, Principal, Settings
from .db import BUCKETS, Database, JobConflict, JobQuota
from .genome import Allele, read_vcf
from .release import Releases, json_encode
from .worker import score_item

STATIC = Path(__file__).resolve().parent / "static"
TOKEN = re.compile(r"[A-Za-z0-9_\-]{43}")
IDEM = re.compile(r"[A-Za-z0-9_.\-]{8,100}")
IDENTIFIER = re.compile(r"[a-f0-9]{32}")
Status = Literal["ranked", "direct_review", "manual_review", "rejected"]
MAX_HOSTED_BATCH = 200


class JobRequest(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True)
    genome_build: Literal["GRCh37", "GRCh38"] = "GRCh38"
    tissue: Literal["blood", "fibroblasts", "k562", "hepg2", "hek293t", "reporter_cells"] = "blood"
    assay: Literal["targeted_rna", "bulk_rnaseq", "reporter"] = "targeted_rna"
    variants: list[Annotated[str, Field(max_length=100)]] | None = None
    vcf: str | None = None

    @model_validator(mode="after")
    def request_contract(self):
        if (self.variants is None) == (self.vcf is None):
            raise ValueError("Submit either variants or vcf")
        if self.variants == []:
            raise ValueError("A job needs an allele")
        samples = {"blood", "fibroblasts"}
        if (self.assay == "reporter") == (self.tissue in samples):
            raise ValueError("Select a tissue or cell type appropriate for the assay")
        return self


def iso(ts):
    return datetime.fromtimestamp(ts, timezone.utc).isoformat() if ts is not None else None


def public_job(job):
    return {
        k: job[k]
        for k in (
            "id",
            "state",
            "genome_build",
            "release_id",
            "tissue",
            "assay",
            "complete",
            "total",
            "attempts",
            "error",
        )
    } | {name: iso(job[name]) for name in ("created_at", "started_at", "finished_at")}


def normalize_entries(job, release, maximum):
    raw = read_vcf(job.vcf, maximum) if job.vcf is not None else job.variants
    if len(raw) > maximum:
        raise ValueError("too_many_alleles")
    inputs = []
    seen = set()
    with release.connect() as conn:
        for entry in raw:
            try:
                input_allele = Allele.parse(entry).key
                canonical, _ = release.load_allele(conn, input_allele, job.genome_build)
            except ValueError as error:
                inputs.append((None, str(error)))
                continue
            if canonical.key in seen:
                inputs.append((input_allele, "duplicate_allele"))
                continue
            seen.add(canonical.key)
            inputs.append((input_allele, None))
    return inputs


def escaped_csv(value):
    text = "" if value is None else str(value)
    if (
        text.startswith(("=", "+", "@", "\r", "\t"))
        or text.startswith("-")
        and not isinstance(value, (float, int))
    ):
        return "'" + text
    return text


def csv_results(rows):
    columns = (
        "rank",
        "variant",
        "gene",
        "transcript",
        "status",
        "reason",
        "ranking_score",
        "probability",
        "score_scope",
        "assay",
        "tissue",
        "release_id",
        "evidence_rows",
    )
    buffer = StringIO()
    out = csv.writer(buffer)
    out.writerow(columns)
    for row in rows:
        evidence_rows = " | ".join(
            f"{citation['source']}/{citation['source_row']}"
            for item in row["evidence"]
            for citation in item.get("source_records", [item])
        )
        out.writerow([escaped_csv(row.get(c) if c != "evidence_rows" else evidence_rows) for c in columns])
    return buffer.getvalue()


async def read_batch(request, max_body):
    if request.headers.get("content-type", "").partition(";")[0].lower() != "application/json":
        raise HTTPException(415, "application_json_required")
    content = bytearray()
    async for block in request.stream():
        if len(content) + len(block) > max_body:
            raise HTTPException(413, "request_too_large")
        content.extend(block)
    try:
        return JobRequest.model_validate_json(content)
    except ValidationError as error:
        detail = [
            {"field": ".".join(map(str, x["loc"])), "type": x["type"]}
            for x in error.errors(include_input=False, include_context=False, include_url=False)[:10]
        ]
        raise HTTPException(422, detail) from None


def analyze_inline(release, body, maximum):
    now = time.time()
    inputs = normalize_entries(body, release, maximum)
    job = {
        "id": uuid4().hex,
        "release_id": release.release_id,
        "genome_build": body.genome_build,
        "tissue": body.tissue,
        "assay": body.assay,
        "state": "completed",
        "attempts": 1,
        "error": None,
        "created_at": now,
        "started_at": now,
        "total": len(inputs),
        "complete": len(inputs),
    }
    with release.connect() as conn:
        rows = [
            score_item(release, conn, job, {"ordinal": i, "allele": allele, "input_error": error})
            for i, (allele, error) in enumerate(inputs, start=1)
        ]
    rows.sort(
        key=lambda row: (
            BUCKETS[row["status"]],
            -(row["ranking_score"] or 0),
            row["input_variant"] is None,
            row["input_variant"] or "",
            row["ordinal"],
        )
    )
    for i, row in enumerate(rows, start=1):
        row["rank"] = i if row["status"] == "ranked" else None
    job["finished_at"] = time.time()
    return {"job": public_job(job), "results": rows, "csv": csv_results(rows)}


def create_app(settings=None):
    settings = settings or Settings.from_env()
    hosted = settings.mode == "hosted"
    db = None if hosted else Database(settings.database_url)
    releases = Releases(settings.release_root, settings.trust_key)
    keys = Keys(settings.keys_path)
    cookie_name = "splicegraph_session"

    @asynccontextmanager
    async def lifespan(_):
        if db is not None:
            await run_in_threadpool(db.initialize)
        await run_in_threadpool(releases.get, settings.active_release)
        yield

    app = FastAPI(title="SpliceGraph", version=__version__, lifespan=lifespan, docs_url=None, redoc_url=None)

    @app.middleware("http")
    async def boundary(request, call_next):
        if settings.mode == "demo":
            cookie = request.cookies.get(cookie_name, "")
            new_cookie = not TOKEN.fullmatch(cookie)
            request.state.demo_id = token_urlsafe(32) if new_cookie else cookie
        response = await call_next(request)
        response.headers["Content-Security-Policy"] = (
            "default-src 'self'; style-src 'self'; script-src 'self'; img-src 'self' data:; "
            "object-src 'none'; base-uri 'none'; frame-ancestors 'none'; form-action 'self'"
        )
        response.headers["X-Content-Type-Options"] = "nosniff"
        response.headers["Referrer-Policy"] = "no-referrer"
        if settings.mode != "demo":
            response.headers["Strict-Transport-Security"] = "max-age=31536000"
        if request.url.path.startswith("/v1/"):
            response.headers["Cache-Control"] = "no-store"
        if settings.mode == "demo" and new_cookie:
            response.set_cookie(
                cookie_name,
                request.state.demo_id,
                max_age=86400,
                httponly=True,
                samesite="strict",
                secure=request.url.scheme == "https",
            )
        return response

    def principal(request):
        if settings.mode == "demo":
            return Principal("demo." + request.state.demo_id)
        scheme, _, token = request.headers.get("Authorization", "").partition(" ")
        actor = keys.authenticate(token) if scheme.lower() == "bearer" else None
        if actor is None:
            raise HTTPException(
                401, "invalid_or_missing_workspace_key", headers={"WWW-Authenticate": "Bearer"}
            )
        return actor

    def find_job(owner, ident):
        if IDENTIFIER.fullmatch(ident) is None:
            raise HTTPException(404, "job_not_found")
        job = db.get(owner, ident)
        if job is None:
            raise HTTPException(404, "job_not_found")
        return job

    @app.get("/", include_in_schema=False)
    def homepage():
        return FileResponse(STATIC / "index.html", headers={"Cache-Control": "no-cache"})

    @app.get("/health/live")
    def live():
        return {"status": "ok"}

    @app.get("/health/ready")
    def ready():
        try:
            loaded = releases.get(settings.active_release)
            if db is not None and not db.healthy():
                raise ValueError("schema_unavailable")
        except Exception:
            return JSONResponse({"status": "unavailable"}, status_code=503)
        return {"status": "ready", "release_id": loaded.release_id}

    @app.get("/v1/release")
    def release_info():
        release = releases.get(settings.active_release)
        m = release.manifest
        return {
            "release_id": release.release_id,
            "annotation": m["annotation"],
            "reference": m["reference"],
            "observed_catalog_alleles": m["observed_catalog_alleles"],
            "cohorts": m["cohorts"],
            "policy": m["policy"],
            "mode": settings.mode,
            "max_batch_variants": min(settings.max_variants, MAX_HOSTED_BATCH)
            if hosted
            else settings.max_variants,
            "probability_available": release.training["calibration_serving"],
            "external_scores_loaded": m["external_scores_sha256"] is not None,
            "coverage_loaded": m["coverage_sha256"] is not None,
            "tissue_reference_junctions": m["tissue_reference_junctions"],
        }

    @app.get("/v1/examples")
    def examples(
        q: Annotated[str, Query(max_length=35, pattern=r"^[A-Za-z0-9_.:\-]*$")] = "",
        limit: Annotated[int, Query(ge=1, le=100)] = 12,
    ):
        return {"examples": releases.get(settings.active_release).examples(q, limit)}

    @app.get("/v1/benchmark")
    def benchmark():
        return releases.get(settings.active_release).benchmark

    app.mount("/static", StaticFiles(directory=STATIC), name="static")

    if hosted:

        @app.post(
            "/v1/analysis",
            openapi_extra={
                "requestBody": {
                    "required": True,
                    "content": {"application/json": {"schema": JobRequest.model_json_schema()}},
                }
            },
        )
        async def analyze(request: Request):
            body = await read_batch(request, settings.max_body)
            try:
                return await run_in_threadpool(
                    lambda: analyze_inline(
                        releases.get(settings.active_release),
                        body,
                        min(MAX_HOSTED_BATCH, settings.max_variants),
                    )
                )
            except ValueError as error:
                raise HTTPException(422, str(error)) from None

        return app

    @app.get("/v1/jobs")
    def list_jobs(request: Request, limit: Annotated[int, Query(ge=1, le=100)] = 10):
        actor = principal(request)
        return {"jobs": [public_job(row) for row in db.list(actor.workspace, limit)]}

    @app.post(
        "/v1/jobs",
        responses={202: {"description": "Batch accepted"}, 200: {"description": "Idempotent replay"}},
        openapi_extra={
            "requestBody": {
                "required": True,
                "content": {"application/json": {"schema": JobRequest.model_json_schema()}},
            }
        },
    )
    async def submit(request: Request):
        actor = principal(request)
        idem = request.headers.get("Idempotency-Key")
        if idem is not None and IDEM.fullmatch(idem) is None:
            raise HTTPException(400, "invalid_idempotency_key")
        body = await read_batch(request, settings.max_body)

        def queue():
            release = releases.get(settings.active_release)
            inputs = normalize_entries(body, release, settings.max_variants)
            key = sha256(
                json_encode((body.genome_build, body.tissue, body.assay, inputs)).encode()
            ).hexdigest()
            return db.submit(
                actor.workspace,
                idem,
                key,
                release.release_id,
                body.genome_build,
                body.tissue,
                body.assay,
                inputs,
                quota=settings.demo_job_quota if settings.mode == "demo" else settings.lab_job_quota,
            )

        try:
            job, created = await run_in_threadpool(queue)
        except JobConflict:
            raise HTTPException(409, "idempotency_key_conflict") from None
        except JobQuota:
            raise HTTPException(429, "daily_job_quota_reached", headers={"Retry-After": "3600"}) from None
        except ValueError as error:
            raise HTTPException(422, str(error)) from None
        return JSONResponse(
            public_job(job),
            status_code=202 if created else 200,
            headers={"Location": f"/v1/jobs/{job['id']}"},
        )

    @app.get("/v1/jobs/{job_id}")
    def read_job(job_id: str, request: Request):
        actor = principal(request)
        return public_job(find_job(actor.workspace, job_id))

    @app.get("/v1/jobs/{job_id}/results")
    def read_results(
        job_id: str,
        request: Request,
        offset: Annotated[int, Query(ge=0)] = 0,
        limit: Annotated[int, Query(ge=1, le=200)] = 50,
        status: Status | None = None,
    ):
        actor = principal(request)
        find_job(actor.workspace, job_id)
        rows, count = db.results(actor.workspace, job_id, offset, limit, status)
        return {"results": rows, "total": count, "offset": offset, "limit": limit}

    @app.get("/v1/jobs/{job_id}/export")
    def download(job_id: str, request: Request):
        actor = principal(request)
        job = find_job(actor.workspace, job_id)
        if job["state"] != "completed":
            raise HTTPException(409, "job_not_completed")
        rows, _ = db.results(actor.workspace, job_id, 0, job["total"])
        return Response(
            csv_results(rows),
            media_type="text/csv",
            headers={"Content-Disposition": f'attachment; filename="splicegraph-{job_id}.csv"'},
        )

    @app.get("/v1/metrics")
    def metrics(request: Request):
        actor = principal(request)
        if settings.mode == "lab" and not actor.operator:
            raise HTTPException(403, "operator_required")
        return db.metrics()

    return app


def app_factory():
    return create_app()
