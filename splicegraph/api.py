"""HTTP entry points for the reviewer and research clients."""

from __future__ import annotations

import csv
import json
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
from pydantic import BaseModel, ConfigDict, Field, ValidationError, field_validator, model_validator
from starlette.concurrency import run_in_threadpool

from . import __version__
from .config import Keys, Principal, Settings
from .db import BUCKETS, Database, JobConflict, JobQuota, ObservationUnavailable
from .genome import Allele, chromosome, read_vcf
from .release import Releases, json_encode
from .worker import score_item

STATIC = Path(__file__).resolve().parent / "static"
TOKEN = re.compile(r"[A-Za-z0-9_\-]{43}")
IDEM = re.compile(r"[A-Za-z0-9_.\-]{8,100}")
IDENTIFIER = re.compile(r"[a-f0-9]{32}")
Status = Literal["ranked", "direct_review", "manual_review", "rejected"]
MAX_HOSTED_BATCH = 200


class AssayInterval(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True)
    chrom: str = Field(max_length=5)
    start: int = Field(ge=1, le=300_000_000)
    end: int = Field(ge=1, le=300_000_000)
    strand: Literal["+", "-"] | None = None

    @field_validator("chrom")
    @classmethod
    def normalize_chromosome(cls, value):
        return chromosome(value)

    @model_validator(mode="after")
    def ordered_interval(self):
        if self.start >= self.end:
            raise ValueError("The end coordinate must follow the start coordinate")
        return self


class JobRequest(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True)
    genome_build: Literal["GRCh37", "GRCh38"] = "GRCh38"
    tissue: Literal["blood", "fibroblasts", "k562", "hepg2", "hek293t", "reporter_cells"] = "blood"
    assay: Literal["targeted_rna", "bulk_rnaseq", "reporter"] = "targeted_rna"
    variants: list[Annotated[str, Field(max_length=100)]] | None = Field(default=None, max_length=4000)
    vcf: str | None = None
    budget: int = Field(default=20, ge=1, le=4000)
    assay_targets: list[AssayInterval] = Field(default_factory=list, max_length=200)

    @model_validator(mode="after")
    def request_contract(self):
        if (self.variants is None) == (self.vcf is None):
            raise ValueError("Submit either variants or vcf")
        if self.variants == []:
            raise ValueError("A job needs an allele")
        samples = {"blood", "fibroblasts"}
        if (self.assay == "reporter") == (self.tissue in samples):
            raise ValueError("Select a tissue or cell type appropriate for the assay")
        if self.assay_targets and self.assay != "targeted_rna":
            raise ValueError("Declared targets are available for targeted RNA only")
        return self


class ObservationRequest(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True)
    ordinal: int = Field(ge=1, le=4000)
    id: str = Field(min_length=8, max_length=64, pattern=r"^[a-zA-Z0-9_.-]+$")
    outcome: Literal["effect", "no_effect_detected", "inconclusive", "unmeasured"]
    controls: Literal["adequate", "inadequate", "unknown"]
    event_kind: Literal["exon_skipping", "intron_retention", "cryptic_donor", "cryptic_acceptor", "other"] | None = None
    junction: AssayInterval | None = None

    @model_validator(mode="after")
    def consistent_observation(self):
        if self.outcome in ("effect", "no_effect_detected") and self.controls != "adequate":
            raise ValueError("Interpretable outcomes require adequate controls")
        if (self.event_kind or self.junction) and self.outcome != "effect":
            raise ValueError("Positive event evidence requires an observed effect")
        if self.junction and (not self.event_kind or self.junction.strand is None):
            raise ValueError("A measured junction requires an event kind and strand")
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
            "budget",
        )
    } | {name: iso(job[name]) for name in ("created_at", "started_at", "finished_at")}


def parse_entries(job, maximum):
    raw = read_vcf(job.vcf, maximum, job.genome_build) if job.vcf is not None else job.variants
    if len(raw) > maximum:
        raise ValueError("too_many_alleles")
    parsed = []
    for entry in raw:
        try:
            parsed.append((Allele.parse(entry).key, None, None))
        except ValueError as error:
            parsed.append((None, str(error), sha256(entry.encode()).hexdigest()))
    return parsed


def normalize_entries(job, release, entries):
    inputs = []
    seen = set()
    with release.connect() as conn, release.genome(conn) as genome:
        for input_allele, error, _ in entries:
            if error:
                inputs.append((None, error))
                continue
            try:
                if genome is None:
                    canonical, _ = release.load_allele(conn, input_allele, job.genome_build)
                else:
                    canonical, _ = genome.check(Allele.parse(input_allele), job.genome_build)
            except ValueError as error:
                inputs.append((input_allele if genome is not None else None, str(error)))
                continue
            if canonical.key in seen:
                inputs.append((input_allele, "duplicate_allele"))
                continue
            seen.add(canonical.key)
            inputs.append((input_allele, None))
    return inputs


def assay_targets(body, release):
    ranges = {json_encode(x.model_dump()): x.model_dump() for x in body.assay_targets}
    output = [ranges[key] for key in sorted(ranges)]
    if release.reference_metadata is not None:
        contigs = release.reference_metadata["contigs"]
        if any(x["end"] > contigs[x["chrom"]] for x in output):
            raise ValueError("assay_target_outside_GRCh38_chromosome")
    return output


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
        "lab_slot",
        "reference_status",
        "catalogue_match",
        "event_kind",
        "event_left",
        "event_right",
        "event_strand",
        "assay_support",
        "ordinal",
        "input_variant",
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
        event = row.get("candidate_event") or {}
        extras = {
            "evidence_rows": evidence_rows,
            "event_kind": event.get("kind"),
            "event_left": event.get("left"),
            "event_right": event.get("right"),
            "event_strand": event.get("strand"),
            "assay_support": row["tissue_support"]["status"],
        }
        out.writerow([escaped_csv(extras.get(c, row.get(c))) for c in columns])
    return buffer.getvalue()


async def read_batch(request, max_body, model=JobRequest):
    if request.headers.get("content-type", "").partition(";")[0].strip().lower() != "application/json":
        raise HTTPException(415, "application_json_required")
    content = bytearray()
    async for block in request.stream():
        if len(content) + len(block) > max_body:
            raise HTTPException(413, "request_too_large")
        content.extend(block)
    try:
        return model.model_validate_json(content)
    except ValidationError as error:
        detail = [
            {"field": ".".join(map(str, x["loc"])), "type": x["type"]}
            for x in error.errors(include_input=False, include_context=False, include_url=False)[:10]
        ]
        raise HTTPException(422, detail) from None


def analyze_inline(release, body, maximum):
    now = time.time()
    inputs = normalize_entries(body, release, parse_entries(body, maximum))
    job = {
        "id": uuid4().hex,
        "release_id": release.release_id,
        "genome_build": body.genome_build,
        "tissue": body.tissue,
        "assay": body.assay,
        "budget": body.budget,
        "assay_targets": json_encode(assay_targets(body, release)),
        "state": "completed",
        "attempts": 1,
        "error": None,
        "created_at": now,
        "started_at": now,
        "total": len(inputs),
        "complete": len(inputs),
    }
    with release.connect() as conn, release.genome(conn) as genome:
        rows = [
            score_item(release, conn, job, {"ordinal": i, "allele": allele, "input_error": error}, genome)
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
        row["lab_slot"] = i if row["rank"] is not None and i <= body.budget else None
    job["finished_at"] = time.time()
    ranked = sum(row["rank"] is not None for row in rows)
    allocation = {"budget": body.budget, "eligible": ranked, "allocated": min(body.budget, ranked),
                  "unfilled": max(0, body.budget - ranked)}
    return {"job": public_job(job), "results": rows, "csv": csv_results(rows), "allocation": allocation}


def documented_app(app, routes):
    """Describe streamed JSON bodies without bypassing the runtime size limit."""
    spec = app.openapi()
    schemas = spec.setdefault("components", {}).setdefault("schemas", {})
    for path, model in routes:
        schema = model.model_json_schema(ref_template="#/components/schemas/{model}")
        schemas.update(schema.pop("$defs", {}))
        schemas[model.__name__] = schema
        spec["paths"][path]["post"]["requestBody"] = {
            "required": True,
            "content": {"application/json": {"schema": {"$ref": f"#/components/schemas/{model.__name__}"}}},
        }
    return app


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
            "sequence_model_available": "sequence" in release.training,
            "reference_scope": release.reference_metadata["scope"] if release.reference_metadata
            else "published_catalogue",
            "panel_bases": (release.reference_metadata or {}).get("panel_bases", 0),
            "reference_examples": (release.reference_metadata or {}).get("examples", []),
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

        @app.post("/v1/analysis")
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

        return documented_app(app, [("/v1/analysis", JobRequest)])

    @app.get("/v1/jobs")
    def list_jobs(request: Request, limit: Annotated[int, Query(ge=1, le=100)] = 10):
        actor = principal(request)
        return {"jobs": [public_job(row) for row in db.list(actor.workspace, limit)]}

    @app.post(
        "/v1/jobs",
        responses={202: {"description": "Batch accepted"}, 200: {"description": "Idempotent replay"}},
    )
    async def submit(request: Request):
        actor = principal(request)
        idem = request.headers.get("Idempotency-Key")
        if idem is not None and IDEM.fullmatch(idem) is None:
            raise HTTPException(400, "invalid_idempotency_key")
        body = await read_batch(request, settings.max_body)

        def queue():
            release = releases.get(settings.active_release)
            entries = parse_entries(body, settings.max_variants)
            targets = assay_targets(body, release)
            stored = db.by_key(actor.workspace, idem)
            legacy_hash = None
            if stored and stored["request_format"] == 1 and body.budget == 20 and not targets:
                prior = releases.get(stored["release_id"])
                old_entries = normalize_entries(body, prior, entries)
                legacy_hash = sha256(
                    json_encode((body.genome_build, body.tissue, body.assay, old_entries)).encode()
                ).hexdigest()
            inputs = normalize_entries(body, release, entries)
            key = sha256(
                json_encode((body.genome_build, body.tissue, body.assay, body.budget, targets, entries)).encode()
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
                budget=body.budget,
                assay_targets=targets,
                legacy_hash=legacy_hash,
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
        offset: Annotated[int, Query(ge=0, le=4000)] = 0,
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

    @app.get("/v1/jobs/{job_id}/allocation")
    def read_allocation(job_id: str, request: Request):
        actor = principal(request)
        job = find_job(actor.workspace, job_id)
        if job["state"] != "completed":
            raise HTTPException(409, "job_not_completed")
        return db.allocation(actor.workspace, job_id, job["budget"])

    if settings.mode == "lab":

        @app.post("/v1/jobs/{job_id}/observations")
        async def record_observation(job_id: str, request: Request):
            actor = principal(request)
            body = await read_batch(request, min(settings.max_body, 8192), ObservationRequest)

            def save():
                job = find_job(actor.workspace, job_id)
                release = releases.get(job["release_id"])
                if body.junction and release.reference_metadata:
                    if body.junction.end > release.reference_metadata["contigs"][body.junction.chrom]:
                        raise HTTPException(422, "junction_outside_GRCh38_chromosome")
                data = body.model_dump(exclude={"ordinal", "id"})
                return db.record_observation(actor.workspace, job_id, body.ordinal, body.id, data)

            try:
                recorded, created = await run_in_threadpool(save)
            except ObservationUnavailable:
                raise HTTPException(409, "observation_target_unavailable") from None
            except JobConflict:
                raise HTTPException(409, "observation_id_conflict") from None
            return JSONResponse(
                {"ordinal": body.ordinal, "id": body.id, "recorded_at": iso(recorded)},
                status_code=201 if created else 200,
            )

        @app.get("/v1/jobs/{job_id}/observations")
        def read_observations(
            job_id: str, request: Request,
            limit: Annotated[int, Query(ge=1, le=100)] = 30,
            offset: Annotated[int, Query(ge=0, le=1_000_000)] = 0,
        ):
            actor = principal(request)
            find_job(actor.workspace, job_id)
            rows = db.observations(actor.workspace, job_id, limit, offset)
            return {"observations": [
                {"ordinal": row["ordinal"], "id": row["id"], "recorded_at": iso(row["recorded_at"]),
                 **json.loads(row["body"])} for row in rows
            ]}

    @app.get("/v1/metrics")
    def metrics(request: Request):
        actor = principal(request)
        if settings.mode == "lab" and not actor.operator:
            raise HTTPException(403, "operator_required")
        return db.metrics()

    routes = [("/v1/jobs", JobRequest)]
    if settings.mode == "lab":
        routes.append(("/v1/jobs/{job_id}/observations", ObservationRequest))
    return documented_app(app, routes)


def app_factory():
    return create_app()
