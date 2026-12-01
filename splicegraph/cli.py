"""Build, run and inspect SpliceGraph without a platform dependency."""

from __future__ import annotations

import argparse
import json
import logging
import signal
from pathlib import Path
from threading import Event, Thread

from . import __version__
from .config import DEFAULT_RELEASE, Settings
from .db import Database
from .release import Releases


def parser():
    p = argparse.ArgumentParser(
        prog="splicegraph", description="Research triage of published human splice variants"
    )
    p.add_argument("--version", action="version", version=__version__)
    commands = p.add_subparsers(dest="command", required=True)
    commands.add_parser("migrate", help="Create or verify the job database schema")
    serve = commands.add_parser("serve", help="Run the API and dashboard")
    serve.add_argument("--host", default="127.0.0.1")
    serve.add_argument("--port", type=int, default=8080)
    serve.add_argument(
        "--with-worker", action="store_true", help="Run a worker in this process for local use"
    )
    worker = commands.add_parser("worker", help="Process the leased job queue")
    worker.add_argument("--drain", action="store_true", help="Process available jobs and exit")
    purge = commands.add_parser("purge", help="Apply finished-job retention")
    purge.add_argument("--days", type=int, required=True)
    fetch = commands.add_parser("fetch", help="Fetch checksum-pinned upstream data")
    fetch.add_argument("--inputs", type=Path, default=Path("work/inputs"))
    fetch.add_argument("--lock", type=Path, default=Path("data/sources.lock.json"))
    prep = commands.add_parser("prepare", help="Map source records and write Parquet")
    prep.add_argument("--inputs", type=Path, default=Path("work/inputs"))
    prep.add_argument("--lock", type=Path, default=Path("data/sources.lock.json"))
    prep.add_argument("--prepared", type=Path, default=Path("work/prepared"))
    fit = commands.add_parser("train", help="Fit and freeze development-only models")
    fit.add_argument("--prepared", type=Path, default=Path("work/prepared"))
    fit.add_argument("--model", type=Path, default=Path("work/model.json"))
    fit.add_argument("--inputs", type=Path, default=Path("work/inputs"))
    fit.add_argument("--legacy", action="store_true", help="Reproduce the original compact model")
    bench = commands.add_parser("benchmark", help="Score the external cohorts with a frozen model")
    bench.add_argument("--prepared", type=Path, default=Path("work/prepared"))
    bench.add_argument("--model", type=Path, default=Path("work/model.json"))
    bench.add_argument("--report", type=Path, default=Path("work/benchmark.json"))
    bench.add_argument("--budget", type=int, default=20)
    bench.add_argument("--predictor-scores", type=Path)
    bench.add_argument("--inputs", type=Path, default=Path("work/inputs"))
    key = commands.add_parser("keygen", help="Generate an Ed25519 release keypair")
    key.add_argument("--private", type=Path, required=True)
    key.add_argument("--public", type=Path, required=True)
    build = commands.add_parser("release", help="Build and sign an immutable research release")
    build.add_argument("--prepared", type=Path, default=Path("work/prepared"))
    build.add_argument("--model", type=Path, default=Path("work/model.json"))
    build.add_argument("--report", type=Path, default=Path("work/benchmark.json"))
    build.add_argument("--release-root", type=Path, default=Path("data/releases"))
    build.add_argument("--id", required=True)
    build.add_argument("--private", type=Path, required=True)
    build.add_argument("--coverage", type=Path)
    build.add_argument("--predictor-scores", type=Path)
    build.add_argument("--inputs", type=Path, default=Path("work/inputs"))
    build.add_argument("--reference", choices=("panel", "genome"), default="panel")
    score = commands.add_parser("score-spliceai", help="Run an installed, licensed SpliceAI CLI on human SNVs")
    score.add_argument("--vcf", type=Path, required=True)
    score.add_argument("--output", type=Path, required=True)
    score.add_argument("--exec", dest="executable", type=Path, required=True)
    score.add_argument("--fasta", type=Path, required=True)
    score.add_argument("--fasta-sha256", required=True)
    score.add_argument("--provider-version", required=True)
    score.add_argument("--terms", required=True, help="Provenance for your licensed local runtime")
    score.add_argument("--build", choices=("GRCh37", "GRCh38"), default="GRCh38")
    score.add_argument("--distance", type=int, default=50)
    score.add_argument("--raw", action="store_true")
    score.add_argument("--timeout", type=int, default=3600)
    score.add_argument("--id", default=DEFAULT_RELEASE)
    score.add_argument("--release-root", type=Path, default=Path("data/releases"))
    score.add_argument("--public", type=Path, default=Path("data/release-public.pem"))
    verify = commands.add_parser("verify-release", help="Verify signature and file digests")
    verify.add_argument("--id", default=DEFAULT_RELEASE)
    verify.add_argument("--release-root", type=Path, default=Path("data/releases"))
    verify.add_argument("--public", type=Path, default=Path("data/release-public.pem"))
    return p


def runtime(args):
    from .worker import run_forever, run_one

    settings = Settings.from_env()
    db = Database(settings.database_url)
    if args.command == "purge":
        print(json.dumps({"purged": db.purge(args.days)}))
        return
    db.initialize()
    if args.command == "migrate":
        print("Job database schema verified")
        return
    releases = Releases(settings.release_root, settings.trust_key)
    releases.get(settings.active_release)
    stop = Event()
    if args.command == "worker":
        if args.drain:
            while run_one(db, releases, settings.lease_seconds):
                pass
            return
        for s in (signal.SIGINT, signal.SIGTERM):
            signal.signal(s, lambda *_: stop.set())
        run_forever(db, releases, stop=stop, lease=settings.lease_seconds)
        return

    from functools import partial

    import uvicorn

    from .api import create_app

    thread = None
    if args.with_worker:
        thread = Thread(
            target=partial(run_forever, db, releases, stop=stop, lease=settings.lease_seconds),
            name="splicegraph-embedded-worker",
            daemon=True,
        )
        thread.start()
    try:
        uvicorn.run(create_app(settings), host=args.host, port=args.port, access_log=False)
    finally:
        stop.set()
        if thread is not None:
            thread.join(timeout=10)


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s %(message)s")
    p = parser()
    args = p.parse_args(argv)
    if args.command in ("migrate", "serve", "worker", "purge"):
        runtime(args)
        return
    if args.command == "fetch":
        from .sources import fetch_sources

        value = {"acquired": fetch_sources(args.inputs, args.lock)}
    elif args.command == "prepare":
        from .ingest import prepare

        value = prepare(args.inputs, args.lock, args.prepared)
    elif args.command == "train":
        from .research import train

        frozen = train(args.prepared, args.model, None if args.legacy else args.inputs)
        value = {k: frozen[k] for k in ("policy", "blood_ledger", "reporter_training_count")}
    elif args.command == "benchmark":
        from .research import evaluate

        if not 1 <= args.budget <= 1000:
            p.error("Budget must be between 1 and 1000")
        result = evaluate(args.prepared, args.model, args.report, args.budget, args.predictor_scores, args.inputs)
        value = {
            "report": str(args.report),
            "cohort": result["external_blood_cohort"],
            "delta_at_budget": result["assay_transfer_minus_spliceai_at_budget"],
        }
    elif args.command == "keygen":
        from .release import generate_keys

        generate_keys(args.private, args.public)
        value = {"public_key": str(args.public)}
    elif args.command == "release":
        from .release import make_release

        value = make_release(
            args.prepared,
            args.model,
            args.report,
            args.release_root,
            args.id,
            args.private,
            args.predictor_scores,
            args.coverage,
            reference_inputs=args.inputs,
            scope=args.reference,
        )
    elif args.command == "score-spliceai":
        from .provider_spliceai import score_spliceai

        release = Releases(args.release_root, args.public).get(args.id)
        value = score_spliceai(
            release, args.vcf, args.output, args.executable, args.fasta, args.fasta_sha256,
            args.provider_version, args.terms, build=args.build,
            distance=args.distance, mask=not args.raw, timeout=args.timeout,
        )
    else:
        value = Releases(args.release_root, args.public).get(args.id).manifest
    print(json.dumps(value, indent=2))


if __name__ == "__main__":
    main()
