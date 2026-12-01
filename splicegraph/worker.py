"""Score public-variant batches with durable leases and verifiable result provenance."""

from __future__ import annotations

import json
import logging
from threading import Event

from .db import LeaseLost
from .genome import features
from .research import logit_score, sigmoid

LOG = logging.getLogger("splicegraph.worker")
EFFECT = {"effect"}
NEGATIVE = {"no_effect_detected"}
DIRECT = EFFECT | NEGATIVE | {"measured", "below_reporter_threshold"}
COVERAGE_GOOD = 0.80


def group_observations(rows):
    """Keep citations while grouping an identical single-publication observation."""
    groups = {}
    for record in rows:
        pmids = record.get("original_pmids", [])
        if len(pmids) == 1:
            context = tuple(record[k] for k in ("assay", "tissue", "outcome", "event", "measurement", "unit"))
            key = ("original_publication", pmids[0], *context)
        else:
            key = ("source_record", record["source"], record["source_row"])
        group = groups.setdefault(key, {**record, "source_records": []})
        citation = {k: record[k] for k in ("source", "title", "url", "source_row")}
        group["source_records"].append(citation)
    return list(groups.values())


def rejected(job, item, error):
    return {
        "ordinal": item["ordinal"],
        "input_variant": item["allele"],
        "variant": None,
        "status": "rejected",
        "reason": error,
        "ranking_score": None,
        "probability": None,
        "release_id": job["release_id"],
        "tissue": job["tissue"],
        "assay": job["assay"],
        "score_scope": None,
        "gene": None,
        "transcript": None,
        "transcripts": [],
        "candidate_event": None,
        "predictors": [],
        "evidence": [],
        "evidence_disagreement": False,
        "tissue_support": {"status": "unknown"},
    }


def score_item(release, conn, job, item):
    if item["input_error"]:
        return rejected(job, item, item["input_error"])
    try:
        allele, transcripts = release.load_allele(conn, item["allele"], job["genome_build"])
    except ValueError as error:
        return rejected(job, item, str(error))
    tissue, assay = job["tissue"], job["assay"]
    hit = transcripts[0]
    selected = dict(hit)
    transcript_id = selected["transcript"]
    assays = [
        json.loads(row["body"])
        for row in conn.execute(
            "SELECT body FROM observation WHERE allele=? ORDER BY source,source_row", (allele.key,)
        )
    ]
    external = [
        {"provider": row["provider"], "version": row["version"], **json.loads(row["body"])}
        for row in conn.execute(
            """SELECT provider,version,body FROM predictor WHERE allele=?
               AND tissue IN (?,'all') AND assay IN (?,'all') ORDER BY provider,version,tissue,assay""",
            (allele.key, tissue, assay),
        )
    ]
    for data in external:
        event = data["candidate_junction"]
        if event and event["strand"] != hit["strand"]:
            data["candidate_junction"] = None
    candidates = [x for x in external if x["candidate_junction"] is not None]
    candidate = None
    if candidates:
        # Model scores are incomparable across providers. Preserve each candidate in the evidence.
        fit = sorted(
            candidates,
            key=lambda x: (x["tissue"] != tissue, x["assay"] != assay, x["provider"], x["version"]),
        )[0]
        candidate = {**fit["candidate_junction"], "provider": fit["provider"], "version": fit["version"]}
    support = {"status": "unknown", "reason": "reference_counts_unavailable"}
    if assay == "bulk_rnaseq":
        key = (
            allele.chrom,
            hit["junction_left_exon_end"],
            hit["junction_right_exon_start"],
            hit["strand"],
            tissue,
        )
        coverage = conn.execute(
            "SELECT body FROM coverage WHERE chrom=? AND left_pos=? AND right_pos=? AND strand=? AND tissue=?",
            key,
        ).fetchone()
        if coverage:
            support.update(json.loads(coverage["body"]))
            support["status"] = "supported" if support["fraction"] >= COVERAGE_GOOD else "low"
            support["reason"] = "annotated_reference_junction_coverage"
            support["junction"] = {"left": key[1], "right": key[2], "strand": key[3]}
        else:
            signal = conn.execute(
                """SELECT body FROM tissue_reference
                       WHERE chrom=? AND left_pos=? AND right_pos=? AND strand=? AND tissue=?""",
                key,
            ).fetchone()
            if signal:
                support.update(json.loads(signal["body"]))
                support["status"] = "reference_only"
                support["reason"] = "reference_usage_available_without_per_sample_coverage"
    else:
        support["reason"] = "bulk_reference_coverage_does_not_validate_this_assay"
    same_assay = {obs["outcome"] for obs in assays if (obs["tissue"], obs["assay"]) == (tissue, assay)}
    all_outcomes = {obs["outcome"] for obs in assays}
    clash = bool(all_outcomes & EFFECT and all_outcomes & NEGATIVE)
    status, reason, index, probability = "ranked", "research_ranking", None, None
    model = release.training["models"]
    x = features(allele, selected)
    scope = "distance_based"
    if (tissue, assay) == ("blood", "targeted_rna"):
        index = logit_score(model["blood_only"], x)
        scope = "blood_RNA_logistic_ranking"
    elif assay == "reporter":
        index = logit_score(model["reporter_loss"], x)
        scope = "reporter_large_inclusion_loss_ranking"
    else:
        index = -x[0]
    if same_assay & EFFECT and same_assay & NEGATIVE:
        status, reason = "manual_review", "target_assay_observations_disagree"
    elif same_assay & DIRECT:
        status, reason = "direct_review", "published_target_assay_observation"
    elif assay == "bulk_rnaseq" and support["status"] != "supported":
        status, reason = "manual_review", "bulk_assay_coverage_" + support["status"]
    if (
        status == "ranked"
        and scope == "blood_RNA_logistic_ranking"
        and release.training["calibration_serving"]
    ):
        probability = sigmoid(logit_score(model["blood_only_calibrator"], [index]))
    return {
        "ordinal": item["ordinal"],
        "input_variant": item["allele"],
        "variant": allele.key,
        "status": status,
        "reason": reason,
        "ranking_score": index if status == "ranked" else None,
        "probability": probability,
        "release_id": release.release_id,
        "gene": hit["gene"],
        "transcript": transcript_id,
        "transcripts": transcripts,
        "candidate_event": candidate,
        "tissue": tissue,
        "assay": assay,
        "score_scope": scope,
        "tissue_support": support,
        "evidence": group_observations(assays),
        "evidence_disagreement": clash,
        "predictors": external,
    }


def run_one(db, releases, lease_seconds=45, max_attempts=4, stop=None):
    job = db.claim(lease_seconds, max_attempts)
    if job is None:
        return False
    try:
        release = releases.get(job["release_id"])
        with release.connect() as conn:
            while not stop or not stop.is_set():
                pending = db.pending(job["id"], 24)
                output = [score_item(release, conn, job, row) for row in pending]
                if db.progress(job, output, lease_seconds):
                    LOG.info("Batch completed", extra={"job_id": job["id"], "release_id": job["release_id"]})
                    return True
    except LeaseLost:
        LOG.warning("Worker lease expired")
    except Exception as error:
        LOG.error("Batch failed with %s", type(error).__name__)
        try:
            db.fail(job, max_attempts, "analysis_error")
        except LeaseLost:
            LOG.warning("Worker lease expired during failure handling")
    return True


def run_forever(db, releases, *, stop=None, delay=0.65, lease=45):
    stop = stop or Event()
    while not stop.is_set():
        try:
            if run_one(db, releases, lease_seconds=lease, stop=stop):
                continue
        except Exception as error:
            LOG.error("Worker unavailable with %s", type(error).__name__)
            stop.wait(min(10, delay * 5))
        stop.wait(delay)
