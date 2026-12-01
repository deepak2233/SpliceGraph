"""Score public-variant batches with durable leases and verifiable result provenance."""

from __future__ import annotations

import json
import logging
from threading import Event

from .db import LeaseLost
from .events import predict_events
from .evidence import evidence_graph
from .genome import features
from .observability import assess
from .research import logit_score, sigmoid
from .sequence import sequence_features, sequence_scores

LOG = logging.getLogger("splicegraph.worker")
EFFECT = {"effect"}
NEGATIVE = {"no_effect_detected"}
DIRECT = EFFECT | NEGATIVE | {"measured", "below_reporter_threshold"}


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
        group = groups.setdefault(key, {
            **record, "source_records": [], "evidence_id": f"{record['source']}/{record['source_row']}",
            "event_resolution": "exact_junction" if record.get("observed_junction")
            else "described_category" if record.get("event") else "unmeasured",
        })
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
        "event_candidates": [],
        "sequence_model": None,
        "evidence_graph": None,
        "reference_status": "rejected",
        "catalogue_match": None,
        "predictors": [],
        "evidence": [],
        "evidence_disagreement": False,
        "tissue_support": {"status": "unknown"},
    }


def score_item(release, conn, job, item, genome=None):
    if item["input_error"]:
        return rejected(job, item, item["input_error"])
    if genome is None and release.reference_metadata is not None:
        with release.genome(conn) as reference:
            return score_item(release, conn, job, item, reference)
    try:
        allele, transcripts, known, gap = release.resolve(conn, item["allele"], job["genome_build"], genome)
    except ValueError as error:
        return rejected(job, item, str(error))
    if gap:
        return {
            **rejected(job, item, gap), "status": "manual_review", "variant": allele.key,
            "reference_status": "verified" if gap == "no_supported_spliced_transcript" else "unavailable",
            "catalogue_match": False,
        }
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
    tx_context = genome.transcript(transcript_id) if genome is not None else None
    for data in external:
        event = data["candidate_junction"]
        invalid = event and (
            event["strand"] != hit["strand"]
            or event.get("transcript") not in (None, transcript_id)
            or (tx_context is not None
                and not tx_context.exons[0][0] <= event["left"] < event["right"] <= tx_context.exons[-1][1])
        )
        if invalid:
            data["candidate_junction"] = None
    candidates = [x for x in external if x["candidate_junction"] is not None]
    candidates.sort(key=lambda x: (x["tissue"] != tissue, x["assay"] != assay, x["provider"], x["version"]))
    event_rows = [
        {**data["candidate_junction"], "provider": data["provider"], "version": data["version"],
         "origin": "licensed_predictor_import", "transcript": transcript_id}
        for data in candidates
    ][:3]
    sequence_model = release.training.get("sequence")
    sequence = None
    if genome is not None and sequence_model is not None:
        vector = sequence_features(genome.read, allele, selected)
        if vector is not None:
            estimates = sequence_scores(sequence_model, vector)
            sequence = {
                "model": sequence_model["format"], "score_type": "uncalibrated_research_index",
                **{key: round(value, 6) for key, value in estimates.items()},
            }
        native = predict_events(genome.read, allele, tx_context, sequence_model["motifs"])
        event_rows.extend(native)
    candidate = event_rows[0] if event_rows else None
    targets = json.loads(job.get("assay_targets") or "[]")
    support = assess(conn, allele, selected, candidate, tissue, assay, targets)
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
    elif support["status"] == "outside_assay_design":
        status, reason = "manual_review", support["reason"]
    elif genome is not None and assay == "targeted_rna" and tissue != "blood" and not targets:
        status, reason = "manual_review", "targeted_specimen_policy_unvalidated"
    elif genome is not None and not known and sequence is None:
        status, reason = "manual_review", "sequence_context_unavailable"
    if (
        status == "ranked"
        and scope == "blood_RNA_logistic_ranking"
        and release.training["calibration_serving"]
    ):
        probability = sigmoid(logit_score(model["blood_only_calibrator"], [index]))
    evidence = group_observations(assays)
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
        "event_candidates": event_rows,
        "sequence_model": sequence,
        "reference_status": "verified",
        "catalogue_match": known,
        "tissue": tissue,
        "assay": assay,
        "score_scope": scope,
        "tissue_support": support,
        "evidence": evidence,
        "evidence_graph": evidence_graph(allele.key, transcripts, event_rows, evidence),
        "evidence_disagreement": clash,
        "predictors": external,
    }


def run_one(db, releases, lease_seconds=45, max_attempts=4, stop=None):
    job = db.claim(lease_seconds, max_attempts)
    if job is None:
        return False
    try:
        release = releases.get(job["release_id"])
        with release.connect() as conn, release.genome(conn) as genome:
            while not stop or not stop.is_set():
                pending = db.pending(job["id"], 24)
                output = [score_item(release, conn, job, row, genome) for row in pending]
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
