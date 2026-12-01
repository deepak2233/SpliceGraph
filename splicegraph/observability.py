"""Evidence for what an assay can interrogate, separate from splice-effect scores."""

from __future__ import annotations

import json

COVERAGE_GOOD = 0.80


def baseline_junction(allele, transcript):
    return {
        "chrom": allele.chrom,
        "left": transcript["junction_left_exon_end"],
        "right": transcript["junction_right_exon_start"],
        "strand": transcript["strand"],
    }


def assess(conn, allele, transcript, candidate, tissue, assay, targets):
    baseline = baseline_junction(allele, transcript)
    required = (candidate or {}).get("reference_junctions") or [baseline]
    if assay == "targeted_rna" and targets:
        if candidate and "retained_interval" in candidate:
            lo, hi = candidate["retained_interval"]
        elif candidate:
            lo, hi = candidate["left"], candidate["right"]
        else:
            lo, hi = baseline["left"], baseline["right"]
        inside = any(
            a["chrom"] == allele.chrom and a["start"] <= lo < hi <= a["end"]
            and a.get("strand") in (None, transcript["strand"])
            for a in targets
        )
        return {
            "status": "design_in_range" if inside else "outside_assay_design",
            "reason": "declared_target_window" if inside else "event_outside_declared_target_window",
            "target_interval": {"chrom": allele.chrom, "start": lo, "end": hi},
        }
    if assay != "bulk_rnaseq":
        return {"status": "unknown", "reason": "bulk_reference_coverage_does_not_validate_this_assay"}
    flanks = []
    for j in required:
        key = j["chrom"], j["left"], j["right"], j["strand"], tissue
        counts = conn.execute(
            "SELECT body FROM coverage WHERE chrom=? AND left_pos=? AND right_pos=? AND strand=? AND tissue=?",
            key,
        ).fetchone()
        usage = conn.execute(
            """SELECT body FROM tissue_reference
               WHERE chrom=? AND left_pos=? AND right_pos=? AND strand=? AND tissue=?""",
            key,
        ).fetchone()
        flanks.append({
            "junction": j,
            "coverage": json.loads(counts["body"]) if counts else None,
            "reference": json.loads(usage["body"]) if usage else None,
        })
    matched = [row["coverage"] for row in flanks if row["coverage"] is not None]
    if len(matched) == len(flanks):
        weakest = min(matched, key=lambda record: record["fraction"])
        adequate = weakest["fraction"] >= COVERAGE_GOOD
        # Flank counts establish RNA-seq feasibility. They cannot establish an intron-retention readout.
        if adequate and candidate and candidate["kind"] == "intron_retention":
            return {"status": "reference_only", "reason": "retention_requires_intron_coverage", "flanks": flanks}
        return {
            "status": "supported" if adequate else "low", **weakest, "flanks": flanks,
            "reason": "annotated_reference_junction_coverage", "junction": baseline,
        }
    usage = next((row["reference"] for row in flanks if row["reference"] is not None), None)
    return {
        "status": "reference_only" if usage or matched else "unknown",
        "reason": "reference_usage_available_without_per_sample_coverage" if usage or matched
        else "reference_counts_unavailable",
        **(usage or {}), "flanks": flanks,
    }
