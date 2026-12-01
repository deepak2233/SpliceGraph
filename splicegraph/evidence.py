"""Typed relationships between variant, transcript, event and assay evidence."""

from __future__ import annotations


def evidence_graph(variant, transcripts, candidates, observations):
    nodes, edges = {}, []

    def connect(source, relation, target):
        edges.append({"source": source, "relation": relation, "target": target})

    nodes[variant] = {"type": "allele", "assembly": "GRCh38"}
    for hit in transcripts:
        tx = hit["transcript"]
        nodes[tx] = {"type": "transcript", "gene": hit["gene"], "strand": hit["strand"]}
        connect(variant, "maps_to", tx)
        ends = (hit["junction_left_exon_end"], hit["junction_right_exon_start"])
        anchor = "reference:" + ":".join(map(str, (variant.split(":")[0], *ends, hit["strand"])))
        nodes[anchor] = {"type": "reference_junction", "left": ends[0], "right": ends[1]}
        connect(tx, "contains", anchor)
    for ordinal, event in enumerate(candidates, 1):
        key = f"candidate:{ordinal}"
        nodes[key] = {"type": "event_hypothesis", "kind": event["kind"], "origin": event["origin"],
                      **{k: event[k] for k in ("left", "right", "retained_interval") if k in event}}
        connect(event["transcript"], "has_event_hypothesis", key)
    for item in observations:
        key = item["evidence_id"]
        condition = f"condition:{item['tissue']}:{item['assay']}"
        nodes[condition] = {"type": "condition", "tissue": item["tissue"], "assay": item["assay"]}
        nodes[key] = {"type": "observation", "outcome": item["outcome"],
                      "event_resolution": item["event_resolution"], "controls": item["controls"]}
        connect(variant, "was_assayed", key)
        connect(key, "observed_in", condition)
        if item.get("transcript") in nodes:
            connect(key, "reported_on", item["transcript"])
        if observed := item.get("observed_junction"):
            event_key = f"reported:{key}"
            nodes[event_key] = {"type": "observed_junction", **observed}
            connect(key, "measured_junction", event_key)
        elif item.get("event"):
            event_key = f"reported:{key}"
            nodes[event_key] = {"type": "reported_event_category", "kind": item["event"]}
            connect(key, "reported_event", event_key)
    positives = [r for r in observations if r["outcome"] == "effect"]
    negatives = [r for r in observations if r["outcome"] == "no_effect_detected"]
    for positive in positives:
        for negative in negatives:
            same = (positive["assay"], positive["tissue"]) == (negative["assay"], negative["tissue"])
            relation = "context_conflict" if same else "cross_context_disagreement"
            connect(positive["evidence_id"], relation, negative["evidence_id"])
    return {"nodes": nodes, "edges": edges}
