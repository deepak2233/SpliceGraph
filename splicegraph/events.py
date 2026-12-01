"""Score human splice motifs and propose transcript-mapped RNA events."""

from __future__ import annotations

from collections import Counter
from math import isfinite, log

from .genome import BASES, COMPLEMENT
from .reference import oriented_window

MOTIFS = {"donor": (2, 6, 3, {"GT", "GC"}), "acceptor": (20, 2, 18, {"AG"})}
MODEL_ID = "annotated-human-splice-motif-v1"
MIN_CHANGE = 1.5


def junction(chrom, left, right, strand):
    return {"chrom": chrom, "left": left, "right": right, "strand": strand}


def motif_window(read, chrom, edge, strand, kind):
    up, down, _, _ = MOTIFS[kind]
    window = oriented_window(read, chrom, edge, strand, up, down)
    return window if window is not None and set(window) <= BASES else None


def recognized(sequence, kind):
    _, _, core, motifs = MOTIFS[kind]
    return sequence[core:core + 2] in motifs


def learn_motifs(read, transcripts, held_genes):
    """Estimate position-wise log likelihood ratios from annotated human reference sites."""
    counts = {k: [Counter({base: 1 for base in BASES}) for _ in range(up + down + 1)]
              for k, (up, down, _, _) in MOTIFS.items()}
    totals = Counter()
    seen = set()
    for tx in transcripts:
        if tx.gene in held_genes:
            continue
        for left, right in tx.junctions():
            for edge, kind in ((left, "donor"), (right, "acceptor")) if tx.strand == "+" else (
                (right, "donor"), (left, "acceptor")
            ):
                key = (tx.chrom, edge, tx.strand, kind)
                if key in seen:
                    continue
                seen.add(key)
                seq = motif_window(read, tx.chrom, edge, tx.strand, kind)
                if seq and recognized(seq, kind):
                    totals[kind] += 1
                    for count, base in zip(counts[kind], seq, strict=True):
                        count[base] += 1
    if min(totals.get(k, 0) for k in MOTIFS) < 100:
        raise ValueError("Insufficient annotated human splice sites")
    return {
        "version": MODEL_ID, "counts": dict(totals),
        "weights": {k: [{b: log(4 * c[b] / (totals[k] + 4)) for b in sorted(BASES)}
                        for c in rows] for k, rows in counts.items()},
    }


def validate_motif_model(model):
    if model["version"] != MODEL_ID or set(model["weights"]) != set(MOTIFS):
        raise ValueError("Unsupported motif weights")
    for kind, (up, down, _, _) in MOTIFS.items():
        weights = model["weights"][kind]
        if len(weights) != up + down + 1 or any(
            set(row) != BASES or not all(type(x) in (int, float) and isfinite(x) for x in row.values())
            for row in weights
        ):
            raise ValueError("Invalid splice motif coefficients")


def score_motif(read, allele, edge, strand, kind, model):
    window = motif_window(read, allele.chrom, edge, strand, kind)
    if not window:
        return None
    up, _, _, _ = MOTIFS[kind]
    pos = up + (allele.pos - edge) * (1 if strand == "+" else -1)
    if 0 <= pos < len(window):
        alt_base = allele.alt if strand == "+" else allele.alt.translate(COMPLEMENT)
        altered = window[:pos] + alt_base + window[pos + 1:]
    else:
        altered = window
    weights = model["weights"][kind]
    before = sum(row[b] for row, b in zip(weights, window, strict=True))
    after = sum(row[b] for row, b in zip(weights, altered, strict=True))
    return before, after, recognized(window, kind), recognized(altered, kind)


def predict_events(read, allele, transcript, motif_model):
    """Propose exact flanking boundaries when a sequence change supports a concrete hypothesis."""
    if transcript is None or len(transcript.exons) < 2:
        return []
    exons, strand = transcript.exons, transcript.strand
    joins = transcript.junctions()
    known_sites = {edge for pair in joins for edge in pair}
    chrom = allele.chrom
    hypotheses = []
    for i, (left, right) in enumerate(joins):
        for side, edge in enumerate((left, right)):
            # Narrow comparison to the affected splice motif and its local exon/intron neighborhood.
            if abs(edge - allele.pos) > 60:
                continue
            kind = "donor" if (side == 0) == (strand == "+") else "acceptor"
            result = score_motif(read, allele, edge, strand, kind, motif_model)
            if result is None:
                continue
            before, after, native, preserved = result
            if not native:
                continue
            original = junction(chrom, left, right, strand)
            base = {
                "transcript": transcript.accession, "site": kind, "site_position": edge,
                "origin": "sequence_motif_hypothesis", "provider": "SpliceGraph", "version": MODEL_ID,
                "reference_junctions": [original], "motif_log_odds_change": round(after - before, 6),
            }
            affected_exon = i + side
            if not preserved or before - after >= MIN_CHANGE:
                if 0 < affected_exon < len(exons) - 1:
                    skip_left, skip_right = exons[affected_exon - 1][1], exons[affected_exon + 1][0]
                    flanking = [
                        junction(chrom, *joins[j], strand) for j in (affected_exon - 1, affected_exon)
                    ]
                    hypotheses.append((
                        1, before - after,
                        {**base, **junction(chrom, skip_left, skip_right, strand), "kind": "exon_skipping",
                         "reference_junctions": flanking},
                    ))
                if not preserved and right - left > 1:
                    hypotheses.append((
                        2, before - after,
                        {**base, "chrom": chrom, "strand": strand, "kind": "intron_retention",
                         "retained_interval": [left + 1, right - 1]},
                    ))
            direction = 1 if strand == "+" else -1
            up, down, _, _ = MOTIFS[kind]
            candidates = range(allele.pos - (down if direction == 1 else up),
                               allele.pos + (up if direction == 1 else down) + 1)
            exon_start, exon_end = exons[affected_exon]
            lower, upper = (exon_start, right - 20) if side == 0 else (left + 20, exon_end)
            for position in candidates:
                if position in known_sites or not lower <= position <= upper:
                    continue
                score = score_motif(read, allele, position, strand, kind, motif_model)
                if score is None:
                    continue
                ref_value, alt_value, ref_motif, alt_motif = score
                gain = alt_value - ref_value
                if not alt_motif or (ref_motif and gain < MIN_CHANGE) or alt_value < before - 2:
                    continue
                endpoints = (position, right) if side == 0 else (left, position)
                hypotheses.append((
                    0, gain + alt_value - before,
                    {**base, **junction(chrom, *endpoints, strand), "kind": "cryptic_" + kind,
                     "site_position": position, "motif_log_odds_change": round(gain, 6)},
                ))
    results = {}
    for _, _, row in sorted(hypotheses, key=lambda hit: (
        hit[0], -hit[1], hit[2]["site_position"], hit[2]["kind"]
    )):
        key = (row["kind"], row.get("left"), row.get("right"), tuple(row.get("retained_interval", ())))
        results.setdefault(key, row)
    return list(results.values())[:3]
