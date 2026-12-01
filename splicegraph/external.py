"""Adapters for versioned outputs supplied by research teams."""

from __future__ import annotations

import csv
import math
import re
from pathlib import Path
from urllib.parse import urlparse

from .genome import Allele, chromosome

PROVIDERS = {"SpliceAI", "Pangolin", "SpliceAI2", "AlphaGenome2", "AbSplice", "SpliceVault"}
TISSUES = {"blood", "fibroblasts", "k562", "hepg2", "hek293t", "reporter_cells"}
ASSAYS = {"targeted_rna", "bulk_rnaseq", "reporter"}
SITES = ("acceptor_gain", "acceptor_loss", "donor_gain", "donor_loss")


def verify_url(value):
    parts = urlparse(value)
    if parts.scheme != "https" or not parts.hostname or parts.username or parts.password:
        raise ValueError("Expected a source HTTPS URL without credentials")
    return value


def parse_scores(file, observed):
    """Accept normalized TSV exports for reference-checked alleles."""
    if file is None:
        return
    required = {"provider", "version", "variant", "tissue", "assay", "score", "source", "terms"}
    seen = set()
    with Path(file).open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not required <= set(reader.fieldnames or []):
            raise ValueError(f"Predictor TSV requires fields: {', '.join(sorted(required))}")
        for line, row in enumerate(reader, 2):
            provider, version = row["provider"], row["version"]
            if provider not in PROVIDERS or not re.fullmatch(r"[\w.\-]{1,60}", version):
                raise ValueError(f"Invalid predictor or version on row {line}")
            tissue, assay = row["tissue"], row["assay"]
            if tissue not in TISSUES | {"all"} or assay not in ASSAYS | {"all"}:
                raise ValueError(f"Invalid predictor condition on row {line}")
            allele = Allele.parse(row["variant"])
            if not (observed(allele) if callable(observed) else allele.key in observed):
                continue
            score = float(row["score"])
            if not math.isfinite(score) or not 0 <= score <= 1:
                raise ValueError(f"Normalized predictor score outside [0,1] on row {line}")
            key = (provider, version, allele.key, tissue, assay)
            if key in seen or not row["terms"].strip():
                raise ValueError(f"Duplicate or unlicensed predictor row {line}")
            seen.add(key)
            event = None
            site_deltas = {}
            for kind in SITES:
                delta, position = row.get(kind + "_score"), row.get(kind + "_position")
                if not (delta or position):
                    continue
                value, coordinate = float(delta), int(position)
                if not 0 <= value <= 1 or not 1 <= coordinate <= 300_000_000:
                    raise ValueError(f"Invalid splice-site delta on predictor row {line}")
                site_deltas[kind] = {"score": value, "position": coordinate}
            if any(row.get(k) for k in ("junction_left", "junction_right", "strand")):
                left, right, strand = int(row["junction_left"]), int(row["junction_right"]), row["strand"]
                if left < 1 or right <= left or strand not in ("+", "-") or right > 300_000_000:
                    raise ValueError(f"Invalid scored junction on row {line}")
                event = {
                    "chrom": allele.chrom,
                    "left": left,
                    "right": right,
                    "strand": strand,
                    "kind": row.get("event_type") or "reported_candidate_junction",
                    "transcript": row.get("transcript") or None,
                }
            yield (
                provider,
                version,
                allele.key,
                {
                    "tissue": tissue,
                    "assay": assay,
                    "score": score,
                    "candidate_junction": event,
                    "site_deltas": site_deltas,
                    "source": verify_url(row["source"]),
                    "terms": row["terms"][:160],
                },
            )


def parse_coverage(file):
    """Read per-junction aggregate mapped read counts. No sample identifiers."""
    if file is None:
        return
    required = {"chrom", "left", "right", "strand", "tissue", "samples", "covered", "min_reads", "source"}
    seen = set()
    with Path(file).open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not required <= set(reader.fieldnames or []):
            raise ValueError(f"Coverage TSV requires fields: {', '.join(sorted(required))}")
        for line, row in enumerate(reader, 2):
            chrom, strand, tissue = chromosome(row["chrom"]), row["strand"], row["tissue"]
            left, right, n, covered, reads = (
                int(row[k]) for k in ("left", "right", "samples", "covered", "min_reads")
            )
            key = (chrom, left, right, strand, tissue)
            if (
                strand not in ("+", "-")
                or tissue not in {"blood", "fibroblasts"}
                or not 1 <= left < right
                or n < 1
                or not 0 <= covered <= n
                or reads < 1
                or key in seen
            ):
                raise ValueError(f"Invalid or duplicate coverage row {line}")
            seen.add(key)
            yield (
                key,
                {
                    "samples": n,
                    "samples_covered": covered,
                    "min_reads": reads,
                    "fraction": covered / n,
                    "source": verify_url(row["source"]),
                },
            )
