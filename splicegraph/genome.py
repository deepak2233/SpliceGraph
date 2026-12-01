"""Human nuclear SNVs, one-based closed coordinates throughout the application."""

from __future__ import annotations

import bisect
import math
import re
from dataclasses import dataclass

CHROMS = {str(i) for i in range(1, 23)} | {"X", "Y"}
BASES = frozenset("ACGT")
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
BIN = 250_000


def chromosome(value: str) -> str:
    value = str(value).strip().upper().removeprefix("CHR")
    if value not in CHROMS:
        raise ValueError("unsupported_chromosome")
    return value


@dataclass(frozen=True)
class Allele:
    chrom: str
    pos: int
    ref: str
    alt: str

    def __post_init__(self):
        object.__setattr__(self, "chrom", chromosome(self.chrom))
        if type(self.pos) is not int or not 1 <= self.pos <= 300_000_000:
            raise ValueError("invalid_position")
        if self.ref not in BASES or self.alt not in BASES or self.ref == self.alt:
            raise ValueError("unsupported_allele")

    @property
    def key(self):
        return f"{self.chrom}:{self.pos}:{self.ref}:{self.alt}"

    @classmethod
    def parse(cls, text: str):
        parts = text.strip().split(":")
        if len(parts) != 4:
            raise ValueError("invalid_variant_format")
        if not re.fullmatch(r"[0-9]{1,9}", parts[1]):
            raise ValueError("invalid_position")
        pos = int(parts[1])
        return cls(parts[0], pos, parts[2].upper(), parts[3].upper())


def lift_allele(allele, chain):
    mappings = chain.convert_coordinate("chr" + allele.chrom, allele.pos - 1)
    if not mappings or len(mappings) != 1:
        raise ValueError("liftover_missing_or_ambiguous")
    chrom, offset, strand, _ = mappings[0]
    if strand not in ("+", "-"):
        raise ValueError("liftover_missing_or_ambiguous")
    ref, alt = allele.ref, allele.alt
    if strand == "-":
        ref, alt = ref.translate(COMPLEMENT), alt.translate(COMPLEMENT)
    return Allele(chrom, offset + 1, ref, alt)


@dataclass(frozen=True)
class Transcript:
    accession: str
    gene: str
    chrom: str
    strand: str
    status: str
    exons: tuple[tuple[int, int], ...]

    def junctions(self):
        return tuple((a[1], b[0]) for a, b in zip(self.exons, self.exons[1:]))

    def annotation(self, a: Allele):
        if not self.exons or not self.exons[0][0] <= a.pos <= self.exons[-1][1]:
            return None
        if len(self.exons) < 2:
            return None
        ix = bisect.bisect_right(self.exons, (a.pos, 1_000_000_000)) - 1
        exonic = ix >= 0 and a.pos <= self.exons[ix][1]
        candidates = []
        for j in (ix - 1, ix):
            if not 0 <= j < len(self.exons) - 1:
                continue
            left, right = self.exons[j][1], self.exons[j + 1][0]
            for edge, donor in ((left, self.strand == "+"), (right, self.strand == "-")):
                candidates.append((abs(a.pos - edge), edge, donor, left, right))
        if not candidates:
            return None
        dist, _, donor, left, right = min(candidates)
        return {
            "transcript": self.accession,
            "gene": self.gene,
            "strand": self.strand,
            "status": self.status,
            "junction_left_exon_end": left,
            "junction_right_exon_start": right,
            "distance": dist,
            "inside_exon": exonic,
            "canonical": a.pos in (left + 1, left + 2, right - 2, right - 1),
            "nearest_site": "donor" if donor else "acceptor",
        }


def annotations(transcripts, allele):
    rows = [hit for t in transcripts if (hit := t.annotation(allele)) is not None]
    rows.sort(
        key=lambda r: (
            r["status"] != "MANE Select",
            r["status"] != "MANE Plus Clinical",
            r["distance"],
            r["gene"],
            r["transcript"],
        )
    )
    return rows


FEATURES = ["log_distance", "canonical", "inside_exon", "nearest_donor", "transition"]


def features(a, ann):
    return [
        math.log1p(ann["distance"]),
        float(ann["canonical"]),
        float(ann["inside_exon"]),
        float(ann["nearest_site"] == "donor"),
        float(a.ref + a.alt in ("AG", "GA", "CT", "TC")),
    ]


def read_vcf(text, limit, build=None):
    variants = []
    header = False
    for line in text.removeprefix("\ufeff").splitlines():
        if line.startswith("##reference=") and build:
            reference = line.split("=", 1)[1]
            matches = set(re.findall(r"(?i)(?<![a-z0-9])(GRCh3[78]|hg19|hg38)(?![0-9])", reference))
            versions = {"GRCh37" if x.lower() in ("grch37", "hg19") else "GRCh38" for x in matches}
            if versions and versions != {build}:
                raise ValueError("VCF_reference_build_mismatch")
        if not line.strip() or line.startswith("##"):
            continue
        cols = line.rstrip().split("\t")
        if line.startswith("#CHROM"):
            if header or cols[:8] != ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]:
                raise ValueError("invalid_VCF_header")
            header = True
            continue
        if line.startswith("#"):
            continue
        if not header or len(cols) < 8:
            raise ValueError("invalid_VCF_record")
        for alt in cols[4].split(","):
            variants.append(":".join((cols[0], cols[1], cols[3], alt)))
            if len(variants) > limit:
                raise ValueError("too_many_alleles")
    if not header or not variants:
        raise ValueError("empty_VCF")
    return variants


def hgvsc(text):
    match = re.search(r"c\.([*\-\d+_]+[ACGT]>[ACGT])", str(text).replace(" ", ""))
    return match.group(0) if match else None
