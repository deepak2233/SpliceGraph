"""Read a signed human reference panel or the full indexed GRCh38 assembly."""

from __future__ import annotations

import json
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path

from .genome import BIN, CHROMS, COMPLEMENT, Allele, Transcript, annotations, lift_allele
from .sources import digest

PANEL_GENES = ("ATM", "BRCA1", "BRCA2", "CFTR", "FBN1", "MLH1", "MSH2", "PALB2")
PANEL_FLANK = 160
MAX_TRANSCRIPTS = 8


def check_reference_inputs(root, locked, names):
    for name in names:
        if name not in locked or digest(Path(root) / name) != locked[name]["sha256"]:
            raise ValueError(f"Reference checksum mismatch for {name}")


def oriented_window(read, chrom, anchor, strand, upstream, downstream):
    """Return sequence in transcript order with the anchor at the upstream index."""
    if strand == "+":
        return read(chrom, anchor - upstream, anchor + downstream)
    seq = read(chrom, anchor - downstream, anchor + upstream)
    return seq.translate(COMPLEMENT)[::-1] if seq is not None else None


class GenomeReference:
    def __init__(self, catalog, metadata, chain, sequence_path):
        self.catalog = catalog
        self.metadata = metadata
        self.chain = chain
        self.sequence_path = sequence_path
        self.handle = None

    def __enter__(self):
        if self.sequence_path is not None:
            import py2bit

            self.handle = py2bit.open(str(self.sequence_path))
        return self

    def __exit__(self, *_):
        if self.handle is not None:
            self.handle.close()

    def read(self, chrom, start, end):
        if not 1 <= start <= end <= self.metadata["contigs"].get(chrom, 0):
            return None
        if self.handle is not None:
            return self.handle.sequence("chr" + chrom, start - 1, end).upper()
        length = end - start + 1
        row = self.catalog.execute(
            """SELECT substr(sequence, ?-start_pos+1, ?) AS fragment
               FROM reference_segment WHERE chrom=? AND start_pos<=?
               ORDER BY start_pos DESC LIMIT 1""",
            (start, length, chrom, start),
        ).fetchone()
        if row is None:
            return None
        fragment = row["fragment"]
        return fragment.decode("ascii") if len(fragment) == length else None

    def check(self, allele, build):
        """Return the canonical allele and a coverage reason when sequence is unavailable."""
        if build == "GRCh37":
            allele = lift_allele(allele, self.chain)
        if allele.pos > self.metadata["contigs"][allele.chrom]:
            raise ValueError("position_outside_GRCh38_chromosome")
        base = self.read(allele.chrom, allele.pos, allele.pos)
        if base is None:
            return allele, "outside_hosted_reference_panel"
        if base == "N":
            return allele, "reference_base_ambiguous"
        if base != allele.ref:
            raise ValueError("reference_mismatch")
        return allele, None

    def at(self, allele):
        rows = self.catalog.execute(
            """SELECT t.* FROM transcript_bin b JOIN transcript t ON t.id=b.transcript
               WHERE b.chrom=? AND b.bin=? AND t.start_pos<=? AND t.end_pos>=?""",
            (allele.chrom, allele.pos // BIN, allele.pos, allele.pos),
        )
        return annotations((decode_transcript(row) for row in rows), allele)[:MAX_TRANSCRIPTS]

    def transcript(self, identifier):
        row = self.catalog.execute("SELECT * FROM transcript WHERE id=?", (identifier,)).fetchone()
        return decode_transcript(row) if row is not None else None


def decode_transcript(row):
    return Transcript(
        row["id"], row["gene"], row["chrom"], row["strand"], row["status"],
        tuple(tuple(exon) for exon in json.loads(row["exons"])),
    )


def merge_intervals(intervals):
    merged = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
        else:
            merged.append((start, end))
    return merged


def install_reference(conn, ref, evidence_rows, scope, examples=()):
    """Build an immutable index from the same inputs used in cohort mapping."""
    conn.executescript("""
        CREATE TABLE reference_segment(
            chrom TEXT NOT NULL, start_pos INTEGER NOT NULL, sequence BLOB NOT NULL,
            PRIMARY KEY(chrom,start_pos)) WITHOUT ROWID;
        CREATE TABLE transcript(
            id TEXT PRIMARY KEY, gene TEXT NOT NULL, chrom TEXT NOT NULL, strand TEXT NOT NULL,
            status TEXT NOT NULL, start_pos INTEGER NOT NULL, end_pos INTEGER NOT NULL, exons TEXT NOT NULL);
        CREATE TABLE transcript_bin(
            chrom TEXT NOT NULL, bin INTEGER NOT NULL, transcript TEXT NOT NULL REFERENCES transcript(id),
            PRIMARY KEY(chrom,bin,transcript)) WITHOUT ROWID;
    """)
    contigs = {chrom: size for name, size in ref.sequence.chroms().items() if (chrom := name[3:]) in CHROMS}
    if set(contigs) != CHROMS:
        raise ValueError("Reference does not contain the pinned human nuclear chromosomes")
    transcripts = sorted(ref.unique_transcripts(), key=lambda tx: tx.accession)
    intervals = defaultdict(set)

    def add(chrom, lo, hi):
        intervals[chrom].add((max(1, lo - PANEL_FLANK), min(contigs[chrom], hi + PANEL_FLANK)))

    if scope == "panel":
        for tx in transcripts:
            if tx.gene in PANEL_GENES:
                add(tx.chrom, tx.exons[0][0], tx.exons[-1][1])
        for row in evidence_rows:
            allele = Allele.parse(row["allele"])
            add(allele.chrom, allele.pos, allele.pos)
            for ann in row["transcripts"]:
                add(allele.chrom, ann["junction_left_exon_end"], ann["junction_left_exon_end"])
                add(allele.chrom, ann["junction_right_exon_start"], ann["junction_right_exon_start"])
        for example in examples:
            allele = Allele.parse(example["variant"])
            add(allele.chrom, allele.pos, allele.pos)
        intervals = {chrom: merge_intervals(items) for chrom, items in intervals.items()}
    segment_ends = {chrom: [end for _, end in ranges] for chrom, ranges in intervals.items()}
    for chrom, ranges in sorted(intervals.items()):
        conn.executemany(
            "INSERT INTO reference_segment VALUES(?,?,?)",
            ((chrom, start, ref.sequence.sequence("chr" + chrom, start - 1, end).upper().encode("ascii"))
             for start, end in ranges),
        )
    transcript_count = 0
    for tx in transcripts:
        lo, hi = tx.exons[0][0], tx.exons[-1][1]
        if scope == "panel":
            i = bisect_left(segment_ends.get(tx.chrom, []), lo)
            ranges = intervals.get(tx.chrom, [])
            if i == len(ranges) or ranges[i][0] > hi:
                continue
        conn.execute(
            "INSERT INTO transcript VALUES(?,?,?,?,?,?,?,?)",
            (tx.accession, tx.gene, tx.chrom, tx.strand, tx.status, lo, hi, json.dumps(tx.exons)),
        )
        conn.executemany(
            "INSERT INTO transcript_bin VALUES(?,?,?)",
            ((tx.chrom, b, tx.accession) for b in range(lo // BIN, hi // BIN + 1)),
        )
        transcript_count += 1
    return {
        "scope": scope,
        "contigs": contigs,
        "indexed_transcripts": transcript_count,
        "panel_bases": sum(end - start + 1 for ranges in intervals.values() for start, end in ranges),
        "examples": list(examples),
    }
