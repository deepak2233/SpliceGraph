"""Run an operator-installed SpliceAI CLI locally and normalize its site predictions."""

from __future__ import annotations

import csv
import re
import subprocess
from math import isfinite
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryDirectory

from .external import SITES
from .genome import Allele, read_vcf
from .sources import digest

SOURCE = "https://github.com/Illumina/SpliceAI"
HEADER = ("provider", "version", "variant", "tissue", "assay", "score", "source", "terms",
          *(name for which in SITES for name in (which + "_score", which + "_position")))


def parse_spliceai_line(line, eligible, distance):
    fields = line.rstrip("\r\n").split("\t")
    if len(fields) < 8 or "," in fields[4]:
        raise ValueError("Unexpected SpliceAI output VCF record")
    allele = Allele.parse(":".join((fields[0], fields[1], fields[3], fields[4])))
    if allele.key not in eligible:
        raise ValueError("Provider returned an allele outside the validated batch")
    tagged = next((entry.removeprefix("SpliceAI=") for entry in fields[7].split(";")
                   if entry.startswith("SpliceAI=")), "")
    candidates = []
    for hit in tagged.split(","):
        parts = hit.split("|")
        if len(parts) != 10 or parts[0] != allele.alt or parts[1] != eligible[allele.key]:
            continue
        try:
            scores = [float(x) for x in parts[2:6]]
            offsets = [int(x) for x in parts[6:10]]
        except ValueError:
            continue
        if not all(isfinite(x) and 0 <= x <= 1 for x in scores):
            continue
        if not all(-distance <= step <= distance and allele.pos + step > 0 for step in offsets):
            continue
        candidates.append((max(scores), tuple(zip(scores, (allele.pos + x for x in offsets), strict=True))))
    return allele.key, max(candidates) if candidates else None


def score_spliceai(release, vcf, output, executable, fasta, checksum, version, terms,
                   *, build="GRCh38", distance=50, mask=True, timeout=3600):
    """Score validated human SNVs without forwarding sample columns or invoking a network service."""
    vcf, output, executable, fasta = map(Path, (vcf, output, executable, fasta))
    if release.reference_metadata is None:
        raise ValueError("SpliceAI inference requires a signed reference release")
    if (
        not re.fullmatch(r"[A-Za-z0-9._-]{1,35}", version) or not terms.strip()
        or not 1 <= distance <= 1000 or not 1 <= timeout <= 7200
    ):
        raise ValueError("Invalid provider version, provenance, or limits")
    if not re.fullmatch(r"[a-f0-9]{64}", checksum) or digest(fasta) != checksum:
        raise ValueError("Provider FASTA does not match its pinned checksum")
    if vcf.stat().st_size > 5_000_000 or output.exists():
        raise ValueError("Use a bounded VCF and a fresh output path")
    source_alleles = read_vcf(vcf.read_text(), 4000, build)
    candidates = {}
    with release.connect() as conn, release.genome(conn) as genome:
        for variant in source_alleles:
            allele, trans, _, gap = release.resolve(conn, variant, build, genome)
            if gap:
                raise ValueError(f"Provider batch contains an unsupported input ({gap})")
            candidates[allele.key] = trans[0]["gene"]
    tag = f"{version}-d{distance}-m{int(mask)}"
    rows = []
    with TemporaryDirectory(prefix="splicegraph-spliceai-") as tmp:
        staged_input = Path(tmp) / "input.vcf"
        staged_output = Path(tmp) / "output.vcf"
        with staged_input.open("w") as handle:
            handle.write("##fileformat=VCFv4.2\n##reference=GRCh38\n")
            handle.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            for key in sorted(candidates):
                a = Allele.parse(key)
                handle.write(f"chr{a.chrom}\t{a.pos}\t.\t{a.ref}\t{a.alt}\t.\tPASS\t.\n")
        subprocess.run(
            [str(executable.resolve()), "-I", str(staged_input), "-O", str(staged_output),
             "-R", str(fasta.resolve()), "-A", "grch38", "-D", str(distance), "-M", str(int(mask))],
            timeout=timeout, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        )
        seen = set()
        with staged_output.open() as handle:
            for line in handle:
                if line.startswith("#") or not line.strip():
                    continue
                allele, scored = parse_spliceai_line(line, candidates, distance)
                if allele in seen:
                    raise ValueError("Provider returned duplicate variant records")
                seen.add(allele)
                if scored:
                    score, events = scored
                    rows.append(("SpliceAI", tag, allele, "all", "all", score, SOURCE, terms,
                                 *(x for pair in events for x in pair)))
    output.parent.mkdir(parents=True, exist_ok=True)
    progress = None
    try:
        with NamedTemporaryFile(dir=output.parent, mode="w", newline="", delete=False) as handle:
            progress = Path(handle.name)
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(HEADER)
            writer.writerows(rows)
        # Publish with a no-overwrite hard link in the same directory.
        output.hardlink_to(progress)
    finally:
        if progress is not None:
            progress.unlink(missing_ok=True)
    return {"input_alleles": len(candidates), "scored": len(rows), "unscored": len(candidates) - len(rows),
            "provider": "SpliceAI", "version": tag, "fasta_sha256": checksum}
