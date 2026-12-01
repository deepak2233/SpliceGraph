"""Build observed human variant cohorts from locked reference and publication inputs."""

from __future__ import annotations

import csv
import gzip
import json
import math
import re
import zipfile
from collections import Counter, defaultdict
from io import BytesIO
from pathlib import Path

from .genome import (
    BIN,
    CHROMS,
    COMPLEMENT,
    Allele,
    Transcript,
    annotations,
    features,
    hgvsc,
    lift_allele,
)
from .sources import verify_sources

PROVENANCE = {
    "MFASS": (
        "Cheung et al., MFASS",
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120695",
        "2018-10-02",
    ),
    "Wai": ("Wai et al., Supplementary Table S1", "https://doi.org/10.1038/s41436-020-0766-9", "2020-03-03"),
    "Drost": (
        "Drost et al., Supplementary Tables S1 and S2",
        "https://doi.org/10.1016/j.xhgg.2025.100521",
        "2025-09-22",
    ),
    "VexSeq": ("Adamson et al., Vex-seq", "https://doi.org/10.1186/s13059-018-1437-x", "2018-05-30"),
    "Canson": (
        "Canson et al., Supplementary Tables S3, S11 and S12",
        "https://doi.org/10.1186/s13073-026-01746-3",
        "2026-08-13",
    ),
    "GTEx": ("GTEx v8 annotated junction counts", "https://doi.org/10.5281/zenodo.6078397", "2022-02-14"),
    "SpliceMap": ("GTEx v8 SpliceMap, GRCh38", "https://doi.org/10.5281/zenodo.6408906", "2022-04-01"),
}
ORIGINAL_PUBLICATIONS = {"Wai": ("32123317",), "Drost": ("40988334",), "VexSeq": ("29859120",)}
MANE_STATUS = {"MANE_Select": "MANE Select", "MANE_Plus_Clinical": "MANE Plus Clinical"}
ACCESSION = re.compile(r"(?:NM_\d+|NR_\d+|ENST\d+)(?:\.\d+)?")
ATTR = re.compile(r'([a-zA-Z_]+) "([^"]+)"')


def number(value):
    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def read_workbook(root, file, member=None):
    import openpyxl

    path = Path(root) / file
    if member is None:
        return openpyxl.load_workbook(path, read_only=True, data_only=True)
    with zipfile.ZipFile(path) as archive:
        buffer = BytesIO(archive.read(member))
    return openpyxl.load_workbook(buffer, read_only=True, data_only=True)


def records(sheet, header_row, required):
    iterator = sheet.values
    for _ in range(header_row - 1):
        next(iterator)
    header = next(iterator)
    indexes = {k: header.index(k) for k in required if k in header}
    missing = sorted(set(required) - indexes.keys())
    if missing:
        raise ValueError(f"{sheet.title} is missing fields: {', '.join(missing)}")
    for line, row in enumerate(iterator, header_row + 1):
        yield line, {k: row[i] for k, i in indexes.items()}


class References:
    """Shared build, RefSeq crosswalk and GENCODE overlap index for all cohorts."""

    def __init__(self, root, *, all_basic=False, load_crosswalk=True):
        import py2bit
        from pyliftover import LiftOver

        self.sequence = py2bit.open(str(root / "hg38.2bit"))
        self.chain = LiftOver(str(root / "lift.chain.gz"))
        self.transcripts = defaultdict(list)
        self.refseq = {}
        if load_crosswalk:
            self.load_refseq(root / "refseq.tsv.gz")
        mane = self.load_mane(root / "mane.gz")
        self.load_gencode(root / "annotation.gtf.gz", mane, all_basic=all_basic)

    def load_refseq(self, path):
        with gzip.open(path, "rt") as handle:
            for line in handle:
                fields = line.rstrip().split("\t")
                accession, chrom, strand = fields[1:4]
                if chrom.removeprefix("chr") not in CHROMS:
                    continue
                exon_coords = tuple(
                    zip(
                        (int(s) + 1 for s in fields[9].rstrip(",").split(",")),
                        (int(s) for s in fields[10].rstrip(",").split(",")),
                    )
                )
                item = (chrom, strand, int(fields[6]) + 1, int(fields[7]), exon_coords)
                if accession in self.refseq and self.refseq[accession] != item:
                    self.refseq[accession] = None
                else:
                    self.refseq[accession] = item

    @staticmethod
    def load_mane(path):
        with gzip.open(path, "rt") as handle:
            return {row["Ensembl_nuc"]: row["MANE_status"] for row in csv.DictReader(handle, delimiter="\t")}

    def load_gencode(self, path, mane, *, all_basic=False):
        metadata = {}
        exon_maps = defaultdict(list)
        with gzip.open(path, "rt") as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                chrom, _, kind, start, end, _, strand, _, raw = line.rstrip("\n").split("\t")
                chrom = chrom.removeprefix("chr")
                if kind not in ("transcript", "exon") or chrom not in CHROMS:
                    continue
                if kind == "transcript":
                    pairs = ATTR.findall(raw)
                    attrs = dict(pairs)
                    tags = {value for key, value in pairs if key == "tag"}
                    transcript = attrs["transcript_id"]
                    status = mane.get(transcript) or next(
                        (MANE_STATUS[k] for k in MANE_STATUS if k in tags), None
                    )
                    if not status and "basic" not in tags:
                        continue
                    metadata[transcript] = (attrs["gene_name"], chrom, strand, status or "GENCODE basic")
                else:
                    transcript = dict(ATTR.findall(raw))["transcript_id"]
                    if transcript in metadata:
                        exon_maps[transcript].append((int(start), int(end)))
        groups = defaultdict(list)
        for accession, (gene, chrom, strand, status) in metadata.items():
            exons = tuple(sorted(set(exon_maps[accession])))
            if len(exons) > 1:
                groups[gene, chrom].append(Transcript(accession, gene, chrom, strand, status, exons))
        for group in groups.values():
            representative = [t for t in group if t.status in MANE_STATUS.values()]
            if not representative:
                representative = sorted(group, key=lambda t: (-len(t.exons), t.accession))[:1]
            for t in group if all_basic else representative:
                for bucket in range(t.exons[0][0] // BIN, t.exons[-1][1] // BIN + 1):
                    self.transcripts[t.chrom, bucket].append(t)

    def unique_transcripts(self):
        return {tx.accession: tx for group in self.transcripts.values() for tx in group}.values()

    def base(self, allele):
        try:
            return self.sequence.sequence("chr" + allele.chrom, allele.pos - 1, allele.pos).upper()
        except (KeyError, RuntimeError):
            return None

    def map(self, allele, build="GRCh38", gene=None):
        original = allele
        if build == "GRCh37":
            allele = lift_allele(allele, self.chain)
        if self.base(allele) != allele.ref:
            raise ValueError("reference_mismatch")
        hits = annotations(self.transcripts[allele.chrom, allele.pos // BIN], allele)
        if gene:
            matches = [a for a in hits if a["gene"].upper() == gene.upper()]
            if not matches:
                raise ValueError("gene_annotation_mismatch")
            hits = matches + [a for a in hits if a not in matches]
        if not hits:
            raise ValueError("no_transcript")
        return original, allele, hits[:8]

    def resolve_refseq(self, nomenclature):
        match = ACCESSION.search(str(nomenclature))
        hgvs = hgvsc(nomenclature)
        if not match or not hgvs:
            raise ValueError("unmapped_HGVS")
        entry = self.refseq.get(match.group(0))
        change = re.fullmatch(r"c\.([1-9]\d*)([+-]\d+)?([ACGT])>([ACGT])", hgvs)
        if not entry or not change:
            raise ValueError("unmapped_HGVS")
        chrom, strand, cds_start, cds_end, exons = entry
        direction = 1 if strand == "+" else -1
        remaining = int(change[1])
        for first, last in exons if direction == 1 else reversed(exons):
            low, high = max(first, cds_start), min(last, cds_end)
            if low > high:
                continue
            bases = high - low + 1
            if remaining > bases:
                remaining -= bases
                continue
            position = low + remaining - 1 if direction == 1 else high - remaining + 1
            if change[2]:
                shift = int(change[2])
                expected_boundary = (
                    (last if direction == 1 else first) if shift > 0 else (first if direction == 1 else last)
                )
                if position != expected_boundary:
                    raise ValueError("unmapped_HGVS")
                position += shift * direction
            ref, alt = change[3], change[4]
            if direction == -1:
                ref, alt = ref.translate(COMPLEMENT), alt.translate(COMPLEMENT)
            return Allele(chrom, position, ref, alt)
        raise ValueError("unmapped_HGVS")

    def exon_skip_junction(self, accession, rna):
        """Map only a single complete coding-exon deletion on the declared RefSeq transcript."""
        match = re.fullmatch(
            r"(NM_\d+)(?:\.(\d+))?(?:\([^()]+\))?:r\.([1-9]\d*)_([1-9]\d*)del(?:,\s*p\.[^;\[\]]*)?",
            str(rna).strip(),
        )
        if not match or not accession or "." not in accession or str(rna).count("r.") != 1:
            return None
        base, version = accession.split(".", 1)
        if match[1] != base or (match[2] and match[2] != version):
            return None
        refseq = self.refseq.get(accession)
        if not refseq:
            return None
        chrom, strand, cds_start, cds_end, exons = refseq
        indexes = range(len(exons)) if strand == "+" else reversed(range(len(exons)))
        coding = 0
        first, last = int(match[3]), int(match[4])
        for ix in indexes:
            start, end = exons[ix]
            low, high = max(cds_start, start), min(cds_end, end)
            if low > high:
                continue
            count = high - low + 1
            if (
                (coding + 1, coding + count) == (first, last)
                and 0 < ix < len(exons) - 1 and (low, high) == (start, end)
            ):
                return {
                    "chrom": chrom.removeprefix("chr"), "left": exons[ix - 1][1],
                    "right": exons[ix + 1][0], "strand": strand,
                    "kind": "exon_skipping", "transcript": accession,
                    "reported_rna": f"r.{first}_{last}del",
                    "mapping": "source_RNA_HGVS_complete_internal_exon",
                }
            coding += count
        return None


def observation(
    source,
    row,
    tissue,
    assay,
    outcome,
    *,
    event=None,
    measurement=None,
    unit=None,
    transcript=None,
    controls="unknown",
    caveat=None,
    original_pmids=None,
):
    title, url, date = PROVENANCE[source]
    return {
        "source": source,
        "title": title,
        "url": url,
        "published": date,
        "source_row": row,
        "tissue": tissue,
        "assay": assay,
        "outcome": outcome,
        "event": event,
        "measurement": measurement,
        "unit": unit,
        "transcript": transcript,
        "controls": controls,
        "caveat": caveat,
        "original_pmids": list(
            original_pmids if original_pmids is not None else ORIGINAL_PUBLICATIONS.get(source, ())
        ),
    }


def format_entry(mapped, study, item, label=None, delta=None, **extra):
    original, allele, hits = mapped
    return {
        "study": study,
        "allele": allele.key,
        "original": original.key,
        "gene": hits[0]["gene"],
        "transcripts": hits,
        "features": features(allele, hits[0]),
        "observation": item,
        "label": label,
        "delta": delta,
        **extra,
    }


def ingest_mfass(root, ref, counts, publish):
    fields = {
        "category",
        "strong_lof",
        "v2_dpsi",
        "chr",
        "ref_allele",
        "alt_allele",
        "snp_position",
        "snp_position_hg38_1based",
        "id",
    }
    with (root / "mfass.tsv").open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not fields <= set(reader.fieldnames or []):
            raise ValueError("MFASS header differs from the expected author table")
        for line, row in enumerate(reader, 2):
            counts["processed_rows"] += 1
            if row["category"] != "mutant":
                counts["controls_or_reference"] += 1
                continue
            counts["mutant_rows"] += 1
            measured = row["strong_lof"]
            if measured not in ("TRUE", "FALSE"):
                counts["no_author_label"] += 1
                continue
            delta = number(row["v2_dpsi"])
            if delta is None:
                raise ValueError(f"MFASS author-classified record {line} has no inclusion change")
            label = int(measured == "TRUE")
            counts["author_eligible"] += 1
            counts["author_positive"] += label
            try:
                old = Allele(row["chr"], int(row["snp_position"]), row["ref_allele"], row["alt_allele"])
                mapped = ref.map(old, "GRCh37")
                author_pos = row["snp_position_hg38_1based"]
                if author_pos not in ("", "NA") and mapped[1].pos != int(author_pos):
                    raise ValueError("author_liftover_disagrees")
            except ValueError as error:
                counts[str(error)] += 1
                continue
            item = (
                observation(
                    "MFASS",
                    row["id"],
                    "reporter_cells",
                    "reporter",
                    "effect" if label else "below_large_loss_threshold",
                    event="exon_inclusion",
                    measurement=delta,
                    unit="inclusion index change",
                    controls="author_qc",
                )
                if publish
                else None
            )
            yield format_entry(
                mapped,
                "MFASS",
                item,
                label,
                delta,
                input_build="GRCh37",
                locus=f"MFASS/{row['id'].rsplit('_', 1)[0]}",
            )


def wai_event(result):
    if result in ("Upstream SE", "Downstream SE"):
        return "exon_skipping"
    if result == "IR":
        return "intron_retention"
    if result.startswith(("Exonic A", "Intronic A")):
        return "alternative_splice_site"
    if "SE" in result:
        return "multiple_reported_changes"
    return None


def ingest_wai(root, ref, counts):
    fields = (
        "Gene",
        "cDNA",
        "RefSeq ID",
        "chr",
        "coordinates (b38)",
        "strand",
        "Splicing result",
        "SpliceAI_max",
    )
    with_book = read_workbook(root, "wai.xlsx")
    try:
        for line, row in records(with_book["Variant_summary"], 1, fields):
            counts["published_rows"] += 1
            change = hgvsc(row["cDNA"])
            pos = row["coordinates (b38)"]
            if not change or type(pos) is not int:
                counts["non_SNV_or_unmapped"] += 1
                continue
            ref_base, alt_base = change[-3], change[-1]
            if row["strand"] == "-":
                ref_base, alt_base = ref_base.translate(COMPLEMENT), alt_base.translate(COMPLEMENT)
            try:
                mapped = ref.map(Allele(str(row["chr"]), pos, ref_base, alt_base), gene=str(row["Gene"]))
            except ValueError as error:
                counts[str(error)] += 1
                continue
            result = str(row["Splicing result"]).strip()
            if not result or "monoallelic" in result.lower() or result == "None":
                outcome, label = "inconclusive", None
            elif result.startswith("Normal"):
                outcome, label = "no_effect_detected", 0
            else:
                outcome, label = "effect", 1
            item = observation(
                "Wai",
                f"Variant_summary!{line}",
                "blood",
                "targeted_rna",
                outcome,
                event=wai_event(result),
                transcript=str(row["RefSeq ID"]).split(":")[0],
                controls="published_interpretable" if label is not None else "unknown",
            )
            yield format_entry(
                mapped,
                "Wai",
                item,
                label,
                input_build="GRCh38",
                hgvs=change,
                predictors={"SpliceAI": number(row["SpliceAI_max"])},
            )
    finally:
        with_book.close()


def join_drost_coordinates(workbook):
    lookup = defaultdict(list)
    fields = (
        "cNomen",
        "Dataset",
        "chrom",
        "position",
        "reference",
        "alternative",
        "SpliceAI_AG",
        "SpliceAI_AL",
        "SpliceAI_DG",
        "SpliceAI_DL",
        "Pangolin_maxchange",
    )
    for _, row in records(workbook["Table S2"], 3, fields):
        if row["Dataset"] == "current dataset":
            key = hgvsc(row["cNomen"])
            if key:
                lookup[key].append(row)
    return lookup


def drost_event(text):
    value = str(text).strip().lower()
    if "pseudo" in value:
        return "pseudoexon_inclusion"
    if "intron retention" in value:
        return "intron_retention"
    if "exon skip" in value:
        return "exon_skipping"
    if "multiple" in value or "combination" in value:
        return "multiple_reported_changes"
    if "splice site" in value or "partial exon" in value or "partial intron" in value:
        return "alternative_splice_site"
    return None


def ingest_drost(root, ref, counts):
    workbook = read_workbook(root, "drost.xlsx")
    try:
        coords = join_drost_coordinates(workbook)
        fields = (
            "#",
            "DNA Variant",
            "Gene",
            "Experiment Type",
            "Tissue",
            "Aberrant splicing observed?",
            "WT trancript present?",
            "Effect category",
            "Variant nomenclature after mRNA splicing analysis",
        )
        tissues = {
            "blood": "blood",
            "fibroblasts": "fibroblasts",
            "cord blood": "cord_blood",
            "plasmid/293t": "hek293t",
            "amniocytes": "amniocytes",
        }
        for line, row in records(workbook["Table S1"], 3, fields):
            if not isinstance(row["#"], (float, int)):
                continue
            counts["assay_rows"] += 1
            tissue = tissues.get(str(row["Tissue"]).strip().lower(), "unknown")
            counts[f"tissue_{tissue}"] += 1
            assay = "targeted_rna" if "on tissue" in str(row["Experiment Type"]) else "reporter"
            change = hgvsc(row["DNA Variant"])
            if not change:
                counts["non_SNV_or_unknown_HGVS"] += 1
                continue
            candidates = {}
            for match in coords[change]:
                try:
                    old = Allele(
                        str(match["chrom"]),
                        int(match["position"]),
                        str(match["reference"]),
                        str(match["alternative"]),
                    )
                    # S1 annotations mention GRCh37. All 192 SNV rows join to S2
                    # coordinates in GRCh38 and pass reference and gene checks there.
                    mapped = ref.map(old, "GRCh38", str(row["Gene"]))
                    candidates[mapped[1].key] = (mapped, match, "GRCh38")
                except (ValueError, TypeError):
                    continue
            if len(candidates) > 1:
                try:
                    resolved = ref.resolve_refseq(row["DNA Variant"]).key
                    if resolved in candidates:
                        candidates = {resolved: candidates[resolved]}
                except ValueError:
                    pass
            if not candidates:
                try:
                    crosswalk_allele = ref.resolve_refseq(row["DNA Variant"])
                    mapped = ref.map(crosswalk_allele, gene=str(row["Gene"]))
                    candidates[mapped[1].key] = (mapped, None, "GRCh38")
                except ValueError:
                    pass
            if len(candidates) != 1:
                counts["coordinate_missing_or_ambiguous"] += 1
                continue
            mapped, match, input_build = next(iter(candidates.values()))
            if assay == "targeted_rna" and tissue == "blood":
                counts["mapped_adult_blood_SNV_assays"] += 1
            result = str(row["Aberrant splicing observed?"]).strip().lower()
            control = str(row["WT trancript present?"]).strip().lower()
            if result == "yes":
                outcome, label = "effect", 1
            elif result == "no" and control == "yes":
                outcome, label = "no_effect_detected", 0
            else:
                outcome, label = "inconclusive", None
            transcript = ACCESSION.search(str(row["DNA Variant"]))
            item = observation(
                "Drost",
                f"Table S1!{line}",
                tissue,
                assay,
                outcome,
                event=drost_event(row["Effect category"]),
                transcript=transcript.group(0) if transcript else None,
                controls="reference_observed" if control == "yes" else "unknown",
            )
            if outcome == "effect" and item["event"] == "exon_skipping":
                junction = ref.exon_skip_junction(
                    item["transcript"], row["Variant nomenclature after mRNA splicing analysis"],
                )
                if junction and junction["chrom"] == mapped[1].chrom:
                    item["observed_junction"] = junction
                    counts["exact_exon_skip_junctions_mapped"] += 1
            scores = {}
            if match:
                deltas = [
                    number(match[key]) for key in ("SpliceAI_AG", "SpliceAI_AL", "SpliceAI_DG", "SpliceAI_DL")
                ]
                scores["SpliceAI"] = max(deltas) if all(d is not None for d in deltas) else None
                pangolin = number(match["Pangolin_maxchange"])
                scores["Pangolin"] = abs(pangolin) if pangolin is not None else None
            yield format_entry(
                mapped, "Drost", item, label, input_build=input_build, hgvs=change, predictors=scores
            )
    finally:
        workbook.close()


def ingest_vex(root, ref, counts):
    with (root / "vex_delta.tsv").open() as handle:
        for line, row in enumerate(csv.DictReader(handle, delimiter="\t"), 2):
            counts["processed_rows"] += 1
            try:
                old = Allele.parse(row["variant"].replace("_", ":"))
                mapped = ref.map(old, "GRCh37")
            except ValueError as error:
                counts[str(error)] += 1
                continue
            for tissue, field in (("k562", "delta_psi_K"), ("hepg2", "delta_psi_H")):
                delta = number(row[field])
                if delta is None:
                    counts["missing_cell_line_measurement"] += 1
                    continue
                item = observation(
                    "VexSeq",
                    f"delta_PSI_values!{line}/{field}",
                    tissue,
                    "reporter",
                    "measured",
                    measurement=delta,
                    unit="PSI percentage points",
                    event="exon_inclusion",
                    controls="author_qc",
                )
                yield format_entry(mapped, "VexSeq", item, delta=delta / 100, input_build="GRCh37")


def ingest_canson(root, ref, counts, known):
    workbook = read_workbook(root, "canson.xlsx")
    try:
        columns = ("Gene", "RefSeq transcript", "HGVSc", "CT reduction: (WT-variant)/WT", "Reference (PMID)")
        lookup = defaultdict(list)
        for line, row in records(workbook["S3"], 8, columns):
            key = (str(row["Gene"]), hgvsc(row["HGVSc"]))
            reduction = number(row["CT reduction: (WT-variant)/WT"])
            if key[1] and reduction is not None:
                lookup[key].append((line, row, reduction))
        specs = [
            ("S11", "HGVSc", "Patient RNA source:Assay method:NMD inhibitor", "effect"),
            ("S12", "HGVS nomenclature", "Reference - Material:Method:NMD inhibitor", "no_effect_detected"),
        ]
        for sheet, variant_field, method_field, patient_outcome in specs:
            required = ["Gene", variant_field, method_field]
            if sheet == "S11":
                required.extend(("Simplified patient vs minigene comparison", "Patient outcome reference"))
            for line, row in records(workbook[sheet], 3, required):
                key = (str(row["Gene"]), hgvsc(row[variant_field]))
                if not row["Gene"] or not row[variant_field]:
                    continue
                pair = lookup[key]
                if not key[1] or not pair:
                    counts["missing_matching_SNV_reporter"] += 1
                    continue
                RNA_method = str(row[method_field]).lower()
                tissue = "unknown"
                if "blood" in RNA_method:
                    tissue = "blood"
                if "fibroblast" in RNA_method and tissue == "unknown":
                    tissue = "fibroblasts"
                if any(s in RNA_method for s in ("lymphoblast", "lcl", "lymphocyte")):
                    tissue = "mixed_or_lymphoid" if tissue != "unknown" else "lymphoid"
                known_alleles = known.get(key, set())
                try:
                    if len(known_alleles) == 1:
                        allele = Allele.parse(next(iter(known_alleles)))
                    else:
                        allele = ref.resolve_refseq(pair[0][1]["HGVSc"])
                    mapped = ref.map(allele, gene=key[0])
                except ValueError as error:
                    counts[str(error)] += 1
                    continue
                status = "reported"
                if "no nmd inhibitor" in RNA_method:
                    status = "assay reported without inhibition of RNA decay"
                comparison = row.get("Simplified patient vs minigene comparison")
                cited = row.get("Patient outcome reference") if sheet == "S11" else row[method_field]
                original_pmids = sorted(set(re.findall(r"PMID\s*:\s*(\d{5,10})", str(cited), re.IGNORECASE)))
                paired = f"{sheet}!{line}"
                counts["mapped_pairs"] += 1
                item = observation(
                    "Canson",
                    paired,
                    tissue,
                    "targeted_rna",
                    patient_outcome,
                    caveat=status,
                    controls="published_interpretable",
                    original_pmids=original_pmids,
                )
                yield format_entry(
                    mapped,
                    "Canson",
                    item,
                    input_build="GRCh38",
                    hgvs=key[1],
                    pair=paired,
                    comparison=str(comparison) if comparison is not None else None,
                )
                for reporter_line, record, reduction in pair:
                    outcome = "effect" if reduction >= 0.2 else "below_reporter_threshold"
                    item = observation(
                        "Canson",
                        f"S3!{reporter_line}",
                        "reporter_cells",
                        "reporter",
                        outcome,
                        transcript=str(record["RefSeq transcript"]),
                        event="canonical_transcript_reduction",
                        measurement=reduction,
                        unit="relative transcript reduction",
                        controls="author_qc",
                        original_pmids=re.findall(r"\d{5,10}", str(record["Reference (PMID)"])),
                    )
                    yield format_entry(
                        mapped,
                        "Canson",
                        item,
                        input_build="GRCh38",
                        hgvs=key[1],
                        pair=paired,
                        comparison=str(comparison) if comparison is not None else None,
                    )
    finally:
        workbook.close()


def prepare(root, lock, output):
    """Write provenance-labelled research rows and outcome-free intake counts."""
    from tempfile import TemporaryDirectory

    import pyarrow as pa
    import pyarrow.parquet as pq

    root, output = Path(root), Path(output)
    manifest = verify_sources(root, lock)
    output.mkdir(parents=True, exist_ok=True)
    ref = References(root)
    assays = {}
    counts = {}
    try:
        for label, parser in (
            ("MFASS", lambda ledger: ingest_mfass(root, ref, ledger, publish=False)),
            ("Wai", lambda ledger: ingest_wai(root, ref, ledger)),
            ("Drost", lambda ledger: ingest_drost(root, ref, ledger)),
            ("VexSeq", lambda ledger: ingest_vex(root, ref, ledger)),
        ):
            ledger = Counter()
            assays[label] = list(parser(ledger))
            ledger["usable_rows"] = len(assays[label])
            counts[label] = dict(ledger)
        known = defaultdict(set)
        for row in assays["Wai"] + assays["Drost"]:
            known[row["gene"], row["hgvs"]].add(row["allele"])
        ledger = Counter()
        assays["Canson"] = list(ingest_canson(root, ref, ledger, known))
        ledger["usable_rows"] = len(assays["Canson"])
        counts["Canson"] = dict(ledger)
    finally:
        ref.sequence.close()
    with TemporaryDirectory(dir=output) as tmp:
        tmp = Path(tmp)
        for study, items in assays.items():
            table = pa.table(
                {
                    "allele": [r["allele"] for r in items],
                    "gene": [r["gene"] for r in items],
                    "study": [study] * len(items),
                    "label": pa.array([r["label"] for r in items], type=pa.int8()),
                    "delta": pa.array([r["delta"] for r in items], type=pa.float64()),
                    "record": [json.dumps(r, allow_nan=False, sort_keys=True) for r in items],
                }
            )
            pq.write_table(table, tmp / f"{study}.parquet", compression="zstd")
        reference = subset_splicemap(root, assays)
        counts["SpliceMap"] = dict(Counter(record["tissue"] for record in reference))
        (tmp / "splicemap.json").write_text(json.dumps(reference, sort_keys=True, allow_nan=False) + "\n")
        (tmp / "intake.json").write_text(json.dumps({"counts": counts, "sources": manifest}, indent=2) + "\n")
        # Publish the intake marker after its complete cohort files.
        for p in sorted(tmp.glob("*.parquet")):
            p.replace(output / p.name)
        (tmp / "splicemap.json").replace(output / "splicemap.json")
        (tmp / "intake.json").replace(output / "intake.json")
    return counts


def open_study(path, study):
    import pyarrow.parquet as pq

    records = pq.read_table(Path(path) / f"{study}.parquet", columns=["record"])["record"].to_pylist()
    return [json.loads(row) for row in records]


def subset_splicemap(root, assays):
    """Join annotated human junctions to aggregate tissue reference observations."""
    target = set()
    for study in ("Wai", "Drost", "VexSeq", "Canson"):
        for row in assays[study]:
            chrom = Allele.parse(row["allele"]).chrom
            for tx in row["transcripts"]:
                target.add(
                    (chrom, tx["junction_left_exon_end"], tx["junction_right_exon_start"], tx["strand"])
                )
    outputs = []
    for tissue in ("blood", "fibroblasts"):
        path = root / f"splicemap_{tissue}.csv.gz"
        if not path.is_file():
            continue
        retained = {}
        with gzip.open(path, "rt") as handle:
            line = next(handle, "")
            if not line.startswith("# name: "):
                raise ValueError(f"Unexpected SpliceMap comment line in {path.name}")
            for row in csv.DictReader(handle):
                if row["novel_junction"] != "False":
                    continue
                # SpliceMap expresses the downstream exon boundary in zero-based coordinates.
                key = (
                    row["Chromosome"].removeprefix("chr"),
                    int(row["Start"]),
                    int(row["End"]) + 1,
                    row["Strand"],
                )
                if key not in target:
                    continue
                median, psi = number(row["median_n"]), number(row["ref_psi"])
                if median is None or median < 0 or psi is None or not 0 <= psi <= 1:
                    continue
                if key in retained:
                    retained[key] = None
                    continue
                retained[key] = {
                    "chrom": key[0],
                    "left": key[1],
                    "right": key[2],
                    "strand": key[3],
                    "tissue": tissue,
                    "reference_psi": psi,
                    "median_site_reads": median,
                    "source": PROVENANCE["SpliceMap"][1],
                    "source_method": "GTEx v8 SpliceMap PSI3, annotated junction",
                }
        outputs.extend([record for _, record in sorted(retained.items()) if record is not None])
    return outputs
