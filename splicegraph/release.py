"""Immutable signed catalogue used by both the API and the workers."""

from __future__ import annotations

import base64
import gzip
import json
import os
import re
import shutil
import sqlite3
from collections import defaultdict
from contextlib import nullcontext
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from cryptography.exceptions import InvalidSignature
from cryptography.hazmat.primitives import serialization
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey, Ed25519PublicKey

from .external import parse_coverage, parse_scores
from .genome import CHROMS, FEATURES, Allele
from .reference import GenomeReference, check_reference_inputs, install_reference
from .sources import digest

RELEASE_PATTERN = re.compile(r"[a-z0-9][a-z0-9._-]{1,63}")
SERVING_STUDIES = ("Wai", "Drost", "VexSeq", "Canson")
RELEASE_FILES = {"catalog.sqlite3", "model.json", "benchmark.json"}
MAX_CATALOG_BYTES = 128 * 1024 * 1024


def json_encode(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def read_json(path):
    return json.loads(path.read_text())


def generate_keys(private_path, public_path):
    key = Ed25519PrivateKey.generate()
    private = Path(private_path)
    public = Path(public_path)
    if private.exists() or public.exists():
        raise ValueError("Key output exists")
    secret = key.private_bytes(
        serialization.Encoding.PEM, serialization.PrivateFormat.PKCS8, serialization.NoEncryption()
    )
    with os.fdopen(os.open(private, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600), "wb") as handle:
        handle.write(secret)
    with public.open("xb") as handle:
        handle.write(
            key.public_key().public_bytes(
                serialization.Encoding.PEM, serialization.PublicFormat.SubjectPublicKeyInfo
            )
        )


def model_integrity(model):
    if model["feature_names"] != FEATURES:
        raise ValueError("Unsupported model feature order")
    expected = {
        "blood_transfer": len(FEATURES) + 2,
        "blood_only": len(FEATURES),
        "pooled": len(FEATURES),
        "reporter_loss": len(FEATURES),
        "reporter_signed": len(FEATURES),
        "calibrator": 1,
        "blood_only_calibrator": 1,
    }
    import math

    for name, shape in expected.items():
        spec = model["models"][name]
        if len(spec["weights"]) != shape or not all(
            math.isfinite(x) for x in [spec["intercept"], *spec["weights"]]
        ):
            raise ValueError(f"Invalid frozen coefficients for {name}")
    if "sequence" in model:
        from .events import validate_motif_model
        from .sequence import validate_sequence_model

        validate_sequence_model(model["sequence"])
        validate_motif_model(model["sequence"]["motifs"])


def build_catalog(path, study_rows, scores_file, coverage_file, reference, *,
                  ref=None, scope="panel", examples=()):
    grouped = defaultdict(list)
    for row in study_rows:
        grouped[row["allele"]].append(row)

    with sqlite3.connect(path) as conn:
        conn.row_factory = sqlite3.Row
        conn.executescript("""
            CREATE TABLE allele(id TEXT PRIMARY KEY, gene TEXT NOT NULL, annotations TEXT NOT NULL);
            CREATE INDEX allele_gene ON allele(gene, id);
            CREATE TABLE alias(old_id TEXT PRIMARY KEY, new_id TEXT NOT NULL REFERENCES allele(id));
            CREATE TABLE observation(
                allele TEXT NOT NULL REFERENCES allele(id), source TEXT NOT NULL,
                source_row TEXT NOT NULL, body TEXT NOT NULL, PRIMARY KEY(allele,source,source_row));
            CREATE TABLE predictor(
                allele TEXT NOT NULL, provider TEXT NOT NULL, version TEXT NOT NULL,
                tissue TEXT NOT NULL, assay TEXT NOT NULL, body TEXT NOT NULL,
                PRIMARY KEY(allele,provider,version,tissue,assay));
            CREATE TABLE coverage(
                chrom TEXT NOT NULL, left_pos INTEGER NOT NULL, right_pos INTEGER NOT NULL,
                strand TEXT NOT NULL, tissue TEXT NOT NULL, body TEXT NOT NULL,
                PRIMARY KEY(chrom,left_pos,right_pos,strand,tissue));
            CREATE TABLE tissue_reference(
                chrom TEXT NOT NULL, left_pos INTEGER NOT NULL, right_pos INTEGER NOT NULL,
                strand TEXT NOT NULL, tissue TEXT NOT NULL, body TEXT NOT NULL,
                PRIMARY KEY(chrom,left_pos,right_pos,strand,tissue));
        """)
        aliases = defaultdict(set)
        for key, rows in sorted(grouped.items()):
            hit_map = {}
            for row in rows:
                for hit in row["transcripts"]:
                    hit_map.setdefault(hit["transcript"], hit)
                if row["input_build"] == "GRCh37":
                    aliases[row["original"]].add(key)
            # Keep the reference order used to extract the shared feature vector.
            ordered = sorted(
                hit_map.values(),
                key=lambda t: (
                    t["status"] != "MANE Select",
                    t["status"] != "MANE Plus Clinical",
                    t["distance"],
                    t["gene"],
                    t["transcript"],
                ),
            )
            # Preserve the gene supported by the most sources for variants near overlapping genes.
            gene = rows[0]["gene"]
            if any(row["study"] in ("Wai", "Drost") for row in rows):
                gene = next(row["gene"] for row in rows if row["study"] in ("Wai", "Drost"))
            ordered.sort(key=lambda t: t["gene"] != gene)
            conn.execute("INSERT INTO allele VALUES (?,?,?)", (key, gene, json_encode(ordered)))
            for row in rows:
                evidence = row["observation"]
                conn.execute(
                    "INSERT OR IGNORE INTO observation VALUES (?,?,?,?)",
                    (key, evidence["source"], evidence["source_row"], json_encode(evidence)),
                )
        for old, targets in sorted(aliases.items()):
            if len(targets) == 1:
                conn.execute("INSERT INTO alias VALUES (?,?)", (old, next(iter(targets))))
        metadata = install_reference(conn, ref, study_rows, scope, examples) if ref is not None else None
        genome = GenomeReference(conn, metadata, ref.chain, None) if metadata else None

        def eligible(a):
            if a.key in grouped:
                return True
            if genome is None:
                return False
            if scope == "genome":
                return ref.base(a) == a.ref and bool(genome.at(a))
            return genome.read(a.chrom, a.pos, a.pos) == a.ref and bool(genome.at(a))

        for provider, version, key, payload in parse_scores(scores_file, eligible):
            conn.execute(
                "INSERT INTO predictor VALUES (?,?,?,?,?,?)",
                (key, provider, version, payload["tissue"], payload["assay"], json_encode(payload)),
            )
        for key, payload in parse_coverage(coverage_file):
            conn.execute("INSERT INTO coverage VALUES (?,?,?,?,?,?)", (*key, json_encode(payload)))
        for row in reference:
            conn.execute(
                "INSERT INTO tissue_reference VALUES (?,?,?,?,?,?)",
                (*(row[key] for key in ("chrom", "left", "right", "strand", "tissue")), json_encode(row)),
            )
    return len(grouped), metadata


def make_release(
    prepared, model_path, report, destination, release_id, key, external_scores=None, coverage=None,
    *, reference_inputs=None, scope="panel"
):
    from .ingest import open_study

    if RELEASE_PATTERN.fullmatch(release_id) is None:
        raise ValueError("Invalid release identifier")
    prepared, model_path, report, destination = map(Path, (prepared, model_path, report, destination))
    target = destination / release_id
    if target.exists():
        raise ValueError("Release already exists")
    destination.mkdir(parents=True, exist_ok=True)
    model, evaluation = read_json(model_path), read_json(report)
    model_integrity(model)
    if evaluation["model_sha256"] != digest(model_path):
        raise ValueError("Benchmark does not belong to frozen model")
    for study, checksum in model["source_hashes"].items():
        if digest(prepared / f"{study}.parquet") != checksum:
            raise ValueError("Prepared cohort differs from the frozen model")
    source_data = read_json(prepared / "intake.json")
    reference = read_json(prepared / "splicemap.json")
    signing_key = serialization.load_pem_private_key(Path(key).read_bytes(), password=None)
    if not isinstance(signing_key, Ed25519PrivateKey):
        raise ValueError("Ed25519 signing key required")
    with TemporaryDirectory(dir=destination, prefix=".stage-") as work:
        staged = Path(work) / release_id
        staged.mkdir()
        rows = [row for s in SERVING_STUDIES for row in open_study(prepared, s)]
        files = set(RELEASE_FILES)
        ref, examples = None, []
        if model.get("sequence"):
            from .ingest import References
            from .sequence_research import REFERENCE_FILES, SMITH_FILE, SMITH_URL, smith_rows

            if reference_inputs is None or scope not in ("panel", "genome"):
                raise ValueError("A sequence release requires locked input files and a reference scope")
            reference_inputs = Path(reference_inputs)
            check_reference_inputs(reference_inputs, source_data["sources"], (*REFERENCE_FILES, SMITH_FILE))
            ref = References(reference_inputs, all_basic=True, load_crosswalk=False)
        try:
            if ref is not None:
                heldout, _ = smith_rows(reference_inputs / SMITH_FILE, ref)
                stored = {row["allele"] for row in rows}
                for row in heldout:
                    if row["gene"] == "MLH1" and row["allele"] not in stored and len(examples) < 4:
                        examples.append({"gene": row["gene"], "variant": row["allele"],
                                         "source": SMITH_URL, "source_row": row["source_row"],
                                         "grch37_variant": row["original"]})
            variants, ref_metadata = build_catalog(
                staged / "catalog.sqlite3", rows, external_scores, coverage, reference,
                ref=ref, scope=scope, examples=examples,
            )
        finally:
            if ref is not None:
                ref.sequence.close()
        if ref_metadata is not None:
            files.add("lift.chain.gz")
            shutil.copyfile(reference_inputs / "lift.chain.gz", staged / "lift.chain.gz")
            if scope == "genome":
                files.add("reference.2bit")
                shutil.copyfile(reference_inputs / "hg38.2bit", staged / "reference.2bit")
        shutil.copyfile(model_path, staged / "model.json")
        shutil.copyfile(report, staged / "benchmark.json")
        manifest = {
            "version": 2 if ref_metadata is not None else 1,
            "release_id": release_id,
            "reference": "GRCh38",
            "annotation": "GENCODE 50 and MANE 1.4",
            "observed_catalog_alleles": variants,
            "cohorts": list(SERVING_STUDIES),
            "policy": model["policy"],
            "files": {p: digest(staged / p) for p in sorted(files)},
            "inputs": {
                k: {"sha256": e["sha256"], "terms": e["terms"], "urls": e["urls"]}
                for k, e in source_data["sources"].items()
            },
            "external_scores_sha256": digest(Path(external_scores)) if external_scores else None,
            "coverage_sha256": digest(Path(coverage)) if coverage else None,
            "tissue_reference_junctions": len(reference),
        }
        if ref_metadata is not None:
            manifest["genome_reference"] = ref_metadata
            manifest["catalogue_bytes"] = (staged / "catalog.sqlite3").stat().st_size
        data = json_encode(manifest).encode()
        (staged / "release.json").write_bytes(data)
        (staged / "release.sig").write_bytes(base64.b64encode(signing_key.sign(data)) + b"\n")
        staged.rename(target)
    return manifest


class Release:
    def __init__(self, path, release_id, public_key):
        self.path = path
        body = (path / "release.json").read_bytes()
        signature = base64.b64decode((path / "release.sig").read_bytes().strip(), validate=True)
        try:
            public_key.verify(signature, body)
        except InvalidSignature as error:
            raise ValueError("Release signature could not be verified") from error
        self.manifest = json.loads(body)
        self.reference_metadata = self.manifest.get("genome_reference")
        self.chain = None
        self.sequence_path = None
        version = self.manifest["version"]
        keys = set(RELEASE_FILES)
        if version == 2:
            genome = self.reference_metadata or {}
            contigs = genome.get("contigs", {})
            if (
                (scope := genome.get("scope")) not in ("panel", "genome") or set(contigs) != CHROMS
                or not all(type(n) is int and 0 < n <= 300_000_000 for n in contigs.values())
                or type(self.manifest.get("catalogue_bytes")) is not int
            ):
                raise ValueError("Invalid reference index manifest")
            keys.add("lift.chain.gz")
            if scope == "genome":
                keys.add("reference.2bit")
                self.sequence_path = path / "reference.2bit"
        if (
            version not in (1, 2)
            or self.manifest["release_id"] != release_id
            or set(self.manifest["files"]) != keys
        ):
            raise ValueError("Unsupported release manifest")
        self.catalog_bytes = None
        for file, checksum in self.manifest["files"].items():
            resource = path / file
            if file == "catalog.sqlite3" and not resource.is_file():
                with gzip.open(resource.with_suffix(".sqlite3.gz"), "rb") as compressed:
                    limit = self.manifest.get("catalogue_bytes", MAX_CATALOG_BYTES)
                    if not 1 <= limit <= MAX_CATALOG_BYTES:
                        raise ValueError("Compressed catalogue exceeds its supported size")
                    self.catalog_bytes = compressed.read(limit + 1)
                    if len(self.catalog_bytes) > limit:
                        raise ValueError("Compressed catalogue exceeds its declared size")
                actual = sha256(self.catalog_bytes).hexdigest()
            else:
                actual = digest(resource)
            if actual != checksum:
                raise ValueError(f"Release checksum mismatch for {file}")
        self.training = read_json(path / "model.json")
        model_integrity(self.training)
        if version == 2:
            from pyliftover import LiftOver

            if "sequence" not in self.training:
                raise ValueError("Reference release is missing sequence model")
            self.chain = LiftOver(str(path / "lift.chain.gz"))
        self.benchmark = read_json(path / "benchmark.json")
        self.release_id = release_id

    def connect(self):
        from contextlib import closing

        if self.catalog_bytes is None:
            path = (self.path / "catalog.sqlite3").resolve().as_uri()
            conn = sqlite3.connect(f"{path}?mode=ro&immutable=1", uri=True)
        else:
            conn = sqlite3.connect(":memory:")
            try:
                conn.deserialize(self.catalog_bytes)
                conn.execute("PRAGMA query_only=ON")
            except Exception:
                conn.close()
                raise
        conn.row_factory = sqlite3.Row
        return closing(conn)

    def examples(self, term="", limit=12):
        with self.connect() as conn:
            if term:
                clean = term.upper().removeprefix("CHR")
                pattern = clean.replace("%", "\\%").replace("_", "\\_") + "%"
                return [
                    dict(row)
                    for row in conn.execute(
                        "SELECT id AS variant, gene FROM allele WHERE gene LIKE ? ESCAPE '\\' OR id LIKE ? ESCAPE '\\' ORDER BY gene, id LIMIT ?",
                        (pattern, pattern, limit),
                    )
                ]
            # Include sites from distinct genes and varied distances for the demonstration.
            chosen = ["BRCA2", "BRCA1", "FBN1", "ATM", "COL4A1", "DMD", "CFTR", "AIFM1", "COL2A1"]
            rows = []
            for gene in chosen:
                hit = conn.execute(
                    """SELECT a.id AS variant, a.gene FROM allele a
                    WHERE gene = ? ORDER BY EXISTS(
                      SELECT 1 FROM observation o WHERE o.allele=a.id
                        AND o.source='Canson' AND o.source_row='S12!9'
                    ) DESC, EXISTS(
                      SELECT 1 FROM observation o WHERE o.allele=a.id AND o.source='Canson'
                    ) DESC, NOT EXISTS(
                      SELECT 1 FROM observation o WHERE o.allele=a.id AND o.source IN ('Wai','Drost')
                    ) DESC, a.id LIMIT 1""",
                    (gene,),
                ).fetchone()
                if hit:
                    rows.append(dict(hit))
            return rows[:limit]

    @staticmethod
    def load_allele(conn, key, build):
        allele = Allele.parse(key)
        if build == "GRCh37":
            hit = conn.execute("SELECT new_id FROM alias WHERE old_id=?", (allele.key,)).fetchone()
            if hit is None:
                raise ValueError("unmapped_observed_GRCh37_variant")
            allele = Allele.parse(hit["new_id"])
        match = conn.execute("SELECT annotations FROM allele WHERE id=?", (allele.key,)).fetchone()
        if not match:
            raise ValueError("outside_reference_checked_published_catalogue")
        return allele, json.loads(match["annotations"])

    def genome(self, conn):
        if self.reference_metadata is None:
            return nullcontext()
        return GenomeReference(conn, self.reference_metadata, self.chain, self.sequence_path)

    def resolve(self, conn, key, build, genome):
        if genome is None:
            allele, transcripts = self.load_allele(conn, key, build)
            return allele, transcripts, True, None
        allele, reason = genome.check(Allele.parse(key), build)
        if reason:
            return allele, [], False, reason
        row = conn.execute("SELECT annotations FROM allele WHERE id=?", (allele.key,)).fetchone()
        mapped = genome.at(allele)
        if row is not None:
            stored = json.loads(row["annotations"])
            seen = {t["transcript"] for t in stored}
            return allele, (stored + [t for t in mapped if t["transcript"] not in seen])[:8], True, None
        return allele, mapped, False, None if mapped else "no_supported_spliced_transcript"


class Releases:
    def __init__(self, root, public_key):
        self.root = Path(root).resolve()
        self.key = serialization.load_pem_public_key(Path(public_key).read_bytes())
        if not isinstance(self.key, Ed25519PublicKey):
            raise ValueError("Ed25519 trust key required")

    @lru_cache(maxsize=6)
    def get(self, release_id):
        if RELEASE_PATTERN.fullmatch(release_id) is None:
            raise ValueError("Invalid release identifier")
        return Release(self.root / release_id, release_id, self.key)
