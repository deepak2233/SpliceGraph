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
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from cryptography.exceptions import InvalidSignature
from cryptography.hazmat.primitives import serialization
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey, Ed25519PublicKey

from .external import parse_coverage, parse_scores
from .genome import FEATURES, Allele
from .sources import digest

RELEASE_PATTERN = re.compile(r"[a-z0-9][a-z0-9._-]{1,63}")
SERVING_STUDIES = ("Wai", "Drost", "VexSeq", "Canson")
RELEASE_FILES = {"catalog.sqlite3", "model.json", "benchmark.json"}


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


def build_catalog(path, study_rows, scores_file, coverage_file, reference):
    grouped = defaultdict(list)
    for row in study_rows:
        grouped[row["allele"]].append(row)

    with sqlite3.connect(path) as conn:
        conn.executescript("""
            CREATE TABLE allele(id TEXT PRIMARY KEY, gene TEXT NOT NULL, annotations TEXT NOT NULL);
            CREATE INDEX allele_gene ON allele(gene, id);
            CREATE TABLE alias(old_id TEXT PRIMARY KEY, new_id TEXT NOT NULL REFERENCES allele(id));
            CREATE TABLE observation(
                allele TEXT NOT NULL REFERENCES allele(id), source TEXT NOT NULL,
                source_row TEXT NOT NULL, body TEXT NOT NULL, PRIMARY KEY(allele,source,source_row));
            CREATE TABLE predictor(
                allele TEXT NOT NULL REFERENCES allele(id), provider TEXT NOT NULL, version TEXT NOT NULL,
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
        for provider, version, key, payload in parse_scores(scores_file, set(grouped)):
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
    return len(grouped)


def make_release(
    prepared, model_path, report, destination, release_id, key, external_scores=None, coverage=None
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
        variants = build_catalog(staged / "catalog.sqlite3", rows, external_scores, coverage, reference)
        shutil.copyfile(model_path, staged / "model.json")
        shutil.copyfile(report, staged / "benchmark.json")
        manifest = {
            "version": 1,
            "release_id": release_id,
            "reference": "GRCh38",
            "annotation": "GENCODE 50 and MANE 1.4",
            "observed_catalog_alleles": variants,
            "cohorts": list(SERVING_STUDIES),
            "policy": model["policy"],
            "files": {p: digest(staged / p) for p in sorted(RELEASE_FILES)},
            "inputs": {
                k: {"sha256": e["sha256"], "terms": e["terms"], "urls": e["urls"]}
                for k, e in source_data["sources"].items()
            },
            "external_scores_sha256": digest(Path(external_scores)) if external_scores else None,
            "coverage_sha256": digest(Path(coverage)) if coverage else None,
            "tissue_reference_junctions": len(reference),
        }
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
        if (
            self.manifest["version"] != 1
            or self.manifest["release_id"] != release_id
            or set(self.manifest["files"]) != RELEASE_FILES
        ):
            raise ValueError("Unsupported release manifest")
        self.catalog_bytes = None
        for file, checksum in self.manifest["files"].items():
            resource = path / file
            if file == "catalog.sqlite3" and not resource.is_file():
                with gzip.open(resource.with_suffix(".sqlite3.gz"), "rb") as compressed:
                    self.catalog_bytes = compressed.read()
                actual = sha256(self.catalog_bytes).hexdigest()
            else:
                actual = digest(resource)
            if actual != checksum:
                raise ValueError(f"Release checksum mismatch for {file}")
        self.training = read_json(path / "model.json")
        model_integrity(self.training)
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
