from __future__ import annotations

import json
import os
import shutil
import time
import unittest
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from uuid import uuid4

from fastapi.testclient import TestClient

from splicegraph.api import create_app
from splicegraph.config import Settings
from splicegraph.db import Database, LeaseLost
from splicegraph.genome import Allele, Transcript, read_vcf
from splicegraph.release import Releases
from splicegraph.worker import run_one

PROJECT = Path(__file__).resolve().parents[1]
ROOT = PROJECT / "data/releases"
KEY = PROJECT / "data/release-public.pem"
DEFAULT_RELEASE = "sg-20261201-public-2"


def settings_for(path, **extra):
    return Settings(
        database_url=f"sqlite:///{path}", release_root=ROOT, trust_key=KEY, demo_job_quota=100,
        active_release=DEFAULT_RELEASE, **extra
    )


def request_body(examples, **context):
    return {"variants": [x["variant"] for x in examples], **context}


class GenomeTests(unittest.TestCase):
    def test_vcf_splits_alts_ignores_ids_and_genotypes(self):
        self.assertEqual(
            read_vcf(
                "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
                "chr2\t19\tname\tA\tG,C\t.\tPASS\t.\tGT\t0/1",
                10,
            ),
            ["chr2:19:A:G", "chr2:19:A:C"],
        )

    def test_negative_strand_donor_and_acceptor(self):
        tx = Transcript("ENST.1", "EXAMPLE", "1", "-", "MANE Select", ((10, 20), (31, 50), (91, 110)))
        self.assertEqual(tx.annotation(Allele("1", 30, "C", "T"))["nearest_site"], "donor")
        self.assertEqual(tx.annotation(Allele("1", 21, "C", "T"))["nearest_site"], "acceptor")
        self.assertTrue(tx.annotation(Allele("1", 30, "C", "T"))["canonical"])
        self.assertIsNone(tx.annotation(Allele("1", 111, "C", "T")))

    def test_only_single_base_nuclear_variants_are_valid(self):
        for item in ("MT:100:A:T", "1:0:A:C", "1:100:A:GG", "1:100:A:A", "PSEUDONAME"):
            with self.assertRaises(ValueError):
                Allele.parse(item)


class ReleaseTests(unittest.TestCase):
    def test_catalogue_signature_and_truthful_benchmark(self):
        release = Releases(ROOT, KEY).get(DEFAULT_RELEASE)
        self.assertGreater(release.manifest["observed_catalog_alleles"], 1000)
        self.assertEqual(release.benchmark["external_blood_cohort"]["used"], 91)
        self.assertEqual(release.benchmark["intake"]["MFASS"]["author_eligible"], 27733)
        self.assertFalse(release.training["calibration_serving"])
        self.assertEqual(release.benchmark["active_blood_model"], "blood_only")

    def test_reject_tampered_release(self):
        with TemporaryDirectory() as td:
            tmp = Path(td)
            shutil.copytree(ROOT / DEFAULT_RELEASE, tmp / DEFAULT_RELEASE)
            model = tmp / DEFAULT_RELEASE / "model.json"
            model.write_bytes(model.read_bytes() + b" ")
            with self.assertRaisesRegex(ValueError, "checksum"):
                Releases(tmp, KEY).get(DEFAULT_RELEASE)

    def test_reported_conflict_survives_catalogue_build(self):
        release = Releases(ROOT, KEY).get(DEFAULT_RELEASE)
        with release.connect() as conn:
            hit = conn.execute(
                "SELECT allele FROM observation WHERE source='Canson' AND source_row='S12!9'"
            ).fetchone()
            variants = [
                json.loads(row["body"])
                for row in conn.execute("SELECT body FROM observation WHERE allele=?", (hit["allele"],))
            ]
            self.assertIn("effect", {r["outcome"] for r in variants if r["assay"] == "reporter"})
            self.assertIn(
                "no_effect_detected", {r["outcome"] for r in variants if r["assay"] == "targeted_rna"}
            )


class ApiTests(unittest.TestCase):
    def setUp(self):
        self.directory = TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.settings = settings_for(Path(self.directory.name) / "jobs.db")
        self.db = Database(self.settings.database_url)
        self.releases = Releases(ROOT, KEY)
        self.app = create_app(self.settings)

    def test_batch_before_after_queue_and_csv(self):
        with TestClient(self.app) as client:
            self.assertEqual(client.get("/health/ready").status_code, 200)
            examples = client.get("/v1/examples?limit=5").json()["examples"]
            self.assertEqual(len(examples), 5)
            payload = request_body(examples)
            payload["variants"].append(payload["variants"][0])
            payload["variants"].append("1:100:A:C")
            response = client.post("/v1/jobs", json=payload, headers={"Idempotency-Key": "job-test-0001"})
            self.assertEqual(response.status_code, 202, response.text)
            job_id = response.json()["id"]
            self.assertEqual(client.get(f"/v1/jobs/{job_id}/export").status_code, 409)
            self.assertEqual(client.get(f"/v1/jobs/{job_id}").json()["total"], 7)
            repeat = client.post("/v1/jobs", json=payload, headers={"Idempotency-Key": "job-test-0001"})
            self.assertEqual(repeat.status_code, 200)
            self.assertEqual(repeat.json()["id"], job_id)
            self.assertEqual(
                client.post(
                    "/v1/jobs", json=request_body(examples[:1]), headers={"Idempotency-Key": "job-test-0001"}
                ).status_code,
                409,
            )
            self.assertTrue(run_one(self.db, self.releases))
            self.assertEqual(client.get(f"/v1/jobs/{job_id}").json()["state"], "completed")
            items = client.get(f"/v1/jobs/{job_id}/results?limit=20").json()["results"]
            self.assertEqual(len(items), 7)
            errors = {i["reason"] for i in items if i["status"] == "rejected"}
            self.assertEqual(errors, {"duplicate_allele", "outside_reference_checked_published_catalogue"})
            self.assertTrue(all(row["probability"] is None for row in items))
            ranks = [row["rank"] for row in items if row["status"] == "ranked"]
            self.assertEqual(ranks, list(range(1, len(ranks) + 1)))
            self.assertGreater(sum(len(i["evidence"]) for i in items), 0)
            self.assertIn("evidence_rows", client.get(f"/v1/jobs/{job_id}/export").text.splitlines()[0])
            self.assertEqual(client.get(f"/v1/jobs/{job_id}/results?offset=1&limit=1").json()["total"], 7)
            self.assertEqual(client.get(f"/v1/jobs/{job_id}/results?status=rejected").json()["total"], 2)
            with TestClient(self.app) as stranger:
                self.assertEqual(stranger.get(f"/v1/jobs/{job_id}").status_code, 404)
                self.assertEqual(stranger.get("/v1/jobs").json()["jobs"], [])
            self.assertIsNone(self.db.pending(job_id, 10) or None)

    def test_known_grch37_vcf_and_source_gene_search(self):
        release = self.releases.get(DEFAULT_RELEASE)
        with release.connect() as conn:
            alias = conn.execute("SELECT * FROM alias LIMIT 1").fetchone()
        chrom, position, ref, alt = alias["old_id"].split(":")
        vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        vcf += "\t".join([chrom, position, ".", ref, alt, ".", "PASS", "."])
        with TestClient(self.app) as client:
            search = client.get("/v1/examples?q=BRCA2&limit=2").json()["examples"]
            self.assertEqual({x["gene"] for x in search}, {"BRCA2"})
            job = client.post("/v1/jobs", json={"genome_build": "GRCh37", "vcf": vcf}).json()
            self.assertTrue(run_one(self.db, self.releases))
            rows = client.get(f"/v1/jobs/{job['id']}/results").json()["results"]
            self.assertEqual([r["variant"] for r in rows], [alias["new_id"]])

    def test_hosted_matches_worker_and_exports_evidence(self):
        hosted = create_app(settings_for(Path(self.directory.name) / "unused.db", mode="hosted"))
        with TestClient(self.app) as local, TestClient(hosted) as remote:
            examples = local.get("/v1/examples?limit=5").json()["examples"]
            payload = request_body(examples)
            payload["variants"] += ["1:100:A:C", payload["variants"][0]]
            submitted = local.post("/v1/jobs", json=payload).json()
            self.assertTrue(run_one(self.db, self.releases))
            queued = local.get(f"/v1/jobs/{submitted['id']}/results").json()["results"]
            self.assertEqual(remote.get("/health/ready").status_code, 200)
            self.assertEqual(remote.get("/v1/release").json()["mode"], "hosted")
            result = remote.post("/v1/analysis", json=payload)
            self.assertEqual(result.status_code, 200, result.text)
            self.assertEqual(result.json()["job"]["state"], "completed")
            self.assertEqual(result.json()["results"], queued)
            self.assertEqual(result.json()["csv"], local.get(f"/v1/jobs/{submitted['id']}/export").text)
            self.assertFalse((Path(self.directory.name) / "unused.db").exists())

    def test_hosted_rejects_oversized_batches(self):
        hosted = create_app(settings_for(Path(self.directory.name) / "unused.db", mode="hosted"))
        with TestClient(hosted) as client:
            info = client.get("/v1/release").json()
            self.assertEqual(info["max_batch_variants"], 200)
            response = client.post("/v1/analysis", json={"variants": ["1:100:A:C"] * 201})
            self.assertEqual(response.status_code, 422)
            self.assertEqual(response.json()["detail"], "too_many_alleles")

    def test_requests_are_bounded_and_context_checked(self):
        with TestClient(self.app) as client:
            bad = client.post("/v1/jobs", content=b"{}", headers={"Content-Type": "text/plain"})
            self.assertEqual(bad.status_code, 415)
            bad = client.post(
                "/v1/jobs", json={"tissue": "blood", "assay": "reporter", "variants": ["1:5:A:C"]}
            )
            self.assertEqual(bad.status_code, 422)
            oversized = client.post(
                "/v1/jobs", content=b" " * 600_001, headers={"Content-Type": "application/json"}
            )
            self.assertEqual(oversized.status_code, 413)

    def test_gtex_usage_remains_distinct_from_coverage(self):
        release = self.releases.get(DEFAULT_RELEASE)
        with release.connect() as conn:
            allele = conn.execute(
                """SELECT a.id FROM allele a JOIN tissue_reference r
                ON a.id LIKE r.chrom || ':%'
                AND r.left_pos=JSON_EXTRACT(a.annotations,'$[0].junction_left_exon_end')
                AND r.right_pos=JSON_EXTRACT(a.annotations,'$[0].junction_right_exon_start')
                AND r.strand=JSON_EXTRACT(a.annotations,'$[0].strand')
                WHERE r.tissue='blood' LIMIT 1"""
            ).fetchone()["id"]
        with TestClient(self.app) as client:
            job = client.post("/v1/jobs", json={"assay": "bulk_rnaseq", "variants": [allele]}).json()
            self.assertTrue(run_one(self.db, self.releases))
            result = client.get(f"/v1/jobs/{job['id']}/results").json()["results"][0]
            self.assertEqual(result["status"], "manual_review")
            support = result["tissue_support"]
            self.assertEqual(support["status"], "reference_only")
            self.assertGreaterEqual(support["median_site_reads"], 0)
            self.assertNotIn("fraction", support)

    def test_duplicate_publication_citations_share_one_observation(self):
        with TestClient(self.app) as client:
            job = client.post("/v1/jobs", json={"variants": ["13:32326116:A:G"]}).json()
            self.assertTrue(run_one(self.db, self.releases))
            result = client.get(f"/v1/jobs/{job['id']}/results").json()["results"][0]
            self.assertTrue(result["evidence_disagreement"])
            self.assertEqual(len(result["evidence"]), 2)
            blood = next(item for item in result["evidence"] if item["tissue"] == "blood")
            self.assertEqual({r["source"] for r in blood["source_records"]}, {"Wai", "Canson"})
            self.assertEqual(blood["outcome"], "no_effect_detected")


class QueueTests(unittest.TestCase):
    def setUp(self):
        self.directory = TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.db = Database(f"sqlite:///{self.directory.name}/queue.db")
        self.db.initialize()

    def test_expired_worker_recovery_preserves_committed_progress(self):
        entries = [("1:10:A:C", None), ("1:11:C:G", None)]
        job, _ = self.db.submit(
            "s", "recovery", "1", DEFAULT_RELEASE, "GRCh38", "blood", "targeted_rna", entries, quota=10
        )
        first = self.db.claim(45, 4)
        self.assertFalse(
            self.db.progress(first, [{"ordinal": 1, "status": "ranked", "ranking_score": 1}], 45)
        )
        with self.db.connect(write=True) as db:
            self.db.sql(db, "UPDATE jobs SET lease_until=? WHERE id=?", (time.time() - 2, job["id"]))
        recovered = self.db.claim(45, 4)
        self.assertEqual(recovered["id"], job["id"])
        self.assertNotEqual(recovered["lease_token"], first["lease_token"])
        with self.assertRaises(LeaseLost):
            self.db.progress(first, [{"ordinal": 2, "status": "ranked", "ranking_score": 5}], 45)
        self.assertEqual([row["ordinal"] for row in self.db.pending(job["id"], 4)], [2])
        self.assertTrue(
            self.db.progress(
                recovered, [{"ordinal": 2, "status": "direct_review", "ranking_score": None}], 45
            )
        )
        self.assertEqual(self.db.get("s", job["id"])["complete"], 2)


@unittest.skipUnless(
    os.environ.get("SPLICEGRAPH_TEST_POSTGRES_URL"), "Provide a disposable PostgreSQL endpoint"
)
class PostgreSQLTests(unittest.TestCase):
    def test_lab_identity_parallel_claims_and_completion(self):
        with TemporaryDirectory() as td:
            token_a, token_b = "test-api-key-first-00000000000000", "test-api-key-second-0000000000000"
            prefix = "test." + uuid4().hex
            keys = Path(td) / "keys.json"
            keys.write_text(
                json.dumps(
                    {
                        sha256(token_a.encode()).hexdigest(): {
                            "workspace": prefix + ".a",
                            "role": "operator",
                        },
                        sha256(token_b.encode()).hexdigest(): {
                            "workspace": prefix + ".b",
                            "role": "researcher",
                        },
                    }
                )
            )
            settings = Settings(
                database_url=os.environ["SPLICEGRAPH_TEST_POSTGRES_URL"],
                release_root=ROOT,
                trust_key=KEY,
                mode="lab",
                keys_path=keys,
                active_release=DEFAULT_RELEASE,
            )
            db = Database(settings.database_url)
            releases = Releases(ROOT, KEY)
            try:
                with TestClient(create_app(settings)) as client:
                    examples = client.get("/v1/examples?limit=6").json()["examples"]
                    self.assertEqual(client.get("/v1/jobs").status_code, 401)
                    author = {"Authorization": "Bearer " + token_a}
                    unrelated = {"Authorization": "Bearer " + token_b}
                    ids = []
                    for i in range(6):
                        response = client.post(
                            "/v1/jobs",
                            headers={**author, "Idempotency-Key": f"batch-test-{i}"},
                            json=request_body(examples),
                        )
                        self.assertEqual(response.status_code, 202, response.text)
                        ids.append(response.json()["id"])
                    self.assertEqual(client.get(f"/v1/jobs/{ids[0]}", headers=unrelated).status_code, 404)
                    self.assertEqual(client.get("/v1/metrics", headers=unrelated).status_code, 403)
                    with ThreadPoolExecutor(max_workers=6) as pool:
                        self.assertTrue(all(pool.map(lambda _: run_one(db, releases), ids)))
                    for ident in ids:
                        info = client.get(f"/v1/jobs/{ident}", headers=author).json()
                        self.assertEqual(
                            (info["state"], info["complete"], info["attempts"]), ("completed", 6, 1)
                        )
                    self.assertGreaterEqual(
                        client.get("/v1/metrics", headers=author).json()["completed_sample"], 6
                    )
            finally:
                with db.connect(write=True) as connection:
                    db.sql(
                        connection, "DELETE FROM jobs WHERE owner IN (?,?)", (prefix + ".a", prefix + ".b")
                    )


if __name__ == "__main__":
    unittest.main()
