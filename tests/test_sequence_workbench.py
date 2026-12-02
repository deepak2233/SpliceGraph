from __future__ import annotations

import csv
import io
import json
import os
import sqlite3
import unittest
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from uuid import uuid4

from fastapi.testclient import TestClient

from splicegraph.api import create_app
from splicegraph.config import DEFAULT_RELEASE, Settings
from splicegraph.db import SCHEMA, Database
from splicegraph.events import predict_events
from splicegraph.genome import Allele, Transcript
from splicegraph.observability import assess
from splicegraph.provider_spliceai import parse_spliceai_line
from splicegraph.release import Releases, json_encode
from splicegraph.worker import run_one

DATA = Path(__file__).resolve().parents[1] / "data"
ROOT, KEY = DATA / "releases", DATA / "release-public.pem"
LEGACY = "sg-20261201-public-2"
VCF_HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tprivate-sample"


def settings(**options):
    return Settings(release_root=ROOT, trust_key=KEY, **options)


class HumanSequenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.releases = Releases(ROOT, KEY)
        cls.release = cls.releases.get(DEFAULT_RELEASE)
        cls.examples = cls.release.reference_metadata["examples"]

    def test_readme_two_slot_example_and_bulk_alternative(self):
        payload = json.loads((DATA.parent / "examples/two-slots.json").read_text())
        with TestClient(create_app(settings(mode="hosted"))) as client:
            released = client.get("/v1/release").json()["reference_examples"]
            targeted = client.post("/v1/analysis", json=payload)
            bulk = client.post("/v1/analysis", json={**payload, "assay": "bulk_rnaseq"})
        self.assertEqual([example["variant"] for example in released], payload["variants"])
        self.assertEqual(targeted.status_code, 200, targeted.text)
        self.assertEqual(bulk.status_code, 200, bulk.text)
        batch = targeted.json()
        self.assertEqual(batch["allocation"], {"budget": 2, "eligible": 4, "allocated": 2, "unfilled": 0})
        self.assertEqual(
            [(r["variant"], r["lab_slot"]) for r in batch["results"]],
            [("3:36996608:T:A", 1), ("3:36996623:G:C", 2), ("3:36996585:A:T", None), ("3:36996648:T:A", None)],
        )
        event = batch["results"][0]["candidate_event"]
        self.assertEqual((event["kind"], event["transcript"]), ("exon_skipping", "ENST00000231790.8"))
        self.assertIsNone(batch["results"][1]["candidate_event"])
        self.assertEqual(bulk.json()["allocation"], {"budget": 2, "eligible": 0, "allocated": 0, "unfilled": 2})
        self.assertEqual(
            {(r["status"], r["reason"]) for r in bulk.json()["results"]},
            {("manual_review", "bulk_assay_coverage_reference_only")},
        )

    def test_readme_brca2_example_keeps_conflicting_observations(self):
        with TestClient(create_app(settings(mode="hosted"))) as client:
            response = client.post("/v1/analysis", json={"variants": ["13:32326116:A:G"], "budget": 1})
        self.assertEqual(response.status_code, 200, response.text)
        batch = response.json()
        self.assertEqual(batch["allocation"], {"budget": 1, "eligible": 0, "allocated": 0, "unfilled": 1})
        row, = batch["results"]
        self.assertEqual((row["gene"], row["status"]), ("BRCA2", "direct_review"))
        self.assertTrue(row["evidence_disagreement"])
        observations = {(item["assay"], item["tissue"], item["outcome"]) for item in row["evidence"]}
        self.assertIn(("targeted_rna", "blood", "no_effect_detected"), observations)
        self.assertIn(("reporter", "reporter_cells", "effect"), observations)

    def test_documented_request_models_resolve_in_all_modes(self):
        for mode, route in [("hosted", "/v1/analysis"), ("demo", "/v1/jobs"), ("lab", "/v1/jobs")]:
            with self.subTest(mode=mode), TemporaryDirectory() as td:
                options = {}
                if mode == "lab":
                    key_file = Path(td) / "keys.json"
                    key_file.write_text(json.dumps({"0" * 64: {"workspace": "docs", "role": "researcher"}}))
                    options = {"database_url": "postgresql://localhost/splicegraph", "keys_path": key_file}
                spec = create_app(settings(mode=mode, **options)).openapi()
                models = spec["components"]["schemas"]
                endpoints = [(route, "JobRequest")]
                if mode == "lab":
                    endpoints.append(("/v1/jobs/{job_id}/observations", "ObservationRequest"))
                for path, model in endpoints:
                    body = spec["paths"][path]["post"]["requestBody"]["content"]["application/json"]["schema"]
                    self.assertEqual(body["$ref"], "#/components/schemas/" + model)
                    self.assertIn("#/components/schemas/AssayInterval", json.dumps(models[model]))
                    self.assertIn("AssayInterval", models)

    def test_off_catalogue_grch38_and_grch37_are_equivalent(self):
        example = self.examples[0]
        with TestClient(create_app(settings(mode="hosted"))) as client:
            first = client.post("/v1/analysis", json={"variants": [example["variant"]], "budget": 1}).json()
            lifted = client.post("/v1/analysis", json={
                "variants": [example["grch37_variant"]], "genome_build": "GRCh37", "budget": 1,
            }).json()
        a, b = first["results"][0], lifted["results"][0]
        self.assertEqual((a["variant"], b["variant"]), (example["variant"], example["variant"]))
        self.assertFalse(a["catalogue_match"])
        self.assertEqual(a["reference_status"], "verified")
        self.assertEqual(a["sequence_model"], b["sequence_model"])
        self.assertEqual(a["transcript"], b["transcript"])
        self.assertTrue(a["transcript"].startswith("ENST"))
        self.assertEqual(a["gene"], example["gene"])
        self.assertEqual(a["probability"], None)
        self.assertEqual(a["evidence"], [])
        self.assertEqual(a["lab_slot"], 1)

    def test_invalid_unknown_and_duplicate_inputs_are_distinct(self):
        key = self.examples[0]["variant"]
        a = Allele.parse(key)
        bad_ref = next(b for b in "ACGT" if b not in (a.ref, a.alt))
        variants = [key, "chr" + key, f"{a.chrom}:{a.pos}:{bad_ref}:{a.alt}",
                    "1:248956423:A:C", "1:1:A:C", "MT:1:A:C", "1:1_000:A:C", "1:١٠٠:A:C",
                    "1:100:A:AT", "1:100:A:A", "private text"]
        with TestClient(create_app(settings(mode="hosted"))) as client:
            data = client.post("/v1/analysis", json={"variants": variants, "budget": 3}).json()
        rows = {row["ordinal"]: row for row in data["results"]}
        self.assertEqual(rows[2]["reason"], "duplicate_allele")
        self.assertEqual(rows[3]["reason"], "reference_mismatch")
        self.assertEqual(rows[4]["reason"], "position_outside_GRCh38_chromosome")
        self.assertEqual(rows[5]["status"], "manual_review")
        self.assertEqual(rows[5]["reason"], "outside_hosted_reference_panel")
        self.assertEqual(rows[5]["reference_status"], "unavailable")
        self.assertEqual(rows[6]["reason"], "unsupported_chromosome")
        self.assertEqual(rows[7]["reason"], "invalid_position")
        self.assertEqual(rows[8]["reason"], "invalid_position")
        self.assertEqual(rows[9]["reason"], "unsupported_allele")
        self.assertEqual(rows[10]["reason"], "unsupported_allele")
        self.assertIsNone(rows[11]["input_variant"])
        self.assertEqual(data["allocation"], {"budget": 3, "eligible": 1, "allocated": 1, "unfilled": 2})
        exported = {int(row["ordinal"]): row for row in csv.DictReader(io.StringIO(data["csv"]))}
        self.assertEqual(exported[2]["reason"], "duplicate_allele")
        self.assertEqual(exported[2]["input_variant"], key)
        self.assertEqual(exported[3]["input_variant"], variants[2])
        self.assertEqual(exported[11]["input_variant"], "")

    def test_vcf_metadata_and_multi_allelic_privacy(self):
        a = Allele.parse(self.examples[0]["variant"])
        other = next(b for b in "ACGT" if b not in (a.ref, a.alt))
        vcf = ("\ufeff##fileformat=VCFv4.2\r\n##reference=GRCh38.p14\r\n" + VCF_HEADER +
               f"\r\nchr{a.chrom}\t{a.pos}\tprivate-id\t{a.ref}\t{a.alt},{other}\t.\tPASS"
               "\tprivate-note\tGT\t0/1\r\n")
        with TestClient(create_app(settings(mode="hosted"))) as client:
            wrong = client.post("/v1/analysis", json={"vcf": vcf, "genome_build": "GRCh37"})
            self.assertEqual(wrong.json()["detail"], "VCF_reference_build_mismatch")
            right = client.post("/v1/analysis", json={"vcf": vcf, "budget": 1})
        self.assertEqual(right.status_code, 200, right.text)
        self.assertEqual(len(right.json()["results"]), 2)
        self.assertNotIn("private-", right.text)
        self.assertEqual(right.json()["allocation"]["allocated"], 1)
        csv_rows = list(csv.DictReader(io.StringIO(right.json()["csv"])))
        self.assertEqual([row["lab_slot"] for row in csv_rows], ["1", ""])

    def test_assay_targets_change_feasibility_and_allocation(self):
        a = Allele.parse(self.examples[0]["variant"])
        with TestClient(create_app(settings(mode="hosted"))) as client:
            initial = client.post("/v1/analysis", json={"variants": [a.key]}).json()["results"][0]
            tx = initial["transcripts"][0]
            declared = {"chrom": a.chrom, "start": tx["junction_left_exon_end"] - 10000,
                        "end": tx["junction_right_exon_start"] + 10000, "strand": tx["strand"]}
            supported = client.post("/v1/analysis", json={
                "variants": [a.key], "assay_targets": [declared],
            }).json()["results"][0]
            declared["strand"] = "-" if tx["strand"] == "+" else "+"
            missed = client.post("/v1/analysis", json={
                "variants": [a.key], "assay_targets": [declared],
            }).json()["results"][0]
            bulk = client.post("/v1/analysis", json={"variants": [a.key], "assay": "bulk_rnaseq"}).json()
        self.assertEqual(supported["tissue_support"]["status"], "design_in_range")
        self.assertEqual(missed["status"], "manual_review")
        self.assertEqual(missed["tissue_support"]["status"], "outside_assay_design")
        self.assertEqual(missed["lab_slot"], None)
        self.assertNotEqual(bulk["results"][0]["tissue_support"]["status"], "supported")
        self.assertEqual(bulk["allocation"]["allocated"], 0)

    def test_budget_bounds_and_corrupt_inputs(self):
        with TestClient(create_app(settings(mode="hosted"))) as client:
            for budget in (0, -1, 4001, 1.2, True, "20"):
                with self.subTest(budget=budget):
                    self.assertEqual(client.post("/v1/analysis", json={
                        "variants": [self.examples[0]["variant"]], "budget": budget,
                    }).status_code, 422)
            invalid = client.post("/v1/analysis", json={
                "variants": [self.examples[0]["variant"]],
                "assay_targets": [{"chrom": "1", "start": 1, "end": 299999999}],
            })
            self.assertEqual(invalid.json()["detail"], "assay_target_outside_GRCh38_chromosome")
            self.assertEqual(client.post("/v1/analysis", content="{",
                             headers={"Content-Type": "application/json"}).status_code, 422)

    def test_signed_benchmark_has_exact_event_denominator_and_heldout_comparison(self):
        evals = self.release.benchmark["sequence_challenge"]
        metrics = evals["primary_noncanonical_exonic_reporter"]["matched_budget_50"]
        self.assertGreater(metrics["SpliceAI"]["eligible"], 500)
        self.assertLess(metrics["SpliceAI"]["confirmed_in_slots"], 50)
        self.assertIn("MLH1", self.release.training["sequence"]["held_out_smith_genes"])
        event = evals["drost_exact_exon_skip_audit"]
        self.assertGreater(event["eligible"], 0)
        self.assertLessEqual(event["top1"], event["top3"])
        self.assertLessEqual(event["top3"], event["eligible"])

    def test_graph_preserves_published_conflict_and_measured_event_coordinates(self):
        with self.release.connect() as conn:
            conflict = conn.execute(
                "SELECT allele FROM observation WHERE source='Canson' AND source_row='S12!9'"
            ).fetchone()["allele"]
            exact = conn.execute(
                "SELECT allele FROM observation WHERE json_extract(body,'$.observed_junction.left') IS NOT NULL"
            ).fetchone()["allele"]
        with TestClient(create_app(settings(mode="hosted"))) as client:
            rows = client.post("/v1/analysis", json={"variants": [conflict, exact]}).json()["results"]
        by_variant = {row["variant"]: row for row in rows}
        edges = by_variant[conflict]["evidence_graph"]["edges"]
        self.assertIn("cross_context_disagreement", {edge["relation"] for edge in edges})
        graph = by_variant[exact]["evidence_graph"]
        self.assertIn("observed_junction", {node["type"] for node in graph["nodes"].values()})
        self.assertTrue(all(edge["source"] in graph["nodes"] and edge["target"] in graph["nodes"]
                            for edge in graph["edges"]))

    def test_queue_export_and_hosted_slots_match_after_completion(self):
        with TemporaryDirectory() as td:
            path = f"sqlite:///{td}/jobs.db"
            db = Database(path)
            with TestClient(create_app(settings(database_url=path))) as worker:
                data = {"variants": [x["variant"] for x in self.examples], "budget": 2}
                headers = {"Idempotency-Key": "release-run-00001"}
                job = worker.post("/v1/jobs", json=data, headers=headers).json()
                route = f"/v1/jobs/{job['id']}"
                self.assertEqual(worker.get(route + "/allocation").status_code, 409)
                self.assertEqual(worker.post("/v1/jobs", json={**data, "budget": 1},
                                            headers=headers).status_code, 409)
                self.assertTrue(run_one(db, self.releases))
                first = worker.get(route + "/results?offset=0&limit=2").json()["results"]
                second = worker.get(route + "/results?offset=2&limit=2").json()["results"]
                plan = worker.get(route + "/allocation").json()
                with TestClient(create_app(settings(mode="hosted"))) as hosted:
                    output = hosted.post("/v1/analysis", json=data).json()
                self.assertEqual(first + second, output["results"])
                self.assertEqual(plan, output["allocation"])
                self.assertEqual(worker.get(route + "/export").text, output["csv"])
                self.assertEqual([r["lab_slot"] for r in first + second], [1, 2, None, None])


class SpliceEventTests(unittest.TestCase):
    def test_canonical_losses_project_same_exon_skip_on_each_strand(self):
        motif = Releases(ROOT, KEY).get(DEFAULT_RELEASE).training["sequence"]["motifs"]
        for strand, position, base, alt in (("+", 201, "G", "A"), ("-", 170, "C", "T")):
            with self.subTest(strand=strand):
                table = list("A" * 300)
                # Encode a donor on the affected internal exon in each transcript orientation.
                if strand == "+":
                    table[200:202] = "GT"
                else:
                    table[168:170] = "AC"
                tx = Transcript("ENST000.1", "TEST", "1", strand, "MANE Select",
                                ((101, 130), (171, 200), (241, 270)))
                actual = predict_events(lambda _, lo, hi: "".join(table[lo - 1:hi]),
                                        Allele("1", position, base, alt), tx, motif)
                skipped = next(item for item in actual if item["kind"] == "exon_skipping")
                self.assertEqual((skipped["left"], skipped["right"], skipped["strand"]), (130, 241, strand))
                self.assertEqual(len(skipped["reference_junctions"]), 2)
                self.assertTrue(any(item["kind"] == "intron_retention" for item in actual))

    def test_bulk_requires_coverage_on_both_flanks(self):
        conn = sqlite3.connect(":memory:")
        self.addCleanup(conn.close)
        conn.row_factory = sqlite3.Row
        for table in ("coverage", "tissue_reference"):
            conn.execute(f"CREATE TABLE {table}(chrom,left_pos,right_pos,strand,tissue,body)")
        junctions = [{"chrom": "1", "left": 50, "right": 100, "strand": "+"},
                     {"chrom": "1", "left": 150, "right": 200, "strand": "+"}]
        data = {"kind": "exon_skipping", "left": 50, "right": 200, "reference_junctions": junctions}
        hit = {"strand": "+", "junction_left_exon_end": 50, "junction_right_exon_start": 100}
        allele = Allele("1", 101, "A", "G")
        for j, fraction in enumerate((0.8, 0.79)):
            k = junctions[j]
            conn.execute("INSERT INTO coverage VALUES(?,?,?,?,?,?)",
                         ("1", k["left"], k["right"], "+", "blood", json.dumps({"fraction": fraction})))
            expected = "reference_only" if j == 0 else "low"
            self.assertEqual(assess(conn, allele, hit, data, "blood", "bulk_rnaseq", [])["status"], expected)
        conn.execute("UPDATE coverage SET body=? WHERE left_pos=150", (json.dumps({"fraction": 0.92}),))
        self.assertEqual(assess(conn, allele, hit, data, "blood", "bulk_rnaseq", [])["status"], "supported")
        self.assertEqual(assess(conn, allele, hit, {**data, "kind": "intron_retention"},
                                "blood", "bulk_rnaseq", [])["status"], "reference_only")

    def test_native_spliceai_offsets_scores_gene_and_missing_results(self):
        eligible = {"19:38958362:C:T": "RYR1"}
        prefix = "19\t38958362\t.\tC\tT\t.\tPASS\t"
        allele, result = parse_spliceai_line(
            prefix + "SpliceAI=T|RYR1|0.00|0.00|0.91|0.08|-28|-46|-2|-31", eligible, 50,
        )
        self.assertEqual((allele, result[0], result[1][2]), ("19:38958362:C:T", 0.91, (0.91, 38958360)))
        for bad in (".", "SpliceAI=T|OTHER|0|0|1|0|0|0|0|0", "SpliceAI=T|RYR1|0|0|nan|0|0|0|0|0",
                    "SpliceAI=T|RYR1|0|0|1|0|0|0|51|0"):
            self.assertIsNone(parse_spliceai_line(prefix + bad, eligible, 50)[1])
        with self.assertRaises(ValueError):
            parse_spliceai_line(prefix + ".", {}, 50)


class MigrationTests(unittest.TestCase):
    def test_v1_jobs_migrate_and_replay_against_their_original_release(self):
        with TemporaryDirectory() as d:
            path = Path(d) / "jobs.sqlite"
            release = Releases(ROOT, KEY).get(LEGACY)
            variant = release.examples(limit=1)[0]["variant"]
            digest = sha256(json_encode(("GRCh38", "blood", "targeted_rna", [(variant, None)])).encode()).hexdigest()
            owner = "demo." + "A" * 43
            ident = "a" * 32
            with sqlite3.connect(path) as conn:
                for statement in SCHEMA[:-1]:
                    if "CREATE TABLE IF NOT EXISTS jobs" in statement:
                        statement = statement[:statement.index("budget INTEGER")] + "UNIQUE(owner,idem))"
                    conn.execute(statement)
                conn.execute("INSERT INTO schema_version VALUES(1)")
                conn.execute("""INSERT INTO jobs(id,owner,idem,request_hash,release_id,genome_build,tissue,assay,
                             state,total,created_at,available_at) VALUES(?,?,?,?,?,?,?,?,'queued',1,0,0)""",
                             (ident, owner, "old-request-key", digest, LEGACY, "GRCh38", "blood", "targeted_rna"))
                conn.execute("INSERT INTO job_items(job_id,ordinal,allele) VALUES(?,1,?)", (ident, variant))
            with TestClient(create_app(settings(database_url=f"sqlite:///{path}"))) as client:
                client.cookies.set("splicegraph_session", "A" * 43)
                replay = client.post("/v1/jobs", json={"variants": [variant]},
                                     headers={"Idempotency-Key": "old-request-key"})
                self.assertEqual(replay.status_code, 200, replay.text)
                self.assertEqual((replay.json()["id"], replay.json()["budget"]), (ident, 20))
                self.assertEqual(replay.json()["release_id"], LEGACY)
                self.assertTrue(run_one(Database(f"sqlite:///{path}"), Releases(ROOT, KEY)))


@unittest.skipUnless(os.environ.get("SPLICEGRAPH_TEST_POSTGRES_URL"), "Provide a disposable PostgreSQL endpoint")
class LabObservationTests(unittest.TestCase):
    def test_feedback_idempotency_validation_and_tenant_scope(self):
        with TemporaryDirectory() as d:
            prefix = "test." + uuid4().hex
            tokens = [uuid4().hex, uuid4().hex]
            path = Path(d) / "keys.json"
            path.write_text(json.dumps({sha256(token.encode()).hexdigest(): {
                "workspace": prefix + f".{i}", "role": "researcher",
            } for i, token in enumerate(tokens)}))
            config = settings(mode="lab", keys_path=path, database_url=os.environ["SPLICEGRAPH_TEST_POSTGRES_URL"])
            db = Database(config.database_url)
            releases = Releases(ROOT, KEY)
            author, other = ({"Authorization": "Bearer " + token} for token in tokens)
            with TestClient(create_app(config)) as client:
                allele = releases.get(DEFAULT_RELEASE).reference_metadata["examples"][0]["variant"]
                job = client.post("/v1/jobs", json={"variants": [allele]}, headers=author).json()
                route = f"/v1/jobs/{job['id']}/observations"
                result = {"id": "replicate-1", "ordinal": 1, "controls": "adequate", "outcome": "effect"}
                self.assertEqual(client.post(route, headers=author, json=result).status_code, 409)
                self.assertTrue(run_one(db, releases))
                self.assertEqual(client.post(route, headers=author, json=result).status_code, 201)
                self.assertEqual(client.post(route, headers=author, json=result).status_code, 200)
                self.assertEqual(client.post(route, headers=other, json=result).status_code, 404)
                self.assertEqual(client.post(route, headers=author, json={
                    **result, "outcome": "no_effect_detected",
                }).status_code, 409)
                self.assertEqual(client.post(route, headers=author, json={
                    **result, "controls": "unknown",
                }).status_code, 422)
                self.assertEqual(len(client.get(route, headers=author).json()["observations"]), 1)
