# SpliceGraph

**Which human DNA variants should a lab spend its next 20 RNA tests on?** SpliceGraph takes a shortlist, the available specimen and a testing budget. It ranks eligible variants, shows which RNA join might change, and links the experimental evidence behind each review decision.

[Open the workbench](https://splicegraph.vercel.app/) · [Try the example](#try-it-with-four-variants-and-two-slots) · [Inspect the benchmark](https://splicegraph.vercel.app/v1/benchmark) · [CI runs](https://github.com/deepak2233/SpliceGraph/actions/workflows/ci.yml)

## Try it with four variants and two slots

1. Open the workbench and click **Load examples outside the catalogue**.
2. Select **GRCh38**, **Blood**, **Targeted RNA** and **2** lab slots. Leave the target intervals empty and click **Run analysis**.
3. Click the first variant to inspect its transcript and candidate RNA event. Choose **Export CSV** to save the queue.

All four MLH1 variants come from the Smith and Kitzman supplementary data. Each falls inside the hosted reference panel and outside the app’s experimental evidence catalogue. The following is the expected result for release `sg-20261202-sequence-2`. [Published study](https://pubmed.ncbi.nlm.nih.gov/38129864/)

| Rank | GRCh38 variant | Lab slot | What to look for |
|---:|---|---:|---|
| 1 | `3:36996608:T:A` | 1 | Candidate exon skipping on transcript `ENST00000231790.8` |
| 2 | `3:36996623:G:C` | 2 | Ranked with no specific RNA event proposed |
| 3 | `3:36996585:A:T` | | Eligible, beyond the two-slot budget |
| 4 | `3:36996648:T:A` | | Eligible, beyond the two-slot budget |

**Change just the assay.** Select **Bulk RNA sequencing** and run again. The four rows move to manual review and both slots stay open. The public release has tissue-level reference evidence, but lacks the sample-level junction coverage this policy requires. In the first run, a targeted-RNA slot represents a priority for review. With no declared assay window, its technical feasibility is still unknown.

### Run the same example from a terminal

From a repository checkout, run the following with curl and jq. The request uses public example alleles and needs no API key.

```bash
curl --fail --silent --show-error https://splicegraph.vercel.app/v1/analysis \
  -H 'Content-Type: application/json' --data-binary @examples/two-slots.json \
  | jq '{allocation, slots: [.results[] | select(.lab_slot != null) | .variant]}'
```

```json
{
  "allocation": {"budget": 2, "eligible": 4, "allocated": 2, "unfilled": 0},
  "slots": ["3:36996608:T:A", "3:36996623:G:C"]
}
```

Windows PowerShell can send the same request file.

```powershell
$r = Invoke-RestMethod -Method Post -Uri 'https://splicegraph.vercel.app/v1/analysis' -ContentType 'application/json' -InFile 'examples/two-slots.json'
$r.allocation
$r.results | Where-Object lab_slot | Select-Object lab_slot,variant,gene
```

[Download the example request](examples/two-slots.json) · [Open the live API schema](https://splicegraph.vercel.app/openapi.json)

### Three more checks

| Try this in the workbench | Expected result |
|---|---|
| Paste `13:32326116:A:G` alone. Use Blood and Targeted RNA. | BRCA2 goes to **Direct review**. Its published reporter assay showed an effect and its blood RNA assay detected none. Open **Published observations** to inspect both. |
| Paste `3:36996608:T:A` twice, then `3:36996608:A:T` on a third line. Use two slots and Targeted RNA. | One slot filled. The repeated allele receives `duplicate_allele` and the incorrect reference base receives `reference_mismatch`. |
| Open the supplied six-row VCF with **Open VCF**. Use Blood, Targeted RNA and 20 slots. | Six processed, three allocated, three sent to direct review and 17 slots open. |

[Six-row VCF](data/public_examples.vcf) · [Automated example tests](tests/test_sequence_workbench.py)

## Run locally

Use Python 3.12 from the repository root. The bundled research release runs offline after dependency installation.

```bash
git clone https://github.com/deepak2233/SpliceGraph.git
cd SpliceGraph
python -m venv .venv
source .venv/bin/activate
python -m pip install --constraint constraints.txt '.[test]'
splicegraph verify-release
splicegraph serve --with-worker
```

Open [localhost:8080](http://127.0.0.1:8080). On Windows PowerShell, activate with `.\.venv\Scripts\Activate.ps1`. The local demo stores batches in SQLite. The public Vercel workbench runs requests inline and keeps recent analyses in the browser tab. Use published alleles on the public site.

## Supported scope

SpliceGraph accepts human single-base substitutions on chromosomes 1–22, X and Y. It accepts GRCh38 and uniquely mappable GRCh37 alleles, checks the reference base and identifies overlapping transcripts. The public release covers 1,363,603 reference bases and contains 2,469 published alleles. Positions outside this panel receive an explicit manual-review reason. A private lab can build the full nuclear reference using the same pipeline.

An allocated slot is a research recommendation. A candidate junction is a testable hypothesis. Determining whether a variant causes disease requires separate evidence and clinical interpretation.

## What the benchmarks show

The held-out Drost cohort contains 91 interpretable blood-SNV outcomes after mapping, filtering and deduplication. It is a previously referred population, with 63 recorded positives.

| Ranking policy | Confirmed effects in 20 slots | Average precision over 91 variants |
|---|---:|---:|
| Published SpliceAI, prespecified comparator | 20 | 0.964 |
| Published Pangolin, exploratory | 20 | 0.964 |
| SpliceGraph assay-transfer model | 20 | 0.910 |
| Blood-only logistic model | 20 | 0.910 |
| Distance to the nearest splice site | 18 | 0.869 |

The transfer experiment tied SpliceAI at the chosen budget and had lower average precision. The paired gene-bootstrap interval for the gain was **-3 to 0** effects per 20 slots. The release uses the simpler blood-only model for unresolved targeted blood-RNA cases. The application reports ranking and supplies source evidence. Probability serving is disabled pending validation in the intended lab population.

The sequence model uses strand-oriented REF and ALT features with three masked heads for large reporter loss, signed reporter change and the blood-RNA endpoint. It learned from 26,603 MFASS measurements and 178 Wai blood-RNA variants after the new holdout exclusions. On 1,037 matched noncanonical exonic variants in the Smith–Kitzman reporter challenge, it scored below both published predictors.

| Model | Confirmed effects in 20 slots | Confirmed effects in 50 slots | Average precision |
|---|---:|---:|---:|
| Published SpliceAI | 19 | 44 | 0.594 |
| Published Pangolin | 20 | 40 | 0.606 |
| SpliceGraph sequence model | 15 | 32 | 0.481 |
| Splice-site distance | 16 | 33 | 0.438 |

The blood-only ranker remains active. The app exposes the sequence outputs as research indices. The signed benchmark records matched and full denominators, Vex-seq transfer, and exact exon-skip matches where Drost supplies mappable RNA HGVS. Prospective lab gains, calibration in new populations, and tissue-specific detection probabilities require additional validation.

## Release and queue

```mermaid
flowchart TD
    A["Locked public datasets"] --> B["Mapped assay records"]
    B --> C["Frozen model and benchmark"]
    C --> D["Signed release"]
    E["Variant batch"] --> F["Durable job queue"]
    F --> G["Scoring worker"]
    D --> G
    G --> H["Review queue and evidence"]
```

- **Ingestion** checks upstream hashes, filters the author-defined MFASS endpoint, checks human reference alleles and maps to GRCh38. It writes Parquet plus a cohort ledger. Coverage absence, inconclusive assays, and conflicting observations remain explicit.
- **Reference validation** checks actual GRCh38 bases and uses a pinned chain for unique GRCh37 liftovers. An indexed transcript set supports off-catalogue SNVs on both strands. The bundled index covers a public panel. The lab build supports the full human nuclear assembly.
- **Events and evidence** connect alleles to versioned transcripts, reference joins, candidate exon skips and cryptic joins, possible retained introns, and published assay observations. Predicted, coordinate-mapped observed, and category-only events retain separate provenance.
- **Release** signs the model, reference catalogue, liftover chain and benchmark with Ed25519. Each batch pins a release ID. The worker verifies the signature and hashes before opening a release.
- **Execution** uses a PostgreSQL row lease with fencing tokens and checkpointed results. A failed worker can resume a batch without rewriting completed items. Identical idempotent submissions replay the original job.
- **Allocation** assigns up to the requested budget from the ranked queue and reports unfilled slots. Direct-review, manual-review, duplicate and rejected rows stay visible. The dashboard and worker share the same scoring and CSV contract.
- **Assay support** checks declared GRCh38 target intervals for targeted RNA and per-junction sample counts for bulk RNA sequencing. GTEx reference PSI and median reads provide context. Bulk exon-skip evaluation requires coverage for both annotated flanks.

## HTTP interface

| Deployment | Endpoint | What you get |
|---|---|---|
| All | `GET /health/ready`, `GET /v1/release` | Readiness, release ID and capabilities |
| All | `GET /v1/examples?q=BRCA2`, `GET /v1/benchmark`, `GET /openapi.json` | Published alleles, measured performance and the schema for this deployment |
| Hosted | `POST /v1/analysis` | Completed job, all result rows, allocation and CSV in one response, up to 200 alleles |
| Local demo and lab | `POST /v1/jobs`, `GET /v1/jobs`, `GET /v1/jobs/{id}` | Submit a batch, list workspace history and poll the job |
| Local demo and lab | `GET /v1/jobs/{id}/results`, `/allocation`, `/export` | Paginated results, final allocation and CSV. Append each suffix to the same job URL |
| Authenticated lab | `GET` and `POST /v1/jobs/{id}/observations` | Record a follow-up outcome against a completed job and input ordinal |
| Local demo and lab | `GET /v1/metrics` | Queue and timing measurements. Lab mode requires an operator key |

The local demo scopes jobs to a cookie. Keep it across requests. In lab mode supply a workspace bearer key. An identical body and `Idempotency-Key` replay a submission. Reusing that key for a changed batch returns HTTP 409. The API expects one of `variants` or `vcf`. Targeted RNA accepts optional 1-based closed GRCh38 `assay_targets` with `chrom`, `start`, `end` and optional `strand`.

## Run the services with PostgreSQL

Copy `.env.example` to `.env` and set the same random URL-safe database password in both values. Mount a release and trust key if you use a release you signed locally. Start the services with `docker compose up --build`. The provided mapping binds the API to loopback.

For an authenticated research workspace, set `SPLICEGRAPH_MODE=lab` and `SPLICEGRAPH_API_KEYS_FILE=/run/splicegraph/api-keys.json`. Mount the API-key file under `private/` and grant the container user read access. Store only SHA-256 hashes of individual high-entropy API keys. Map each hash to `{"workspace":"research-lab","role":"researcher"}` or the `operator` role for metrics. Rotate by changing the mounted file and restarting the API. Use a TLS reverse proxy, private database connectivity, database backups and controlled retention. PostgreSQL handles parallel workers. SQLite is the single-host development profile.

See [Operations](ops/README.md) for release management, rollback, staging and observability.

## Reproduce the public release

The author tables and reference files are retrieved during rebuild. Expect about 1 GB of upstream files and allow disk space for temporary downloads. The attached release already contains the built catalogue and model.

```bash
python -m pip install --constraint constraints.txt '.[research,test]'
splicegraph fetch
splicegraph prepare
splicegraph train
splicegraph benchmark
mkdir -p private
splicegraph keygen --private private/signing.pem --public private/release-public.pem
splicegraph release --id local-research-1 --private private/signing.pem
splicegraph verify-release --id local-research-1 --public private/release-public.pem
```

Start a rebuilt release with `SPLICEGRAPH_ACTIVE_RELEASE=local-research-1` and `SPLICEGRAPH_TRUST_KEY=private/release-public.pem`. The benchmark validates the exact prepared cohort hashes recorded by the frozen model. Source URLs, checksums, identifier mapping and usage terms live in [data/sources.lock.json](data/sources.lock.json) and [Data sources](data/README.md).

Build a full reference release by adding `--reference genome --release-root work/releases` to the release command. Mount the full release, previous retained releases and trust key in the lab environment. Keep the reference and transcript index on the release volume.

The `score-spliceai` command runs an installed, licensed SpliceAI executable on reference-checked SNVs. The predictor TSV also supports approved SpliceAI2, Pangolin, AlphaGenome 2, AbSplice and SpliceVault outputs. `--coverage` accepts mapped per-junction group counts. See [Data sources and provider setup](data/README.md).

## Verify

The suite includes the two-slot example, specimen changes, input validation, release integrity, worker recovery and workspace isolation. The release rebuild reproduced all four signed content hashes from 13 locked inputs.

```bash
python -m unittest discover -s tests -v
node --check splicegraph/static/workbench.js
```

Set `SPLICEGRAPH_TEST_POSTGRES_URL` to a disposable PostgreSQL test database to run parallel worker and tenant-isolation tests. The CI workflow sets up PostgreSQL and runs the same suite.

See [Verification](reports/verification.md) for the checks run on the bundled release and the measured local batch timings.
