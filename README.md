# SpliceGraph

SpliceGraph ranks human single-nucleotide variants for a fixed number of RNA follow-up experiments. Submit a variant list or VCF, choose a specimen and assay, and set the lab budget. The review queue shows allocated slots, proposed RNA events, specimen support, and source observations.

## Run it

From the extracted project directory, use Python 3.12.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install --constraint constraints.txt '.[test]'
splicegraph verify-release
splicegraph serve --with-worker
```

Open [http://127.0.0.1:8080](http://127.0.0.1:8080), select **Load public examples**, and run the analysis. Select a row to inspect the transcript, specimen evidence, and source links. The BRCA2 example preserves an effect in the reporter and a blood RNA observation with no detected effect. Open **Benchmark** for the measured comparison. On Windows PowerShell, activate with `.venv\Scripts\Activate.ps1`.

Select **Load examples outside the catalogue** to test reference validation and scoring on published MLH1 variants held out of the sequence model. The bundled release runs without network calls or model credentials.

## Vercel workbench

Open the [live SpliceGraph workbench](https://splicegraph.vercel.app/).

The Vercel entrypoint is `app.py`. The hosted release serves up to 200 human SNVs per request using a compact GRCh38 reference panel. An allele outside that panel receives a manual-review reason. Use published alleles in the hosted app. Batch history lives in the browser tab. The page submits just the required VCF variant columns.

Import the repository root as a FastAPI project on Vercel. The bundled release includes a compressed SQLite catalogue. The application verifies its uncompressed bytes against the signed checksum and opens it read-only in memory. The full training and validation commands and the PostgreSQL worker service are available from the same repository.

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

## API

| Endpoint | Contract |
|---|---|
| `GET /health/ready` | Database and active signed release are ready |
| `GET /v1/release` | Release ID, annotation, catalogue size and model capabilities |
| `GET /v1/examples?q=BRCA2` | Search for published variants by gene or coordinate prefix |
| `POST /v1/jobs` | Accepts a variant batch, build, tissue, assay and slot budget. Returns a job ID |
| `GET /v1/jobs/{id}` | State, processed count and pinned release |
| `GET /v1/jobs/{id}/results?offset=0&limit=25` | Paginated results. Optional `status` filter |
| `GET /v1/jobs/{id}/allocation` | Final allocated and unfilled slot counts |
| `GET /v1/jobs/{id}/export` | CSV summary with provenance IDs |
| `POST` and `GET /v1/jobs/{id}/observations` | Record and retrieve follow-up outcomes in authenticated lab mode |
| `GET /v1/jobs` | Batch history for the current workspace |
| `GET /v1/benchmark` | Aggregate retrospective results |
| `GET /v1/metrics` | Queue, throughput and timing observations |
| `GET /openapi.json` | HTTP schema |

A post body can include `{"genome_build":"GRCh38","tissue":"blood","assay":"targeted_rna","budget":20,"variants":["CHROM:POS:REF:ALT"]}`. The public examples endpoint supplies usable alleles. Optional `assay_targets` entries take `chrom`, `start`, `end` and optional `strand` on GRCh38. In demo mode, retain the cookie across CLI requests. In lab mode, use a workspace bearer key. Reuse the same `Idempotency-Key` and body to replay a submission.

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

```bash
python -m unittest discover -s tests -v
node --check splicegraph/static/workbench.js
```

Set `SPLICEGRAPH_TEST_POSTGRES_URL` to a disposable PostgreSQL test database to run parallel worker and tenant-isolation tests. The CI workflow sets up PostgreSQL and runs the same suite.

See [Verification](reports/verification.md) for the checks run on the bundled release and the measured local batch timings.
