# SpliceGraph

SpliceGraph is a research workbench for RNA follow-up on published human single-nucleotide variants. It normalises a variant batch, links each allele to versioned transcripts and original observations, and returns a review queue. The library includes a signed release built from public study files. The API and worker run locally with SQLite or separately with PostgreSQL.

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

The bundled release powers these workflows without network calls or model credentials.

## Vercel workbench

Open the [live SpliceGraph workbench](https://splicegraph.vercel.app/).

The Vercel entrypoint is `app.py`. It serves the same signed catalogue, ranking code, evidence view, benchmark, and CSV export as the local workbench. `POST /v1/analysis` scores up to 200 published variants in the request. Batch history lives in the browser tab. The hosted page strips VCF sample and annotation fields before submitting the variant columns.

Import the repository root as a FastAPI project on Vercel. The bundled release includes a compressed SQLite catalogue. The application verifies its uncompressed bytes against the signed checksum and opens it read-only in memory. The full training and validation commands and the PostgreSQL worker service are available from the same repository.

## The first measured result

The held-out Drost cohort contains 91 interpretable blood-SNV outcomes after mapping, filtering and deduplication. It is a previously referred population, with 63 recorded positives.

| Ranking policy | Confirmed effects in 20 slots | Average precision over 91 variants |
|---|---:|---:|
| Published SpliceAI, prespecified comparator | 20 | 0.964 |
| Published Pangolin, exploratory | 20 | 0.964 |
| SpliceGraph assay-transfer model | 20 | 0.910 |
| Blood-only logistic model | 20 | 0.910 |
| Distance to the nearest splice site | 18 | 0.869 |

The transfer experiment tied SpliceAI at the chosen budget and had lower average precision. The paired gene-bootstrap interval for the gain was **-3 to 0** effects per 20 slots. The release uses the simpler blood-only model for unresolved targeted blood-RNA cases. The application reports ranking and supplies source evidence. Probability serving is disabled pending validation in the intended lab population.

The benchmark also reports label pooling, unseen genes, calibration, signed Vex-seq comparisons and pair-level Canson disagreements. The full report is part of the signed release and is available at `/v1/benchmark`. Small retrospective differences cannot establish the value of prospective lab routing.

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
- **Release** signs the model, reference catalogue and aggregate benchmark with Ed25519. Each batch pins a release ID. The worker validates the signature and file hashes before opening a release. It derives scores only for variants in the signed public catalogue.
- **Execution** uses a PostgreSQL row lease with fencing tokens and checkpointed results. A failed worker can resume a batch without rewriting completed items. Identical idempotent submissions replay the original job.
- **Serving** exposes ranked, direct-review, manual-review and rejected items. Citations to the same published observation are linked together and remain accessible. A mapped annotated join is evidence context. An exact predicted event appears when an eligible imported predictor reports one. The app displays GTEx reference PSI and median splice-site reads for matched junctions. A supported bulk-RNA decision requires per-sample coverage from the appropriate assay.
- **Data scope** is human nuclear SNVs from the release catalogue. A VCF can contain multiple ALT alleles. The service reads only genomic coordinates and alleles, dropping user identifiers and genotype fields. Import another public dataset by reviewing its scope and terms, mapping it to GRCh38, and creating a new signed release.

## API

| Endpoint | Contract |
|---|---|
| `GET /health/ready` | Database and active signed release are ready |
| `GET /v1/release` | Release ID, annotation, catalogue size and model capabilities |
| `GET /v1/examples?q=BRCA2` | Search for published variants by gene or coordinate prefix |
| `POST /v1/jobs` | JSON with `variants` or `vcf`, plus build, tissue and assay. Returns a job ID |
| `GET /v1/jobs/{id}` | State, processed count and pinned release |
| `GET /v1/jobs/{id}/results?offset=0&limit=25` | Paginated results. Optional `status` filter |
| `GET /v1/jobs/{id}/export` | CSV summary with provenance IDs |
| `GET /v1/jobs` | Batch history for the current workspace |
| `GET /v1/benchmark` | Aggregate retrospective results |
| `GET /v1/metrics` | Queue, throughput and timing observations |
| `GET /openapi.json` | HTTP schema |

A post body has the shape `{"genome_build":"GRCh38","tissue":"blood","assay":"targeted_rna","variants":["CHROM:POS:REF:ALT"]}`. The public examples endpoint supplies usable alleles. In demo mode, retain the cookie across CLI requests. In lab mode, use a workspace bearer key. An optional `Idempotency-Key` header can be reused with the same normalised request.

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

The optional predictor import format covers SpliceAI, Pangolin, SpliceAI2, AlphaGenome 2, AbSplice and SpliceVault. The bundled release contains no external weights or per-variant predictor scores. Licensed or approved exports can be supplied with `--predictor-scores` for a matched retrospective comparison and review evidence. `--coverage` takes mapped per-junction group counts. The provided API and workers run without either optional feed.

## Verify

```bash
python -m unittest discover -s tests -v
node --check splicegraph/static/workbench.js
```

Set `SPLICEGRAPH_TEST_POSTGRES_URL` to a disposable PostgreSQL test database to run parallel worker and tenant-isolation tests. The CI workflow sets up PostgreSQL and runs the same suite.

See [Verification](reports/verification.md) for the checks run on the bundled release and the measured local batch timings.
