# SpliceGraph

**Rank human DNA variants for a limited number of RNA follow-up tests.**

**[Open the live app](https://splicegraph.vercel.app/)** · [Interactive examples](#try-it-with-four-variants-and-two-slots) · [Benchmark](https://splicegraph.vercel.app/#benchmark) · [Run locally](#run-locally)

[![SpliceGraph CI on main](https://github.com/deepak2233/SpliceGraph/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/deepak2233/SpliceGraph/actions/workflows/ci.yml)

A lab has a shortlist of variants, a specimen such as blood, and a fixed testing budget. SpliceGraph checks the DNA coordinates, shows which RNA junction might change, and uses the assay and published evidence to decide which rows to rank or send for review. Every result identifies the signed release that produced it.

## Try it with four variants and two slots

Open an example below, then select **Run analysis**. Each link fills in the public variant list, genome build, specimen, assay and budget. You can change any field before running it.

| Open a live example | What to check |
|---|---|
| **[Assign two slots](https://splicegraph.vercel.app/?example=two-slots)** | Four MLH1 variants are ranked and two slots are assigned. Click `3:36996608:T:A` to see candidate exon skipping on transcript `ENST00000231790.8`. |
| **[Switch to bulk RNA sequencing](https://splicegraph.vercel.app/?example=bulk-rna)** | The same four variants move to manual review. Both slots stay open because the public release lacks the required sample-level junction coverage. |
| **[Inspect conflicting BRCA2 evidence](https://splicegraph.vercel.app/?example=brca2-evidence)** | The variant goes to direct review. Its published reporter assay showed a splice effect and its blood RNA assay detected none. Open the row to inspect both observations and their sources. |

[![SpliceGraph review queue with four ranked MLH1 variants and two allocated lab slots](docs/media/two-slot-review.png)](https://splicegraph.vercel.app/?example=two-slots)

<details>
<summary><strong>Expected variants, ranks and RNA event</strong></summary>

These outcomes apply to release `sg-20261202-sequence-2`. The four MLH1 variants are reference-verified, lie outside the bundled evidence catalogue, and come from the Smith and Kitzman supplementary data. [Published study](https://pubmed.ncbi.nlm.nih.gov/38129864/)

| Rank | GRCh38 variant | Lab slot | What to look for |
|---:|---|---:|---|
| 1 | `3:36996608:T:A` | 1 | Candidate exon skipping on `ENST00000231790.8` |
| 2 | `3:36996623:G:C` | 2 | Ranked with no specific candidate RNA event |
| 3 | `3:36996585:A:T` | | Eligible, beyond the two-slot budget |
| 4 | `3:36996648:T:A` | | Eligible, beyond the two-slot budget |

Technical feasibility is unknown without a declared targeted assay interval. Choose **Export CSV** to save the complete queue. The CSV includes the 1-based input allele index and the normalized input where available, so each review decision can be traced back to its submission.

</details>

<details>
<summary><strong>Run the same example with curl or PowerShell</strong></summary>

Run from the repository root. The public endpoint requires no API key.

~~~bash
curl --fail --silent --show-error https://splicegraph.vercel.app/v1/analysis \
  -H 'Content-Type: application/json' --data-binary @examples/two-slots.json \
  | jq '{allocation, slots: [.results[] | select(.lab_slot != null) | .variant]}'
~~~

~~~json
{
  "allocation": {"budget": 2, "eligible": 4, "allocated": 2, "unfilled": 0},
  "slots": ["3:36996608:T:A", "3:36996623:G:C"]
}
~~~

~~~powershell
$r = Invoke-RestMethod -Method Post -Uri 'https://splicegraph.vercel.app/v1/analysis' -ContentType 'application/json' -InFile 'examples/two-slots.json'
$r.allocation
$r.results | Where-Object lab_slot | Select-Object lab_slot,variant,gene
~~~

[Example request](examples/two-slots.json) · [API schema](https://splicegraph.vercel.app/openapi.json)

</details>

<details>
<summary><strong>Check duplicate alleles, invalid REF and VCF import</strong></summary>

| Try this in the workbench | Expected result |
|---|---|
| Paste `3:36996608:T:A` twice and `3:36996608:A:T` on a third line. Use two slots, blood and targeted RNA. | One slot filled. The repeated allele receives `duplicate_allele` and the incorrect reference base receives `reference_mismatch`. |
| Open the six-row VCF with **Open VCF**. Use GRCh38, blood, targeted RNA and 20 slots. | Six alleles processed, three slots filled, three rows sent to direct review and 17 slots open. |

[Six-row VCF](data/public_examples.vcf) · [Automated regression tests](tests/test_sequence_workbench.py)

</details>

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

Open [the local two-slot example](http://127.0.0.1:8080/?example=two-slots). On Windows PowerShell, activate with `.\.venv\Scripts\Activate.ps1`. The local demo stores batches in SQLite. The public Vercel workbench runs requests inline and keeps recent analyses in the browser tab. Use published alleles on the public site.

## Supported scope

SpliceGraph accepts human single-base substitutions on chromosomes 1–22, X and Y. It accepts GRCh38 and uniquely mappable GRCh37 alleles, checks the reference base and identifies overlapping transcripts. The public release covers 1,363,603 reference bases and contains 2,469 published alleles. Positions outside this panel receive an explicit manual-review reason. A private lab can build the full nuclear reference using the same pipeline.

An allocated slot is a research recommendation. A candidate junction is a testable hypothesis. Determining whether a variant causes disease requires separate evidence and clinical interpretation.

## What the benchmarks show

The blood-only ranker is active. On the retrospective Drost blood-RNA cohort it found **20 of 20** effects in the first 20 slots, tying published SpliceAI at that budget. SpliceAI had higher average precision across all 91 variants (**0.964 vs 0.910**). In the Smith and Kitzman reporter challenge, the experimental sequence model found **32 of 50** effects compared with **44 of 50** for published SpliceAI. [Interactive benchmark](https://splicegraph.vercel.app/#benchmark) · [Signed benchmark JSON](data/releases/sg-20261202-sequence-2/benchmark.json)

<details>
<summary><strong>Cohorts, comparators and statistical limits</strong></summary>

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

The app exposes the sequence outputs as research indices. The signed benchmark records matched and full denominators, Vex-seq transfer, and exact exon-skip matches where Drost supplies mappable RNA HGVS. Prospective lab gains, calibration in new populations, and tissue-specific detection probabilities require additional validation.

</details>

## Release and queue

```mermaid
flowchart TD
    A["Locked public datasets"] --> B["Mapped assay records"]
    B --> C["Frozen model and benchmark"]
    C --> D["Signed release"]
    E["Variant batch"] --> F["Reference and assay validation"]
    F --> G["Hosted inline analysis"]
    F --> H["Lab queue and worker"]
    D --> G
    D --> H
    G --> I["Ranked results and evidence"]
    H --> I
```

- **Ingestion** checks upstream hashes, filters the author-defined MFASS endpoint, checks human reference alleles and maps to GRCh38. It writes Parquet plus a cohort ledger. Coverage absence, inconclusive assays, and conflicting observations remain explicit.
- **Reference validation** checks actual GRCh38 bases and uses a pinned chain for unique GRCh37 liftovers. An indexed transcript set supports off-catalogue SNVs on both strands. The bundled index covers a public panel. The lab build supports the full human nuclear assembly.
- **Events and evidence** connect alleles to versioned transcripts, reference joins, candidate exon skips and cryptic joins, possible retained introns, and published assay observations. Predicted, coordinate-mapped observed, and category-only events retain separate provenance.
- **Release** signs the model, reference catalogue, liftover chain and benchmark with Ed25519. Each batch pins a release ID. The worker verifies the signature and hashes before opening a release.
- **Execution** uses a PostgreSQL row lease with fencing tokens and checkpointed results. A failed worker can resume a batch without rewriting completed items. Identical idempotent submissions replay the original job.
- **Allocation** assigns up to the requested budget from the ranked queue and reports unfilled slots. Direct-review, manual-review, duplicate and rejected rows stay visible. The dashboard and worker share the same scoring and CSV contract.
- **Assay support** checks declared GRCh38 target intervals for targeted RNA and per-junction sample counts for bulk RNA sequencing. GTEx reference PSI and median reads provide context. Bulk exon-skip evaluation requires coverage for both annotated flanks.

## HTTP interface

<details>
<summary><strong>Hosted, local demo and lab endpoints</strong></summary>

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

</details>

## Run the services with PostgreSQL

<details>
<summary><strong>PostgreSQL and authenticated lab setup</strong></summary>

Copy `.env.example` to `.env` and set the same random URL-safe database password in both values. Mount a release and trust key if you use a release you signed locally. Start the services with `docker compose up --build`. The provided mapping binds the API to loopback.

For an authenticated research workspace, set `SPLICEGRAPH_MODE=lab` and `SPLICEGRAPH_API_KEYS_FILE=/run/splicegraph/api-keys.json`. Mount the API-key file under `private/` and grant the container user read access. Store only SHA-256 hashes of individual high-entropy API keys. Map each hash to `{"workspace":"research-lab","role":"researcher"}` or the `operator` role for metrics. Rotate by changing the mounted file and restarting the API. Use a TLS reverse proxy, private database connectivity, database backups and controlled retention. PostgreSQL handles parallel workers. SQLite is the single-host development profile.

See [Operations](ops/README.md) for release management, rollback, staging and observability.

</details>

## Reproduce the public release

<details>
<summary><strong>Build, benchmark and sign a release</strong></summary>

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

</details>

## Verify

The suite includes the two-slot example, assay changes, input validation, release integrity, worker recovery and workspace isolation. The release rebuild reproduced all four signed content hashes from 13 locked inputs.

```bash
python -m unittest discover -s tests -v
node --check splicegraph/static/workbench.js
```

Set `SPLICEGRAPH_TEST_POSTGRES_URL` to a disposable PostgreSQL test database to run parallel worker and tenant-isolation tests. The CI workflow sets up PostgreSQL and runs the same suite.

See [Verification](reports/verification.md) for the checks run on the bundled release and the measured local batch timings.


## Improvement priorities

| Priority | Current gap | What to build or measure |
|---|---|---|
| 1 | The referred blood cohort reaches 20/20 for several methods. The exact-junction audit has two mappable exon skips. | Freeze a larger, independent RNA cohort with measured junction endpoints. Compare effects found at several budgets, exact-junction recall and the fraction sent to manual review. |
| 2 | The public release has GTEx reference usage. Bulk-RNA eligibility requires sample-level support, and probability estimates are disabled. | Validate the coverage-import path with aggregate read counts from an independent cohort. Pair coverage with measured RNA outcomes before fitting or exposing a detection probability. |
| 3 | The public reference panel covers selected positions. A full nuclear build is available for private deployment. | Publish a reference coverage report and measure how often research submissions fall outside the panel or lack a matching transcript. Use those counts to guide panel expansion. |
| 4 | CI verifies the numerical demo outputs and API. The browser checks in the verification record were run separately. | Run the three linked cases against a deployment preview in CI and assert the rendered decisions and CSV before routing production traffic. |

[Data and model terms](data/README.md) · [Release operations](ops/README.md) · [Verification record](reports/verification.md)
