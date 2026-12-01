# Verification record

Release `sg-20261201-public-2` was prepared from 12 checksum-pinned source files and verified against its Ed25519 trust key. Its public catalogue contains 2,469 reference-checked variants and 778 tissue-specific SpliceMap junction records across blood and cultured fibroblasts.

## Engineering checks

| Check | Observed outcome |
|---|---|
| Automated suite | 13 passed with a disposable PostgreSQL 16.2 instance and SQLite |
| PostgreSQL workers | Six parallel workers each claimed and completed one six-variant batch. Tests verified bearer-key workspace isolation and operator-only metrics |
| Interrupted work | The next worker resumed the unfinished item after lease expiry. An expired worker's write was rejected |
| Release integrity | The original signed package verified successfully. A modified model file failed checksum validation |
| HTTP smoke test | 24 parallel six-variant batches completed over loopback with four separately scoped sessions. Client p95 was about 0.60 seconds in the final run |
| Reviewer dashboard | Chromium on desktop and mobile verified example loading, completion, the shared original citation in the BRCA2 disagreement, CSV export, bulk-RNA manual review and the benchmark view |
| Package and static checks | The Python wheel installed in an isolated Python 3.12 environment. Ruff, JavaScript syntax and Compose configuration parsing passed |

The HTTP timings came from one local SQLite worker and six-variant batches. Treat them as a smoke-test measurement. Benchmarking production capacity, exercising Docker Compose on a host with Docker, and deploying the optional Airflow and MLflow adapters remain deployment tasks.

## Research checks

The evaluation joined a public Drost cohort of 91 interpretable blood SNVs. The separately frozen blood-only and assay-transfer models each found 20 confirmed effects in their top 20. Published SpliceAI did the same and had higher average precision across the full cohort. The paired cluster-bootstrap interval for transfer versus SpliceAI was -3 to 0 effects at the 20-slot budget.

Per-assay evidence and exact signed-release provenance are available through the results API. A repeated literature citation for the same blood observation appears under one evidence card with both source links. The research record retains the discrepant reporter result.

SpliceAI2 and AlphaGenome 2 require separately supplied predictor exports for a matched comparison. A licensed live scoring service, matched prospective RNA benchmark, and laboratory validation have separate dependencies.
