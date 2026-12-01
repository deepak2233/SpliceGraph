# Operations

The API and worker share a PostgreSQL queue and a read-only directory of immutable releases. The research profile scores public, observed human SNVs. A managed deployment should use a private PostgreSQL service, TLS termination and stable clocks across its workers.

## Release operations

1. Run fetch, prepare, train and benchmark in a staging environment. Review case attrition, changes in the unscored fraction, and the fixed-budget comparison.
2. Sign a new version with an Ed25519 key held by the release operator. Store the bundle under a versioned object-storage prefix or a read-only release volume. Copy the files as a unit to the release mount and verify the signature against the configured trust key.
3. Run the new release against a fixed reference batch. Compare reason counts, rows, annotation release and evidence IDs. The signed benchmark supplies expected retrospective metrics.
4. Expose the release by changing `SPLICEGRAPH_ACTIVE_RELEASE` and restarting the API. Workers resolve each job by its pinned release ID. Retain the preceding directory while those jobs remain in the queue.
5. To roll back, restore the preceding active release ID and restart the API. Batch results already stored keep their original release ID.

`ops/splicegraph_dag.py` defines the Airflow 3 on-demand staging workflow with a shared working directory. It performs the first step. Signing and promotion require access to the release key and use the separate commands above. `ops/track_release.py` logs the verified model and aggregate results to an MLflow tracking instance. Set `MLFLOW_TRACKING_URI` in that environment. These adapters require their respective platform runtimes.

## Checks and failures

| Signal | Operator action |
|---|---|
| Readiness returns HTTP 503 | Check database connectivity, schema version, release mount and trust key |
| Queue time grows | Compare queued and running counts and start additional workers if resource limits permit |
| Worker loses its lease | Another worker resumes the rows without committed results after lease expiry |
| Quarantined source checksum differs | Review provenance, the schema and reuse terms before creating a new source lock |
| Published observations are inconclusive | The API preserves the evidence as inconclusive and keeps it outside the target labels |
| Bulk coverage is absent | The queue sends the variant to manual review and displays reference usage where available |
| Jobs expire in a workspace | Apply retention on a planned schedule using `splicegraph purge --days N` with the deployment's database settings |

Set service alerts around readiness, oldest queued job, counts by state, reported p95 queue and worker times, and rejected or manual-review fractions. Track empirical performance and costs in the deploying environment. Back up and restore PostgreSQL, release directories and the trust key before operating a persistent lab workspace.
