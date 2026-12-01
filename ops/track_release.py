"""Record a verified release and aggregate experiment results in MLflow."""

from __future__ import annotations

import argparse
from pathlib import Path

from splicegraph.release import Releases


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--release-root", type=Path, default=Path("data/releases"))
    parser.add_argument("--public-key", type=Path, default=Path("data/release-public.pem"))
    parser.add_argument("--release-id", required=True)
    parser.add_argument("--experiment", default="SpliceGraph retrospective evaluation")
    args = parser.parse_args()
    release = Releases(args.release_root, args.public_key).get(args.release_id)
    import mlflow

    mlflow.set_experiment(args.experiment)
    with mlflow.start_run(run_name=args.release_id):
        mlflow.log_params(
            {
                "release": release.release_id,
                "assembly": release.manifest["reference"],
                "ranking_policy": release.manifest["policy"],
                "training_model_sha256": release.manifest["files"]["model.json"],
            }
        )
        for policy, result in release.benchmark["metrics_full_denominator"].items():
            name = "".join(c if c.isalnum() or c == "_" else "_" for c in policy)
            mlflow.log_metric(f"{name}_hits_at_budget", result["confirmed_in_slots"])
            if result["average_precision_on_scored"] is not None:
                mlflow.log_metric(f"{name}_average_precision", result["average_precision_on_scored"])
        if sequence := release.benchmark.get("sequence_challenge"):
            for policy, row in sequence["primary_noncanonical_exonic_reporter"]["matched_budget_50"].items():
                mlflow.log_metric(f"exonic_reporter_{policy}_hits_at_50", row["confirmed_in_slots"])
            for name in ("eligible", "with_candidate", "top1", "top3"):
                mlflow.log_metric(f"exact_exon_skip_{name}", sequence["drost_exact_exon_skip_audit"][name])
        for artifact in ("release.json", "release.sig", "benchmark.json", "model.json"):
            mlflow.log_artifact(str(release.path / artifact))


if __name__ == "__main__":
    main()
