"""Airflow 3 DAG for acquisition, preparation, training and frozen evaluation.

Install the project research extra on the worker. Mount a shared project and
staging volume. Promotion and signing run separately with the release key.
"""

from __future__ import annotations

import os
from datetime import datetime, timedelta, timezone

from airflow.providers.standard.operators.bash import BashOperator
from airflow.sdk import DAG

WORKSPACE = os.getenv("SPLICEGRAPH_PROJECT", "/opt/splicegraph")
STAGING = {
    "SG_WORK": "{{ var.value.get('splicegraph_work', '/var/lib/splicegraph') }}",
    "SG_RUN": "{{ ts_nodash }}",
}

with DAG(
    "splicegraph_research_release",
    start_date=datetime(2026, 12, 1, tzinfo=timezone.utc),
    schedule=None,
    catchup=False,
    max_active_runs=1,
    default_args={"retries": 1, "retry_delay": timedelta(minutes=3)},
    tags=["genomics", "research"],
) as dag:

    def command(task_id, bash_command):
        return BashOperator(
            task_id=task_id,
            bash_command="set -euo pipefail\n" + bash_command,
            cwd=WORKSPACE,
            env=STAGING,
            append_env=True,
        )

    fetch = command("fetch", 'splicegraph fetch --inputs "$SG_WORK/inputs"')
    prepare = command(
        "prepare", 'splicegraph prepare --inputs "$SG_WORK/inputs" --prepared "$SG_WORK/$SG_RUN/prepared"'
    )
    train = command(
        "train",
        'splicegraph train --inputs "$SG_WORK/inputs" --prepared "$SG_WORK/$SG_RUN/prepared" '
        '--model "$SG_WORK/$SG_RUN/model.json"',
    )
    benchmark = command(
        "benchmark",
        'splicegraph benchmark --inputs "$SG_WORK/inputs" --prepared "$SG_WORK/$SG_RUN/prepared" '
        '--model "$SG_WORK/$SG_RUN/model.json" --report "$SG_WORK/$SG_RUN/benchmark.json"',
    )
    fetch >> prepare >> train >> benchmark
