"""Weekly marketing mix run (spec 6.4): ingest, dbt build, anomaly check, targets, run summary.

Every task calls an entry point that already exists in the repo:

- ingest: scripts/make_raw.py writes the raw exports of world-v1 scenario a (the simulated
  stand-in for landing the week's ad platform, TV, affiliate, ERP and web analytics exports);
- dbt_build: scripts/build_marts.py runs `dbt build` (staging, intermediate, the marts and the
  reconciliation tests in dbt/tests) for the careful arm and then the careless arm, into one
  DuckDB file, with the flags the canonical marts were built with in Task 7: the oracle
  campaign-to-channel mapping that ingest writes beside the raw exports (labelled `oracle`), and
  the untracked-journey oracle table in the careful arm only;
- anomalies: the Task 7 anomaly check on that file (r/mixfit/tests/testthat/test-anomaly.R with
  MIX_DUCKDB set): R's detect_anomalies must flag as `reconcile` exactly the UF-weeks the dbt
  reconciliation flagged, or the task fails;
- tar_make: Rscript -e "targets::tar_make()" in r/ (the store path is in r/_targets.yaml);
- report: mixfit's run_summary() writes the targets metadata and the forecast monitor's alerts
  to $MIX_DATA/reports/weekly_mix.json.

Paths come from the worker's environment: MIX_DATA (generated data, default
~/data/marketing-measurement), MIX_REPO (default: the repo holding this file) and MIX_PYTHON
(default python, a Python with the repo installed). Airflow runs on Linux; docs/runbook.md says
how the DAG is checked and run.
"""
from __future__ import annotations

import os
import shlex
from datetime import datetime, timezone
from pathlib import Path

try:
    from airflow.sdk import DAG
except ImportError:                      # Airflow 2
    from airflow import DAG
try:
    from airflow.providers.standard.operators.bash import BashOperator
except ImportError:                      # Airflow 2 without the standard provider
    from airflow.operators.bash import BashOperator

REPO = Path(os.environ.get("MIX_REPO", Path(__file__).resolve().parents[1]))
DATA = Path(os.environ.get("MIX_DATA", Path.home() / "data" / "marketing-measurement"))
PYTHON = os.environ.get("MIX_PYTHON", "python")
WORLD = DATA / "world-v1" / "a"
MARTS = WORLD / "mixmarts.duckdb"
MAPPING = WORLD / "_oracle" / "oracle_channel_mapping.csv"
ENV = {"MIX_DATA": str(DATA), "MIX_DUCKDB": str(MARTS)}


def q(p) -> str:
    return shlex.quote(str(p))


BUILD = (f"{q(PYTHON)} -X utf8 scripts/build_marts.py --raw {q(WORLD / 'raw')} --duckdb {q(MARTS)} "
         f"--world {q(WORLD / 'rep_0')} --mapping {q(MAPPING)} --mapping-arm oracle")

with DAG(
    dag_id="weekly_mix",
    description="Weekly marketing mix run: ingest, dbt build, anomalies, targets, run summary",
    schedule="0 9 * * 1",                # Mondays 09:00 UTC (06:00 in Brasilia), the world's week start
    start_date=datetime(2026, 1, 5, tzinfo=timezone.utc),
    catchup=False,
    max_active_runs=1,
    tags=["case31"],
) as dag:
    ingest = BashOperator(
        task_id="ingest",
        bash_command=f"{q(PYTHON)} -X utf8 scripts/make_raw.py --world {q(WORLD / 'rep_0')} --out {q(WORLD / 'raw')}",
        cwd=str(REPO), env=ENV, append_env=True,
    )
    dbt_build = BashOperator(
        task_id="dbt_build",
        bash_command=f"{BUILD} --with-oracle && {BUILD} --careless",
        cwd=str(REPO), env=ENV, append_env=True,
    )
    anomalies = BashOperator(
        task_id="anomalies",
        bash_command="Rscript -e \"testthat::test_local('mixfit', filter = '^anomaly$', stop_on_failure = TRUE)\"",
        cwd=str(REPO / "r"), env=ENV, append_env=True,
    )
    tar_make = BashOperator(
        task_id="tar_make",
        bash_command='Rscript -e "targets::tar_make()"',
        cwd=str(REPO / "r"), env=ENV, append_env=True,
    )
    report = BashOperator(
        task_id="report",
        bash_command=("Rscript -e \"pkgload::load_all('mixfit', quiet = TRUE); "
                      "run_summary(file.path(Sys.getenv('MIX_DATA'), 'reports', 'weekly_mix.json'))\""),
        cwd=str(REPO / "r"), env=ENV, append_env=True,
    )

    ingest >> dbt_build >> anomalies >> tar_make >> report
