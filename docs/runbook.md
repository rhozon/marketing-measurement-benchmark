# Runbook of the weekly run

This page says how the weekly marketing mix run works, how to run it with and without Airflow, how to read its monitor, how fits are tracked in MLflow and what continuous integration checks.

## The weekly DAG

The DAG `weekly_mix` lives in `dags/weekly_mix.py`. It runs on Mondays at 09:00 UTC, the start of the simulated world's week, with catchup off and at most one run at a time. It has five tasks in a chain: ingest, then dbt_build, then anomalies, then tar_make, then report. A task starts only when the one before it succeeded. Each task is a BashOperator that calls an entry point the repo already had; the DAG adds no pipeline logic of its own.

- **ingest** runs `scripts/make_raw.py` on world-v1 scenario a. It writes the raw exports (search, social, display, TV ratings, affiliate, ERP sales, web analytics, invoice) to `$MIX_DATA/world-v1/a/raw` and the oracle files to `_oracle` beside them. In a real deployment this is the step that lands the week's platform exports; here the simulated world stands in for them, with the same seed every week.
- **dbt_build** runs `scripts/build_marts.py` twice into `$MIX_DATA/world-v1/a/mixmarts.duckdb`: the careful arm with the oracle table of untracked journeys, then the careless arm. Both use the oracle campaign mapping labelled `oracle`, which is how the canonical marts were built. Each build is a full refresh and runs `dbt build`, so the reconciliation tests in `dbt/tests` run with it and a failing test fails the task. The careless arm skips the tests tagged `careful_only`, which it would fail by design; its mismatches with the invoice are in the `flag` column of `careless_intermediate.int_recon_spend_invoice`.
- **anomalies** runs the anomaly test (`test-anomaly.R`) with `MIX_DUCKDB` pointing at the new marts. It fails unless the UF weeks that R's `detect_anomalies` flags as reconcile anomalies are exactly the ones the dbt reconciliation flagged.
- **tar_make** runs `Rscript -e "targets::tar_make()"` in `r/`. The store path is in `r/_targets.yaml`, which is not committed and must point under `$MIX_DATA`, never inside the repo.
- **report** calls mixfit's `run_summary()`, which writes `$MIX_DATA/reports/weekly_mix.json`. The file holds the number of targets in the store, their seconds, the names of those that errored or warned, the last build time and the forecast monitor described below. The browser app's export (`r/export_app.R`) is separate; this summary is only the run's own record.

The DAG reads three environment variables on the worker. `MIX_DATA` is the folder of the data the steps write (default `~/data/marketing-measurement`). `MIX_REPO` is the checkout (default: the folder above `dags/`). `MIX_PYTHON` is a Python with the repo installed (default `python`). Every task also gets `MIX_DATA` and `MIX_DUCKDB` in its environment.

### Before the first run: use a folder of its own

- **The DAG sets `MIX_DATA` for every task, tar_make included.** That conflicts with the rule below to leave it unset: on the folder that holds the study's store, a path written another way marks about 70 targets outdated.
- **ingest and dbt_build overwrite the canonical files.** They rewrite `world-v1/a/raw` and `world-v1/a/mixmarts.duckdb` in place, and the new marts file sends tar_make into the full refit, which then rewrites `results/` in the checkout. The same steps run by hand do the same.
- **A failed dbt_build leaves a half-built marts file.** The build writes into `mixmarts.duckdb` as it goes, so after a failure the canonical marts are neither the old ones nor the new ones. Nothing restores them: fix the cause and build again.

To try the DAG, use a separate checkout and a separate `MIX_DATA` folder, with its own targets store and its own copy of the world (`world-v1/a/rep_0`).

### What a rebuild costs

The targets pipeline tracks the marts as a file target (`marts_file`), so it refits whatever depends on them when the file changes. A dbt rebuild writes a new DuckDB file, and that is enough to make targets refit every MMM, which took about 6.9 hours of fits by the seconds `results/mmm/meta.json` held before the fits were rebuilt on the current fitting code, plus the origin, check-in and prior fits. The seconds now in `results/mmm/meta.json` come from that rebuild, which shared the laptop with other jobs, so they are not a measure of that cost. A weekly run on new data pays that once a week by design.

Targets also tracks the mixfit package (`imports = "mixfit"` in `_targets.R`), so a change to a package function refits every target that depends on it, and a change to `mixfit/inst/stan/mmm.stan` refits every target that runs Stan. Run `targets::tar_outdated()` after a package change to see what it will refit before starting `tar_make()`.

### Leave MIX_DATA unset for targets

Run `tar_make()` and `tar_outdated()` with `MIX_DATA` unset, so `_targets.R` takes its default path (`data/marketing-measurement` under the user's home folder). The stored world path is a string built from that default, and targets compares strings, not folders. Setting `MIX_DATA` by hand, even to the same folder written another way (other slashes, another drive letter case), changes that string and marks about 70 targets outdated: about 18 hours of refits on the study's laptop. Before any `tar_make()`, run `tar_outdated()` with `MIX_DATA` unset; with the store that built the committed results it prints `character(0)`, and in a fresh clone, whose store is empty, it lists every target. The Python scripts and the other steps below may use `MIX_DATA` as usual: only the targets store cares how the path is spelled. `MIX_PYTHON` has the same trap: `_targets.R` keeps it as a string, so on the study's laptop it stays unset too, and elsewhere it is set once and never respelled (the same interpreter written with backslashes marks 47 targets outdated on the study's store).

### Running without Airflow

Airflow does not run on Windows, which is where the study runs. There the five steps are run by hand in the same order, from the repo root with a Python 3.12 virtual environment that has the repo installed, in a shell where `MIX_DATA` is exported for the other steps; `env -u MIX_DATA` drops it for the tar_make line alone. On the study's own data folder the first three lines overwrite the canonical raw exports and marts, and the tar_make line then starts the full refit (see "Before the first run" above):

```
python -X utf8 scripts/make_raw.py --world $MIX_DATA/world-v1/a/rep_0 --out $MIX_DATA/world-v1/a/raw
python -X utf8 scripts/build_marts.py --raw $MIX_DATA/world-v1/a/raw --duckdb $MIX_DATA/world-v1/a/mixmarts.duckdb --world $MIX_DATA/world-v1/a/rep_0 --mapping $MIX_DATA/world-v1/a/_oracle/oracle_channel_mapping.csv --mapping-arm oracle --with-oracle
python -X utf8 scripts/build_marts.py --raw $MIX_DATA/world-v1/a/raw --duckdb $MIX_DATA/world-v1/a/mixmarts.duckdb --world $MIX_DATA/world-v1/a/rep_0 --mapping $MIX_DATA/world-v1/a/_oracle/oracle_channel_mapping.csv --mapping-arm oracle --careless
cd r
MIX_DUCKDB=$MIX_DATA/world-v1/a/mixmarts.duckdb Rscript -e "testthat::test_local('mixfit', filter = '^anomaly$', stop_on_failure = TRUE)"
env -u MIX_DATA Rscript -e "targets::tar_make()"
Rscript -e "pkgload::load_all('mixfit', quiet = TRUE); run_summary(file.path(Sys.getenv('MIX_DATA'), 'reports', 'weekly_mix.json'))"
```

Do not name the DuckDB file `marts.duckdb`: DuckDB makes the file name a catalog, which clashes with the schema `marts`. `--careless` writes the same models under `careless_*` schemas of the same file, without the deduplication, the unit fix and the time zone fix, so both arms sit side by side; the careless arm has no `journeys` mart. Each build is a full refresh unless `--incremental` is given, which loads only the batches whose `loaded_at` is newer than what staging already has (late restatements); a regenerated raw folder needs the full refresh.

On Linux with Airflow, put `dags/` in the DAG folder (or point `AIRFLOW__CORE__DAGS_FOLDER` at it), set the three variables on the worker and give the worker R 4.4 with the renv library and CmdStan 2.40. `airflow dags test weekly_mix` runs one pass without the scheduler.

When a task fails, read its log, fix the cause and clear the task in Airflow (or rerun the step by hand). Targets keeps what it already built, so a rerun of tar_make continues from the first target that is not up to date.

## Monitor

Two functions in `r/mixfit/R/monitor.R` watch the run.

`monitor_intervals(fc, actual, level = 0.90, k = 3)` compares each observed week of sales with the forecast interval of the given level. It reads the columns `lo<p>` and `hi<p>` of the forecast, with p equal to 100 times the level, and stops if the forecast has no such interval. Only weeks that are both forecast and observed are read, in week order, and a week whose sales equal a bound counts as inside. A week raises an alert when it ends a run of at least k consecutive weeks outside, so the third week outside in a row raises the first alert with the default k and every further week of the same run keeps it raised. One week inside ends the run.

The monitor was designed around the 90% interval. The pipeline's forecasts carry 80% and 95% intervals only (`FORECAST_COLUMNS` in `forecast.R`), so `run_summary()` monitors at 0.80 and 0.95. A forecast that adds `lo90` and `hi90` can be monitored at 0.90 without changing the function.

`param_drift(old, new)` measures how far each parameter moved between two fits: the change of its posterior mean in posterior standard deviations of the old fit. It takes fits or data frames of draws, compares the columns both have and leaves out the draw indices. A parameter that is constant in the old fit, such as a fixed media shape, gets 0 when it did not change and NA when it did, since there is no spread to scale by. A shift of about 2 or more is worth a look before the new fit replaces the champion.

The summary written against the current store on 2026-12-22 at 17:03 UTC (106 targets, none errored, the last built at 04:23 UTC that day, after the fits were rebuilt) reads the F1 forecast of the M6 fit for 2025 against the year's sales. The sales fell inside the 80% interval in 26 of 52 weeks and inside the 95% interval in 38 of them, and the monitor raised alerts in nine weeks at 80% and in one week at 95%. The forecast intervals are too narrow for that year. The shares match the coverage scored for the same forecast in `results/forecast/scores.json` (0.50 and 0.73), so the monitor and the scores agree.

## MLflow tracking

`log_fit_mlflow(fit, run_name, tracking_uri = Sys.getenv("MLFLOW_TRACKING_URI"), scores = NULL, role = "challenger")` in `r/mixfit/R/mlflow.R` logs one fit as one MLflow run through the server's REST API with httr2; R needs no MLflow client. It returns the run id. The run goes to the experiment `case31-mmm`, which is created when the server does not have it, and it holds these items:

- tags: `role` (champion or challenger), `method` (M3 to M6) and `fit_type`;
- params: the spec (hierarchy, controls, maximum lag, exposure, channels that keep their prior only), the iROAS prior of each experiment in `roi_prior` (mean, sd, test, cells, scale), the default iROAS prior of `mmm.stan`, the shape label of each stacked set and the text diagnostics such as the initial values' source;
- metrics: the fit's diagnostics (largest rhat, smallest bulk ESS, divergences, seconds, chains replaced after the first warmup stage), each stacked set's diagnostics, weight and leave one week out elpd, and, when `scores` gets the rows of `score_estimates()` for the fit, each estimate's error and coverage against the truth with their mean by estimand and horizon.

The champion is the fit whose estimates the plan and the page use; a new fit is logged as challenger and is promoted only after its diagnostics pass the convergence rule (R-hat at most 1.01, bulk effective sample size at least 400, at most 1% divergent transitions in every stacked fit) and `param_drift` against the champion has been read. MLflow tags are the record of that decision: the old champion's run is not changed, and the new one is logged again with role champion, or retagged in the MLflow interface.

The study tracks locally only. A server for one session runs from the virtual environment with its store under `$MIX_DATA`, outside the repo:

```
mlflow server --backend-store-uri sqlite:///$MIX_DATA/mlflow/mlflow.db --artifacts-destination $MIX_DATA/mlflow/artifacts --host 127.0.0.1 --port 5055
```

Then set `MLFLOW_TRACKING_URI=http://127.0.0.1:5055` for R. The MLflow test in `test-monitor.R` is skipped when the variable is not set, which is the case in continuous integration.

## Reproducible fits

A fit with the same data and seed repeats its draws bit for bit when no chain was replaced, that is when its diagnostics show `n_chains_replaced` 0 (covered by `test_seeded_fit_reproduces_its_draws`). Two things are needed for that. Pathfinder, which supplies the chains' initial values, runs its paths on the chain's threads: keep the default of one thread per chain, since with several its paths came back different from run to run and the draws do not repeat. Each path's best draw is found by the path id CmdStan writes with every draw, not by row position. The diagnostics of every fit also count the chains that failed the first warmup stage and were replaced by a copy of a working chain (`n_chains_replaced`), so that a replacement is never silent, and the seconds spent on the initial values (`init_seconds`). A replaced chain changes the draws: of six rebuilds of `fit_M3` after the refit, five gave the stored draws exactly and one lost a chain in the first warmup stage (count 1) and gave different draws. The cause of that loss is not in the log, because the first stage runs with CmdStan's messages hidden. The world-v1 fits in the targets store were refitted on this path, and every fit in the committed `results/mmm/meta.json` has `n_chains_replaced` 0. A target rebuilt with a count above 0 should be rebuilt again (`targets::tar_invalidate()` on that target, then `targets::tar_make()`) until the count is 0. The Monte Carlo fits ran before this change, which `docs/mc-runtime.md` notes.

## Continuous integration

`.github/workflows/ci.yml` has three jobs on Ubuntu.

- **python** installs the package with CPU torch and runs the non slow pytest suite, then the dbt build on a tiny world (5 UFs, 2022, both arms, with the reconciliation tests), then the check that every mart compiles to BigQuery and Snowflake with sqlglot. That check only translates the SQL, it runs nothing there: the marts were run on DuckDB alone. In BigQuery, `date_trunc('week', ...)` becomes `TIMESTAMP_TRUNC(..., WEEK)`, whose weeks start on Sunday and whose result is a timestamp; a port needs `WEEK(MONDAY)` and dates. Without Airflow installed, the DAG test checks the structure of `dags/weekly_mix.py`: the dag id, the five task ids, their order and the tar_make command.
- **airflow** installs Apache Airflow 3.4.1 with its constraints file for Python 3.12 and runs the DAG test again; with Airflow present it loads the DAG through a DagBag, asks for zero import errors and checks the task order and the tar_make operator.
- **r** sets up R 4.4.1, restores the renv library, restores CmdStan 2.40.0 from the cache (installing it on a miss) and runs the testthat suite with the slow tests on and the statistical tests at 3 reps (`MIX_SLOW=1`, `MIX_REPS=3`). At 3 reps the simulation based calibration test checks that the machinery runs end to end; its uniformity threshold only has power at the full 100 reps, which run locally in the targets pipeline (`sbc` target) and in the slow test suite. The test that fits Robyn twice is skipped there: the job has no Python environment with nevergrad.

Until the repo is first pushed, the steps that can run on Windows are run locally; the DagBag import, the Ubuntu R setup and the CmdStan cache can only run on GitHub.
