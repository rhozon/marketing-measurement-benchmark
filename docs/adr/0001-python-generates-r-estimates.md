# 1. Python generates and cleans the data; R estimates and decides

**Status:** accepted, 2026-12-16 (study design approved that day).

## Context

The benchmark has two halves with different needs. The generator, the raw exports with field defects, the dbt marts and the weekly DAG belong to the data engineering stack, where dbt, DuckDB and Airflow live in Python. The estimators are Bayesian and causal methods whose reference implementations are R packages: Stan through cmdstanr, brms, loo, posterior, SBC, augsynth, synthdid, tidysynth, CausalImpact, ChannelAttribution, fable, Robyn. Writing either half in the other language would mean reimplementing tested packages, and a benchmark of methods should run the methods as their authors ship them.

A hard rule of the study is that hidden state never reaches an estimator. A language boundary makes that rule easy to check: the estimators can only see what crosses it.

## Decision

- **Python** (`mixsim`, `mixraw`, `mixclass`, `scripts/`): real anchors, the generator, interventions and truth (`scripts/truth.py`), raw exports, campaign-name embeddings, Monte Carlo worlds (`scripts/mc_worlds.py`), dbt on DuckDB (`scripts/build_marts.py`), the Airflow DAG (`dags/weekly_mix.py`).
- **R** (`r/mixfit`, run by targets in `r/_targets.R`, and the scripts in `r/`): attribution, geo design and analysis, MMM in Stan, validation, forecasts, budgets, value of information, classification, privacy, monitoring, Monte Carlo scoring and the app export.
- **The bridge is files.** Python writes Parquet and one DuckDB file per world; R reads only the marts and the observed panel. R writes plans as JSON; `scripts/plan_truth.py` and `scripts/eval_plans.py` run them in the generator and return their true sales as JSON. Truth records are JSON under `results/truth/`.

## Consequences

- An estimator cannot read hidden state by accident: `World.observed()` drops it from the observed files. Two exceptions are deliberate and named in code. The canonical marts are built with the true campaign-to-channel mapping (mapping arm `oracle`), so the MMMs, the geo analyses and the scale of the ghost-ads holdout (A9) use true campaign labels. `journeys_full.parquet`, the oracle view of the journeys, is read by the attribution arms without tracking loss and with heavy loss.
- Two environments must be kept: a Python 3.12 virtual environment and an R 4.4.1 renv library with CmdStan. CI installs both.
- Plan evaluation costs a process call per batch of plans; it is small next to the fits.
- Each side has its own tests (`tests/` with pytest, `r/mixfit/tests/testthat/`), and a third suite (`tests/js/`) checks that the browser app's JavaScript gives the values R computed.
- R's targets pipeline calls Python for the marts and the plan truth (`MIX_PYTHON`), so a targets run needs both environments on one machine.
