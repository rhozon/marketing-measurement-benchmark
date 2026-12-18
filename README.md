# marketing-measurement-benchmark

A semi-synthetic Brazilian online home-and-appliance retailer used to score
attribution, geo experiments and marketing mix models against a known truth.

The company, its channels, spend and customers are simulated. The IBGE anchors
(population, internet access, retail volume index by UF) are real.

Status: work in progress. Environment, real anchors and calendar are in place;
the world generator and the estimators come in later tasks.

## Setup

- Python 3.12 venv with `pip install -e .[dev]`, then `pytest`.
- R 4.4.1 with renv in `r/` and CmdStan; tests in `r/mixfit/tests/testthat`.
- Generated data go to `$MIX_DATA` (default `~/data/marketing-measurement`),
  never into the repo.

## World files

`World.write()` writes the observed view of one simulated world:

- `panel.parquet`: UF by week, spend, GRP, impressions, clicks, brand queries,
  visits, orders, sales, promotion depth and the platforms' reported conversions;
- `campaigns.parquet`: campaign id and name as found in an ad export;
- `journeys.parquet`: person-level events (Q4 2024), tracked rows only.

With journeys it also writes `journeys_full.parquet`, an oracle with every
row, tracked or not. It exists only for the "no signal loss" arm of the
attribution comparison and is never an estimator input; its parquet metadata
says so (`mixsim.view`). Hidden state (base demand, competitor promotions,
brand memory, true campaign channels, response parameters) stays out of all
these files.

Anchor sources and licences: `public/SOURCES.md`. Assumptions: `ASSUMPTIONS.md`.
Literature: `docs/literature.md`.
