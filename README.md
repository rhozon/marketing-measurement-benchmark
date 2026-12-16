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

Anchor sources and licences: `public/SOURCES.md`. Assumptions: `ASSUMPTIONS.md`.
Literature: `docs/literature.md`.
