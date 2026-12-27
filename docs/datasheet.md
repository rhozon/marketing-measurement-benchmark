The company, its channels, spend and customers are simulated; the IBGE anchors are real.

# Datasheet: the world-v1 simulated retailer

Format after Gebru et al. (2021), "Datasheets for datasets". It covers the simulated data the benchmark writes (world-v1 and the Monte Carlo worlds), the small files of it published in this repository, and the real inputs it rests on. Numbers come from `results/truth/world-v1/manifest.json` unless another file is named.

## Motivation

- **Why it exists.** To score marketing measurement methods (attribution, geo experiments, marketing mix models, forecasts and budgets) against a truth that real data never show. In the generator every channel can be switched off or changed, with the same random numbers, so incremental sales, iROAS, marginal ROAS, response curves and the best plan are known.
- **Who made it.** Rodrigo Hermont Ozon, as an open benchmark (MIT). No funding body.

## Composition

- **What an instance is.** A UF-week of a simulated Brazilian online home-and-appliance retailer, and in the journey layer a person-day with an ad exposure, a visit or a purchase.
- **Panel.** 27 UFs by 209 weeks, Monday 2022-01-03 to Monday 2025-12-29: 5,643 rows. Observed columns: sales, orders, visits, brand queries, the PMC demand index, promotion depth, spend by channel (tv, video, social, retarget, search_generic, search_brand, affiliate) and TV GRP.
- **Journeys.** 2,000,000 simulated people, daily, 2024-10-01 to 2024-12-31: 12,760,840 observed rows and 39,040,207 rows in the full view, tracked or not.
- **Campaigns.** 155 campaigns; the exports name them, but their true channel is hidden (`results/classify/metrics.json`).
- **Raw exports.** Seven exports as an analyst receives them (search, social, display, affiliate daily by UF and campaign; TV GRP weekly; ERP sales hourly; web analytics daily) plus a finance invoice, with planted field defects: duplicated spend rows, commission in centavos, UTC timestamps in a UF-week, a tracking break, bot clicks, misspelt campaign names and late restatements (`mixraw/raw.py`).
- **Hidden state.** Base demand, competitor promotions, brand memory, the true campaign labels, per-person response parameters and untracked journey rows. `World.observed()` drops them from what the estimators are given, with two exceptions, both labelled in code. First, the canonical marts take the true campaign-to-channel mapping (`--mapping-arm oracle` in `docs/runbook.md`), so M1 to M6, the geo analyses (G1 to G6), the fit on careless marts and the scale of the ghost-ads holdout (A9) use true campaign labels; the mapping arms measure what worse mappings cost. Second, `journeys_full.parquet`, the oracle view with every journey row, tracked or not, feeds two attribution arms: the one without tracking loss, and the heavy-loss one, which drops rows from it by the world's tracking rule. Base demand, competitor promotions and brand memory reach no estimator.
- **Truth.** E1 to E7 (`results/truth/world-v1/`), each the mean of 20 worlds (consecutive seeds; `seeds` in the manifest gives the first and the last) with common random numbers, with its Monte Carlo standard error.
- **Sample, not population.** World-v1 is one draw (seed 20261216). The Monte Carlo drew 100 reps in scenarios a to e and 92 in f, 200,000 journey people each, seed 31120000 + rep; d and e are scored on reps 0 to 91 like f, so d to f are scored on 92 reps and a to c on 100 (`results/mc/<s>.json`, `n` and `reps`; `docs/mc-runtime.md`, fast stream).
- **Personal or sensitive data.** None. No person in the data exists. The real inputs are public aggregates by UF.

## What is real

- Population by UF (IBGE SIDRA 6579, 2025), households with internet use (SIDRA 7307, 2025), and the monthly volume index of furniture and appliance retail by UF, 2022 to 2025 (SIDRA 8882, activity 2759). The PMC publishes activity 2759 for 12 UFs only; for the other 15 (AC, AL, AM, AP, MA, MS, MT, PA, PB, PI, RN, RO, RR, SE, TO) the UF's total retail index (SIDRA 8880) is rescaled to the national 2759 pattern and flagged `fallback_total` in `public/pmc_2759.csv`.
- The RS flood of 2024 stays in the data as a real demand shock: the RS index went from 91.454 in April to 125.116 in June 2024.
- Holiday dates (`configs/calendar.yaml`) and UF borders (`public/uf_adjacency.csv`).
- Exact queries, dates and licences: `public/SOURCES.md`. Effect-size bands and their sources: `ASSUMPTIONS.md`.

## Collection process

- **How the data come about.** `mixsim` draws them from settings in `configs/world.yaml` and the real anchors. In the observed panel (`app/sample-52w.csv`, the 52 weeks of 2024 from 8 January) sales are R$ 2.98 bi and media R$ 116.4 mi: tv 29.9%, video 12.2%, social 15.4%, retarget 8.1%, search_generic 12.2%, search_brand 7.2%, affiliate 15.0%. Each person responds as `a_c (1 - exp(-b_c n))` to Poisson-gamma exposures, with gamma-shaped memory for TV and video and short memory for search; TV in a UF spills over from neighbouring UFs (0.15 times their mean GRP). Spend follows last year's sales by UF and week. The untracked share of purchases rises from 0.25 at the start of 2022 to 0.55 at the end of 2024, before each channel's multiplier (`untracked_mult`: 1.30 for TV down to 0.75 for generic search).
- **Experiments in the data.** Three geo tests run in 2024: T1 brand search off in 6 UFs (2024-03-04 to 2024-04-14), T2 social up 50% in 10 UFs (2024-08-05 to 2024-09-29), T3 TV off in 10 UFs with their neighbours left out of both arms (2024-10-07 to 2024-11-17). They were designed on the weeks before 2024 of a design world with no test running (same scenario and seed), before any estimator saw world-v1 (`configs/experiments.yaml`).
- **Freeze.** Generator, test designs and estimands are frozen under the git tag `world-v1` (commit d49c88a, 2026-12-18). A change to any of them would be a new world, with the truth recomputed and every method run again (`docs/adr/0003-truth-by-intervention-and-freeze.md`).
- **Software.** Python 3.12.5, numpy 2.5.5, pandas 3.1.2, scipy 1.18.1 for the truth of world-v1.

## Preprocessing, cleaning and labelling

- dbt on DuckDB turns the raw exports into marts: staging, intermediate (deduplication, units, time zones, reconciliation of platform spend with the invoice and of platform conversions with the ERP) and marts (`dbt/models/`). A careless arm writes the same marts without the deduplication, unit and time zone fixes.
- Campaign channels come from a mapping: true labels, rules on names, text embeddings (`intfloat/multilingual-e5-small`, revision pinned in `mixclass/embed.py`, run with sentence-transformers 6.3.0), the platform prior only, or embeddings checked by a simulated reviewer that gives the true label to every campaign in a queue. The mappings are in `results/classify/`.
- The raw exports, the defect-free copies and the defect log stay under `$MIX_DATA`; the defect log says which rows each defect spoiled.

## Uses

- **Used for.** The scores in `results/`, the browser app in `app/`, and the Monte Carlo study of scenarios a to f.
- **Could be used for.** Testing other attribution, geo-experiment or MMM methods against the same truth, and teaching why credit is not cause.
- **Should not be used for.** Any claim about a real company, channel, region or campaign; as a source of real effect sizes; or as a stand-in for Brazilian retail data beyond the IBGE series it contains.
- **Known limits.** The response family is a design choice. Every single-world number comes from one world. The k = 50 privacy threshold was applied to journeys and person-weeks, not to people. Demand in 15 UFs uses total retail as a proxy.

## Distribution

- **In the repository:** `app/sample-52w.csv`, the observed panel of 2024 (27 UFs by 52 weeks, 1,404 rows, the 16 columns of the panel above); `app/data.json` (posterior draws, the marked plans and their truth, aggregates for the app); `results/` (scores, estimates and truth records as JSON, campaign mappings as CSV); `public/` (the IBGE anchors and notes on the real attribution logs).
- **Not in the repository:** worlds, journeys, raw exports, marts, the targets store and Monte Carlo reps. They are written under `$MIX_DATA` (default `~/data/marketing-measurement`) by the commands in `README.md`; world-v1 rebuilds from the tag with the same seed.
- **Licence.** MIT for code and simulated data. IBGE series are public data from IBGE. Aggregates of the Criteo attribution logs (`results/criteo/`, `public/criteo_README_notes.md`) keep that dataset's CC BY-NC-SA 4.0 licence; no row of it is in the repository.

## Maintenance

- Maintained by the author in this repository. Errors found after publication are fixed in place when they do not touch the frozen world, or recorded as limits when they do; a change to the generator would be a new tag (`world-v2`) with the truth and every method rerun.
- Tests: `tests/` (Python), `r/mixfit/tests/testthat/` (R) and `tests/js/` (the app) check the generator, the hidden-state rule, the marts and every estimator; counts are in `README.md`.
