The company, its channels, spend and customers are simulated; the IBGE anchors (population, internet access, retail demand by UF) are real.

# marketing-measurement-benchmark

A simulated Brazilian online home-and-appliance retailer, 27 UFs, weekly from 2022 to 2025, seven paid channels. Attribution, geo experiments and marketing mix models (MMM) are scored against one known truth, obtained by intervention in the generator, and the budget each method recommends is scored by its regret. A short section uses a public real dataset (Criteo's attribution logs) for what simulated data cannot show.

## The question, three ways

1. **Credit.** How much of the sales does each channel take under the attribution rules?
2. **Cause.** How much does each channel truly cause (incremental sales), and how does that change with spend (the response curve)?
3. **Decision.** With the same budget, where should money move next year, and which geo test should run next to decide better?

Credit is not cause: the channel that shows up at the end of a purchase gets the credit, spend follows demand, and the observational answer often misses the experimental one. With a generator the answer is known, so each method can be graded.

## What is real and what is simulated

Real (sources and exact queries in `public/SOURCES.md`):

- population by UF (IBGE SIDRA 6579, 2025) and households with internet use (SIDRA 7307, 2025);
- the monthly shape of furniture and appliance demand by UF, 2022 to 2025 (PMC, SIDRA 8882, activity 2759). The PMC publishes activity 2759 for only 12 UFs; the other 15 (AC, AL, AM, AP, MA, MS, MT, PA, PB, PI, RN, RO, RR, SE, TO) use their total retail index rescaled to the national 2759 pattern, a proxy;
- the May 2024 flood in RS, kept as a real demand shock (the RS index went from 91.5 in April to 125.1 in June 2024);
- the holiday calendar and the borders between UFs (used for TV spillover);
- the effect-size bands the generator is tuned to, from published meta-analyses and experiments (`ASSUMPTIONS.md`);
- the Criteo Attribution Modeling for Bidding dataset (CC BY-NC-SA 4.0), read in place; no row of it is in the repo.

Simulated: the company, its channels, spend, customers, journeys and purchases. The observed panel (`app/sample-52w.csv`, the 52 weeks of 2024 from 8 January) holds R$ 2.98 bi of sales and R$ 116.4 mi of media; the truth's 2024 has all 53 weeks that start in the year, and R$ 118.1 mi of media on average over its 20 worlds. Every R$ in this repo is of the simulated world. The aggregate response is deliberately outside the family the MMMs fit (person-level saturation on Poisson-gamma exposure, gamma-shaped memory for TV and video, TV spillover to neighbouring UFs), the untracked share of purchases rises from 25% at the start of 2022 to 55% at the end of 2024 (more for TV, video and social than for search), and spend follows demand.

## Closest work and the gap

Six studies were read in full (`docs/literature.md`, read on 2026-12-16): Heusch (2026a, arXiv:2608.21130), Heusch (2026b, arXiv:2608.21128), Chen and Lim (2026, arXiv:2611.06111), Quintero and Lesaffre (2026, arXiv:2612.22312), Orduz and De Rosa (2026, arXiv:2612.13736) and Konitzer (2026, arXiv:2607.09608). Each piece of this benchmark exists in at least one of them. Not found in this search: a single study that, in one simulated world, scores attribution, geo-experiment analysis and MMM against the same estimands obtained by intervention, and adds calibration by experiments, regret in the budget decision and the value of information for choosing the next geo test. Konitzer (2026, Sec. 6), Orduz and De Rosa (2026) and Heusch (2026a, Sec. V and VI) come closest; `docs/literature.md` says how.

## Methods

Estimands, all computed in the generator by switching things on and off with the same random numbers (`scripts/truth.py`, 20 worlds each): E1 iROAS of each channel switched off in 2024 (sales lost up to 13 weeks after 2024, and up to the end of 2025), E2 marginal ROAS (10% more spend), E3 response curves, E4 the true lift of each 2024 geo test, E5 incremental purchases per channel in the journeys, E6 the best 2025 plan under the planning limits, E7 2025 sales under each plan.

- **Attribution** (`r/attribution.R`, Q4 2024 journeys of about 2 million simulated people): A1 last click, A2 first click, A3 linear, A4 time decay, A5 position 40/20/40, A6 Markov removal effects, A7 Shapley values on paths, A8 a Bayesian touchpoint conversion model, A9 a ghost-ads holdout for retargeting. Each under no tracking loss, the observed loss and a heavy loss (70% of purchases untracked), raw and after a clean-room release (k = 50, Laplace noise at epsilon 1 and 0.1). The no-loss arm reads the oracle journeys, `journeys_full.parquet` (every journey row, tracked or not), and the heavy-loss arm applies the world's tracking rule to those rows with a fresh seed; no estimator of the observed arm reads that file, and its parquet metadata labels it so (`mixsim.view`: "oracle: every journey row, tracked or not; for the no-signal-loss arm only, never an estimator input").
- **Geo experiments** (`r/design_tests.R`, `r/geo_analysis.R`): three 2024 tests designed on pre-period data (T1 brand search off, T2 social up 50%, T3 TV off with a buffer of neighbouring UFs), power from placebo tests; analysed by G1 difference in differences, G2 time-based regression, G3 synthetic control, G4 augmented synthetic control, G5 synthetic difference in differences, G6 a structural time series, with placebo p-values and a conformal interval.
- **MMM** (`r/_targets.R`, Stan through cmdstanr): M1 national log-log regression, M2 Robyn (an open-source MMM package), M3 national Bayesian MMM, M4 hierarchical by UF, M5 M4 plus the controls a causal graph asks for (brand queries as a mediator, the retail demand index) with affiliates on a prior only, M6 M5 with the 2024 geo tests as priors on its iROAS over each test's own cells. Prior and posterior predictive checks, LOO, simulation-based calibration (SBC). M5 is also fitted on marts without data cleaning and on marts whose campaign channels come from rules on names, text embeddings, the platform prior only, or embeddings checked by a simulated reviewer (perfect: it gives the true label to every campaign in its queue).
- **Forecast and budget**: F1 weekly forecast of 2025 against ETS and seasonal naive; plans O1 (last-click rule), O2 (M5 mean), O3 (M6 mean), O4 (M6 20th percentile) and O5 (the oracle plan, E6), each run in the world for its true 2025 sales; the expected value of sample information (EVSI) of candidate 2025 geo tests, and four of them run in the world.
- **Monte Carlo** (`scripts/mc_worlds.py`, `r/mc.R`, ADEMP after Morris et al. 2019): scenarios a (base), b (spend planned from the sales forecast), c (high collinearity), d (heavy tracking loss and privacy noise), e (response outside the models' shape), f (a 5-UF advertiser over 2 years); each rep a new world scored against its own truth, with its geo tests drawn again.
- **Data engineering**: raw exports with field defects (duplicated spend, cents against reais, UTC against Brasilia time, broken tracking, bot clicks, messy campaign names, late restatements) beside a clean finance invoice, with the defect-free copies and true labels kept apart in an `_oracle` folder; dbt marts on DuckDB with reconciliation tests, a careless arm without the fixes, a weekly Airflow DAG and a runbook (`docs/runbook.md`).

Generator and truth are frozen under the git tag `world-v1` (`docs/adr/0003-truth-by-intervention-and-freeze.md`).

## Results

Numbers from `results/`; world-v1 unless marked Monte Carlo.

- **Credit is not cause.** Last click (A1, observed tracking loss) gives brand search 53.8% of the credit against a true 0.6% share of incremental purchases, and TV 0% against 16.2%; its rank correlation with the truth is -0.64. The Markov model (A6) has the smallest share error (mean absolute error 0.073 against A1's 0.203), but its rank correlation with the truth is only 0.04. The ghost-ads holdout for retargeting estimates -190 incremental purchases (interval -922 to 542) against a true 458: it covers, at a width no one would act on. Over 100 Monte Carlo reps of scenario a, A1 overstates brand search's share by 0.541 on average.
- **Geo tests are honest but noisy.** In the main setting, the intervals of G1, G3 and G4 cover the true lift in all three 2024 tests, yet no placebo p-value is below 0.10, and T1 estimates a lift of about R$ -2.1 mi against a true R$ 0.055 mi. T3 was underpowered by design (power 0.125 at the expected iROAS). Over 100 reps of scenario a, G4's interval covers the true lift in 89%, 93% and 68% of reps for T1, T2 and T3.
- **The naive MMM is wrong where it matters.** M1's intervals cover the true 2024 iROAS of 3 of 7 channels; it misses TV (0.15 against a true 4.04), video (0.89 against 6.93), brand search (29.05, 13.21 to 44.89, against 0.32) and affiliates (141.11 against 2.01). M5 covers 5 of 7, with TV at 3.97 (3.35 to 4.62) against a true 4.04; it misses video (3.32, 1.75 to 4.99) and generic search (1.09, 0.13 to 3.61, against 5.69). M6 covers 3 of 7: it misses TV (1.19, 0.91 to 1.47), video (4.70, 3.17 to 6.28), generic search (1.11, 0.13 to 3.63) and brand search (6.69, 0.46 to 15.68). Without data cleaning, M5 covers 2 of 7; both of that fit's stacked shape sets break the convergence rule (88 and 82 divergent draws of 8,000), and it is shown as it came out. Simulation-based calibration of the Stan program passes (100 simulations; smallest uniformity p-value 0.154 against a threshold of 0.01 over the 8 parameters checked, 0.00125).
- **Budget regret.** Against the oracle plan's true 2025 incremental sales (R$ 641.99 mi), the current plan loses R$ 61.65 mi (9.60%), O1 (last click) R$ 59.12 mi (9.21%), O2 (M5 mean) R$ 59.27 mi (9.23%), O3 (M6 mean) R$ 39.94 mi (6.22%) and O4 (M6 20th percentile) R$ 37.98 mi (5.92%); Monte Carlo standard errors are R$ 0.60 mi to 0.71 mi.
- **Which test next.** M6's EVSI ranks an affiliate test (R$ 1.92 mi) and a social test (R$ 1.08 mi) first; a TV test is worth about R$ 963. Run in the world with the brand search and TV tests, those two cut the regret most, from O3's R$ 39.94 mi to R$ 34.96 mi and R$ 34.29 mi, so the ranking picked the right pair but in the wrong order (the social test cut more), while the model expected gains of only R$ 0.99 mi and R$ 0.32 mi against the R$ 4.98 mi and R$ 5.65 mi found.
- **Forecast.** M6's weekly 2025 forecast has a MASE of 0.341 (MAPE 2.9%) against 0.758 for ETS and 0.773 for seasonal naive, but its 80% interval holds only 50% of the weeks and its 95% interval 73%.
- **Campaign names.** Rules on names get 73.4% of the 109 scored campaigns right within each platform and embeddings 67.9%. The embeddings added nothing: accuracy (67.9%), macro F1 (0.599) and mapping error (32.1% of the scored campaigns) are the same as the platform prior only arm's, which reads no name and always guesses the platform's most common channel. The 61 campaigns in the embeddings' review queue are all the scored search and display campaigns, the ones whose platform holds more than one channel, so the simulated reviewer, who is always right, labels every ambiguous case. Over all 155 campaigns the rules and embeddings mappings put 23.9% and 22.6% in the wrong channel, and M5's TV iROAS moves from 3.97 (true labels) to 5.94 (rules) and 5.91 (embeddings). Both stacked shape sets of the rules arm break the convergence rule (R-hat 1.015 and 1.011); its numbers are shown as they came out.
- **Real display data (Criteo).** A propensity model of conversion after a click, fitted on 60% of campaigns and tested on 20% never seen, has an AUC of 0.796 (0.753 to 0.834); its calibration slope is 1.33 raw and 1.06 after recalibration on the remaining 20%, intercept 0.17 (-0.02 to 0.31). None of the 101,730 complete journeys with two or more clicks spans more than one campaign, so a credit rule cannot move conversions between campaigns in this data. A k = 50 threshold suppresses 156 of 675 campaigns and 1.3% of conversions; with Laplace noise the released counts keep a rank correlation of 0.9999 with the raw ones at epsilon 1 and 0.993 at 0.1 (`public/criteo_README_notes.md`).

## Limits, stated as they are

- M6 misses brand search: with affiliates on a prior only, brand search absorbs demand, and the 2024 brand-search test (T1) is too noisy to pull it back.
- Affiliates enter M5 and M6 through a prior only: the data cannot separate their effect from demand, so their average sales sit in the base.
- TV coverage dropped after the last refit. M5 and M6 stack two curve shapes that predict held-out weeks equally well; after the refit the stacking puts nearly all weight on one shape, and M6's TV interval, which covered the truth before (1.44, 0.92 to 4.13), no longer does. It is reported, not tuned away after seeing the truth.
- A fit run again with the same data and seed repeats its draws bit for bit unless a first-stage chain is replaced, which the diagnostics flag (`n_chains_replaced`) and a busy machine makes more likely; no committed fit has a chain replaced, but M6's prior predictive run did (`results/mmm/validation.json`, `M6.prior_diag`). The Monte Carlo's Bayesian fits ran on an earlier version of the code, before that held.
- M4, M5 on careless marts and the M5 rules arm break the convergence rule (R-hat above 1.01, bulk ESS below 400 or over 1% divergent draws) in both stacked shape sets: M4 on R-hat (1.011 and 1.012), the careless fit on divergent draws (88 and 82 of 8,000), the rules arm on R-hat (1.015 and 1.011). Their numbers are shown as they came out, while the Monte Carlo scores only reps whose fits pass the rule. In M5, M6 and the prior-only arm one of the two sets breaks it too, with under 0.1% of the stacking weight (`results/mmm/meta.json`).
- The Monte Carlo's Bayesian part is thin: in scenario a, M5 and M6 have 4 reps each and 3 of them broke the convergence rule, so one rep is scored; M4 has the 2 reps of a quick first run; in f, M5 has 8 reps (7 scored); b to e have no Bayesian rep. The fast methods have 100 reps on a to c and 92 on d to f, cut to fit a 12 hour run.
- The attribution's k = 50 threshold was applied to journeys and to person-weeks, not to people as the design asked.
- The main fits use the true campaign-to-channel mapping, which the embeddings plus the simulated reviewer reproduce exactly; the campaign names result above shows the cost of worse mappings.
- 15 UFs use total retail demand as the shape of category demand (above).
- The geo tests are noisy (above), T3 by design. The geo methods' iROAS divides the lift by the spend changed as the data show it, which for the TV switch-off falls 18% to 22% short of the true spend changed (price noise between spend and exposure).
- Every single-world number comes from one world (world-v1, seed 20261216); the Monte Carlo measures how much they move.

## Data in the repo

- `public/`: the IBGE anchors (`pop_uf.csv`, `internet_uf.csv`, `pmc_2759.csv`), UF borders, sources and licences, notes on the Criteo data.
- `results/`: every score, estimate and truth record above, as JSON (and the campaign mappings as CSV).
- `app/`: the browser app (`index.html`, `core.js`, `sim.js`, `data.json`) and `app/sample-52w.csv`, the observed UF-week panel of 2024 (27 UFs by 52 weeks, 1,404 rows: sales, orders, visits, brand queries, the retail demand index, promotion depth, spend by channel and TV GRP). Hidden state (base demand, competitor promotions, brand memory, true campaign labels, untracked journeys) is in neither. Serve the folder over HTTP to open the app, for example `python -m http.server -d app`.
- Everything the code writes at scale (worlds, raw exports, marts, the targets store, Monte Carlo reps) goes to `$MIX_DATA`, default `~/data/marketing-measurement`, never into the repo. `docs/datasheet.md` describes it.

## Reproduce

Python 3.12 with `pip install -e ".[dev]"` (CPU torch first: `pip install torch --index-url https://download.pytorch.org/whl/cpu`); R 4.4.1 with `renv::restore()` in `r/` and CmdStan 2.40.0; Node for the JavaScript tests. Timings are wall clock on the study's 12-thread laptop.

| Step | Command (from the repo root unless `r/`) | Time |
|---|---|---|
| truth of world-v1 | `python -X utf8 -m scripts.truth --world world-v1 --reps 20 --jobs 6` | about 21 min (manifest `runtime_s` plus the canonical world, 146 s) |
| raw exports | `python -X utf8 scripts/make_raw.py --world $MIX_DATA/world-v1/a/rep_0 --out $MIX_DATA/world-v1/a/raw` | not timed |
| marts | `scripts/build_marts.py`, careful and careless arms (exact lines in `docs/runbook.md`) | about 41 s per arm |
| geo analysis, attribution, classification | in `r/`: `Rscript geo_analysis.R`, `Rscript attribution.R`; `scripts/embed_campaigns.py` then `Rscript classify.R` | attribution 11 min with two of its three arms read from its cache (the A8 model took 10 min to 59 min per arm when computed); geo analysis and classification not timed |
| MMM, forecast, budget | in `r/`: `Rscript -e "targets::tar_make()"` with `MIX_DATA` unset (below) | 4 h 41 min for the rerun that finished in the small hours of 2026-12-20 (M5 first, then M6, the classification arms, budget, EVSI, check-in and forecasts); the refit behind the committed fits ran from 07:38 on 2026-12-21 to 01:23 on 2026-12-22, 17 h 44 min, 76 targets built and 26 skipped, on the laptop shared with other work. Wall time depends on the load |
| Monte Carlo worlds | `python -X utf8 -m scripts.mc_worlds --scenario a --reps 100 --journey-people 200000 --out $MIX_DATA/mc --resume` | 51.1 s per rep |
| Monte Carlo methods | in `r/`: `Rscript mc_streams.R fast --start-epoch <s>` and `Rscript mc_streams.R bayes --start-epoch <s>` side by side, both calling `mc.R`; then `Rscript mc.R --scenario <s> --reps <n> --bayes-reps 10 --score-only` for `results/mc/<s>.json` | 40.4 s per rep for the fast methods; the full run took 11.91 h under a 12 h cap |
| app data | in `r/`: `Rscript export_app.R --data-only` (or without the flag to rebuild the JavaScript fixtures) | about 30 s (about 6 min with the fixtures) |
| Criteo | in `r/`: `Rscript criteo.R` and `Rscript criteo_fields.R` (the file under `$MIX_DATA/criteo`) | field checks 48.6 s; the rest not timed |

Once both environments are installed, before the first step, in the environment that holds the Python packages (for M2, `nevergrad` too: Robyn runs it):

```bash
export MIX_DATA=~/data/marketing-measurement                            # the default folder; the commands above use it
export MIX_PYTHON=$(python -c "import sys; print(sys.executable)")      # that environment's interpreter, which R calls
(cd r && Rscript -e 'targets::tar_config_set(store = file.path(Sys.getenv("MIX_DATA"), "targets", "case31"))')
```

`MIX_PYTHON` must be the full path of the interpreter inside a virtual environment, because `r/_targets.R` also hands that environment to Robyn; its default is a folder of the study's laptop. Outside the pipeline, `fit_robyn()` has no default: give its `python` argument, the folder of that environment. Keep its spelling the same between runs: like the world's path below, targets compares it as text, and on the study's store the same interpreter written with backslashes marks 47 targets outdated. The store must sit under `$MIX_DATA`, or `r/_targets.R` stops; `tar_config_set()` writes it to `r/_targets.yaml`, which is not committed. Run `tar_make()` and `tar_outdated()` with `MIX_DATA` unset: the store keeps the world's path as a string, and a hand-set `MIX_DATA`, even pointing to the same folder, marks about 70 targets outdated (about 18 h of refits). With the store that built the committed results, `Rscript -e "print(targets::tar_outdated(callr_function = NULL))"` in `r/` prints `character(0)`; in a fresh clone the store is empty and it lists every target. The design of the 2024 tests (`scripts/design_world.py`, `r/design_tests.R`) is part of the frozen `world-v1` and does not need to run again.

## Tests

| Suite | Command | Result |
|---|---|---|
| Python | `python -X utf8 -m pytest -v -m "not slow"` | 110 tests, one of them slow and left out here (drop `-m "not slow"` to run it too). In CI on 2026-12-27: 102 passed, and the 7 that need the world-v1 files were skipped (they pass on the study's laptop) |
| R, without slow tests | in `r/`: `Rscript -e "testthat::test_local('mixfit')"` | 212 tests; 5 are skipped: the 3 slow tests, the marts check without `MIX_DUCKDB`, the MLflow check without `MLFLOW_TRACKING_URI` |
| R, with slow tests | the same with `MIX_SLOW=1` and `MIX_DUCKDB` set to the world-v1 marts | 212 tests. In CI on 2026-12-27, with the statistical tests at 3 reps: 1,349 expectations, 0 failed; 3 skipped (the marts check, the MLflow check and the Robyn one, which needs nevergrad) |
| JavaScript | `node --test tests/js/` | 17 passed |

In all, 339 tests: 110 in Python, 212 in R, 17 in JavaScript. The R suites report 0 failed while no first-stage chain is replaced in the seeded refits of `test_seeded_fit_reproduces_its_draws`. A replaced chain, which the diagnostics flag as `n_chains_replaced` and a busy machine makes more likely, fails that test: on 2026-12-22, run while the Python suite was running, it failed 3 expectations, and run alone it passed.

CI (`.github/workflows/ci.yml`) runs the non-slow Python suite, the dbt build on a tiny world, the Airflow DagBag import, and the R suite with slow tests at 3 reps.

## Documents

`ASSUMPTIONS.md` (effect sizes, real anchors and the choices made during the study, with their costs), `docs/model-card.md`, `docs/datasheet.md`, `docs/adr/` (three decision records), `docs/mmm-review-checklist.md`, `docs/runbook.md`, `docs/mc-runtime.md`, `docs/literature.md`.

Code comments and some result notes cite an internal design document ("spec §N") and its decision log ("Rnn"); neither is included here. `ASSUMPTIONS.md` and `docs/adr/` hold the decisions that shape the results.

In `results/mmm/meta.json` a method can have `failed` false beside `n_fits_failed` above 0: the first says the method returned a fit, the second counts its shape sets that broke the convergence rule (`docs/model-card.md`).

In `results/classify/metrics.json`, the embeddings arm within platform has `n_from_prior` 0 because every campaign got a model prediction, yet those predictions are the same as the prior only arm's. The single token baselines there (74.3% with the prior as fallback) choose their tokens on the scoring set with the true labels, so they are upper bounds and do not compare with the rules' 73.4%.

## License

Code and documents: MIT, Rodrigo Hermont Ozon (`LICENSE`). The IBGE series are public data from IBGE. Aggregates derived from the Criteo dataset (in `results/criteo/` and `public/criteo_README_notes.md`) keep its CC BY-NC-SA 4.0 terms; cite Diemert, Meynet, Galland and Lefortier (2017) as `public/SOURCES.md` gives.
