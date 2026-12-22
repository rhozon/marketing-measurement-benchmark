# MMM review checklist

What to check before a marketing mix model fit is used for a budget. Each item says where this repository checks it and what world-v1 showed. A fit that fails an item is not discarded silently: the failure is written next to the result.

## 1. Data

- [ ] **Spend reconciles with finance.** Platform spend matches the invoice by platform and month; duplicated rows and unit errors are fixed before the fit. Here: dbt reconciliation tests (`dbt/tests`), anomaly check (`r/mixfit/R/anomaly.R`). World-v1: without the fixes, M5 covers the true iROAS of 2 of 7 channels against 5 of 7 with them.
- [ ] **Campaigns are mapped to the right channel.** A wrong mapping moves money between channels. Here: `results/classify/`. World-v1: rules put 23.9% of campaigns in the wrong channel and M5's TV iROAS moved from 3.97 to 5.94.
- [ ] **Shocks that are not media are in the base.** Floods, strikes, price changes. Here: the RS flood of 2024 is kept as a real demand shock, and the PMC demand index is a control in M5 and M6.
- [ ] **Each channel's spend varies independently enough to be identified.** A channel whose spend follows demand (a commission on attributed sales) cannot be estimated from observational data. Here: affiliates are on a prior only in M5 and M6, and the documents say so.

## 2. Model

- [ ] **Controls follow a causal graph, not fit.** Mediators (brand queries) are modelled as mediators; demand controls are in the base. Here: M5's second equation for brand queries (`docs/adr/0002-stan-mmm-parameterised-by-iroas.md`).
- [ ] **Priors are in business units and written down before the fit.** Here: lognormal(log 1, 1) on each channel's iROAS; experiment priors from the geo analysis, not tuned after seeing the result.
- [ ] **Prior predictive check.** Simulated sales from the priors alone cover the observed range without being absurd. Here: `results/mmm/ppc_prior_*.png`.
- [ ] **Simulation-based calibration.** The program recovers its own parameters. Here: `results/mmm/sbc.json`, 100 simulations, pass.

## 3. Fit

- [ ] **Convergence.** R-hat at most 1.01, bulk ESS at least 400, at most 1% divergent transitions, for every shape set that has weight in the stack. Here: `results/mmm/validation.json`. World-v1: M5 and M6 each have one shape set below an ESS of 400, with a stacking weight below 0.001.
- [ ] **Replaced chains are counted.** A fit repeats bit for bit with the same seed only when no first-stage chain is replaced. Here: `n_chains_replaced`, 0 in every committed fit.
- [ ] **Posterior predictive coverage.** The 50% and 90% intervals hold about 50% and 90% of the weeks. World-v1: M6 48.4% and 91.1%.
- [ ] **LOO.** Pareto k above 0.7 counted; shape sets compared by expected log predictive density with its standard error. World-v1: M5's two sets differ by about 1.5 with a standard error near 89, a tie.

## 4. Results

- [ ] **Every iROAS has an interval, and its width is read.** An interval that covers zero and twice the mean does not support a budget move.
- [ ] **Results are compared with experiments.** Every channel with a geo test is checked against it, and disagreements are reported. World-v1: M6's TV is 1.19 (0.91, 1.47) against the TV test's prior of 1.27 (SD 3.68); the truth was 4.04.
- [ ] **Stability across reasonable choices.** Shape sets, data arms, mapping arms. World-v1: two shape sets that tie on held-out weeks give TV intervals that do and do not cover the truth.
- [ ] **Credit from attribution is not used as validation.** Last click gave brand search 53.8% of the credit against a true 0.6% share of incremental purchases.

## 5. Decision

- [ ] **Plans stay inside limits the business can run.** Here: every channel within 30% of the team's 2025 plan for it (its 2024 budget grown to 2025), brand search below its cap.
- [ ] **The plan is chosen with its uncertainty.** A plan on a low percentile of the posterior gives up little when the model is right and loses less when it is wrong. World-v1: the plan on M6's 20th percentile had a regret of R$ 37.98 mi against R$ 39.94 mi for M6's mean.
- [ ] **The next experiment is chosen for the decision.** Value of information of candidate tests, not the channel with the widest interval. World-v1: M6 ranked an affiliate test and a social test first; run in the world, they cut the regret by R$ 4.98 mi and R$ 5.65 mi, and a TV test by R$ 0.18 mi.
- [ ] **The forecast's intervals are checked before they are promised.** World-v1: M6's 80% interval held 50% of 2025's weeks.
- [ ] **Limits are written next to the numbers.** Every item above that failed is stated where the result is shown.
