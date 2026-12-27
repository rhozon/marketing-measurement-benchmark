The company, its channels, spend and customers are simulated; the IBGE anchors are real.

# Model card: hierarchical Bayesian MMM (M5) and its geo-calibrated version (M6)

Format after Mitchell et al. (2019), "Model cards for model reporting". Every number comes from a file under `results/`; the file is named next to it.

## Model details

- **What it is.** A marketing mix model of weekly sales in 27 UFs, 2022 to 2024, written in Stan (`r/mixfit/inst/stan/mmm.stan`) and fitted with cmdstanr and CmdStan 2.40.0 by the targets pipeline (`r/_targets.R`). One Stan program with switches; M3 and M4 are the same program with fewer switches on.
- **Sales equation.** Sales in UF u and week t are a log-linear base (UF intercept, trend, Fourier terms of the year, holidays, promotion depth and the controls) plus, for each channel, its coefficient times the UF's mean spend of the channel times its media curve: Hill saturation of the geometric adstock of spend. Errors are Student-t with a scale proportional to the UF's mean sales. Hierarchy: each channel's coefficient in a UF is the national coefficient times a lognormal UF deviation.
- **Parameterisation.** Each channel's coefficient follows from its iROAS over the fit window, the parameter with the prior (default lognormal(log 1, 1)). Why: `docs/adr/0002-stan-mmm-parameterised-by-iroas.md`.
- **Curve shapes.** Adstock decay, half saturation and Hill slope are not sampled. A grid of shape sets is ranked on held-out weeks, the best two sets are fitted separately and their draws combined with LOO stacking weights.
- **M5** adds the controls a causal graph asks for: brand queries, modelled as a mediator of the non-search channels in a second equation fitted jointly, and the PMC retail demand index. Affiliates enter on a prior only (below).
- **M6** is M5 with the three 2024 geo tests as priors on the model's own iROAS over each test's cells and weeks: T1 brand search, mean -13.00, SD 13.34; T2 social, 2.01, SD 11.51; T3 TV, 1.27, SD 3.68 (G4 estimates, `results/mmm/meta.json`, `priors`).
- **Settings** (`results/mmm/meta.json`, `settings`): 4 chains, 1,000 warmup and 2,000 sampling iterations per chain for M5 and M6 (500 warmup for M3 and M4), 2 shape sets, a 7,200 s limit per fit.
- **Author and licence.** Rodrigo Hermont Ozon, MIT. Version: the fits behind the files in `results/mmm/` at the commit that holds them; `world-v1` for the data.

## Intended use

- **Primary use.** A benchmark: to measure how well a careful Bayesian MMM, with and without experiment calibration, recovers channel iROAS, marginal ROAS and response curves that are known, and how good a budget built on it is.
- **Primary users.** Analysts and reviewers of marketing measurement who want to see where such a model fails before trusting one on real data.
- **Out of scope.** Real budgets. The fits describe one simulated retailer whose response is deliberately outside the model's family; they are not priors, benchmarks or elasticities for any real company or channel.

## Factors

- **Data quality arm.** Careful marts (dbt with every fix) against careless marts, where the deduplication, the centavos-to-reais fix and the time zone fix are skipped (`scripts/build_marts.py --careless`).
- **Campaign mapping arm.** True channel labels against labels from rules on names, text embeddings, the platform prior only, and embeddings checked by a simulated reviewer (perfect: it gives the true label to every campaign in its queue).
- **Channel.** Seven channels with very different spend patterns; affiliate spend is a commission on attributed sales, so it follows demand.
- **Scenario** (Monte Carlo): base, spend planned from the forecast, high collinearity, heavy tracking loss, response outside the model's shape, a 5-UF advertiser.

## Metrics

- Coverage of the true iROAS by the 95% interval, per channel and in count of channels (E1, E2).
- Error of the response curve against E3.
- Regret of the plan built on the model: true 2025 incremental sales of the oracle plan minus those of the model's plan, both run in the world (E6, E7).
- Forecast: MASE, MAPE and interval coverage on 2025.
- Fit checks: R-hat, bulk ESS, divergent transitions, prior and posterior predictive coverage, LOO with Pareto k, simulation-based calibration.
- The failure rule used in the Monte Carlo: a fit fails when R-hat exceeds 1.01, bulk ESS is below 400 or more than 1% of draws diverge.

## Evaluation data

- World-v1, the frozen simulated world: 2024 iROAS and marginal ROAS (E1, E2), response curves (E3) and the 2025 plans (E6, E7), each the mean of 20 worlds with common random numbers (`results/truth/world-v1/`).
- 2025 weekly sales held out from the fit, for the forecast.
- The Monte Carlo reps of scenarios a and f for the Bayesian part (`results/mc/`).

## Training data

The careful mart `mmm_geo_week` of world-v1 (`dbt/models/marts/mmm_geo_week.sql`), fit window 2022 to 2024 (157 weeks by 27 UFs): sales, spend by channel, TV GRP, brand queries, the PMC demand index and promotion depth. Base demand, competitor promotions and brand memory never enter. The true campaign labels do: this mart splits spend by channel with the true campaign-to-channel mapping, which the embeddings plus the simulated reviewer reproduce exactly, and the mapping arms refit M5 on worse ones. (Elsewhere in the study, the attribution arms without tracking loss and with heavy loss read the oracle journeys, `journeys_full.parquet`.) `docs/datasheet.md` describes the data.

## Quantitative analyses

True 2024 iROAS and the model's (mean and 95% interval; `results/mmm/estimates.json`, `results/truth/world-v1/E1.json`):

| channel | truth | M1 (naive) | M5 | M6 |
|---|---|---|---|---|
| tv | 4.04 | 0.15 (-0.75, 1.06) | 3.97 (3.35, 4.62) | 1.19 (0.91, 1.47) |
| video | 6.93 | 0.89 (-2.11, 3.90) | 3.32 (1.75, 4.99) | 4.70 (3.17, 6.28) |
| social | 7.17 | 2.64 (-3.21, 8.50) | 6.05 (-1.79, 14.81) | 7.65 (0.09, 16.39) |
| retarget | 10.95 | 11.43 (0.01, 22.85) | 21.18 (9.64, 32.07) | 20.83 (9.60, 31.95) |
| search_generic | 5.69 | 5.51 (-4.17, 15.18) | 1.09 (0.13, 3.61) | 1.11 (0.13, 3.63) |
| search_brand | 0.32 | 29.05 (13.21, 44.89) | 1.86 (0.15, 7.58) | 6.69 (0.46, 15.68) |
| affiliate | 2.01 | 141.11 (127.45, 154.77) | 1.65 (0.14, 7.07), prior only | 1.65 (0.15, 7.37), prior only |

- **Coverage of E1** (`results/mmm/coverage.json`): M1 3 of 7, M4 2 of 7, M5 5 of 7, M6 3 of 7; M5 on careless marts 2 of 7; M5 with rules 4 of 7, embeddings 3 of 7, embeddings reviewed 5 of 7, platform prior only 3 of 5. The 5 of M5 and the 3 of M6 include affiliates, whose interval comes from the prior alone. M4, M5 on careless marts and M5 with rules break the convergence rule in both stacked shape sets (M4 on R-hat, 1.011 and 1.012; the careless fit on divergent draws, 88 and 82 of 8,000; rules on R-hat, 1.015 and 1.011); their coverage is reported as it came out.
- **Reading `results/mmm/meta.json`.** `failed` beside a method says whether the method failed to return a fit (an error or the time limit); it is false for all of them. `n_fits_failed` under `diag` counts the stacked shape sets, out of two, that broke the convergence rule above, and `failed` inside `stack` marks which. So M4 has `failed` false and `n_fits_failed` 2: it was fitted, and both of its shape sets broke the rule.
- **Mapping arms move TV.** M5's TV iROAS is 3.97 with the true labels, 5.94 with rules and 5.91 with embeddings.
- **Fit checks** (`results/mmm/validation.json`, `results/mmm/sbc.json`): M5 R-hat at most 1.013, smallest bulk ESS 304, 7 divergent transitions in 16,000 draws; M6 1.009, 311 and 1. In each, one of the two shape sets breaks the failure rule and has a stacking weight below 0.001: in M5 on both R-hat (1.0134) and bulk ESS (304), in M6 on bulk ESS (311) alone. Posterior predictive 90% intervals hold 89.8% (M5) and 91.1% (M6) of the fit weeks. No chain was replaced in any committed fit; M6's prior predictive run lost one (`results/mmm/validation.json`, `M6.prior_diag`). Simulation-based calibration of the same Stan program, on a small one-UF, two-channel set-up with 8 checked parameters (`sbc_spec()` in `r/mixfit/R/validate.R`), passes: 100 simulations, smallest uniformity p-value 0.154 against a threshold of 0.01 over 8, 0.00125.
- **LOO is approximate here** (`results/mmm/validation.json`): Pareto k is above 0.7 in 13 and 14 weeks for M4's two shape sets, 7 and 8 for M5's and 8 and 6 for M6's, so the stacking weights and the elpd differences are approximate.
- **Budget** (`results/budget/metrics.json`): regret against the oracle plan's R$ 641.99 mi of true 2025 incremental sales is R$ 59.27 mi (9.23%) for the plan on M5's mean, R$ 39.94 mi (6.22%) on M6's mean and R$ 37.98 mi (5.92%) on M6's 20th percentile; the current plan's is R$ 61.65 mi (9.60%).
- **Forecast** (`results/forecast/scores.json`): M6's 2025 forecast has a MASE of 0.341 and a MAPE of 2.9%, but its 80% interval holds 50% of the weeks and its 95% interval 73%.
- **Monte Carlo** (`results/mc/a.json`, `results/mc/f.json`): in scenario a, 4 reps of M5 and of M6, 3 of each failed, so 1 is scored; in f, 8 reps of M5, 7 scored. Too few to estimate coverage.

## Ethical considerations

- The data are simulated and hold no person. The real inputs are public IBGE aggregates by UF.
- The risk is misuse: reading a simulated iROAS as evidence about a real channel. Every document opens with the simulated-data statement for that reason.
- A model like this can steer spend away from regions. Here each channel of a plan is kept within 30% of the team's 2025 plan for it (its 2024 budget grown to 2025); no regional fairness rule is applied.

## Caveats and recommendations

- **TV.** M5 and M6 stack two shapes that predict held-out weeks equally well (LOO difference about 1 with SE about 89). Before the last refit M6 gave 9% of the weight to the second shape, which widened its TV interval to 1.44 (0.92, 4.13), covering the truth; after it, 0.04%, so the interval is one shape's alone and misses (stack weights in `results/mmm/meta.json`, and in the same file at commit 2487603). This is reported, not tuned away after seeing the truth.
- **TV through brand search.** M5 and M6 hold brand search spend fixed, so their TV total leaves out the path from TV through brand queries to brand search spend.
- **Brand search in M6.** With affiliates on a prior only, brand search absorbs demand, and T1 is too noisy to pull it back.
- **Affiliates** enter M5 and M6 through a prior only: their spend is a commission on sales the platform attributes, so it follows demand and is not identified. Their average sales sit in the base.
- **Optimistic M6 intervals.** M6's test cells stay in its likelihood while the experiment prior also informs them, so its intervals are optimistic (note in `results/mmm/meta.json`).
- **T3's prior** uses the spend changed as the data show it, 18% to 22% below the true spend changed, so its prior iROAS runs about 1.2 times the value from the truth; it is not corrected with the truth.
- **Reproducibility.** A fit run again with the same data and seed repeats its draws bit for bit when no first-stage chain is replaced. The Monte Carlo's Bayesian fits ran on an earlier version of the code, before that held.
- **Recommendation.** Use M6's ranking of tests and its intervals as a guide to what to test next, not as a measured iROAS; read every MMM number next to the experiment that checks it. `docs/mmm-review-checklist.md` lists what to check before using a fit.
