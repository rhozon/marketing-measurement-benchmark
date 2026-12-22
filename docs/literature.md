# Close work: six studies read in full

**Read on:** 2026-12-16, full text from the arXiv HTML page of each paper (latest version on that date, listed per paper).

**What this benchmark does, for comparison.** One simulated world (27 Brazilian states, weekly from 2022 to 2025, seven paid channels, about two million simulated consumer journeys in Q4 2024) feeds four families of methods: attribution on journeys, geo-experiment design and analysis, Bayesian MMM (national, hierarchical by state, with a causal graph, and calibrated by the geo tests), and forecasting with budget allocation. Every method is scored against estimands obtained by intervention in the generator, with the same random draws: incremental sales and iROAS per channel (E1), marginal ROAS (E2), response curves (E3), the true lift of each designed geo test (E4), incremental sales per channel in the journey layer (E5), the optimal 2025 budget and the regret of each method (E6), and 2025 sales under each plan (E7). The response that the generator produces is not in the functional family of the fitted models, signal loss in journeys rises from 25% to 55%, and TV spills over into neighbouring states.

**Labels.** In this repository, Heusch 2026a is arXiv:2608.21130 (the dataset) and Heusch 2026b is arXiv:2608.21128 (structural estimation). Quintero and Lesaffre (2026) use the opposite letters for the same two papers. The arXiv ids are the unambiguous reference.

**How claims are cited.** Section numbers are the paper's own. Orduz and De Rosa (2026) has unnumbered sections, so their section titles are given instead. Numbers are copied from the papers; everything else is paraphrase.

---

## 1. Heusch 2026a: synthetic dataset with endogenous spend

**Citation.** Heusch, N. (2026a). A synthetic benchmark dataset with endogenous marketing spend for validating marketing mix models. arXiv:2608.21130, version 2, 7 September 2026. [arxiv.org/abs/2608.21130](https://arxiv.org/abs/2608.21130)

**What it does.**
- **Data.** A parameterized generator and one seeded reference instance: weekly retail sales over 156 weeks with three media channels (product listing ads, social, TV) (Sec. III-A, IV).
- **Demand.** Baseline sales combine seasonal harmonics, a slow quality process, a price process with elasticity -0.9 and an unobserved sentiment process; seasonality and quality enter multiplicatively, sentiment additively, so linear controls face a mild mismatch (Sec. III-B). Five promotions repeat every year (Sec. III-C).
- **Spend.** Spend comes from four coordination mechanisms: quarterly budget reviews tied to past sales, spending ahead of the promotional calendar, scheduled TV bursts, and a bidding rule that chases last week's performance (Sec. III-D).
- **Media response.** Normalized geometric adstock over six weeks and logistic saturation, with known parameters; true ROAS is 4.20, 2.90 and 1.56 for the three channels (Sec. III-E, Table II).
- **Observation layer.** The promotion flag and price are observed with error, spend without error, and sentiment not at all (Sec. III-F).
- **Known truth.** The causal decomposition of every week's sales is stored next to the observed variables, and the true parameters are stored in a machine-readable file (Sec. III-G).
- **Geo extension.** A go-dark test is simulated as two parallel universes at country scale. The tested channel is switched off in one, and its effect is recomputed over the full history, so the weekly effect, including post-test carryover, is exact. The paper warns that recomputing on a window alone injects a false pre-period gap (Sec. V).
- **What is measured.** No estimator is fitted or scored in this paper. It documents the mechanisms and lists intended uses, among them the study of experiment design with exact loss functions (Sec. V, VI).
- **Limitations stated.** Channels act additively with no synergy, parameters are constant, the bidding rule reacts to pre-media sales, and the geo groups are derived from the national series without regional heterogeneity (Sec. VI).

**Overlap with this benchmark.** Spend that follows planned demand, promotions and recent performance is the same trap as in our media team (planning by last year's sales, campaigns timed to dates, channels paid by sales). The separate observed and true layers, with noisy controls, match our raw layer. The full-history recomputation of a go-dark test is the same logic we use for E4 with common random numbers.

**Difference.** It is national, with three channels against our 27 states and seven channels. Its media response is in the same family that standard MMMs fit, while ours is deliberately outside it. It has no consumer journeys, no attribution, no spillover, no signal loss, no budget decision, and one reference instance rather than a replicated simulation study.

## 2. Heusch 2026b: MMM parameters from geo-experiment time series

**Citation.** Heusch, N. (2026b). Structural estimation of marketing mix model parameters from geo-experiments. arXiv:2608.21128, version 2, 7 September 2026. [arxiv.org/abs/2608.21128](https://arxiv.org/abs/2608.21128)

**What it does.**
- **Method.** Differencing control minus treatment outcomes week by week removes baseline, other channels, controls and unobserved confounders. What is left depends only on the tested channel's adstock, saturation and effectiveness (Sec. III-C, Appendix A).
- **Estimation.** The differenced equation is estimated with Bayesian inference in PyMC, using the default priors of pymc-marketing. Several tests are pooled by stacking rows that carry their own lagged spend, and test data are rescaled to country level before estimation (Sec. IV-A3, IV-A4).
- **Data.** The dataset of the companion paper. Four go-dark tests of the product listing ads channel at different spend levels, each with 4 pre-test, 4 test and 8 cooldown weeks, both groups simulated at country scale (Sec. V-A, V-B).
- **Known truth.** The generator's parameters and true ROAS of 4.20 (Sec. V-A).
- **Results.** An observational MMM with the controls a practitioner has estimates ROAS at 10.66 (90% interval 6.99 to 14.42). Given the true confounders it still estimates 8.45. Structural estimation gives 4.31 with two tests and 4.14 with four, and the truth falls inside both intervals (Sec. V-C, Table II). Adstock is recovered tightly. Saturation and effectiveness trade off along a ridge, so the response curve is pinned only over the spend range the tests probed (Sec. V-D, Fig. 5). Results move little under other priors (Appendix C).
- **Limitations stated.** The functional form is assumed correct, spillovers between test and control areas are assumed away (they would understate the effect), parameters are constant, and the tests must vary spend enough (Sec. VI-D). Three ways to feed the estimates into a full MMM are sketched but not run: priors, a joint likelihood, two stages (Sec. VI-C).

**Overlap.** This is the closest study to our calibrated MMM (M6) and to the question of how much endogenous spend misleads an observational MMM. Its remark that spillover biases go-dark tests downward is a trap we build in (TV reaching neighbouring states) and measure. Its warning that the curve is identified only over the tested range bears on our E3 (zero to twice current spend).

**Difference.** One channel, one dataset, no replications. The test groups are the national series at full scale, not regional units, and the estimator shares the generator's functional form. No standard lift estimators (difference in differences, time-based regression, synthetic control) are compared, there is no test design or power analysis, no attribution and no budget decision. Our M6 turns each test into a prior on ROI, which is the aggregate approach this paper argues throws away dynamic information (Sec. II, VI-B). The benchmark can measure what that loss costs.

## 3. Chen and Lim 2026: does the best-fitting MMM get ROAS right?

**Citation.** Chen, H.; Lim, A. (2026). When predictive fit misleads: selecting marketing mix models using experimental RoAS benchmarks. arXiv:2611.06111, version 3, 7 December 2026. [arxiv.org/abs/2611.06111](https://arxiv.org/abs/2611.06111)

**What it does.**
- **Model.** A log-sales MMM with location effects, geometric adstock and four saturation candidates (Hill or Weibull, concave or S-shaped), fitted by constrained maximum likelihood with multiple starts (Sec. 4.1 to 4.3). ROAS is computed by setting a channel to zero over an evaluation window, for both the truth and the fitted models (Sec. 3, Eq. 5).
- **Simulation.** Two sizes (4 channels and 5 locations; 6 channels and 8 locations), 156 training and 52 test weeks. Spend is drawn independently over weeks and locations with pairwise channel correlation 0.3 (Sec. 5.1, Appendix C). There are 40 replications per generating curve, size and adstock condition (320 datasets per condition), plus stress tests on spend collinearity, noise and a delayed-adstock generator. Selection against noisy experimental benchmarks uses coefficients of variation of 10%, 25% and 50% (Sec. 5.2).
- **Known truth.** ROAS from the generating parameters with the same counterfactual (Sec. 3, 5.1).
- **What is measured.** Agreement between the top out-of-sample R squared model and the model with the lowest ROAS error, rank correlation, and the ROAS error ratio (Sec. 5.2, Table 2).
- **Results.** With correct settings and low noise, the best-fitting model is also the most accurate on ROAS in 75.6% of datasets, and costs 1.15 times the error when it is not (Finding 1). When all candidates omit carryover, agreement is near chance and no choice fixes the shared bias (Finding 2). Noisy benchmarks help only where fit is weak; in the baseline they do worse than fit (Finding 3). Agreement falls to 51.7% at high noise (Finding 4) and to 35.0% under a wrong carryover shape, where benchmarks cut ROAS error by 7% to 21% (Finding 5). A consensus of specifications should be reported, not used to select (Sec. 5.4).
- **Applications.** Two advertisers, 156 weeks of national data, 10 and 6 channels, and 16 and 8 geo-holdout experiments. The highest R squared model is not the one closest to the experiments, and even the closest misses them by a wide margin (Sec. 6.3, 6.4, Table 4).
- **Next steps named by the authors.** Endogenous spend, experiments covering some channels only, and Bayesian calibration (Sec. 8).

**Overlap.** We replicate the core question: does the model chosen by fit, or by leave-one-out, get iROAS right (M1 to M6 against E1)? Their wrong-carryover finding is close to our scenario with the response outside the models' form.

**Difference.** Spend is exogenous and estimation is maximum likelihood, not Bayesian. In the simulations the experiments are noisy draws around the true ROAS, not designed and analysed geo tests. Only average ROAS is scored, not marginal ROAS. There is no attribution and no budget decision. Our benchmark adds endogenous spend, geo tests designed and analysed inside the same world, calibration through priors, and the cost of each error in the budget decision.

## 4. Quintero and Lesaffre 2026: spending patterns and ROI recovery

**Citation.** Quintero, A.; Lesaffre, E. (2026). Spending patterns, panel size, and ROI recovery in Bayesian marketing mix models: a simulation study. arXiv:2612.22312, version 1, 14 December 2026. [arxiv.org/abs/2612.22312](https://arxiv.org/abs/2612.22312)

**What it does.**
- **Data and model.** A geo-level Bayesian MMM from PyMC-Marketing with its default media priors, fitted to data simulated from the same model (Sec. 2.1, 2.2, 3.1). The reference panel has three channels, 10 regions and 104 weeks. Spend follows a log-scale autoregressive process, independent by channel and region and independent of outcome shocks. There is no seasonality, no controls and no demand-driven spend (Sec. 3.1).
- **Estimands.** Total ROI against zero spend, and marginal ROI from a 1% increase in the whole spend schedule (Sec. 2.3).
- **Design.** Seven scenarios vary saturation, carryover, signal strength, the spending schedule at a fixed budget (always on, a four-week annual blackout, two weeks on and two off), panel size (regions, weeks, national aggregate), regional heterogeneity and the saturation prior (Sec. 3.2, Table 2). There are 100 datasets per configuration. Metrics are relative bias, RMSE, coverage and interval width, with Monte Carlo standard errors, following Morris et al. (2019) (Sec. 3.3).
- **Results.** Under always-on spend, mean ROI bias is -9.7% against -2.0% for marginal ROI (Sec. 4.2, Table 4). A blackout cuts ROI bias to -3.6% and pulsing to -2.6%, but lowers true ROI by 3.8% and 16.7% (Sec. 4.2). Tripling regions to 30 cuts always-on bias to -3.2% (Sec. 4.3, Table 6). National always-on ROI is poorly recovered, and synchronized dark weeks restore it (Sec. 4.4). Region-specific effects need a regional-effect model to rank regions (Sec. 4.5). Under always-on spend, the sign of the ROI bias follows the location of the saturation prior, while dark weeks make ROI much less sensitive to it (Sec. 4.6, Table 7). Good in-sample fit does not track ROI error (Sec. 5.1).
- **Limitations stated.** The conditions are deliberately favourable: correct model, spend independent of demand, independent channels, no seasonality (Sec. 5.4).

**Overlap.** We replicate total against marginal return (our E1 against E2) under always-on spend, and the value of dark weeks. Our simulation study follows the same ADEMP structure with Monte Carlo errors, and our hierarchical MMM by state (M4) is their regional setting with 27 units. Their national-aggregate result bears on our national MMM (M3).

**Difference.** Their model is correct by construction, spend is exogenous, and only MMM is studied. There are no experiments, no attribution and no budget optimization; the measurement-against-revenue trade-off is discussed, not optimized.

## 5. Orduz and De Rosa 2026: earning and learning in the MMM loop

**Citation.** Orduz, J. C.; De Rosa, R. (2026). Earning and learning in marketing mix models: how budget decisions shape what your model can learn, and what a small exploration budget buys. arXiv:2612.13736, version 3, 11 December 2026. [arxiv.org/abs/2612.13736](https://arxiv.org/abs/2612.13736)

**What it does.**
- **Setting.** The usual MMM loop (fit, optimize, spend, refit) is simulated for a year in a six-channel synthetic market with known saturation curves. A Bayesian MMM from PyMC-Marketing is refitted every week (Abstract; "Two Years of Data"; "The Greedy Loop").
- **Policies.** Eight budget policies are compared: greedy, random shifts, directed exploration aimed at posterior disagreement, an annealed version, Thompson sampling and UCB matched to the same small moves, an unconstrained Thompson variant, and constant rotation as a measurement ceiling ("Exploration Policies").
- **Runs.** 20 runs per policy in three worlds: stationary, a misjudged under-funded channel, and a mid-year shock ("Reproducibility").
- **Known truth and loss.** The oracle is the best constant weekly split under the true curves. Regret is the revenue a policy gives up against it, in percent ("Two Years of Data"; "Reproducibility").
- **Results.** The two-year fit already earns 94.5% of oracle revenue ("Two Years of Data"). Under greedy spend, uncertainty about the curves stops shrinking ("The Greedy Loop"). Directed exploration gives up 1.2% of revenue against 0.8% for greedy and removes 52% of starting uncertainty against 30% ("Revenue Cost"). With a misjudged channel, greedy gives up about 34% and directed exploration 4.0% ("A Misjudged Channel"). Exploration pays only where greedy does not fund a channel and the loop keeps refitting ("Boundary Conditions").
- **Information score.** The directed policy scores a spend level by the expected information gain of one more observation, computed from the posterior variance of the response there ("Appendix: Information Score"). Logged random moves allow off-policy evaluation of rules never run ("Appendix: Reusing the Exploration Log").
- **Simplifications stated.** The loop observes a noisy contribution per channel, which sets aside the attribution problem. Noise and carryover are known, and the model has the market's functional form ("What the Policies Know").
- **Next step named.** Combining exploration with lift tests ("Next Steps").

**Overlap.** Regret against an oracle allocation is our E6 metric, and the optimizer works on posterior draws. Aiming new data at the curves the model is least sure about is the same idea as our value-of-information step.

**Difference.** They choose budget moves using an information-gain score about the curves. We choose which geo test to run next using the expected value of sample information on the loss of the budget decision (Ades et al. 2004), then check in the world whether that test lowers regret. They observe per-channel contributions; we observe sales by state and week plus journeys. There are no geo experiments, no attribution, a single national market, and no planning-driven endogenous spend outside the loop itself.

## 6. Konitzer 2026: attribution, MMM and randomized incrementality

**Citation.** Konitzer, T. B. (2026). Media measurement and the assisted own goal: attribution, marketing-mix models, and individual-level incrementality. arXiv:2607.09608, version 1, 10 July 2026. [arxiv.org/abs/2607.09608](https://arxiv.org/abs/2607.09608)

**What it does.**
- **Model.** A demand-generating platform creates purchase intent. A share of buyers who distrust its checkout buy on a trusted marketplace, and the attribution layer recovers only part of those purchases (Sec. 2.1 to 2.5).
- **Results in theory.** Attributed ROAS equals true ROAS times an observability factor below one (Proposition 1, Sec. 2.6). Allocation by a ROAS threshold under-funds the generator (Proposition 2, Sec. 2.7). Better ads can lower the generator's attributed revenue (Sec. 3.1), and the marketplace's ads take the credit (Sec. 3.2).
- **The three regimes compared.** Attribution cannot see the diverted sales. MMM sees them in total but can credit them to the harvesting channel, whose spend tracks the arriving demand. A randomized contrast on purchases counted in every channel is unaffected (Sec. 4, Table 2).
- **Proposed measurement.** Audience-level intent-to-treat holdouts assigned by salted hashing, immune to the diversion (Proposition 3, Sec. 5.1, 5.2). An individual-level extension of predicted incrementality by experimentation then projects effects onto campaigns without holdouts (Sec. 5.3). When users cannot be listed in advance, randomization moves up to geographies or time (Sec. 5.4).
- **Simulation.** The attribution wedge is reproduced with 200,000 simulated intents per cell. With diversion 0.7, recovery 0.1 and a true effect of 15 conversions per 1,000 assigned users, the intent-to-treat contrast estimates 15.4 ± 1.0 and last-touch attribution 5.5. A regression of total sales on assigned reach and the marketplace's spend, on 600 market cells built from the same journeys, gives 9.7 ± 2.4, with a positive coefficient on the marketplace's spend although that spend causes nothing (Sec. 6, Fig. 1).
- **Limitations stated.** One product, one generator, one marketplace, a static one-shot allocation, and a reduced-form trust parameter (Sec. 7).

**Overlap.** Credit is not cause: the channel that harvests demand gets the credit. This is our brand search, affiliates and retargeting story, and the reason our M5 adds brand search volume as a control. The observability factor plays the same role as our tracking loss. Aggregating journeys into market cells is our two resolutions of one world.

**Difference.** The truth is a single parameter in a single scenario. The experiment is a user-level holdout, not a geo test. The MMM is one linear regression without carryover, saturation, priors or calibration. Regret appears only as the analytic spend ratio of Proposition 2, and there is no value of information. No replications are reported beyond sampling error, and the journeys are not checked against the aggregate panel.

---

## Side by side

"Yes" means done and scored against a known truth in the paper; "partly" is explained in brackets.

| | Heusch 2026a | Heusch 2026b | Chen and Lim | Quintero and Lesaffre | Orduz and De Rosa | Konitzer |
|---|---|---|---|---|---|---|
| Attribution scored | no | no | no | no | no (set aside) | yes, last touch (Sec. 6) |
| Geo-test analysis scored | no (tests simulated, Sec. V) | partly (structural estimator only, Sec. V-C) | no (benchmarks are noisy draws, Sec. 5.2) | no | no | no (user-level holdout) |
| MMM scored | no model fitted | yes, one dataset (Sec. V-C) | yes (Sec. 5.2) | yes (Sec. 4) | partly (curve uncertainty) | partly (linear regression, Sec. 6) |
| Endogenous spend | yes (Sec. III-D) | yes (companion data) | no (Sec. 5.1) | no (Sec. 3.1) | only through the loop | partly (harvester spend) |
| Response outside the model form | baseline only (Sec. III-B) | no (Sec. VI-D) | partly (Findings 2, 5) | no | no | no |
| Calibration by experiments | no | yes (Sec. V) | partly (selection, Sec. 4.4.1) | no | no | no |
| Budget regret | no | no | no | no | yes ("Two Years of Data") | partly (Prop. 2) |
| Value of information | no | no | no | no | partly (information gain for budget moves) | no |
| Replicated simulation | no (one instance) | no | yes (40 per cell) | yes (100 per configuration) | yes (20 runs) | no |

## Gap sentence

**Verdict: the claim holds, as an integration gap.** Not found in this search: a single study that, in one simulated world, scores attribution, geo-experiment analysis and MMM against the same estimands obtained by intervention, and adds calibration by experiments, regret in the budget decision and the value of information for choosing the next geo test. Each piece exists in at least one of the six studies, as the table shows, and none of them combines them.

**No full text contradicts the claim.** Three passages come close and should be named whenever the gap is stated:

1. **Konitzer 2026, Sec. 6.** It compares last-touch attribution, an aggregate regression fitted on market cells built from the same simulated journeys, and a randomized holdout against one known effect. This is the three-regime comparison in its smallest form, but with a user-level holdout instead of a geo test, one scenario, and no carryover, calibration, regret or value of information.
2. **Orduz and De Rosa 2026** ("Two Years of Data", "Appendix: Information Score"). They already measure budget regret against an oracle allocation and aim new data with an expected information gain score. What they do not do is score measurement methods against each other, choose geo tests, or tie the choice to the loss of the budget decision.
3. **Heusch 2026a, Sec. V and VI.** It provides exact go-dark test effects and names experiment design with exact loss functions as an intended use, without doing it.

**Refinements to the reading made from abstracts alone:**
- The size of the endogenous-spend bias in an observational MMM (ROAS 10.66 against a true 4.20, and 8.45 with oracle controls) is reported in Heusch 2026b (Sec. V-C), not in Heusch 2026a, which fits no model.
- Heusch 2026a is not MMM-only in scope: it also simulates go-dark geo tests with exact effects (Sec. V).
- "The best fit often misses ROAS" in Chen and Lim needs its rate. It happens in about one dataset in four with correct settings and low noise, about half at high noise, and about two in three under a wrong carryover shape. Selecting by experiments helps only where fit is weak and the experiments are precise (Sec. 5.2, Findings 1 to 5).
- Orduz and De Rosa set attribution aside on purpose: their loop observes per-channel contributions ("What the Policies Know").

---

## Formats the documentation follows

These two are not part of the search above; they come from the study plan's reference list and are cited only for the shape of two documents in `docs/`.

- Mitchell, M. et al. (2019). Model cards for model reporting. *FAT\* 2019*. doi:10.1145/3287560.3287596. Followed by `docs/model-card.md`.
- Gebru, T. et al. (2021). Datasheets for datasets. *Communications of the ACM*. doi:10.1145/3458723. Followed by `docs/datasheet.md`.
