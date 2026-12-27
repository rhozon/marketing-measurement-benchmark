All companies, channels, spend and customers in this repository are simulated; IBGE anchors are real.

# Assumptions

## Effect-size targets

The generator's true channel effects are calibrated to land in the bands below. Each band is checked against what its source actually reports. Bibliographic data for every DOI were checked in Crossref on 2026-12-16. Numbers were read in the text of the version named under each source.

### 1. Short-term advertising elasticities in [0.02, 0.15] for the non-TV channels except brand search

**Source.** Sethuraman, R.; Tellis, G. J.; Briesch, R. A. (2011). How well does advertising work? Generalizations from meta-analysis of brand advertising elasticities. *Journal of Marketing Research* 48(3), 457-471. doi:10.1509/jmkr.48.3.457. Read in the published text (Results and Implications sections).

**What it reports.**
- **Sample.** 751 short-term and 402 long-term brand advertising elasticities from 56 studies published between 1960 and 2008 (abstract).
- **Short term.** Mean 0.12, median 0.05, range -0.35 to 1.80. More than 40% of the estimates lie between 0 and 0.05, and about 7% are negative (Univariate analysis, Figure 1). Of the 437 estimates with standard errors, 57% are significantly above zero.
- **Long term.** Mean 0.24, median 0.10.
- **What moves elasticities.** They decline over time, and they are higher for durable goods than for nondurables and higher in the early stage of the life cycle (abstract; Product type section). The mean short-term TV elasticity is 0.12 against 0.11 for print.
- **What is not covered.** Online advertising is outside the sample. The authors list it as further research.

**Verdict: consistent, but the band is our choice.** The band contains the median (0.05) and the mean (0.12), yet the paper does not propose it. Part of the published distribution lies below 0.02 and part above 0.15. Two caveats apply:
- The estimates come mostly from offline media, so using the band for search, social, display and affiliates extrapolates beyond the meta-analysis.
- The simulated retailer sells durables (home goods and appliances), a category the paper finds more responsive than average.

**Two channels are outside the band.** TV's short-term part follows target 2, and brand search follows target 3. The reason is arithmetic: a channel's marginal ROAS is about its elasticity times sales over its spend, and with diminishing returns its iROAS is at least that. With media near 4% of sales, the 0.02 floor implies a high marginal ROAS for a channel with a small spend share. For brand search (R$ 9.6 mi of R$ 3.0 bi in 2024) the floor would mean a marginal ROAS of about 0.02 x 3,000 / 9.6 = 6, and an iROAS no lower, which contradicts the near-zero iROAS of target 3.

**Supported wording.** Short-term elasticities between 0.02 and 0.15 for each channel except TV and brand search, a band we chose around the meta-analytic median (0.05) and mean (0.12) of Sethuraman et al. (2011). TV's short-term part follows target 2 and brand search follows target 3. Applying the band to digital channels goes beyond the media in that meta-analysis.

### 2. TV elasticity below 0.05

**Source.** Shapiro, B. T.; Hitsch, G. J.; Tuchman, A. E. (2021). TV advertising effectiveness and profitability: generalizable results from 288 brands. *Econometrica* 89(4), 1855-1879. doi:10.3982/ECTA17674. Numbers read in the authors' revision of 29 January 2021 (University of Pennsylvania copy). Its abstract matches the published abstract except for the last sentence.

**What it reports.**
- **Headline (abstract).** TV elasticities are much smaller than in the earlier literature, with many estimates insignificant or negative. Marginal ROI is negative for more than 80% of brands, and the overall ROI of the observed schedule is positive for only one third.
- **Sample and estimand.** 288 large national consumer packaged goods brands (Sec. 8). The estimates are long-run advertising stock elasticities, which include carryover (Sec. 1, 6).
- **Size.** In the baseline specification the median is 0.0140, the mean is 0.0233, and two thirds of the estimates are not distinguishable from zero. The 75th percentile is 0.0426 and the 90th is 0.0919 (Sec. 6.1, Table 2). Across specifications the median ranges from 0.0085 to 0.0142 and the mean from 0.0098 to 0.0261 (Sec. 8).
- **Comparison cited by the authors.** Split-cable experiments in Lodish et al. (1995) gave an average elasticity of 0.05 for established products (Sec. 2).

**Verdict: supported, with two caveats.**
- These are long-run elasticities. TV's short-term part is smaller, so a short-term TV elasticity may fall below the 0.02 floor of target 1. Applying both targets forces TV into [0.02, 0.05), and that floor sits above the paper's median long-run value.
- The brands are packaged goods, not durables. Sethuraman et al. (2011) report a higher mean TV elasticity (0.12) from older published studies, and Shapiro et al. argue that such published means are inflated (Sec. 2). This benchmark follows Shapiro et al. for TV.

**Supported wording.** TV elasticity, including carryover and brand memory, below 0.05 and near the 0.01 to 0.03 range of the median and mean long-run TV elasticities in Shapiro et al. (2021). The 0.02 floor of the band in target 1 does not apply to TV's short-term part.

### 3. Brand search true iROAS among the two lowest channels

**Source.** Blake, T.; Nosko, C.; Tadelis, S. (2015). Consumer heterogeneity and paid search effectiveness: a large-scale field experiment. *Econometrica* 83(1), 155-174. doi:10.3982/ECTA12423. Read in the authors' version of 12 August 2014, marked forthcoming in *Econometrica* (Berkeley faculty page). Its abstract matches the published one.

**What it reports.**
- **Headline (abstract).** Experimental returns from paid search are a fraction of non-experimental estimates. Brand keyword ads have no measurable short-term benefit. Non-brand ads lose money on average, because frequent buyers who would have bought anyway absorb most of the spend.
- **Brand keyword test.** The advertiser, a large online marketplace, paused brand keyword ads on two search engines and kept them on a third as control. Organic search recovered 99.5% of the lost clicks, which is a lower bound on retention (Sec. 2).
- **Non-brand test.** The experimental ROI is -63% (95% interval -124% to -3%), against more than 4,000% from a naive regression (Sec. 4, Table 1).
- **Scope warning.** The authors expect the results to hold for other well-known brands, but possibly not for small or new firms without brand recognition (Sec. 5).

**Verdict: partly supported.** The paper supports a near-zero short-term incremental effect of brand search for a well-known brand. It does not rank channels, since it studies one advertiser and two kinds of search only, and its non-brand search also returned less than its cost. Putting brand search among the two lowest channels is a design choice consistent with the paper, not a finding of it.

**Supported wording.** Brand search true short-term iROAS near zero, placed among the two lowest channels by design. This follows Blake et al. (2015), who found no measurable short-term benefit of brand keyword ads at a large online marketplace because organic search took back 99.5% of the lost clicks. The paper warns that this may not hold for brands with little recognition.

## Real anchors

Real IBGE data anchor the simulated world; everything else about the company is simulated.
Exact API URLs are in `public/SOURCES.md`.

- **Population by UF:** SIDRA 6579, estimate for 2025, one value per UF (the table has no 2022 and 2023 estimates because of the Census). Used as fixed weights for demand and spend allocation.
- **Internet access:** SIDRA 7307 (PNAD Contínua TIC), 2025, share of households with internet use. All 27 UFs are above 0.5. Used as a cap on the reachable and trackable population.
- **Demand shape:** SIDRA 8882, activity 2759 (furniture and appliances), volume index without seasonal adjustment, 2022=100, monthly 2022-01 to 2025-12. The index gives the UF-month shape of category demand, not its level. Weekly values come from monotone cubic interpolation at mid-month, held flat before the first and after the last mid-month.
- **Fallback for UFs without a 2759 series:** only 12 UFs have the 2759 series in the PMC. For the other 15 the UF's total retail volume index (SIDRA 8880) is rescaled to the national 2759 pattern: `idx = total_uf / total_BR * idx_2759_BR`. These rows are flagged `fallback_total` in `public/pmc_2759.csv`. The demand shape of those UFs is therefore a proxy, which the page must say.
- **RS flood (April to May 2024):** the real RS series for 2759 rises by a factor above 1.3 from April to June 2024. The generator keeps it as a real shock and it is not removed from the data; estimators must not mistake it for media effect.
- **Calendar:** public holiday dates (`configs/calendar.yaml`). Weights are the relative size of each event's demand effect and are scaled by the generator.
- **Adjacency:** IBGE state borders typed by hand (`public/uf_adjacency.csv`) and checked for symmetry in `tests/test_anchors.py`. Used for the TV spillover.

## Reading the world's settings

`configs/world.yaml` is frozen with world-v1, so these points about it are written here.

- **TV reach.** TV is priced per GRP per inhabitant, and 100 GRP is one exposure per person; the response applies to the 90% of inhabitants who are the TV audience. The exposure of a viewer is therefore not raised by the 10% who never watch.
- **Social is close to the models' form.** The departures from geometric adstock and Hill saturation sit mostly in TV and video (longer gamma memory, brand memory, and for TV the spillover). Social only has a short gamma memory.
- **Scenario c, brand search.** Campaign bursts keep each channel's yearly mean spend or touches, except for brand search: its ad cannot show on more than every brand query, so the strongest bursts are cut and its yearly mean ends lower.
- **Scenario d, tracking loss.** The untracked share reaches 0.80 only in the last week of 2024. It rises in a straight line from 0.25 at the start of 2022, so its 2024 average is lower.
- **Scenario f, five UFs.** The world still runs on 27 UFs, so TV bought in neighbouring UFs outside the five spills into them unseen. The observed weeks end in 2024, so this scenario has no held-out 2025.
- **`tau_weeks` without effect.** Retargeting, generic search and affiliates have `max_lag: 0`: their effect stays in the week, and their `tau_weeks` changes nothing.

## Choices made during the study

Each choice below was made before the result it affects was seen, or is reported next to that result. Where it is stated in code or results, the file is named.

- **Pilot gate.** A pilot on a smaller simulated world (tv, social and brand search) checked four criteria before the full world was built. The last pilot run failed one: M6's social iROAS missed its error limit, while the geo methods passed (`results/pilot.json`, `social_off_test`). The study went ahead with that failure reported, without tuning the world.
- **Curve shapes fixed per fit.** Adstock and saturation shapes come from a small grid ranked on held-out weeks; the best two sets are fitted and stacked (`docs/adr/0002-stan-mmm-parameterised-by-iroas.md`). Shape uncertainty enters only through the stacking, so intervals may be too narrow.
- **Experiment priors on the test's own cells.** M6's priors sit on the model's iROAS over each test's UFs and weeks, not over the fit window (same record).
- **Affiliates on a prior only in M5 and M6.** Their spend is a commission on attributed sales and follows demand (`results/mmm/meta.json`, notes).
- **Warmup.** 1,000 warmup iterations for M5, M6 and the data and mapping arms, 500 for M3 and M4 (`results/mmm/meta.json`).
- **Geo test design.** Treated UFs are drawn once from the design seed by a stratified rule (k-means strata on pre-period features; SP, above 15% of pre-period sales, is never treated; at least 8 donors); RS is left out of both arms of any test that overlaps or follows its May to August 2024 floods (`configs/experiments.yaml`).
- **Spend in geo iROAS.** The geo methods divide the lift by the spend changed as the data show it; for T3 that falls 18% to 22% short of the true spend changed, and it is not corrected with the truth (`results/geo/scores.json`, `spend_changed`).
- **Spend floor.** An iROAS or marginal ROAS whose spend is below R$ 1,000 is null with the note "spend too small", never infinite (`results/truth/world-v1/manifest.json`, conventions).
- **Planning limits.** Every channel within 30% of the team's 2025 plan for it (its 2024 budget grown to 2025); TV has no floor beyond that; brand search at most 1.25 times its nominal budget, because the paid ad already shows on 80% of brand queries (`scripts/eval_plans.py`).
- **Campaign classification without a generative model.** Rules and text embeddings only (decision of 2026-12-16, `public/SOURCES.md`). The reviewed arm uses a simulated reviewer who gives the true label to every campaign in the queue, so it shows the value of a perfect review, not of a real one.
- **Attribution privacy.** The k = 50 threshold was applied to journeys and to person-weeks, not to people as the design asked.
- **Monte Carlo size.** 200,000 journey people per rep. The fast methods are scored on 100 reps in scenarios a to c and on 92 in d to f, cut by a 12 hour clock (d and e ran 100; their reps 92 to 99 are left out so that d to f are scored on the same reps). The Bayesian MMM ran M5 and M6 in scenario a and M5 alone in scenario f, as far as the clock allowed (`r/mc_streams.R`, `docs/mc-runtime.md`): f has 5 UFs and cannot meet the geo-test design rule, so it has no geo tests and no M6.
