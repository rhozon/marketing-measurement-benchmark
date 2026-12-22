# 2. The Stan MMM is parameterised by each channel's iROAS

**Status:** accepted; fixed shapes from 2026-12-17 and the cell version of the calibration from 2026-12-18, both after pilot runs and before any fit of the full world.

## Context

A marketing mix model usually samples a coefficient per channel on the scale of its media curve. That scale has no business meaning: it depends on the adstock and saturation shapes and on the units of spend, so a prior on it is hard to set and hard to defend, and an experiment's result cannot enter as a prior on it directly. What the benchmark scores (E1), what a budget needs and what a geo test measures are all iROAS: incremental sales over spend.

Two further problems shaped the program. First, sampling adstock decay, half saturation and Hill slope jointly with the coefficients did not converge in the pilot runs: every M6 fit of the first two runs broke the convergence rule (`results/pilot_run1.json`, `results/pilot_run2.json`). Second, a geo test measures a lift in its own UFs and weeks, not over the whole fit window, so a prior on the window's iROAS is the wrong target for it.

## Decision

- **iROAS is the parameter.** Each channel's coefficient follows from its iROAS over the fit window (incremental sales over spend, summed over UFs and weeks), and the prior sits on the iROAS: lognormal(log 1, 1) by default (`r/mixfit/inst/stan/mmm.stan`, header).
- **Shapes are fixed per fit.** The curve shapes are not sampled. A grid of shape sets is ranked on held-out weeks, the best sets are fitted separately with the media curve passed as data, and their draws are combined with LOO stacking weights.
- **An experiment is a prior on the model's iROAS over the experiment's own cells.** With the shapes fixed, the lift a switch-off causes in a test's UFs and weeks is linear in the channel's coefficients, so the cell iROAS is the window iROAS times a factor that depends on the UF weights only. M6 places the test's normal prior (truncated at 0) on that cell iROAS, with the Jacobian term added so the prior on the cell iROAS is the normal itself. For a channel that moves brand queries, the test enters as a likelihood term on its total cell iROAS, direct plus through brand queries.
- **Affiliates are prior only in M5 and M6.** Their spend is a commission on sales the platform attributes, so it follows demand; the channel stays out of both equations and keeps its prior.

## Consequences

- Priors read in business units, and the posterior of interest is a parameter, not a derived quantity, which simplifies scoring and budgets.
- Calibration hits the quantity the experiment measured. The first three pilot runs put the test's result on the channel's iROAS over the whole fit window, which under Hill saturation is not what the test measures; from the fourth pilot run (`results/pilot.json`) and in every fit of the full world it sits on the cells.
- Fixing shapes understates curve uncertainty to what the stacking keeps. In world-v1 the two shape sets of M5 and of M6 predict held-out weeks equally well, and the stacking gives one of them nearly all the weight; M6's TV interval then misses the truth (`docs/model-card.md`).
- M6's test cells stay in its likelihood while their prior also informs them, so its intervals are optimistic.
- Affiliate iROAS in M5 and M6 is the prior, and their average sales sit in the base.
