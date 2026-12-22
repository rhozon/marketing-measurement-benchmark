# 3. Truth by intervention, and a frozen world

**Status:** accepted, 2026-12-16; the tag `world-v1` was set on 2026-12-18 at commit d49c88a.

## Context

A simulated benchmark is only as honest as its truth. Two shortcuts are tempting and both are wrong for this study. Reading the generator's parameters as the truth fails because the aggregate response is deliberately outside the models' family (person-level saturation on Poisson-gamma exposure, gamma-shaped memory, TV spillover between UFs), so no parameter equals a channel's iROAS. Changing the generator after seeing how methods score would let the benchmark drift toward the methods, or away from them, without anyone noticing.

## Decision

- **Truth is computed by intervention.** Each estimand is the difference between the world as simulated and the world with one thing changed, with the same random numbers (`mixsim/truth.py`, `scripts/truth.py`): E1 a channel off in 2024 (two horizons), E2 a channel up 10%, E3 a channel at multiples of its spend, E4 each 2024 geo test's arms, E5 a channel off in the journey window, E6 the best 2025 plan under the planning limits, E7 2025 sales under each plan. Each is the mean of 20 worlds with its Monte Carlo standard error.
- **Freeze.** The generator, the geo-test designs and the estimands were frozen under the git tag `world-v1` before any estimator touched the full world. The tag is never moved. A change to any of them is a new world (`world-v2`), with the truth recomputed and every method run again; no result on the full world may come from an untagged generator.
- **Designs before data.** The three 2024 geo tests were drawn on the weeks before 2024 of a design world with no test running, by a written rule (`configs/experiments.yaml`), before world-v1 was simulated with them on.
- **Plans are run, not modelled.** Each method's 2025 plan is evaluated by running it in the generator with the same random numbers (`scripts/eval_plans.py`, `scripts/plan_truth.py`), so regret is measured, not estimated.

## Consequences

- Every score in `results/` compares an estimate with a truth that does not depend on any model's form.
- Problems found after the freeze stay in the results and are reported as limits, not fixed by changing the world: for example the spend changed in the TV test as the data show it falls 18% to 22% short of the true spend changed, and the T3 test was underpowered by design.
- Truth is costly: about 21 minutes for world-v1 with 6 workers, and a new truth for every Monte Carlo rep.
- The truth of a plan exists only for plans that were run. The browser app says so for any slider position other than the marked plans and shows no interpolated truth.
