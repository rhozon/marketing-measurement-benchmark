# Monte Carlo runtime (Task 12)

The quick run of Step 5 measured scenario a with 5 reps and 2 Bayesian reps on the laptop the study runs on (Intel Core 7 150U, 10 cores and 12 threads, 31.7 GB RAM, shared with other work). This page projects the full run from those timings, under the time rule of spec section 5 that fired in Task 3: the Bayesian MMM runs 10 reps on scenarios a, b, e and f only, and the fast methods run 100 reps on all six scenarios.

Commands of the quick run, on 2026-12-20:

```
python -X utf8 -m scripts.mc_worlds --scenario a --reps 5 --journey-people 200000 --out $MIX_DATA/mc
cd r && Rscript mc.R --scenario a --reps 5 --bayes-reps 2 --resume --out $MIX_DATA/mc/quick
```

## Measured

**Worlds** (`scripts/mc_worlds.py`, one rep at a time, 200,000 journey people): 51.1 s a rep on average (38.6 to 59.8 s).

| stage | mean (s) | min | max |
|---|---|---|---|
| draw the geo tests (Task 5 rule, R18) | 0.12 | 0.11 | 0.12 |
| simulate the world with journeys | 5.69 | 5.32 | 6.30 |
| write the world | 1.15 | 1.06 | 1.36 |
| raw platform, ERP and analytics files | 9.25 | 8.57 | 9.58 |
| marts (dbt build into DuckDB) | 23.13 | 9.64 | 32.71 |
| truth E1, E2, E4 and E5 | 11.74 | 10.65 | 13.02 |

The marts stage ran beside R test suites for reps 0, 3 and 4. Alone it took 9.6 and 13.1 s (reps 2 and 1), so 51 s a rep is an upper bound. Drawing T3 took 31 to 111 tries: its buffer of neighbours of the treated UFs has to leave 8 controls.

**Fast methods** (`r/mc.R`, one rep at a time): 40.4 s a rep, counting the marts read.

| method | mean (s) | max (s) |
|---|---|---|
| A1 last click | 0.02 | 0.04 |
| A6 Markov | 1.05 | 1.16 |
| A7 Shapley | 0.16 | 0.19 |
| A9 ghost ads | 0.11 | 0.14 |
| journeys shared by A1 to A9 | 0.89 | |
| G1 difference in differences, 3 tests | 0.04 | 0.08 |
| G3 synthetic control, 3 tests | 24.84 | 28.69 |
| G4 augmented synthetic control, 3 tests | 12.97 | 13.86 |
| M1 log-log regression | 0.06 | 0.10 |

**Bayesian MMM** (4 chains at once, 2000 draws a chain, 2 shape sets stacked by loo):

| fit | seconds | set 1 | set 2 | failed | rhat max | bulk ESS min | divergences | Pareto k > 0.7 |
|---|---|---|---|---|---|---|---|---|
| M4 rep 0 | 1,712 | 795 | 740 | no | 1.0099 | 847 | 0 / 0 | 10 / 12 |
| M4 rep 1 | 1,613 | 715 | 727 | no | 1.0067 | 855 | 0 / 0 | 9 / 8 |
| M5 rep 0 | 2,423 | 1,170 | 1,184 | yes | 1.0112 | 399 | 0 / 1 | 3 / 4 |
| M5 rep 1 | 2,419 | 1,170 | 1,162 | yes | 1.0197 | 397 | 0 / 0 | 4 / 6 |
| M6 rep 0 | 2,690 | 1,224 | 1,399 | yes | 1.0140 | 439 | 1 / 1 | 6 / 6 |
| M6 rep 1 | 2,690 | 1,286 | 1,312 | yes | 1.0151 | 422 | 0 / 0 | 4 / 4 |

Seconds count the whole fit: shape ranking, both sets and the estimates. Divergences and Pareto k counts are per set (Pareto k over 0.7 counts observations in each set's loo).

M4 passed the failure rule in both reps. M5 and M6 failed it in both, 4 of 4 fits, every time by a small margin:

- M5 rep 0: set 1 has bulk ESS 398.6, set 2 has rhat 1.0112.
- M5 rep 1: set 1 has rhat 1.0197, set 2 has rhat 1.0133 and bulk ESS 397.4.
- M6 rep 0: rhat 1.0140 and 1.0114.
- M6 rep 1: rhat 1.0141 and 1.0151.

No fit came near the divergence limit (at most 1 in 8,000 draws). These are the margins Task 11 found on world-v1 (M5 rhat 1.013 and bulk ESS 402, M6 rhat 1.017 and bulk ESS 343), where ruling R74 kept the fits with their flags. Under the Monte Carlo rule (Review Focus 3) a failed fit stays out of bias and coverage, so with these settings M5 and M6 would have no bias or coverage at all, and the comparisons of R67 and R82 could not be made.

## Projection of the full run

Serial hours, each rep's methods one after another, at scenario a's timings. Scenarios b and e have scenario a's 27 UFs and 209 weeks. Scenario f has 5 UFs and 104 weeks (9% of the UF-weeks), so a's timing is an upper bound there. Its geo tests also wait on a ruling (below).

| part | a | b | c | d | e | f | total |
|---|---|---|---|---|---|---|---|
| worlds, 100 reps (51.1 s) | 1.4 | 1.4 | 1.4 | 1.4 | 1.4 | ruling | 7.1 |
| fast methods, 100 reps (40.4 s) | 1.1 | 1.1 | 1.1 | 1.1 | 1.1 | ruling | 5.6 |
| M4, 10 reps (1,663 s) | 4.6 | 4.6 | | | 4.6 | 4.6 or less | 18.5 |
| M5, 10 reps (2,421 s) | 6.7 | 6.7 | | | 6.7 | 6.7 or less | 26.9 |
| M6, 10 reps (2,690 s) | 7.5 | 7.5 | | | 7.5 | no tests | 22.4 |
| **total** | 21.4 | 21.4 | 2.5 | 2.5 | 21.4 | 11.3 or less | **80.5** |

Running parts side by side shortens this, but not enough. If 3 world jobs and 4 R workers (`--workers 4`) scaled fully, the worlds would take about 2.4 h and the fast methods about 1.4 h, so the fast part needs at least 4 h on the clock. That scaling is not measured: in a 2-worker smoke run beside the test suites, G3 took 54 to 61 s a rep instead of 25. A Bayesian fit runs 4 chains, so the 12 threads hold at most 3 fits at once. Even if 3 fits at once ran 3 times as fast (not measured, and the laptop is shared), the Bayesian part alone would take 67.8 / 3 = 22.6 h.

## Stop rule

Both conditions of the stop rule hold, so the full run did not start.

1. **Time.** The projection is 80.5 serial hours, 67.8 of them Bayesian fits, against a 12 h cap. With every part run side by side it is still over 22 h.
2. **Failures.** M5 failed 2 of 2 fits and M6 failed 2 of 2 (more than half of each method). M4 failed none.

## Proposed cuts

Each cut needs a ruling; none was applied. Hours are serial, at scenario a's timings, for the Bayesian part. The fast part (A1, A6, A7, A9, G1, G3, G4 and M1 on 100 reps of scenarios a to e) adds about 4 h on the clock, which leaves about 8 h for the fits.

| cut | Bayesian work | serial h |
|---|---|---|
| M5 and M6 only (M4 is the baseline without controls), both shape sets, 5 reps of a | 10 fits | 7.1 |
| M5 and M6 only, one shape set (the ranked best, no loo stacking: departs from R19), 10 reps of a | 20 fits | 7.1 |
| M4, M5 and M6, both sets, 4 reps of a | 12 fits | 7.5 |
| M5 and M6 only, both sets, 10 reps of a, 2 fits at once (8 of 12 threads; speed-up not measured, about 1.6 times assumed) | 20 fits | 14.2 (about 9 on the clock) |

Fewer draws do not help: with 2,000 draws a chain the minimum bulk ESS is already at the 400 limit, so 1,000 draws would fail on ESS every time.

Whatever the cut, M5 and M6 fail the rule by small margins. A ruling is needed on that too:

- **(a) Keep the rule.** Report M5 and M6 as failed in every rep, with their diagnostics. Then R67 and R82 have no numbers.
- **(b) Two tables.** Keep the rule for the main table, and add a flagged table that scores the failed fits too, as Task 11 kept its flagged fits under R74.
- **(c) More draws.** Use 4,000 draws a chain for M5 and M6, about 60% more time. That should lift bulk ESS above 400, but it may not bring rhat under 1.01: in Task 11, 1000 warmup did not.
- **(d) A looser rule for the Monte Carlo.** For example rhat 1.05 and bulk ESS 100.

## What the full run leaves out

- **O1 to O5 regret per rep.** Each rep's truth plan (E6) is an SLSQP over the generator: 524.6 s for world-v1's 20 reps in Task 6 (results/truth/world-v1/manifest.json). The plans O2 to O5 also need each rep's Bayesian posteriors and optimizers. The projection leaves no room for them, so regret stays on world-v1 only (results/budget), as ruling R83 allows.
- **Methods beyond the page set.** A2 to A5, A8, G2, G5, G6, M2 and M3 keep their world-v1 results. A8 alone took 1,218 s on world-v1's observed arm in its first run (Task 9).
- **Scenario f.** It has 5 UFs (SP, MG, PR, PE, PA). The Task 5 rule needs a pool of UFs other than SP to treat 6 of them and keep 8 controls in T1, and 10 treated UFs in T2 and T3. So `scripts/mc_worlds.py` refuses to draw f's tests until a ruling says what they are. Without geo tests, f has no G1, G3 or G4 rows and no M6 priors.

## Disk

A rep takes about 63 MB until `r/mc.R` has checkpointed every method it runs: marts 50 MB, world 13 MB. Then its journeys and marts are deleted (ruling R8) and about 1 MB stays: the observed panel, the truth, the design and the checkpoints. A batch of reps is refused when it would take `$MIX_DATA/mc` past 5 GB (counted at 0.1 GB a rep), so worlds are written in batches of about 20 reps ahead of `r/mc.R`. The Bayesian reps keep their marts until their fits are done: 40 of them take about 2.5 GB of the 5.
