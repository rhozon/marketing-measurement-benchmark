# Monte Carlo runtime

The quick run of Step 5 measured scenario a with 5 reps and 2 Bayesian reps on the laptop the study runs on (Intel Core 7 150U, 10 cores and 12 threads, 31.7 GB RAM, shared with other work). This page projects the full run from those timings, under the time rule of spec section 5, which the pilot's timings had triggered: the Bayesian MMM runs 10 reps on scenarios a, b, e and f only, and the fast methods run 100 reps on all six scenarios. The projection fired the stop rule; the study then cut the run to fit 12 hours ("Proposed cuts" and the decisions after it), and the last section measures the full run as it ran.

Commands of the quick run, on 2026-12-20:

```
python -X utf8 -m scripts.mc_worlds --scenario a --reps 5 --journey-people 200000 --out $MIX_DATA/mc
cd r && Rscript mc.R --scenario a --reps 5 --bayes-reps 2 --resume --out $MIX_DATA/mc/quick
```

## Measured

**Worlds** (`scripts/mc_worlds.py`, one rep at a time, 200,000 journey people): 51.1 s a rep on average (38.6 to 59.8 s).

| stage | mean (s) | min | max |
|---|---|---|---|
| draw the geo tests (design rule, drawn again per rep) | 0.12 | 0.11 | 0.12 |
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

No fit came near the divergence limit (at most 1 in 8,000 draws). These are the margins the main pipeline found on world-v1 (M5 rhat 1.013 and bulk ESS 402, M6 rhat 1.017 and bulk ESS 343), where the fits were kept with their flags. Under the Monte Carlo rule a failed fit stays out of bias and coverage, so with these settings M5 and M6 would have no bias or coverage at all, and two planned comparisons could not be made: M6 against M5 coverage, and M6 on brand search.

## Projection of the full run

Serial hours, each rep's methods one after another, at scenario a's timings. Scenarios b and e have scenario a's 27 UFs and 209 weeks. Scenario f has 5 UFs and 104 weeks (9% of the UF-weeks), so a's timing is an upper bound there. Its geo tests also wait on a decision (below).

| part | a | b | c | d | e | f | total |
|---|---|---|---|---|---|---|---|
| worlds, 100 reps (51.1 s) | 1.4 | 1.4 | 1.4 | 1.4 | 1.4 | to decide | 7.1 |
| fast methods, 100 reps (40.4 s) | 1.1 | 1.1 | 1.1 | 1.1 | 1.1 | to decide | 5.6 |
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

Each cut needs a decision; none was applied. Hours are serial, at scenario a's timings, for the Bayesian part. The fast part (A1, A6, A7, A9, G1, G3, G4 and M1 on 100 reps of scenarios a to e) adds about 4 h on the clock, which leaves about 8 h for the fits.

| cut | Bayesian work | serial h |
|---|---|---|
| M5 and M6 only (M4 is the baseline without controls), both shape sets, 5 reps of a | 10 fits | 7.1 |
| M5 and M6 only, one shape set (the ranked best, no loo stacking: departs from the stacking rule), 10 reps of a | 20 fits | 7.1 |
| M4, M5 and M6, both sets, 4 reps of a | 12 fits | 7.5 |
| M5 and M6 only, both sets, 10 reps of a, 2 fits at once (8 of 12 threads; speed-up not measured, about 1.6 times assumed) | 20 fits | 14.2 (about 9 on the clock) |

Fewer draws do not help: with 2,000 draws a chain the minimum bulk ESS is already at the 400 limit, so 1,000 draws would fail on ESS every time.

Whatever the cut, M5 and M6 fail the rule by small margins. A decision is needed on that too:

- **(a) Keep the rule.** Report M5 and M6 as failed in every rep, with their diagnostics. Then the M6 against M5 and the M6 brand-search comparisons have no numbers.
- **(b) Two tables.** Keep the rule for the main table, and add a flagged table that scores the failed fits too, as the main pipeline kept its flagged fits.
- **(c) More draws.** Use 4,000 draws a chain for M5 and M6, about 60% more time. That should lift bulk ESS above 400, but it may not bring rhat under 1.01: in the main pipeline, 1000 warmup did not.
- **(d) A looser rule for the Monte Carlo.** For example rhat 1.05 and bulk ESS 100.

The decisions: run M5 and M6 only, both sets, one fit at a time beside the fast part, until the 12 h mark (a variant of the first cut); report two tables, option (b); give f no geo tests; keep the fast part's priority, with a cut to an equal rep count, never below 50, if it would pass the mark.

## What the full run leaves out

- **O1 to O5 regret per rep.** Each rep's truth plan (E6) is an SLSQP over the generator: 524.6 s for world-v1's 20 reps (results/truth/world-v1/manifest.json). The plans O2 to O5 also need each rep's Bayesian posteriors and optimizers. The projection leaves no room for them, so regret stays on world-v1 only (results/budget), as the study design allows.
- **Classification error per rep.** The marts of every rep use the oracle campaign mapping: the oracle arm. The Monte Carlo measures estimator error; classification error is measured on world-v1, whose careful mart equals the oracle mapping on world-v1's campaigns only.
- **Methods beyond the page set.** A2 to A5, A8, G2, G5, G6, M2 and M3 keep their world-v1 results. A8 alone took 1,218 s on world-v1's observed arm in its first run.
- **Scenario f's geo tests.** It has 5 UFs (SP, MG, PR, PE, PA). The geo-test design rule needs a pool of UFs other than SP to treat 6 of them and keep 8 controls in T1, and 10 treated UFs in T2 and T3. So f has no geo tests (`scripts/mc_worlds.py`, `NO_GEO_TESTS`), so it has no G1, G3, G4 or M6 rows and no E4 truth.

## Disk

A rep takes about 63 MB until `r/mc.R` has checkpointed every method it runs: marts 50 MB, world 13 MB. Then its journeys and marts are deleted and about 1 MB stays: the observed panel, the truth, the design and the checkpoints. A batch of reps is refused when it would take `$MIX_DATA/mc` past 5 GB (counted at 0.1 GB a rep), so worlds are written in batches of about 20 reps ahead of `r/mc.R`. The Bayesian reps keep their marts until their fits are done: 40 of them take about 2.5 GB of the 5.

## Full run

The full run started on 2026-12-20 at 10:25:08 (`$MIX_DATA/mc/streams/start_epoch.txt`), so the 12 h mark was 22:25:08. It ended at 22:19:41. Two streams ran side by side, both from `r/mc_streams.R`, each calling `r/mc.R`. Each keeps its state in `$MIX_DATA/mc/streams/<stream>.json` and its log in `$MIX_DATA/mc/logs/stream_<stream>.log`.

```
cd r && Rscript mc_streams.R fast  --start-epoch 1797773108 --workers 5
cd r && Rscript mc_streams.R bayes --start-epoch 1797773108
cd r && Rscript mc.R --scenario <s> --reps <n> --bayes-reps 10 --score-only    # results/mc/<s>.json
```

### Fast stream

The fast stream ran A1, A6, A7, A9, G1, G3, G4 and M1 (no geo methods in f) with 5 R workers. The workers wrote the worlds themselves. 5 workers leave 7 of the 12 threads for the 4 chains of the Bayesian stream.

| scenario | reps scored | reps run by the stream | seconds | s a rep | ended |
|---|---|---|---|---|---|
| a | 100 | 95 (5 from the quick run) | 6,473 | 68.1 | 12:13:05 |
| b | 100 | 100 | 8,876 | 88.8 | 14:42:45 |
| c | 100 | 100 | 8,431 | 84.3 | 17:05:08 |
| d | 92 | 100 | 8,029 | 80.3 | 19:20:48 |
| e | 92 | 100 | 8,423 | 84.2 | 21:41:12 |
| f | 92 | 82 (reps 0 to 9 by a side job, 1,522 s) | 2,308 | 28.1 | 22:19:41 |

The laptop throttles under sustained load (15 W). Scenario a ran 44 s a rep for its first 30 minutes, then 82 to 89 s a rep beside a Bayesian fit. The last 20 reps of each scenario ran faster than the rest (68 to 73 s a rep), as workers went idle. So the first cut check, after a, projected from its last 30 reps and came out short.

The stream was restarted twice at a scenario boundary. Each time the child had run for about 15 s, and no checkpoint was lost because the stream resumes from the checkpoints. The first restart, after b, made the check run after every scenario. The second, after c, made it project from each scenario's whole rate.

After e, its rate (80.0 s a rep) projected f's remaining reps at 0.8 h against 0.7 h left. So the stream cut the fast reps to 92, above the floor of 50, and f ran reps 0 to 91. By the study's rule, a to c keep their 100 reps and d to f are scored on an equal 92. d and e ran 100 reps; their reps 92 to 99 are left out of the tables.

### Bayesian stream

The Bayesian stream ran M5 and M6 only, both shape sets stacked by loo, one fit at a time with 4 chains.

Reuse: the quick run's M5 and M6 checkpoints of a reps 0 and 1 were reused. Their settings match the stream's: warmup 1000, 2,000 draws, pre-warmup 150, 2 shape sets, 4 chains, and the seeds 51000 + 10r and 61000 + 10r. `git diff d37dfe5 -- r/mc.R` changes no seed, spec, chain count or time limit; it only stores the seed in the checkpoint. M4 keeps its 2 quick-run reps, labelled indicative in `results/mc/a.json`.

Beside the fast stream a fit ran about 2.9 times slower than alone. M5 of a rep 2 took 6,928 s against 2,423 s in the quick run, because 4 chains and 5 fast workers shared a power-limited CPU at about 0.7 of a core each. So f's M5 reps were moved ahead of a reps 3 and 4, and the last f reps were then skipped once running them would leave no room for a rep 3's pair. The rule applied was "start only if the fits can end before the mark", judged from the rolling mean of the last 3 fit times. While the fast stream ran, those were this run's fits beside it. After it, they would have been fits run alone.

| item | started | projected (s) | wall (s) | M5 (s) | M6 (s) | failure rule |
|---|---|---|---|---|---|---|
| a reps 0, 1 | quick run | | | 2,423, 2,419 | 2,690, 2,690 | all 4 fail (rhat 1.011 to 1.020, bulk ESS 397 to 399) |
| a rep 2 | 10:25:12 | 5,201 | 14,854 | 6,928 | 7,822 | both fail (rhat 1.0134 and 1.0120) |
| f rep 0 | 14:34:02 | 932 | 908 | 736 | | passes |
| f rep 1 | 14:49:11 | 908 | 1,915 | 1,748 | | passes |
| f rep 2 | 15:21:06 | 1,411 | 947 | 789 | | passes |
| f rep 3 | 15:39:52 | 1,256 | 917 | 767 | | passes |
| f rep 4 | 15:55:09 | 1,259 | 1,645 | 1,491 | | passes |
| f rep 5 | 16:22:34 | 1,169 | 821 | 639 | | passes |
| f rep 6 | 16:36:15 | 1,127 | 1,579 | 1,424 | | passes |
| f rep 7 | 17:02:34 | 1,348 | 2,849 | 2,719 | | fails (rhat 1.086, bulk ESS 34) |
| f reps 8, 9 | skipped 17:50:03: rep 8 then a rep 3 would have ended 84 s past the mark | | | | | |
| a rep 3 | 17:50:03 | 14,839 | 14,105 | 6,843 | 7,070 | both pass |
| a rep 4, b | stopped 21:45:08: no pair could end before the mark (14,523 s projected, 2,399 s left) | | | | | |

The first projection (5,201 s) used the quick run's times, run alone; the stream had no fit of its own yet. The outside time of a rep (world written again, cleanup) was 130 to 182 s for f.

The order changed twice while the stream ran, both times at a rep boundary and with no fit stopped. Each time the driver was held on a zero-byte marker in place of the next rep's marts, stopped while it waited with no child process, and started again with the amended order: at 14:33 and at 15:39. Each restart kept the items of the state file. A test before the run showed that stopping a driver mid-fit would stop its fit too, which is why the marker was used.

**f's worlds.** A side job wrote f reps 0 to 9 ahead of the fast stream (`mc.R --scenario f --reps 10 --bayes-reps 0 --generate --resume`, 1,522 s). So when the Bayesian stream reached them, their fast checkpoints existed and their marts had been deleted. The Bayesian stream wrote each world again from its seed (31120000 + r) before the fit, and the fast stream skipped those reps because all its methods were checkpointed. Identity check:

- The six files that survive the cleanup (design.yaml, truth.json, world/campaigns.parquet, controls.parquet, panel.parquet and world.json) hash the same (SHA-256) before and after the rewrite in all 8 fitted reps: 48 of 48 files.
- f rep 0's rewritten journeys.parquet, hashed during its fit, matches a third write of the same rep into a scratch folder after the run.

### Rep counts and Monte Carlo standard errors

| scenario | fast methods | M4 | M5 | M6 |
|---|---|---|---|---|
| a | 100 | 2 (indicative, 0 failed) | 4 (3 failed) | 4 (3 failed) |
| b | 100 | | | |
| c | 100 | | | |
| d | 92 | | | |
| e | 92 | | | |
| f | 92 (no G1, G3, G4) | | 8 (1 failed) | no geo tests |

The fast methods have no failed rep. With 92 to 100 reps, their coverage MCSE is at most 0.052 (at coverage near 0.5) and about 0.022 at 0.95. Each row of `perf` has its own `mcse_bias` and `mcse_coverage`.

The Bayesian rows are thin. In the main table (spec rule), M5 and M6 on a rest on 1 rep each (rep 3), so they have no MCSE: both are NA below 2 reps. f's M5 rests on 7 reps, with a coverage MCSE up to 0.19.

The flagged table scores every fit. It has 4 reps for M5 and M6 on a (coverage MCSE up to 0.25), 2 for M4 (up to 0.35) and 8 for f's M5 (up to 0.18). Read from it:

- **M6 against M5 coverage:** equal on every channel and estimand except search_brand (M6 0 of 4, M5 1 of 4) and tv's E1 total (M6 2 of 4, M5 1 of 4). At an MCSE of 0.22 to 0.25, 4 reps cannot tell the two apart.
- **M6 on search_brand:** it misses in 4 of 4 reps on E1 short13, E1 total, E2 and E4 iROAS, every time above the truth. For example, E1 short13 runs 6.9 to 15.2 against a truth of 0.31 to 0.32.

Three of a's four M5 and M6 fits failed the rule, by the margins of the quick run. a rep 3 passed both. f's one failure (rep 7) is not marginal: rhat 1.086 and bulk ESS 34 in the set that holds all the stacking weight.

These Bayesian fits predate the change that made a seeded fit repeat its draws by running Pathfinder's initial-value paths on one thread and reading each path's draws by its path id; a rerun of these reps would not draw the same values.

### Clock, memory and disk

- **Clock.** The Bayesian stream ended at 21:45:08 and the fast stream at 22:19:41, 11.91 h after the start. No fit was stopped.
- **Memory.** Free physical memory went as low as 1.3 GB beside the other work on the laptop, while free commit stayed above 15 GB. A world generation peaks near 0.9 GB and each R worker holds about 0.8 GB.
- **Disk.** After the run, `$MIX_DATA/mc` holds 509 MB: the cleanup removed each rep's journeys and marts once its methods were checkpointed.
