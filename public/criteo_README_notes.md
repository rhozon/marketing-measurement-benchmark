# Notes on the real display data

The company, channels, spend and customers of this benchmark are simulated, with IBGE anchors
real. The dataset described here is real and stands apart from the simulated world. It serves three
checks on real traffic: a calibrated conversion propensity, credit within one display channel, and
the effect of a clean-room threshold on real counts.

## Source and licence

- Data: Criteo Attribution Modeling for Bidding Dataset (Diemert, Meynet, Galland and Lefortier 2017,
  "Attribution Modeling Increases Efficiency of Bidding in Display Advertising", AdKDD and TargetAd
  Workshop, KDD 2017, arXiv:1707.06409), the copy at
  `https://huggingface.co/datasets/criteo/criteo-attribution-dataset`, revision
  `904188a63cbad78bee43cd26ff5ee4ac77903986` (download, sizes and checksums in `SOURCES.md`).
- Licence: CC BY-NC-SA 4.0. The file stays in `$MIX_DATA/criteo/`. No row of it is in this repo, not
  even in the tests: their fixture is built by code with the documented columns and the quirks
  below. Only aggregates are published, in `results/criteo/`, each file with the source, revision,
  licence and citation, under the same licence terms.
- Code: `r/mixfit/R/criteo.R` and `r/mixfit/R/criteo_fields.R` (tests in
  `r/mixfit/tests/testthat/test-criteo.R`), run by `r/criteo.R` and `r/criteo_fields.R` outside the
  targets pipeline. duckdb reads the file in place under a 4 GB memory limit.

## The README against the file

Published counts come from the file, not from its README. The two differ by almost ten times on
conversions.

| | README | file |
|---|---|---|
| impressions | 16.5M | 16,468,027 rows |
| conversions | 45K | 435,810 conversion ids on 806,196 rows; 438,730 journeys |
| campaigns | 700 | 675 |
| days | 30 | impressions over 30.9 days, conversions up to day 60.9 |
| users | not given | 6,142,256 |
| clicks | not given | 5,947,563 |

## What the file shows that the README does not say

- No unclicked impression converts: every one of the 806,196 rows with `conversion = 1` has
  `click = 1`. A conversion model over all impressions would mostly predict the click.
- `click_pos` and `click_nb` are -1 unless `conversion = 1`. They describe the clicks of a
  conversion's journey, so they exist only with an outcome.
- `cpo` is set on every row, not only on attributed conversions: all 16,468,027 rows, the 15,661,831
  rows without a conversion included (`fields.json`).
- `attribution` is 1 only on converting rows: the advertiser gave that conversion to the network
  that served the ads. 236,331 of the 435,810 conversion ids (54.2%) have it.
- A `conversion_id` can appear under more than one user (2,910 ids). A journey is therefore the pair
  (`conversion_id`, `uid`): 438,730 journeys. `attribution` is constant within a journey; 1,484 ids
  carry both values across their users, which reads as ids reused by different conversions.
- `time_since_last_click` is the time since the user's previous click on the same campaign: it
  equals that gap on 2,740,377 of the 2,741,876 clicks (99.95%) whose previous click is in the file.
  It is -1 on 2,639,792 of the 3,205,687 first clicks of a user on a campaign; the other 565,895
  show a gap to an earlier click that is not in the file (`fields.json`). On every converting journey click after the first
  (367,466 rows) it equals the gap to the journey's previous click, so it is read from the past.
- `cost` and `cpo` are transformed by the publisher, not real prices, and the data are sub-sampled.

## How each check reads the file

**Propensity.** P(conversion | click) on the 5,947,563 clicked rows. Features: `cat1`
to `cat9` hashed into 2^18 buckets, log(1 + time since the last click) with a flag for -1, and
log(cost). Never features: `click_pos`, `click_nb`, `conversion_timestamp`, `conversion_id`,
`attribution`, `cpo`, `campaign`, `uid` (a test fails if one gets in). Before use, both numeric
features pass a leak check: the time since the last click is read from the past (above) and matches
the time to the conversion on 26 of the 561,805 converting clicks where it is set; alone, it ranks
clicks with AUC 0.603 and the cost with AUC 0.653. Both are kept. That the cost is set at the
auction, before the click, comes from the publisher's description of the field; the file cannot test it, so
the check on the cost rests on its AUC alone. Campaigns are split 60/20/20
(seeded) into fit, recalibration and test parts, so the test measures the model on campaigns it
never saw. Ridge
logistic regression (glmnet), penalty chosen on deviance over five campaign folds, fitted on all
3,140,986 clicks of the 405 fit campaigns; the penalty (0.099) lies inside the path of 30 values.
Results in `propensity.json`. On the 135 test campaigns (1,571,485 clicks, 13.7% converting) the
AUC is 0.796, with a 95% bootstrap interval over test campaigns of 0.753 to 0.834. The raw
predictions are too flat: calibration slope 1.33 (1.07 to 1.51), intercept 0.14 (-0.06 to 0.30). A
logistic recalibration fitted on the 135 recalibration campaigns (intercept 0.43, slope 1.25) brings
the slope to 1.06 (0.85 to 1.20); the intercept stays at 0.17 (-0.02 to 0.31), because the parts
convert at different rates (fit 14.9%, recalibration 9.9%, test 13.7%) and the campaign is not a
feature. The reliability table shows the rest: after recalibration the lowest tenth of predictions
reads 3.0% against 3.1% observed, the highest tenth 47.3% against 52.4%. 13.4% of the test users
also click in fit campaigns. The run peaked at 5.7 GB of memory.

**Credit within display.** Last click against position-based credit (40/20/40: first
and last click 0.4 each, the middle clicks share 0.2; two clicks 50/50; one click takes all), on
complete journeys only: as many rows as `click_nb`, positions 0 to `click_nb` - 1 present once each.
362,504 of the 438,730 journeys are complete; 76,226 (17.4%) are left out. Of the complete ones,
260,774 have one click and 101,730 have two or more, and none of those 101,730 spans more than one
campaign. So on this file the credit rule cannot move a conversion between campaigns: the two rules
differ only in which click, and how old a click, takes the credit. Last click gives 28.1% of the
credit to the last of several clicks; position-based gives 12.8% to it, 12.8% to the first and 2.6%
to the middle ones (single clicks keep 71.9% under both). By age of the click before the conversion,
last click gives 43.0% to clicks under 1 hour old and 20.9% to clicks over 7 days old;
position-based gives 38.4% and 24.9%. The advertiser's own attribution gave 54.2% of the
conversion ids to this network (53.9% of complete journeys); the data are sub-sampled, so the share
describes this sample, not the network's traffic. Results in `credit.json`.

**Privacy.** The released figure is conversions (journeys) per campaign. A campaign
with fewer than 50 converting users is suppressed (k counts people); the others get Laplace noise of
scale 1/epsilon, sensitivity 1 per count, rounded and floored at 0, 200 seeded draws per epsilon.
k = 50 suppresses 156 of the 675 campaigns, 5,028 converting users and 5,594 of the 438,730
conversions (1.3%). Over the kept campaigns, the rank correlation with the raw counts is 1 at
epsilon Inf, 0.99987 at epsilon 1 (5% and 95% of the draws: 0.99984 and 0.99990) and 0.9926 at
epsilon 0.1 (0.9909 and 0.9943); the raw top 20 stays the released top 20 in every draw; the
median absolute relative error is 0.14% at epsilon 1 (0.10% to 0.19%) and 2.5% at epsilon 0.1 (2.1%
to 2.8%). Sensitivity 1 assumes one conversion per user and campaign; a converting user has up to
2.03 conversions on average in one campaign (1.15 averaged over campaigns), so protecting a user
rather than a conversion would need a smaller epsilon per count. The k threshold is applied to true
counts and is not itself differentially private. Results in `privacy.json`.

## Limits

- One display network: the data serve no cross-channel attribution.
- Sub-sampled and anonymised by the publisher; costs are transformed. Shares and rates describe this
  sample.
- The category fields are undisclosed; the model treats them as opaque codes.
