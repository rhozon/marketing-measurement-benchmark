# Attribution A1 to A9 on hand-built journeys. Journeys are event rows
# (person_id, uf, t in days since the window start, event, channel), the schema
# of the journeys mart with time in days. Days run from 0 to 92 (Q4 2024).

skip_if_no_cmdstan <- function() {
  skip_if_not_installed("cmdstanr")
  skip_if_not_installed("brms")
  skip_if(is.na(cmdstanr::cmdstan_version(error_on_NA = FALSE)), "CmdStan not installed")
}

# One person per path; `paths` are character vectors of channels, a trailing
# "*" marks a click (else an impression). Converting paths start on day 1, one
# touch a day, and buy half a day after the last touch; the others end on day
# 91, inside the last 30 days of the window (the lookback of an open journey),
# so touches are about as old at the journey's end either way.
ev_paths <- function(paths, converted, uf = "SP", first_id = 1L) {
  rows <- lapply(seq_along(paths), function(i) {
    p <- paths[[i]]
    t0 <- if (converted[i]) 0 else 91 - length(p)
    click <- grepl("\\*$", p)
    out <- data.frame(person_id = first_id + i - 1L, uf = uf, t = t0 + seq_along(p),
                      event = ifelse(click, "click", "impression"), channel = sub("\\*$", "", p))
    if (converted[i]) {
      out <- rbind(out, data.frame(person_id = first_id + i - 1L, uf = uf, t = t0 + length(p) + 0.5,
                                   event = "purchase", channel = "direct"))
    }
    out
  })
  do.call(rbind, rows)
}

# Path cells as counts: `spec` is a list of list(path, conv, null).
ev_cells <- function(spec, uf = "SP") {
  out <- list(); id <- 1L
  for (s in spec) {
    p <- strsplit(s$path, " > ", fixed = TRUE)[[1]]
    n <- s$conv + s$null
    if (n == 0) next
    out[[length(out) + 1]] <- ev_paths(rep(list(p), n), rep(c(TRUE, FALSE), c(s$conv, s$null)), uf, id)
    id <- id + n
  }
  do.call(rbind, out)
}

credit <- function(est) stats::setNames(est$value, est$channel)

test_that("journeys split at purchases and keep 30 days of touches", {
  ev <- data.frame(
    person_id = 1L, uf = "SP",
    t = c(1, 5, 40, 41, 50, 85, 91),
    event = c("impression", "click", "impression", "purchase", "click", "impression", "visit"),
    channel = c("tv", "social", "tv", "direct", "search_brand", "video", "direct"))
  j <- journey_touches(ev, lookback_days = 30)
  expect_s3_class(j, "mix_touches")
  # journey 1 ends with the purchase on day 41: tv on day 40 only (days 1 and 5 are more than 30 days before)
  # journey 2 is open (window end 92): search_brand day 50 is before day 62, video day 85 is kept
  conv <- j[j$converted, ]
  expect_equal(conv$channel, "tv")
  expect_equal(conv$t_end, 41)
  open <- j[!j$converted, ]
  expect_equal(open$channel, "video")
  expect_equal(open$t_end, 92)
  expect_equal(length(unique(j$journey_id)), 2)
  # a person with visits only has one empty open journey
  j2 <- journey_touches(data.frame(person_id = 7L, uf = "RJ", t = 3, event = "visit", channel = "direct"))
  expect_equal(nrow(j2), 1)
  expect_true(is.na(j2$channel))
  expect_false(j2$converted)
})

test_that("re-anchored open journeys: seeded, within the horizon, the converters' end days", {
  set.seed(11)
  n_c <- 3000
  n_n <- 30000
  conv_t <- 0.5 + 91 * stats::rbeta(n_c, 2, 1)                 # purchases lean to December
  ev <- rbind(
    data.frame(person_id = 0:(n_c - 1), uf = "SP", t = conv_t, event = "purchase", channel = "direct"),
    data.frame(person_id = n_c + 0:(n_n - 1), uf = "SP", t = 50, event = "visit", channel = "direct"),
    # bought on day 60, visits later: the open journey starts after day 60
    data.frame(person_id = n_c + n_n + 0:99, uf = "RJ", t = 60, event = "purchase", channel = "direct"),
    data.frame(person_id = n_c + n_n + 0:99, uf = "RJ", t = 70, event = "visit", channel = "direct"),
    # bought after every other purchase day: no end day left, keeps the horizon
    data.frame(person_id = 99999L, uf = "RJ", t = 91.99, event = "purchase", channel = "direct"))
  e1 <- reanchor_ends(ev, seed = 5)
  expect_named(e1, c("person_id", "t_end"))
  expect_setequal(e1$person_id, unique(ev$person_id))          # one open journey per person
  expect_identical(reanchor_ends(ev, seed = 5), e1)             # seeded
  expect_false(identical(reanchor_ends(ev, seed = 6)$t_end, e1$t_end))
  # the same draws whatever the row order
  expect_identical(reanchor_ends(ev[rev(seq_len(nrow(ev))), ], seed = 5), e1)
  expect_true(all(e1$t_end <= JOURNEY_DAYS))
  expect_true(all(e1$t_end %in% c(ev$t[ev$event == "purchase"], JOURNEY_DAYS)))
  # people without a purchase follow the converters' end-day distribution
  ends <- ev$t[ev$event == "purchase"]
  free <- e1$t_end[e1$person_id %in% (n_c + 0:(n_n - 1))]
  qs <- c(0.1, 0.25, 0.5, 0.75, 0.9)
  expect_equal(stats::quantile(free, qs, names = FALSE), stats::quantile(ends, qs, names = FALSE), tolerance = 0.02)
  # after a purchase, the draw is truncated to later end days
  after <- e1$t_end[e1$person_id %in% (n_c + n_n + 0:99)]
  expect_true(all(after > 60))
  expect_equal(stats::median(after), stats::quantile(ends[ends > 60], 0.5, names = FALSE), tolerance = 0.03)
  expect_equal(e1$t_end[e1$person_id == 99999L], JOURNEY_DAYS)
  # journey_touches uses them for the open journeys only
  tch <- journey_touches(ev, reanchor_seed = 5)
  open <- tch[!tch$converted, ]
  expect_equal(open$t_end, e1$t_end[match(open$person_id, e1$person_id)])
  expect_equal(sort(tch$t_end[tch$converted]), sort(ends))
  expect_true(isTRUE(attr(tch, "reanchored")))
})

test_that("window-end and re-anchored open journeys give different A7 credit", {
  # 100 converters with search_generic, 50 with tv then search_generic, all buying on day 20;
  # 300 non-converters with search_generic on day 15 and tv on day 80 (the December peak)
  mk <- function(ids, t, event, channel) data.frame(person_id = ids, uf = "SP", t = t, event = event, channel = channel)
  a <- 1:100; b <- 101:150; n <- 151:450
  ev <- rbind(mk(a, 10, "click", "search_generic"), mk(a, 20, "purchase", "direct"),
              mk(b, 12, "impression", "tv"), mk(b, 14, "click", "search_generic"), mk(b, 20, "purchase", "direct"),
              mk(n, 15, "click", "search_generic"), mk(n, 80, "impression", "tv"))
  # window end (day 92): the open journeys keep tv only, a TV-only set that never converts
  win <- attr_shapley(journey_paths(journey_touches(ev, lookback_days = 30)), n_boot = 0)
  expect_equal(credit(win)[c("tv", "search_generic")], c(tv = 0, search_generic = 150))
  # re-anchored: the open journeys end on day 20 (the converters' only end day) and keep search_generic
  # v({sg}) = 400 x 0.25 + 50 x 0.25 = 112.5, v({tv}) = 0, v(all) = 150: tv 0.5 x 37.5, sg 0.5 x 112.5 + 0.5 x 150
  re <- attr_shapley(journey_paths(journey_touches(ev, lookback_days = 30, reanchor_seed = 1)), n_boot = 0)
  expect_equal(credit(re)[c("tv", "search_generic")], c(tv = 18.75, search_generic = 131.25))
  expect_equal(sum(credit(re)), sum(credit(win)))
})

test_that("test_last_click_toy", {
  ev <- ev_paths(list(c("tv", "social*", "search_brand*"),   # last click search_brand, first social
                      c("video", "affiliate*", "tv"),         # last click affiliate (tv was not clicked)
                      c("tv", "video"),                       # no click: unattributed
                      c("social*")),                          # does not convert
                 converted = c(TRUE, TRUE, TRUE, FALSE))
  last <- attr_rule(ev, "last", n_boot = 50)
  expect_named(last, c("method", "estimand", "channel", "test_id", "value", "lo", "hi", "note"))
  expect_equal(last$channel, ATTR_CHANNELS)
  expect_equal(unique(last$method), "A1")
  expect_equal(unique(last$estimand), "E5")
  expect_equal(credit(last)[["search_brand"]], 1)
  expect_equal(credit(last)[["affiliate"]], 1)
  expect_equal(sum(last$value), 2)
  expect_false(anyNA(last$value))
  expect_true(all(grepl("1 conversion.* without a click", last$note)))
  first <- attr_rule(ev, "first", n_boot = 50)
  expect_equal(credit(first)[["social"]], 1)
  expect_equal(credit(first)[["affiliate"]], 1)
  expect_equal(unique(first$method), "A2")
})

test_that("linear, time decay and position rules split each conversion over its runs", {
  # runs: tv (days 1-2, one run), social (day 3), search_brand (day 4); purchase day 4.5
  ev <- ev_paths(list(c("tv", "tv", "social", "search_brand*")), TRUE)
  lin <- credit(attr_rule(ev, "linear", n_boot = 20))
  expect_equal(lin[c("tv", "social", "search_brand")], c(tv = 1, social = 1, search_brand = 1) / 3)
  # time decay: a run counts at its last contact; ages 2.5, 1.5 and 0.5 days, half-life 7
  w <- 0.5^(c(2.5, 1.5, 0.5) / 7)
  dec <- credit(attr_rule(ev, "time_decay", half_life_days = 7, n_boot = 20))
  expect_equal(unname(dec[c("tv", "social", "search_brand")]), w / sum(w))
  pos <- credit(attr_rule(ev, "position", n_boot = 20))
  expect_equal(pos[c("tv", "social", "search_brand")], c(tv = 0.4, social = 0.2, search_brand = 0.4))
  expect_equal(unique(attr_rule(ev, "position", n_boot = 20)$method), "A5")
  # two runs share 50/50 and one run takes everything
  two <- credit(attr_rule(ev_paths(list(c("tv", "social")), TRUE), "position", n_boot = 20))
  expect_equal(two[c("tv", "social")], c(tv = 0.5, social = 0.5))
  expect_error(attr_rule(ev, "position", position = c(0.5, 0.2, 0.5)), "sum to 1")
})

test_that("test_markov_matches_hand_computed_removal_effect", {
  # Paths (conversions, nulls): tv > social (1, 1); tv (0, 1); social > search_brand (1, 1);
  # search_brand (2, 3). First-order chain from the 10 journeys:
  #   start: tv 3/10, social 2/10, search_brand 5/10
  #   tv: social 2/3, null 1/3
  #   social: conversion 1/4, null 1/4, search_brand 2/4
  #   search_brand: conversion 3/7, null 4/7
  # P(conversion) = 0.3 * 2/3 * P_social + 0.2 * P_social + 0.5 * 3/7 = 0.4, with
  # P_social = 1/4 + 1/2 * 3/7 = 13/28. Removing a channel sends its arrivals to null:
  #   tv out: 0.2 * 13/28 + 0.5 * 3/7 = 43/140, removal effect 1 - 43/56 = 13/56
  #   social out: 0.5 * 3/7 = 3/14, removal effect 1 - 15/28 = 13/28
  #   search_brand out: P_social = 1/4, 0.3 * 2/3 * 1/4 + 0.2 * 1/4 = 0.1, removal effect 3/4
  ev <- ev_cells(list(list(path = "tv > social", conv = 1, null = 1),
                      list(path = "tv", conv = 0, null = 1),
                      list(path = "social > search_brand", conv = 1, null = 1),
                      list(path = "search_brand", conv = 2, null = 3)))
  est <- attr_markov(ev, n_boot = 5, seed = 3)
  re <- attr(est, "removal_effects")
  expect_equal(re[["tv"]], 13 / 56, tolerance = 0.02)
  expect_equal(re[["social"]], 13 / 28, tolerance = 0.02)
  expect_equal(re[["search_brand"]], 3 / 4, tolerance = 0.02)
  # credit: removal effects scaled to the 4 conversions
  hand <- 4 * c(13 / 56, 13 / 28, 3 / 4) / sum(c(13 / 56, 13 / 28, 3 / 4))
  expect_equal(unname(credit(est)[c("tv", "social", "search_brand")]), hand, tolerance = 0.03)
  expect_equal(sum(est$value), 4, tolerance = 1e-9)
  expect_equal(unique(est$method), "A6")
  # the same answer from the path cells
  cells <- journey_paths(journey_touches(ev))
  expect_equal(sort(cells$path), sort(c("tv > social", "tv", "social > search_brand", "search_brand")))
  expect_equal(sum(cells$total_conversions), 4)
  expect_equal(credit(attr_markov(cells, n_boot = 5, seed = 3)), credit(est))
  # ChannelAttribution's simulated removal effects agree with the exact ones within simulation noise
  sim <- attr(attr_markov(ev, n_boot = 0, seed = 3, engine = "simulation"), "removal_effects")
  expect_equal(unname(sim[c("tv", "social", "search_brand")]), c(13 / 56, 13 / 28, 3 / 4), tolerance = 0.05)
})

test_that("the exact Markov engine reproduces the hand removal effects to rounding", {
  ev <- ev_cells(list(list(path = "tv > social", conv = 1, null = 1),
                      list(path = "tv", conv = 0, null = 1),
                      list(path = "social > search_brand", conv = 1, null = 1),
                      list(path = "search_brand", conv = 2, null = 3)))
  est <- attr_markov(ev, n_boot = 0, engine = "exact")
  re <- attr(est, "removal_effects")
  expect_equal(unname(re[c("tv", "social", "search_brand")]), c(13 / 56, 13 / 28, 3 / 4), tolerance = 1e-10)
  # deterministic: no seed enters the point estimate
  expect_identical(attr_markov(ev, n_boot = 0, seed = 1)$value, attr_markov(ev, n_boot = 0, seed = 99)$value)
  # without a bootstrap the interval is NA, never a made-up width
  expect_true(all(is.na(est$lo[est$value > 0])))
})

test_that("test_shapley_efficiency", {
  # Two channels by hand. Rates: tv 2/100, social 4/100, both 5/50. v(S) is the
  # conversions if each journey converted at the rate of its channels inside S:
  # v(tv) = 100 * .02 + 50 * .02 = 3, v(social) = 100 * .04 + 50 * .04 = 6,
  # v(both) = 11. Shapley: tv (3 + (11 - 6)) / 2 = 4, social (6 + (11 - 3)) / 2 = 7.
  cells <- tibble::tibble(path = c("tv", "social", "tv > social", "social > tv"),
                          total_conversions = c(2, 4, 3, 2), total_null = c(98, 96, 27, 18))
  est <- attr_shapley(cells, n_boot = 20)
  expect_equal(credit(est)[["tv"]], 4)
  expect_equal(credit(est)[["social"]], 7)
  expect_equal(unique(est$method), "A7")
  # seven channels, random paths: credits sum to the conversions of journeys with a touch
  set.seed(9)
  paths <- replicate(300, paste(sample(ATTR_CHANNELS, sample(1:5, 1)), collapse = " > "))
  conv <- stats::rbinom(300, 3, 0.3)
  rand <- tibble::tibble(path = paths, total_conversions = conv, total_null = stats::rpois(300, 20))
  est7 <- attr_shapley(rand, n_boot = 20)
  expect_equal(sum(est7$value), sum(conv), tolerance = 1e-9)
  expect_true(all(est7$lo <= est7$value + 1e-9 & est7$value <= est7$hi + 1e-9))
  # from journeys: the conversion without a touch is left out
  ev <- rbind(ev_paths(list(c("tv", "social*"), c("social"), c("tv")), c(TRUE, TRUE, FALSE)),
              data.frame(person_id = 99L, uf = "SP", t = 10, event = "purchase", channel = "direct"))
  expect_equal(sum(attr_shapley(ev, n_boot = 5)$value), 2, tolerance = 1e-9)
})

test_that("a coalition with no journeys takes the best rate among its subsets", {
  # Observed: tv 1/100, social 10/100, tv + social + video 6/20. Never observed:
  # video (rate 0, the empty set's), tv + video (0.01), social + video (0.1) and
  # tv + social (0.1). v(S) = 100 r(tv & S) + 100 r(social & S) + 20 r({tv, social, video} & S):
  # v(tv) 1.2, v(social) 12, v(video) 0, v(tv, social) 13, v(tv, video) 1.2,
  # v(social, video) 12, v(all) 17. Shapley (weights 1/3, 1/6, 1/6, 1/3):
  # video (17 - 13) / 3 = 4/3; tv 1.2/3 + 1/6 + 1.2/6 + 5/3 = 73/30; social 397/30.
  # Rate 0 for the unobserved coalitions would give video 49/30 instead.
  cells <- tibble::tibble(path = c("tv", "social", "tv > social > video"),
                          total_conversions = c(1, 10, 6), total_null = c(99, 90, 14))
  est <- attr_shapley(cells, n_boot = 5)
  expect_equal(credit(est)[["video"]], 4 / 3)
  expect_equal(credit(est)[["tv"]], 73 / 30)
  expect_equal(credit(est)[["social"]], 397 / 30)
})

# 600 journeys over four channels: video, retarget and search_generic never appear in a path.
absent_toy <- function() {
  set.seed(5)
  n <- 600
  pool <- c("tv", "social", "search_brand", "affiliate")
  paths <- lapply(seq_len(n), function(i) sample(pool, sample(1:3, 1), replace = TRUE))
  has_brand <- vapply(paths, function(p) "search_brand" %in% p, logical(1))
  converted <- stats::runif(n) < ifelse(has_brand, 0.25, 0.08)
  ev <- ev_paths(paths, converted)
  ev$uf <- rep(c("SP", "RJ", "MG"), length.out = nrow(ev))[match(ev$person_id, unique(ev$person_id))]
  journey_touches(ev)
}

# An absent channel has credit 0 with a note, never NaN.
expect_absent_zero <- function(est) {
  expect_equal(est$channel, ATTR_CHANNELS)
  expect_false(anyNA(est$value))
  expect_true(all(is.finite(est$value)))
  for (ch in c("video", "retarget", "search_generic")) {
    expect_identical(est$value[est$channel == ch], 0)
    expect_match(est$note[est$channel == ch], "absent from every path")
  }
  expect_true(est$value[est$channel == "search_brand"] > 0)
}

test_that("test_channel_absent_gets_zero_credit", {
  j <- absent_toy()
  expect_absent_zero(attr_markov(j, n_boot = 5))
  expect_absent_zero(attr_shapley(j, n_boot = 5))
})

test_that("a channel absent from every path gets zero credit in the conversion model", {
  skip_if_no_cmdstan()
  expect_absent_zero(attr_conversion(absent_toy(), ratio = 3, chains = 2, iter = 400, draws = 100, seed = 2))
})

test_that("the conversion model reports its calibration slope and removal credit", {
  skip_if_no_cmdstan()
  set.seed(11)
  n <- 800
  paths <- lapply(seq_len(n), function(i) sample(c("tv", "search_brand", "social"), sample(0:3, 1), replace = TRUE))
  lift <- vapply(paths, function(p) 0.05 + 0.25 * ("search_brand" %in% p), numeric(1))
  converted <- stats::runif(n) < lift
  keep <- lengths(paths) > 0
  ev <- ev_paths(paths[keep], converted[keep])
  est <- attr_conversion(ev, ratio = 3, chains = 2, iter = 400, draws = 100, seed = 4)
  cal <- attr(est, "calibration")
  expect_true(is.finite(cal$slope))
  expect_true(cal$slope_lo < cal$slope_hi)
  fit <- attr(est, "fit")
  expect_true(fit$n_fit > 0 && fit$runtime_s > 0)
  # search_brand drives conversion: the largest removal credit
  expect_equal(est$channel[which.max(est$value)], "search_brand")
  expect_true(all(est$lo <= est$value & est$value <= est$hi))
  expect_equal(unique(est$method), "A8")
})

test_that("ghost holdout lift compares served and held-out person-weeks", {
  # Week 1 is days 6 to 12 (Mondays: day -1 is 2024-09-30). 2000 served and
  # 2000 held-out people; 10% and 5% buy that week, so 100 extra purchases.
  served <- data.frame(person_id = 1:2000, uf = "SP", t = 7, event = "impression", channel = "retarget")
  held <- data.frame(person_id = 2001:4000, uf = "SP", t = 7.2, event = "ghost", channel = "retarget")
  buy <- data.frame(person_id = c(1:200, 2001:2100), uf = "SP", t = 9, event = "purchase", channel = "direct")
  late <- data.frame(person_id = 2101:2150, uf = "SP", t = 20, event = "purchase", channel = "direct")  # week 3
  ev <- rbind(served, held, buy, late)
  est <- attr_ghost(ev)
  expect_equal(est$channel, "retarget")
  expect_equal(est$method, "A9")
  expect_equal(est$value, 100)
  expect_true(est$lo < 100 && est$hi > 100)
  expect_equal(attr_ghost(ev, scale = 2)$value, 200)
  expect_match(est$note, "2000 served")
})

# The world's tracking inputs (configs/world.yaml): untracked_mult by channel and the schedule.
WORLD_MULT <- c(tv = 1.30, video = 1.20, social = 1.15, retarget = 1.00, search_generic = 0.75,
                search_brand = 0.80, affiliate = 0.80)
WORLD_TRACKING <- list(start = 0.25, end = 0.55, rise_from = "2022-01-03", rise_to = "2024-12-30")

# Oracle journeys of n people: each has one row per channel (clicks for search and affiliate,
# impressions otherwise), a ghost row, two visits and a purchase, on days spread over the window.
full_toy <- function(n = 20000, seed = 7) {
  set.seed(seed)
  media <- data.frame(person_id = rep(0:(n - 1), each = 7), channel = rep(ATTR_CHANNELS, n),
                      event = rep(c("impression", "impression", "impression", "impression", "click", "click", "click"), n))
  site <- data.frame(person_id = rep(0:(n - 1), each = 4), channel = rep(c("retarget", "direct", "direct", "search_brand"), n),
                     event = rep(c("ghost", "visit", "visit", "purchase"), n))
  ev <- rbind(media, site)
  ev$uf <- "SP"
  ev$t <- stats::runif(nrow(ev), 0, 92)
  ev[order(ev$person_id, ev$t), c("person_id", "uf", "t", "event", "channel")]
}

test_that("signal arms: oracle and observed pass through", {
  full <- full_toy(200)
  obs <- full[full$person_id %% 2 == 0, ]
  expect_identical(signal_arm(full, obs, "none"), full)
  expect_identical(signal_arm(full, obs, "observed"), obs)
  expect_error(signal_arm(full, NULL, "heavy"), "untracked_mult")
})

test_that("the heavy arm follows the world's loss rule and keeps the channel gradient", {
  full <- full_toy()
  heavy <- signal_arm(full, NULL, "heavy", loss = 0.70, seed = 3, untracked_mult = WORLD_MULT, tracking = WORLD_TRACKING)
  # the estimators see a subset of the oracle rows; by default the target is the
  # untracked share of purchases, the quantity of the world's schedule; the row share is reported
  expect_true(all(c("person_id", "t", "event", "channel") %in% names(heavy)))
  expect_lte(nrow(heavy), nrow(full))
  expect_identical(attr(heavy, "target"), "purchases")
  kept_p <- sum(heavy$event == "purchase") / sum(full$event == "purchase")
  expect_equal(1 - kept_p, 0.70, tolerance = 1e-3)
  expect_equal(attr(heavy, "untracked_purchases"), 1 - kept_p)
  expect_equal(attr(heavy, "untracked_rows"), 1 - nrow(heavy) / nrow(full))
  expect_identical(attr(heavy, "scale"), attr(heavy, "scale_purchases"))
  # target = "rows" puts 70% of the journey rows untracked instead
  by_rows <- signal_arm(full, NULL, "heavy", loss = 0.70, seed = 3, untracked_mult = WORLD_MULT,
                        tracking = WORLD_TRACKING, target = "rows")
  expect_equal(1 - nrow(by_rows) / nrow(full), 0.70, tolerance = 1e-3)
  expect_identical(attr(by_rows, "scale"), attr(heavy, "scale_rows"))
  # TV, video and social lose a larger share of their touches than search
  lost <- vapply(ATTR_CHANNELS, function(ch) {
    is_m <- function(d) d$channel == ch & d$event %in% c("impression", "click")
    1 - sum(is_m(heavy)) / sum(is_m(full))
  }, numeric(1))
  expect_gt(min(lost[c("tv", "video", "social")]), max(lost[c("search_generic", "search_brand")]))
  expect_gt(lost[["tv"]], lost[["social"]])
  expect_equal(lost, attr(heavy, "untracked_by_channel")[ATTR_CHANNELS], tolerance = 1e-12)
  # the schedule is scaled, not reshaped: s_heavy = scale x the world's schedule; tv at
  # mult 1.30 loses about min(scale x 0.54 x 1.30, 1) of its touches (schedule 0.535 to 0.55 in Q4 2024)
  sc <- attr(heavy, "scale")
  expect_gt(sc, 1)
  # purchases carry multiplier 1, so the purchase target is the scale 0.70 / s; when TV
  # impressions dominate the rows (as in the world), the rows then lose more than 70%, and a
  # 70% row target would leave fewer purchases untracked
  expect_equal(sc, 0.70 / 0.545, tolerance = 0.02)
  tv_more <- full[rep(which(full$channel == "tv" & full$event == "impression"), 5), ]
  tv_heavy <- signal_arm(rbind(full, tv_more), NULL, "heavy", loss = 0.70, seed = 3,
                         untracked_mult = WORLD_MULT, tracking = WORLD_TRACKING)
  expect_equal(attr(tv_heavy, "untracked_purchases"), 0.70, tolerance = 1e-3)
  expect_gt(attr(tv_heavy, "untracked_rows"), 0.75)
  expect_lt(attr(tv_heavy, "scale_rows"), attr(tv_heavy, "scale"))
  expect_equal(lost[["tv"]], min(sc * 0.545 * 1.30, 1), tolerance = 0.02)
  expect_equal(lost[["search_generic"]], min(sc * 0.545 * 0.75, 1), tolerance = 0.02)
  # site rows use multiplier 1
  vis <- 1 - sum(heavy$event == "visit") / sum(full$event == "visit")
  expect_equal(vis, min(sc * 0.545, 1), tolerance = 0.02)
  # a person-level consent: seeded, reproducible, another seed gives other people
  again <- signal_arm(full, NULL, "heavy", loss = 0.70, seed = 3, untracked_mult = WORLD_MULT, tracking = WORLD_TRACKING)
  expect_identical(again$person_id, heavy$person_id)
  other <- signal_arm(full, NULL, "heavy", loss = 0.70, seed = 4, untracked_mult = WORLD_MULT, tracking = WORLD_TRACKING)
  expect_false(identical(other$person_id, heavy$person_id))
})

test_that("the pre-check flags a per-channel mismatch that the total hides", {
  n <- 1e5
  measures <- tibble::tibble(channel = c("social", "search_brand", "all"), measure = c("clicks", "clicks", "visits"),
                             s = c(1000, 1000, 5000), s2 = c(1100, 1100, 6000))
  expected <- tibble::tibble(channel = c("social", "search_brand", "all"), measure = c("clicks", "clicks", "visits"),
                             expected = c(1500, 500, 5010))
  chk <- attr_precheck(measures, expected, n_people = n)
  expect_equal(sum(chk$journeys[chk$channel != "all"]), sum(chk$expected[chk$channel != "all"]))
  expect_equal(chk$pass, c(FALSE, FALSE, TRUE))
  expect_true(all(abs(chk$z[1:2]) > 4))
  expect_equal(chk$se[1], sqrt(n * (1100 - 1000^2 / n) / (n - 1)))
})

test_that("journey measures sum per-person totals over the full weeks", {
  f <- tempfile(fileext = ".parquet")
  ts <- as.POSIXct(c("2024-10-03 10:00:00", "2024-10-08 10:00:00", "2024-10-08 11:00:00", "2024-10-09 09:00:00",
                     "2024-10-09 09:30:00", "2024-12-30 01:00:00"), tz = "UTC")
  arrow::write_parquet(data.frame(person_id = c(1L, 1L, 1L, 2L, 2L, 2L), uf = "SP", ts = ts,
                                  event = c("impression", "impression", "click", "visit", "purchase", "impression"),
                                  channel = c("tv", "tv", "social", "direct", "direct", "tv"),
                                  value = c(2, 3, 1, 1, 650, 1), tracked = TRUE), f)
  m <- journey_measures(f, from = "2024-10-07", to = "2024-12-30")
  tv <- m[m$channel == "tv" & m$measure == "impressions", ]
  expect_equal(c(tv$s, tv$s2), c(3, 9))            # day 2024-10-03 and the week of 12-30 are outside
  expect_equal(m$s[m$channel == "social" & m$measure == "clicks"], 1)
  expect_equal(m$s[m$channel == "all" & m$measure == "purchases"], 1)
  expect_equal(m$s[m$channel == "all" & m$measure == "visits"], 1)
})

test_that("scores compare credit shares and Spearman rank with E5", {
  truth <- tibble::tibble(channel = ATTR_CHANNELS, value = c(10, 20, 30, 40, 0, 0, 0) + 1)
  est <- tibble::tibble(method = "A1", estimand = "E5", channel = ATTR_CHANNELS, test_id = NA_character_,
                        value = c(1, 2, 3, 4, 0, 0, 0) * 3, lo = NA_real_, hi = NA_real_, note = "")
  sc <- attr_score(est, truth)
  ch <- sc$channels
  expect_equal(ch$share, c(1, 2, 3, 4, 0, 0, 0) / 10)
  expect_equal(ch$truth_share, truth$value / sum(truth$value))
  expect_equal(ch$level, ch$share * sum(truth$value))
  s <- sc$summary
  expect_equal(s$mae_share, mean(abs(ch$share - ch$truth_share)))
  expect_equal(s$spearman, stats::cor(est$value, truth$value, method = "spearman"))
  # a method with no credit at all has no shares and no rank, without warnings
  zero <- est; zero$value <- 0; zero$method <- "A6"
  expect_silent(sz <- attr_score(rbind(est, zero), truth))
  expect_true(is.na(sz$summary$spearman[sz$summary$method == "A6"]))
  expect_equal(nrow(sz$summary), 2)
})

test_that("scores refuse a truth with a channel twice", {
  est <- tibble::tibble(method = "A1", estimand = "E5", channel = ATTR_CHANNELS, test_id = NA_character_,
                        value = 1, lo = NA_real_, hi = NA_real_, note = "")
  truth <- tibble::tibble(channel = c(ATTR_CHANNELS, "tv"), value = seq_len(8))
  expect_error(attr_score(est, truth), "more than once")
})

test_that("expected journey totals: tv takes its neighbours' mean GRP, the rest scale by sampled people", {
  weeks <- as.Date(c("2024-10-07", "2024-10-14"))
  panel <- expand.grid(week = weeks, uf = c("AA", "BB", "CC"), stringsAsFactors = FALSE)
  for (v in c("impr_video", "clicks_video", "impr_social", "clicks_social", "impr_retarget", "clicks_retarget",
              "impr_search_generic", "clicks_search_generic", "impr_search_brand", "clicks_search_brand",
              "clicks_affiliate", "platform_conv_affiliate", "visits", "orders")) panel[[v]] <- 1000
  panel$grp_tv <- c(100, 0, 40, 40, 200, 0)          # AA 100 then 0, BB 40 and 40, CC 200 then 0
  sample <- c(AA = 10, BB = 20, CC = 30)
  pop <- data.frame(uf = c("AA", "BB", "CC"), pop = c(100, 400, 300))
  adjacency <- data.frame(uf = c("AA", "BB", "CC"), neighbors = c("BB CC", "AA", ""))   # CC has no neighbour
  e <- journey_expected(panel, sample, pop, adjacency, "2024-10-07", "2024-10-21", tv_audience = 0.5,
                        tv_spillover = 0.2, holdout_share = 0.1)
  get <- function(ch, m) e$expected[e$channel == ch & e$measure == m]
  # effective GRP: AA 100 + 0.2 x (40 + 200) / 2 = 124, then 0.2 x (40 + 0) / 2 = 4;
  # BB 40 + 0.2 x 100 = 60, then 40; CC 200, then 0
  expect_equal(get("tv", "impressions"), 0.5 * (10 * 128 + 20 * 100 + 30 * 200) / 100)
  # two weeks of 1,000 in each UF, scaled by the sampled share of its people: 1/10, 1/20 and 1/10
  expect_equal(get("video", "impressions"), 2 * 1000 * (0.1 + 0.05 + 0.1))
  # a week outside [from, to) does not count
  one <- journey_expected(panel, sample, pop, adjacency, "2024-10-07", "2024-10-14", 0.5, 0.2, 0.1)
  expect_equal(one$expected[one$channel == "video" & one$measure == "clicks"], 250)
})
