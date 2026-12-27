# Geo-test design on pre-period data: UF
# groups, the seeded stratified draw, placebo null SD, power and MDE.

# 20 UFs on a 4 x 5 grid, 104 weekly rows from 2022-01-03 (the pre-period),
# sizes from 1 to 10 mi a week, a shared season and independent noise.
design_toy_panel <- function(n_row = 4, n_col = 5) {
  with_seed(17, {
    ufs <- sprintf("U%02d", seq_len(n_row * n_col))
    weeks <- seq(as.Date("2022-01-03"), by = 7, length.out = 104)
    season <- 1 + 0.2 * sin(2 * pi * seq_along(weeks) / 52)
    size <- sample(exp(seq(log(1e6), log(1e7), length.out = length(ufs))))
    rows <- lapply(seq_along(ufs), function(u) {
      s <- size[u] * season * exp(0.03 * stats::rnorm(length(weeks)))
      data.frame(uf = ufs[u], week = weeks, sales = s, spend_tv = 0.012 * size[u] * season,
                 spend_social = 0.006 * size[u] * season, internet_share = 0.70 + 0.25 * (u %% 5) / 5)
    })
    tibble::as_tibble(do.call(rbind, rows))
  })
}

# Rook adjacency on the grid: each UF borders the cells above, below, left and right.
toy_adjacency <- function(n_row = 4, n_col = 5) {
  ufs <- sprintf("U%02d", seq_len(n_row * n_col))
  nb <- lapply(seq_along(ufs), function(i) {
    r <- (i - 1) %/% n_col
    c <- (i - 1) %% n_col
    cand <- rbind(c(r - 1, c), c(r + 1, c), c(r, c - 1), c(r, c + 1))
    ok <- cand[, 1] >= 0 & cand[, 1] < n_row & cand[, 2] >= 0 & cand[, 2] < n_col
    ufs[cand[ok, 1] * n_col + cand[ok, 2] + 1]
  })
  stats::setNames(nb, ufs)
}

test_that("test_design_excludes_neighbors_of_tv_treat", {
  p <- design_toy_panel()
  adj <- toy_adjacency()
  rule <- geo_rule(p, k = 2, adjacency = adj, min_donors = 5)
  d <- geo_design(p, "tv", n_treat = 2, weeks = 4, start = "2024-03-04", rule = rule, n_sim = 3)
  spill <- setdiff(unique(unlist(adj[d$treat])), d$treat)
  expect_length(d$treat, 2)
  expect_length(intersect(d$treat, d$control), 0)
  expect_length(intersect(spill, d$control), 0)
  expect_setequal(d$buffer, spill)
  expect_setequal(union(union(d$treat, d$control), d$buffer), unique(p$uf))
  # every placebo of the null SD keeps its own treated UFs' neighbours out of its controls
  for (i in seq_len(nrow(d$placebos))) {
    nb <- setdiff(unique(unlist(adj[d$placebos$treat[[i]]])), d$placebos$treat[[i]])
    expect_length(intersect(nb, d$placebos$control[[i]]), 0)
  }
  # tv spills over to adjacent UFs, so a tv design without the adjacency is refused
  expect_error(geo_design(p, "tv", n_treat = 2, weeks = 4, start = "2024-03-04", n_sim = 3), "adjacen")
})

test_that("test_power_monotone_in_lift_and_weeks", {
  expect_true(all(diff(geo_power(1, seq(0, 6, by = 0.5))) > 0))
  expect_equal(geo_power(1, 0), 0.10)
  expect_equal(geo_power(2.5, geo_mde(2.5)), 0.80, tolerance = 1e-3)
  expect_gt(geo_mde(1, alpha = 0.05), geo_mde(1))
  p <- design_toy_panel()
  rule <- geo_rule(p, k = 2)
  sd4 <- geo_null_sd(p, "social", n_treat = 3, weeks = 4, n_sim = 40, rule = rule)
  sd10 <- geo_null_sd(p, "social", n_treat = 3, weeks = 10, n_sim = 40, rule = rule)
  lift <- 2 * sd4
  expect_gt(geo_power(sd10, lift), geo_power(sd4, lift))
})

test_that("test_design_uses_pre_period_only", {
  p <- design_toy_panel()
  late <- p[p$week == max(p$week), ]
  late$week <- as.Date("2024-01-01")
  p2 <- rbind(p, late)
  expect_error(geo_groups(p2, 2), "pre-period")
  expect_error(geo_rule(p2, k = 2), "pre-period")
  expect_error(geo_null_sd(p2, "social", n_treat = 3, weeks = 4, n_sim = 2), "pre-period")
  expect_error(geo_design(p2, "social", n_treat = 3, weeks = 4, start = "2024-03-04", n_sim = 2), "pre-period")
})

test_that("test_draw_is_seeded_and_stratified", {
  p <- design_toy_panel()
  big <- names(sort(tapply(p$sales, p$uf, sum), decreasing = TRUE))[1]
  rule <- geo_rule(p, k = 3, max_share = 0.09, exclude = "U01")
  expect_false(big %in% rule$pool)
  expect_false("U01" %in% rule$pool)
  draws <- lapply(1:20, function(i) geo_draw(rule, 4, stream = paste0("t", i)))
  expect_identical(geo_draw(rule, 4, stream = "t1"), draws[[1]])
  for (d in draws) {
    expect_true(all(d$treat %in% rule$pool))
    expect_setequal(unique(rule$strata[d$treat]), unique(rule$strata[rule$pool]))
    expect_false("U01" %in% d$control)
    expect_true(big %in% d$control)
  }
  expect_gt(length(unique(lapply(draws, `[[`, "treat"))), 1)
})

test_that("test_placebo_window_keeps_weeks_to_black_friday", {
  # the calendar around T3: Black Friday, the 15 Nov holiday of both years and
  # the 20 Nov holiday that exists only from 2024 (configs/calendar.yaml)
  events <- tibble::tibble(
    date = as.Date(c("2023-11-15", "2023-11-24", "2024-11-15", "2024-11-20", "2024-11-29")),
    event = c("holiday", "black_friday", "holiday", "holiday", "black_friday"))
  p <- design_toy_panel()
  rule <- geo_rule(p, k = 2)
  # 6 weeks from 2024-10-07: last week 2024-11-11, two weeks before Black Friday week (2024-11-25)
  d <- geo_design(p, "social", n_treat = 2, weeks = 6, start = "2024-10-07", rule = rule, n_sim = 3,
                  events = events)
  bf_week_2023 <- as.Date("2023-11-20")
  expect_equal(d$placebo_start, bf_week_2023 - 7 * 2 - 7 * 5)
  expect_true(all(d$placebos$end == bf_week_2023 - 7 * 2))
  expect_true(all(d$placebos$start == d$placebo_start))
  # no event within the window plus one week, in either year: the 364-day shift stays
  w <- placebo_window(as.Date("2024-06-17"), 4, events)
  expect_equal(w$start, as.Date("2024-06-17") - 364)
  expect_equal(placebo_window(as.Date("2024-10-07"), 6)$start, as.Date("2024-10-07") - 364)
})

test_that("test_rs_out_of_both_arms_after_the_2024_floods", {
  p <- design_toy_panel()
  p$uf[p$uf == "U07"] <- "RS"
  rule <- geo_rule(p, k = 2)
  # a window that follows May to August 2024 (T3's) and one that overlaps it
  for (start in c("2024-10-07", "2024-04-15")) {
    d <- geo_design(p, "social", n_treat = 3, weeks = 6, start = start, rule = rule, n_sim = 5)
    expect_false("RS" %in% c(d$treat, d$control))
    expect_true("RS" %in% d$exclude)
    for (i in seq_len(nrow(d$placebos))) {
      expect_false("RS" %in% c(d$placebos$treat[[i]], d$placebos$control[[i]]))
    }
  }
  # a test that ends before May 2024 (T1's window) keeps RS
  d1 <- geo_design(p, "social", n_treat = 3, weeks = 6, start = "2024-03-04", rule = rule, n_sim = 5)
  expect_true("RS" %in% c(d1$treat, d1$control))
})

test_that("test_prob_interval_excludes_naive_value", {
  # the 90% interval excludes the true value with probability alpha
  expect_equal(geo_prob_excludes(2, value = 0), 0.10, tolerance = 1e-12)
  expect_equal(geo_prob_excludes(1, value = 3, alpha = 0.05),
               1 - (stats::pnorm(3 + 1.959964) - stats::pnorm(3 - 1.959964)), tolerance = 1e-6)
  expect_gt(geo_prob_excludes(9, value = 200), 1 - 1e-12)
  expect_equal(geo_prob_excludes(2, value = 5), geo_prob_excludes(2, value = -5))
})

test_that("test_placebo_iroas_na_when_spend_too_small", {
  pl <- tibble::tibble(gap = c(-5000, 3000, 100), sales = 1e6, spend_tv = c(2000, 1500, 999))
  expect_equal(placebo_iroas(pl, "tv"), c(2.5, -2, NA))
  # at +50% half the spend changes: R$ 1,000 and R$ 750, the second too small
  expect_equal(placebo_iroas(pl[1:2, ], "tv", scale = 1.5), c(-5, NA))
  expect_equal(geo_null_sd(design_toy_panel(), "tv", 3, 4, placebos = pl), stats::sd(c(2.5, -2)))
})

test_that("treated UFs are allocated to strata by the written rule", {
  # the rule scripts/mc_worlds.py applies too: one per stratum when n >= 3, then to the stratum
  # furthest below its proportional share (ties: the larger stratum, then the lower group)
  expect_equal(allocate_strata(c("1" = 9, "2" = 9, "3" = 8), 6), c("1" = 2, "2" = 2, "3" = 2))
  expect_equal(allocate_strata(c("1" = 9, "2" = 9, "3" = 7), 10), c("1" = 4, "2" = 3, "3" = 3))
  expect_error(allocate_strata(c("1" = 2, "2" = 1), 4), "more than")
})
