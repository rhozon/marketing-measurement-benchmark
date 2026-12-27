geo_toy_panel <- function() {
  weeks <- seq(as.Date("2024-01-01"), by = 7, length.out = 30)
  ufs <- c("AA", "BB", "CC", "DD", "RS")
  tibble::tibble(uf = rep(ufs, each = length(weeks)), week = rep(weeks, length(ufs)),
                 sales = 100 + seq_along(ufs)[rep(seq_along(ufs), each = length(weeks))])
}

test_that("test_excluded_uf_is_not_a_donor", {
  test <- list(test_id = "t", channel = "social", ufs = c("AA", "BB"), start = "2024-06-03",
               end = "2024-07-08", scale = 0, exclude_donors = "RS")
  g <- geo_series(geo_toy_panel(), test)
  expect_setequal(unique(g$long$geo), c("treated", "CC", "DD"))
  test$exclude_donors <- NULL
  expect_setequal(unique(geo_series(geo_toy_panel(), test)$long$geo), c("treated", "CC", "DD", "RS"))
  test$exclude_donors <- "AA"
  expect_error(geo_series(geo_toy_panel(), test), "excluded")
})

# 12 UFs, 60 weeks from 2023-01-02, sizes 500 to 2,000 a week in a seeded order, one shared
# season and 0.4% independent noise. The test switches a channel off in U01 to U03 for the last
# 8 weeks and takes `lift` R$ in all from their sales in those weeks, in equal parts, so E4 (the
# higher-spend arm minus the lower-spend arm) is `lift`. With scale > 1 the treated UFs are the
# higher-spend arm and gain `lift`. lift = 0 is a world with no effect.
geo_lift_toy <- function(lift = 1000, seed = 31, scale = 0, noise = 0.004) {
  with_seed(seed, {
    ufs <- sprintf("U%02d", 1:12)
    weeks <- seq(as.Date("2023-01-02"), by = 7, length.out = 60)
    t <- seq_along(weeks)
    season <- 1 + 0.15 * sin(2 * pi * t / 52) + 0.05 * cos(2 * pi * t / 13)
    size <- sample(seq(500, 2000, length.out = length(ufs)))
    sales <- unlist(lapply(size, function(s) s * season * (1 + noise * stats::rnorm(length(t)))))
    p <- tibble::tibble(uf = rep(ufs, each = length(t)), week = rep(weeks, length(ufs)), sales = sales)
    cell <- p$uf %in% ufs[1:3] & p$week >= weeks[53]
    p$sales[cell] <- p$sales[cell] + (if (scale > 1) 1 else -1) * lift / sum(cell)
    list(panel = p, test = list(test_id = "toy", channel = "tv", ufs = ufs[1:3], start = weeks[53],
                                end = weeks[60], scale = scale, exclude_donors = character()))
  })
}

geo_estimators <- function() {
  list(G1 = geo_did, G2 = geo_tbr, G3 = geo_sc, G4 = geo_asc, G5 = geo_sdid, G6 = geo_causalimpact)
}

test_that("test_each_estimator_recovers_an_additive_lift_of_1000", {
  toy <- geo_lift_toy(1000)
  estimators <- geo_estimators()
  for (m in names(estimators)) {
    est <- estimators[[m]](toy$panel, toy$test)
    expect_s3_class(est, "tbl_df")
    expect_named(est, c("method", "estimand", "channel", "test_id", "value", "lo", "hi", "note"))
    expect_identical(est$method, m)
    expect_identical(est$estimand, "E4")
    expect_lt(abs(est$value / 1000 - 1), 0.15, label = paste(m, "relative error"))
    expect_true(is.finite(est$lo) && is.finite(est$hi) && est$lo <= est$value && est$value <= est$hi,
                label = paste(m, "interval"))
  }
})

test_that("test_asc_does_not_depend_on_collation", {
  # augsynth orders outcome rows with the session's collation and treatment flags with C's;
  # the toy's donors (U01...) sort before "treated" in C and after it in most other locales
  toy <- geo_lift_toy(1000)
  in_c <- geo_asc(toy$panel, toy$test)$value
  old <- Sys.getlocale("LC_COLLATE")
  on.exit(Sys.setlocale("LC_COLLATE", old), add = TRUE)
  other <- c("English_United States.utf8", "Portuguese_Brazil.utf8", "en_US.UTF-8", "pt_BR.UTF-8")
  found <- FALSE
  for (loc in other) {
    if (nzchar(suppressWarnings(Sys.setlocale("LC_COLLATE", loc))) && sort(c("U01", "treated"))[1] == "treated") {
      found <- TRUE
      break
    }
  }
  skip_if_not(found, "no locale that sorts lower case before upper case")
  expect_equal(geo_asc(toy$panel, toy$test)$value, in_c, tolerance = 1e-6)
})

test_that("test_lift_sign_follows_E4_for_a_spend_increase", {
  # T2-like: +50% spend, the treated UFs are the higher-spend arm and gain the lift
  toy <- geo_lift_toy(1000, scale = 1.5)
  for (m in c("G1", "G2")) {
    expect_lt(abs(geo_estimators()[[m]](toy$panel, toy$test)$value / 1000 - 1), 0.15, label = m)
  }
})

test_that("test_stochastic_estimators_are_seeded", {
  toy <- geo_lift_toy(1000)
  expect_identical(geo_sdid(toy$panel, toy$test), geo_sdid(toy$panel, toy$test))
  expect_identical(geo_causalimpact(toy$panel, toy$test), geo_causalimpact(toy$panel, toy$test))
})

test_that("test_conformal_covers_on_null", {
  covers <- vapply(1:10, function(s) {
    toy <- geo_lift_toy(0, seed = 100 + s)
    ci <- geo_conformal(toy$panel, toy$test)
    expect_length(ci, 2)
    expect_true(all(is.finite(ci)) && ci[1] < ci[2])
    ci[1] <= 0 && 0 <= ci[2]
  }, logical(1))
  expect_gte(sum(covers), 9)
  # with the lift, the interval holds 1,000 and leaves out 0
  toy <- geo_lift_toy(1000)
  ci <- geo_conformal(toy$panel, toy$test)
  expect_true(ci[1] <= 1000 && 1000 <= ci[2])
  expect_gt(ci[1], 0)
  # the smallest permutation p-value is 1 / weeks: fewer than 20 weeks cannot reject at 5%
  short <- toy$panel[toy$panel$week >= as.Date("2023-10-16"), ]   # 19 weeks, 11 before the test
  expect_error(geo_conformal(short, toy$test), "at least 20 weeks")
})

# 12 UFs on a 3 x 4 grid (rook adjacency), U06 and U07 treated: tv off for the last 8 weeks takes
# 5% of their sales, and the spillover takes 2% from each of their six neighbours (U02, U03, U05,
# U08, U10, U11), which the design buffers. U01, U04, U09 and U12 are the clean controls.
spill_toy <- function(seed = 7) {
  toy <- geo_lift_toy(0, seed = seed)
  p <- toy$panel
  post <- p$week >= toy$test$start
  base <- p$sales
  p$sales[post & p$uf %in% c("U06", "U07")] <- 0.95 * base[post & p$uf %in% c("U06", "U07")]
  nb <- c("U02", "U03", "U05", "U08", "U10", "U11")
  p$sales[post & p$uf %in% nb] <- 0.98 * base[post & p$uf %in% nb]
  test <- list(test_id = "spill", channel = "tv", ufs = c("U06", "U07"), start = toy$test$start,
               end = toy$test$end, scale = 0, exclude = character(), buffer = nb, exclude_donors = nb,
               controls = c("U01", "U04", "U09", "U12"))
  # E4 counts the treated UFs only: their sales lost to the switch-off
  list(panel = p, test = test, truth = sum((base - p$sales)[p$uf %in% test$ufs]))
}

test_that("test_spillover_biases_neighbor_control_down", {
  toy <- spill_toy()
  open <- geo_unbuffered(toy$test)
  expect_setequal(open$controls, c("U01", "U04", "U09", "U12", toy$test$buffer))
  expect_length(unlist(open$exclude_donors), 0)
  expect_setequal(unique(geo_series(toy$panel, open)$long$geo), c("treated", open$controls))
  for (f in list(geo_did, geo_tbr)) {
    with_buffer <- f(toy$panel, toy$test)$value
    without <- f(toy$panel, open)$value
    expect_lt(abs(with_buffer / toy$truth - 1), 0.15)
    # neighbours in the controls lose sales too, so the counterfactual and the lift come out low
    expect_lt(without, 0.9 * toy$truth)
    expect_lt(without, with_buffer)
  }
})

test_that("test_unbuffered_keeps_exclusions_out", {
  test <- list(test_id = "t", ufs = "AA", buffer = c("BB", "CC"), exclude = "RS",
               exclude_donors = c("BB", "CC", "RS"), controls = "DD")
  open <- geo_unbuffered(test)
  expect_identical(unlist(open$exclude_donors), "RS")
  expect_setequal(open$controls, c("BB", "CC", "DD"))
  expect_length(open$buffer, 0)
})

test_that("test_space_placebo_pvalue", {
  toy <- geo_lift_toy(1000)
  toy$test$exclude_donors <- "U12"
  for (m in c("G1", "G2")) {
    p <- geo_placebo(toy$panel, toy$test, m)
    # every control is a placebo once; treated and excluded UFs never are
    expect_setequal(attr(p, "units"), sprintf("U%02d", 4:11))
    expect_identical(attr(p, "n_placebo"), 8L)
    # the lift is far larger than any placebo gap: the smallest p-value the 8 placebos allow
    expect_equal(as.numeric(p), 1 / 9)
  }
  expect_error(geo_placebo(toy$panel, toy$test, "G9"), "unknown")
})

test_that("test_iroas_na_when_spend_changed_too_small", {
  est <- tibble::tibble(method = c("G1", "G1", "G1"), estimand = "E4", channel = "tv", test_id = c("a", "b", "c"),
                        value = c(5000, 5000, 5000), lo = c(1000, 1000, 1000), hi = c(9000, 9000, 9000),
                        note = c("x", NA, "x"))
  out <- geo_with_iroas(est, spend_changed = c(2000, 999, 0))
  expect_equal(out$iroas, c(2.5, NA, NA))
  expect_equal(out$iroas_lo, c(0.5, NA, NA))
  expect_equal(out$iroas_hi, c(4.5, NA, NA))
  expect_false(any(is.infinite(c(out$iroas, out$iroas_lo, out$iroas_hi))))
  expect_identical(out$note, c("x", "spend too small", "x; spend too small"))
  # an unknown spend changed (NA) is as good as none: NA with the note, alone or with other small rows
  est4 <- rbind(est, est[1, ])
  out <- geo_with_iroas(est4, spend_changed = c(NA, 2000, NA, 500))
  expect_equal(out$iroas, c(NA, 2.5, NA, NA))
  expect_identical(out$note, c("x; spend too small", NA, "x; spend too small", "x; spend too small"))
})

test_that("test_conformal_set_uses_p_above_alpha", {
  # p is 0.5 for |h| <= 1, exactly alpha for 1 < |h| <= 2 and below it beyond: the set is |h| <= 1
  pval <- function(h) if (abs(h) <= 1) 0.5 else if (abs(h) <= 2) 0.05 else 0.01
  expect_equal(invert_pvalue(pval, est = 0, step = 0.3, alpha = 0.05, tol = 1e-8), c(-1, 1), tolerance = 1e-6)
})

# T1 to T3 as configs/experiments.yaml has them: dates of first and last week Mondays
mask_tests <- function() {
  list(list(test_id = "T1", start = "2024-03-04", end = "2024-04-08"),
       list(test_id = "T2", start = "2024-08-05", end = "2024-09-23"),
       list(test_id = "T3", start = "2024-10-07", end = "2024-11-11"))
}

test_that("test_pre_mask_covers_earlier_tests_and_washout", {
  tests <- mask_tests()
  expect_length(geo_pre_mask(tests, "T1"), 0)
  t1_weeks <- seq(as.Date("2024-03-04"), as.Date("2024-05-06"), by = 7)   # 6 test weeks and 4 of washout
  expect_equal(geo_pre_mask(tests, "T2"), t1_weeks)
  t2_weeks <- seq(as.Date("2024-08-05"), as.Date("2024-10-21"), by = 7)
  expect_equal(geo_pre_mask(tests, "T3"), c(t1_weeks, t2_weeks))
  expect_equal(geo_pre_mask(tests, "T3", washout = 0), c(t1_weeks[1:6], t2_weeks[1:8]))
})

test_that("test_masked_week_does_not_enter_the_pre_fit", {
  toy <- geo_lift_toy(1000)
  weeks <- sort(unique(toy$panel$week))
  masked <- weeks[c(30:35, 52:54)]                 # 52 is the last pre week; 53 and 54 are test weeks
  toy$test$pre_mask <- masked
  g <- geo_series(toy$panel, toy$test)
  expect_length(g$pre, 52 - 7)
  expect_length(g$post, 8)                         # test weeks are never masked
  expect_false(any(masked[1:7] %in% g$weeks))
  pre_kept <- toy$panel$uf %in% toy$test$ufs & toy$panel$week < weeks[53] & !toy$panel$week %in% masked
  expect_equal(g$scale, sum(toy$panel$sales[pre_kept]) / 45)
  # wreck the treated UFs' sales in the masked weeks: no estimate may move
  bad <- toy$panel
  hit <- bad$uf %in% toy$test$ufs & bad$week %in% masked[1:7]
  bad$sales[hit] <- 3 * bad$sales[hit]
  for (m in names(geo_estimators())) {
    f <- geo_estimators()[[m]]
    expect_equal(f(bad, toy$test), f(toy$panel, toy$test), label = m)
  }
  expect_equal(geo_conformal(bad, toy$test), geo_conformal(toy$panel, toy$test))
  expect_equal(geo_placebo(bad, toy$test, "G1"), geo_placebo(toy$panel, toy$test, "G1"))
  # without the mask the wrecked weeks do enter
  toy$test$pre_mask <- NULL
  expect_false(isTRUE(all.equal(geo_did(bad, toy$test)$value, geo_did(toy$panel, toy$test)$value)))
})

# Spend of one channel by UF and week: 4 treated (T01 to T04) and 6 control UFs, 20 weeks of
# R$ 100 a week each, then 5 test weeks where the controls spend R$ 150 (a seasonal push).
spend_toy <- function(treated_test = 0) {
  ufs <- c(sprintf("T%02d", 1:4), sprintf("C%02d", 1:6))
  weeks <- seq(as.Date("2024-01-01"), by = 7, length.out = 25)
  s <- expand.grid(uf = ufs, week = weeks, stringsAsFactors = FALSE)
  test_week <- s$week >= weeks[21]
  s$spend_channel <- ifelse(test_week, ifelse(substr(s$uf, 1, 1) == "T", treated_test, 150), 100)
  list(spend = s, test = list(test_id = "toy", channel = "tv", ufs = ufs[1:4], controls = ufs[5:10],
                              start = weeks[21], end = weeks[25], scale = 0))
}

test_that("test_off_test_counterfactual_spend", {
  toy <- spend_toy()
  # treated pre spend (4 x 20 x 100) times the controls' test over pre spend (6 x 5 x 150 / 6 x 20 x 100)
  expect_equal(geo_spend_changed(toy$spend, toy$test), 4 * 5 * 150)
  # an earlier test switched the treated UFs off in weeks 5 to 8: masked, they change nothing
  wk <- sort(unique(toy$spend$week))
  hit <- toy$spend$week %in% wk[5:8] & substr(toy$spend$uf, 1, 1) == "T"
  toy$spend$spend_channel[hit] <- 0
  toy$test$pre_mask <- wk[5:8]
  expect_equal(geo_spend_changed(toy$spend, toy$test), 4 * 5 * 150)
  toy$test$pre_mask <- NULL
  expect_lt(geo_spend_changed(toy$spend, toy$test), 4 * 5 * 150)
  # a +50% test: the treated cells spent 1.5 times their base, so half the base, a third of the spend, changed
  up <- spend_toy(treated_test = 180)
  up$test$scale <- 1.5
  expect_equal(geo_spend_changed(up$spend, up$test), 4 * 5 * 180 / 3)
  # controls that never spent before the test give no scale: unknown, so the iROAS is NA
  toy <- spend_toy()
  toy$spend$spend_channel[toy$spend$uf %in% toy$test$controls & toy$spend$week < toy$test$start] <- 0
  expect_true(is.na(geo_spend_changed(toy$spend, toy$test)))
  # the controls' spend may not be missing
  toy <- spend_toy()
  toy$spend <- toy$spend[!toy$spend$uf %in% toy$test$controls, ]
  expect_error(geo_spend_changed(toy$spend, toy$test), "control")
})

test_that("the gap of G3 to G6 is their estimate, and a spend increase has a positive lift", {
  toy <- geo_lift_toy(1000, scale = 1.5)
  g <- geo_series(toy$panel, toy$test)
  for (m in c("G3", "G4", "G5", "G6")) {
    est <- geo_estimators()[[m]](toy$panel, toy$test)$value
    expect_lt(abs(est / 1000 - 1), 0.15, label = m)
    gap <- geo_gap(g, m)
    expect_length(gap, length(g$weeks))
    expect_equal(gap_to_lift(g, sum(gap[g$post])), est, tolerance = 1e-3, label = paste(m, "gap"))
  }
})
