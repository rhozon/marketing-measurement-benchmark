# Monte Carlo performance: perf() after Morris, White and Crowther (2019), keyed
# truth joins, the scoring moved out of r/_targets.R, failed fits kept and counted,
# and the smaller fixes the Monte Carlo depends on.

mc_rows <- function(value, lo = value - 1, hi = value + 1, failed = FALSE, method = "X",
                    estimand = "E1_short13", channel = "tv") {
  n <- length(value)
  tibble::tibble(rep = seq_len(n), method = method, estimand = estimand, channel = channel, value = value,
                 lo = lo, hi = hi, failed = rep_len(failed, n))
}

mc_truth <- function(truth, estimand = "E1_short13", channel = "tv") {
  tibble::tibble(rep = seq_along(truth), estimand = estimand, channel = channel, truth = truth)
}

test_that("test_perf_on_known_numbers", {
  # truth 10 in every rep; errors -1, 1, 2, -2; intervals cover in reps 1 and 2 only
  est <- mc_rows(c(9, 11, 12, 8), lo = c(8, 9, 10.5, 7), hi = c(10, 13, 11.5, 9))
  p <- perf(est, mc_truth(rep(10, 4)))
  expect_named(p, c("method", "estimand", "channel", "bias", "rmse", "coverage", "width", "mcse_bias",
                    "mcse_coverage", "n_ok", "n_failed"))
  expect_equal(nrow(p), 1)
  expect_equal(p$bias, 0)
  expect_equal(p$rmse, sqrt(10 / 4))
  expect_equal(p$coverage, 0.5)
  expect_equal(p$width, mean(c(2, 4, 1, 2)))
  expect_equal(p$mcse_bias, sqrt(10 / 3) / 2)        # sd of the errors over sqrt(n)
  expect_equal(p$mcse_coverage, sqrt(0.5 * 0.5 / 4))
  expect_identical(p$n_ok, 4L)
  expect_identical(p$n_failed, 0L)
})

test_that("test_perf_scores_each_rep_against_its_own_truth", {
  truth <- c(10, 20, 30, 40)
  p <- perf(mc_rows(truth + 1), mc_truth(truth))
  expect_equal(p$bias, 1)
  expect_equal(p$rmse, 1)
  expect_equal(p$mcse_bias, 0)
  expect_equal(p$coverage, 1)                          # value +- 1: truth sits on lo, a closed interval covers
  p2 <- perf(mc_rows(truth + 1, lo = truth + 0.5), mc_truth(truth))
  expect_equal(p2$coverage, 0)
  expect_equal(p2$width, 1.5)
})

test_that("test_failed_fits_counted_not_dropped", {
  # Rep 3 failed with no estimate, rep 5 failed the diagnostics rule but has
  # numbers. Both are kept, counted in n_failed and left out of bias, RMSE and coverage.
  est <- mc_rows(c(11, 12, NA, 13, 100), failed = c(FALSE, FALSE, TRUE, FALSE, TRUE))
  p <- perf(est, mc_truth(rep(10, 5)))
  expect_identical(p$n_ok, 3L)
  expect_identical(p$n_failed, 2L)
  expect_equal(p$bias, 2)
  expect_equal(p$rmse, sqrt((1 + 4 + 9) / 3))
  expect_equal(p$coverage, 1 / 3)                      # rep 1's [10, 12] covers 10; rep 5's numbers do not count
  # a method whose every rep failed still has its row, with NA metrics and n_failed
  all_failed <- mc_rows(rep(NA_real_, 3), failed = TRUE, method = "M6")
  q <- perf(rbind(est[1:3, ], all_failed), mc_truth(rep(10, 3)))
  m6 <- q[q$method == "M6", ]
  expect_equal(nrow(m6), 1)
  expect_identical(m6$n_failed, 3L)
  expect_identical(m6$n_ok, 0L)
  expect_true(is.na(m6$bias) && is.na(m6$coverage) && is.na(m6$mcse_bias))
})

test_that("test_perf_counts_missing_estimates_only_where_truth_exists", {
  # an NA estimate is a failure to estimate when the truth exists; when the truth is NA too
  # (spend too small in that rep) the rep cannot be scored and is neither ok nor failed
  est <- mc_rows(c(11, NA, NA, 12))
  p <- perf(est, mc_truth(c(10, 10, NA, 10)))
  expect_identical(p$n_ok, 2L)
  expect_identical(p$n_failed, 1L)
  expect_equal(p$bias, 1.5)
})

test_that("test_perf_without_intervals_has_na_coverage", {
  p <- perf(mc_rows(c(11, 9), lo = NA_real_, hi = NA_real_), mc_truth(c(10, 10)))
  expect_equal(p$bias, 0)
  expect_true(is.na(p$coverage) && is.na(p$width) && is.na(p$mcse_coverage))
})

test_that("test_perf_errors_on_duplicate_or_missing_keys", {
  est <- mc_rows(c(11, 12))
  dup_truth <- rbind(mc_truth(c(10, 10)), mc_truth(10))
  expect_error(perf(est, dup_truth), "duplicate truth key")
  expect_error(perf(rbind(est, est[1, ]), mc_truth(c(10, 10))), "duplicate estimate")
  expect_error(perf(est, mc_truth(10)), "no truth for")
  expect_error(perf(est[, setdiff(names(est), "failed")], mc_truth(c(10, 10))), "failed")
})

test_that("test_match_truth_is_keyed_and_strict", {
  est <- tibble::tibble(channel = c("tv", "social"), horizon = "short13", value = 1)
  truth <- tibble::tibble(channel = c("social", "tv"), horizon = "short13", truth = c(2, 3))
  expect_equal(match_truth(est, truth, c("channel", "horizon"))$truth, c(3, 2))
  expect_error(match_truth(est, rbind(truth, truth[1, ]), c("channel", "horizon")), "duplicate truth key")
})

score_inputs <- function() {
  est <- tibble::tibble(method = "M5", arm = "careful", estimand = c("E1", "E1", "E2", "E4"),
                        channel = c("tv", "social", "tv", "tv"), test_id = c(NA, NA, NA, "T3"),
                        value = c(1, 2, 3, 4), lo = c(0, 0, 0, 0), hi = c(2, 1, 5, 5), note = NA_character_)
  truth <- list(
    E1 = tibble::tibble(quantity = "iroas", channel = c("tv", "tv", "social", "social"),
                        horizon = c("short13", "total", "short13", "total"), value = c(1.5, 1.8, 1.0, 1.2)),
    E2 = tibble::tibble(quantity = "mroas", channel = "tv", value = 2.5),
    E3 = tibble::tibble(quantity = "incr_sales", channel = "tv", mult = 1.2, value = 100),
    E4 = tibble::tibble(quantity = "iroas", test_id = "T3", value = 4.5))
  curves <- tibble::tibble(method = "M5", arm = "careful", channel = "tv", mult = c(0, 1.2), mean = c(0, 90),
                           lo = c(0, 80), hi = c(0, 110), spend = c(0, 1))
  list(est = est, truth = truth, curves = curves)
}

test_that("test_score_estimates_on_known_numbers", {
  s <- score_inputs()
  sc <- score_estimates(s$est, s$curves, s$truth)
  tv13 <- sc[sc$estimand == "E1" & sc$channel == "tv" & sc$horizon == "short13", ]
  expect_equal(tv13$truth, 1.5)
  expect_equal(tv13$error, -0.5)
  expect_true(tv13$covered)
  expect_equal(sc$truth[sc$estimand == "E1" & sc$channel == "social" & sc$horizon == "total"], 1.2)
  expect_false(sc$covered[sc$estimand == "E1" & sc$channel == "social" & sc$horizon == "total"])
  expect_equal(sc$truth[sc$estimand == "E2"], 2.5)
  expect_equal(sc$truth[sc$estimand == "E4"], 4.5)
  e3 <- sc[sc$estimand == "E3", ]
  expect_equal(nrow(e3), 1)                            # mult 0 is not scored
  expect_equal(e3$truth, 100)
  expect_equal(e3$error, -10)
})

test_that("test_score_estimates_errors_on_duplicate_truth_key", {
  # match() used to take the first of two truth rows without a word
  s <- score_inputs()
  s$truth$E1 <- rbind(s$truth$E1, s$truth$E1[1, ])
  expect_error(score_estimates(s$est, s$curves, s$truth), "duplicate truth key")
  s <- score_inputs()
  s$truth$E4 <- rbind(s$truth$E4, s$truth$E4)
  expect_error(score_estimates(s$est, s$curves, s$truth), "duplicate truth key")
})

prior_inputs <- function() {
  weeks <- seq(as.Date("2024-01-01"), by = 7, length.out = 12)
  spend <- expand.grid(uf = c("AA", "BB", "CC", "DD"), week = weeks, stringsAsFactors = FALSE)
  spend$test_id <- "T2"
  spend$channel <- "social"
  spend$spend_channel <- 1000
  test <- list(test_id = "T2", channel = "social", scale = 1.5, start = "2024-02-26", end = "2024-03-18",
               ufs = c("AA", "BB"), controls = c("CC", "DD"), pre_mask = as.Date(character()))
  in_test <- spend$uf %in% test$ufs & spend$week >= as.Date(test$start) & spend$week <= as.Date(test$end)
  spend$spend_channel[in_test] <- 1500                 # the +50% arm
  changed <- 0.5 * sum(spend$spend_channel[in_test]) / 1.5
  g4 <- tibble::tibble(method = c("G4", "G4", "G3"), test_id = "T2", channel = "social",
                       pre_mask = c("masked", "unmasked", "masked"), buffer = "none",
                       value = c(8000, 9000, 7000), lo = c(4000, 1, 1), hi = c(12000, 2, 2),
                       spend_changed = changed)
  list(spend = spend, tests = list(T2 = test), g4 = g4, changed = changed)
}

test_that("test_geo_priors_from_g4_rows", {
  s <- prior_inputs()
  pr <- geo_priors(s$g4, s$tests, s$spend)
  expect_equal(nrow(pr), 1)
  expect_equal(pr$mean, 8000 / s$changed)
  expect_equal(pr$sd, 8000 / (2 * stats::qnorm(0.975)) / s$changed)
  expect_identical(pr$test_id, "T2")
  expect_identical(pr$ufs[[1]], c("AA", "BB"))
  expect_true(pr$applied)
  bad <- s$g4
  bad$spend_changed <- bad$spend_changed * 1.1
  expect_error(geo_priors(bad, s$tests, s$spend), "spend changed")
  expect_error(geo_priors(s$g4[s$g4$method == "G3", ], s$tests, s$spend), "one G4 main row per test")
})

test_that("test_allocate_strata_pins_the_cross_language_cases", {
  # the contract the Python re-draws of the geo tests follow (scripts/mc_worlds.py)
  expect_equal(unname(allocate_strata(c(`1` = 9, `2` = 9, `3` = 8), 6)), c(2L, 2L, 2L))
  expect_equal(unname(allocate_strata(c(`1` = 9, `2` = 9, `3` = 7), 10)), c(4L, 3L, 3L))
  expect_equal(unname(allocate_strata(c(`1` = 9, `2` = 9, `3` = 7), 2)), c(1L, 1L, 0L))
  expect_error(allocate_strata(c(`1` = 2, `2` = 2), 5), "more than")
})

test_that("test_conformal_interval_gives_na_instead_of_hanging_or_stopping", {
  # a zero step would step forever; a rejected estimate used to stop the rep
  flat <- conformal_interval(function(h) 1, est = 0, step = 0, alpha = 0.05, tol = 1e-6)
  expect_true(all(is.na(flat)))
  expect_match(attr(flat, "note"), "step")
  rejected <- conformal_interval(function(h) 0.01, est = 0, step = 1, alpha = 0.05, tol = 1e-6)
  expect_true(all(is.na(rejected)))
  expect_match(attr(rejected, "note"), "rejects")
  unbounded <- conformal_interval(function(h) 1, est = 0, step = 1, alpha = 0.05, tol = 1e-6, max_steps = 50)
  expect_true(all(is.na(unbounded)))
  expect_match(attr(unbounded, "note"), "50 steps")
  ok <- conformal_interval(function(h) if (abs(h) <= 2) 1 else 0, est = 0, step = 0.5, alpha = 0.05, tol = 1e-6)
  expect_equal(as.numeric(ok), c(-2, 2), tolerance = 1e-5)
  expect_null(attr(ok, "note"))
})

test_that("test_geo_conformal_returns_na_when_pre_fit_residuals_are_zero", {
  # the treated UF AA has the very numbers of donor CC and the synthetic control puts all its
  # weight on CC, so the pre-fit residuals are exactly 0 and so is the step: this looped forever
  weeks <- seq(as.Date("2023-01-02"), by = 7, length.out = 40)
  t <- seq_along(weeks)
  shapes <- list(AA = 1 + 0.2 * sin(2 * pi * t / 13), BB = 1 + 0.1 * cos(2 * pi * t / 7),
                 CC = 1 + 0.2 * sin(2 * pi * t / 13), DD = 1 + 0.05 * t / 40, EE = 1 + 0.1 * sin(2 * pi * t / 5))
  panel <- tibble::tibble(uf = rep(names(shapes), each = length(weeks)), week = rep(weeks, length(shapes)),
                          sales = 100 * unlist(shapes, use.names = FALSE))
  test <- list(test_id = "z", channel = "tv", ufs = "AA", start = weeks[33], end = weeks[40], scale = 0,
               exclude_donors = character())
  local_mocked_bindings(sc_simplex = function(y, X) replace(numeric(ncol(X)), which.min(colSums((X - y)^2)), 1))
  setTimeLimit(elapsed = 60, transient = TRUE)
  on.exit(setTimeLimit(elapsed = Inf), add = TRUE)
  ci <- geo_conformal(panel, test)
  expect_length(ci, 2)
  expect_true(all(is.na(ci)))
  expect_match(attr(ci, "note"), "conformal interval not available")
})

test_that("test_failed_fit_passes_downstream", {
  # with_reference, reference_spend, mmm_decomp and forecast_plan take a failed fit
  # and return NA with the fit's error instead of stopping
  panel <- fake_panel(n_weeks = 209)
  f <- fit_mmm_safe(panel, mmm_spec(hier = TRUE), fitter = function(...) stop("chains did not start"),
                    fit_end = "2024-12-30")
  expect_s3_class(f, "mmm_failed")
  expect_identical(with_reference(f, panel, list()), f)
  rs <- reference_spend(f)
  expect_named(rs, c("tv", "social", "search_brand"))
  expect_true(all(is.na(rs)))
  expect_match(attr(rs, "note"), "fit failed: chains did not start")
  d <- mmm_decomp(f, panel)
  expect_setequal(d$channel, c("tv", "social", "search_brand", "base"))
  expect_true(all(is.na(d$mean)))
  expect_match(attr(d, "note"), "fit failed")
  fc <- forecast_plan(f, c(tv = 1, social = 1, search_brand = 1), panel, h = 13)
  expect_named(fc, c("week", "model", "mean", "lo80", "hi80", "lo95", "hi95"))
  expect_equal(nrow(fc), 13)
  expect_equal(fc$week[1], as.Date("2024-12-30") + 7)
  expect_true(all(is.na(fc$mean)))
  expect_match(attr(fc, "note"), "fit failed")
})

test_that("test_fit_estimates_of_failed_fit_gives_na_rows_for_every_estimand", {
  panel <- fake_panel(n_weeks = 209)
  f <- mmm_failed(mmm_spec(hier = TRUE), simpleError("time limit"), channels = c("tv", "social"))
  tests <- list(T3 = list(test_id = "T3", channel = "tv", ufs = "AA", start = "2024-10-07", end = "2024-11-11",
                          scale = 0))
  est <- fit_estimates(f, panel, "careful", tests)
  expect_setequal(unique(est$estimand), c("E1", "E2", "E4"))
  expect_true(all(is.na(est$value)))
  expect_true(all(grepl("fit failed: time limit", est$note)))
  expect_identical(est$test_id[est$estimand == "E4"], "T3")
  # a national failed fit has no test cells to read
  g <- mmm_failed(mmm_spec(), simpleError("x"), channels = c("tv", "social"))
  expect_false("E4" %in% fit_estimates(g, panel, "careful", tests)$estimand)
})

test_that("test_fit_failed_follows_the_convergence_rule_over_every_stacked_fit", {
  stack <- tibble::tibble(set = 1:2, label = c("a", "b"), weight = c(0.6, 0.4), rhat_max = c(1.005, 1.004),
                          ess_bulk_min = c(900, 850), n_divergent = c(0L, 0L), n_draws = 8000L,
                          n_max_treedepth = 0L, pareto_k_over_0.7 = c(0L, 3L), seconds = c(500, 600))
  stack$failed <- task12_failed(stack)
  fit <- structure(list(type = "stan", method = "M5", stack = stack,
                        diag = tibble::tibble(n_fits_failed = sum(stack$failed))), class = "mmm_fit")
  expect_false(fit_failed(fit))
  fit$stack$rhat_max[2] <- 1.02                         # one of the K fits breaks the rule
  fit$stack$failed <- task12_failed(fit$stack)
  expect_true(fit_failed(fit))
  fit$stack$rhat_max[2] <- 1.004
  fit$stack$n_divergent[1] <- 81L                       # 81 > 1% of 8000
  fit$stack$failed <- task12_failed(fit$stack)
  expect_true(fit_failed(fit))
  expect_true(fit_failed(mmm_failed(NULL, simpleError("x"), method = "M4")))
  expect_false(fit_failed(structure(list(type = "loglog"), class = "mmm_fit")))
  # Pareto k counts per stacked fit reach the rep diagnostics
  dg <- fit_diagnostics(fit)
  expect_equal(nrow(dg), 2)
  expect_equal(dg$pareto_k_over_0.7, c(0L, 3L))
  expect_true(all(c("rhat_max", "ess_bulk_min", "n_divergent", "n_draws", "seconds", "failed") %in% names(dg)))
  fd <- fit_diagnostics(mmm_failed(NULL, simpleError("boom"), seconds = 12, method = "M4"))
  expect_equal(nrow(fd), 1)
  expect_true(fd$failed)
  expect_identical(fd$error, "boom")
})

test_that("test_credit_shares_by_rep_and_method", {
  est <- tibble::tibble(rep = 1L, method = "A1", estimand = "E5", channel = ATTR_CHANNELS,
                        value = c(10, 0, 30, 0, 40, 20, NA), lo = 0, hi = 1, note = NA_character_)
  sh <- credit_shares(est)
  expect_equal(sh$value, c(0.1, 0, 0.3, 0, 0.4, 0.2, 0))
  expect_identical(unique(sh$estimand), "E5_share")
  expect_true(all(is.na(sh$lo) & is.na(sh$hi)))       # credit intervals are not intervals of E5
  zero <- est
  zero$value <- 0
  expect_true(all(is.na(credit_shares(zero)$value)))
})

test_that("test_fail_criteria_names_each_broken_rule_and_its_margin", {
  # the flagged table gives each fit its failing criterion and margin
  d <- tibble::tibble(set = 1:4, rhat_max = c(1.0197, 1.005, 1.0133, NA), ess_bulk_min = c(415.8, 398.6, 397.4, NA),
                      n_divergent = c(0L, 0L, 100L, NA), n_draws = c(8000L, 8000L, 8000L, NA),
                      error = c(NA, NA, NA, "time limit"))
  f <- fail_criteria(d)
  expect_equal(f$set, 1:4)
  expect_equal(f$criterion, c("rhat", "bulk ESS", "rhat, bulk ESS, divergences", "error: time limit"))
  expect_equal(f$rhat_over, c(0.0097, -0.005, 0.0033, NA), tolerance = 1e-9)
  expect_equal(f$ess_under, c(-15.8, 1.4, 2.6, NA), tolerance = 1e-9)
  expect_equal(f$divergent_over, c(-0.01, -0.01, 0.0025, NA), tolerance = 1e-9)
  expect_equal(nzchar(f$criterion[1:3]), task12_failed(d[1:3, ]))     # the same rule as the fit's flag
  passing <- fail_criteria(tibble::tibble(set = 1L, rhat_max = 1.0099, ess_bulk_min = 847, n_divergent = 0L,
                                          n_draws = 8000L, error = NA_character_))
  expect_equal(passing$criterion, "")
})

test_that("test_perf_has_no_mcse_on_one_rep", {
  # one scored rep gives a coverage of 0 or 1 whose MCSE sqrt(p (1 - p) / 1) would read 0;
  # with fewer than 2 reps neither MCSE exists
  p <- perf(mc_rows(c(12, 9), failed = c(FALSE, TRUE)), mc_truth(c(10, 10)))
  expect_identical(p$n_ok, 1L)
  expect_equal(p$coverage, 0)
  expect_true(is.na(p$mcse_bias))
  expect_true(is.na(p$mcse_coverage))
  p2 <- perf(mc_rows(c(12, 10)), mc_truth(c(10, 10)))
  expect_equal(p2$mcse_coverage, sqrt(0.5 * 0.5 / 2))  # two reps: the formula holds
})

test_that("test_mc_meta_reports_what_was_scored", {
  # the results file's methods, Bayesian rep count and notes come from the scored rows
  fast <- c("A1", "G1", "G3")
  bayes <- c("M4", "M5", "M6")
  est <- tibble::tibble(rep = c(0, 0, 1, 0, 1), method = c("A1", "M5", "M5", "G1", "A1"))
  m <- mc_meta(est, fast = fast, bayes = bayes, bayes_planned = TRUE)
  expect_identical(m$methods, list(fast = c("A1", "G1"), bayes = "M5"))
  expect_identical(m$bayes_reps, 2L)
  expect_true(any(grepl("T3", m$notes)))                       # geo methods scored: their E4 note
  expect_false(any(grepl("clock", m$notes)))
  # a Bayesian scenario where no Bayesian rep ran (b and e)
  m2 <- mc_meta(tibble::tibble(rep = 0:1, method = "A1"), fast = fast, bayes = bayes, bayes_planned = TRUE)
  expect_identical(m2$methods$bayes, character())
  expect_identical(m2$bayes_reps, 0L)
  expect_true(any(grepl("no Bayesian rep ran", m2$notes) & grepl("clock ran out", m2$notes)))
  expect_false(any(grepl("T3", m2$notes)))
  # a scenario outside the Bayesian ones (c and d)
  m3 <- mc_meta(tibble::tibble(rep = 0, method = "G1"), fast = fast, bayes = bayes, bayes_planned = FALSE)
  expect_true(any(grepl("a, b, e and f only", m3$notes)))
  # no geo tests (f): its note first, no geo note
  m4 <- mc_meta(tibble::tibble(rep = 0, method = c("A1", "M5")), fast = fast, bayes = bayes, bayes_planned = TRUE,
                no_geo = "G1, G3, G4 and M6 rows are absent")
  expect_identical(m4$notes[1], "G1, G3, G4 and M6 rows are absent")
  expect_false(any(grepl("T3", m4$notes)))
  expect_identical(m4$methods, list(fast = "A1", bayes = "M5"))
})

test_that("test_mc_label_marks_only_the_named_methods_rows", {
  p <- tibble::tibble(method = c("M4", "M4", "M5"), estimand = "E1_short13", channel = c("tv", "video", "tv"))
  out <- mc_label(p, list(M4 = "indicative (quick run, 2 reps)"))
  expect_identical(out$note, c("indicative (quick run, 2 reps)", "indicative (quick run, 2 reps)", NA))
  expect_identical(mc_label(p, list())$note, rep(NA_character_, 3))
  expect_identical(out[c("method", "estimand", "channel")], p)
})

test_that("test_fit_estimates_na_for_a_test_whose_cells_hold_too_little_spend", {
  panel <- fake_panel(ufs = c("AA", "BB", "CC"))
  test <- function(id, ch) list(test_id = id, channel = ch, ufs = "AA", start = as.Date("2024-03-04"),
                                end = as.Date("2024-04-08"), scale = 0, applied = FALSE)
  cell <- panel$uf == "AA" & panel$week >= as.Date("2024-03-04") & panel$week <= as.Date("2024-04-08")
  panel$spend_tv[cell] <- 50                            # R$ 300 in the test's cells
  panel$spend_social[cell] <- 1e5
  est <- fit_estimates(fake_fit(panel), panel, "careful", list(test("TA", "tv"), test("TB", "social")))
  e4 <- est[est$estimand == "E4", ]
  expect_identical(e4$test_id, c("TA", "TB"))
  expect_true(all(is.na(e4[1, c("value", "lo", "hi")])))
  expect_identical(e4$note[1], "spend too small")
  expect_true(is.finite(e4$value[2]))
})

test_that("test_mc_meta_writes_the_notes_of_the_committed_results", {
  # a rescoring must not bring back other wording than the committed files hold
  dir <- testthat::test_path("..", "..", "..", "..", "results", "mc")
  files <- file.path(dir, paste0(letters[1:6], ".json"))
  skip_if_not(all(file.exists(files)), "no committed Monte Carlo results")
  for (f in files) {
    x <- jsonlite::read_json(f, simplifyVector = TRUE)
    m <- mc_meta(x$runtime, fast = c("A1", "A6", "A7", "A9", "G1", "G3", "G4", "M1"), bayes = c("M4", "M5", "M6"),
                 bayes_planned = x$scenario %in% c("a", "b", "e", "f"))
    expect_true(all(m$notes %in% x$notes), info = basename(f))
  }
})
