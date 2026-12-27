# Forecast accuracy measures and the base forecasts.

test_that("test_mase_on_known_numbers", {
  train <- c(1, 2, 3, 4, 5, 6)
  # seasonal naive errors on the training data with m = 2: |3-1|, |4-2|, |5-3|, |6-4|, mean 2
  expect_equal(mase(actual = c(7, 8), forecast = c(6, 10), train = train, m = 2), 0.75)
  # m = 1: one-step naive errors are all 1
  expect_equal(mase(actual = c(7, 8), forecast = c(6, 10), train = train, m = 1), 1.5)
  expect_error(mase(c(1, 2), c(1), train, 1), "same length")
})

test_that("test_interval_coverage_counts_hits", {
  expect_equal(interval_coverage(actual = c(1, 2, 3, 4), lo = c(0, 2.5, 2, 5), hi = c(2, 3, 4, 6)), 0.5)
  expect_equal(interval_coverage(actual = 1, lo = 1, hi = 1), 1)
})

test_that("test_forecast_base_shape", {
  panel <- fake_panel(n_weeks = 209)
  f <- forecast_base(panel, h = 52, fit_end = "2024-12-30")
  expect_named(f, c("week", "model", "mean", "lo80", "hi80", "lo95", "hi95"))
  expect_setequal(unique(f$model), c("snaive", "ets"))
  expect_equal(nrow(f), 2 * 52)
  expect_equal(min(f$week), as.Date("2025-01-06"))
  expect_true(all(f$lo95 <= f$lo80 & f$lo80 <= f$mean & f$mean <= f$hi80 & f$hi80 <= f$hi95))
})

test_that("test_forecast_plan_of_fake_fit", {
  panel <- fake_panel(n_weeks = 209)
  fit <- fake_fit(panel, spec = mmm_spec(hier = TRUE, controls = c("brand_queries", "pmc_demand")),
                  fit_end = as.Date("2024-12-30"))
  plan <- c(tv = 1.2e7, social = 6e6, search_brand = 3e6)
  f <- forecast_plan(fit, plan, panel, h = 52, n_draws = 100, seed = 1)
  expect_named(f, c("week", "model", "mean", "lo80", "hi80", "lo95", "hi95"))
  expect_equal(nrow(f), 52)
  more <- forecast_plan(fit, plan * 1.3, panel, h = 52, n_draws = 100, seed = 1)
  expect_gt(sum(more$mean), sum(f$mean))
  expect_true(all(f$lo95 <= f$mean & f$mean <= f$hi95))
})

test_that("test_predictive_sd_at_least_noise_scale", {
  # Guard: the predictive spread never falls below the likelihood's noise scale
  # (Student-t scale sigma x UF size, summed over UFs)
  panel <- fake_panel(n_weeks = 209)
  fit <- fake_fit(panel, spec = mmm_spec(hier = TRUE, controls = "pmc_demand"), n_draws = 2000,
                  fit_end = as.Date("2024-12-30"))
  noise <- fit$meta$y_scale * mean(fit$draws$sigma) * sqrt(sum(fit$meta$size^2))
  yrep <- predictive_draws(fit, 2000, seed = 2)
  expect_true(all(apply(yrep, 2, stats::sd) >= noise))
  # forecast_plan returns quantiles, not draws: with one draw repeated its spread is the noise alone,
  # so its 95% width is that of the same sum of scaled Student-t draws, simulated here
  one <- fake_fit(panel, spec = mmm_spec(hier = TRUE, controls = "pmc_demand"), n_draws = 4000, same = TRUE,
                  fit_end = as.Date("2024-12-30"))
  fc <- forecast_plan(one, c(tv = 1.2e7, social = 6e6, search_brand = 3e6), panel, h = 52, n_draws = 4000, seed = 2)
  scale <- one$meta$y_scale * one$draws$sigma[1] * one$meta$size
  t5 <- with_seed(3, matrix(stats::rt(2e5 * length(scale), df = 5), ncol = length(scale)))
  width <- diff(stats::quantile(as.vector(t5 %*% scale), c(0.025, 0.975), names = FALSE))
  expect_equal(mean(fc$hi95 - fc$lo95), width, tolerance = 0.02)
  expect_true(all(abs((fc$hi95 - fc$lo95) / width - 1) < 0.15))
})

test_that("test_forecast_plan_leaves_the_callers_random_stream", {
  panel <- fake_panel(n_weeks = 209)
  fit <- fake_fit(panel, spec = mmm_spec(hier = TRUE, controls = c("brand_queries", "pmc_demand")),
                  fit_end = as.Date("2024-12-30"))
  set.seed(99)
  before <- get(".Random.seed", globalenv())
  f <- forecast_plan(fit, numeric(), panel, h = 13, n_draws = 50, seed = 1)
  expect_identical(get(".Random.seed", globalenv()), before)
  expect_identical(forecast_plan(fit, numeric(), panel, h = 13, n_draws = 50, seed = 1), f)
})

test_that("test_forecast_plan_adds_prior_only_change_against_reference", {
  panel <- affiliate_panel(n_weeks = 209)
  spec <- mmm_spec(hier = TRUE, controls = c("brand_queries", "pmc_demand"), prior_only = "affiliate")
  fit <- fake_fit(panel, spec = spec, fit_end = as.Date("2024-12-30"))
  ref <- reference_spend(fit)
  f0 <- forecast_plan(fit, ref, panel, h = 52, n_draws = 100, seed = 1)
  f1 <- forecast_plan(fit, replace(ref, "affiliate", 1.5 * ref[["affiliate"]]), panel, h = 52, n_draws = 100, seed = 1)
  v <- prior_iroas(thin_fit(fit, 100), "affiliate")
  expect_equal(sum(f1$mean) - sum(f0$mean), 0.5 * ref[["affiliate"]] * mean(v), tolerance = 1e-8)
  # at its reference the term is zero: no level of affiliate on top of the base
  fz <- forecast_plan(fit, ref[c("tv", "social")], panel, h = 52, n_draws = 100, seed = 1)
  expect_equal(f0$mean, fz$mean)
})

test_that("test_forecast_plan_of_national_fit_at_an_origin", {
  # M3 at each rolling origin, its reference year's buying repeated
  panel <- fake_panel(n_weeks = 209)
  fit <- fake_fit(panel, spec = mmm_spec(), fit_end = as.Date("2024-01-01"))
  f <- forecast_plan(fit, numeric(), panel, h = 13, n_draws = 100)
  expect_equal(nrow(f), 13)
  expect_equal(min(f$week), as.Date("2024-01-08"))
  expect_true(all(f$lo95 <= f$mean & f$mean <= f$hi95))
})

test_that("test_plan_forecast_scores_add_weekly_mase", {
  # weekly MASE against E7, next to MAPE and coverage
  f2 <- tibble::tibble(plan = rep(c("O1", "O2"), each = 2), week = rep(as.Date(c("2025-01-06", "2025-01-13")), 2),
                       mean = c(10, 12, 20, 20), lo80 = c(9, 11, 19, 19), hi80 = c(11, 13, 21, 21),
                       lo95 = c(8, 10, 17, 17), hi95 = c(12, 14, 23, 23), e7 = c(11, 12, 18, 22))
  s <- plan_forecast_scores(f2, train = c(1, 2, 3, 4, 5, 6), m = 2)       # naive scale 2
  expect_named(s, c("plan", "n_weeks", "mase_e7", "mape_vs_e7", "coverage80_e7", "coverage95_e7",
                    "total_forecast", "total_e7"))
  expect_equal(s$mase_e7, c(0.5 / 2, 2 / 2))
  expect_equal(s$mape_vs_e7, c(mean(c(1 / 11, 0)), mean(c(2 / 18, 2 / 22))))
  expect_equal(s$coverage80_e7, c(1, 0))
  expect_equal(s$coverage95_e7, c(1, 1))
  expect_equal(s$total_e7, c(23, 40))
})
