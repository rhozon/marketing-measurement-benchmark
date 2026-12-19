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
