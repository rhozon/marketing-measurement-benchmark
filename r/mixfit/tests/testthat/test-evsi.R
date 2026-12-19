# Expected value of sample information on fits whose draws are made up.

evsi_case <- function(...) {
  panel <- fake_panel(channels = c("tv", "social", "search_brand"), ufs = c("AA", "BB", "CC", "DD"))
  fit <- fake_fit(panel, ...)
  cand <- lapply(c("tv", "social"), function(ch) {
    list(test_id = paste0("V_", ch), channel = ch, ufs = c("AA", "BB"), start = as.Date("2024-01-08"),
         end = as.Date("2024-02-26"), scale = 0, applied = FALSE)
  })
  list(panel = panel, fit = fit, cand = cand, current = c(tv = 1.2e7, social = 6e6, search_brand = 3e6))
}

test_that("test_evsi_zero_when_posterior_degenerate", {
  ec <- evsi_case(same = TRUE)
  out <- evsi(ec$fit, ec$cand, null_sd = c(tv = 2, social = 3), n_outcomes = 20, panel = ec$panel,
              current = ec$current, total = sum(ec$current), n_draws = 50, seed = 3)
  expect_equal(out$channel, c("tv", "social"))
  expect_identical(out$evsi, c(0, 0))
})

test_that("test_evsi_nonnegative_and_grows_as_test_gets_sharper", {
  ec <- evsi_case(spread = c(tv = 0.6, social = 0.6, search_brand = 0.05), beta = c(tv = 3, social = 3, search_brand = 2.5))
  run <- function(sd) {
    evsi(ec$fit, ec$cand, null_sd = c(tv = sd, social = sd), n_outcomes = 40, panel = ec$panel,
         current = ec$current, total = sum(ec$current), n_draws = 100, seed = 5)
  }
  sharp <- run(0.05)
  vague <- run(500)
  expect_true(all(sharp$evsi >= 0) && all(vague$evsi >= 0))
  expect_gt(sum(sharp$evsi), sum(vague$evsi))
  expect_true(all(sharp$ess_mean < vague$ess_mean))
})

test_that("test_reweight_and_ess", {
  w <- reweight(theta = c(1, 1, 1, 1), y = 3, sd = 2)
  expect_equal(w, rep(0.25, 4))
  expect_equal(ess(w), 4)
  w2 <- reweight(theta = c(0, 0, 10, 10), y = 10, sd = 0.5)
  expect_equal(sum(w2), 1)
  expect_lt(ess(w2), 2.0001)
  expect_gt(w2[3], 0.49)
})

test_that("test_checkin_update_moves_towards_the_observed_result", {
  ec <- evsi_case(spread = c(tv = 0.6, social = 0.6, search_brand = 0.05), beta = c(tv = 3, social = 3, search_brand = 2.5))
  test <- ec$cand[[1]]
  theta <- mmm_cell_iroas(thin_fit(ec$fit, 100), ec$panel, test)
  y <- as.numeric(stats::quantile(theta, 0.9))
  up <- checkin_update(ec$fit, test, y = y, sd = 0.05 * stats::sd(theta), panel = ec$panel, current = ec$current,
                       total = sum(ec$current), n_draws = 100)
  expect_gt(up$post_mean, up$theta_mean)
  expect_lt(up$ess, 100)
  expect_true(up$flag == (up$ess < 50))
  expect_gte(up$gain_model, 0)
  expect_equal(sum(up$plan$spend), sum(ec$current), tolerance = 1e-6)
  vague <- checkin_update(ec$fit, test, y = y, sd = 1e6, panel = ec$panel, current = ec$current,
                          total = sum(ec$current), n_draws = 100)
  expect_equal(vague$plan$spend, vague$plan_star$spend, tolerance = 1e-6)
})
