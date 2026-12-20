current <- c(tv = 36e6, social = 18e6, search_brand = 9785054)

test_that("test_split_keeps_best_start_when_solver_stalls", {
  # a solver that returns its start unchanged, as SLSQP did on the rep 0 M3
  # response of the third pilot run (it evaluated the corner and returned the start)
  stalled <- function(x0, fn, lower, upper, heq) x0
  value <- function(m) sum(c(1, 2, 9) * m * current)   # search_brand pays most
  out <- split_budget(value, current, sum(current), lower = rep(0.7, 3), upper = rep(1.3, 3), solver = stalled)
  expect_equal(sum(out * current), sum(current), tolerance = 1e-9)
  expect_true(all(out >= 0.7 - 1e-9 & out <= 1.3 + 1e-9))
  expect_gt(value(out), value(rep(1, 3)))
  expect_equal(unname(which.max(out)), 3L)
})

test_that("test_split_reaches_corner_of_linear_value", {
  value <- function(m) 2.95e9 + sum(c(102, 447, 1802) * 1e6 * m)
  out <- split_budget(value, current, sum(current), lower = rep(0.7, 3), upper = rep(1.3, 3))
  expect_equal(unname(out[2:3]), c(1.3, 1.3), tolerance = 1e-4)
  expect_equal(sum(out * current), sum(current), tolerance = 1e-9)
})

# ---------------------------------------------------------------- on fits whose draws are made up

budget_fit <- function(spread = 0.2, ...) {
  panel <- fake_panel(channels = c("tv", "social", "search_brand"))
  list(panel = panel, fit = fake_fit(panel, spread = spread, ...))
}
plan_now <- c(tv = 1.2e7, social = 6e6, search_brand = 3e6)

test_that("test_optimizer_respects_constraints", {
  bf <- budget_fit()
  total <- sum(plan_now)
  cap <- c(search_brand = 1.25 * plan_now[["search_brand"]])
  out <- optimize_budget(bf$fit, plan_now, total, max_change = 0.30, tv_min = 0.9 * plan_now[["tv"]],
                         cap = cap, n_draws = 100)
  s <- stats::setNames(out$spend, out$channel)[names(plan_now)]
  expect_equal(sum(s), total, tolerance = 1e-6)
  expect_true(all(s >= 0.7 * plan_now - 1e-3 & s <= 1.3 * plan_now + 1e-3))
  expect_gte(s[["tv"]], 0.9 * plan_now[["tv"]] - 1e-3)
  expect_lte(s[["search_brand"]], cap[["search_brand"]] + 1e-3)
  expect_gte(attr(out, "value"), attr(out, "value_current") - 1e-6)
})

test_that("test_p20_plan_more_conservative", {
  # social pays most on average but is uncertain; tv pays a little less, surely
  bf <- budget_fit(spread = c(tv = 0.02, social = 0.9, search_brand = 0.02),
                   beta = c(tv = 3, social = 4, search_brand = 1), n_draws = 400)
  total <- sum(plan_now)
  mean_plan <- optimize_budget(bf$fit, plan_now, total, objective = "mean", n_draws = 400)
  p20_plan <- optimize_budget(bf$fit, plan_now, total, objective = "p20", n_draws = 400)
  r <- function(p) mmm_response(thin_fit(bf$fit, 400), stats::setNames(p$spend, p$channel))
  expect_lt(stats::sd(r(p20_plan)), stats::sd(r(mean_plan)))
  expect_lt(p20_plan$spend[p20_plan$channel == "social"], mean_plan$spend[mean_plan$channel == "social"])
  expect_gte(stats::quantile(r(p20_plan), 0.2), stats::quantile(r(mean_plan), 0.2) - 1)
})

test_that("test_fast_kernel_equals_response", {
  bf <- budget_fit(spec = mmm_spec(hier = TRUE, controls = "brand_queries"))
  sub <- thin_fit(bf$fit, 150)
  K <- response_kernel(sub)
  ref <- K$ref_total
  for (mult in list(c(1, 1, 1), c(0.7, 1.3, 1.1), c(1.2, 0, 0.9))) {
    names(mult) <- names(ref)
    expect_equal(kernel_value(K, mult), as.vector(mmm_response(sub, mult * ref)), tolerance = 1e-8)
  }
  # analytic gradient against central differences
  m0 <- stats::setNames(c(0.9, 1.1, 1.05), names(ref))
  g <- colMeans(kernel_grad(K, m0))
  num <- vapply(seq_along(m0), function(j) {
    e <- replace(numeric(3), j, 1e-5)
    (mean(kernel_value(K, m0 + e)) - mean(kernel_value(K, m0 - e))) / 2e-5
  }, numeric(1))
  expect_equal(unname(g), num, tolerance = 1e-5)
})

test_that("test_fast_optimizer_matches_reference_optimizer", {
  bf <- budget_fit(spec = mmm_spec(hier = TRUE, controls = "brand_queries"))
  total <- sum(plan_now)
  fast <- optimize_budget(bf$fit, plan_now, total, n_draws = 100, engine = "fast")
  slow <- optimize_budget(bf$fit, plan_now, total, n_draws = 100, engine = "reference")
  # stated tolerance (ruling R69): every channel within 1% of the total, value within 0.01%
  expect_lt(max(abs(fast$spend - slow$spend)) / total, 0.01)
  expect_equal(attr(fast, "value"), attr(slow, "value"), tolerance = 1e-4)
})

test_that("test_min_reach_keeps_each_region_spend", {
  bf <- budget_fit()
  total <- sum(plan_now)
  shares <- matrix(c(0.7, 0.3, 0.2, 0.8, 0.5, 0.5), nrow = 3, byrow = TRUE,
                   dimnames = list(names(plan_now), c("north", "south")))
  free <- optimize_budget(bf$fit, plan_now, total, n_draws = 100)
  held <- optimize_budget(bf$fit, plan_now, total, n_draws = 100, min_reach = list(shares = shares, floor = 0.99))
  reach <- function(p) colSums(stats::setNames(p$spend, p$channel)[names(plan_now)] * shares)
  before <- colSums(plan_now * shares)
  expect_true(all(reach(held) >= 0.99 * before - 1e-3))
  expect_lte(attr(held, "value"), attr(free, "value") + 1e-6)
})

test_that("test_rule_last_click_is_proportional_within_bounds", {
  roas <- c(tv = 0, social = 2, search_brand = 10)
  now <- c(tv = 6e6, social = 1.2e7, search_brand = 3e6)
  total <- sum(now)
  out <- rule_last_click(roas, now, total, max_change = 0.30, cap = c(search_brand = 1.25 * now[["search_brand"]]))
  s <- stats::setNames(out$spend, out$channel)[names(now)]
  expect_equal(sum(s), total, tolerance = 1e-9)
  expect_equal(s[["tv"]], 0.7 * now[["tv"]])                      # no last-click credit: down to -30%
  expect_equal(s[["search_brand"]], 1.25 * now[["search_brand"]])  # the cap, not +30%
  expect_true(all(s >= 0.7 * now - 1e-6 & s <= 1.3 * now + 1e-6))
  # channels with credit all at their upper bound: the rest goes to those without
  tight <- rule_last_click(roas, plan_now, sum(plan_now), cap = c(search_brand = 1.25 * plan_now[["search_brand"]]))
  expect_equal(sum(tight$spend), sum(plan_now), tolerance = 1e-9)
  expect_equal(tight$spend[tight$channel == "social"], 1.3 * plan_now[["social"]])
  expect_error(rule_last_click(c(tv = 1, social = 1), plan_now, total), "every channel")
})

test_that("test_budget_metrics_regret_and_margin", {
  truth <- data.frame(plan = c("current", "O3", "O5"), incr_sales = c(100, 108, 110), spend_total = c(50, 51, 52))
  m <- budget_metrics(truth, oracle = "O5", current = "current", margin_rate = 0.25)
  expect_equal(m$regret[m$plan == "O3"], 2)
  expect_equal(m$regret_pct[m$plan == "O3"], 100 * 2 / 110)
  expect_equal(m$incr_margin[m$plan == "O3"], 0.25 * 8 - 1)
  expect_equal(m$incr_margin[m$plan == "current"], 0)
})

test_that("test_plan_multipliers_read_nominal_plans_at_the_bought_channels_growth", {
  bf <- budget_fit()
  ref <- reference_spend(bf$fit)
  expect_equal(ref, response_kernel(thin_fit(bf$fit, 20))$ref_total, tolerance = 1e-12)
  now <- c(tv = 1.10 * ref[["tv"]], social = 1.20 * ref[["social"]], search_brand = 5 * ref[["search_brand"]])
  k <- plan_multipliers(bf$fit, now)
  expect_equal(k[["tv"]], 1.10)
  expect_equal(k[["social"]], 1.20)
  expect_equal(k[["search_brand"]], 1.15)       # nominal: the median of the bought channels, not 5
  expect_error(plan_multipliers(bf$fit, now[1:2]), "lacks channels")
})

test_that("test_optimizer_keeps_prior_only_channel_and_its_budget", {
  # ruling R73: affiliate is out of the model's equations but in the plan, with a linear prior term
  panel <- affiliate_panel()
  fit <- fake_fit(panel, spec = mmm_spec(hier = TRUE, prior_only = "affiliate"))
  now <- c(tv = 1.2e7, social = 6e6, affiliate = 4e6)
  out <- optimize_budget(fit, now, sum(now), n_draws = 100)
  expect_equal(out$channel, names(now))
  expect_equal(sum(out$spend), sum(now), tolerance = 1e-6)
  expect_true(all(out$spend >= 0.7 * now - 1e-3 & out$spend <= 1.3 * now + 1e-3))
  slow <- optimize_budget(fit, now, sum(now), n_draws = 100, engine = "reference")
  expect_lt(max(abs(out$spend - slow$spend)) / sum(now), 0.01)
  expect_error(optimize_budget(fit, now[1:2], sum(now[1:2]), n_draws = 50), "every channel")
  k <- plan_multipliers(fit, now)
  expect_named(k, c("tv", "social", "affiliate"))
  expect_equal(k[["affiliate"]], stats::median(k[c("tv", "social")]))    # nominal plan (R26)
})
