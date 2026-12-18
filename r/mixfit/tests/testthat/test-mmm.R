# The Stan MMM against data drawn from its own generative form, written out
# here independently of R/mmm.R: geometric adstock with weights normalised to
# sum 1, Hill saturation on spend over its mean, Fourier seasonality and trend
# in a log base, Student-t noise. Since ruling R19 the adstock and Hill shapes
# are fixed per fit (a grid ranked on held-out weeks, or shapes given), and
# the fits of the best sets are combined by stacking weights.

skip_if_no_cmdstan <- function() {
  skip_if_not_installed("cmdstanr")
  skip_if(is.na(cmdstanr::cmdstan_version(error_on_NA = FALSE)), "CmdStan not installed")
}

own_form_truth <- list(
  channel = c("tv", "social", "search_brand"),
  beta = c(6, 10, 3),
  decay = c(0.6, 0.3, 0.1),
  kappa = c(1.0, 0.7, 1.3),
  slope = c(1.2, 1.0, 1.8)
)

sim_own_form <- function(seed = 31, n_weeks = 156, max_lag = 8L) {
  set.seed(seed)
  tr <- own_form_truth
  week <- seq(as.Date("2022-01-03"), by = 7, length.out = n_weeks)
  years <- as.numeric(week - week[1]) / 365.25
  trend <- as.numeric(week - mean(week)) / 365.25
  base <- 5e7 * exp(0.04 * trend + 0.10 * sin(2 * pi * years) + 0.05 * cos(2 * pi * years) +
                      0.03 * sin(4 * pi * years))
  # Every channel has dark weeks: without weeks near zero spend the level of a
  # channel's contribution trades off against the base intercept, and its
  # beta is not identified by the data (an always-on channel was not
  # recovered in a first version of this test).
  level <- c(7e5, 3.5e5, 1.8e5)
  sd_log <- c(0.5, 0.4, 0.3)
  spend <- lapply(1:3, function(c) level[c] * exp(sd_log[c] * rnorm(n_weeks)) * (runif(n_weeks) > 0.2))
  contrib <- vector("list", 3)
  for (c in 1:3) {
    xbar <- mean(spend[[c]])
    xt <- spend[[c]] / xbar
    padded <- c(rep(mean(xt[1:13]), max_lag), xt)
    w <- tr$decay[c]^(0:max_lag)
    w <- w / sum(w)
    a <- vapply(seq_len(n_weeks), function(t) sum(w * padded[max_lag + t - 0:max_lag]), 0)
    h <- plogis(tr$slope[c] * (log(a + 1e-9) - log(tr$kappa[c])))
    contrib[[c]] <- tr$beta[c] * xbar * h
  }
  mu <- base + Reduce(`+`, contrib)
  sales <- mu + 0.01 * mean(base) * rt(n_weeks, df = 5)
  panel <- tibble::tibble(
    uf = "XX", week = week,
    spend_tv = spend[[1]], spend_social = spend[[2]], spend_search_brand = spend[[3]],
    sales = sales, promo_depth = 0
  )
  iroas <- vapply(1:3, function(c) sum(contrib[[c]]) / sum(spend[[c]]), 0)
  list(panel = panel, iroas = stats::setNames(iroas, tr$channel))
}

true_shapes <- tibble::tibble(channel = own_form_truth$channel, decay = own_form_truth$decay,
                              kappa = own_form_truth$kappa, slope = own_form_truth$slope)

# Grid ranking and three stacked fits on the own-form data, shared by tests.
own_form <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      sim <- sim_own_form()
      fit <- fit_mmm(sim$panel, mmm_spec(), n_sets = 3, chains = 4, threads = 1, seed = 1,
                     fit_end = max(sim$panel$week))
      cache <<- list(sim = sim, fit = fit)
    }
    cache
  }
})

draw_of <- function(fit, name, channel) {
  fit$draws[[sprintf("%s[%d]", name, match(channel, fit$channels))]]
}

test_that("test_fixed_shape_fit_recovers_coefficients", {
  skip_if_no_cmdstan()
  sim <- sim_own_form()
  fit <- fit_mmm(sim$panel, mmm_spec(), shapes = true_shapes, chains = 4, threads = 1, seed = 1,
                 fit_end = max(sim$panel$week))
  expect_equal(nrow(fit$stack), 1L)
  expect_equal(fit$stack$weight, 1)
  expect_lt(fit$diag$rhat_max, 1.01)
  expect_gte(fit$diag$ess_bulk_min, 400)
  expect_equal(fit$diag$n_divergent, 0)
  expect_equal(draw_of(fit, "decay", "tv")[1], own_form_truth$decay[1])
  inside <- vapply(seq_along(own_form_truth$channel), function(i) {
    q <- stats::quantile(draw_of(fit, "beta", own_form_truth$channel[i]), c(0.05, 0.95))
    own_form_truth$beta[i] >= q[[1]] && own_form_truth$beta[i] <= q[[2]]
  }, logical(1))
  expect_equal(sum(inside), 3L, info = paste(own_form_truth$channel, inside, collapse = ", "))
})

test_that("test_stacking_weights_sum_to_one_and_k_capped", {
  skip_if_no_cmdstan()
  of <- own_form()
  st <- of$fit$stack
  expect_equal(nrow(st), 3L)
  expect_true(all(st$weight >= 0))
  expect_equal(sum(st$weight), 1, tolerance = 1e-8)
  expect_equal(of$fit$diag$n_fits, 3L)
  expect_equal(of$fit$diag$rhat_max, max(st$rhat_max))
  expect_equal(of$fit$diag$ess_bulk_min, min(st$ess_bulk_min))
  expect_equal(of$fit$diag$n_divergent, sum(st$n_divergent))
  expect_equal(nrow(of$fit$draws), of$fit$stack$n_draws[1])  # as many draws as one fit
  expect_error(fit_mmm(of$sim$panel, mmm_spec(), n_sets = 6, seed = 1, fit_end = max(of$sim$panel$week)),
               "at most 5")
})

test_that("test_ranking_refuses_truth_columns", {
  sim <- sim_own_form()
  end <- max(sim$panel$week)
  ranked <- rank_shapes(sim$panel, mmm_spec(), fit_end = end)
  expect_true(all(diff(ranked$heldout_rmse) >= 0))
  expect_gte(nrow(ranked), 27L)
  bad <- sim$panel
  bad$base_demand <- 1
  expect_error(rank_shapes(bad, mmm_spec(), fit_end = end), class = "truth_columns")
})

test_that("test_roi_prior_moves_posterior", {
  skip_if_no_cmdstan()
  of <- own_form()
  free <- mean(draw_of(of$fit, "iroas", "social"))
  expect_gt(abs(free - 2.0), 1.0)  # the data alone put social far from 2
  spec <- mmm_spec(roi_prior = tibble::tibble(channel = "social", mean = 2.0, sd = 0.05))
  fit <- fit_mmm(of$sim$panel, spec, chains = 4, threads = 1, seed = 2,
                 fit_end = max(of$sim$panel$week))
  expect_lt(abs(mean(draw_of(fit, "iroas", "social")) - 2.0), 0.2)
})

# The model's iROAS over an experiment's cells and weeks, from the draws and
# the own-form curve written out here: beta x xbar x (media curve with the
# channel on minus off in `weeks`), summed over those weeks only (as the truth
# counts a geo test's lift), over the spend there. National panel, so the
# cells are every UF in `weeks`; the fit's shapes are the true ones.
cell_iroas_draws <- function(fit, sim, channel, weeks, max_lag = 8L) {
  c <- match(channel, own_form_truth$channel)
  s <- sim$panel[[paste0("spend_", channel)]]
  xbar <- mean(s)
  xt <- s / xbar
  curve <- function(x) {
    padded <- c(rep(mean(xt[1:13]), max_lag), x)
    w <- own_form_truth$decay[c]^(0:max_lag)
    w <- w / sum(w)
    a <- vapply(seq_along(x), function(t) sum(w * padded[max_lag + t - 0:max_lag]), 0)
    plogis(own_form_truth$slope[c] * (log(a + 1e-9) - log(own_form_truth$kappa[c])))
  }
  off <- xt
  off[weeks] <- 0
  draw_of(fit, "beta", channel) * xbar * sum(curve(xt)[weeks] - curve(off)[weeks]) / sum(s[weeks])
}

test_that("test_roi_prior_pins_experiment_iroas_not_fit_window", {
  skip_if_no_cmdstan()
  sim <- sim_own_form()
  # tv off in 2023-07-03 to 2023-08-07: with the true shapes, tv's iROAS over
  # those weeks is about 0.62 of its fit-window iROAS (adstock carries part of
  # the effect past the test weeks), so the two estimands differ
  weeks <- 79:84
  test <- tibble::tibble(channel = "tv", mean = 2.0, sd = 0.05, ufs = list("XX"),
                         start = sim$panel$week[79], end = sim$panel$week[84])
  fit <- fit_mmm(sim$panel, mmm_spec(roi_prior = test), shapes = true_shapes, chains = 4, threads = 1,
                 seed = 5, fit_end = max(sim$panel$week))
  cell <- cell_iroas_draws(fit, sim, "tv", weeks)
  expect_lt(abs(mean(cell) - 2.0), 0.2)                          # the prior pins the experiment's iROAS
  expect_gt(abs(mean(draw_of(fit, "iroas", "tv")) - 2.0), 0.5)   # and not the fit-window iROAS
  expect_equal(mean(draw_of(fit, "iroas_cell", "tv")), mean(cell), tolerance = 1e-3)
})

test_that("test_watchdog_stops_long_fit", {
  skip_if_no_cmdstan()
  sim <- sim_own_form()
  t0 <- proc.time()[["elapsed"]]
  expect_error(fit_mmm(sim$panel, mmm_spec(), chains = 2, sampling = 4000, threads = 1, seed = 3,
                       fit_end = max(sim$panel$week), time_limit = 5),
               class = "mmm_timeout")
  expect_lt(proc.time()[["elapsed"]] - t0, 60)
  expect_length(ps::ps_children(ps::ps_handle(), recursive = TRUE) |>
                  Filter(f = function(k) isTRUE(tryCatch(grepl("^mmm", ps::ps_name(k)), error = function(e) FALSE))), 0)
})

test_that("test_stacking_works_when_a_fit_lost_a_chain", {
  # a fit whose stage 2 lost a chain has fewer draws; stacking needs only the
  # pointwise elpd by week, so the weights must still come out
  set.seed(4)
  ll <- function(S, shift) matrix(stats::rnorm(S * 40, -1 - shift, 0.1), S, 40)
  loos <- list(suppressWarnings(loo::loo(ll(4000, 0))), suppressWarnings(loo::loo(ll(3000, 0.2))))
  w <- stack_weights(loos)
  expect_length(w, 2L)
  expect_equal(sum(w), 1, tolerance = 1e-8)
  expect_gt(w[1], w[2])
  d <- stack_draws(list(data.frame(a = 1:4000), data.frame(a = -(1:3000))), c(0.3, 0.7), seed = 1)
  expect_equal(nrow(d), 3000L)
})
