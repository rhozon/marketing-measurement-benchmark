# The Stan MMM against data drawn from its own generative form, written out
# here independently of R/mmm.R: geometric adstock with weights normalised to
# sum 1, Hill saturation on spend over its mean, Fourier seasonality and trend
# in a log base, Student-t noise. The adstock and Hill shapes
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
  # those weeks is about 0.62 of its fit-window iROAS (adstock moves part of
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

# Own-form panel with brand queries on the causal graph of Chen et al. (2018),
# written out here: tv raises log brand queries through its media curve,
# brand queries raise the log base, and search_brand spend follows brand
# queries (it buys the brand searches) while acting on sales directly only.
# Three UFs of different size. The true iROAS of a channel is computed by
# intervention: the channel off in every week (the padding before the panel
# kept), brand queries falling by what tv no longer drives (their noise held),
# the base falling through them; lift over spend, summed over UFs.
mediated_truth <- list(beta = c(tv = 2, social = 8, search_brand = 2), gamma_tv = 0.16, lambda = 0.4,
                       size = c(AA = 1, BB = 0.6, CC = 0.35))

sim_mediated <- function(seed = 41, n_weeks = 156, max_lag = 8L) {
  set.seed(seed)
  tr <- own_form_truth
  mt <- mediated_truth
  week <- seq(as.Date("2022-01-03"), by = 7, length.out = n_weeks)
  years <- as.numeric(week - week[1]) / 365.25
  trend <- as.numeric(week - mean(week)) / 365.25
  curve <- function(x, c, pad) {
    padded <- c(rep(pad, max_lag), x)
    w <- tr$decay[c]^(0:max_lag)
    w <- w / sum(w)
    a <- vapply(seq_along(x), function(t) sum(w * padded[max_lag + t - 0:max_lag]), 0)
    plogis(tr$slope[c] * (log(a + 1e-9) - log(tr$kappa[c])))
  }
  lift <- c(tv = 0, search_brand = 0)
  spent <- c(tv = 0, search_brand = 0)
  rows <- list()
  for (u in names(mt$size)) {
    s <- mt$size[[u]]
    on <- function(level, sd) level * s * exp(sd * rnorm(n_weeks)) * (runif(n_weeks) > 0.2)
    spend <- list(tv = on(7e5, 0.5), social = on(3.5e5, 0.4))
    h <- list()
    dh <- list()
    xbar <- list()
    for (ch in c("tv", "social")) {
      c <- match(ch, tr$channel)
      xbar[[ch]] <- mean(spend[[ch]])
      xt <- spend[[ch]] / xbar[[ch]]
      h[[ch]] <- curve(xt, c, mean(xt[1:13]))
      dh[[ch]] <- h[[ch]] - curve(0 * xt, c, mean(xt[1:13]))
    }
    log_bq <- log(2e5 * s) + 0.15 * sin(2 * pi * years) + mt$gamma_tv * h$tv + 0.08 * rnorm(n_weeks)
    base <- exp(log(5e7 * s) + 0.04 * trend + 0.10 * sin(2 * pi * years) + 0.05 * cos(2 * pi * years) +
                  mt$lambda * (log_bq - mean(log_bq)))
    spend$search_brand <- exp(log_bq) * exp(0.1 * rnorm(n_weeks)) * (runif(n_weeks) > 0.2)
    xbar$search_brand <- mean(spend$search_brand)
    xt <- spend$search_brand / xbar$search_brand
    h$search_brand <- curve(xt, 3, mean(xt[1:13]))
    dh$search_brand <- h$search_brand - curve(0 * xt, 3, mean(xt[1:13]))
    direct <- lapply(names(h), function(ch) mt$beta[[ch]] * xbar[[ch]] * h[[ch]])
    mu <- base + Reduce(`+`, direct)
    rows[[u]] <- tibble::tibble(
      uf = u, week = week, spend_tv = spend$tv, spend_social = spend$social,
      spend_search_brand = spend$search_brand, brand_queries = exp(log_bq),
      sales = mu + 0.01 * mean(base) * rt(n_weeks, df = 5), promo_depth = 0)
    lift[["tv"]] <- lift[["tv"]] + sum(mt$beta[["tv"]] * xbar$tv * dh$tv +
                                         base * (1 - exp(-mt$lambda * mt$gamma_tv * dh$tv)))
    lift[["search_brand"]] <- lift[["search_brand"]] + sum(mt$beta[["search_brand"]] * xbar$search_brand *
                                                             dh$search_brand)
    spent <- spent + c(sum(spend$tv), sum(spend$search_brand))
  }
  list(panel = do.call(rbind, rows), iroas = lift / spent)
}

# The M5 fit (hierarchical, brand queries as control) on the mediated panel,
# shared by tests.
mediated_form <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      sim <- sim_mediated()
      fit <- fit_mmm(sim$panel, mmm_spec(hier = TRUE, controls = "brand_queries"), shapes = true_shapes,
                     chains = 4, threads = 1, seed = 7, fit_end = max(sim$panel$week))
      cache <<- list(sim = sim, fit = fit)
    }
    cache
  }
})

test_that("test_brand_queries_mediator_keeps_tv_effect", {
  skip_if_no_cmdstan()
  mf <- mediated_form()
  window <- range(mf$sim$panel$week)
  est <- mmm_iroas(mf$fit, mf$sim$panel, window, level = 0.90)
  for (ch in c("tv", "search_brand")) {
    e <- est[est$channel == ch, ]
    t <- mf$sim$iroas[[ch]]
    expect_true(e$lo <= t && t <= e$hi,
                info = sprintf("%s: truth %.2f, M5 %.2f [%.2f, %.2f]", ch, t, e$value, e$lo, e$hi))
  }
  # tv has no experiment, so the model's own iroas_cell is its total over the
  # fit window: it agrees with the R computation through the rebuilt base
  expect_equal(mean(draw_of(mf$fit, "iroas_cell", "tv")), est$value[est$channel == "tv"], tolerance = 1e-3)
})

test_that("test_calibration_moves_mediated_channel_cell_iroas", {
  skip_if_no_cmdstan()
  mf <- mediated_form()
  wk <- sort(unique(mf$sim$panel$week))
  test <- list(channel = "tv", ufs = c("AA", "BB"), start = wk[79], end = wk[84])
  free <- mean(mmm_cell_iroas(mf$fit, mf$sim$panel, test))
  target <- free + 1
  prior <- tibble::tibble(channel = "tv", mean = target, sd = 0.05, ufs = list(test$ufs),
                          start = test$start, end = test$end)
  fit <- fit_mmm(mf$sim$panel, mmm_spec(hier = TRUE, controls = "brand_queries", roi_prior = prior),
                 shapes = true_shapes, chains = 4, threads = 1, seed = 8, fit_end = max(mf$sim$panel$week))
  cal <- mean(draw_of(fit, "iroas_cell", "tv"))      # total cell iROAS, through brand queries
  expect_lt(abs(cal - target), 0.5 * abs(free - target))
  expect_equal(mean(mmm_cell_iroas(fit, mf$sim$panel, test)), cal, tolerance = 1e-3)
})

# Tv switched off in AA and BB already in the panel (the lower
# arm observed), CC the control. The prior's cell iROAS is the lift from the
# observed arm up to the imputed planned spend, through brand queries too;
# Stan's iroas_cell and R's mmm_cell_iroas must agree.
test_that("test_applied_switch_off_cell_iroas_agrees_in_stan_and_r", {
  skip_if_no_cmdstan()
  mf <- mediated_form()
  panel <- mf$sim$panel
  wk <- sort(unique(panel$week))
  test <- list(test_id = "TX", channel = "tv", ufs = c("AA", "BB"), controls = "CC", start = wk[79],
               end = wk[84], scale = 0, applied = TRUE, pre_mask = NULL)
  cell <- panel$uf %in% test$ufs & panel$week >= test$start & panel$week <= test$end
  panel$spend_tv[cell] <- 0
  prior <- tibble::tibble(channel = "tv", mean = 3, sd = 1, ufs = list(test$ufs), start = test$start,
                          end = test$end, scale = 0, applied = TRUE, controls = list(test$controls))
  fit <- fit_mmm(panel, mmm_spec(hier = TRUE, controls = "brand_queries", roi_prior = prior),
                 shapes = true_shapes, chains = 4, warmup = 300, sampling = 500, threads = 1, seed = 9,
                 fit_end = max(panel$week))
  expect_equal(mean(mmm_cell_iroas(fit, panel, test)), mean(draw_of(fit, "iroas_cell", "tv")), tolerance = 1e-3)
})

test_that("test_response_counts_brand_queries_path", {
  skip_if_no_cmdstan()
  mf <- mediated_form()
  fit <- thin_fit(mf$fit, 400)
  meta <- fit$meta
  cols <- (length(meta$weeks) - 51L):length(meta$weeks) + meta$L   # the response's reference year
  current <- vapply(seq_along(meta$channels), function(c) {
    sum(meta$xbar[c, ] * rowSums(meta$x[[c]][, cols, drop = FALSE]))
  }, numeric(1))
  names(current) <- meta$channels
  # what the budget split sees of tv: the response with tv minus without it
  gain <- as.vector(mmm_response(fit, current) - mmm_response(fit, current[c("social", "search_brand")]))
  # tv switched off in every week (its lags too), counted over the reference year
  c <- match("tv", meta$channels)
  on <- meta$x[[c]]
  lost <- lost_sales(fit, c, on, 0 * on, cols, mf$sim$panel, meta$weeks)
  expect_equal(gain, lost, tolerance = 1e-6)
})

test_that("test_watchdog_stops_long_fit", {
  skip_if_no_cmdstan()
  sim <- sim_own_form()
  t0 <- proc.time()[["elapsed"]]
  # 100000 draws, so that no machine finishes before the limit: with 4000 a
  # fast one sampled them all in under 5 s. The watchdog stops it either way.
  # cmdstanr may also warn that no chain finished, depending on when the
  # watchdog kills CmdStan: the warning is expected, the error is the test
  expect_error(suppressWarnings(fit_mmm(sim$panel, mmm_spec(), chains = 2, sampling = 100000, threads = 1,
                                        seed = 3, fit_end = max(sim$panel$week), time_limit = 5)),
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

# Two fits of the same data with the same seed, through the entry point the targets
# pipeline uses (fit_mmm_safe with 4 chains run in parallel, as fit_stan in r/_targets.R), give
# the same draws and diagnostics.
test_that("test_seeded_fit_reproduces_its_draws", {
  skip_if_no_cmdstan()
  panel <- fake_panel()
  fit <- function() {
    fit_mmm_safe(panel, mmm_spec(hier = TRUE), seed = 11, chains = 4, parallel_chains = 4, warmup = 100,
                 sampling = 100, pre_warmup = 50, n_sets = 2, fit_end = max(panel$week))
  }
  a <- fit()
  b <- fit()
  expect_identical(a$type, "stan")
  expect_identical(b$type, "stan")
  expect_identical(as.data.frame(a$draws), as.data.frame(b$draws))
  keep <- setdiff(names(a$stack), c("seconds", "init_seconds"))
  expect_identical(a$stack[keep], b$stack[keep])
  expect_identical(a$diag$init, "pathfinder")
  expect_identical(a$diag$n_chains_replaced, 0L)
  # the seconds spent on the initial values are part of each set's seconds
  expect_length(a$stack$init_seconds, nrow(a$stack))
  expect_true(all(a$stack$init_seconds > 0 & a$stack$init_seconds < a$stack$seconds))
  expect_equal(a$diag$init_seconds, sum(a$stack$init_seconds))
})

test_that("test_pathfinder_inits_take_each_paths_best_draw", {
  # CmdStan writes the draws of paths that run at once through one concurrent writer, so they
  # can come back interleaved: the path__ column, not the row position, says which path a draw
  # is from
  d <- data.frame(lp__ = c(-5, -1, -4, -2, -3, -6, -7, -8), path__ = c(1, 2, 1, 2, 1, 2, 1, 2), a = 1:8)
  pf <- structure(list(draws = function(...) posterior::as_draws_df(d)), class = "CmdStanPathfinder")
  mod <- list(variables = function() list(parameters = list(a = list(dimensions = 0))))
  init <- draws_to_inits(pf, mod, 1:2)
  expect_equal(vapply(init, `[[`, 0, "a"), c(5, 2))     # path 1's best draw is row 5, path 2's row 2
})

test_that("test_stage1_replaced_chains_are_counted", {
  expect_identical(stage1_carry(1:4, 4), list(from = 1:4, replaced = 0L))
  expect_identical(stage1_carry(1:3, 4), list(from = c(1:3, 1L), replaced = 1L))
  expect_identical(stage1_carry(2L, 4), list(from = rep(2L, 4), replaced = 3L))
})

test_that("test_prior_fit_ignores_the_data_and_prior_check_reports_coverage", {
  skip_if_no_cmdstan()
  of <- own_form()
  pc <- prior_check(of$fit, of$sim$panel, n_draws = 200, seed = 5, chains = 4, warmup = 200, sampling = 250,
                    pre_warmup = 100)
  expect_equal(pc$ppc$level, c(0.5, 0.9))
  expect_true(all(pc$ppc$inside >= 0 & pc$ppc$inside <= 1))
  expect_s3_class(pc$plot, "ggplot")
  expect_equal(nrow(pc$diag), 1)
  # likelihood off (data flag): iROAS keeps its lognormal(0, 1) prior, away from the data's values
  for (ch in of$fit$channels) {
    l <- log(pc$fit$draws[[sprintf("iroas[%d]", match(ch, pc$fit$channels))]])
    expect_lt(abs(mean(l)), 0.15)
    expect_lt(abs(stats::sd(l) - 1), 0.15)
  }
})

test_that("test_m6_data_hold_a_mediated_and_a_search_channels_cell_priors_together", {
  # M6's setup in one data set: experiment priors on social (in the brand queries equation) and on
  # search_brand (not in it), each on its own UFs and weeks, scaled by each UF's spend
  panel <- sim_mediated()$panel
  wk <- sort(unique(panel$week))
  prior <- tibble::tibble(channel = c("search_brand", "social"), mean = c(1, 2), sd = c(0.5, 0.7),
                          ufs = list(c("AA", "CC"), "BB"), start = wk[c(79, 100)], end = wk[c(84, 105)])
  dat <- mmm_data(panel, mmm_spec(hier = TRUE, controls = "brand_queries", roi_prior = prior), fit_end = max(wk))
  ch <- dat$meta$channels
  so <- match("social", ch)
  sb <- match("search_brand", ch)
  expect_equal(dat$stan$has_prior[c(so, sb, match("tv", ch))], c(1L, 1L, 0L))
  expect_equal(dat$stan$prior_mean[c(so, sb)], c(2, 1))            # each channel its own row's prior
  expect_equal(dat$stan$prior_sd[c(so, sb)], c(0.7, 0.5))
  expect_true(so %in% dat$meta$med$channels && !sb %in% dat$meta$med$channels)
  spend_in <- function(channel, ufs, w) sum(panel[[paste0("spend_", channel)]][panel$uf %in% ufs & panel$week %in% wk[w]])
  expect_equal(dat$stan$cell_spend[so] * dat$meta$y_scale, spend_in("social", "BB", 100:105))
  expect_equal(dat$stan$cell_spend[sb] * dat$meta$y_scale, spend_in("search_brand", c("AA", "CC"), 79:84))
  g_sb <- cell_gain(dat, sb, 0.5, 1, 1)
  expect_equal(which(g_sb$gain > 0), match(c("AA", "CC"), dat$meta$ufs))
  g_so <- cell_gain(dat, so, 0.5, 1, 1, mediated = TRUE)
  expect_equal(unique(g_so$u), match("BB", dat$meta$ufs))
  expect_equal(sort(unique(g_so$t)), 100:105)
})
