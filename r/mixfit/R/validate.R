# Validation of the Stan MMMs (spec section 4.3): prior and posterior
# predictive checks (bayesplot), leave one week out cross validation (loo), sampler
# diagnostics, and simulation-based calibration (SBC package; Talts et al.
# 2018, Modrak et al. 2025).

#' Validation of a Stan fit: `ppc_plot`, national weekly sales of the fit
#' window against the 50% and 90% intervals of `n_draws` posterior predictive
#' draws (bayesplot::ppc_intervals); `ppc`, the share of weeks inside each
#' interval; `loo`, one row per shape set (elpd, its SE, Pareto k above 0.7
#' and 1, stacking weight); `diag`, the fit's diagnostics. A failed fit gives
#' its diagnostics only.
validate_fit <- function(fit, n_draws = 400, seed = 1) {
  if (!identical(fit$type, "stan")) return(list(ppc_plot = NULL, ppc = NULL, loo = NULL, diag = fit$diag))
  yrep <- predictive_draws(fit, n_draws, seed)
  y <- national_sales(fit)
  plot <- bayesplot::ppc_intervals(y, yrep, x = seq_along(y), prob = 0.5, prob_outer = 0.9) +
    ggplot2::labs(x = "week of the fit window", y = "national sales (R$)",
                  title = paste(fit$method, "posterior predictive check"))
  loo_rows <- do.call(rbind, lapply(seq_along(fit$loos), function(k) {
    l <- fit$loos[[k]]
    pk <- loo::pareto_k_values(l)
    tibble::tibble(set = k, elpd_loo = l$estimates["elpd_loo", "Estimate"], se = l$estimates["elpd_loo", "SE"],
                   pareto_k_over_0.7 = sum(pk > 0.7), pareto_k_over_1 = sum(pk > 1),
                   weight = fit$stack$weight[k])
  }))
  list(ppc_plot = plot, ppc = inside_share(y, yrep), loo = loo_rows, diag = fit$diag)
}

# Share of the weeks of y inside the central `levels` intervals of the
# predictive draws yrep (draws x weeks).
inside_share <- function(y, yrep, levels = c(0.5, 0.9)) {
  tibble::tibble(level = levels, inside = vapply(levels, function(level) {
    q <- apply(yrep, 2, stats::quantile, c(1 - level, 1 + level) / 2, names = FALSE)
    mean(y >= q[1, ] & y <= q[2, ])
  }, numeric(1)))
}

#' Prior predictive check of a Stan fit (spec section 4.3): the program
#' sampled with its likelihood off (fit_mmm, likelihood = FALSE: the sales
#' and brand queries equations leave the target, roi_prior's experiment
#' priors stay) at the fit's heaviest shape set, on the fit's panel and
#' window; `n_draws` prior predictive draws of national weekly sales
#' (predictive_draws). Returns `plot` (bayesplot::ppd_intervals, 50% and
#' 90%, with the observed sales as points, log scale: the prior spans orders
#' of magnitude at event weeks), `ppc` (the share of observed
#' weeks inside each interval), `diag` (the prior fit's diagnostics) and
#' `fit`, the prior fit. NULLs for a fit that is not a Stan fit.
prior_check <- function(fit, panel, n_draws = 400, seed = 1, chains = 4, warmup = 300, sampling = 250,
                        pre_warmup = 100, time_limit = FIT_TIME_LIMIT) {
  if (!identical(fit$type, "stan")) return(list(plot = NULL, ppc = NULL, diag = NULL, fit = NULL))
  k <- which.max(fit$stack$weight)
  pick <- function(v) vapply(fit$channels, function(ch) fit$stack[[paste0(v, "_", ch)]][k], numeric(1))
  shapes <- tibble::tibble(channel = fit$channels, decay = pick("decay"), kappa = pick("kappa"),
                           slope = pick("slope"))
  prior <- fit_mmm(panel, fit$spec, chains = chains, warmup = warmup, sampling = sampling, seed = seed,
                   fit_end = max(fit$meta$weeks), time_limit = time_limit, pre_warmup = pre_warmup,
                   shapes = shapes, n_sets = 1, likelihood = FALSE)
  yrep <- predictive_draws(prior, n_draws, seed)
  y <- national_sales(fit)
  plot <- bayesplot::ppd_intervals(yrep, x = seq_along(y), prob = 0.5, prob_outer = 0.9) +
    ggplot2::geom_point(data = data.frame(x = seq_along(y), y = y), ggplot2::aes(x = x, y = y),
                        inherit.aes = FALSE, size = 0.7) +
    ggplot2::scale_y_log10() +
    ggplot2::labs(x = "week of the fit window", y = "national sales (R$, log scale)",
                  title = paste(fit$method, "prior predictive check"),
                  subtitle = "50% and 90% intervals of the prior predictive, circles at its median; black dots: observed sales")
  list(plot = plot, ppc = inside_share(y, yrep), diag = prior$diag, fit = prior)
}

# National weekly sales of a fit's window (R$).
national_sales <- function(fit) {
  y <- fit$meta$y_obs
  if (is.null(y)) stop("the fit does not keep its sales (meta$y_obs)")
  colSums(y)
}

#' Posterior predictive draws of national weekly sales over the fit window
#' (n_draws x weeks, R$): the base and media terms of each draw plus its
#' Student-t noise, summed over UFs. In sample, so a prior-only channel
#' (ruling R73) adds nothing: its sales over the fit window are in the base.
predictive_draws <- function(fit, n_draws = 400, seed = 1) {
  fit <- thin_fit(fit, n_draws)
  meta <- fit$meta
  n <- nrow(fit$draws)
  U <- length(meta$ufs)
  T <- length(meta$weeks)
  cols <- seq_len(T) + meta$L
  mu <- meta$y_scale * exp(log_base_draws(fit, meta$design))
  for (c in seq_along(meta$channels)) {
    mu <- mu + curve_draws(fit, c, meta$x[[c]], cols) * uf_factor(fit, c)[, rep(seq_len(U), each = T), drop = FALSE]
  }
  set.seed(seed)
  size <- meta$size[rep(seq_len(U), each = T)]
  noise <- meta$y_scale * fit$draws$sigma * sweep(matrix(stats::rt(n * U * T, df = STUDENT_NU), n), 2, size, `*`)
  (mu + noise) %*% kronecker(matrix(1, U, 1), diag(T))
}

# ---------------------------------------------------------------- SBC

#' The small spec of the SBC check (ruling R7): national, two channels,
#' `n_weeks` weeks, fixed shapes (ruling R19), UF size 1, one Fourier pair,
#' no events, controls or experiments. Spend is fixed data (seeded); every
#' other quantity comes from the program's priors.
sbc_spec <- function(n_weeks = 104L, seed = 7, max_lag = 8L) {
  set.seed(seed)
  spend <- list(0.06 * exp(0.5 * stats::rnorm(n_weeks)) * (stats::runif(n_weeks) > 0.2),
                0.03 * exp(0.4 * stats::rnorm(n_weeks)) * (stats::runif(n_weeks) > 0.2))
  shapes <- list(decay = c(0.5, 0.2), kappa = c(1, 1), slope = c(1, 2))
  h <- lapply(1:2, function(c) {
    xbar <- mean(spend[[c]])
    xt <- spend[[c]] / xbar
    x <- matrix(c(rep(mean(xt[1:13]), max_lag), xt), nrow = 1)
    as.vector(hill_adstock(x, max_lag, shapes$decay[c], shapes$kappa[c], shapes$slope[c]))
  })
  weeks <- seq(as.Date("2022-01-03"), by = 7, length.out = n_weeks)
  yrs <- as.numeric(weeks - weeks[1]) / 365.25
  list(n_weeks = n_weeks, spend = spend, h = h, xbar = vapply(spend, mean, 0), shapes = shapes,
       trend = as.numeric(weeks - mean(weeks)) / 365.25,
       fourier = cbind(sin(2 * pi * yrs), cos(2 * pi * yrs)))
}

# Stan data of the SBC spec for sales y.
sbc_data <- function(spec, y) {
  T <- spec$n_weeks
  hsum <- vapply(spec$h, sum, 0)
  spend <- vapply(spec$spend, sum, 0)
  list(U = 1L, T = T, C = 2L, hier = 0L, h = spec$h, xbar = matrix(spec$xbar, 2, 1), spend = spend,
       y = list(y), size = as.array(1), trend = spec$trend, K = 2L, fourier = spec$fourier, H = 0L,
       holidays = matrix(0, T, 0), promo = rep(0, T), P = 0L, ctrl = list(),
       has_prior = c(0L, 0L), prior_mean = c(0, 0), prior_sd = c(1, 1), cell_h = matrix(hsum, 2, 1),
       cell_spend = spend, med = 0L, med_p = 0L, M = 0L, med_c = integer(), N_cell = 0L,
       cell_n = c(0L, 0L), cell_u = integer(), cell_t = integer(), cell_dh = numeric(), cell_up = c(0L, 0L),
       nu = STUDENT_NU, grainsize = 1L, likelihood = 1L)
}

# One draw from the program's priors and the sales it implies (the SBC
# generator): iroas iid lognormal(0, 1) (the media total and share with their
# Jacobian imply it), base and noise as in mmm.stan.
sbc_draw <- function(spec) {
  T <- spec$n_weeks
  alpha <- stats::rnorm(1, 0, 1)
  trend_coef <- stats::rnorm(1, 0, 0.5)
  fourier_coef <- stats::rnorm(2, 0, 0.5)
  promo_coef <- stats::rnorm(1, 0, 2)
  iroas <- stats::rlnorm(2, 0, 1)
  sigma <- abs(stats::rnorm(1, 0, 0.2))
  spend <- vapply(spec$spend, sum, 0)
  mu <- exp(alpha + spec$trend * trend_coef + as.vector(spec$fourier %*% fourier_coef))
  for (c in 1:2) mu <- mu + spec$h[[c]] * iroas[c] * spend[c] / sum(spec$h[[c]])
  y <- mu + sigma * stats::rt(T, df = STUDENT_NU)
  list(variables = list(`alpha[1]` = alpha, trend_coef = trend_coef, `fourier_coef[1]` = fourier_coef[1],
                        `fourier_coef[2]` = fourier_coef[2], promo_coef = promo_coef, `iroas[1]` = iroas[1],
                        `iroas[2]` = iroas[2], sigma = sigma),
       generated = sbc_data(spec, y))
}

#' Simulation-based calibration of mmm.stan on `spec` (sbc_spec): `n_sims`
#' datasets drawn from the priors, each fitted by CmdStan; returns the SBC
#' result (SBC::compute_SBC). sbc_uniformity() tests the ranks.
run_sbc <- function(spec = sbc_spec(), n_sims = 100, seed = 11, chains = 4, warmup = 400, sampling = 500) {
  set.seed(seed)
  gen <- SBC::SBC_generator_function(function() sbc_draw(spec))
  datasets <- SBC::generate_datasets(gen, n_sims)
  backend <- SBC::SBC_backend_cmdstan_sample(mmm_model(), iter_warmup = warmup, iter_sampling = sampling,
                                             chains = chains, parallel_chains = chains, threads_per_chain = 1,
                                             refresh = 0, show_messages = FALSE, seed = seed)
  SBC::compute_SBC(datasets, backend, keep_fits = FALSE)
}

#' Uniformity of the SBC ranks: for each variable, a chi-square test of the
#' ranks (scaled to [0, 1)) in `bins` equal bins. tibble(variable, n, p_value).
sbc_uniformity <- function(res, bins = 10) {
  st <- res$stats
  do.call(rbind, unname(lapply(split(st, st$variable), function(s) {
    u <- s$rank / (s$max_rank + 1)
    counts <- tabulate(pmin(floor(u * bins) + 1, bins), bins)
    tibble::tibble(variable = s$variable[1], n = nrow(s),
                   p_value = suppressWarnings(stats::chisq.test(counts, p = rep(1 / bins, bins))$p.value))
  })))
}
