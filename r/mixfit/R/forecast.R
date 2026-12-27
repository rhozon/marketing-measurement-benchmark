# Forecasts of national weekly sales (spec section 4.4): F1, the base
# forecasts (seasonal naive, ETS, the MMM's predictive), and F2, the sales
# under a plan; MASE and interval coverage.

FORECAST_COLUMNS <- c("week", "model", "mean", "lo80", "hi80", "lo95", "hi95")

#' Base forecasts of national weekly sales for the `h` weeks after `fit_end`
#' (fable): "snaive", the same week a year earlier, and "ets", exponential
#' smoothing of the sales less their yearly season (STL), the season carried
#' by its seasonal naive forecast (fable's ETS takes seasonal periods up to 24,
#' a weekly year is 52). With `fit` and `plan`, also "mmm": forecast_plan.
#' tibble(week, model, mean, lo80, hi80, lo95, hi95).
forecast_base <- function(panel, h = 52, fit_end = FIT_END, fit = NULL, plan = NULL, n_draws = 1000, seed = 1) {
  d <- national_panel(panel[panel$week <= as.Date(fit_end), ])
  ts <- tsibble::tsibble(week = tsibble::yearweek(d$week), sales = d$sales, index = "week")
  mods <- fabletools::model(ts,
    snaive = fable::SNAIVE(sales ~ lag(52)),
    ets = fabletools::decomposition_model(feasts::STL(sales ~ season(period = 52)),
                                          fable::ETS(season_adjust ~ season("N"))))
  fc <- fabletools::forecast(mods, h = h)
  weeks <- max(d$week) + 7 * seq_len(h)
  out <- lapply(c("snaive", "ets"), function(m) {
    f <- fc[fc$.model == m, ]
    q <- function(p) as.numeric(stats::quantile(f$sales, p))
    tibble::tibble(week = weeks, model = m, mean = as.numeric(f$.mean), lo80 = q(0.10), hi80 = q(0.90),
                   lo95 = q(0.025), hi95 = q(0.975))
  })
  if (!is.null(fit) && !is.null(plan)) out <- c(out, list(forecast_plan(fit, plan, panel, h, n_draws, seed)))
  do.call(rbind, out)
}

#' National weekly sales of the `h` weeks after the fit window under `plan`
#' (annual spend by channel in the model's units, as mmm_response reads it:
#' each channel keeps the weekly and UF pattern of the reference year scaled to
#' its plan), from the posterior predictive of a Stan MMM with `n_draws` draws:
#' the base with the trend extended, the calendar and promotion of the panel's
#' weeks, controls held at last year's values (pmc_demand) and
#' brand queries from their own equation with its noise, plus the
#' media terms, plus Student-t noise. A prior-only channel adds
#' its change against the reference year, never a level: (plan / reference
#' cost - 1) x its reference year's cost in each UF and week x its iROAS draw
#' (zero at its reference; a channel missing from `plan` stays at it). The
#' predictive SD is never below the likelihood's noise scale (a
#' guard). model "mmm".
forecast_plan <- function(fit, plan, panel, h = 52, n_draws = 1000, seed = 1) {
  if (inherits(fit, "mmm_failed")) {              # a failed fit: NA weeks after its fit window
    out <- tibble::tibble(week = as.Date(fit$fit_end) + 7 * seq_len(h), model = "mmm", mean = NA_real_,
                          lo80 = NA_real_, hi80 = NA_real_, lo95 = NA_real_, hi95 = NA_real_)
    attr(out, "note") <- paste("fit failed:", fit$error)
    return(out)
  }
  if (!identical(fit$type, "stan")) stop("forecast_plan needs a Stan fit")
  fit <- thin_fit(fit, n_draws)
  meta <- fit$meta
  dr <- fit$draws
  n <- nrow(dr)
  U <- length(meta$ufs)
  T <- length(meta$weeks)
  L <- meta$L
  if (h > 52) stop("forecast_plan reaches 52 weeks: the reference year repeats only once")
  ref <- response_reference(fit)
  weeks <- max(meta$weeks) + 7 * seq_len(h)
  p <- if (meta$hier) panel else national_panel(panel)
  p <- p[p$uf %in% meta$ufs, ]
  if (!all(weeks %in% p$week)) stop("the panel lacks the calendar and promotion of the forecast weeks")
  last <- (T - 51L):(T - 52L + h)            # reference year columns matching the forecast weeks
  ref_cols <- unlist(lapply(seq_len(U), function(u) (u - 1) * 52 + seq_len(h)))
  hs <- list()
  direct <- matrix(0, n, U * h)
  for (c in seq_along(meta$channels)) {
    ch <- meta$channels[c]
    r <- ref$channels[[ch]]
    m <- if (ch %in% names(plan)) plan[[ch]] / r$total else 1
    hc <- if (m > 0) stats::plogis(r$slope * (log(m) + r$log_a[, ref_cols, drop = FALSE] - r$log_kappa)) else
      matrix(0, n, U * h)
    hs[[c]] <- hc
    direct <- direct + hc * r$factor[, ref_cols, drop = FALSE]
  }
  for (ch in prior_only_channels(fit)) {
    m <- if (ch %in% names(plan)) plan[[ch]] / ref$prior_only[[ch]] else 1
    cells <- as.vector(t(meta$prior_only$ref_wide[[ch]]))[ref_cols]       # UF-major, the forecast weeks
    direct <- direct + outer(prior_iroas(fit, ch), (m - 1) * cells)
  }
  bm <- meta$base
  b <- base_terms(p, weeks, origin = bm$origin, mid = bm$mid, holidays = bm$holidays)
  design <- list(trend = b$trend, fourier = b$fourier, holidays = b$holidays, promo = b$promo,
                 ctrl = lapply(seq_along(bm$controls), function(i) meta$design$ctrl[[i]][, last, drop = FALSE]))
  # brand queries' noise, then the sales noise, from one seeded stream; the caller's is left as it was
  z <- with_seed(seed, list(bq = if (!is.null(meta$med)) matrix(stats::rnorm(n * U * h), n),
                            sales = matrix(stats::rt(n * U * h, df = STUDENT_NU), n)))
  if (!is.null(meta$med)) {
    # brand queries from their equation: UF level + calendar + gamma x media curves + noise
    cal <- cbind(b$trend, b$fourier, b$holidays, b$promo)
    col_of <- function(v, k) vapply(sprintf("%s[%d]", v, seq_len(k)), function(nm) dr[[nm]], numeric(n))
    season <- matrix(col_of("bq_season", ncol(cal)), n) %*% t(cal)
    bq <- matrix(col_of("bq_alpha", U), n)[, rep(seq_len(U), each = h), drop = FALSE] +
      season[, rep(seq_len(h), times = U), drop = FALSE]
    for (c in meta$med$channels) bq <- bq + dr[[sprintf("gamma[%d]", c)]] * hs[[c]]
    bq <- bq + dr[["sigma_bq[1]"]] * z$bq
    design$ctrl[[meta$med$p]] <- NULL
    lb <- log_base_draws_ctrl(fit, design, skip = meta$med$p) +
      dr[[sprintf("ctrl_coef[%d]", meta$med$p)]] * bq
  } else {
    lb <- log_base_draws(fit, design)
  }
  mu <- meta$y_scale * exp(lb) + direct
  size <- meta$size[rep(seq_len(U), each = h)]
  noise <- meta$y_scale * dr$sigma * sweep(z$sales, 2, size, `*`)
  y <- (mu + noise) %*% kronecker(matrix(1, U, 1), diag(h))
  q <- function(pr) apply(y, 2, stats::quantile, pr, names = FALSE)
  tibble::tibble(week = weeks, model = "mmm", mean = colMeans(y), lo80 = q(0.10), hi80 = q(0.90),
                 lo95 = q(0.025), hi95 = q(0.975))
}

# log_base_draws with control `skip` left out (its term added by the caller).
log_base_draws_ctrl <- function(fit, design, skip) {
  keep <- setdiff(seq_along(fit$meta$base$controls), skip)
  dr <- fit$draws
  d0 <- design
  d0$ctrl <- list()
  lb <- log_base_draws(fit, d0)
  for (i in keep) {
    m <- design$ctrl[[match(i, keep)]]
    lb <- lb + outer(dr[[sprintf("ctrl_coef[%d]", i)]], as.vector(t(m)))
  }
  lb
}

#' Mean absolute scaled error: mean |actual - forecast| over the mean
#' absolute error of the seasonal naive forecast (lag m) on the training data.
mase <- function(actual, forecast, train, m = 52) {
  if (length(actual) != length(forecast)) stop("actual and forecast must have the same length")
  if (length(train) <= m) stop("train needs more than m values")
  scale <- mean(abs(diff(train, lag = m)))
  mean(abs(actual - forecast)) / scale
}

#' Share of `actual` values inside [lo, hi].
interval_coverage <- function(actual, lo, hi) mean(actual >= lo & actual <= hi)

#' Scores of forecasts under plans (F2) against E7, the expected weekly sales
#' of each plan in the world: by plan, weekly MASE against E7 (where
#' the scale is the seasonal naive error of `train`, lag m), MAPE, the share
#' of E7's weeks inside the 80% and 95% intervals, and the year's totals.
#' `f2`: forecasts (plan, week, mean, lo80, hi80, lo95, hi95) with column e7.
plan_forecast_scores <- function(f2, train, m = 52) {
  do.call(rbind, lapply(split(f2, f2$plan), function(x) {
    tibble::tibble(plan = x$plan[1], n_weeks = nrow(x), mase_e7 = mase(x$e7, x$mean, train, m),
                   mape_vs_e7 = mean(abs(x$mean - x$e7) / x$e7),
                   coverage80_e7 = interval_coverage(x$e7, x$lo80, x$hi80),
                   coverage95_e7 = interval_coverage(x$e7, x$lo95, x$hi95),
                   total_forecast = sum(x$mean), total_e7 = sum(x$e7))
  }))
}
