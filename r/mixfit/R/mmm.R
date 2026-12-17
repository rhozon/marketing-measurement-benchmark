# Marketing mix models: specs, fits (M1 by lm, M3 to M6 by inst/stan/mmm.stan),
# iROAS and the response to a budget.

FIT_END <- "2024-12-30"   # last week of the fit window; 2025 is held out
FOURIER_PAIRS <- 3L
STUDENT_NU <- 5

#' Specification of a Stan MMM.
#'
#' hier = FALSE fits the panel summed over UFs (M3); hier = TRUE fits UFs with
#' partial pooling of each channel's effect (M4). `controls` are panel columns
#' entering the log base as logs, centred by UF (M5: brand_queries, pmc_demand).
#' `roi_prior` is a tibble (channel, mean, sd) of iROAS priors (M6).
mmm_spec <- function(hier = FALSE, controls = character(), roi_prior = NULL, max_lag = 8L) {
  if (!is.null(roi_prior)) stopifnot(all(c("channel", "mean", "sd") %in% names(roi_prior)))
  structure(list(hier = isTRUE(hier), controls = as.character(controls),
                 roi_prior = roi_prior, max_lag = as.integer(max_lag)),
            class = "mmm_spec")
}

method_label <- function(spec) {
  if (!spec$hier) return("M3")
  if (!is.null(spec$roi_prior) && nrow(spec$roi_prior) > 0) return("M6")
  if (length(spec$controls) > 0) return("M5")
  "M4"
}

# Calendar terms shared by M1 and the Stan base: trend (years from the middle
# of the window), Fourier pairs on a 365.25-day year, event dummies (ev_*
# columns, national) and the promotion depth.
base_terms <- function(d, weeks) {
  first <- match(weeks, d$week)
  yrs <- as.numeric(weeks - weeks[1]) / 365.25
  fourier <- do.call(cbind, lapply(seq_len(FOURIER_PAIRS), function(k) {
    cbind(sin(2 * pi * k * yrs), cos(2 * pi * k * yrs))
  }))
  colnames(fourier) <- paste0(rep(c("sin", "cos"), FOURIER_PAIRS), rep(seq_len(FOURIER_PAIRS), each = 2))
  ev <- grep("^ev_", names(d), value = TRUE)
  holidays <- matrix(0, length(weeks), length(ev), dimnames = list(NULL, ev))
  for (e in ev) holidays[, e] <- d[[e]][first]
  holidays <- holidays[, colSums(holidays) > 0, drop = FALSE]
  promo <- if ("promo_depth" %in% names(d)) d$promo_depth[first] else rep(0, length(weeks))
  list(trend = as.numeric(weeks - mean(weeks)) / 365.25, fourier = fourier,
       holidays = holidays, promo = promo)
}

# U x T matrix of a panel column (rows: ufs, columns: weeks)
wide <- function(d, v, ufs, weeks) {
  m <- matrix(NA_real_, length(ufs), length(weeks))
  m[cbind(match(d$uf, ufs), match(d$week, weeks))] <- d[[v]]
  if (anyNA(m)) stop("panel is not a complete UF x week grid for ", v)
  m
}

# Stan data and what iROAS and response need later.
mmm_data <- function(panel, spec, fit_end = FIT_END) {
  channels <- panel_channels(panel)
  d <- panel[panel$week <= as.Date(fit_end), ]
  if (!spec$hier) d <- national_panel(d)
  ufs <- sort(unique(d$uf))
  weeks <- sort(unique(d$week))
  U <- length(ufs)
  T <- length(weeks)
  L <- spec$max_lag
  sales <- wide(d, "sales", ufs, weeks)
  y_scale <- mean(sales)
  y <- sales / y_scale
  x <- list()
  xbar <- matrix(0, length(channels), U)
  pad <- matrix(0, length(channels), U)
  spend <- numeric(length(channels))
  for (c in seq_along(channels)) {
    s <- wide(d, paste0("spend_", channels[c]), ufs, weeks)
    xbar[c, ] <- rowMeans(s)
    xt <- s / ifelse(xbar[c, ] > 0, xbar[c, ], 1)
    pad[c, ] <- rowMeans(xt[, seq_len(min(13L, T)), drop = FALSE])
    x[[c]] <- cbind(matrix(pad[c, ], U, L), xt)
    spend[c] <- sum(s)
  }
  b <- base_terms(d, weeks)
  ctrl <- lapply(spec$controls, function(v) {
    lv <- log(pmax(wide(d, v, ufs, weeks), 1e-9))
    lv <- lv - rowMeans(lv)
    s <- stats::sd(as.vector(lv))
    if (s > 0) lv / s else lv
  })
  pr <- spec$roi_prior
  hp <- if (is.null(pr)) rep(0L, length(channels)) else as.integer(channels %in% pr$channel)
  pm <- if (is.null(pr)) rep(0, length(channels)) else pr$mean[match(channels, pr$channel)]
  ps <- if (is.null(pr)) rep(1, length(channels)) else pr$sd[match(channels, pr$channel)]
  if (!is.null(pr) && !all(pr$channel %in% channels)) stop("roi_prior names channels not in the panel")
  stan <- list(
    U = U, T = T, C = length(channels), L = L, hier = as.integer(spec$hier),
    x = x, xbar = xbar / y_scale, spend = spend / y_scale,
    y = lapply(seq_len(U), function(u) y[u, ]), size = rowMeans(y),
    trend = b$trend, K = ncol(b$fourier), fourier = b$fourier,
    H = ncol(b$holidays), holidays = b$holidays, promo = b$promo,
    P = length(ctrl), ctrl = ctrl,
    has_prior = hp, prior_mean = ifelse(hp == 1, pm, 0), prior_sd = ifelse(hp == 1, ps, 1),
    nu = STUDENT_NU, grainsize = 1L
  )
  list(stan = stan, meta = list(channels = channels, ufs = ufs, weeks = weeks, L = L,
                                hier = spec$hier, xbar = xbar, pad = pad, x = x))
}

# The compiled program. The source is copied to a user cache outside the repo
# (no spaces in the path, executable kept out of the synced folder) and compiled with
# threading for reduce_sum; it is recompiled only when the source changes.
mmm_model <- function() {
  src <- system.file("stan", "mmm.stan", package = "mixfit")
  if (!nzchar(src)) stop("mmm.stan not found in the mixfit package")
  dir <- file.path(tools::R_user_dir("mixfit", "cache"), "stan")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  dst <- file.path(dir, "mmm.stan")
  if (!file.exists(dst) || !identical(readLines(src, warn = FALSE), readLines(dst, warn = FALSE))) {
    file.copy(src, dst, overwrite = TRUE)
  }
  cmdstanr::cmdstan_model(dst, cpp_options = list(stan_threads = TRUE), quiet = TRUE)
}

#' Fit a Stan MMM (M3 to M6). iter counts warmup and sampling (half each).
fit_mmm <- function(panel, spec, chains = 4, iter = 1000, threads = 2, seed, fit_end = FIT_END) {
  dat <- mmm_data(panel, spec, fit_end)
  mod <- mmm_model()
  t0 <- proc.time()[["elapsed"]]
  fit <- mod$sample(data = dat$stan, chains = chains, parallel_chains = chains,
                    threads_per_chain = threads, iter_warmup = iter %/% 2,
                    iter_sampling = iter %/% 2, seed = seed, refresh = 0,
                    show_messages = FALSE, show_exceptions = FALSE)
  seconds <- proc.time()[["elapsed"]] - t0
  summ <- fit$summary(variables = NULL, "rhat", "ess_bulk")
  diag <- tibble::tibble(
    rhat_max = max(summ$rhat, na.rm = TRUE),
    ess_bulk_min = min(summ$ess_bulk, na.rm = TRUE),
    n_divergent = sum(fit$diagnostic_summary("divergences", quiet = TRUE)$num_divergent),
    seconds = seconds
  )
  draws <- posterior::as_draws_df(fit$draws(c("iroas", "beta", "decay", "kappa", "slope", "beta_u", "sigma")))
  structure(list(draws = draws, spec = spec, diag = diag, method = method_label(spec),
                 channels = dat$meta$channels, meta = dat$meta, type = "stan",
                 cache = new.env(parent = emptyenv())),
            class = "mmm_fit")
}

#' M1: log-log regression of national weekly sales on log(1 + spend) with
#' trend, Fourier seasonality, calendar events and promotion depth, by lm.
fit_loglog <- function(panel, fit_end = FIT_END) {
  channels <- panel_channels(panel)
  d <- national_panel(panel[panel$week <= as.Date(fit_end), ])
  b <- base_terms(d, d$week)
  X <- data.frame(trend = b$trend, b$fourier, b$holidays, promo = b$promo)
  for (c in channels) X[[paste0("log_spend_", c)]] <- log1p(d[[paste0("spend_", c)]])
  X$log_sales <- log(d$sales)
  m <- stats::lm(log_sales ~ ., data = X)
  structure(list(lm = m, spec = list(type = "loglog"), method = "M1", channels = channels,
                 type = "loglog",
                 diag = tibble::tibble(rhat_max = NA_real_, ess_bulk_min = NA_real_,
                                       n_divergent = NA_integer_, seconds = NA_real_)),
            class = "mmm_fit")
}

MIN_SPEND <- 1000

iroas_est <- function(fit, channel, draws_or_est, lo = NULL, hi = NULL, spend, window) {
  note <- sprintf("iROAS %s to %s", window[1], window[2])
  if (spend < MIN_SPEND) {
    return(tibble::tibble(method = fit$method, estimand = "E1", channel = channel, test_id = NA_character_,
                          value = NA_real_, lo = NA_real_, hi = NA_real_, note = "spend too small"))
  }
  if (is.null(lo)) {
    q <- stats::quantile(draws_or_est, c(0.025, 0.975), names = FALSE)
    value <- mean(draws_or_est)
    lo <- q[1]
    hi <- q[2]
  } else {
    value <- draws_or_est
  }
  tibble::tibble(method = fit$method, estimand = "E1", channel = channel, test_id = NA_character_,
                 value = value, lo = lo, hi = hi, note = note)
}

#' iROAS of each channel over `window` (two dates): sales lost when the
#' channel's spend in the window is set to zero, counted to max_lag weeks after
#' the window, over its spend in the window. M1 reads iROAS off the elasticity:
#' elasticity x sales / spend in the window (a log-log model has no zero-spend
#' counterfactual).
mmm_iroas <- function(fit, panel, window) {
  window <- as.Date(window)
  if (identical(fit$type, "loglog")) return(loglog_iroas(fit, panel, window))
  meta <- fit$meta
  L <- meta$L
  p <- if (meta$hier) panel else national_panel(panel)
  p <- p[p$uf %in% meta$ufs & p$week <= window[2] + 7 * L, ]
  weeks <- sort(unique(p$week))
  in_window <- weeks >= window[1] & weeks <= window[2]
  cols <- which(weeks >= window[1]) + L          # counted weeks, in padded columns
  rows <- lapply(seq_along(meta$channels), function(c) {
    ch <- meta$channels[c]
    s <- wide(p, paste0("spend_", ch), meta$ufs, weeks)
    spend <- sum(s[, in_window])
    on <- cbind(matrix(meta$pad[c, ], nrow(s), L), s / ifelse(meta$xbar[c, ] > 0, meta$xbar[c, ], 1))
    off <- on
    off[, which(in_window) + L] <- 0
    gain <- media_contrib(fit, c, on, cols) - media_contrib(fit, c, off, cols)
    iroas_est(fit, ch, gain / spend, spend = spend, window = window)
  })
  do.call(rbind, rows)
}

# Sales (R$) channel c brings over columns `cols` of xt (U x weeks, spend over
# xbar), one value per draw. Columns before `cols` serve as adstock lags.
media_contrib <- function(fit, c, xt, cols) {
  dr <- fit$draws
  a <- adstock_draws(fit, c, xt, cols)
  h <- stats::plogis(dr[[sprintf("slope[%d]", c)]] * (log(a + 1e-9) - log(dr[[sprintf("kappa[%d]", c)]])))
  factor <- uf_factor(fit, c)[, rep(seq_len(nrow(xt)), each = length(cols)), drop = FALSE]
  as.vector((h * factor) %*% rep(1, ncol(h)))
}

# Geometric adstock (weights normalised to sum 1) of xt at columns `cols`, by
# draw: a draws x (U * length(cols)) matrix, UF-major.
adstock_draws <- function(fit, c, xt, cols) {
  L <- fit$meta$L
  w <- outer(fit$draws[[sprintf("decay[%d]", c)]], 0:L, `^`)
  w <- w / rowSums(w)
  xlag <- do.call(rbind, lapply(0:L, function(l) as.vector(t(xt[, cols - l, drop = FALSE]))))
  w %*% xlag
}

# beta[c,u] x xbar[c,u] by draw (draws x U): R$ a UF gets per unit of saturation.
uf_factor <- function(fit, c) {
  dr <- fit$draws
  U <- length(fit$meta$ufs)
  b <- vapply(seq_len(U), function(u) dr[[sprintf("beta_u[%d,%d]", c, u)]], numeric(nrow(dr)))
  sweep(matrix(b, nrow(dr), U), 2, fit$meta$xbar[c, ], `*`)
}

loglog_iroas <- function(fit, panel, window) {
  d <- national_panel(panel)
  d <- d[d$week >= window[1] & d$week <= window[2], ]
  ci <- stats::confint(fit$lm, level = 0.95)
  rows <- lapply(fit$channels, function(ch) {
    term <- paste0("log_spend_", ch)
    spend <- sum(d[[paste0("spend_", ch)]])
    ratio <- sum(d$sales) / spend
    iroas_est(fit, ch, stats::coef(fit$lm)[[term]] * ratio,
              lo = ci[term, 1] * ratio, hi = ci[term, 2] * ratio, spend = spend, window = window)
  })
  do.call(rbind, rows)
}

#' Incremental sales (R$) of one year at a budget: `spend` is a named vector of
#' annual spend by channel. Each channel keeps the weekly and UF pattern of the
#' last 52 weeks of the fit window, scaled to its new total; sales are counted
#' against no media at all. Returns a draws x 1 matrix.
mmm_response <- function(fit, spend) {
  if (!identical(fit$type, "stan")) stop("mmm_response needs a Stan fit")
  ref <- response_reference(fit)
  stopifnot(all(names(spend) %in% fit$channels))
  total <- 0
  for (ch in names(spend)) {
    r <- ref[[ch]]
    m <- spend[[ch]] / r$total
    if (m <= 0) next
    h <- stats::plogis(r$slope * (log(m) + r$log_a - r$log_kappa))
    total <- total + as.vector((h * r$factor) %*% rep(1, ncol(h)))
  }
  matrix(total, ncol = 1)
}

# Per channel: log adstock of the reference year by draw (adstock is linear in
# a common scale of spend, so a budget only shifts it), the R$ factor per draw
# and UF, and the reference spend. Cached in the fit.
response_reference <- function(fit) {
  if (!is.null(fit$cache$ref)) return(fit$cache$ref)
  meta <- fit$meta
  dr <- fit$draws
  T <- length(meta$weeks)
  L <- meta$L
  cols <- (T - 51L):T + L                              # last 52 weeks, in padded columns
  U <- length(meta$ufs)
  ref <- list()
  for (c in seq_along(meta$channels)) {
    x <- meta$x[[c]]
    a <- adstock_draws(fit, c, x, cols)
    factor <- uf_factor(fit, c)[, rep(seq_len(U), each = length(cols)), drop = FALSE]
    ref[[meta$channels[c]]] <- list(
      log_a = log(a + 1e-9), slope = dr[[sprintf("slope[%d]", c)]],
      log_kappa = log(dr[[sprintf("kappa[%d]", c)]]), factor = factor,
      total = sum(meta$xbar[c, ] * rowSums(x[, cols, drop = FALSE]))
    )
  }
  assign("ref", ref, envir = fit$cache)
  ref
}
