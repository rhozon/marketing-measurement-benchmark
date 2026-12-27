# M2: ridge regression with geometric adstock, Hill saturation and a
# hyperparameter search, by Robyn (its search runs Python's nevergrad through
# reticulate). National weekly data; affiliate enters by its spend, like M1
# (the naive version).

#' Fit M2 on the panel summed over UFs, weeks up to `fit_end`. Robyn's
#' hyperparameter bounds: alphas [0.5, 3], gammas [0.3, 1], thetas [0, 0.8]
#' for every channel; train_size [0.5, 0.8]; prophet trend, season and
#' holidays (Brazil); promotion depth as context. `iterations` x `trials`
#' models; the first Pareto front on (nrmse, decomp.rssd) is kept, and the
#' front model nearest the origin of the two criteria, each scaled to [0, 1]
#' over the front, is the selected one. `python`: the folder of the virtual
#' environment with nevergrad, always given by the caller. `seed` seeds
#' Robyn's R side and, through numpy, nevergrad: Robyn passes it to numpy
#' only as an integer, so it is made one here, and reticulate::py_set_seed
#' seeds Python's own generators too.
#' Returns an `mmm_fit` of type "robyn": each front model's
#' hyperparameters and coefficients, the data, and a check that the
#' transformations re-done here give Robyn's decomposition.
fit_robyn <- function(panel, fit_end = FIT_END, iterations = 2000, trials = 5, cores = 4, seed = 1,
                      python) {
  if (missing(python)) stop("fit_robyn needs `python`: the folder of the virtual environment with nevergrad")
  t0 <- proc.time()[["elapsed"]]
  reticulate::use_virtualenv(python, required = TRUE)
  seed <- as.integer(seed)
  reticulate::py_set_seed(seed)
  channels <- panel_channels(panel)
  all_weeks <- national_panel(panel)
  d <- all_weeks[all_weeks$week <= as.Date(fit_end), ]
  keep <- channels[vapply(channels, function(ch) sum(d[[paste0("spend_", ch)]]) >= MIN_SPEND, logical(1))]
  vars <- paste0("spend_", keep)
  dt <- data.frame(DATE = d$week, sales = d$sales, d[vars], promo_depth = d$promo_depth)
  hyper <- list()
  for (v in vars) {
    hyper[[paste0(v, "_alphas")]] <- c(0.5, 3)
    hyper[[paste0(v, "_gammas")]] <- c(0.3, 1)
    hyper[[paste0(v, "_thetas")]] <- c(0, 0.8)
  }
  hyper$train_size <- c(0.5, 0.8)
  holidays <- local({
    e <- new.env()
    utils::data("dt_prophet_holidays", package = "Robyn", envir = e)
    e$dt_prophet_holidays
  })
  ic <- suppressMessages(Robyn::robyn_inputs(
    dt_input = dt, dt_holidays = holidays, date_var = "DATE", dep_var = "sales", dep_var_type = "revenue",
    prophet_vars = c("trend", "season", "holiday"), prophet_country = "BR", context_vars = "promo_depth",
    paid_media_spends = vars, paid_media_vars = vars, window_start = format(min(d$week)),
    window_end = format(max(d$week)), adstock = "geometric", hyperparameters = hyper))
  om <- suppressMessages(Robyn::robyn_run(InputCollect = ic, iterations = iterations, trials = trials,
                                          ts_validation = FALSE, add_penalty_factor = FALSE, cores = cores,
                                          seed = seed, outputs = FALSE))
  trial_names <- grep("^trial[0-9]+$", names(om), value = TRUE)
  hyp <- do.call(rbind, lapply(trial_names, function(t) as.data.frame(om[[t]]$resultCollect$resultHypParam)))
  agg <- do.call(rbind, lapply(trial_names, function(t) as.data.frame(om[[t]]$resultCollect$xDecompAgg)))
  front <- pareto_front(hyp$nrmse, hyp$decomp.rssd)
  hyp_f <- hyp[front, ]
  scale01 <- function(v) if (diff(range(v)) > 0) (v - min(v)) / diff(range(v)) else 0 * v
  pick <- hyp_f$solID[which.min(sqrt(scale01(hyp_f$nrmse)^2 + scale01(hyp_f$decomp.rssd)^2))]
  models <- lapply(hyp_f$solID, function(id) {
    h <- hyp_f[hyp_f$solID == id, ]
    a <- agg[agg$solID == id, ]
    list(solID = id, nrmse = h$nrmse, decomp.rssd = h$decomp.rssd,
         theta = vapply(vars, function(v) h[[paste0(v, "_thetas")]], 0),
         alpha = vapply(vars, function(v) h[[paste0(v, "_alphas")]], 0),
         gamma = vapply(vars, function(v) h[[paste0(v, "_gammas")]], 0),
         coef = vapply(vars, function(v) a$coef[a$rn == v], 0),
         decomp = vapply(vars, function(v) a$xDecompAgg[a$rn == v], 0))
  })
  names(models) <- hyp_f$solID
  fit <- structure(list(method = "M2", type = "robyn", channels = keep, all_channels = channels,
                        models = models, selected = pick, fit_end = as.Date(fit_end), window = range(d$week),
                        spec = list(type = "robyn", iterations = iterations, trials = trials, seed = seed),
                        n_models = nrow(hyp), n_front = length(models)),
                   class = "mmm_fit")
  # the transformations re-done here against Robyn's own decomposition (fit window, observed spend);
  # a channel Robyn's ridge sets to zero has zero on both sides, so the error is over at least R$ 1
  chk <- vapply(models, function(m) {
    redo <- robyn_contrib(fit, m, all_weeks, d$week[1], max(d$week))
    max(abs(redo - m$decomp) / pmax(abs(m$decomp), 1))
  }, numeric(1))
  fit$check <- list(max_rel_error = max(chk), note = "re-done decomposition over Robyn's xDecompAgg, every front model")
  fit$diag <- tibble::tibble(rhat_max = NA_real_, ess_bulk_min = NA_real_, n_divergent = NA_integer_,
                             seconds = proc.time()[["elapsed"]] - t0, n_models = nrow(hyp),
                             n_front = length(models), decomp_check = max(chk))
  fit
}

# Indices of the first Pareto front (both criteria minimised).
pareto_front <- function(a, b) {
  which(vapply(seq_along(a), function(i) !any(a <= a[i] & b <= b[i] & (a < a[i] | b < b[i])), logical(1)))
}

# Sales (R$) each channel of model m brings by week of `weeks_panel` from
# `from` to `to`, summed, with spend `spend` (named list of national weekly
# vectors over weeks_panel$week; default the panel's). Robyn's geometric
# adstock runs from the first week of the data; the Hill inflexion is the
# fitted one (gamma x the largest adstocked spend in the fit window, observed).
robyn_contrib <- function(fit, m, weeks_panel, from, to, spend = NULL) {
  w <- weeks_panel$week
  in_fit <- w >= fit$window[1] & w <= fit$window[2]
  count <- w >= as.Date(from) & w <= as.Date(to)
  vapply(names(m$coef), function(v) {
    obs <- weeks_panel[[v]]
    x <- if (is.null(spend[[v]])) obs else spend[[v]]
    a_obs <- geometric_adstock(obs, m$theta[[v]])
    a <- geometric_adstock(x, m$theta[[v]])
    inflexion <- max(a_obs[in_fit]) * m$gamma[[v]]
    sat <- a^m$alpha[[v]] / (a^m$alpha[[v]] + inflexion^m$alpha[[v]])
    sum(m$coef[[v]] * sat[count])
  }, numeric(1))
}

geometric_adstock <- function(x, theta) as.numeric(stats::filter(x, theta, method = "recursive"))

# iROAS or mROAS over `window` for each front model: sales (counted to 8
# weeks after the window) between the panel's spend and the spend with the
# window's weeks times `mult_in`, over the spend changed.
robyn_ratio <- function(fit, panel, window, mult_in, all_weeks = TRUE) {
  window <- as.Date(window)
  p <- national_panel(panel)
  p <- p[p$week <= window[2] + 7 * 8, ]
  in_win <- p$week >= window[1] & p$week <= window[2]
  t(vapply(fit$models, function(m) {
    vapply(names(m$coef), function(v) {
      s <- p[[v]]
      s2 <- s
      if (all_weeks) s2 <- s * mult_in else s2[in_win] <- s[in_win] * mult_in
      changed <- abs(sum(s2[in_win] - s[in_win]))
      if (changed < MIN_SPEND) return(NA_real_)
      sp <- stats::setNames(list(s2), v)
      base <- robyn_contrib(fit, m, p, window[1], if (all_weeks) window[2] else window[2] + 56)[[v]]
      alt <- robyn_contrib(fit, m, p, window[1], if (all_weeks) window[2] else window[2] + 56, spend = sp)[[v]]
      abs(alt - base) / changed
    }, numeric(1))
  }, numeric(length(fit$models[[1]]$coef))))
}

robyn_rows <- function(fit, panel, vals, estimand, note) {
  do.call(rbind, lapply(fit$all_channels, function(ch) {
    v <- paste0("spend_", ch)
    if (!v %in% colnames(vals)) return(na_row(fit, estimand, ch))
    x <- vals[, v]
    sel <- x[fit$selected]
    if (!is.finite(sel)) return(na_row(fit, estimand, ch))
    tibble::tibble(method = fit$method, estimand = estimand, channel = ch, test_id = NA_character_,
                   value = sel, lo = min(x, na.rm = TRUE), hi = max(x, na.rm = TRUE), note = note)
  }))
}

#' iROAS of M2 over `window`: the selected model's sales lost with the
#' window's spend set to zero (counted to 8 weeks after), over that spend;
#' lo and hi are the range (smallest to largest) over the Pareto-front models,
#' not a confidence interval.
robyn_iroas <- function(fit, panel, window) {
  vals <- robyn_ratio(fit, panel, window, 0, all_weeks = FALSE)
  robyn_rows(fit, panel, vals, "E1", sprintf("iROAS %s to %s; lo/hi: range over %d Pareto-front models, not a confidence interval",
                                              window[1], window[2], length(fit$models)))
}

#' mROAS of M2: 10% more spend in every week, sales and spend in `window`.
robyn_mroas <- function(fit, panel, step = 0.10, window = c("2024-01-01", "2024-12-30")) {
  vals <- robyn_ratio(fit, panel, window, 1 + step, all_weeks = TRUE)
  robyn_rows(fit, panel, vals, "E2", sprintf("mROAS: %g%% more spend in every week, %s to %s; lo/hi: range over %d Pareto-front models, not a confidence interval",
                                              100 * step, window[1], window[2], length(fit$models)))
}
