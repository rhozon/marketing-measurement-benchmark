# What is read from a fitted MMM: iROAS and marginal ROAS, response curves, a test's cell
# iROAS, the sales decomposition and the response to a budget.

# One estimate row: the posterior mean and the `level` interval of the draws
# `v`, or (with lo and hi given) a point and its interval.
est_row <- function(fit, estimand, channel, v, lo = NULL, hi = NULL, level = 0.95, note = NA_character_) {
  if (is.null(lo)) {
    q <- stats::quantile(v, c(1 - level, 1 + level) / 2, names = FALSE)
    value <- mean(v)
    lo <- q[1]
    hi <- q[2]
  } else {
    value <- v
  }
  tibble::tibble(method = fit$method, estimand = estimand, channel = channel, test_id = NA_character_,
                 value = value, lo = lo, hi = hi, note = note)
}

na_row <- function(fit, estimand, channel, note = "spend too small") {
  tibble::tibble(method = fit$method, estimand = estimand, channel = channel, test_id = NA_character_,
                 value = NA_real_, lo = NA_real_, hi = NA_real_, note = note)
}

iroas_est <- function(fit, channel, draws_or_est, lo = NULL, hi = NULL, spend, window, level = 0.95) {
  if (!is.finite(spend) || spend < MIN_SPEND) return(na_row(fit, "E1", channel))
  est_row(fit, "E1", channel, draws_or_est, lo, hi, level, sprintf("iROAS %s to %s", window[1], window[2]))
}

# The panel a fit reads (UF or national), its UFs, up to `last` (a date).
fit_panel <- function(fit, panel, last) {
  meta <- fit$meta
  p <- if (meta$hier) panel else national_panel(panel)
  p[p$uf %in% meta$ufs & p$week <= as.Date(last), ]
}

#' iROAS of each channel over `window` (two dates): sales lost when the
#' channel's spend in the window is set to zero, counted to max_lag weeks after
#' the window, over its spend in the window (for a channel paid by sale,
#' the commission rate times the sales the platform attributes to
#' it, cost_wide). For a channel in the brand queries equation
#' the sales lost include the base falling through brand queries
#' (lost_sales). M1 reads iROAS off the elasticity: elasticity x sales /
#' spend in the window (a log-log model has no zero-spend counterfactual).
#' A channel left out of the model for lack of spend (meta$dropped), or with
#' spend below MIN_SPEND in the window, is NA with the note "spend too small".
#' A prior-only channel gives its prior draws with the note
#' PRIOR_ONLY_NOTE: its response is linear, so its iROAS is its iROAS draw.
#' `level`: coverage of the interval (lo, hi).
mmm_iroas <- function(fit, panel, window, level = 0.95) {
  window <- as.Date(window)
  if (inherits(fit, "mmm_failed")) return(failed_rows(fit, "E1"))
  if (identical(fit$type, "loglog")) return(loglog_iroas(fit, panel, window, level))
  if (identical(fit$type, "robyn")) return(robyn_iroas(fit, panel, window))
  meta <- fit$meta
  L <- meta$L
  p <- fit_panel(fit, panel, window[2] + 7 * L)
  weeks <- sort(unique(p$week))
  in_window <- weeks >= window[1] & weeks <= window[2]
  cols <- which(weeks >= window[1]) + L          # counted weeks, in padded columns
  rows <- lapply(fit_channels(fit), function(ch) {
    if (ch %in% meta$dropped) return(na_row(fit, "E1", ch))
    spend <- sum(channel_cost(meta, ch, p, weeks)[, in_window])
    if (spend < MIN_SPEND) return(na_row(fit, "E1", ch))
    if (ch %in% prior_only_channels(fit)) {
      return(est_row(fit, "E1", ch, prior_iroas(fit, ch), level = level, note = PRIOR_ONLY_NOTE))
    }
    c <- model_channel(fit, ch)
    on <- channel_x(meta, c, p, weeks)
    off <- on
    off[, which(in_window) + L] <- 0
    gain <- lost_sales(fit, c, on, off, cols, p, weeks)
    iroas_est(fit, ch, gain / spend, spend = spend, window = window, level = level)
  })
  do.call(rbind, rows)
}

# Every channel of the panel a fit was given, those left out of the model too.
fit_channels <- function(fit) if (is.null(fit$all_channels)) fit$channels else fit$all_channels

# Index of channel `ch` among the model's channels; an error for a channel the
# fit does not know (callers handle dropped and prior-only channels first).
model_channel <- function(fit, ch) {
  c <- match(ch, fit$meta$channels)
  if (is.na(c)) stop("channel not in the fit: ", ch)
  c
}

#' Marginal ROAS (E2) of each channel: the sales in `window` that `step` more
#' of the channel's buying in every week brings (its spend or exposure times
#' 1 + step in every week, the lags before the window too, as E2 of the
#' truth), over the spend it adds in the window (step x the window's cost).
#' Through brand queries too for a channel in their equation, the panel
#' holding the lower arm. Spend added below MIN_SPEND, or a channel left out
#' of the model for lack of spend, is NA with the note "spend too small"; a
#' failed fit is NA. A prior-only channel is linear: its marginal
#' ROAS is its iROAS draw, with the note PRIOR_ONLY_NOTE.
#' M1 uses its elasticity (constant elasticity: marginal equals average
#' return per unit of elasticity); Robyn (M2) its own response curves.
mmm_mroas <- function(fit, panel, step = 0.10, window = c("2024-01-01", "2024-12-30"), level = 0.95) {
  window <- as.Date(window)
  if (inherits(fit, "mmm_failed")) return(failed_rows(fit, "E2"))
  note <- sprintf("mROAS: %g%% more buying in every week; sales and spend %s to %s", 100 * step, window[1], window[2])
  if (identical(fit$type, "loglog")) {
    out <- loglog_iroas(fit, panel, window, level)
    out$estimand <- "E2"
    out$note[!is.na(out$value)] <- paste(note, "(constant elasticity)")
    return(out)
  }
  if (identical(fit$type, "robyn")) return(robyn_mroas(fit, panel, step, window))
  meta <- fit$meta
  L <- meta$L
  p <- fit_panel(fit, panel, window[2])
  weeks <- sort(unique(p$week))
  in_window <- weeks >= window[1] & weeks <= window[2]
  rows <- lapply(fit_channels(fit), function(ch) {
    if (ch %in% meta$dropped) return(na_row(fit, "E2", ch))
    d_spend <- step * sum(channel_cost(meta, ch, p, weeks)[, in_window])
    if (d_spend < MIN_SPEND) return(na_row(fit, "E2", ch))
    if (ch %in% prior_only_channels(fit)) {
      return(est_row(fit, "E2", ch, prior_iroas(fit, ch), level = level, note = PRIOR_ONLY_NOTE))
    }
    c <- model_channel(fit, ch)
    x <- channel_x(meta, c, p, weeks)
    gain <- lost_sales(fit, c, (1 + step) * x, x, which(in_window) + L, p, weeks, obs = x)
    est_row(fit, "E2", ch, gain / d_spend, level = level, note = note)
  })
  do.call(rbind, rows)
}

#' Response curves (E3) by draw: the sales in `window` with each channel's
#' buying times `mult` in every week minus with the channel off in every
#' week (steady state, as E3 of the truth), through brand queries too, the
#' panel holding mult 1. Returns tibble(channel, mult, draw, incr, spend),
#' spend being the window's cost times mult; NA incr for a channel left out
#' of the model for lack of spend or a failed fit. A prior-only channel
#' is the straight line mult x cost x its iROAS draw.
mmm_curve <- function(fit, panel, grid = seq(0, 2, by = 0.2), window = c("2024-01-01", "2024-12-30")) {
  window <- as.Date(window)
  na_curve <- function(ch, cost) {
    tibble::tibble(channel = ch, mult = grid, draw = NA_integer_, incr = NA_real_, spend = grid * cost)
  }
  if (inherits(fit, "mmm_failed") || !identical(fit$type, "stan")) {
    return(do.call(rbind, lapply(fit_channels(fit), na_curve, cost = NA_real_)))
  }
  meta <- fit$meta
  L <- meta$L
  p <- fit_panel(fit, panel, window[2])
  weeks <- sort(unique(p$week))
  in_window <- weeks >= window[1] & weeks <= window[2]
  cols <- which(in_window) + L
  n <- nrow(fit$draws)
  out <- lapply(fit_channels(fit), function(ch) {
    if (ch %in% meta$dropped) return(na_curve(ch, sum(p[[paste0("spend_", ch)]][p$week >= window[1]])))
    cost <- sum(channel_cost(meta, ch, p, weeks)[, in_window])
    if (ch %in% prior_only_channels(fit)) {
      v <- prior_iroas(fit, ch)
      return(do.call(rbind, lapply(grid, function(m) {
        tibble::tibble(channel = ch, mult = m, draw = seq_len(n), incr = m * cost * v, spend = m * cost)
      })))
    }
    c <- model_channel(fit, ch)
    x <- channel_x(meta, c, p, weeks)
    do.call(rbind, lapply(grid, function(m) {
      incr <- if (m == 0) numeric(n) else lost_sales(fit, c, m * x, 0 * x, cols, p, weeks, obs = x)
      tibble::tibble(channel = ch, mult = m, draw = seq_len(n), incr = incr, spend = m * cost)
    }))
  })
  do.call(rbind, out)
}

#' Total iROAS of channel `test$channel` over an experiment's cells, by draw:
#' the sales between the test's two arms in its
#' UFs (`test$ufs`) and weeks (`test$start` to `test$end`), through brand
#' queries too for a channel in their equation, over the spend changed. The
#' arms are those of test_arms: a test not in the panel (the default, scale
#' 0: the channel switched off there) or one the panel holds (`applied`, with
#' `scale`, `controls` and `pre_mask`). For a fit with brand queries this is
#' what the experiment's calibration term and iroas_cell refer to.
#' Cells whose spend changed is below MIN_SPEND, or a channel left out of the
#' model for lack of spend, give NA draws with the attribute note "spend too
#' small", never a division by (nearly) zero. A prior-only channel
#' gives its iROAS draws (linear response) with the note PRIOR_ONLY_NOTE.
mmm_cell_iroas <- function(fit, panel, test) {
  if (!identical(fit$type, "stan")) stop("mmm_cell_iroas needs a Stan fit")
  meta <- fit$meta
  L <- meta$L
  too_small <- structure(rep(NA_real_, nrow(fit$draws)), note = "spend too small")
  if (test$channel %in% meta$dropped) return(too_small)
  prior_only <- test$channel %in% prior_only_channels(fit)
  c <- if (prior_only) NA_integer_ else model_channel(fit, test$channel)
  p <- fit_panel(fit, panel, test$end)
  weeks <- sort(unique(p$week))
  rows <- if (meta$hier) match(unlist(test$ufs), meta$ufs) else 1L
  if (anyNA(rows)) stop("the test names UFs not in the fit")
  a_s <- test_arms(channel_cost(meta, test$channel, p, weeks), test, meta$ufs, weeks, rows)
  changed <- sum(a_s$high - a_s$low)
  if (!is.finite(changed) || changed < MIN_SPEND) return(too_small)
  if (prior_only) return(structure(prior_iroas(fit, test$channel), note = PRIOR_ONLY_NOTE))
  a_x <- test_arms(wide(p, meta$driver[[c]], meta$ufs, weeks), test, meta$ufs, weeks, rows)
  norm <- ifelse(meta$xnorm[c, ] > 0, meta$xnorm[c, ], 1)
  padded <- function(m) cbind(matrix(meta$pad[c, ], nrow(m), L), m / norm)
  high <- padded(a_x$high)
  low <- padded(a_x$low)
  lost_sales(fit, c, high, low, a_x$cols + L, p, weeks, obs = if (a_x$up) low else NULL) / changed
}

# Sales (R$) by draw between channel c at `on` and at `off` (U x padded
# weeks, driver over xnorm; L padding columns, then the weeks `weeks` of
# panel p), counted at padded columns `cols`. The direct term is the media
# curve difference times beta[c,u] x xbar[c,u]. For a channel in the brand
# queries equation brand queries move by gamma[c] x the curve
# difference from what the panel holds (`obs`, by default `on`; their noise
# held), and the base, exp(log_base) as observed, by exp(b x gamma[c] x (h -
# h_obs)): the lift is exp(log_base) x (exp(b gamma (h_on - h_obs)) - exp(b
# gamma (h_off - h_obs))), which is exp(log_base) x (1 - exp(-b gamma (h_on -
# h_off))) when the panel holds `on` (the mirror formula when it holds the other arm).
lost_sales <- function(fit, c, on, off, cols, p, weeks, obs = NULL) {
  h_on <- curve_draws(fit, c, on, cols)
  h_off <- curve_draws(fit, c, off, cols)
  dh <- h_on - h_off
  factor <- uf_factor(fit, c)[, rep(seq_len(nrow(on)), each = length(cols)), drop = FALSE]
  gain <- as.vector((dh * factor) %*% rep(1, ncol(dh)))
  med <- fit$meta$med
  if (!is.null(med) && c %in% med$channels) {
    lb <- log_base_draws(fit, base_design(fit, p, weeks[cols - fit$meta$L]))
    bg <- fit$draws[[sprintf("ctrl_coef[%d]", med$p)]] * fit$draws[[sprintf("gamma[%d]", c)]]
    lift <- if (is.null(obs)) {
      exp(lb) * -expm1(-bg * dh)
    } else {
      h_obs <- curve_draws(fit, c, obs, cols)
      exp(lb) * (exp(bg * (h_on - h_obs)) - exp(bg * (h_off - h_obs)))
    }
    gain <- gain + fit$meta$y_scale * as.vector(lift %*% rep(1, ncol(dh)))
  }
  gain
}

#' Sales decomposition by draw over the fit window (national, by week): each
#' channel's direct term plus its share of the base lift through brand
#' queries (gamma_c x h_c over the sum of gamma x h), and the base
#' without media. The channels add up, draw by draw, to the predicted sales
#' minus the predicted sales with every channel off. `n_draws` draws taken
#' evenly. Returns weeks, channels (draws x weeks by channel) and base. A
#' prior-only channel has no level: its sales sit in the base,
#' not separable from it; `not_separable` names it with PRIOR_ONLY_NOTE (over
#' the fit window its plan is its reference, so its change term is zero).
mmm_decomp_draws <- function(fit, panel = NULL, n_draws = 1000) {
  if (!identical(fit$type, "stan")) stop("mmm_decomp needs a Stan fit")
  fit <- thin_fit(fit, n_draws)
  meta <- fit$meta
  U <- length(meta$ufs)
  T <- length(meta$weeks)
  cols <- seq_len(T) + meta$L
  by_week <- kronecker(matrix(1, U, 1), diag(T))    # UF-major cells to weeks
  lb <- log_base_draws(fit, meta$design)
  h <- lapply(seq_along(meta$channels), function(c) curve_draws(fit, c, meta$x[[c]], cols))
  parts <- lapply(seq_along(meta$channels), function(c) {
    h[[c]] * uf_factor(fit, c)[, rep(seq_len(U), each = T), drop = FALSE]
  })
  base <- meta$y_scale * exp(lb)
  if (!is.null(meta$med)) {
    b <- fit$draws[[sprintf("ctrl_coef[%d]", meta$med$p)]]
    gh <- lapply(meta$med$channels, function(c) fit$draws[[sprintf("gamma[%d]", c)]] * h[[c]])
    eta <- Reduce(`+`, gh)
    base <- meta$y_scale * exp(lb - b * eta)
    lift <- base * expm1(b * eta)
    share_of <- function(g) ifelse(eta == 0, 0, g / eta)
    for (k in seq_along(meta$med$channels)) {
      c <- meta$med$channels[k]
      parts[[c]] <- parts[[c]] + lift * share_of(gh[[k]])
    }
  }
  po <- prior_only_channels(fit)
  list(weeks = meta$weeks, channels = stats::setNames(lapply(parts, function(m) m %*% by_week), meta$channels),
       base = base %*% by_week, not_separable = stats::setNames(rep(PRIOR_ONLY_NOTE, length(po)), po))
}

#' Sales decomposition (spec section 6.5): mean and `level` interval by week of
#' each channel's contribution and of the base without media (channel
#' "base"), national, over the fit window. tibble(week, channel, mean, lo, hi),
#' with attribute not_separable: prior-only channels, whose sales are in the
#' base. A failed fit gives NA rows (week NA) with attribute note
#' "fit failed: ...".
mmm_decomp <- function(fit, panel = NULL, level = 0.90, n_draws = 1000) {
  if (inherits(fit, "mmm_failed")) {
    out <- tibble::tibble(week = as.Date(NA), channel = c(fit$all_channels, "base"), mean = NA_real_,
                          lo = NA_real_, hi = NA_real_)
    attr(out, "note") <- paste("fit failed:", fit$error)
    return(out)
  }
  dd <- mmm_decomp_draws(fit, panel, n_draws)
  q <- c(1 - level, 1 + level) / 2
  one <- function(name, m) {
    tibble::tibble(week = dd$weeks, channel = name, mean = colMeans(m),
                   lo = apply(m, 2, stats::quantile, q[1], names = FALSE),
                   hi = apply(m, 2, stats::quantile, q[2], names = FALSE))
  }
  out <- do.call(rbind, c(Map(one, names(dd$channels), dd$channels), list(one("base", dd$base))))
  attr(out, "not_separable") <- dd$not_separable
  out
}

#' Response curves by draw for the optimizer and the app: `n` draws taken
#' evenly; for each channel, the incremental sales of the reference year
#' (response_reference) with that channel's spend times each `grid`
#' multiplier and the others at the reference, minus the same with that
#' channel off. Returns method, grid, reference_spend, n_draws and curves
#' (by channel, a draws x grid matrix).
mmm_response_draws <- function(fit, n = 400, grid = seq(0, 2, by = 0.05)) {
  sub <- thin_fit(fit, n)
  K <- response_kernel(sub)
  ref <- K$ref_total
  ones <- stats::setNames(rep(1, length(ref)), names(ref))
  curves <- lapply(names(ref), function(ch) {
    off <- replace(ones, ch, 0)
    v0 <- kernel_value(K, off)
    vapply(grid, function(g) kernel_value(K, replace(ones, ch, g)) - v0, numeric(nrow(sub$draws)))
  })
  list(method = fit$method, grid = grid, reference_spend = ref, n_draws = nrow(sub$draws),
       curves = stats::setNames(curves, names(ref)))
}

#' The fit with its response reference year restored where geo tests ran
#' (`tests`: list of tests already in the panel, with channel, ufs, start,
#' end, scale and, for switch-offs, controls and pre_mask): each test's
#' cells take the planned arm (test_arms), so a plan scales the team's usual
#' weekly and UF pattern, not one with a test's hole or boost in it.
with_reference <- function(fit, panel, tests) {
  if (!identical(fit$type, "stan")) return(fit)
  meta <- fit$meta
  d <- fit_panel(fit, panel, max(meta$weeks))
  ref_x <- meta$x
  for (t in tests) {
    c <- match(t$channel, meta$channels)
    if (is.na(c) || !meta$hier) next
    t$applied <- TRUE
    a <- test_arms(wide(d, meta$driver[[c]], meta$ufs, meta$weeks), t, meta$ufs, meta$weeks)
    planned <- if (a$up) a$high else a$low
    keep <- ref_x[[c]][, seq_len(meta$L), drop = FALSE]
    ref_x[[c]] <- cbind(keep, planned / ifelse(meta$xnorm[c, ] > 0, meta$xnorm[c, ], 1))
  }
  fit$meta$ref_x <- ref_x
  fit$cache <- new.env(parent = emptyenv())
  fit
}

# Media curve of channel c by draw at columns `cols` of xt (U x weeks, spend
# over xbar; columns before `cols` serve as adstock lags): a draws x (U *
# length(cols)) matrix, UF-major.
curve_draws <- function(fit, c, xt, cols) {
  dr <- fit$draws
  a <- adstock_draws(fit, c, xt, cols)
  stats::plogis(dr[[sprintf("slope[%d]", c)]] * (log(a + 1e-9) - log(dr[[sprintf("kappa[%d]", c)]])))
}

# Calendar terms and standardised controls of a fit's base at `weeks` of panel
# p (the fit's UFs), with the fit window's origin, events and control scaling:
# weeks past the fit window extend the trend and use the observed controls.
base_design <- function(fit, p, weeks) {
  meta <- fit$meta
  bm <- meta$base
  b <- base_terms(p, weeks, origin = bm$origin, mid = bm$mid, holidays = bm$holidays)
  q <- p[p$week %in% weeks, ]
  b$ctrl <- lapply(seq_along(bm$controls), function(i) {
    lv <- log(pmax(wide(q, bm$controls[i], meta$ufs, weeks), 1e-9))
    (lv - bm$ctrl_center[[i]]) / bm$ctrl_sd[i]
  })
  b
}

# Weeks `t` of a design (base_terms plus ctrl).
design_weeks <- function(design, t) {
  list(trend = design$trend[t], fourier = design$fourier[t, , drop = FALSE],
       holidays = design$holidays[t, , drop = FALSE], promo = design$promo[t],
       ctrl = lapply(design$ctrl, function(m) m[, t, drop = FALSE]))
}

# Log base by draw (sales units of the fit, y_scale) at the weeks of `design`:
# a draws x (U * weeks) matrix, UF-major. Needs the base draws a fit with
# brand queries keeps.
log_base_draws <- function(fit, design) {
  dr <- fit$draws
  n <- nrow(dr)
  U <- length(fit$meta$ufs)
  nt <- length(design$trend)
  cols <- function(v, k) {
    if (k == 0) return(matrix(0, n, 0))
    vapply(sprintf("%s[%d]", v, seq_len(k)), function(nm) dr[[nm]], numeric(n))
  }
  season <- outer(dr$trend_coef, design$trend) + outer(dr$promo_coef, design$promo) +
    cols("fourier_coef", ncol(design$fourier)) %*% t(design$fourier) +
    cols("holiday_coef", ncol(design$holidays)) %*% t(design$holidays)
  lb <- cols("alpha", U)[, rep(seq_len(U), each = nt), drop = FALSE] +
    season[, rep(seq_len(nt), times = U), drop = FALSE]
  for (i in seq_along(design$ctrl)) {
    lb <- lb + outer(dr[[sprintf("ctrl_coef[%d]", i)]], as.vector(t(design$ctrl[[i]])))
  }
  lb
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

loglog_iroas <- function(fit, panel, window, level = 0.95) {
  d <- national_panel(panel)
  d <- d[d$week >= window[1] & d$week <= window[2], ]
  ci <- stats::confint(fit$lm, level = level)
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
#' against no media at all. With brand queries the channels in
#' their equation also move the base through them: the base without media,
#' exp(log_base - b x sum of gamma[c] x h[c] as observed), times
#' exp(b x sum of gamma[c] x h[c] at the budget) - 1. A prior-only channel
#' adds its change against the reference year, never a level
#' (its average sales are in the base): (spend - reference cost) x its iROAS
#' draw (prior_only_term); a channel missing from `spend` counts as zero
#' spend, as for the model's channels. Returns a draws x 1 matrix.
mmm_response <- function(fit, spend) {
  if (!identical(fit$type, "stan")) stop("mmm_response needs a Stan fit")
  ref <- response_reference(fit)
  stopifnot(all(names(spend) %in% fit_channels(fit)))
  total <- prior_only_term(fit, spend, ref)
  eta <- 0
  for (ch in intersect(names(spend), fit$channels)) {   # channels dropped for lack of spend bring nothing
    r <- ref$channels[[ch]]
    m <- spend[[ch]] / r$total
    if (m <= 0) next
    h <- stats::plogis(r$slope * (log(m) + r$log_a - r$log_kappa))
    total <- total + as.vector((h * r$factor) %*% rep(1, ncol(h)))
    if (!is.null(ref$med) && ch %in% names(ref$med$gamma)) eta <- eta + ref$med$gamma[[ch]] * h
  }
  if (is.matrix(eta)) {
    total <- total + as.vector((ref$med$base_nm * expm1(ref$med$b * eta)) %*% rep(1, ncol(eta)))
  }
  matrix(total, ncol = 1)
}

# Sum over prior-only channels of (spend - reference cost) x the
# channel's iROAS draws: the response of a linear channel, as a change against
# the reference year (response_reference). 0 without prior-only channels.
prior_only_term <- function(fit, spend, ref = response_reference(fit)) {
  out <- 0
  for (ch in prior_only_channels(fit)) {
    s <- if (ch %in% names(spend)) spend[[ch]] else 0
    out <- out + (s - ref$prior_only[[ch]]) * prior_iroas(fit, ch)
  }
  out
}

# `channels`, per channel: log adstock of the reference year by draw (adstock
# is linear in a common scale of spend, so a budget only shifts it), the R$
# factor per draw and UF, and the reference spend. `med`, for a fit with brand
# queries: the base without media (R$, draws x UF-weeks), b and each mediated
# channel's gamma by draw. `prior_only`: each prior-only channel's cost in
# the reference year. Cached in the fit.
response_reference <- function(fit) {
  if (!is.null(fit$cache$ref)) return(fit$cache$ref)
  meta <- fit$meta
  dr <- fit$draws
  T <- length(meta$weeks)
  L <- meta$L
  cols <- (T - 51L):T + L                              # last 52 weeks, in padded columns
  U <- length(meta$ufs)
  ref <- list(channels = list(), med = NULL, prior_only = as.list(meta$prior_only$ref_total))
  for (c in seq_along(meta$channels)) {
    x <- if (is.null(meta$ref_x)) meta$x[[c]] else meta$ref_x[[c]]   # with_reference: test cells restored
    a <- adstock_draws(fit, c, x, cols)
    factor <- uf_factor(fit, c)[, rep(seq_len(U), each = length(cols)), drop = FALSE]
    ref$channels[[meta$channels[c]]] <- list(
      log_a = log(a + 1e-9), slope = dr[[sprintf("slope[%d]", c)]],
      log_kappa = log(dr[[sprintf("kappa[%d]", c)]]), factor = factor,
      total = sum(meta$xbar[c, ] * rowSums(x[, cols, drop = FALSE]))
    )
  }
  if (!is.null(meta$med)) {
    b <- dr[[sprintf("ctrl_coef[%d]", meta$med$p)]]
    gamma <- list()
    eta <- 0
    for (c in meta$med$channels) {
      r <- ref$channels[[meta$channels[c]]]
      gamma[[meta$channels[c]]] <- dr[[sprintf("gamma[%d]", c)]]
      eta <- eta + gamma[[meta$channels[c]]] * stats::plogis(r$slope * (r$log_a - r$log_kappa))
    }
    lb <- log_base_draws(fit, design_weeks(meta$design, cols - L))
    ref$med <- list(base_nm = meta$y_scale * exp(lb - b * eta), b = b, gamma = gamma)
  }
  assign("ref", ref, envir = fit$cache)
  ref
}
