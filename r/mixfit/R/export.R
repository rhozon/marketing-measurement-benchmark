# The browser app's data (spec section 7): export_app() writes
# app/data.json, with the posterior draws the planner evaluates live (M1, M5
# and M6), the truth of the marked plans, the geo null-SD grid and a tile grid
# of the 27 UFs, attribution credit, the M6 sales decomposition, data quality
# and the Monte Carlo tables, plus a 52-week sample of the observed panel as
# CSV. app/core.js evaluates the response from the same numbers; app_fixtures()
# gives tests/js/parity.test.js R's values to check it against.
#
# How each model's response reaches the browser:
# - M5 and M6 (Stan): the fast response of the optimizer (response_kernel)
#   of 400 draws taken evenly (thin_fit, as optimize_budget). Per shape
#   set, each channel's curve offset z0 by UF-week and its slope; per draw, each
#   channel's UF factors (beta x xbar); for brand queries, the base without
#   media rebuilt from its factors (alpha by UF, calendar coefficients, control
#   coefficients and the controls, b and gamma). The parameters are by UF and
#   each UF carries its region, so the response splits by region (N, NE, CO,
#   SE, S) and the regions add up to the national response; the prior-only
#   channel is national and splits by its reference cost by region.
# - M1 (national log-log, no response function in R before this task): the
#   reference year's weekly sales at a plan minus at no media, by draw of the
#   coefficients from their sampling distribution (normal, lm's covariance),
#   loglog_response(); split by region by the region's share of the reference
#   year's sales.
# Every model reads a plan as multipliers of its reference year (the last 52
# weeks of the fit window, 2024, test cells restored): plan / current x k
# (plan units; k from plan_multipliers).

APP_REGIONS <- c("N", "NE", "CO", "SE", "S")

# Hidden state of the world (mixsim World.observed drops it): never exported.
APP_HIDDEN <- c("base_demand", "competitor_promo", "brand_memory", "channel_true", "tracked")

# Observed panel columns the CSV sample keeps: an allow-list, never a deny-list.
APP_SAMPLE_COLUMNS <- c("uf", "week", "sales", "orders", "visits", "brand_queries", "pmc_demand", "promo_depth")
APP_SAMPLE_PREFIX <- "^(spend|grp)_"

# Methods the page shows (the spec's decision 7); the rest stay in the repo.
APP_PAGE_METHODS <- c("A1", "A6", "A7", "A9", "G1", "G3", "G4", "M1", "M4", "M5", "M6", paste0("O", 1:5))

# Our own process labels (decision or task numbers, review names): never in published text.
APP_INTERNAL_LABELS <- "ruling|\\bR\\d{2,3}\\b|Tasks? \\d|Review Focus|carries|ledger|controller"

APP_DIGITS <- 11L                        # significant digits in data.json
APP_DIGITS_KERNEL <- 10L                 # M5 and M6 draws: rounding moves their response by about 5e-11
                                         # (M1 keeps 11: its exp(intercept) turns 10 digits into about 1e-9)

# Tile grid of the 27 UFs (columns west to east, rows north to south), drawn
# by hand from the map: neighbours stay near each other, no map file.
APP_TILES <- data.frame(
  uf = c("RR", "AP", "AM", "PA", "MA", "CE", "RN", "AC", "RO", "TO", "PI", "PE", "PB", "MT", "GO", "BA", "SE",
         "AL", "MS", "DF", "MG", "ES", "SP", "RJ", "PR", "SC", "RS"),
  col = c(1, 2, 1, 2, 3, 4, 5, 0, 1, 2, 3, 4, 5, 1, 2, 3, 4, 5, 1, 2, 3, 4, 2, 3, 2, 2, 2),
  row = c(0, 0, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 6, 7, 8),
  stringsAsFactors = FALSE)

#' Write the app's data (app/data.json) and the 52-week CSV sample.
#'
#' `fits`: list(M1 = fit_loglog, M5 = with_reference(fit_M5), M6 =
#' with_reference(fit_M6)) as the targets store holds them (fit_M1, ref_M5,
#' ref_M6); `panel`: the careful mart; `results`, `public`: the repo folders
#' read (results JSON, pop_uf.csv). Writes `out` (JSON: NA, NaN and Inf as
#' null) and `sample_out` (CSV) and returns the exported list invisibly, with
#' attribute `fits_used` (`fits`, for app_fixtures).
export_app <- function(out = "app/data.json", fits, panel, results = "results", public = "public",
                       sample_out = file.path(dirname(out), "sample-52w.csv"), n_draws = 400, seed = 31L) {
  rd <- function(...) jsonlite::read_json(file.path(results, ...), simplifyVector = TRUE)
  regions <- utils::read.csv(file.path(public, "pop_uf.csv"), stringsAsFactors = FALSE)[c("uf", "region")]
  plans <- rd("budget", "plans.json")
  current <- unlist(plans$plans$spend[plans$plans$name == "current", ])
  channels <- names(current)
  proposal <- rd("budget", "proposal.json")
  ref6 <- fits$M6
  k <- plan_multipliers(ref6, current)
  k5 <- plan_multipliers(fits$M5, current)
  ref_weeks <- utils::tail(ref6$meta$weeks, 52)
  weekly <- app_reference_weekly(ref6, panel, fits$M1$channels)
  k1 <- app_loglog_k(weekly, current)
  models <- list(
    M1 = app_loglog_model(fits$M1, weekly, k1, n_draws = n_draws, seed = seed,
                          region_share = app_sales_share(panel, ref_weeks, regions)),
    M5 = app_round(app_kernel_model(fits$M5, k5, regions, n_draws = n_draws), APP_DIGITS_KERNEL),
    M6 = app_round(app_kernel_model(ref6, k, regions, n_draws = n_draws), APP_DIGITS_KERNEL))
  truth_dir <- file.path(results, "truth", "world-v1")
  x <- list(
    meta = list(world = "world-v1", scenario = "a", written = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                n_draws = n_draws, reference_weeks = format(range(ref_weeks)),
                units = "R$ of the simulated world; plans in the team's plan units",
                simulated = paste("the company, channels, spend and customers are simulated; the IBGE anchors",
                                  "(population, retail demand) are real")),
    channels = channels, regions = APP_REGIONS,
    plan = app_plan(current, proposal),
    spend_share = app_spend_share(panel, channels, regions),
    models = models,
    marked = app_marked(rd("budget", "plans.json"), rd("budget", "truth_eval.json"), rd("budget", "metrics.json")),
    truth_curves = app_truth_curves(jsonlite::read_json(file.path(truth_dir, "E3.json"), simplifyVector = TRUE)),
    channel_view = app_channel_view(rd("mmm", "scores.json"), rd("mmm", "curves.json"),
                                    jsonlite::read_json(file.path(truth_dir, "E1.json"), simplifyVector = TRUE),
                                    rd("attribution", "scores.json")),
    decomp = app_decomp(rd("mmm", "decomp.json")),
    geo = app_geo(rd("geo", "design.json"), rd("geo", "scores.json"), regions),
    attribution = app_attribution(rd("attribution", "scores.json"), rd("attribution", "meta.json")),
    quality = app_quality(rd("mmm", "scores.json")),
    mc = app_mc(file.path(results, "mc")),
    sample = list(file = basename(sample_out), weeks = format(range(ref_weeks)), rows = 52L * length(unique(panel$uf))))
  x$tiles <- app_tiles(regions)
  app_check_hidden(x)
  app_check_labels(x)
  app_check_methods(x)
  app_write_json(x, out)
  s <- app_sample(panel, ref_weeks)
  app_check_hidden(list(sample = s))
  utils::write.csv(s, sample_out, row.names = FALSE, na = "")
  attr(x, "fits_used") <- fits
  invisible(x)
}

# ---------------------------------------------------------------- M5, M6: the response kernel

#' The planner's view of a Stan fit (see the header): the response kernel of
#' `n_draws` draws taken evenly, by UF with each UF's region. `k`: the plan
#' multipliers (named, every channel of the plan).
app_kernel_model <- function(fit, k, regions, n_draws = 400) {
  if (!identical(fit$type, "stan")) stop("app_kernel_model needs a Stan fit")
  sub <- thin_fit(fit, n_draws)
  K <- response_kernel(sub)
  meta <- sub$meta
  reg <- regions$region[match(meta$ufs, regions$uf)]
  if (anyNA(reg)) stop("regions lack UFs of the fit: ", paste(meta$ufs[is.na(reg)], collapse = " "))
  if (!all(K$all %in% names(k))) stop("k needs every channel of the fit: ", paste(setdiff(K$all, names(k)), collapse = " "))
  Fm <- stats::setNames(lapply(K$channels, function(ch) {
    m <- matrix(NA_real_, K$n_draws, K$U)
    for (s in K$sets) m[s$idx, ] <- s$ch[[ch]]$F
    m
  }), K$channels)
  sets <- lapply(K$sets, function(s) {
    list(idx = I(s$idx - 1L), slope = lapply(s$ch, `[[`, "slope"), z0 = lapply(s$ch, `[[`, "z0"))
  })
  out <- list(type = "kernel", method = fit$method, n_draws = K$n_draws, ufs = meta$ufs, uf_region = reg,
              U = K$U, nw = K$nw, channels = K$channels, prior_only = I(K$prior_only), all = K$all,
              ref_total = as.list(K$ref_total), k = as.list(k[K$all]), F = Fm, sets = sets,
              layout = paste("F[channel][draw][uf]; sets[s].z0[channel][uf * nw + week]; sets[s].idx: the draws",
                             "(0-based) of shape set s; med.ctrl[i][uf * nw + week]"))
  if (length(K$prior_only)) {
    out$po_iroas <- stats::setNames(lapply(seq_along(K$prior_only), function(j) K$po_iroas[, j]), K$prior_only)
    out$po_region_share <- stats::setNames(lapply(K$prior_only, function(ch) {
      w <- rowSums(meta$prior_only$ref_wide[[ch]])
      as.numeric(region_sum(w, reg) / sum(w))
    }), K$prior_only)
  }
  if (length(K$med_channels)) out$med <- app_med_terms(sub, K)
  out
}

# Sum of a UF vector by region, in APP_REGIONS order (0 where a region has no UF).
region_sum <- function(v, reg) {
  s <- tapply(v, factor(reg, levels = APP_REGIONS), sum)
  s[is.na(s)] <- 0
  s
}

# Brand queries' base without media, as factors (response_reference rebuilds
# it from these): base_nm = y_scale x exp(alpha[uf] + season . season_x[week] +
# sum_i ctrl_coef[i] x ctrl[i][uf, week] - b x sum_j gamma[j] x h_j(1)), h_j(1)
# being mediated channel j's curve at the reference year's buying.
app_med_terms <- function(fit, K) {
  meta <- fit$meta
  dr <- fit$draws
  n <- nrow(dr)
  T <- length(meta$weeks)
  design <- design_weeks(meta$design, (T - 51L):T)
  cols <- function(v, k) {
    if (k == 0) return(matrix(0, n, 0))
    vapply(sprintf("%s[%d]", v, seq_len(k)), function(nm) dr[[nm]], numeric(n))
  }
  season_x <- cbind(design$trend, design$promo, design$fourier, design$holidays)
  season_coef <- cbind(dr$trend_coef, dr$promo_coef, cols("fourier_coef", ncol(design$fourier)),
                       cols("holiday_coef", ncol(design$holidays)))
  list(channels = K$med_channels, y_scale = meta$y_scale,
       b = dr[[sprintf("ctrl_coef[%d]", meta$med$p)]],
       gamma = stats::setNames(lapply(K$med_channels, function(ch) {
         dr[[sprintf("gamma[%d]", match(ch, meta$channels))]]
       }), K$med_channels),
       alpha = unname(cols("alpha", K$U)), season_x = unname(season_x), season_coef = unname(season_coef),
       ctrl = lapply(design$ctrl, function(m) as.vector(t(m))),
       ctrl_coef = unname(cols("ctrl_coef", length(design$ctrl))))
}

#' The response of an exported kernel model at multipliers `mult` of the
#' reference year (named, every channel of model$all), as app/core.js computes
#' it: list(total = draws, region = draws x regions). Equals kernel_value() of
#' the thinned fit (test-export.R).
app_kernel_value <- function(model, mult) {
  mult <- unlist(mult)[model$all]
  n <- model$n_draws
  U <- model$U
  nw <- model$nw
  onehot <- outer(model$uf_region, APP_REGIONS, `==`) * 1
  R <- matrix(0, n, length(APP_REGIONS), dimnames = list(NULL, APP_REGIONS))
  med <- model$med
  for (s in model$sets) {
    idx <- s$idx + 1L
    h <- lapply(model$channels, function(ch) {
      m <- mult[[ch]]
      if (m <= 0) return(numeric(U * nw))
      stats::plogis(s$z0[[ch]] + s$slope[[ch]] * log(m))
    })
    names(h) <- model$channels
    for (ch in model$channels) {
      by_uf <- colSums(matrix(h[[ch]], nw, U))
      R[idx, ] <- R[idx, ] + (model$F[[ch]][idx, , drop = FALSE] * rep(by_uf, each = length(idx))) %*% onehot
    }
    if (!is.null(med)) {
      J <- length(med$channels)
      g <- matrix(vapply(med$channels, function(ch) med$gamma[[ch]][idx], numeric(length(idx))), ncol = J)
      h1 <- do.call(rbind, lapply(med$channels, function(ch) stats::plogis(s$z0[[ch]])))
      hm <- do.call(rbind, lapply(med$channels, function(ch) h[[ch]]))
      b <- med$b[idx]
      lb <- med$alpha[idx, rep(seq_len(U), each = nw), drop = FALSE] +
        (med$season_coef[idx, , drop = FALSE] %*% t(med$season_x))[, rep(seq_len(nw), times = U), drop = FALSE]
      for (i in seq_along(med$ctrl)) lb <- lb + outer(med$ctrl_coef[idx, i], med$ctrl[[i]])
      base <- med$y_scale * exp(lb - b * (g %*% h1))
      cell <- base * expm1(b * (g %*% hm))
      R[idx, ] <- R[idx, ] + (cell %*% kronecker(diag(U), matrix(1, nw, 1))) %*% onehot
    }
  }
  for (ch in model$prior_only) {
    lin <- (mult[[ch]] - 1) * model$ref_total[[ch]] * model$po_iroas[[ch]]
    R <- R + outer(lin, model$po_region_share[[ch]])
  }
  list(total = rowSums(R), region = R)
}

# ---------------------------------------------------------------- M1: national log-log

#' National weekly spend (R$) of the reference year by channel (52 x
#' channels): the model channels of `ref_fit` as its response reads them
#' (xbar x ref_x, test cells restored by with_reference), the others from the
#' panel's spend columns over the same weeks. Without `ref_fit`, the panel's
#' last 52 weeks up to `fit_end`.
app_reference_weekly <- function(ref_fit, panel, channels, fit_end = FIT_END) {
  if (is.null(ref_fit)) {
    weeks <- utils::tail(sort(unique(panel$week[panel$week <= as.Date(fit_end)])), 52)
  } else {
    weeks <- utils::tail(ref_fit$meta$weeks, 52)
  }
  nat <- national_panel(panel[panel$week %in% weeks, ])
  out <- vapply(channels, function(ch) nat[[paste0("spend_", ch)]], numeric(length(weeks)))
  if (!is.null(ref_fit)) {
    meta <- ref_fit$meta
    T <- length(meta$weeks)
    cols <- (T - 51L):T + meta$L
    for (c in which(meta$channels %in% channels)) {
      x <- if (is.null(meta$ref_x)) meta$x[[c]] else meta$ref_x[[c]]
      out[, meta$channels[c]] <- colSums(meta$xbar[c, ] * x[, cols, drop = FALSE])
    }
  }
  matrix(out, nrow = length(weeks), dimnames = list(format(weeks), channels))
}

#' M1's plan multipliers, as plan_multipliers: current over the reference
#' year's spend for channels bought by spend, the median of those for the
#' nominal plans (brand search, affiliates).
app_loglog_k <- function(weekly, current, nominal = c("search_brand", "affiliate")) {
  ref <- colSums(weekly)
  k <- current[names(ref)] / ref
  bought <- setdiff(names(ref), nominal)
  k[intersect(nominal, names(k))] <- stats::median(k[bought])
  k
}

#' M1 for the planner: `n_draws` draws of the lm coefficients from their
#' sampling distribution (normal around the estimate with lm's covariance,
#' seeded), the base design of the reference year (the last 52 weeks of the
#' fit window) and its weekly spend (`weekly`). Aliased coefficients (NA in
#' lm) are left out.
app_loglog_model <- function(fit, weekly, k, n_draws = 400, seed = 31L, region_share) {
  if (!identical(fit$type, "loglog")) stop("app_loglog_model needs M1 (fit_loglog)")
  cf <- stats::coef(fit$lm)
  ok <- names(cf)[!is.na(cf)]
  V <- stats::vcov(fit$lm)[ok, ok]
  Z <- with_seed(seed, matrix(stats::rnorm(n_draws * length(ok)), n_draws))
  draws <- sweep(Z %*% chol(V), 2, cf[ok], `+`)
  colnames(draws) <- ok
  beta_cols <- paste0("log_spend_", fit$channels)
  if (!all(beta_cols %in% ok)) stop("M1 lacks an elasticity for: ", paste(setdiff(beta_cols, ok), collapse = " "))
  base_cols <- setdiff(ok, beta_cols)
  X <- stats::model.matrix(fit$lm)[, base_cols, drop = FALSE]
  if (nrow(weekly) != 52 || !all(fit$channels %in% colnames(weekly))) stop("weekly needs 52 weeks of every channel of M1")
  list(type = "loglog", method = "M1", n_draws = n_draws, channels = fit$channels,
       ref_total = as.list(colSums(weekly)[fit$channels]), k = as.list(k[fit$channels]),
       spend = unname(weekly[, fit$channels, drop = FALSE]),
       base_x = unname(utils::tail(X, 52)), base_coef = unname(draws[, base_cols, drop = FALSE]),
       beta = unname(draws[, beta_cols, drop = FALSE]), base_terms = base_cols,
       region_share = as.list(region_share[APP_REGIONS]),
       layout = "spend[week][channel]; base_x[week][term]; base_coef[draw][term]; beta[draw][channel]",
       note = paste("incremental sales of the reference year against no media by M1's own log-log form",
                    "(an extrapolation to zero spend); the planner shows its change against the current plan"))
}

#' M1's response by draw at multipliers `mult` of the reference year (named
#' by channel): sum over the reference weeks of exp(base) x (exp(sum_c beta_c x
#' log(1 + mult_c x spend_c)) - 1), the sales at the plan minus at no media.
loglog_response <- function(model, mult) {
  m <- unlist(mult)[model$channels]
  media <- model$beta %*% t(log1p(sweep(model$spend, 2, m, `*`)))   # draws x weeks
  base <- exp(model$base_coef %*% t(model$base_x))
  as.vector(rowSums(base * expm1(media)))
}

#' Gradient of loglog_response with respect to the multipliers: draws x channels.
loglog_grad <- function(model, mult) {
  m <- unlist(mult)[model$channels]
  S <- model$spend
  media <- model$beta %*% t(log1p(sweep(S, 2, m, `*`)))
  w <- exp(model$base_coef %*% t(model$base_x)) * exp(media)           # draws x weeks
  dlog <- S / (1 + sweep(S, 2, m, `*`))                                # weeks x channels: d log1p / d mult
  G <- (w %*% dlog) * model$beta
  colnames(G) <- model$channels
  G
}

#' M1's plan for `total` (the optimizer of optimize_budget, split_budget, on
#' loglog_response): within [lower, upper] (plan units), objective mean or
#' p20. Returns list(plan, value, value_current).
app_optimize_loglog <- function(model, current, total, lower, upper, objective = c("mean", "p20")) {
  objective <- match.arg(objective)
  k <- unlist(model$k)[names(current)]
  n <- model$n_draws
  value <- function(m) {
    r <- loglog_response(model, stats::setNames(m * k, names(current)))
    if (objective == "mean") mean(r) else stats::quantile(r, 0.2, names = FALSE)
  }
  grad <- function(m) {
    mm <- stats::setNames(m * k, names(current))
    G <- loglog_grad(model, mm)[, names(current), drop = FALSE]
    if (objective == "mean") return(colMeans(G) * k)
    o <- order(loglog_response(model, mm))
    pos <- 1 + 0.2 * (n - 1)
    lo <- floor(pos)
    f <- pos - lo
    ((1 - f) * G[o[lo], ] + f * G[o[min(lo + 1, n)], ]) * k
  }
  m <- split_budget(value, current, total, lower / current, upper / current, gr = grad)
  list(plan = stats::setNames(m * current, names(current)), value = value(m), value_current = value(rep(1, length(current))))
}

# Each region's share of the panel's sales over `weeks` (M1's regional split).
app_sales_share <- function(panel, weeks, regions) {
  d <- panel[panel$week %in% weeks, ]
  reg <- regions$region[match(d$uf, regions$uf)]
  if (anyNA(reg)) stop("regions lack UFs of the panel")
  s <- region_sum(d$sales, reg)
  stats::setNames(as.numeric(s / sum(s)), APP_REGIONS)
}

# ---------------------------------------------------------------- plans and truth

# The plan box of the budget results: current, total, bounds, cap.
app_plan <- function(current, proposal) {
  cs <- proposal$constraints
  list(current = as.list(current), total = cs$total, max_change = cs$max_change, tv_min = cs$tv_min,
       cap = cs$cap, lower = cs$lower[names(current)], upper = cs$upper[names(current)],
       nominal = c("search_brand", "affiliate"))
}

# Each channel's share of its 2024 spend by region (region_shares), by channel.
app_spend_share <- function(panel, channels, regions) {
  S <- region_shares(panel, channels, regions, year = 2024)[, APP_REGIONS, drop = FALSE]
  stats::setNames(lapply(channels, function(ch) as.numeric(S[ch, ])), channels)
}

# The marked plans (current, O1 to O5; O5 is E6's oracle) with their true
# incremental sales (scripts/eval_plans.py, read from results/budget) and M6's
# posterior of each. O3_reach equals O3 (the reach floor did not bind) and is
# left out.
app_marked <- function(plans, truth, metrics) {
  keep <- c("current", "O1", "O2", "O3", "O4", "O5")
  m <- metrics$metrics
  lapply(keep, function(nm) {
    i <- match(nm, plans$plans$name)
    j <- match(nm, truth$plan)
    r <- match(nm, m$plan)
    if (is.na(i) || is.na(j) || is.na(r)) stop("plan ", nm, " lacks its spend or its truth")
    list(name = nm, spend = as.list(unlist(plans$plans$spend[i, ])), incr_true = truth$incr_sales[j],
         mcse = truth$mcse[j], spend_total = truth$spend_total[j], regret = m$regret[r], regret_pct = m$regret_pct[r],
         incr_margin = m$incr_margin[r], m6_mean = m$model_incr_mean[r], m6_lo = m$model_incr_lo[r],
         m6_hi = m$model_incr_hi[r])
  })
}

# E3, the true response curves (2024, steady state), by channel.
app_truth_curves <- function(e3) {
  chans <- unique(e3$channel)
  stats::setNames(lapply(chans, function(ch) {
    inc <- e3[e3$channel == ch & e3$quantity == "incr_sales", ]
    sp <- e3[e3$channel == ch & e3$quantity == "spend", ]
    inc <- inc[order(inc$mult), ]
    sp <- sp[order(sp$mult), ]
    list(mult = inc$mult, incr = inc$value, mcse = inc$mcse, spend = sp$value[match(inc$mult, sp$mult)])
  }), chans)
}

# ---------------------------------------------------------------- the other tabs

# Channels tab: E1 iROAS by the page's MMM methods (M1, M4, M5, M6) against
# the truth (both horizons), the fitted curves of M5 and M6 against E3, 2024
# spend, and attribution credit of A1 and A6 (observed arm, raw) for the
# ranking. `methods` and `curve_methods` tell the page which to show.
app_channel_view <- function(scores, curves, e1, attr_scores, methods = c("M1", "M4", "M5", "M6"),
                             curve_methods = c("M5", "M6")) {
  s <- scores[scores$estimand == "E1" & scores$arm == "careful" & scores$method %in% methods, ]
  iroas <- s[, c("method", "horizon", "channel", "value", "lo", "hi", "truth", "covered")]
  cv <- curves[curves$arm == "careful" & curves$method %in% curve_methods, ]
  cv <- cv[order(cv$method, cv$channel, cv$mult), c("method", "channel", "mult", "mean", "lo", "hi", "spend")]
  sp <- e1[e1$quantity == "spend" & e1$horizon == "total", ]
  a <- attr_scores$channels
  a <- a[a$method %in% c("A1", "A6") & a$arm == "observed" & a$privacy == "raw", c("method", "channel", "credit", "share")]
  list(methods = I(intersect(methods, unique(iroas$method))), curve_methods = I(intersect(curve_methods, unique(cv$method))),
       iroas = iroas, curves = cv, spend_2024 = stats::setNames(as.list(sp$value), sp$channel), credit = a)
}

# M6's weekly sales decomposition (90% intervals), whole R$, by series.
app_decomp <- function(decomp) {
  weeks <- sort(unique(decomp$week))
  series <- unique(decomp$channel)
  list(level = 0.90, weeks = weeks, series = series,
       values = stats::setNames(lapply(series, function(ch) {
         d <- decomp[decomp$channel == ch, ]
         d <- d[match(weeks, d$week), ]
         list(mean = round(d$mean), lo = round(d$lo), hi = round(d$hi))
       }), series))
}

# Geo tab: the null-SD grid of the geo design (one set of placebo fits per
# cell, converted per channel), the three 2024 designs, each UF's group and
# share, and the page's geo estimators (G1, G3, G4) on the tests.
app_geo <- function(design, scores, regions, methods = c("G1", "G3", "G4")) {
  cells <- design$null_grid$cells
  chans <- sub("^null_sd_iroas_", "", grep("^null_sd_iroas_", names(cells), value = TRUE))
  grid <- list(n_treat = cells$n_treat, weeks = cells$weeks, null_sd_rel = cells$null_sd_rel,
               mean_cell_sales = cells$mean_cell_sales,
               null_sd_iroas = stats::setNames(lapply(chans, function(ch) cells[[paste0("null_sd_iroas_", ch)]]), chans),
               spend_removed = stats::setNames(lapply(chans, function(ch) cells[[paste0("mean_spend_removed_", ch)]]), chans))
  tests <- lapply(design$tests, function(t) {
    list(test_id = t$test_id, channel = t$channel, scale = t$scale, weeks = t$weeks, n_treat = t$n_treat,
         treat = I(t$treat), buffer = I(t$buffer), null_sd_iroas = t$null_sd_iroas, mde_iroas = t$mde_iroas,
         expected_iroas = t$expected$iroas, power_at_expected = t$power_at_expected)
  })
  # The page's TV note compares T3's design with the grid cell of its size. They differ in two ways:
  # T3 has a buffer and its placebo SD comes from its own estimator (t3$method); the grid has no buffer
  # and uses another (null_grid$method). Both are exported so the note can name them.
  t3 <- design$tests$T3
  cell <- cells$n_treat == t3$n_treat & cells$weeks == t3$weeks
  main <- list(T1 = c("none", "none"), T2 = c("masked", "none"), T3 = c("masked", "with"))
  rows <- scores$rows
  keep <- vapply(seq_len(nrow(rows)), function(i) {
    m <- main[[rows$test_id[i]]]
    !is.null(m) && rows$pre_mask[i] == m[1] && rows$buffer[i] == m[2]
  }, logical(1))
  keep <- keep & rows$method %in% methods
  est <- rows[keep, c("method", "test_id", "value", "lo", "hi", "iroas", "truth", "covers")]
  g <- design$groups
  list(alpha = design$settings$alpha, target_power = design$settings$target_power,
       methods = I(intersect(methods, unique(est$method))), null_method = design$null_grid$method,
       n_sim = design$null_grid$n_sim, grid = grid, tests = unname(tests),
       tv_optimistic = list(grid_sd = cells$null_sd_iroas_tv[cell], design_sd = t3$null_sd_iroas,
                            ratio = t3$null_sd_iroas / cells$null_sd_iroas_tv[cell],
                            ratio_rel = t3$null_sd_rel / cells$null_sd_rel[cell],
                            design_method = t3$method, grid_method = design$null_grid$method),
       groups = data.frame(uf = g$uf, group = g$group, share = g$share, in_pool = g$in_pool),
       estimates = est, truth = scores$truth[, c("test_id", "lift_sales", "iroas")])
}

# Attribution tab: credit share and level by method (A1, A6, A7) and truth
# (E5), by signal-loss arm and privacy setting, with each method's summary;
# A9 (ghost-ads holdout) estimates retargeting's E5 level only, by arm and
# privacy setting, with its interval.
app_attribution <- function(scores, meta) {
  methods <- c("A1", "A6", "A7")
  ch <- scores$channels
  ch <- ch[ch$method %in% methods, c("method", "arm", "privacy", "channel", "credit", "share", "truth", "truth_share")]
  su <- scores$summary
  su <- su[su$method %in% methods, intersect(c("method", "arm", "privacy", "mae_share", "spearman", "total_credit"), names(su))]
  gh <- scores$ghost
  gh <- gh[gh$method == "A9", c("arm", "privacy", "channel", "value", "lo", "hi", "truth", "covers")]
  list(methods = methods, arms = c("none", "observed", "heavy"), privacy = unique(ch$privacy),
       k = meta$k, heavy_loss = meta$heavy_loss, noise_draws = meta$noise_draws,
       channels = ch, summary = su, ghost = gh, truth = scores$truth)
}

# Quality tab: M5's E1 iROAS (total horizon) with the anomalies cleaned
# (careful marts) and not (careless), and by campaign classification arm.
app_quality <- function(scores) {
  s <- scores[scores$method == "M5" & scores$estimand == "E1" & scores$horizon == "total", ]
  s[, c("arm", "channel", "value", "lo", "hi", "truth", "covered")]
}

# Methods tab: the Monte Carlo tables of each scenario (perf and the flagged
# table where it exists, page methods only) with the counts the page's notes
# need; the stored notes are not exported (the page writes its own, EN and PT).
app_mc <- function(dir, methods = APP_PAGE_METHODS) {
  files <- sort(list.files(dir, pattern = "^[a-f]\\.json$", full.names = TRUE))
  cols <- c("method", "estimand", "channel", "bias", "rmse", "coverage", "width", "mcse_bias", "mcse_coverage",
            "n_ok", "n_failed")
  stats::setNames(lapply(files, function(f) {
    d <- jsonlite::read_json(f, simplifyVector = TRUE)
    perf <- d$perf[d$perf$method %in% methods, cols]
    out <- list(scenario = d$scenario, n = d$n, bayes_reps = d$bayes_reps, perf = perf)
    if (!is.null(d$flagged)) out$flagged <- list(perf = d$flagged$perf[d$flagged$perf$method %in% methods, cols])
    if (!is.null(d$indicative)) out$indicative <- I(names(d$indicative))
    out
  }), sub("\\.json$", "", basename(files)))
}

#' The tile grid of the 27 UFs with each UF's region.
app_tiles <- function(regions) {
  t <- APP_TILES
  t$region <- regions$region[match(t$uf, regions$uf)]
  if (anyNA(t$region) || !setequal(t$uf, regions$uf)) stop("the tile grid and the UF list differ")
  t
}

# ---------------------------------------------------------------- sample, checks, writing

#' The observed panel at `weeks`, allow-listed columns only (APP_SAMPLE_COLUMNS
#' and spend_ / grp_ columns): never a hidden column.
app_sample <- function(panel, weeks) {
  keep <- c(intersect(APP_SAMPLE_COLUMNS, names(panel)), grep(APP_SAMPLE_PREFIX, names(panel), value = TRUE))
  keep <- setdiff(keep, APP_HIDDEN)
  d <- as.data.frame(panel[panel$week %in% as.Date(weeks), keep, drop = FALSE])
  d <- d[order(d$uf, d$week), , drop = FALSE]
  d$week <- format(d$week)
  rownames(d) <- NULL
  d
}

#' Stop when a name of the hidden state (APP_HIDDEN) appears anywhere in `x`
#' (list names and data frame columns, recursively).
app_check_hidden <- function(x) {
  walk <- function(v) {
    if (is.list(v)) {
      bad <- intersect(names(v), APP_HIDDEN)
      if (length(bad)) stop("hidden state in the export: ", paste(bad, collapse = " "))
      for (e in v) walk(e)
    }
    invisible(NULL)
  }
  walk(x)
}

# Every double in `x` (lists walked) to `digits` significant digits: the
# numbers the page reads, so R's fixtures use them too.
app_round <- function(x, digits) {
  if (is.list(x) && !is.data.frame(x)) {
    at <- attributes(x)
    x <- lapply(x, app_round, digits = digits)
    attributes(x) <- at
    return(x)
  }
  if (is.double(x)) x[] <- signif(x, digits)
  x
}

#' Stop when a string of `x` (values or names, recursively) carries one of
#' our process labels (APP_INTERNAL_LABELS): data.json is published.
app_check_labels <- function(x) {
  walk <- function(v) {
    s <- c(names(v), if (is.character(v) || is.factor(v)) as.character(v))
    bad <- s[!is.na(s) & grepl(APP_INTERNAL_LABELS, s, perl = TRUE, ignore.case = TRUE)]
    if (length(bad)) stop("internal label in the export: ", bad[1])
    if (is.list(v)) for (e in v) walk(e)
    invisible(NULL)
  }
  walk(x)
}

#' Stop when a method code outside the page set (APP_PAGE_METHODS) sits under
#' a name `method` or `methods` anywhere in `x`.
app_check_methods <- function(x) {
  walk <- function(v) {
    if (!is.list(v)) return(invisible(NULL))
    for (nm in intersect(names(v), c("method", "methods"))) {
      bad <- setdiff(as.character(unlist(v[[nm]])), APP_PAGE_METHODS)
      if (length(bad)) stop("method outside the page set in the export: ", paste(bad, collapse = " "))
    }
    for (e in v) walk(e)
    invisible(NULL)
  }
  walk(x)
}

#' Write `x` as JSON for the app: data frames by column, NA, NaN and Inf as
#' null, `digits` significant digits (NA: jsonlite's maximum).
app_write_json <- function(x, path, digits = APP_DIGITS) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  d <- if (is.na(digits)) NA else I(digits)
  txt <- jsonlite::toJSON(x, auto_unbox = TRUE, dataframe = "columns", matrix = "rowmajor", na = "null",
                          null = "null", digits = d)
  if (app_nonfinite(txt)) stop("a non-finite number survived the JSON writer")
  writeLines(txt, path, useBytes = TRUE)
  invisible(path)
}

# TRUE when JSON text holds a bare NaN, Inf or NA token (a value, not inside a string).
app_nonfinite <- function(txt) {
  grepl("[\\[:,]\\s*(-?NaN|-?Inf(inity)?|NA)\\s*[\\],}]", paste(txt, collapse = ""), perl = TRUE)
}

# ---------------------------------------------------------------- fixtures for tests/js

#' R's values for tests/js/parity.test.js: `n_points` plans per model (the
#' response's mean, quantiles, sampled draws and regional means at random
#' multipliers, the marked plans among them), the optimizer at `totals` for
#' each model (optimize_budget for M5 and M6, app_optimize_loglog for M1) and,
#' given `budget` (list(plans, metrics) of results/budget), O4's p20 plan, and
#' geo power and MDE (geo_power, geo_mde).
app_fixtures <- function(x, n_points = 100, totals = c(0.9, 1, 1.1), seed = 15L, budget = NULL) {
  fits <- attr(x, "fits_used")
  current <- unlist(x$plan$current)
  lower <- unlist(x$plan$lower)
  upper <- unlist(x$plan$upper)
  cap <- unlist(x$plan$cap)
  probs <- c(0.025, 0.1, 0.2, 0.9, 0.975)
  idx <- seq(0, x$meta$n_draws - 1, by = 40)
  points <- list()
  for (nm in names(x$models)) {
    model <- x$models[[nm]]
    chans <- if (model$type == "kernel") model$all else model$channels
    k <- unlist(model$k)[chans]
    K <- if (model$type == "kernel") response_kernel(thin_fit(fits[[nm]], x$meta$n_draws)) else NULL
    marked <- lapply(x$marked, function(p) unlist(p$spend)[chans] / current[chans] * k)
    rand <- with_seed(seed + match(nm, names(x$models)), lapply(seq_len(n_points - length(marked) - 2), function(i) {
      stats::setNames(signif(k * stats::runif(length(chans), 0.5, 1.5), 12), chans)
    }))
    edge <- list(stats::setNames(k, chans), replace(stats::setNames(k, chans), 1, 0))   # current, tv off
    for (mult in c(marked, edge, rand)) {
      if (model$type == "kernel") {
        v <- kernel_value(K, mult)
        reg <- app_kernel_value(model, mult)$region
        stopifnot(isTRUE(all.equal(rowSums(reg), v, tolerance = 1e-9)))
      } else {
        v <- loglog_response(model, mult)
        reg <- outer(v, unlist(model$region_share))
      }
      q <- stats::quantile(v, probs, names = FALSE)
      points[[length(points) + 1]] <- list(id = length(points), model = nm, mult = as.list(mult), mean = mean(v),
                                           q025 = q[1], q10 = q[2], p20 = q[3], q90 = q[4], q975 = q[5],
                                           draw_index = I(idx), draw_value = I(v[idx + 1]),
                                           region_mean = I(unname(colMeans(reg))))
    }
  }
  opt <- list()
  for (nm in names(x$models)) for (f in totals) {
    total <- f * sum(current)
    if (nm == "M1") {
      o <- app_optimize_loglog(x$models$M1, current, total, lower, upper)
      plan <- o$plan
      value <- o$value
    } else {
      p <- optimize_budget(fits[[nm]], current, total, cap = cap, k = unlist(x$models[[nm]]$k),
                           n_draws = x$meta$n_draws)
      plan <- stats::setNames(p$spend, p$channel)
      value <- attr(p, "value")
    }
    opt[[length(opt) + 1]] <- list(model = nm, objective = "mean", total = total, current = as.list(current),
                                   lower = as.list(lower), upper = as.list(upper), plan = as.list(plan), value = value)
  }
  # O4, M6's plan for the 20th percentile at the current total, as the budget results hold it
  if (!is.null(budget)) {
    o4 <- budget$metrics$optimizer$O4
    p4 <- budget$plans$plans
    plan <- unlist(p4$spend[p4$name == "O4", ])
    opt[[length(opt) + 1]] <- list(model = "M6", objective = "p20", total = sum(current), current = as.list(current),
                                   lower = as.list(lower), upper = as.list(upper), plan = as.list(plan[names(current)]),
                                   value = o4$value, source = "results/budget (plans.json O4, metrics.json optimizer)")
  }
  pw <- list()
  for (sd in c(0.5, 2.97850136372282, 9.04758503731305, 16.2307625335891)) for (f in c(0, 0.5, 1, 2.5)) {
    pw[[length(pw) + 1]] <- list(sd = sd, lift = f * sd, alpha = 0.10, target = 0.80,
                                 power = geo_power(sd, f * sd, 0.10), mde = geo_mde(sd, 0.80, 0.10))
  }
  list(note = "R's values for tests/js/parity.test.js, written by r/export_app.R with app/data.json",
       points = points, optimize = opt, power = pw)
}
