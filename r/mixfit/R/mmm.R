# Marketing mix models: specs, the data of a fit and the fits (M1 by lm, M3 to M6 by
# inst/stan/mmm.stan). The shape ranking is in mmm-rank.R; what is read from a fit (iROAS,
# marginal ROAS, curves, decomposition, the response to a budget) in mmm-read.R.

FIT_END <- "2024-12-30"   # last week of the fit window; 2025 is held out
FOURIER_PAIRS <- 3L
STUDENT_NU <- 5
FIT_TIME_LIMIT <- 60 * 60 # seconds; a CmdStan fit still running is killed (stop rule). 60
                          # minutes since the draws were doubled: an M6 fit with 1000
                          # draws per chain took up to 920 s in pilot run 3

# Shapes of the Stan MMMs, fixed here before any fit. Each
# channel's adstock decay and Hill half saturation and slope take values on
# this grid: the 10%, 50% and 90% quantiles of the priors the sampled model
# used in pilot runs 1 and 2 (decay beta(2, 2): 0.20, 0.50, 0.80; half
# saturation and slope lognormal(0, 0.5): 0.53, 1.00, 1.90, rounded to 0.5, 1
# and 2). Every channel has the same 27 options.
SHAPE_GRID <- list(decay = c(0.2, 0.5, 0.8), kappa = c(0.5, 1, 2), slope = c(0.5, 1, 2))
SHAPE_START <- c(decay = 0.5, kappa = 1, slope = 1)   # where the search starts, every channel
HOLDOUT_WEEKS <- 26L      # last weeks of the fit window, held out to rank shape sets
MAX_SETS <- 5L            # cap on the shape sets fitted in Stan
N_SETS <- 2L              # shape sets fitted in Stan by default (K), from measured time
DENSE_MAX_PARS <- 60L     # stage 2 uses a dense metric up to this many unconstrained parameters
MIN_SPEND <- 1000         # R$; a channel or a test cell with less spend gives no iROAS

# Columns of the hidden state or truth. The shape ranking refuses a panel
# that has any: estimators read observed data only.
TRUTH_COLUMNS <- c("base_demand", "competitor_promo", "brand_memory", "channel_true", "expected_orders")
TRUTH_PATTERN <- "^(true|truth)_|_(true|truth)$"

# Note of every estimate of a prior-only channel.
PRIOR_ONLY_NOTE <- "prior only: exposure follows demand, not identified"

#' Specification of a Stan MMM.
#'
#' hier = FALSE fits the panel summed over UFs (M3); hier = TRUE fits UFs with
#' partial pooling of each channel's effect (M4). `controls` are panel columns
#' entering the log base as logs, centred by UF (M5: brand_queries, pmc_demand).
#' With brand_queries among them, brand queries also get their own equation on
#' the media curves of the channels other than search (see
#' inst/stan/mmm.stan), and every iROAS and response is computed by
#' intervention through it.
#' `roi_prior` is a tibble (channel, mean, sd) of iROAS priors (M6). With the
#' columns `ufs` (list of UF codes), `start` and `end`, a row's prior applies to
#' the model's iROAS over that experiment's cells and weeks: sales
#' lost in those UFs and weeks when the channel is switched off there, over
#' the spend removed. Without them it applies to the fit-window iROAS.
#' Optional columns `scale` (default 0), `applied` (default FALSE), `controls`
#' and `pre_mask` describe the test's arms (see test_arms): with
#' `applied`, the panel already holds the test, and the prior is on the lift
#' between its two arms over the spend changed.
#' `exposure` names, by channel, the panel column that drives the
#' channel's media curve instead of its spend, such as
#' c(affiliate = "clicks_affiliate"): a channel paid by sale, whose spend
#' (commission x attributed sales) follows sales, enters through its exposure.
#' `prior_only` names channels kept out of the likelihood, the
#' sales terms and the brand queries equation alike, because their exposure
#' follows demand and the data cannot tell their effect from the base: such a
#' channel's iROAS keeps the lognormal(0, 1) prior of every channel, with no
#' data update, its response is linear in its cost (prior_only_term), and
#' every estimate of it carries PRIOR_ONLY_NOTE.
mmm_spec <- function(hier = FALSE, controls = character(), roi_prior = NULL, max_lag = 8L,
                     exposure = character(), prior_only = character()) {
  if (!is.null(roi_prior)) roi_prior <- check_roi_prior(roi_prior)
  if (length(exposure) && (is.null(names(exposure)) || anyNA(names(exposure)) ||
                           anyDuplicated(names(exposure)) || any(!nzchar(names(exposure))))) {
    stop("exposure must be named by channel, once each")
  }
  prior_only <- as.character(prior_only)
  if (anyNA(prior_only) || anyDuplicated(prior_only) || any(!nzchar(prior_only))) {
    stop("prior_only must name each channel once")
  }
  if (length(intersect(prior_only, names(exposure)))) {
    stop("a prior only channel is out of the model's equations and takes no exposure: ",
         paste(intersect(prior_only, names(exposure)), collapse = " "))
  }
  if (!is.null(roi_prior) && any(roi_prior$channel %in% prior_only)) {
    stop("a prior only channel takes no experiment prior: ",
         paste(intersect(roi_prior$channel, prior_only), collapse = " "))
  }
  structure(list(hier = isTRUE(hier), controls = as.character(controls),
                 roi_prior = roi_prior, max_lag = as.integer(max_lag),
                 exposure = stats::setNames(as.character(exposure), names(exposure)),
                 prior_only = prior_only),
            class = "mmm_spec")
}

# Dates of a pre-test mask given as a Date vector, a list of dates or NULL.
as_dates <- function(x) {
  if (is.null(x) || length(x) == 0) return(as.Date(character()))
  if (is.list(x)) x <- do.call(c, lapply(x, as.Date))
  as.Date(x)
}

# Checks of roi_prior: one row per channel, finite mean and
# positive sd, the cell columns all present or all absent, every row with
# UFs and ordered dates, and the controls a switch-off in the panel needs.
check_roi_prior <- function(pr) {
  pr <- tibble::as_tibble(pr)
  if (!all(c("channel", "mean", "sd") %in% names(pr))) stop("roi_prior needs the columns channel, mean and sd")
  if (nrow(pr) == 0) return(pr)
  dup <- unique(pr$channel[duplicated(pr$channel)])
  if (length(dup)) stop("roi_prior has more than one row for: ", paste(dup, collapse = " "))
  if (any(!is.finite(pr$mean))) stop("roi_prior mean must be finite")
  if (any(!is.finite(pr$sd) | pr$sd <= 0)) stop("roi_prior sd must be finite and positive")
  has <- c("ufs", "start", "end") %in% names(pr)
  if (any(has) && !all(has)) stop("roi_prior needs all of ufs, start and end, or none")
  if (all(has)) {
    for (i in seq_len(nrow(pr))) {
      u <- unlist(pr$ufs[[i]])
      if (length(u) == 0 || anyNA(u)) stop("roi_prior row for ", pr$channel[i], " has no UFs")
    }
    st <- suppressWarnings(as.Date(pr$start))
    en <- suppressWarnings(as.Date(pr$end))
    if (anyNA(st) || anyNA(en) || any(st > en)) stop("roi_prior start and end must be dates, start on or before end")
  }
  scale <- if ("scale" %in% names(pr)) as.numeric(pr$scale) else rep(0, nrow(pr))
  if ("scale" %in% names(pr)) {
    if (!all(has)) stop("an experiment's scale needs its cells (ufs, start and end)")
    if (any(!is.finite(scale) | scale < 0 | scale == 1)) stop("roi_prior scale must be 0 or more, and not 1")
  }
  applied <- if ("applied" %in% names(pr)) !is.na(pr$applied) & as.logical(pr$applied) else rep(FALSE, nrow(pr))
  if (any(applied) && !all(has)) stop("a test already in the panel needs its cells (ufs, start and end)")
  for (i in which(applied & scale == 0)) {
    ctrl <- if ("controls" %in% names(pr)) unlist(pr$controls[[i]]) else NULL
    if (length(ctrl) == 0) {
      stop("the switch-off on ", pr$channel[i], " is in the panel: its controls are needed to impute the ",
           "planned spend (ruling R67)")
    }
  }
  pr
}

method_label <- function(spec) {
  if (!spec$hier) return("M3")
  if (!is.null(spec$roi_prior) && nrow(spec$roi_prior) > 0) return("M6")
  if (length(spec$controls) > 0) return("M5")
  "M4"
}

# Calendar terms shared by M1 and the Stan base: trend (years from the middle
# of the window), Fourier pairs on a 365.25-day year, event dummies (ev_*
# columns, national) and the promotion depth. `origin` and `mid` (the first
# and middle week of the window) and `holidays` (event columns kept) default
# to those of `weeks`; given, they rebuild a fit's terms at other weeks.
base_terms <- function(d, weeks, origin = weeks[1], mid = mean(weeks), holidays = NULL) {
  first <- match(weeks, d$week)
  yrs <- as.numeric(weeks - origin) / 365.25
  fourier <- do.call(cbind, lapply(seq_len(FOURIER_PAIRS), function(k) {
    cbind(sin(2 * pi * k * yrs), cos(2 * pi * k * yrs))
  }))
  colnames(fourier) <- paste0(rep(c("sin", "cos"), FOURIER_PAIRS), rep(seq_len(FOURIER_PAIRS), each = 2))
  ev <- if (is.null(holidays)) grep("^ev_", names(d), value = TRUE) else holidays
  hol <- matrix(0, length(weeks), length(ev), dimnames = list(NULL, ev))
  for (e in intersect(ev, names(d))) hol[, e] <- d[[e]][first]
  if (is.null(holidays)) hol <- hol[, colSums(hol) > 0, drop = FALSE]
  promo <- if ("promo_depth" %in% names(d)) d$promo_depth[first] else rep(0, length(weeks))
  list(trend = as.numeric(weeks - mid) / 365.25, fourier = fourier,
       holidays = hol, promo = promo)
}

# U x T matrix of a panel column (rows: ufs, columns: weeks)
wide <- function(d, v, ufs, weeks) {
  m <- matrix(NA_real_, length(ufs), length(weeks))
  m[cbind(match(d$uf, ufs), match(d$week, weeks))] <- d[[v]]
  if (anyNA(m)) stop("panel is not a complete UF x week grid for ", v)
  m
}

# Stan data (without the media curves, which depend on the shape set) and
# what iROAS and response need later.
#
# A channel whose fit-window spend is below MIN_SPEND (none at all, or a
# switched-off channel) is left out of the model and recorded in
# meta$dropped: its iROAS, marginal ROAS and curve are NA with the note
# "spend too small", never a division by zero in Stan. Each
# channel's media curve is driven by meta$driver (its spend, or its
# exposure column) over the UF's mean (meta$xnorm); xbar, the
# UF weights in spend units, is the mean driver times the window's spend per
# unit of driver, so that it sums to the channel's spend. A prior-only channel
# (spec$prior_only) is left out of the model's equations and kept
# in meta$prior_only: its commission rate (in meta$commission, its cost being
# the rate times attributed sales, cost_wide) and its cost over the last 52
# weeks of the fit window, the reference year of the response (ref_wide, U x
# 52, and ref_total).
mmm_data <- function(panel, spec, fit_end = FIT_END) {
  all_channels <- panel_channels(panel)
  d <- panel[panel$week <= as.Date(fit_end), ]
  if (!spec$hier) d <- national_panel(d)
  ufs <- sort(unique(d$uf))
  weeks <- sort(unique(d$week))
  U <- length(ufs)
  T <- length(weeks)
  L <- spec$max_lag
  window_spend <- vapply(all_channels, function(ch) sum(d[[paste0("spend_", ch)]]), numeric(1))
  dropped <- all_channels[window_spend < MIN_SPEND]
  po_spec <- if (is.null(spec$prior_only)) character() else spec$prior_only
  if (length(setdiff(po_spec, all_channels))) {
    stop("prior_only names channels not in the panel: ", paste(setdiff(po_spec, all_channels), collapse = " "))
  }
  prior_only <- setdiff(intersect(all_channels, po_spec), dropped)
  channels <- setdiff(all_channels, c(dropped, prior_only))
  if (length(channels) == 0) stop("no channel has spend of R$ ", MIN_SPEND, " or more in the fit window")
  exposure <- if (is.null(spec$exposure)) character() else spec$exposure
  if (length(setdiff(names(exposure), all_channels))) {
    stop("exposure names channels not in the panel: ", paste(setdiff(names(exposure), all_channels), collapse = " "))
  }
  if (length(setdiff(exposure, names(d)))) {
    stop("exposure columns not in the panel: ", paste(setdiff(exposure, names(d)), collapse = " "))
  }
  driver <- stats::setNames(paste0("spend_", channels), channels)
  driver[intersect(names(exposure), channels)] <- exposure[intersect(names(exposure), channels)]
  sales <- wide(d, "sales", ufs, weeks)
  y_scale <- mean(sales)
  y <- sales / y_scale
  C <- length(channels)
  x <- list()
  xbar <- matrix(0, C, U)
  xnorm <- matrix(0, C, U)
  pad <- matrix(0, C, U)
  spend <- numeric(C)
  for (c in seq_len(C)) {
    s <- wide(d, paste0("spend_", channels[c]), ufs, weeks)
    drv <- if (driver[[c]] == paste0("spend_", channels[c])) s else wide(d, driver[[c]], ufs, weeks)
    xnorm[c, ] <- rowMeans(drv)
    xt <- drv / ifelse(xnorm[c, ] > 0, xnorm[c, ], 1)
    pad[c, ] <- rowMeans(xt[, seq_len(min(13L, T)), drop = FALSE])
    x[[c]] <- cbind(matrix(pad[c, ], U, L), xt)
    spend[c] <- sum(s)
    xbar[c, ] <- if (sum(drv) > 0) xnorm[c, ] * spend[c] / sum(drv) else xnorm[c, ]
  }
  paid_by_sale <- c(intersect(names(exposure), channels), prior_only)
  commission <- lapply(paid_by_sale, function(ch) commission_rate(d, ch))
  names(commission) <- paid_by_sale
  b <- base_terms(d, weeks)
  ctrl_center <- list()
  ctrl_sd <- numeric(length(spec$controls))
  ctrl <- lapply(seq_along(spec$controls), function(i) {
    lv <- log(pmax(wide(d, spec$controls[i], ufs, weeks), 1e-9))
    ctrl_center[[i]] <<- rowMeans(lv)
    lv <- lv - rowMeans(lv)
    s <- stats::sd(as.vector(lv))
    ctrl_sd[i] <<- if (s > 0) s else 1
    lv / ctrl_sd[i]
  })
  # brand queries equation: channels other than search
  med_p <- match("brand_queries", spec$controls)
  med_c <- if (is.na(med_p)) integer() else which(!startsWith(channels, "search"))
  pr <- spec$roi_prior
  if (!is.null(pr) && nrow(pr) == 0) pr <- NULL
  if (!is.null(pr) && !all(pr$channel %in% all_channels)) stop("roi_prior names channels not in the panel")
  if (!is.null(pr) && any(pr$channel %in% dropped)) {
    stop("roi_prior names a channel with no spend in the fit window: ", paste(intersect(pr$channel, dropped), collapse = " "))
  }
  hp <- if (is.null(pr)) rep(0L, C) else as.integer(channels %in% pr$channel)
  pm <- if (is.null(pr)) rep(0, C) else pr$mean[match(channels, pr$channel)]
  ps <- if (is.null(pr)) rep(1, C) else pr$sd[match(channels, pr$channel)]
  cells <- prior_cells(pr, channels, panel_ufs = sort(unique(panel$uf)), ufs = ufs, weeks = weeks,
                       hier = spec$hier)
  meta0 <- list(channels = channels, ufs = ufs, L = L, driver = driver, xnorm = xnorm, pad = pad,
                commission = commission)
  po_meta <- NULL
  if (length(prior_only)) {
    ref_cols <- max(1L, T - 51L):T
    ref_wide <- lapply(prior_only, function(ch) channel_cost(meta0, ch, d, weeks)[, ref_cols, drop = FALSE])
    names(ref_wide) <- prior_only
    po_meta <- list(channels = prior_only, note = PRIOR_ONLY_NOTE, ref_wide = ref_wide,
                    ref_total = vapply(ref_wide, sum, numeric(1)))
  }
  cell_spend <- spend
  for (c in which(!vapply(cells, is.null, logical(1)))) {
    cl <- cells[[c]]
    drv <- wide(d, driver[[c]], ufs, weeks)
    a_x <- test_arms(drv, cl$test, ufs, weeks, cl$rows)
    a_s <- test_arms(cost_wide(meta0, c, d, weeks), cl$test, ufs, weeks, cl$rows)
    norm <- ifelse(xnorm[c, ] > 0, xnorm[c, ], 1)
    cells[[c]]$high <- cbind(matrix(pad[c, ], U, L), a_x$high / norm)
    cells[[c]]$low <- cbind(matrix(pad[c, ], U, L), a_x$low / norm)
    cells[[c]]$up <- a_x$up
    cell_spend[c] <- sum(a_s$high - a_s$low)
  }
  if (any(cell_spend <= 0)) stop("an experiment in roi_prior changes no spend in its cells")
  stan <- list(
    U = U, T = T, C = C, hier = as.integer(spec$hier),
    xbar = xbar / y_scale, spend = spend / y_scale,
    y = lapply(seq_len(U), function(u) y[u, ]), size = rowMeans(y),
    trend = b$trend, K = ncol(b$fourier), fourier = b$fourier,
    H = ncol(b$holidays), holidays = b$holidays, promo = b$promo,
    P = length(ctrl), ctrl = ctrl,
    has_prior = hp, prior_mean = ifelse(hp == 1, pm, 0), prior_sd = ifelse(hp == 1, ps, 1),
    cell_spend = cell_spend / y_scale,
    med = as.integer(!is.na(med_p)), med_p = if (is.na(med_p)) 0L else med_p,
    M = length(med_c), med_c = as.array(med_c),
    N_cell = 0L, cell_n = as.array(rep(0L, C)), cell_u = integer(), cell_t = integer(),
    cell_dh = numeric(),
    cell_up = as.array(vapply(cells, function(cl) if (is.null(cl)) 0L else as.integer(cl$up), integer(1))),
    nu = STUDENT_NU, grainsize = 1L, likelihood = 1L
  )
  list(stan = stan, meta = list(channels = channels, all_channels = all_channels, dropped = dropped,
                                ufs = ufs, weeks = weeks, L = L, hier = spec$hier, xbar = xbar, xnorm = xnorm,
                                driver = driver, commission = commission, pad = pad, x = x, cells = cells,
                                y_scale = y_scale, size = rowMeans(y), y_obs = sales,
                                base = list(origin = weeks[1], mid = mean(weeks), holidays = colnames(b$holidays),
                                            controls = spec$controls, ctrl_center = ctrl_center,
                                            ctrl_sd = ctrl_sd),
                                design = c(b, list(ctrl = ctrl)),
                                med = if (is.na(med_p)) NULL else list(p = med_p, channels = med_c),
                                prior_only = po_meta))
}

# Commission rate of a channel paid by sale, from the export:
# its spend over the sales the platform attributes to it (attributed
# conversions times the week's order value, sales / orders). NA when the
# panel lacks the attributed conversions or the orders.
commission_rate <- function(d, ch) {
  conv <- paste0("platform_conv_", ch)
  if (!all(c(conv, "orders") %in% names(d))) {
    return(list(rate = NA_real_, attributed_sales = NA_real_, source = "no attributed conversions in the panel"))
  }
  ok <- d$orders > 0
  attributed <- sum(d[[conv]][ok] * d$sales[ok] / d$orders[ok])
  list(rate = sum(d[[paste0("spend_", ch)]]) / attributed, attributed_sales = attributed,
       source = "export: spend / attributed sales (attributed conversions x sales / orders), fit window")
}

# Cost of channel c by UF and week of panel p (U x weeks, R$): its spend, or
# for a channel paid by sale with a known commission rate, the
# rate times the sales the platform attributes to it. A cell whose platform
# report is missing (the export has gaps in 2025) costs its exported spend.
cost_wide <- function(meta, c, p, weeks) channel_cost(meta, meta$channels[c], p, weeks)

# cost_wide by channel name: also for a prior-only channel, whose
# commission rate meta$commission keeps though it is not among meta$channels.
channel_cost <- function(meta, ch, p, weeks) {
  cm <- meta$commission[[ch]]
  spend <- wide(p, paste0("spend_", ch), meta$ufs, weeks)
  if (is.null(cm) || !is.finite(cm$rate)) return(spend)
  v <- paste0("platform_conv_", ch)
  conv <- matrix(NA_real_, length(meta$ufs), length(weeks))
  conv[cbind(match(p$uf, meta$ufs), match(p$week, weeks))] <- p[[v]]
  aov <- wide(p, "sales", meta$ufs, weeks) / pmax(wide(p, "orders", meta$ufs, weeks), 1e-9)
  ifelse(is.na(conv), spend, cm$rate * conv * aov)
}

# Driver of channel c (spend or exposure) over the weeks `weeks` of panel p,
# over the fit's UF means, with the fit's padding: U x (L + weeks).
channel_x <- function(meta, c, p, weeks) {
  s <- wide(p, meta$driver[[c]], meta$ufs, weeks)
  cbind(matrix(meta$pad[c, ], nrow(s), meta$L), s / ifelse(meta$xnorm[c, ] > 0, meta$xnorm[c, ], 1))
}

#' The two arms of a geo test in a U x weeks matrix `s` of a channel's spend
#' (or exposure) as the panel holds it, `ufs` and `weeks` naming its rows and
#' columns. Returns `high` and `low` (the matrix under each arm,
#' equal to `s` outside the test's cells), `up` (TRUE when the panel holds
#' the lower arm, so the higher one is the counterfactual), and the cells'
#' `rows` and `cols`.
#'
#' A test not in the panel (`applied` FALSE, the default) is a counterfactual
#' on the panel: scale below 1 lowers the cells (0 switches them off), above
#' 1 raises them. A test in the panel (`applied` TRUE) shows one arm: with
#' scale above 1 the panel holds the higher arm and the lower is it over the
#' scale; with scale between 0 and 1 the panel holds the lower one and the
#' higher is it over the scale; a switch-off (scale 0) shows no spend, so the
#' higher arm is the planned spend imputed per cell, the UF's mean over the
#' pre-test weeks (before the test, less `pre_mask`) times the controls'
#' spend that week over their pre-test mean. Its sum over the cells is
#' geo_spend_changed's.
test_arms <- function(s, test, ufs, weeks, rows = NULL) {
  if (is.null(rows)) rows <- match(unlist(test$ufs), ufs)
  if (anyNA(rows)) stop("the test on ", test$channel, " names UFs not in the panel")
  start <- as.Date(test$start)
  cols <- which(weeks >= start & weeks <= as.Date(test$end))
  if (length(cols) == 0) stop("the test on ", test$channel, " has no week in the panel")
  scale <- if (is.null(test$scale)) 0 else as.numeric(test$scale)
  if (!is.finite(scale) || scale < 0 || scale == 1) stop("a test's scale must be 0 or more, and not 1")
  high <- s
  low <- s
  cell <- s[rows, cols, drop = FALSE]
  if (!isTRUE(test$applied)) {
    up <- scale > 1
    if (up) high[rows, cols] <- scale * cell else low[rows, cols] <- scale * cell
  } else if (scale > 1) {
    up <- FALSE
    low[rows, cols] <- cell / scale
  } else if (scale > 0) {
    up <- TRUE
    high[rows, cols] <- cell / scale
  } else {
    up <- TRUE
    ctrl <- match(unlist(test$controls), ufs)
    if (length(ctrl) == 0 || anyNA(ctrl)) {
      stop("the switch-off on ", test$channel, " needs control UFs of the panel to impute the planned spend")
    }
    pre <- which(weeks < start & !weeks %in% as_dates(test$pre_mask))
    if (length(pre) == 0) stop("no pre-test week to impute the planned spend of the test on ", test$channel)
    ctrl_week <- colSums(s[ctrl, , drop = FALSE])
    base <- mean(ctrl_week[pre])
    if (!(base > 0)) stop("the controls of the test on ", test$channel, " have no pre-test spend")
    high[rows, cols] <- outer(rowMeans(s[rows, pre, drop = FALSE]), ctrl_week[cols] / base)
  }
  list(high = high, low = low, up = up, rows = rows, cols = cols)
}

# Cells of each channel's experiment in roi_prior: row indices
# (UFs), week indices of the fit window and the test (scale, applied,
# controls, pre_mask), or NULL for a channel whose prior has no
# cells (or no prior). The national model (one row) takes only an
# experiment on every UF of the panel.
prior_cells <- function(pr, channels, panel_ufs, ufs, weeks, hier) {
  cells <- vector("list", length(channels))
  if (is.null(pr) || !all(c("ufs", "start", "end") %in% names(pr))) return(cells)
  col_or <- function(v, i, default) if (v %in% names(pr)) pr[[v]][[i]] else default
  for (i in seq_len(nrow(pr))) {
    c <- match(pr$channel[i], channels)
    test <- list(channel = pr$channel[i], ufs = unlist(pr$ufs[[i]]), start = as.Date(pr$start[i]),
                 end = as.Date(pr$end[i]), scale = as.numeric(col_or("scale", i, 0)),
                 applied = isTRUE(as.logical(col_or("applied", i, FALSE))),
                 controls = unlist(col_or("controls", i, NULL)), pre_mask = col_or("pre_mask", i, NULL))
    cols <- which(weeks >= test$start & weeks <= test$end)
    if (length(cols) == 0) stop("the experiment on ", pr$channel[i], " has no week in the fit window")
    if (hier) {
      rows <- match(test$ufs, ufs)
      if (anyNA(rows)) stop("the experiment on ", pr$channel[i], " names UFs not in the panel")
    } else {
      if (!setequal(test$ufs, panel_ufs)) {
        stop("an experiment on part of the UFs needs the hierarchical model (hier = TRUE)")
      }
      rows <- 1L
    }
    cells[[c]] <- list(rows = rows, cols = cols, test = test)
  }
  cells
}

# Media curve of channel c at one shape (decay, kappa, slope): Hill saturation
# of the geometric adstock (weights normalised to sum 1) of spend over its
# mean, for every UF and week of the fit window, UF-major. mmm_iroas and
# mmm_response compute the same curve from the shape columns of the draws.
media_curve <- function(dat, c, decay, kappa, slope) {
  as.vector(t(hill_adstock(dat$meta$x[[c]], dat$meta$L, decay, kappa, slope)))
}

# U x T media curve of x (U x (L + T): L padding columns, then spend over its
# mean by week).
hill_adstock <- function(x, L, decay, kappa, slope) {
  T <- ncol(x) - L
  w <- decay^(0:L)
  w <- w / sum(w)
  a <- Reduce(`+`, lapply(0:L, function(l) w[l + 1] * x[, L + seq_len(T) - l, drop = FALSE]))
  stats::plogis(slope * (log(a + 1e-9) - log(kappa)))
}

# Counted cells of channel c at one shape set.
# `gain`: per UF, the lift of one unit of the channel's coefficient, the media
# curve of the test's higher arm minus its lower arm summed over the counted
# weeks (zero in other UFs); `u`, `t`, `dh`: each counted cell (UF, week) and
# that curve difference. The cells are the experiment's test UFs and weeks,
# the arms those of test_arms (mmm_data). Without an experiment, a channel in
# the brand queries equation (`mediated`) counts every UF and week of the fit
# window, switched off in all of them (the panel holds the higher arm); any
# other channel's gain is then the curve summed over the fit window (a
# prior without cells is on the fit-window iROAS).
cell_gain <- function(dat, c, decay, kappa, slope, mediated = FALSE) {
  L <- dat$meta$L
  x <- dat$meta$x[[c]]
  cell <- dat$meta$cells[[c]]
  if (is.null(cell) && !mediated) {
    return(list(gain = rowSums(hill_adstock(x, L, decay, kappa, slope)), u = integer(), t = integer(),
                dh = numeric()))
  }
  if (is.null(cell)) {
    rows <- seq_len(nrow(x))
    cols <- seq_len(ncol(x) - L)
    high <- x
    low <- x
    low[, cols + L] <- 0
  } else {
    rows <- cell$rows
    cols <- cell$cols
    high <- cell$high
    low <- cell$low
  }
  dh <- pmax((hill_adstock(high, L, decay, kappa, slope) - hill_adstock(low, L, decay, kappa, slope))[rows, cols, drop = FALSE], 0)
  gain <- numeric(nrow(x))
  gain[rows] <- rowSums(dh)
  list(gain = gain, u = rep(rows, times = length(cols)), t = rep(cols, each = length(rows)), dh = as.vector(dh))
}

# A shape set as a tibble (channel, decay, kappa, slope) in the model's
# channel order. Shapes of other channels (one left out of the model for
# lack of spend) are ignored.
check_shapes <- function(shapes, channels) {
  shapes <- tibble::as_tibble(shapes)
  stopifnot(all(c("channel", "decay", "kappa", "slope") %in% names(shapes)))
  if (anyDuplicated(shapes$channel)) stop("shapes name a channel more than once")
  if (!all(channels %in% shapes$channel)) {
    stop("shapes must name every channel of the model: missing ", paste(setdiff(channels, shapes$channel), collapse = " "))
  }
  shapes[match(channels, shapes$channel), c("channel", "decay", "kappa", "slope")]
}

shape_label <- function(shapes) {
  paste(sprintf("%s %g/%g/%g", shapes$channel, shapes$decay, shapes$kappa, shapes$slope), collapse = "; ")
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

#' Fit a Stan MMM (M3 to M6) with fixed shapes.
#'
#' `shapes` (a tibble channel, decay, kappa, slope) fixes one shape set;
#' otherwise rank_shapes() ranks the grid on held-out weeks and the best
#' `n_sets` sets (at most MAX_SETS) are fitted. Each set is one Stan fit with
#' the base, the media coefficients and the noise sampled. The fits are
#' combined by stacking weights on leave one week out predictive densities
#' (PSIS, loo package): the draws are a mixture with a share of draws per set
#' equal to its weight, and carry each set's shapes as constant columns.
#'
#' Returns an `mmm_fit`: `draws`, `spec`, `diag` (one row: worst rhat, worst
#' ESS bulk and total divergences over the fits, their count and how many
#' break the convergence rule), `stack` (one row per fit: shapes, held-out error,
#' weight and diagnostics) and `ranking`.
#'
#' Sampling settings of each fit (none changes the model): chains start from
#' Pathfinder draws (central values if Pathfinder fails); warmup in two
#' stages, a diagonal metric for `pre_warmup` iterations and then `warmup`
#' iterations started from stage 1's draws, metric and step size, with the
#' metric `metric` (by default dense when the model has at most
#' DENSE_MAX_PARS unconstrained parameters, diagonal otherwise: a dense
#' metric estimated from a few hundred warmup draws of a model with more
#' parameters than that is rank deficient and makes the steps tiny); then
#' `sampling` draws per chain (2000 in the study's fits).
#' A fit still running after `time_limit` seconds is killed by a watchdog
#' process and fit_mmm() signals an error of class "mmm_timeout".
#' `likelihood = FALSE` samples the program with its likelihood off (the
#' sales and brand queries equations leave the target, the experiment priors
#' of roi_prior stay): draws from the prior, for the prior predictive check.
#' Prior-only channels (spec$prior_only) get their lognormal(0, 1)
#' iROAS draws as columns iroas_prior[k] (prior_only_draws).
fit_mmm <- function(panel, spec, chains = 4, warmup = 500, sampling = 2000, threads = 1, seed,
                    fit_end = FIT_END, time_limit = FIT_TIME_LIMIT, pre_warmup = 150,
                    max_treedepth = 10, adapt_delta = 0.95, shapes = NULL, n_sets = N_SETS,
                    parallel_chains = chains, metric = NULL, likelihood = TRUE) {
  if (n_sets > MAX_SETS) stop(sprintf("n_sets is %d: ruling R19 allows at most %d shape sets", n_sets, MAX_SETS))
  if (n_sets < 1) stop("n_sets must be at least 1")
  if (!isTRUE(likelihood) && is.null(shapes)) stop("a prior fit (likelihood off) needs its shapes given")
  t0 <- proc.time()[["elapsed"]]
  dat <- mmm_data(panel, spec, fit_end)
  channels <- dat$meta$channels
  if (!is.null(shapes)) {
    ranking <- NULL
    sets <- tibble::tibble(label = shape_label(check_shapes(shapes, channels)), heldout_rmse = NA_real_,
                           shapes = list(check_shapes(shapes, channels)))
  } else {
    ranking <- rank_shapes(panel, spec, fit_end)
    sets <- ranking[seq_len(min(n_sets, nrow(ranking))), ]
  }
  rank_seconds <- proc.time()[["elapsed"]] - t0
  mod <- mmm_model()
  fits <- lapply(seq_len(nrow(sets)), function(k) {
    fit_one_set(mod, dat, spec, sets$shapes[[k]], seed = seed + k - 1, chains = chains,
                parallel_chains = parallel_chains, warmup = warmup, sampling = sampling,
                threads = threads, time_limit = time_limit, pre_warmup = pre_warmup,
                max_treedepth = max_treedepth, adapt_delta = adapt_delta, metric = metric,
                likelihood = likelihood)
  })
  weights <- stack_weights(lapply(fits, `[[`, "loo"))
  draws <- stack_draws(lapply(fits, `[[`, "draws"), weights, seed)
  po <- prior_only_draws(dat$meta, nrow(draws), seed)
  for (v in names(po)) draws[[v]] <- po[[v]]
  stack <- do.call(rbind, lapply(seq_along(fits), function(k) {
    sh <- sets$shapes[[k]]
    wide_shapes <- stats::setNames(as.list(c(sh$decay, sh$kappa, sh$slope)),
                                   c(paste0("decay_", sh$channel), paste0("kappa_", sh$channel),
                                     paste0("slope_", sh$channel)))
    cbind(tibble::tibble(set = k, label = sets$label[k], heldout_rmse = sets$heldout_rmse[k],
                         weight = weights[k]),
          fits[[k]]$diag, tibble::as_tibble(wide_shapes))
  }))
  stack <- tibble::as_tibble(stack)
  stack$failed <- task12_failed(stack)
  diag <- tibble::tibble(
    rhat_max = max(stack$rhat_max),
    ess_bulk_min = min(stack$ess_bulk_min),
    n_divergent = sum(stack$n_divergent),
    seconds = proc.time()[["elapsed"]] - t0,
    n_draws = sum(stack$n_draws),
    n_max_treedepth = sum(stack$n_max_treedepth),
    init = paste(unique(stack$init), collapse = ", "),
    init_seconds = sum(stack$init_seconds),
    n_chains_replaced = sum(stack$n_chains_replaced),
    n_fits = nrow(stack),
    n_fits_failed = sum(stack$failed),
    max_divergent_share = max(stack$n_divergent / stack$n_draws),
    rank_seconds = rank_seconds,
    stan_seconds_max = max(stack$seconds)
  )
  structure(list(draws = draws, spec = spec, diag = diag, stack = stack, ranking = ranking,
                 method = method_label(spec), channels = channels, all_channels = dat$meta$all_channels,
                 meta = dat$meta, type = "stan", loos = lapply(fits, `[[`, "loo"),
                 cache = new.env(parent = emptyenv())),
            class = "mmm_fit")
}

#' fit_mmm() that records a failure instead of stopping: an
#' error (a timeout of the watchdog, chains that do not start) gives an
#' `mmm_failed` fit with the error and the seconds spent, and every estimate
#' read from it is NA with the note "fit failed: ...". `method` labels a fit
#' that is not a Stan MMM (Robyn).
fit_mmm_safe <- function(panel, spec, ..., fitter = fit_mmm, method = NULL) {
  t0 <- proc.time()[["elapsed"]]
  fit_end <- list(...)[["fit_end"]]
  tryCatch(fitter(panel, spec, ...), error = function(e) {
    mmm_failed(spec, e, channels = panel_channels(panel), seconds = proc.time()[["elapsed"]] - t0,
               method = method, fit_end = if (is.null(fit_end)) FIT_END else fit_end)
  })
}

#' A failed fit: the method, the channels, the error and its class, the last
#' week of its fit window (`fit_end`, for the weeks a forecast would have
#' covered) and diagnostics with `failed` TRUE.
mmm_failed <- function(spec, error, channels = character(), seconds = NA_real_, method = NULL,
                       fit_end = FIT_END) {
  if (is.null(method)) method <- if (inherits(spec, "mmm_spec")) method_label(spec) else NA_character_
  msg <- conditionMessage(error)
  structure(list(spec = spec, method = method, channels = channels, all_channels = channels, type = "failed",
                 error = msg, error_class = class(error)[1], fit_end = as.character(fit_end),
                 diag = tibble::tibble(rhat_max = NA_real_, ess_bulk_min = NA_real_, n_divergent = NA_integer_,
                                       seconds = seconds, failed = TRUE, error = msg)),
            class = c("mmm_failed", "mmm_fit"))
}

# NA estimate rows for every channel of a failed fit.
failed_rows <- function(fit, estimand) {
  tibble::tibble(method = fit$method, estimand = estimand, channel = fit$all_channels, test_id = NA_character_,
                 value = NA_real_, lo = NA_real_, hi = NA_real_, note = paste("fit failed:", fit$error))
}

# Convergence rule for one Stan fit: R-hat above 1.01, bulk ESS below 400 or over 1% divergent draws fail.
task12_failed <- function(d) {
  d$rhat_max > 1.01 | d$ess_bulk_min < 400 | d$n_divergent > 0.01 * d$n_draws
}

# One Stan fit at a fixed shape set: diagnostics (rhat and ESS bulk over every
# quantity but log_lik), draws of the quantities iROAS and response need with
# the shapes as constant columns, and the leave one week out loo object.
fit_one_set <- function(mod, dat, spec, shapes, seed, chains, parallel_chains, warmup, sampling, threads,
                        time_limit, pre_warmup, max_treedepth, adapt_delta, metric = NULL, likelihood = TRUE) {
  sdat <- dat$stan
  sdat$likelihood <- as.integer(isTRUE(likelihood))
  sdat$h <- lapply(seq_along(dat$meta$channels), function(c) {
    media_curve(dat, c, shapes$decay[c], shapes$kappa[c], shapes$slope[c])
  })
  med_c <- dat$meta$med$channels
  cg <- lapply(seq_along(dat$meta$channels), function(c) {
    g <- cell_gain(dat, c, shapes$decay[c], shapes$kappa[c], shapes$slope[c], mediated = c %in% med_c)
    if (!c %in% med_c) g[c("u", "t", "dh")] <- list(integer(), integer(), numeric())
    g
  })
  sdat$cell_h <- do.call(rbind, lapply(cg, `[[`, "gain"))
  sdat$cell_n <- as.array(vapply(cg, function(g) length(g$dh), integer(1)))
  sdat$N_cell <- sum(sdat$cell_n)
  sdat$cell_u <- as.array(as.integer(unlist(lapply(cg, `[[`, "u"))))
  sdat$cell_t <- as.array(as.integer(unlist(lapply(cg, `[[`, "t"))))
  sdat$cell_dh <- as.array(as.numeric(unlist(lapply(cg, `[[`, "dh"))))
  t0 <- proc.time()[["elapsed"]]
  dog <- start_watchdog(basename(mod$exe_file()), time_limit)
  on.exit(stop_watchdog(dog), add = TRUE)
  timeout <- function() {
    stop(structure(class = c("mmm_timeout", "error", "condition"), list(
      message = sprintf("Stan fit (%s, shapes %s) killed by the watchdog after %.0f s", method_label(spec),
                        shape_label(shapes), proc.time()[["elapsed"]] - t0),
      call = NULL)))
  }
  run <- function(...) {
    out <- tryCatch(mod$sample(data = sdat, chains = chains, parallel_chains = parallel_chains,
                               threads_per_chain = threads, seed = seed, refresh = 0,
                               show_messages = FALSE, show_exceptions = FALSE, ...),
                    error = function(e) e)
    if (file.exists(dog$flag)) timeout()
    if (inherits(out, "error")) stop(out)
    out
  }
  # A fit repeats its draws only with one thread per chain (threads = 1, the
  # default). Pathfinder runs its paths on the chain's threads: with more of them
  # the paths, and the order their draws are written in, change from run to run;
  # and reduce_sum's scheduling changes the order its partial sums are added in,
  # so the log density can differ in its last digits
  init <- mmm_inits(mod, sdat, chains, threads, seed)
  init_seconds <- proc.time()[["elapsed"]] - t0
  if (file.exists(dog$flag)) timeout()
  stage1 <- run(iter_warmup = pre_warmup, iter_sampling = 10, init = init$init, metric = "diag_e",
                max_treedepth = 6, adapt_delta = 0.8)
  # A chain that failed in stage 1 (CmdStan rejected its initial value, or its
  # output was not read back) is replaced by one with draws, so stage 2 always
  # runs `chains` chains; the diagnostics count the replaced chains. Chains are
  # counted as they appear in the draws.
  lp1 <- posterior::as_draws_df(stage1$draws("lp__"))
  ok <- sort(unique(lp1$.chain[is.finite(lp1$lp__)]))
  metric1 <- stage1$inv_metric(matrix = TRUE)
  step1 <- stage1$metadata()$step_size_adaptation
  if (length(ok) == 0 || max(ok) > min(length(metric1), length(step1))) {
    stop("no usable chain after the first warmup stage")
  }
  carry <- stage1_carry(ok, chains)
  from <- carry$from
  last <- draws_to_inits(stage1, mod, from, last = TRUE)
  if (is.null(metric)) metric <- if (length(diag(metric1[[1]])) <= DENSE_MAX_PARS) "dense_e" else "diag_e"
  inv <- if (metric == "dense_e") metric1[from] else lapply(metric1[from], diag)
  fit <- run(iter_warmup = warmup, iter_sampling = sampling, init = last, metric = metric,
             inv_metric = inv, step_size = step1[from], init_buffer = 25,
             max_treedepth = max_treedepth, adapt_delta = adapt_delta)
  seconds <- proc.time()[["elapsed"]] - t0
  summ <- fit$summary(variables = NULL, "rhat", "ess_bulk")
  summ <- summ[!startsWith(summ$variable, "log_lik"), ]
  sampler <- fit$diagnostic_summary(c("divergences", "treedepth"), quiet = TRUE)
  lo <- NULL                             # a prior fit (likelihood off) has no predictive density to stack by
  if (isTRUE(likelihood)) {
    ll <- posterior::as_draws_array(fit$draws("log_lik"))
    ll <- unclass(ll)
    lo <- suppressWarnings(loo::loo(ll, r_eff = loo::relative_eff(exp(ll))))
  }
  diag <- tibble::tibble(
    rhat_max = max(summ$rhat, na.rm = TRUE),
    ess_bulk_min = min(summ$ess_bulk, na.rm = TRUE),
    n_divergent = sum(sampler$num_divergent),
    seconds = seconds,
    n_draws = posterior::ndraws(fit$draws("lp__")),
    n_chains = posterior::nchains(fit$draws("lp__")),
    n_max_treedepth = sum(sampler$num_max_treedepth),
    init = init$source,
    init_seconds = init_seconds,
    n_chains_replaced = carry$replaced,
    metric = metric,
    elpd_loo = if (is.null(lo)) NA_real_ else lo$estimates["elpd_loo", "Estimate"],
    pareto_k_over_0.7 = if (is.null(lo)) NA_integer_ else sum(loo::pareto_k_values(lo) > 0.7)
  )
  # the base always (decomposition, forecasts, predictive checks); for a fit
  # with brand queries also their path and equation (iROAS and response by
  # intervention, forecasts of brand queries)
  vars <- c("iroas", "iroas_cell", "beta", "beta_u", "sigma", "alpha", "trend_coef",
            if (sdat$K > 0) "fourier_coef", if (sdat$H > 0) "holiday_coef", "promo_coef",
            if (sdat$P > 0) "ctrl_coef")
  if (sdat$med == 1) vars <- c(vars, "gamma", "bq_alpha", "bq_season", "sigma_bq")
  d <- posterior::as_draws_matrix(fit$draws(vars))
  d <- as.data.frame(unclass(d))
  for (c in seq_along(dat$meta$channels)) {
    d[[sprintf("decay[%d]", c)]] <- shapes$decay[c]
    d[[sprintf("kappa[%d]", c)]] <- shapes$kappa[c]
    d[[sprintf("slope[%d]", c)]] <- shapes$slope[c]
  }
  list(diag = diag, draws = d, loo = lo)
}

# The stage 1 chain each of the `chains` stage 2 chains carries on from, given
# the stage 1 chains with finite draws (`ok`): chain k from the k-th of them,
# cycling when some failed, and how many stage 2 chains were so replaced.
stage1_carry <- function(ok, chains) {
  list(from = ok[(seq_len(chains) - 1) %% length(ok) + 1], replaced = as.integer(chains - length(ok)))
}

# Stacking weights of the fits from their pointwise (by week) leave one week
# out elpd. Only the pointwise values are used, so a fit that lost a chain
# (fewer draws) still enters; loo_model_weights() refuses lists whose loo
# objects have different numbers of draws.
stack_weights <- function(loos) {
  if (length(loos) == 1) return(1)
  lpd <- do.call(cbind, lapply(loos, function(l) l$pointwise[, "elpd_loo"]))
  w <- as.numeric(loo::stacking_weights(lpd))
  w / sum(w)
}

# Mixture of the fits' draws: as many draws as the smallest fit has, a share
# `weights[k]` (largest remainder) taken at random from fit k.
stack_draws <- function(draws, weights, seed) {
  n <- min(vapply(draws, nrow, integer(1)))
  raw <- weights * n
  take <- floor(raw)
  short <- n - sum(take)
  if (short > 0) {
    extra <- order(raw - take, decreasing = TRUE)[seq_len(short)]
    take[extra] <- take[extra] + 1
  }
  set.seed(seed)
  parts <- lapply(seq_along(draws), function(k) {
    if (take[k] == 0) return(NULL)
    draws[[k]][sort(sample.int(nrow(draws[[k]]), take[k])), , drop = FALSE]
  })
  posterior::as_draws_df(do.call(rbind, parts))
}

#' Draws of the iROAS of each prior-only channel: lognormal(0, 1),
#' the prior every channel's iROAS takes in mmm.stan, with no data update;
#' `n` draws from the stream "prior_only" of `seed`, a data frame with columns
#' iroas_prior[k], k indexing meta$prior_only$channels (no columns without
#' one).
prior_only_draws <- function(meta, n, seed) {
  po <- meta$prior_only$channels
  if (length(po) == 0) return(data.frame())
  v <- with_seed(stream_seed(seed, "prior_only"), matrix(stats::rlnorm(n * length(po), 0, 1), n))
  stats::setNames(as.data.frame(v), sprintf("iroas_prior[%d]", seq_along(po)))
}

# Channels of a fit that are prior only; none for M1, M2 and fits
# made before affiliates became prior only.
prior_only_channels <- function(fit) {
  po <- fit$meta$prior_only$channels
  if (is.null(po)) character() else po
}

# Every channel a plan of the fit spends on: the model's, then the prior-only ones.
plan_channels <- function(fit) c(fit$channels, prior_only_channels(fit))

#' iROAS draws of prior-only channel `ch` of a fit.
prior_iroas <- function(fit, ch) {
  k <- match(ch, prior_only_channels(fit))
  if (is.na(k)) stop("not a prior only channel of the fit: ", ch)
  fit$draws[[sprintf("iroas_prior[%d]", k)]]
}

# Watchdog: an R process that, after `limit` seconds, writes a flag file and
# kills the CmdStan processes of this R session (inst/watchdog.R).
start_watchdog <- function(exe, limit) {
  flag <- tempfile("watchdog-", fileext = ".flag")
  script <- system.file("watchdog.R", package = "mixfit")
  if (!nzchar(script)) stop("watchdog.R not found in the mixfit package")
  proc <- processx::process$new(
    file.path(R.home("bin"), "Rscript"),
    c("--vanilla", script, Sys.getpid(), limit, exe, flag),
    env = c("current", R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep)),
    stdout = NULL, stderr = NULL, cleanup = TRUE)
  list(proc = proc, flag = flag)
}

stop_watchdog <- function(dog) {
  if (dog$proc$is_alive()) dog$proc$kill()
  invisible(NULL)
}

# Initial values, one list per chain, from a fit's draws. `which` names
# Pathfinder paths (by the path__ column: paths run at once can write their
# draws interleaved) or chains of an MCMC fit (in the order of the chains that
# finished). Each takes the draw with the highest
# log density among the finite ones, or the last one (last = TRUE, for a chain
# that carries on). The draws are read back from CSV with 6 significant
# digits, so the shares are renormalised to sum to 1: otherwise CmdStan
# rejects the initial value and the chain fails.
draws_to_inits <- function(fit, mod, which, last = FALSE) {
  pars <- mod$variables()$parameters
  d <- posterior::as_draws_df(fit$draws())
  group <- if (inherits(fit, "CmdStanPathfinder")) {
    if (is.null(d$path__)) stop("Pathfinder draws without a path__ column")
    d$path__
  } else {
    d$.chain
  }
  lapply(which, function(g) {
    rows <- which(group == g & is.finite(d$lp__))
    if (length(rows) == 0) stop("no finite draw in path or chain ", g)
    row <- if (last) max(rows) else rows[which.max(d$lp__[rows])]
    rv <- posterior::as_draws_rvars(d[row, ])
    keep <- names(pars)[names(pars) %in% names(rv)]
    stats::setNames(lapply(keep, function(v) {
      x <- as.vector(posterior::draws_of(rv[[v]]))
      if (v == "media_share") x <- x / sum(x)
      dims <- pars[[v]]$dimensions
      if (length(dims) == 1 && dims[1] == 0) x[1] else array(x, dim = dim(rv[[v]]))
    }), keep)
  })
}

# Initial values: the best draw of each Pathfinder path; if Pathfinder fails,
# central values (base at the UF's mean sales, iROAS 1) with a small jitter.
mmm_inits <- function(mod, sdat, chains, threads, seed) {
  pf <- tryCatch(
    suppressWarnings(mod$pathfinder(data = sdat, seed = seed, num_paths = chains,
                                    psis_resample = FALSE, num_threads = threads, refresh = 0,
                                    show_messages = FALSE, show_exceptions = FALSE)),
    error = function(e) NULL)
  if (!is.null(pf) && all(pf$return_codes() == 0)) {
    init <- tryCatch(draws_to_inits(pf, mod, seq_len(chains)), error = function(e) NULL)
    if (!is.null(init)) return(list(init = init, source = "pathfinder"))
  }
  s <- sdat
  set.seed(seed)
  init <- lapply(seq_len(chains), function(i) {
    j <- function(n, sd = 0.05) stats::rnorm(n, 0, sd)
    list(alpha = log(s$size) - 0.1 + j(s$U), trend_coef = j(1), fourier_coef = j(s$K),
         holiday_coef = j(s$H), promo_coef = j(1), ctrl_coef = j(s$P),
         media_total = sum(s$spend), media_share = s$spend / sum(s$spend),
         tau = rep(0.1, if (s$hier == 1) s$C else 0),
         z = lapply(seq_len(if (s$hier == 1) s$C else 0), function(c) j(s$U)),
         sigma = 0.05,
         bq_alpha = as.array(j(if (s$med == 1) s$U else 0)),
         bq_season = as.array(j(if (s$med == 1) 2 + s$K + s$H else 0)),
         gamma_m = as.array(j(s$M)), sigma_bq = as.array(rep(0.5, s$med)))
  })
  list(init = init, source = "central")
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
