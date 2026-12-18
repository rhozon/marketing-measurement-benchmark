# Marketing mix models: specs, fits (M1 by lm, M3 to M6 by inst/stan/mmm.stan),
# iROAS and the response to a budget.

FIT_END <- "2024-12-30"   # last week of the fit window; 2025 is held out
FOURIER_PAIRS <- 3L
STUDENT_NU <- 5
FIT_TIME_LIMIT <- 60 * 60 # seconds; a CmdStan fit still running is killed (stop rule). 60
                          # minutes since ruling R20 doubled the draws: an M6 fit with 1000
                          # draws per chain took up to 920 s in pilot run 3

# Shapes of the Stan MMMs (ruling R19), fixed here before any fit. Each
# channel's adstock decay and Hill half saturation and slope take values on
# this grid: the 10%, 50% and 90% quantiles of the priors the sampled model
# used in pilot runs 1 and 2 (decay beta(2, 2): 0.20, 0.50, 0.80; half
# saturation and slope lognormal(0, 0.5): 0.53, 1.00, 1.90, rounded to 0.5, 1
# and 2). Every channel has the same 27 options.
SHAPE_GRID <- list(decay = c(0.2, 0.5, 0.8), kappa = c(0.5, 1, 2), slope = c(0.5, 1, 2))
SHAPE_START <- c(decay = 0.5, kappa = 1, slope = 1)   # where the search starts, every channel
HOLDOUT_WEEKS <- 26L      # last weeks of the fit window, held out to rank shape sets
MAX_SETS <- 5L            # cap on the shape sets fitted in Stan (ruling R19)
N_SETS <- 2L              # shape sets fitted in Stan by default (K), from measured time
DENSE_MAX_PARS <- 60L     # stage 2 uses a dense metric up to this many unconstrained parameters

# Columns of the hidden state or truth. The shape ranking refuses a panel
# that has any: estimators read observed data only.
TRUTH_COLUMNS <- c("base_demand", "competitor_promo", "brand_memory", "channel_true", "expected_orders")
TRUTH_PATTERN <- "^(true|truth)_|_(true|truth)$"

#' Specification of a Stan MMM.
#'
#' hier = FALSE fits the panel summed over UFs (M3); hier = TRUE fits UFs with
#' partial pooling of each channel's effect (M4). `controls` are panel columns
#' entering the log base as logs, centred by UF (M5: brand_queries, pmc_demand).
#' With brand_queries among them, brand queries also get their own equation on
#' the media curves of the channels other than search (ruling R21, see
#' inst/stan/mmm.stan), and every iROAS and response is computed by
#' intervention through it.
#' `roi_prior` is a tibble (channel, mean, sd) of iROAS priors (M6). With the
#' columns `ufs` (list of UF codes), `start` and `end`, a row's prior applies to
#' the model's iROAS over that experiment's cells and weeks (ruling R20): sales
#' lost in those UFs and weeks when the channel is switched off there, over
#' the spend removed. Without them it applies to the fit-window iROAS.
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
  # brand queries equation (ruling R21): channels other than search
  med_p <- match("brand_queries", spec$controls)
  med_c <- if (is.na(med_p)) integer() else which(!startsWith(channels, "search"))
  pr <- spec$roi_prior
  hp <- if (is.null(pr)) rep(0L, length(channels)) else as.integer(channels %in% pr$channel)
  pm <- if (is.null(pr)) rep(0, length(channels)) else pr$mean[match(channels, pr$channel)]
  ps <- if (is.null(pr)) rep(1, length(channels)) else pr$sd[match(channels, pr$channel)]
  if (!is.null(pr) && !all(pr$channel %in% channels)) stop("roi_prior names channels not in the panel")
  cells <- prior_cells(pr, channels, panel_ufs = sort(unique(panel$uf)), ufs = ufs, weeks = weeks,
                       hier = spec$hier)
  cell_spend <- vapply(seq_along(channels), function(c) {
    if (is.null(cells[[c]])) return(spend[c])
    s <- wide(d, paste0("spend_", channels[c]), ufs, weeks)
    sum(s[cells[[c]]$rows, cells[[c]]$cols])
  }, numeric(1))
  if (any(cell_spend <= 0)) stop("an experiment in roi_prior has no spend in its cells")
  stan <- list(
    U = U, T = T, C = length(channels), hier = as.integer(spec$hier),
    xbar = xbar / y_scale, spend = spend / y_scale,
    y = lapply(seq_len(U), function(u) y[u, ]), size = rowMeans(y),
    trend = b$trend, K = ncol(b$fourier), fourier = b$fourier,
    H = ncol(b$holidays), holidays = b$holidays, promo = b$promo,
    P = length(ctrl), ctrl = ctrl,
    has_prior = hp, prior_mean = ifelse(hp == 1, pm, 0), prior_sd = ifelse(hp == 1, ps, 1),
    cell_spend = cell_spend / y_scale,
    med = as.integer(!is.na(med_p)), med_p = if (is.na(med_p)) 0L else med_p,
    M = length(med_c), med_c = as.array(med_c),
    N_cell = 0L, cell_n = as.array(rep(0L, length(channels))), cell_u = integer(), cell_t = integer(),
    cell_dh = numeric(),
    nu = STUDENT_NU, grainsize = 1L
  )
  list(stan = stan, meta = list(channels = channels, ufs = ufs, weeks = weeks, L = L,
                                hier = spec$hier, xbar = xbar, pad = pad, x = x, cells = cells,
                                y_scale = y_scale,
                                base = list(origin = weeks[1], mid = mean(weeks), holidays = colnames(b$holidays),
                                            controls = spec$controls, ctrl_center = ctrl_center,
                                            ctrl_sd = ctrl_sd),
                                design = c(b, list(ctrl = ctrl)),
                                med = if (is.na(med_p)) NULL else list(p = med_p, channels = med_c)))
}

# Cells of each channel's experiment in roi_prior (ruling R20): row indices
# (UFs) and week indices of the fit window, or NULL for a channel whose prior
# has no cells (or no prior). The national model (one row) takes only an
# experiment on every UF of the panel.
prior_cells <- function(pr, channels, panel_ufs, ufs, weeks, hier) {
  cells <- vector("list", length(channels))
  if (is.null(pr) || !all(c("ufs", "start", "end") %in% names(pr))) return(cells)
  for (i in seq_len(nrow(pr))) {
    c <- match(pr$channel[i], channels)
    test_ufs <- unlist(pr$ufs[[i]])
    cols <- which(weeks >= as.Date(pr$start[i]) & weeks <= as.Date(pr$end[i]))
    if (length(cols) == 0) stop("the experiment on ", pr$channel[i], " has no week in the fit window")
    if (hier) {
      rows <- match(test_ufs, ufs)
      if (anyNA(rows)) stop("the experiment on ", pr$channel[i], " names UFs not in the panel")
    } else {
      if (!setequal(test_ufs, panel_ufs)) {
        stop("an experiment on part of the UFs needs the hierarchical model (hier = TRUE)")
      }
      rows <- 1L
    }
    cells[[c]] <- list(rows = rows, cols = cols)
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

# Counted cells of channel c at one shape set (rulings R20 and R21). `gain`:
# per UF, the lift of one unit of the channel's coefficient, the media curve
# with the channel on minus off summed over the counted weeks (zero in other
# UFs); `u`, `t`, `dh`: each counted cell (UF, week) and its curve on minus
# off. The cells are the experiment's test UFs and weeks, the channel switched
# off there. Without an experiment, a channel in the brand queries equation
# (`mediated`) counts every UF and week of the fit window, switched off in all
# of them; any other channel's gain is then the curve summed over the fit
# window (R20's prior without cells is on the fit-window iROAS).
cell_gain <- function(dat, c, decay, kappa, slope, mediated = FALSE) {
  L <- dat$meta$L
  x <- dat$meta$x[[c]]
  on <- hill_adstock(x, L, decay, kappa, slope)
  cell <- dat$meta$cells[[c]]
  if (is.null(cell) && !mediated) return(list(gain = rowSums(on), u = integer(), t = integer(), dh = numeric()))
  rows <- if (is.null(cell)) seq_len(nrow(x)) else cell$rows
  cols <- if (is.null(cell)) seq_len(ncol(on)) else cell$cols
  off_x <- x
  off_x[rows, cols + L] <- 0
  off <- hill_adstock(off_x, L, decay, kappa, slope)
  dh <- pmax((on - off)[rows, cols, drop = FALSE], 0)
  gain <- numeric(nrow(x))
  gain[rows] <- rowSums(dh)
  list(gain = gain, u = rep(rows, times = length(cols)), t = rep(cols, each = length(rows)), dh = as.vector(dh))
}

# A shape set as a tibble (channel, decay, kappa, slope) in the panel's channel order.
check_shapes <- function(shapes, channels) {
  shapes <- tibble::as_tibble(shapes)
  stopifnot(all(c("channel", "decay", "kappa", "slope") %in% names(shapes)))
  if (!setequal(shapes$channel, channels)) stop("shapes must name every channel of the panel once")
  shapes[match(channels, shapes$channel), c("channel", "decay", "kappa", "slope")]
}

shape_label <- function(shapes) {
  paste(sprintf("%s %g/%g/%g", shapes$channel, shapes$decay, shapes$kappa, shapes$slope), collapse = "; ")
}

truth_columns_error <- function(found) {
  stop(structure(class = c("truth_columns", "error", "condition"), list(
    message = paste0("the shape ranking reads observed data only; the panel has truth columns: ",
                     paste(found, collapse = ", ")),
    call = NULL)))
}

#' Rank shape sets of a Stan MMM on held-out weeks (ruling R19).
#'
#' Observed data only: a panel with truth or hidden-state columns is an error.
#' The last `holdout` weeks of the fit window are held out. For a shape set,
#' a fast non-Bayesian fit of the model's mean (log base with UF levels,
#' trend, Fourier terms, events, promotion and controls; one nonnegative media
#' coefficient per channel, pooled over UFs) minimises the squared error over
#' the earlier weeks, each UF's error relative to its mean sales; the set is
#' scored by the root mean squared relative error on the held-out weeks.
#'
#' The full product of the grid (27 options per channel, 27^C sets) is too
#' big, so the search is coordinate-wise: every channel starts at
#' SHAPE_START; in each cycle each channel in turn tries its 27 options with
#' the other channels fixed and keeps the best; cycles stop when one changes
#' nothing, or after `max_cycles`. Returns every set evaluated, best first:
#' `label`, `heldout_rmse` and `shapes` (a list of tibbles).
rank_shapes <- function(panel, spec, fit_end = FIT_END, holdout = HOLDOUT_WEEKS, grid = SHAPE_GRID,
                        max_cycles = 4L) {
  found <- c(intersect(names(panel), TRUTH_COLUMNS), grep(TRUTH_PATTERN, names(panel), value = TRUE))
  if (length(found) > 0) truth_columns_error(unique(found))
  dat <- mmm_data(panel, spec, fit_end)
  channels <- dat$meta$channels
  C <- length(channels)
  options <- expand.grid(decay = grid$decay, kappa = grid$kappa, slope = grid$slope)
  start <- which(options$decay == SHAPE_START[["decay"]] & options$kappa == SHAPE_START[["kappa"]] &
                   options$slope == SHAPE_START[["slope"]])
  if (length(start) != 1) stop("SHAPE_START is not on the grid")
  prep <- fast_prep(dat, holdout)
  curves <- lapply(seq_len(C), function(c) {
    w <- dat$stan$xbar[c, prep$uf_of]
    lapply(seq_len(nrow(options)), function(j) {
      w * media_curve(dat, c, options$decay[j], options$kappa[j], options$slope[j])
    })
  })
  seen <- new.env(parent = emptyenv())
  score <- function(idx) {
    key <- paste(idx, collapse = "-")
    if (is.null(seen[[key]])) {
      M <- vapply(seq_len(C), function(c) curves[[c]][[idx[c]]], numeric(prep$N))
      assign(key, fast_fit(prep, matrix(M, prep$N, C)), envir = seen)
    }
    seen[[key]]
  }
  cur <- rep(start, C)
  score(cur)
  cycles <- 0L
  repeat {
    cycles <- cycles + 1L
    changed <- FALSE
    for (c in seq_len(C)) {
      errs <- vapply(seq_len(nrow(options)), function(j) {
        idx <- cur
        idx[c] <- j
        score(idx)
      }, numeric(1))
      best <- which.min(errs)
      if (errs[best] < errs[cur[c]] - 1e-12) {
        cur[c] <- best
        changed <- TRUE
      }
    }
    if (!changed || cycles >= max_cycles) break
  }
  keys <- ls(seen)
  rows <- lapply(keys, function(key) {
    idx <- as.integer(strsplit(key, "-", fixed = TRUE)[[1]])
    sh <- tibble::tibble(channel = channels, decay = options$decay[idx], kappa = options$kappa[idx],
                         slope = options$slope[idx])
    list(label = shape_label(sh), heldout_rmse = seen[[key]], shapes = sh)
  })
  out <- tibble::tibble(label = vapply(rows, `[[`, "", "label"),
                        heldout_rmse = vapply(rows, `[[`, 0, "heldout_rmse"),
                        shapes = lapply(rows, `[[`, "shapes"))
  out <- out[order(out$heldout_rmse, out$label), ]
  attr(out, "cycles") <- cycles
  attr(out, "holdout_weeks") <- holdout
  out
}

# Design of the fast fit: long (UF-major) response, UF of each row, base
# design matrix and the train / held-out split by week.
fast_prep <- function(dat, holdout) {
  s <- dat$stan
  U <- s$U
  T <- s$T
  if (holdout >= T - 26) stop("too few weeks before the held-out weeks")
  uf_of <- rep(seq_len(U), each = T)
  t_of <- rep(seq_len(T), times = U)
  ctrl <- if (s$P > 0) vapply(s$ctrl, function(m) as.vector(t(m)), numeric(U * T)) else NULL
  X <- cbind(diag(U)[uf_of, , drop = FALSE], s$trend[t_of], s$fourier[t_of, , drop = FALSE],
             s$holidays[t_of, , drop = FALSE], s$promo[t_of], ctrl)
  y <- unlist(s$y, use.names = FALSE)
  train <- t_of <= T - holdout
  X <- X[, colSums(X[train, , drop = FALSE]^2) > 0, drop = FALSE]  # terms absent before the held-out weeks
  list(N = U * T, uf_of = uf_of, X = X, y = y, size = s$size[uf_of], train = train,
       spend = s$spend)
}

# Fast fit at one shape set: M (N x C) is xbar times the media curve. Least
# squares, each row's error over its UF's mean sales, with the media
# coefficients kept nonnegative (Levenberg-Marquardt). Returns the
# root mean squared relative error on the held-out weeks.
fast_fit <- function(prep, M) {
  tr <- prep$train
  X <- prep$X[tr, , drop = FALSE]
  y <- prep$y[tr]
  s <- prep$size[tr]
  Mt <- M[tr, , drop = FALSE]
  k <- ncol(X)
  C <- ncol(M)
  b0 <- prep$spend / colSums(M)                    # every channel at iROAS 1
  z <- log(pmax(y - as.vector(Mt %*% b0), 0.5 * y))
  th0 <- qr.coef(qr(X), z)
  th0[is.na(th0)] <- 0
  resid <- function(p) {
    (y - exp(as.vector(X %*% p[seq_len(k)])) - as.vector(Mt %*% p[k + seq_len(C)])) / s
  }
  # Levenberg-Marquardt steps, the media coefficients kept >= 0: a coefficient
  # at 0 whose gradient points below 0 stays out of the step (active set)
  p <- c(th0, b0)
  r <- resid(p)
  sse <- sum(r^2)
  lambda <- 1e-3
  for (it in seq_len(200)) {
    e <- exp(as.vector(X %*% p[seq_len(k)]))
    J <- cbind(X * (e / s), Mt / s)
    A <- crossprod(J)
    g <- as.vector(crossprod(J, r))
    free <- c(rep(TRUE, k), p[k + seq_len(C)] > 0 | g[k + seq_len(C)] > 0)
    Af <- A[free, free, drop = FALSE]
    accepted <- FALSE
    repeat {
      step <- tryCatch(solve(Af + lambda * diag(diag(Af)), g[free]), error = function(e) NULL)
      if (!is.null(step)) {
        q <- p
        q[free] <- p[free] + step
        q[k + seq_len(C)] <- pmax(q[k + seq_len(C)], 0)
        rq <- resid(q)
        sq <- sum(rq^2)
        if (is.finite(sq) && sq < sse) {
          accepted <- TRUE
          break
        }
      }
      lambda <- lambda * 10
      if (lambda > 1e10) break
    }
    if (!accepted) break
    gain <- (sse - sq) / sse
    p <- q
    r <- rq
    sse <- sq
    lambda <- max(lambda / 10, 1e-9)
    if (gain < 1e-9) break
  }
  ho <- !tr
  r <- (prep$y[ho] - exp(as.vector(prep$X[ho, , drop = FALSE] %*% p[seq_len(k)])) -
          as.vector(M[ho, , drop = FALSE] %*% p[k + seq_len(C)])) / prep$size[ho]
  sqrt(mean(r^2))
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

#' Fit a Stan MMM (M3 to M6) with fixed shapes (ruling R19).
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
#' break the Task 12 rule), `stack` (one row per fit: shapes, held-out error,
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
#' `sampling` draws per chain (2000 since ruling R20).
#' A fit still running after `time_limit` seconds is killed by a watchdog
#' process and fit_mmm() signals an error of class "mmm_timeout".
fit_mmm <- function(panel, spec, chains = 4, warmup = 500, sampling = 2000, threads = 1, seed,
                    fit_end = FIT_END, time_limit = FIT_TIME_LIMIT, pre_warmup = 150,
                    max_treedepth = 10, adapt_delta = 0.95, shapes = NULL, n_sets = N_SETS,
                    parallel_chains = chains, metric = NULL) {
  if (n_sets > MAX_SETS) stop(sprintf("n_sets is %d: ruling R19 allows at most %d shape sets", n_sets, MAX_SETS))
  if (n_sets < 1) stop("n_sets must be at least 1")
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
                max_treedepth = max_treedepth, adapt_delta = adapt_delta, metric = metric)
  })
  weights <- stack_weights(lapply(fits, `[[`, "loo"))
  draws <- stack_draws(lapply(fits, `[[`, "draws"), weights, seed)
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
    n_fits = nrow(stack),
    n_fits_failed = sum(stack$failed),
    max_divergent_share = max(stack$n_divergent / stack$n_draws),
    rank_seconds = rank_seconds,
    stan_seconds_max = max(stack$seconds)
  )
  structure(list(draws = draws, spec = spec, diag = diag, stack = stack, ranking = ranking,
                 method = method_label(spec), channels = channels, meta = dat$meta, type = "stan",
                 cache = new.env(parent = emptyenv())),
            class = "mmm_fit")
}

# Task 12 failure rule for one Stan fit.
task12_failed <- function(d) {
  d$rhat_max > 1.01 | d$ess_bulk_min < 400 | d$n_divergent > 0.01 * d$n_draws
}

# One Stan fit at a fixed shape set: diagnostics (rhat and ESS bulk over every
# quantity but log_lik), draws of the quantities iROAS and response need with
# the shapes as constant columns, and the leave one week out loo object.
fit_one_set <- function(mod, dat, spec, shapes, seed, chains, parallel_chains, warmup, sampling, threads,
                        time_limit, pre_warmup, max_treedepth, adapt_delta, metric = NULL) {
  sdat <- dat$stan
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
  init <- mmm_inits(mod, sdat, chains, threads * min(chains, parallel_chains), seed)  # paths in parallel
  if (file.exists(dog$flag)) timeout()
  stage1 <- run(iter_warmup = pre_warmup, iter_sampling = 10, init = init$init, metric = "diag_e",
                max_treedepth = 6, adapt_delta = 0.8)
  # A chain that failed in stage 1 (CmdStan rejected its initial value, or its
  # output was not read back) is replaced by one with draws, so stage 2 always
  # runs `chains` chains. Chains are counted as they appear in the draws.
  lp1 <- posterior::as_draws_df(stage1$draws("lp__"))
  ok <- sort(unique(lp1$.chain[is.finite(lp1$lp__)]))
  metric1 <- stage1$inv_metric(matrix = TRUE)
  step1 <- stage1$metadata()$step_size_adaptation
  if (length(ok) == 0 || max(ok) > min(length(metric1), length(step1))) {
    stop("no usable chain after the first warmup stage")
  }
  from <- ok[(seq_len(chains) - 1) %% length(ok) + 1]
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
  ll <- posterior::as_draws_array(fit$draws("log_lik"))
  ll <- unclass(ll)
  lo <- suppressWarnings(loo::loo(ll, r_eff = loo::relative_eff(exp(ll))))
  diag <- tibble::tibble(
    rhat_max = max(summ$rhat, na.rm = TRUE),
    ess_bulk_min = min(summ$ess_bulk, na.rm = TRUE),
    n_divergent = sum(sampler$num_divergent),
    seconds = seconds,
    n_draws = posterior::ndraws(fit$draws("lp__")),
    n_chains = posterior::nchains(fit$draws("lp__")),
    n_max_treedepth = sum(sampler$num_max_treedepth),
    init = init$source,
    metric = metric,
    elpd_loo = lo$estimates["elpd_loo", "Estimate"],
    pareto_k_over_0.7 = sum(loo::pareto_k_values(lo) > 0.7)
  )
  vars <- c("iroas", "iroas_cell", "beta", "beta_u", "sigma")
  if (sdat$med == 1) {   # the base and the brand queries path, for iROAS and response by intervention
    vars <- c(vars, "alpha", "trend_coef", if (sdat$K > 0) "fourier_coef", if (sdat$H > 0) "holiday_coef",
              "promo_coef", "ctrl_coef", "gamma")
  }
  d <- posterior::as_draws_matrix(fit$draws(vars))
  d <- as.data.frame(unclass(d))
  for (c in seq_along(dat$meta$channels)) {
    d[[sprintf("decay[%d]", c)]] <- shapes$decay[c]
    d[[sprintf("kappa[%d]", c)]] <- shapes$kappa[c]
    d[[sprintf("slope[%d]", c)]] <- shapes$slope[c]
  }
  list(diag = diag, draws = d, loo = lo)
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
# Pathfinder paths (equal blocks of the draws) or chains of an MCMC fit (in
# the order of the chains that finished). Each takes the draw with the highest
# log density among the finite ones, or the last one (last = TRUE, for a chain
# that carries on). The draws are read back from CSV with 6 significant
# digits, so the shares are renormalised to sum to 1: otherwise CmdStan
# rejects the initial value and the chain fails.
draws_to_inits <- function(fit, mod, which, last = FALSE) {
  pars <- mod$variables()$parameters
  d <- posterior::as_draws_df(fit$draws())
  group <- if (inherits(fit, "CmdStanPathfinder")) {
    rep(seq_along(which), each = nrow(d) %/% length(which), length.out = nrow(d))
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

MIN_SPEND <- 1000

iroas_est <- function(fit, channel, draws_or_est, lo = NULL, hi = NULL, spend, window, level = 0.95) {
  note <- sprintf("iROAS %s to %s", window[1], window[2])
  if (spend < MIN_SPEND) {
    return(tibble::tibble(method = fit$method, estimand = "E1", channel = channel, test_id = NA_character_,
                          value = NA_real_, lo = NA_real_, hi = NA_real_, note = "spend too small"))
  }
  if (is.null(lo)) {
    q <- stats::quantile(draws_or_est, c(1 - level, 1 + level) / 2, names = FALSE)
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
#' the window, over its spend in the window. For a channel in the brand queries
#' equation (ruling R21) the sales lost include the base falling through brand
#' queries (lost_sales). M1 reads iROAS off the elasticity:
#' elasticity x sales / spend in the window (a log-log model has no zero-spend
#' counterfactual). `level`: coverage of the interval (lo, hi).
mmm_iroas <- function(fit, panel, window, level = 0.95) {
  window <- as.Date(window)
  if (identical(fit$type, "loglog")) return(loglog_iroas(fit, panel, window, level))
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
    gain <- lost_sales(fit, c, on, off, cols, p, weeks)
    iroas_est(fit, ch, gain / spend, spend = spend, window = window, level = level)
  })
  do.call(rbind, rows)
}

#' Total iROAS of channel `test$channel` over an experiment's cells, by draw
#' (rulings R20 and R21): sales lost in the test UFs (`test$ufs`) and weeks
#' (`test$start` to `test$end`) when the channel is switched off there, through
#' brand queries too for a channel in their equation, over the spend removed.
#' For a fit with brand queries this is what the experiment's calibration term
#' and iroas_cell refer to.
mmm_cell_iroas <- function(fit, panel, test) {
  if (!identical(fit$type, "stan")) stop("mmm_cell_iroas needs a Stan fit")
  meta <- fit$meta
  L <- meta$L
  c <- match(test$channel, meta$channels)
  if (is.na(c)) stop("channel not in the fit: ", test$channel)
  p <- if (meta$hier) panel else national_panel(panel)
  p <- p[p$uf %in% meta$ufs & p$week <= as.Date(test$end), ]
  weeks <- sort(unique(p$week))
  rows <- if (meta$hier) match(unlist(test$ufs), meta$ufs) else 1L
  if (anyNA(rows)) stop("the test names UFs not in the fit")
  tw <- which(weeks >= as.Date(test$start))
  s <- wide(p, paste0("spend_", test$channel), meta$ufs, weeks)
  on <- cbind(matrix(meta$pad[c, ], nrow(s), L), s / ifelse(meta$xbar[c, ] > 0, meta$xbar[c, ], 1))
  off <- on
  off[rows, tw + L] <- 0
  lost_sales(fit, c, on, off, tw + L, p, weeks) / sum(s[rows, tw])
}

# Sales (R$) lost by draw when channel c goes from `on` to `off` (U x padded
# weeks, spend over xbar; L padding columns, then the weeks `weeks` of panel
# p), counted at padded columns `cols`. The direct term is the media curve
# difference times beta[c,u] x xbar[c,u]. For a channel in the brand queries
# equation (ruling R21) brand queries fall by gamma[c] x the curve difference
# (their noise held) and the base by exp(log_base) x (1 - exp(-b x gamma[c] x
# the difference)), b being their coefficient in the base.
lost_sales <- function(fit, c, on, off, cols, p, weeks) {
  dh <- curve_draws(fit, c, on, cols) - curve_draws(fit, c, off, cols)
  factor <- uf_factor(fit, c)[, rep(seq_len(nrow(on)), each = length(cols)), drop = FALSE]
  gain <- as.vector((dh * factor) %*% rep(1, ncol(dh)))
  med <- fit$meta$med
  if (!is.null(med) && c %in% med$channels) {
    lb <- log_base_draws(fit, base_design(fit, p, weeks[cols - fit$meta$L]))
    bg <- fit$draws[[sprintf("ctrl_coef[%d]", med$p)]] * fit$draws[[sprintf("gamma[%d]", c)]]
    gain <- gain + fit$meta$y_scale * as.vector((exp(lb) * -expm1(-bg * dh)) %*% rep(1, ncol(dh)))
  }
  gain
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
#' against no media at all. With brand queries (ruling R21) the channels in
#' their equation also move the base through them: the base without media,
#' exp(log_base - b x sum of gamma[c] x h[c] as observed), times
#' exp(b x sum of gamma[c] x h[c] at the budget) - 1. Returns a draws x 1 matrix.
mmm_response <- function(fit, spend) {
  if (!identical(fit$type, "stan")) stop("mmm_response needs a Stan fit")
  ref <- response_reference(fit)
  stopifnot(all(names(spend) %in% fit$channels))
  total <- 0
  eta <- 0
  for (ch in names(spend)) {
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

# `channels`, per channel: log adstock of the reference year by draw (adstock
# is linear in a common scale of spend, so a budget only shifts it), the R$
# factor per draw and UF, and the reference spend. `med`, for a fit with brand
# queries: the base without media (R$, draws x UF-weeks), b and each mediated
# channel's gamma by draw. Cached in the fit.
response_reference <- function(fit) {
  if (!is.null(fit$cache$ref)) return(fit$cache$ref)
  meta <- fit$meta
  dr <- fit$draws
  T <- length(meta$weeks)
  L <- meta$L
  cols <- (T - 51L):T + L                              # last 52 weeks, in padded columns
  U <- length(meta$ufs)
  ref <- list(channels = list(), med = NULL)
  for (c in seq_along(meta$channels)) {
    x <- meta$x[[c]]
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
