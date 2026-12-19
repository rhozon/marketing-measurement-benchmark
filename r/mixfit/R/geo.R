# Geo experiment analysis: G3 synthetic control (tidysynth) and G4 augmented
# synthetic control (augsynth, ridge). Task 10 adds G1, G2, G5, G6. The test
# design (UF groups, the stratified draw, placebo power) is at the end.
#
# The test UFs are summed into one treated series; each series (treated and
# every other UF as a donor) is divided by its pre-test mean, so donors of any
# size can be weighted together. Pre-test weeks are every panel week before
# the test, post-test weeks are the test weeks. The estimand is E4: sales of
# the higher-spend arm minus sales of the lower-spend arm in the test UFs and
# weeks, so a channel switched off has a positive lift (the sales it brings).

# test: list or one-row data frame with test_id, channel, ufs, start, end,
# scale and, optionally, exclude_donors (UFs that are neither treated nor
# donors, such as RS in a test overlapping the 2024 floods)
geo_series <- function(panel, test) {
  start <- as.Date(test$start)
  end <- as.Date(test$end)
  ufs <- unlist(test$ufs)
  exclude <- unlist(test$exclude_donors)
  if (length(intersect(ufs, exclude)) > 0) stop("a test UF is also excluded from the donors")
  d <- panel[panel$week <= end & !panel$uf %in% exclude, c("uf", "week", "sales")]
  weeks <- sort(unique(d$week))
  pre <- weeks < start
  if (sum(pre) < 10 || !any(weeks >= start)) stop("geo test needs 10 pre-test weeks and a post-test week")
  sales_of <- function(units) {
    rows <- d$uf %in% units
    as.numeric(rowsum(d$sales[rows], match(d$week[rows], weeks), reorder = TRUE))
  }
  donors <- sort(setdiff(unique(d$uf), ufs))
  series <- c(list(treated = sales_of(ufs)), stats::setNames(lapply(donors, sales_of), donors))
  scale <- vapply(series, function(s) mean(s[pre]), numeric(1))
  long <- data.frame(
    geo = rep(names(series), each = length(weeks)),
    period = rep(seq_along(weeks), length(series)),
    y = unlist(Map(`/`, series, scale), use.names = FALSE)
  )
  list(long = long, pre = which(pre), post = which(!pre), scale = scale[["treated"]],
       sign = if (as.numeric(test$scale) > 1) 1 else -1, test = test)
}

# lift in R$ from a sum of post-test gaps (treated minus synthetic, normalised)
gap_to_lift <- function(g, gap_sum) g$sign * gap_sum * g$scale

geo_est <- function(method, g, value, lo, hi, note = NA_character_) {
  tibble::tibble(method = method, estimand = "E4", channel = g$test$channel,
                 test_id = g$test$test_id, value = value, lo = lo, hi = hi, note = note)
}

# Pre-test outcome means in blocks of `size` weeks, counted back from the test.
pre_blocks <- function(pre, n_blocks) {
  size <- floor(length(pre) / n_blocks)
  rev(lapply(seq_len(n_blocks), function(b) rev(pre)[((b - 1) * size + 1):(b * size)]))
}

tidysynth_fit <- function(long, i_unit, pre, blocks, weights = NULL, placebos = FALSE) {
  sc <- tidysynth::synthetic_control(long, outcome = y, unit = geo, time = period,
                                     i_unit = i_unit, i_time = max(pre),
                                     generate_placebos = placebos)
  for (b in seq_along(blocks)) {
    sc <- do.call(tidysynth::generate_predictor,
                  c(list(sc, time_window = blocks[[b]]),
                    stats::setNames(list(quote(mean(y))), paste0("y_block", b))))
  }
  sc <- tidysynth::generate_weights(sc, optimization_window = pre, custom_variable_weights = weights)
  tidysynth::generate_control(sc)
}

#' G3: synthetic control (Abadie et al. 2010) by tidysynth.
#'
#' Predictors are the means of the normalised outcome in `n_blocks` pre-test
#' blocks; predictor weights minimise the pre-test fit. The 95% interval comes
#' from in-space placebos: each donor in turn is the treated unit, with the
#' other donors (never the tested UFs) as its pool and the same predictor
#' weights; its post-test gap sum, rescaled by the ratio of pre-test RMSPE
#' (treated over placebo), is a draw of the estimation error under no effect.
geo_sc <- function(panel, test, n_blocks = 10) {
  g <- geo_series(panel, test)
  blocks <- pre_blocks(g$pre, n_blocks)
  fit <- tidysynth_fit(g$long, "treated", g$pre, blocks)
  pw <- tidysynth::grab_predictor_weights(fit)
  v <- pw$weight[match(paste0("y_block", seq_along(blocks)), pw$variable)]
  sc <- tidysynth::grab_synthetic_control(fit)
  gap <- sc$real_y - sc$synth_y
  rmspe <- sqrt(mean(gap[g$pre]^2))
  donors <- g$long[g$long$geo != "treated", ]
  plc <- tidysynth_fit(donors, unique(donors$geo)[1], g$pre, blocks, weights = v, placebos = TRUE)
  plc <- tidysynth::grab_synthetic_control(plc, placebo = TRUE)
  err <- vapply(split(plc, plc$.id), function(p) {
    p <- p[order(p$time_unit), ]
    gp <- p$real_y - p$synth_y
    sum(gp[g$post]) * rmspe / sqrt(mean(gp[g$pre]^2))
  }, numeric(1))
  est <- sum(gap[g$post])
  q <- stats::quantile(err, c(0.025, 0.975), names = FALSE)
  ends <- gap_to_lift(g, est - q)
  geo_est("G3", g, gap_to_lift(g, est), min(ends), max(ends),
          sprintf("tidysynth; %d placebo donors; pre RMSPE %.4f", length(err), rmspe))
}

#' G4: augmented synthetic control (Ben-Michael et al. 2021) by augsynth,
#' ridge outcome model. The 95% interval inverts the conformal test of a
#' constant post-test effect (Chernozhukov et al. 2021) with moving-block
#' permutations of the residuals, for serial correlation.
geo_asc <- function(panel, test, alpha = 0.05) {
  g <- geo_series(panel, test)
  fit <- asc_fit(g)
  att <- stats::predict(fit, att = TRUE)
  est <- mean(att[g$post])
  ci <- conformal_constant_effect(fit, est, alpha)
  n_post <- length(g$post)
  ends <- gap_to_lift(g, ci * n_post)
  geo_est("G4", g, gap_to_lift(g, est * n_post), min(ends), max(ends),
          sprintf("augsynth ridge; conformal block CI; lambda %.3g", fit$lambda))
}

# augsynth on the series of geo_series: ridge outcome model on the synthetic
# control weights (G4), or `progfunc = "None"` for plain synthetic control.
asc_fit <- function(g, progfunc = "Ridge") {
  long <- g$long
  long$treated <- as.integer(long$geo == "treated" & long$period >= min(g$post))
  augsynth::augsynth(y ~ treated, geo, period, data = long, progfunc = progfunc, scm = TRUE)
}

# Interval for a constant post-test effect h0 (per week, normalised units):
# every h0 whose block-permutation p-value is at least alpha. Bounds found by
# stepping out from the estimate and bisecting. Refits keep the ridge penalty
# chosen on the data.
conformal_constant_effect <- function(fit, est, alpha = 0.05, tol = 1e-4) {
  wide <- fit$data
  t0 <- ncol(wide$X)
  n_post <- ncol(wide$y)
  joint <- wide
  joint$X <- cbind(wide$X, wide$y)
  joint$y <- matrix(1, nrow = nrow(wide$X), ncol = 1)
  if (!is.null(fit$lambda)) fit$extra_args$lambda <- fit$lambda
  pval <- function(h0) {
    augsynth:::compute_permute_pval(joint, fit, h0, n_post, "block", 1, 1000, NULL)
  }
  step <- stats::sd(stats::predict(fit, att = TRUE)[seq_len(t0)])
  bound <- function(dir) {
    inside <- est
    out <- est + dir * step
    while (pval(out) >= alpha) {
      inside <- out
      out <- out + dir * step
    }
    while (abs(out - inside) > tol) {
      mid <- (inside + out) / 2
      if (pval(mid) >= alpha) inside <- mid else out <- mid
    }
    inside
  }
  c(bound(-1), bound(1))
}

# ---------------------------------------------------------------- test design
#
# Design of the geo tests on the pre-period of a world with no test running
# (ruling R5): every function here refuses a panel with a week from
# 2024-01-01 on. Treated UFs come from a seeded stratified draw under a
# written rule (ruling R30), never by hand and never by search over sets:
# - strata: the k-means groups of geo_groups;
# - pool: every UF except `exclude`, the fixed `buffer` and the UFs whose share
#   of pre-period sales is above `max_share` (those stay controls);
# - geo_design adds to `exclude` the UFs of SHOCKS when the test overlaps or
#   follows their shock (ruling R35: RS for tests from May 2024 on);
# - allocation of n_treat to strata, by the pool UFs each stratum holds: one per
#   stratum when n_treat >= k, then one at a time to the stratum furthest below
#   its proportional share (ties: the larger stratum, then the lower group);
#   below k, by proportional share alone. Within a stratum, uniform without
#   replacement;
# - with an adjacency (tv spills over to neighbours), the neighbours of the
#   treated UFs that are not treated join the buffer: in neither arm;
# - controls: every UF neither treated, excluded nor buffered. A draw with
#   fewer than `min_donors` controls is drawn again.
# Placebos re-draw the treated UFs under the same rule, so the null SD belongs
# to the design, not to one set. Effects are in iROAS units: R$ of sales per
# R$ of spend changed in the treated UFs and weeks.

DESIGN_SEED <- 20261216
PRE_END <- as.Date("2024-01-01")
MIN_SPEND <- 1000   # R$; less spend changed in a cell gives no iROAS (Global Constraints)

# UFs out of both arms of any test whose window overlaps or follows a local
# shock (ruling R35): the RS floods of May to August 2024 bring flood-period
# demand and a local spend push into a later test's pre-period, which no
# 2023 placebo can show.
SHOCKS <- data.frame(uf = "RS", from = as.Date("2024-05-01"), to = as.Date("2024-08-31"),
                     why = "floods of May to August 2024 (ruling R35)")

#' UFs a test from `start` for `weeks` weeks must leave out of both arms
#' (ruling R35): those whose shock starts on or before the test's last day.
shock_exclusions <- function(start, weeks, shocks = SHOCKS) {
  last_day <- as.Date(start) + 7 * weeks - 1
  sort(unique(as.character(shocks$uf[shocks$from <= last_day])))
}

# `rule` with `ufs` (those in its panel) added to its exclusions: out of the
# pool and of the controls.
rule_excluding <- function(rule, ufs) {
  ufs <- intersect(setdiff(ufs, rule$exclude), rule$units)
  if (!length(ufs)) return(rule)
  rule$exclude <- sort(c(rule$exclude, ufs))
  rule$pool <- setdiff(rule$pool, ufs)
  rule
}

check_pre_period <- function(panel) {
  if (any(as.Date(panel$week) >= PRE_END)) {
    stop("geo design uses pre-period data only: the panel has weeks from ", PRE_END, " on")
  }
  invisible(panel)
}

# Integer seed of a named stream. R's generator draws the world-v1 sets;
# Python applies the same rule with its own generator (they need not match).
stream_seed <- function(seed, stream) {
  code <- utf8ToInt(stream)
  as.integer((seed + 7919 * sum(code * seq_along(code))) %% .Machine$integer.max)
}

# Evaluate `expr` under `seed`, leaving the session's random stream as it was.
with_seed <- function(seed, expr) {
  old <- if (exists(".Random.seed", globalenv(), inherits = FALSE)) get(".Random.seed", globalenv()) else NULL
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, globalenv()))
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  expr
}

#' UF groups for the stratified draw: k-means (100 starts, seeded) on four
#' standardised features of the pre-period, the first `n_pc` principal
#' components of each UF's weekly sales over its mean (shape), the log of mean
#' weekly sales (size) and the internet share. Groups are numbered by mean
#' size, 1 the smallest.
geo_groups <- function(panel_pre, k, n_pc = 2, seed = DESIGN_SEED) {
  check_pre_period(panel_pre)
  if (!"internet_share" %in% names(panel_pre)) {
    stop("geo_groups needs the UFs' internet_share in the panel (the design world's controls.parquet)")
  }
  ufs <- sort(unique(panel_pre$uf))
  weeks <- sort(unique(panel_pre$week))
  y <- matrix(NA_real_, length(ufs), length(weeks))
  y[cbind(match(panel_pre$uf, ufs), match(panel_pre$week, weeks))] <- panel_pre$sales
  if (anyNA(y)) stop("geo_groups needs the sales of every UF in every week")
  size <- rowMeans(y)
  shape <- stats::prcomp(y / size)$x[, seq_len(n_pc), drop = FALSE]
  net <- as.numeric(tapply(panel_pre$internet_share, panel_pre$uf, mean)[ufs])
  x <- scale(cbind(shape, log(size), net))
  x[, !is.finite(colSums(x))] <- 0   # a feature equal in every UF carries no information
  km <- with_seed(stream_seed(seed, "geo_groups"), stats::kmeans(x, centers = k, nstart = 100, iter.max = 100))
  rank <- order(order(tapply(log(size), km$cluster, mean)))
  tibble::tibble(uf = ufs, group = rank[km$cluster])
}

#' The draw rule of a design (see the section header): strata from
#' geo_groups, the pool, the fixed exclusions and buffer, the adjacency whose
#' neighbours join the buffer (tv) and the minimum number of controls.
geo_rule <- function(panel_pre, k = 3, max_share = 0.15, exclude = character(), buffer = character(),
                     adjacency = NULL, min_donors = 8L, seed = DESIGN_SEED) {
  check_pre_period(panel_pre)
  groups <- geo_groups(panel_pre, k, seed = seed)
  units <- groups$uf
  unknown <- setdiff(c(exclude, buffer), units)
  if (length(unknown)) stop("the rule names UFs not in the panel: ", paste(unknown, collapse = " "))
  if (!is.null(adjacency) && length(setdiff(units, names(adjacency)))) {
    stop("the adjacency lacks UFs: ", paste(setdiff(units, names(adjacency)), collapse = " "))
  }
  share <- stats::setNames(as.numeric(tapply(panel_pre$sales, panel_pre$uf, sum)[units]), units)
  share <- share / sum(share)
  capped <- sort(units[share > max_share])
  list(units = units, strata = stats::setNames(groups$group, units), k = k, share = share,
       max_share = max_share, capped = capped,
       pool = sort(setdiff(units, c(capped, exclude, buffer))),
       exclude = sort(as.character(exclude)), buffer = sort(as.character(buffer)),
       adjacency = adjacency, min_donors = as.integer(min_donors))
}

# Treated UFs per stratum (see the section header); `sizes` named by group.
allocate_strata <- function(sizes, n) {
  if (n > sum(sizes)) stop("n_treat ", n, " is more than the ", sum(sizes), " UFs in the pool")
  quota <- sizes / sum(sizes) * n
  alloc <- stats::setNames(integer(length(sizes)), names(sizes))
  if (n >= length(sizes)) alloc[] <- 1L
  while (sum(alloc) < n) {
    open <- which(alloc < sizes)
    pick <- open[order(-(quota - alloc)[open], -sizes[open], as.integer(names(sizes))[open])[1]]
    alloc[pick] <- alloc[pick] + 1L
  }
  alloc
}

# One draw under `rule` from the current random stream.
draw_once <- function(rule, n_treat, max_tries = 10000L) {
  strata <- rule$strata[rule$pool]
  by_stratum <- split(names(strata), strata)
  alloc <- allocate_strata(lengths(by_stratum), n_treat)
  for (try in seq_len(max_tries)) {
    treat <- sort(unlist(lapply(names(alloc), function(h) {
      x <- by_stratum[[h]]
      x[sample.int(length(x), alloc[[h]])]
    }), use.names = FALSE))
    spill <- if (is.null(rule$adjacency)) character() else
      setdiff(unique(unlist(rule$adjacency[treat], use.names = FALSE)), c(treat, rule$exclude))
    buffer <- sort(union(rule$buffer, spill))
    control <- sort(setdiff(rule$units, c(treat, rule$exclude, buffer)))
    if (length(control) >= rule$min_donors) {
      return(list(treat = treat, control = control, buffer = buffer, tries = try))
    }
  }
  stop("no draw of ", n_treat, " UFs left ", rule$min_donors, " controls in ", max_tries, " tries")
}

#' One draw of treated UFs under `rule`, from the stream `stream` of `seed`.
#' Returns treat, control, buffer and the number of tries the draw took.
geo_draw <- function(rule, n_treat, seed = DESIGN_SEED, stream = "geo_design", max_tries = 10000L) {
  with_seed(stream_seed(seed, stream), draw_once(rule, n_treat, max_tries))
}

# Treated minus synthetic sales over a placebo window, in R$.
placebo_gap <- function(d, panel, weeks, method) {
  test <- list(test_id = "placebo", channel = NA_character_, ufs = d$treat, start = d$start,
               end = d$start + 7 * (weeks - 1), scale = 0,
               exclude_donors = setdiff(unique(panel$uf), c(d$treat, d$control)))
  g <- geo_series(panel, test)
  fit <- suppressMessages(asc_fit(g, progfunc = if (method == "asc") "Ridge" else "None"))
  sum(stats::predict(fit, att = TRUE)[g$post]) * g$scale
}

#' Placebo tests on the pre-period: `n_sim` draws of `n_treat` UFs under
#' `rule`, each fitted by `method` ("asc": augsynth ridge, the G4 estimator;
#' "scm": augsynth without outcome model) over `weeks` weeks from `start`, or
#' from a start drawn among the Mondays after a year of pre-test weeks when
#' `start` is NULL. No test runs in these weeks, so every gap is estimation
#' error. Returns one row per draw: start, end, treat, control, gap (treated
#' minus synthetic, R$), sales and spend of every channel in the treated UFs
#' and weeks. The draws are made before the fits, so `cl` (a parallel cluster
#' with mixfit loaded) changes nothing but the time.
geo_placebos <- function(panel_pre, n_treat, weeks, rule = geo_rule(panel_pre), method = c("asc", "scm"),
                         n_sim = 300, start = NULL, seed = DESIGN_SEED, stream = "geo_null", cl = NULL) {
  check_pre_period(panel_pre)
  method <- match.arg(method)
  all_weeks <- sort(unique(as.Date(panel_pre$week)))
  if (is.null(start)) {
    if (length(all_weeks) - weeks + 1 < 53) stop("the panel has no window of ", weeks, " weeks after a year")
    starts <- all_weeks[53:(length(all_weeks) - weeks + 1)]
  } else {
    starts <- as.Date(start)
    at <- match(starts, all_weeks)
    if (is.na(at) || at + weeks - 1 > length(all_weeks)) {
      stop("placebo window from ", starts, " for ", weeks, " weeks is not inside the pre-period panel")
    }
  }
  draws <- with_seed(stream_seed(seed, sprintf("%s_n%d_w%d", stream, n_treat, weeks)), lapply(seq_len(n_sim), function(i) {
    d <- draw_once(rule, n_treat)
    d$start <- if (length(starts) == 1) starts else starts[sample.int(length(starts), 1)]
    d
  }))
  gaps <- if (is.null(cl)) {
    lapply(draws, placebo_gap, panel = panel_pre, weeks = weeks, method = method)
  } else {
    parallel::parLapply(cl, draws, placebo_gap, panel = panel_pre, weeks = weeks, method = method)
  }
  start_of <- as.Date(vapply(draws, function(d) format(d$start), ""))
  cell_sum <- function(col) vapply(seq_along(draws), function(i) {
    rows <- panel_pre$uf %in% draws[[i]]$treat & panel_pre$week >= start_of[i] &
      panel_pre$week <= start_of[i] + 7 * (weeks - 1)
    sum(panel_pre[[col]][rows])
  }, numeric(1))
  out <- tibble::tibble(sim = seq_len(n_sim), start = start_of, end = start_of + 7 * (weeks - 1),
                        treat = lapply(draws, `[[`, "treat"), control = lapply(draws, `[[`, "control"),
                        gap = unlist(gaps), sales = cell_sum("sales"))
  for (col in grep("^spend_", names(panel_pre), value = TRUE)) out[[col]] <- cell_sum(col)
  out
}

# Monday of each date's week.
week_monday <- function(d) {
  d <- as.Date(d)
  d - (as.integer(format(d, "%u")) - 1L)
}

#' Placebo window of a test (ruling R32): the test's weeks a year earlier
#' (start - 364 days), moved by whole weeks so that its last week is as many
#' weeks before the next calendar event as the test's last week is. The next
#' event is the first one after the test's last week that recurs in the
#' earlier year: a name seen once a year (black_friday, christmas,
#' mothers_day, carnival) takes its earlier occurrence nearest to the date -
#' 364 days; a name seen several times a year (holiday) also needs the same
#' day and month, so a holiday new in the test's year is passed over. When no
#' event falls in the window plus one week, in the test's year or in the
#' 364-day window, or `events` is NULL, the 364-day shift stays. `events`: a
#' table with columns date and event (configs/calendar.yaml). Returns start
#' and end (Mondays) and the alignment used.
placebo_window <- function(start, weeks, events = NULL) {
  start <- as.Date(start)
  last <- start + 7 * (weeks - 1)
  out <- list(start = start - 364, end = last - 364, rule = "364 days", event = NA_character_,
              event_date = as.Date(NA), placebo_event_date = as.Date(NA), weeks_before_event = NA_integer_)
  if (is.null(events) || !nrow(events)) return(out)
  ev <- data.frame(date = as.Date(events$date), event = as.character(events$event))
  ev$week <- week_monday(ev$date)
  near <- function(from, to) any(ev$week >= from & ev$week <= to)
  if (!near(start, last + 7) && !near(out$start, out$end + 7)) return(out)
  per_year <- tapply(format(ev$date, "%Y"), ev$event, function(y) max(table(y)))
  after <- which(ev$week > last)
  for (i in after[order(ev$date[after])]) {
    same <- ev[ev$event == ev$event[i] & ev$date < ev$date[i], ]
    if (per_year[[ev$event[i]]] > 1) same <- same[format(same$date, "%m-%d") == format(ev$date[i], "%m-%d"), ]
    off <- abs(as.numeric(same$date - (ev$date[i] - 364)))
    if (!any(off < 183)) next   # no occurrence in the earlier year
    j <- which.min(off)
    k <- as.integer((ev$week[i] - last) / 7)
    end <- same$week[j] - 7 * k
    return(list(start = end - 7 * (weeks - 1), end = end, rule = "aligned on the next event", event = ev$event[i],
                event_date = ev$date[i], placebo_event_date = same$date[j], weeks_before_event = k))
  }
  out
}

#' Placebo estimates in iROAS units for `channel`: each placebo's sales gap
#' (sign as geo_series gives it for `scale`) over the channel's spend the test
#' would change in its cells, |1 - scale| x spend. A cell changing less than
#' R$ 1,000 gives NA (spend too small). One set of placebo fits serves every
#' channel (ruling R31).
placebo_iroas <- function(placebos, channel, scale = 0) {
  col <- paste0("spend_", channel)
  if (!col %in% names(placebos)) stop("the panel has no spend of channel ", channel)
  changed <- abs(1 - scale) * placebos[[col]]
  out <- (if (scale > 1) 1 else -1) * placebos$gap / changed
  out[changed < MIN_SPEND] <- NA_real_
  out
}

#' SD of the placebo iROAS estimates of a design: n_treat UFs drawn under
#' `rule`, `weeks` weeks (from `start`, or random windows when NULL), channel
#' spend times `scale`. Placebos with too little spend (NA) are left out. Give
#' `placebos` (from geo_placebos) to reuse fits.
geo_null_sd <- function(panel_pre, channel, n_treat, weeks, method = "asc", n_sim = 300,
                        rule = geo_rule(panel_pre), start = NULL, scale = 0, placebos = NULL, ...) {
  check_pre_period(panel_pre)
  if (is.null(placebos)) placebos <- geo_placebos(panel_pre, n_treat, weeks, rule, method, n_sim, start, ...)
  stats::sd(placebo_iroas(placebos, channel, scale), na.rm = TRUE)
}

#' Power of a test whose estimate is normal around `lift` with SD `null_sd`,
#' two-sided at level `alpha` (the 1 - alpha interval excludes zero).
geo_power <- function(null_sd, lift, alpha = 0.10) {
  z <- stats::qnorm(1 - alpha / 2)
  stats::pnorm(lift / null_sd - z) + stats::pnorm(-lift / null_sd - z)
}

#' Minimum detectable effect at `power`, two-sided at level `alpha`, in the
#' units of `null_sd` (the far tail, below 1e-4 here, is left out).
geo_mde <- function(null_sd, power = 0.80, alpha = 0.10) {
  (stats::qnorm(1 - alpha / 2) + stats::qnorm(power)) * null_sd
}

#' Probability that the two-sided 1 - alpha interval of a normal estimate
#' with SD `null_sd` around `truth` leaves out `value` (ruling R33: can the
#' test tell the truth from a naive iROAS?).
geo_prob_excludes <- function(null_sd, value, truth = 0, alpha = 0.10) {
  h <- stats::qnorm(1 - alpha / 2) * null_sd
  a <- (value - h - truth) / null_sd
  b <- (value + h - truth) / null_sd
  inside <- ifelse(a > 0, stats::pnorm(a, lower.tail = FALSE) - stats::pnorm(b, lower.tail = FALSE),
                   stats::pnorm(b) - stats::pnorm(a))
  1 - inside
}

#' Design of one geo test: the treated UFs drawn under the rule from stream
#' `stream`, its controls and buffer, and the null SD, MDE and power of the
#' rule from placebos in the same weeks a year earlier, placed by
#' placebo_window on the calendar `events` (ruling R32), which the pre-period
#' holds. `exclude`, `buffer` and `adjacency` build the default rule; pass
#' `rule` for other settings. UFs of SHOCKS join the exclusions when the
#' test overlaps or follows their shock (ruling R35). A tv design must have
#' the adjacency (tv spills over). Returns treat, control, buffer, the window
#' and the placebo window,
#' null_sd and null_mean (iROAS units), null_sd_rel (gap over cell sales),
#' mde, mde_rel, power_grid (power by lift in iROAS units) and the placebos.
geo_design <- function(panel_pre, channel, n_treat, weeks, start, exclude = character(), buffer = character(),
                       adjacency = NULL, scale = 0,
                       rule = geo_rule(panel_pre, exclude = exclude, buffer = buffer, adjacency = adjacency),
                       method = "asc", n_sim = 300, seed = DESIGN_SEED, stream = "geo_design",
                       events = NULL, placebos = NULL, cl = NULL) {
  check_pre_period(panel_pre)
  if (!missing(rule) && (length(exclude) || length(buffer) || !is.null(adjacency))) {
    stop("give exclude, buffer and adjacency through the rule when a rule is passed")
  }
  if (channel == "tv" && is.null(rule$adjacency)) {
    stop("tv spills over to adjacent UFs: a tv design needs the UF adjacency for its buffer")
  }
  start <- as.Date(start)
  rule <- rule_excluding(rule, shock_exclusions(start, weeks))
  d <- geo_draw(rule, n_treat, seed, stream)
  window <- placebo_window(start, weeks, events)
  if (is.null(placebos)) {
    placebos <- geo_placebos(panel_pre, n_treat, weeks, rule, method, n_sim, window$start, seed,
                             paste0(stream, "_null"), cl)
  } else if (any(as.Date(placebos$start) != window$start)) {
    stop("the placebos given start on ", format(placebos$start[1]), ", not on the design's placebo window ",
         format(window$start))
  }
  iroas <- placebo_iroas(placebos, channel, scale)
  rel <- placebos$gap / placebos$sales
  null_sd <- stats::sd(iroas, na.rm = TRUE)
  mde <- geo_mde(null_sd)
  lift <- seq(0, 3 * mde, length.out = 31)
  list(treat = d$treat, control = d$control, buffer = d$buffer, exclude = rule$exclude, draw_tries = d$tries,
       channel = channel, scale = scale, n_treat = n_treat, weeks = weeks, start = start,
       end = start + 7 * (weeks - 1), placebo_start = placebos$start[1], placebo_window = window, method = method,
       n_sim = nrow(placebos), n_sim_spend_too_small = sum(is.na(iroas)),
       null_sd = null_sd, null_mean = mean(iroas, na.rm = TRUE), null_sd_rel = stats::sd(rel),
       mde = mde, mde_rel = geo_mde(stats::sd(rel)),
       power_grid = tibble::tibble(lift = lift, power = geo_power(null_sd, lift)), placebos = placebos)
}
