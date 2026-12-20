# Geo experiment analysis, G1 to G6: difference in differences, time-based
# regression, synthetic control (tidysynth), augmented synthetic control
# (augsynth, ridge), synthetic difference in differences (synthdid) and a
# structural time series (CausalImpact); space placebo p-values and the
# conformal interval of Chernozhukov et al. (2021). The test design (UF
# groups, the stratified draw, placebo power) is at the end.
#
# The test UFs are summed into one treated series; each series (treated and
# every other UF as a donor) is divided by its pre-test mean, so donors of any
# size can be weighted together. Pre-test weeks are every panel week before
# the test, post-test weeks are the test weeks. The estimand is E4: sales of
# the higher-spend arm minus sales of the lower-spend arm in the test UFs and
# weeks, so a channel switched off has a positive lift (the sales it brings).

# test: list or one-row data frame with test_id, channel, ufs, start, end,
# scale and, optionally, exclude_donors (UFs that are neither treated nor
# donors, such as RS in a test overlapping the 2024 floods) and pre_mask.
# mask (default test$pre_mask, none when absent): week Mondays left out of
# the pre-test weeks for every unit (ruling R65: earlier tests and their
# washout); test weeks are never masked. The series, the scales and every
# estimator's pre-test fit use the kept weeks only, renumbered 1, 2, ...;
# all_wide and masked keep the whole timeline for CausalImpact.
geo_series <- function(panel, test, mask = test$pre_mask) {
  start <- as.Date(test$start)
  end <- as.Date(test$end)
  ufs <- unlist(test$ufs)
  exclude <- unlist(test$exclude_donors)
  if (length(intersect(ufs, exclude)) > 0) stop("a test UF is also excluded from the donors")
  d <- panel[panel$week <= end & !panel$uf %in% exclude, c("uf", "week", "sales")]
  all_weeks <- sort(unique(d$week))
  masked <- all_weeks < start & all_weeks %in% as.Date(unlist(mask))
  weeks <- all_weeks[!masked]
  pre <- weeks < start
  if (sum(pre) < 10 || !any(weeks >= start)) stop("geo test needs 10 pre-test weeks and a post-test week")
  sales_of <- function(units) {
    rows <- d$uf %in% units
    as.numeric(rowsum(d$sales[rows], match(d$week[rows], all_weeks), reorder = TRUE))
  }
  donors <- sort(setdiff(unique(d$uf), ufs))
  series <- c(list(treated = sales_of(ufs)), stats::setNames(lapply(donors, sales_of), donors))
  scale <- vapply(series, function(s) mean(s[!masked & all_weeks < start]), numeric(1))
  all_wide <- do.call(cbind, Map(`/`, series, scale))
  long <- data.frame(
    geo = rep(names(series), each = length(weeks)),
    period = rep(seq_along(weeks), length(series)),
    y = as.vector(all_wide[!masked, , drop = FALSE])
  )
  list(long = long, pre = which(pre), post = which(!pre), scale = scale[["treated"]],
       donor_scale = scale[donors], sign = if (as.numeric(test$scale) > 1) 1 else -1, test = test,
       weeks = weeks, all_wide = all_wide, masked = masked)
}

#' Weeks to mask in the pre-test weeks of test `test_id` (ruling R65): every
#' week of each earlier test (one that starts before it) and `washout` weeks
#' after its last week. `tests`: list of tests with test_id, start and end.
geo_pre_mask <- function(tests, test_id, washout = 4) {
  starts <- as.Date(vapply(tests, function(t) as.character(t$start), ""))
  this <- starts[vapply(tests, `[[`, "", "test_id") == test_id]
  if (length(this) != 1) stop("no single test ", test_id)
  weeks <- lapply(tests[starts < this], function(t) seq(as.Date(t$start), as.Date(t$end) + 7 * washout, by = 7))
  sort(unique(do.call(c, c(list(as.Date(character())), weeks))))
}

# The series of geo_series as a vector (treated) and a weeks x donors matrix.
geo_wide <- function(g) {
  geos <- unique(g$long$geo)
  m <- matrix(g$long$y, ncol = length(geos), dimnames = list(NULL, geos))
  list(y = m[, "treated"], X = m[, geos != "treated", drop = FALSE])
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

# G3's fit of the treated series: the tidysynth object, its predictor blocks
# and the gap (treated minus synthetic) of every week.
sc_fit <- function(g, n_blocks = 10) {
  blocks <- pre_blocks(g$pre, n_blocks)
  fit <- tidysynth_fit(g$long, "treated", g$pre, blocks)
  sc <- tidysynth::grab_synthetic_control(fit)
  sc <- sc[order(sc$time_unit), ]
  list(fit = fit, blocks = blocks, gap = sc$real_y - sc$synth_y)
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
  s <- sc_fit(g, n_blocks)
  blocks <- s$blocks
  pw <- tidysynth::grab_predictor_weights(s$fit)
  v <- pw$weight[match(paste0("y_block", seq_along(blocks)), pw$variable)]
  gap <- s$gap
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
  note <- sprintf("augsynth ridge; conformal block CI; lambda %.3g", fit$lambda)
  if (!is.null(attr(ci, "note"))) note <- paste0(note, "; ", attr(ci, "note"))
  geo_est("G4", g, gap_to_lift(g, est * n_post), min(ends), max(ends), note)
}

# augsynth on the series of geo_series: ridge outcome model on the synthetic
# control weights (G4), or `progfunc = "None"` for plain synthetic control.
# augsynth 0.2.0 orders the outcome rows with tidyr::spread (the session's
# collation) and the treatment flags with dplyr::group_by (C collation), so
# units are renamed to sort alike in both: donors d001, d002, ... in their
# order and the treated series t, last, where it sorts among UF codes.
asc_fit <- function(g, progfunc = "Ridge") {
  long <- g$long
  donors <- setdiff(unique(long$geo), "treated")
  long$geo <- ifelse(long$geo == "treated", "t", sprintf("d%03d", match(long$geo, donors)))
  long$treated <- as.integer(long$geo == "t" & long$period >= min(g$post))
  suppressMessages(augsynth::augsynth(y ~ treated, geo, period, data = long, progfunc = progfunc, scm = TRUE))
}

# Bounds of the confidence set {h : pval(h) > alpha} (Chernozhukov et al.
# 2021) around `est`: step out by `step` until the p-value is alpha or less,
# then bisect each bound to `tol`. A bound not reached in `max_steps` steps
# out is NA.
invert_pvalue <- function(pval, est, step, alpha, tol, max_steps = Inf) {
  bound <- function(dir) {
    inside <- est
    out <- est + dir * step
    steps <- 1
    while (pval(out) > alpha) {
      if (steps >= max_steps) return(NA_real_)
      inside <- out
      out <- out + dir * step
      steps <- steps + 1
    }
    while (abs(out - inside) > tol) {
      mid <- (inside + out) / 2
      if (pval(mid) > alpha) inside <- mid else out <- mid
    }
    inside
  }
  c(bound(-1), bound(1))
}

# invert_pvalue, or c(NA, NA) with a note where the bounds cannot be found, so
# that one Monte Carlo rep neither hangs nor stops (Task 12 carries 1): an
# estimate that is not finite, a step that is not a positive number (pre-test
# residuals with no spread: stepping by 0 never ends), an estimate the test
# rejects itself (`check_estimate`) or a bound not reached in `max_steps`
# steps out.
conformal_interval <- function(pval, est, step, alpha, tol, max_steps = 1000L, check_estimate = TRUE) {
  na <- function(why) structure(c(NA_real_, NA_real_), note = paste("conformal interval not available:", why))
  if (!is.finite(est)) return(na("the estimate is not finite"))
  if (!is.finite(step) || step <= 0) return(na(sprintf("step %s (the pre-test residuals have no spread)", format(step))))
  if (check_estimate && pval(est) <= alpha) return(na("the test rejects the synthetic control estimate itself"))
  ci <- invert_pvalue(pval, est, step, alpha, tol, max_steps)
  if (anyNA(ci)) return(na(sprintf("no bound within %d steps of %.3g", as.integer(max_steps), step)))
  ci
}

# Interval for a constant post-test effect h0 (per week, normalised units):
# every h0 whose block-permutation p-value is above alpha (invert_pvalue).
# Refits keep the ridge penalty chosen on the data.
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
  # no check of the estimate itself, as in Task 10's G4 runs: only the NA guards
  conformal_interval(pval, est, step, alpha, tol, check_estimate = FALSE)
}

#' G1: difference in differences on the normalised series. The counterfactual
#' is the mean of the donors plus the treated series' mean pre-test distance
#' to it. The 95% interval is normal with the long-run variance of the
#' pre-test gaps (Newey-West, Bartlett kernel), for serial correlation: the
#' error of the post-test gap sum is a sum of n_post gaps plus n_post times
#' the error of the pre-test mean.
geo_did <- function(panel, test) {
  g <- geo_series(panel, test)
  gap <- did_gap(g)
  n_pre <- length(g$pre)
  n_post <- length(g$post)
  lrv <- long_run_var(gap[g$pre])
  se <- sqrt(lrv$value * (n_post + n_post^2 / n_pre))
  est <- sum(gap[g$post])
  ends <- gap_to_lift(g, est + c(-1, 1) * stats::qnorm(0.975) * se)
  geo_est("G1", g, gap_to_lift(g, est), min(ends), max(ends),
          sprintf("DiD on series over their pre-test means, donors equally weighted; Newey-West lag %d", lrv$lag))
}

did_gap <- function(g) {
  w <- geo_wide(g)
  d <- w$y - rowMeans(w$X)
  d - mean(d[g$pre])
}

# Long-run variance of a series (Newey and West 1987, Bartlett kernel), lag
# floor(4 (n / 100)^(2/9)).
long_run_var <- function(e) {
  n <- length(e)
  e <- e - mean(e)
  lag <- floor(4 * (n / 100)^(2 / 9))
  gamma <- vapply(0:lag, function(l) sum(e[(l + 1):n] * e[1:(n - l)]) / n, numeric(1))
  list(value = gamma[1] + 2 * sum((1 - seq_len(lag) / (lag + 1)) * gamma[-1]), lag = lag)
}

#' G2: time-based regression (Kerman et al. 2017). The treated UFs' total
#' sales are regressed on the controls' total sales over the pre-test weeks;
#' the fit predicts the treated total of the test weeks. Under the paper's
#' flat prior the cumulative effect is Student t with n_pre - 2 degrees of
#' freedom, scale sigma sqrt(n_post + s' (X'X)^-1 s), s the post-test column
#' sums of the design; its 95% interval is the interval here.
geo_tbr <- function(panel, test) {
  g <- geo_series(panel, test)
  tb <- tbr_fit(g)
  s <- colSums(cbind(1, tb$x[g$post]))
  df <- tb$fit$df.residual
  sigma2 <- sum(stats::residuals(tb$fit)^2) / df
  se <- sqrt(sigma2 * length(g$post) + drop(s %*% stats::vcov(tb$fit) %*% s))
  est <- sum(tb$gap[g$post])
  half <- stats::qt(0.975, df) * se / g$scale
  ends <- gap_to_lift(g, est + c(-half, half))
  geo_est("G2", g, gap_to_lift(g, est), min(ends), max(ends),
          sprintf("TBR: treated total on control total, %d pre-test weeks; t interval, %d df", length(g$pre), df))
}

# The regression of G2 in R$, and its gap of every week over the treated
# series' pre-test mean (the units of the other gaps).
tbr_fit <- function(g) {
  w <- geo_wide(g)
  y <- w$y * g$scale
  x <- drop(w$X %*% g$donor_scale)
  fit <- stats::lm(y ~ x, data = data.frame(y = y[g$pre], x = x[g$pre]))
  pred <- stats::predict(fit, data.frame(x = x))
  list(fit = fit, x = x, gap = (y - pred) / g$scale)
}

#' G5: synthetic difference in differences (Arkhangelsky et al. 2021) by
#' synthdid, the donors as controls and the treated series as the one treated
#' unit. The 95% interval is normal with the placebo standard error of
#' synthdid (200 replications, seeded), the method its authors give for a
#' single treated unit.
geo_sdid <- function(panel, test, replications = 200) {
  g <- geo_series(panel, test)
  s <- sdid_fit(g)
  se <- with_seed(stream_seed(DESIGN_SEED, "geo_sdid"),
                  sqrt(stats::vcov(s$est, method = "placebo", replications = replications)[1, 1]))
  n_post <- length(g$post)
  est <- sum(s$gap[g$post])
  ends <- gap_to_lift(g, est + c(-1, 1) * stats::qnorm(0.975) * se * n_post)
  geo_est("G5", g, gap_to_lift(g, est), min(ends), max(ends),
          sprintf("synthdid; placebo SE, %d replications", replications))
}

# synthdid on the series of geo_series, and its gap: treated minus the
# omega-weighted donors, less the lambda-weighted pre-test mean of that
# difference, so that the mean post-test gap is the synthdid estimate.
sdid_fit <- function(g) {
  w <- geo_wide(g)
  Y <- rbind(t(w$X), treated = w$y)
  est <- synthdid::synthdid_estimate(Y, N0 = ncol(w$X), T0 = length(g$pre))
  wt <- attr(est, "weights")
  gap <- w$y - drop(w$X %*% wt$omega)
  list(est = est, gap = gap - sum(wt$lambda * gap[g$pre]))
}

#' G6: structural time series by CausalImpact (Brodersen et al. 2015): the
#' treated series as the response and each donor's series as a covariate
#' (spike-and-slab regression with a local level), fitted on the pre-test
#' weeks. Lift and 95% interval are the posterior cumulative effect over the
#' test weeks (1,000 MCMC draws, seeded).
geo_causalimpact <- function(panel, test, niter = 1000) {
  g <- geo_series(panel, test)
  ci <- ci_fit(g, niter)
  cum <- ci$fit$summary["Cumulative", ]
  ends <- gap_to_lift(g, c(cum$AbsEffect.lower, cum$AbsEffect.upper))
  geo_est("G6", g, gap_to_lift(g, cum$AbsEffect), min(ends), max(ends),
          sprintf("CausalImpact: treated on %d donor series, local level; %d MCMC draws",
                  length(g$donor_scale), niter))
}

# CausalImpact runs on the whole timeline, its local level needing every
# week: the treated series is NA in the masked weeks (ruling R65), the donor
# covariates are complete. The gap is returned for the kept weeks.
ci_fit <- function(g, niter = 1000) {
  m <- g$all_wide
  y <- m[, "treated"]
  y[g$masked] <- NA
  data <- cbind(y = y, m[, colnames(m) != "treated", drop = FALSE])
  n_pre <- nrow(data) - length(g$post)
  fit <- with_seed(stream_seed(DESIGN_SEED, "geo_causalimpact"),
                   CausalImpact::CausalImpact(data, c(1, n_pre), c(n_pre + 1, nrow(data)),
                                              model.args = list(niter = niter)))
  gap <- as.numeric(fit$series$response - fit$series$point.pred)
  list(fit = fit, gap = gap[!g$masked])
}

# Gap (treated minus counterfactual, normalised) of every week by method.
geo_gap <- function(g, method) {
  switch(method,
         G1 = did_gap(g),
         G2 = tbr_fit(g)$gap,
         G3 = sc_fit(g)$gap,
         G4 = stats::predict(asc_fit(g), att = TRUE),
         G5 = sdid_fit(g)$gap,
         G6 = ci_fit(g)$gap,
         stop("unknown geo method ", method, ": use G1 to G6"))
}

#' Space placebo p-value of `method` (G1 to G6; Abadie et al. 2010): every
#' control UF in turn is the treated unit, the other controls its donors (the
#' tested UFs and the UFs out of both arms, buffer and shock exclusions, are
#' never donors nor placebos). The statistic is the mean post-test gap over
#' the pre-test RMSPE, in absolute value; the p-value is the share of the
#' placebos and the test itself whose statistic is at least the test's. With
#' n controls it is at least 1 / (n + 1). Attributes: the placebo units, their
#' number and the test's statistic.
geo_placebo <- function(panel, test, method) {
  ratio <- function(g) {
    gap <- geo_gap(g, method)
    abs(mean(gap[g$post])) / sqrt(mean(gap[g$pre]^2))
  }
  g <- geo_series(panel, test)
  obs <- ratio(g)
  units <- setdiff(unique(g$long$geo), "treated")
  out <- union(unlist(test$exclude_donors), unlist(test$ufs))
  plc <- vapply(units, function(u) {
    placebo <- test
    placebo$ufs <- u
    placebo$exclude_donors <- out
    ratio(geo_series(panel, placebo))
  }, numeric(1))
  structure((1 + sum(plc >= obs)) / (1 + length(plc)), units = units, n_placebo = length(units),
            statistic = obs)
}

#' Conformal 95% interval for a constant weekly effect (Chernozhukov, Wuthrich
#' and Zhu 2021), by hand. For a null effect h per test week (normalised
#' units), h is taken from the treated series in the test weeks, a synthetic
#' control (donor weights >= 0 summing to one) is fitted on every week, pre
#' and post, and the statistic is |sum of the post-test residuals|. The
#' p-value compares it with the same statistic under every moving-block
#' (circular) shift of the residuals, which keeps serial correlation; the
#' interval is every h whose p-value is above alpha, found by stepping out
#' from the synthetic control estimate and bisecting. Returns c(lo, hi) in R$
#' of lift (E4 sign), or c(NA, NA) with attribute note where conformal_interval
#' finds no bounds (a zero step, the estimate rejected, no bound in 1000 steps).
geo_conformal <- function(panel, test, alpha = 0.05, tol = 1e-6) {
  g <- geo_series(panel, test)
  w <- geo_wide(g)
  n <- length(w$y)
  n_post <- length(g$post)
  if (n * alpha < 1) stop("a conformal interval at level ", alpha, " needs at least ", ceiling(1 / alpha), " weeks")
  shifted <- outer(0:(n - 1), g$post, function(j, t) (t - 1 + j) %% n + 1)   # row 1: no shift
  pval <- function(h) {
    y <- w$y
    y[g$post] <- y[g$post] - h
    u <- y - drop(w$X %*% sc_simplex(y, w$X))
    s <- abs(rowSums(matrix(u[shifted], nrow = n)))
    mean(s >= s[1] - 1e-12)
  }
  pre_fit <- w$y - drop(w$X %*% sc_simplex(w$y[g$pre], w$X[g$pre, , drop = FALSE]))
  est <- mean(pre_fit[g$post])
  ci <- conformal_interval(pval, est, stats::sd(pre_fit[g$pre]), alpha, tol)
  if (anyNA(ci)) return(ci)                    # c(NA, NA) with the note: sort() would drop them
  sort(gap_to_lift(g, ci * n_post))
}

# Synthetic control weights: least squares of y on the columns of X with
# weights >= 0 summing to one (quadprog; a ridge of 1e-8 of the mean diagonal
# keeps near-collinear donors solvable).
sc_simplex <- function(y, X) {
  D <- crossprod(X)
  D <- D + diag(1e-8 * mean(diag(D)), ncol(X))
  J <- ncol(X)
  quadprog::solve.QP(D, drop(crossprod(X, y)), cbind(rep(1, J), diag(J)), c(1, rep(0, J)), meq = 1)$solution
}

#' The test with its buffer opened: the buffer UFs join the controls. UFs
#' out of both arms for other reasons (shock exclusions, ruling R35) stay out.
geo_unbuffered <- function(test) {
  buffer <- unlist(test$buffer)
  test$exclude_donors <- setdiff(unlist(test$exclude_donors), buffer)
  test$controls <- sort(union(unlist(test$controls), buffer))
  test$buffer <- character()
  test
}

#' Spend the test changed, from observed spend only (ruling R64): |1 - scale|
#' x the channel's spend the test cells would have had. A test that keeps
#' some spend (scale > 0) shows it: observed test-cell spend / scale. A
#' switch-off (scale 0) shows none, so it is the treated cells' pre-test
#' spend times the controls' test-week over pre-test spend. Pre-test weeks
#' are those before the test less test$pre_mask, as in the estimate (ruling
#' R65). `spend`: uf, week and spend_channel (the test's channel), as in
#' marts.experiments; test: ufs, controls, start, end, scale, pre_mask.
geo_spend_changed <- function(spend, test) {
  week <- as.Date(spend$week)
  start <- as.Date(test$start)
  in_test <- week >= start & week <= as.Date(test$end)
  in_pre <- week < start & !week %in% as.Date(unlist(test$pre_mask))
  total <- function(units, rows) sum(spend$spend_channel[spend$uf %in% units & rows])
  ufs <- unlist(test$ufs)
  controls <- unlist(test$controls)
  scale <- as.numeric(test$scale)
  if (scale > 0) return(abs(1 - scale) * total(ufs, in_test) / scale)
  if (!all(controls %in% spend$uf)) stop("spend of the control UFs is missing: ", paste(setdiff(controls, spend$uf), collapse = " "))
  base <- total(controls, in_pre)
  if (base <= 0) return(NA_real_)   # no pre-test spend in the controls to scale by: unknown
  total(ufs, in_pre) * total(controls, in_test) / base
}

#' iROAS of geo estimates (ruling R36): lift, lo and hi over the spend the
#' test changed (geo_spend_changed). Spend changed below R$ 1,000 or unknown
#' (NA) gives NA and the note "spend too small", never Inf.
geo_with_iroas <- function(est, spend_changed) {
  small <- is.na(spend_changed) | spend_changed < MIN_SPEND
  ratio <- function(v) ifelse(small, NA_real_, v / spend_changed)
  est$spend_changed <- spend_changed
  est$iroas <- ratio(est$value)
  est$iroas_lo <- ratio(est$lo)
  est$iroas_hi <- ratio(est$hi)
  est$note[small] <- ifelse(is.na(est$note[small]), "spend too small", paste0(est$note[small], "; spend too small"))
  est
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
