# Geo experiment analysis: G3 synthetic control (tidysynth) and G4 augmented
# synthetic control (augsynth, ridge). Task 10 adds G1, G2, G5, G6.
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
  long <- g$long
  long$treated <- as.integer(long$geo == "treated" & long$period >= min(g$post))
  fit <- augsynth::augsynth(y ~ treated, geo, period, data = long, progfunc = "Ridge", scm = TRUE)
  att <- stats::predict(fit, att = TRUE)
  est <- mean(att[g$post])
  ci <- conformal_constant_effect(fit, est, alpha)
  n_post <- length(g$post)
  ends <- gap_to_lift(g, ci * n_post)
  geo_est("G4", g, gap_to_lift(g, est * n_post), min(ends), max(ends),
          sprintf("augsynth ridge; conformal block CI; lambda %.3g", fit$lambda))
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
