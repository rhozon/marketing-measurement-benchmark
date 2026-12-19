# Anomaly detection on the UF-week panel (spec 6.3): robust STL residuals,
# changepoints, and reconciliation of platform conversions against the ERP.

#' Detect anomalies in a UF-week panel.
#'
#' `panel` is a tibble with `uf`, `week` and numeric series (a mart such as
#' `mmm_geo_week`). Returns one row per detection:
#' `uf, week, series, kind, score`, where `kind` is
#' - `stl_resid`: the weekly series of a UF has a robust STL remainder
#'   (`stats::stl(robust = TRUE)`) more than `stl_k` robust standard deviations
#'   (1.4826 times the median absolute deviation) from zero; `score` is that
#'   many deviations, signed. The default 7 is high because the remainder of a
#'   robust fit to counts has heavier tails than a normal one (a clean synthetic
#'   panel of 4,700 observations reaches 6.4);
#' - `changepoint`: `changepoint::cpt.meanvar` (PELT, MBIC penalty, at least
#'   `min_seg` weeks per segment) on the deseasonalised, standardised series
#'   finds a change in mean or variance at that week (the first week of the new
#'   segment) with a shift in mean of at least `min_shift` standard deviations
#'   of the series; `score` is that shift, signed;
#' - `reconcile`: the platform conversions (the column `platform_conv_total`
#'   of the marts, else the sum of the columns starting with `platform_conv_`)
#'   against `erp` (default `orders`): the ratio of the week
#'   falls under `reconcile_k` times the UF's median ratio over the 25 weeks
#'   around it; `score` is `1 - ratio / median`.
#'
#' `series` defaults to the sales, orders, visits, brand query and platform
#' conversion columns of the panel (a series with a missing week is skipped). A UF-series with fewer than 26 weeks, or
#' with no variation, is skipped. With fewer than 104 weeks the seasonal period
#' is 13 weeks instead of 52.
detect_anomalies <- function(panel, series = NULL, erp = "orders", stl_k = 7,
                             min_seg = 3, min_shift = 1, reconcile_k = 0.5) {
  stopifnot(all(c("uf", "week") %in% names(panel)))
  panel <- panel[order(panel$uf, panel$week), , drop = FALSE]
  if (is.null(series)) {
    series <- grep("^(sales|orders|visits|brand_queries|platform_conv)", names(panel), value = TRUE)
  }
  out <- list()
  for (u in unique(panel$uf)) {
    d <- panel[panel$uf == u, , drop = FALSE]
    for (s in series) {
      x <- as.numeric(d[[s]])
      if (anyNA(x) || length(x) < 26 || stats::sd(x) == 0) next
      parts <- decompose_series(x)
      scale <- 1.4826 * stats::mad(parts$remainder)
      if (scale > 0) {
        z <- parts$remainder / scale
        hit <- which(abs(z) > stl_k)
        if (length(hit)) out[[length(out) + 1]] <- anomaly_rows(u, d$week[hit], s, "stl_resid", z[hit])
      }
      cp <- changepoints(parts$trend + parts$remainder, min_seg)
      cp <- cp[abs(cp$shift) >= min_shift, , drop = FALSE]
      if (nrow(cp)) {
        out[[length(out) + 1]] <- anomaly_rows(u, d$week[cp$start], s, "changepoint", cp$shift)
      }
    }
  }
  plat <- if ("platform_conv_total" %in% names(panel)) "platform_conv_total" else grep("^platform_conv_", names(panel), value = TRUE)
  if (length(plat) && erp %in% names(panel)) {
    total <- rowSums(panel[plat])
    ratio <- total / ifelse(panel[[erp]] > 0, panel[[erp]], NA_real_)
    for (u in unique(panel$uf)) {
      i <- which(panel$uf == u)
      r <- ratio[i]
      if (sum(!is.na(r)) < 26) next
      n <- length(r)
      ref <- vapply(seq_len(n), function(k) {
        stats::median(r[max(1, k - 12):min(n, k + 12)], na.rm = TRUE)
      }, numeric(1))
      hit <- which(!is.na(r) & r < reconcile_k * ref)
      if (length(hit)) {
        out[[length(out) + 1]] <- anomaly_rows(u, panel$week[i][hit], paste0("platform_conv/", erp),
                                               "reconcile", 1 - r[hit] / ref[hit])
      }
    }
  }
  empty <- tibble::tibble(uf = character(), week = as.Date(character()), series = character(),
                          kind = character(), score = numeric())
  if (!length(out)) return(empty)
  tibble::as_tibble(do.call(rbind, out))
}

anomaly_rows <- function(uf, week, series, kind, score) {
  data.frame(uf = as.character(uf), week = as.Date(week), series = series, kind = kind,
             score = as.numeric(score), stringsAsFactors = FALSE)
}

# Trend, seasonal and remainder of a weekly series by robust STL.
decompose_series <- function(x) {
  period <- if (length(x) >= 104) 52 else 13
  fit <- stats::stl(stats::ts(x, frequency = period), s.window = "periodic", robust = TRUE)
  comp <- fit$time.series
  list(trend = as.numeric(comp[, "trend"]), remainder = as.numeric(comp[, "remainder"]))
}

# Changepoints (PELT) of a series after standardising it: the first index of each
# new segment and the shift in mean to the segment before it.
changepoints <- function(x, min_seg) {
  none <- data.frame(start = integer(), shift = numeric())
  s <- stats::sd(x)
  if (s == 0) return(none)
  z <- (x - mean(x)) / s
  cp <- suppressWarnings(changepoint::cpt.meanvar(z, method = "PELT", penalty = "MBIC",
                                                  test.stat = "Normal", minseglen = min_seg))
  tau <- changepoint::cpts(cp)
  if (!length(tau)) return(none)
  bounds <- c(0, tau, length(z))
  seg_mean <- vapply(seq_len(length(bounds) - 1), function(k) mean(z[(bounds[k] + 1):bounds[k + 1]]), numeric(1))
  data.frame(start = tau + 1L, shift = diff(seg_mean))
}
