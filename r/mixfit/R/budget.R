# Budget allocation on an MMM posterior (O2 to O4): the optimizer only.

#' Split `total` across channels to maximise the posterior mean (or 20th
#' percentile) of next year's incremental sales, `mmm_response`, with every
#' channel within `max_change` of `current` and tv at least `tv_min`.
#'
#' `current` is a named vector of annual spend by channel. SLSQP (nloptr) on
#' spend multipliers with numerical gradients, over `n_draws` posterior draws
#' taken evenly from the fit.
optimize_budget <- function(fit, current, total, max_change = 0.30, tv_min = 0,
                            objective = c("mean", "p20"), n_draws = 500) {
  objective <- match.arg(objective)
  current <- current[fit$channels]
  if (anyNA(current) || any(current <= 0)) stop("current needs a positive spend for every channel of the fit")
  lower <- rep(1 - max_change, length(current))
  upper <- rep(1 + max_change, length(current))
  if ("tv" %in% names(current)) {
    i <- match("tv", names(current))
    lower[i] <- max(lower[i], tv_min / current[[i]])
  }
  if (total < sum(lower * current) || total > sum(upper * current)) {
    stop("total is out of reach within max_change and tv_min")
  }
  sub <- thin_fit(fit, n_draws)
  value <- function(m) {
    r <- mmm_response(sub, stats::setNames(m * current, names(current)))
    if (objective == "mean") mean(r) else stats::quantile(r, 0.2, names = FALSE)
  }
  x0 <- pmin(pmax(rep(total / sum(current), length(current)), lower), upper)
  res <- nloptr::slsqp(
    x0, function(m) -value(m) / 1e6, lower = lower, upper = upper,
    heq = function(m) sum(m * current) / total - 1,
    control = list(xtol_rel = 1e-6, maxeval = 500)
  )
  tibble::tibble(channel = names(current), spend = as.numeric(res$par * current))
}

# The fit with n draws taken evenly, and an empty response cache.
thin_fit <- function(fit, n) {
  keep <- unique(round(seq(1, nrow(fit$draws), length.out = min(n, nrow(fit$draws)))))
  fit$draws <- fit$draws[keep, ]
  fit$cache <- new.env(parent = emptyenv())
  fit
}
