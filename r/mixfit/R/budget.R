# Budget allocation on an MMM posterior (O2 to O4): the optimizer only.

#' Split `total` across channels to maximise the posterior mean (or 20th
#' percentile) of next year's incremental sales, `mmm_response`, with every
#' channel within `max_change` of `current` and tv at least `tv_min`.
#'
#' `current` is a named vector of annual spend by channel. SLSQP (nloptr) on
#' spend multipliers with numerical gradients, over `n_draws` posterior draws
#' taken evenly from the fit, from several starts (split_budget).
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
  m <- split_budget(value, current, total, lower, upper)
  tibble::tibble(channel = names(current), spend = as.numeric(m * current))
}

# Spend multipliers m (lower <= m <= upper, sum(m * current) = total) that
# maximise value(m). The solver runs from the even split and from one start per
# channel tilted towards that channel; the best feasible result wins, the
# starts included. One start is not enough: on the rep 0 M3 response of the
# third pilot run SLSQP evaluated the optimum and still returned its start.
split_budget <- function(value, current, total, lower, upper, solver = slsqp_solver) {
  k <- length(current)
  feasible <- function(m) {
    all(m >= lower - 1e-9 & m <= upper + 1e-9) && abs(sum(m * current) / total - 1) < 1e-6
  }
  # move m along d (weights summing to 0 in spend) until a bound, then stop halfway
  tilt <- function(m, j) {
    d <- -current / sum(current[-j]) / current
    d[j] <- 1 / current[j]
    d <- d * current[j]                       # +1 in multiplier j, spend balanced by the others
    room <- ifelse(d > 0, (upper - m) / d, ifelse(d < 0, (lower - m) / d, Inf))
    m + 0.5 * max(0, min(room)) * d
  }
  x0 <- pmin(pmax(rep(total / sum(current), k), lower), upper)
  starts <- c(list(x0), lapply(seq_len(k), function(j) tilt(x0, j)))
  scale <- abs(value(x0)) + 1                 # objective near -1 at the even split
  fn <- function(m) -value(m) / scale
  heq <- function(m) sum(m * current) / total - 1
  cand <- c(starts, lapply(starts, function(s) solver(s, fn, lower, upper, heq)))
  cand <- Filter(feasible, cand)
  vals <- vapply(cand, value, numeric(1))
  cand[[which.max(vals)]]
}

slsqp_solver <- function(x0, fn, lower, upper, heq) {
  nloptr::slsqp(x0, fn, lower = lower, upper = upper, heq = heq,
                control = list(xtol_rel = 1e-6, maxeval = 500))$par
}

# The fit with n draws taken evenly, and an empty response cache.
thin_fit <- function(fit, n) {
  keep <- unique(round(seq(1, nrow(fit$draws), length.out = min(n, nrow(fit$draws)))))
  fit$draws <- fit$draws[keep, ]
  fit$cache <- new.env(parent = emptyenv())
  fit
}
