# Budget allocation (O1 to O4): the last-click rule, the optimizer on an MMM
# posterior, the plan proposal with its approval, and the budget metrics.
#
# Plans are in the units of the team's plan (Interventions.plan_2025 of the
# world, ruling R26): R$ for channels bought by spend, nominal R$ for brand
# search and affiliates, whose spend follows demand. The model reads a plan
# through multipliers of its reference year (response_reference): channel c
# at plan p_c is the reference year's buying times p_c / current_c x k_c,
# k_c being the multiplier of the current plan (by default current_c over
# the reference year's spend, the plan read as realised spend). A prior-only
# channel (ruling R73) is in every plan too: out of the model's equations, its
# response is linear in its cost, as a change against the reference year.

#' Split `total` across channels to maximise the posterior mean (or 20th
#' percentile) of next year's incremental sales (mmm_response), with every
#' channel within `max_change` of `current`, tv at least `tv_min`, each
#' channel at most `cap` (named, plan units; brand search's coverage cap,
#' ruling R43) and, with `min_reach`, each region keeping at least
#' min_reach$floor of its current media spend (min_reach$shares: channels x
#' regions, each channel's share of spend by region; spend-based reach,
#' ruling R71).
#'
#' SLSQP (nloptr) on spend multipliers over `n_draws` posterior draws taken
#' evenly from the fit, from several starts (split_budget). engine "fast"
#' (default) evaluates the response with response_kernel and its analytic
#' gradient; "reference" with mmm_response and numerical gradients, as before
#' ruling R69 (no min_reach). `weights` (summing to 1 over the thinned draws)
#' weight the posterior mean (value of information). Returns tibble(channel,
#' spend) with attributes value, value_current (the objective at the plan and
#' at `current`), mult (plan over current) and k. `current` needs every
#' channel of the plan (plan_channels: the model's and the prior-only ones).
optimize_budget <- function(fit, current, total, max_change = 0.30, tv_min = 0,
                            objective = c("mean", "p20"), n_draws = 500, cap = NULL, min_reach = NULL,
                            k = NULL, engine = c("fast", "reference"), weights = NULL) {
  objective <- match.arg(objective)
  engine <- match.arg(engine)
  current <- current[plan_channels(fit)]
  if (anyNA(current) || any(current <= 0)) stop("current needs a positive spend for every channel of the fit")
  box <- plan_box(current, max_change, tv_min, cap)
  lower <- box$lower / current
  upper <- box$upper / current
  if (total < sum(box$lower) - 1e-6 || total > sum(box$upper) + 1e-6) {
    stop("total is out of reach within max_change, tv_min and cap")
  }
  sub <- thin_fit(fit, n_draws)
  K <- response_kernel(sub)
  if (engine == "reference") {
    if (!is.null(min_reach) || !is.null(weights)) stop("the reference engine takes no min_reach or weights")
    kk <- plan_k(K, current, k)
    value <- function(m) {
      r <- mmm_response(sub, stats::setNames(m * kk * K$ref_total[names(current)], names(current)))
      if (objective == "mean") mean(r) else stats::quantile(r, 0.2, names = FALSE)
    }
    m <- split_budget(value, current, total, lower, upper)
    o <- list(m = m, value = value(m), value_current = value(rep(1, length(current))), k = kk)
  } else {
    o <- optimize_kernel(K, current, total, lower, upper, k = k, objective = objective, weights = weights,
                         min_reach = min_reach)
  }
  out <- tibble::tibble(channel = names(current), spend = as.numeric(o$m * current))
  attr(out, "value") <- o$value
  attr(out, "value_current") <- o$value_current
  attr(out, "mult") <- stats::setNames(o$m, names(current))
  attr(out, "k") <- o$k
  out
}

# Bounds of each channel in plan units: within max_change of current, tv at
# least tv_min, at most cap (named; ruling R43). Errors when a pair crosses.
plan_box <- function(current, max_change = 0.30, tv_min = 0, cap = NULL) {
  lower <- (1 - max_change) * current
  upper <- (1 + max_change) * current
  if ("tv" %in% names(current)) lower[["tv"]] <- max(lower[["tv"]], tv_min)
  for (ch in intersect(names(cap), names(current))) upper[[ch]] <- min(upper[[ch]], cap[[ch]])
  bad <- lower > upper + 1e-9
  if (any(bad)) stop("a channel's lower bound is above its upper bound: ", paste(names(current)[bad], collapse = " "))
  list(lower = lower, upper = upper)
}

#' Each channel's spend in the reference year of a Stan fit's response
#' (response_reference: the last 52 weeks of the fit window, test cells
#' restored by with_reference), in R$ (for a channel paid by sale, its cost:
#' commission rate x attributed sales, ruling R72). A prior-only channel
#' (ruling R73) follows the model's channels, its cost from cost_wide (the
#' units of its iROAS). Needs no draws. A failed fit gives NA by channel with
#' attribute note "fit failed: ..." (Task 12 carries 2).
reference_spend <- function(fit) {
  if (inherits(fit, "mmm_failed")) {
    return(structure(stats::setNames(rep(NA_real_, length(fit$all_channels)), fit$all_channels),
                     note = paste("fit failed:", fit$error)))
  }
  meta <- fit$meta
  T <- length(meta$weeks)
  cols <- (T - 51L):T + meta$L
  out <- vapply(seq_along(meta$channels), function(c) {
    x <- if (is.null(meta$ref_x)) meta$x[[c]] else meta$ref_x[[c]]
    sum(meta$xbar[c, ] * rowSums(x[, cols, drop = FALSE]))
  }, numeric(1))
  c(stats::setNames(out, meta$channels), meta$prior_only$ref_total[prior_only_channels(fit)])
}

#' Multipliers k of the reference year at the current plan (plan units, R26):
#' current over reference_spend for channels bought by spend; brand search and
#' affiliates (`nominal`) have nominal plans whose spend follows demand, so
#' their current plan is read as the reference year's buying grown like the
#' other channels' (the median k of those).
plan_multipliers <- function(fit, current, nominal = c("search_brand", "affiliate")) {
  ref <- reference_spend(fit)
  if (!all(names(ref) %in% names(current))) stop("current lacks channels of the fit")
  k <- current[names(ref)] / ref
  bought <- setdiff(names(ref), nominal)
  if (length(bought) == 0) stop("no channel bought by spend to read the nominal plans by")
  k[intersect(nominal, names(k))] <- stats::median(k[bought])
  k
}

# Multipliers of the reference year at the current plan (see the header).
plan_k <- function(K, current, k = NULL) {
  if (is.null(k)) return(current / K$ref_total[names(current)])
  if (!all(names(current) %in% names(k))) stop("k needs a multiplier for every channel of the plan")
  k[names(current)]
}

# The optimizer on a response kernel: multipliers m of `current` within
# [lower, upper], sum(m * current) = total, the objective (posterior mean,
# weighted by `weights`, or 20th percentile) maximised from the starts of
# split_budget, or from `start` alone (a warm start, value of information).
optimize_kernel <- function(K, current, total, lower, upper, k = NULL, objective = "mean", weights = NULL,
                            min_reach = NULL, start = NULL) {
  kk <- plan_k(K, current, k)
  n <- K$n_draws
  w <- if (is.null(weights)) rep(1 / n, n) else weights
  objective_of <- function(r) if (objective == "mean") sum(w * r) else stats::quantile(r, 0.2, names = FALSE)
  value <- function(m) objective_of(kernel_value(K, m * kk))
  grad <- function(m) {
    G <- kernel_grad(K, m * kk)[, names(current), drop = FALSE]   # draws x channels, d response / d multiplier
    if (objective == "mean") return(as.vector(crossprod(w, G)) * kk)
    o <- order(kernel_value(K, m * kk))
    pos <- 1 + 0.2 * (n - 1)                   # the 20th percentile, quantile type 7
    lo <- floor(pos)
    f <- pos - lo
    g <- (1 - f) * G[o[lo], ] + f * G[o[min(lo + 1, n)], ]
    g * kk
  }
  hin <- NULL
  hinjac <- NULL
  if (!is.null(min_reach)) {
    S <- min_reach$shares[names(current), , drop = FALSE]
    floor_r <- min_reach$floor * colSums(current * S)
    hin <- function(m) floor_r - colSums(m * current * S)        # <= 0 when every region keeps its floor
    hinjac <- function(m) -t(current * S)
  }
  m <- split_budget(value, current, total, lower, upper, gr = grad, hin = hin, hinjac = hinjac, starts = start)
  list(m = m, value = value(m), value_current = value(rep(1, length(current))), k = kk)
}

# Spend multipliers m (lower <= m <= upper, sum(m * current) = total, hin(m)
# <= 0) that maximise value(m). The solver runs from the even split and from
# one start per channel tilted towards that channel (or from `starts` given);
# the best feasible result wins, the starts included. One start is not
# enough: on the rep 0 M3 response of the third pilot run SLSQP evaluated the
# optimum and still returned its start. `gr`: gradient of value (analytic).
split_budget <- function(value, current, total, lower, upper, solver = slsqp_solver, gr = NULL, hin = NULL,
                         hinjac = NULL, starts = NULL) {
  k <- length(current)
  feasible <- function(m) {
    all(m >= lower - 1e-9 & m <= upper + 1e-9) && abs(sum(m * current) / total - 1) < 1e-6 &&
      (is.null(hin) || all(hin(m) <= 1e-6 * total))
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
  if (is.null(starts)) {
    starts <- c(list(x0), lapply(seq_len(k), function(j) tilt(x0, j)))
  } else if (!is.list(starts)) {
    starts <- list(starts)
  }
  scale <- abs(value(starts[[1]])) + 1        # objective near -1 at the first start
  fn <- function(m) -value(m) / scale
  heq <- function(m) sum(m * current) / total - 1
  runs <- lapply(starts, function(s) {
    if (is.null(gr) && is.null(hin)) return(solver(s, fn, lower, upper, heq))
    solver(s, fn, lower, upper, heq, gr = if (is.null(gr)) NULL else function(m) -gr(m) / scale,
           heqjac = function(m) matrix(current / total, nrow = 1), hin = hin, hinjac = hinjac)
  })
  cand <- Filter(feasible, c(starts, runs))
  if (length(cand) == 0) stop("no feasible plan: the constraints leave no room for the total")
  vals <- vapply(cand, value, numeric(1))
  cand[[which.max(vals)]]
}

slsqp_solver <- function(x0, fn, lower, upper, heq, gr = NULL, heqjac = NULL, hin = NULL, hinjac = NULL) {
  out <- tryCatch(
    nloptr::slsqp(x0, fn, gr = gr, lower = lower, upper = upper, hin = hin, hinjac = hinjac, heq = heq,
                  heqjac = heqjac, control = list(xtol_rel = 1e-6, maxeval = 500), deprecatedBehavior = FALSE),
    error = function(e) NULL)
  if (is.null(out)) x0 else out$par
}

# The fit with n draws taken evenly, and an empty response cache.
thin_fit <- function(fit, n) {
  keep <- unique(round(seq(1, nrow(fit$draws), length.out = min(n, nrow(fit$draws)))))
  fit$draws <- fit$draws[keep, ]
  fit$cache <- new.env(parent = emptyenv())
  fit
}

# ---------------------------------------------------------------- fast response (ruling R69)
#
# mmm_response by draw is a sum over channels of beta x xbar x the media curve
# of the reference year at a multiplier, plus the base lift through brand
# queries. The shapes (decay, kappa, slope) are constant within each stacked
# shape set (ruling R19), so a channel's curve at a multiplier is one vector
# over UF-weeks per set, shared by the set's draws: the direct term is the
# draws' UF factors times that curve summed by UF, and the brand queries term
# a matrix product of the draws' gamma with the curves. The gradient follows
# from dh/dm = slope h (1 - h) / m. A prior-only channel (ruling R73) adds
# (m - 1) x its reference cost x its iROAS draw, with gradient reference cost
# x iROAS.

#' Response kernel of a fit (its draws as they are; thin first): per shape
#' set, the draws in it, each channel's curve offset (slope x (log adstock of
#' the reference year - log kappa)), slope and UF factors, and for brand
#' queries the base without media, b and gamma. `ref_total`: each channel's
#' reference spend, the model's channels then the prior-only ones (`all`);
#' `po_iroas`: the prior-only channels' iROAS draws (draws x channels).
response_kernel <- function(fit) {
  ref <- response_reference(fit)
  dr <- fit$draws
  meta <- fit$meta
  chans <- meta$channels
  po <- prior_only_channels(fit)
  n <- nrow(dr)
  U <- length(meta$ufs)
  key <- do.call(paste, lapply(seq_along(chans), function(c) {
    paste(dr[[sprintf("decay[%d]", c)]], dr[[sprintf("kappa[%d]", c)]], dr[[sprintf("slope[%d]", c)]])
  }))
  sets <- unname(split(seq_len(n), factor(key, levels = unique(key))))
  nw <- ncol(ref$channels[[1]]$log_a) / U
  med <- ref$med
  med_ch <- if (is.null(med)) character() else names(med$gamma)
  K <- list(n_draws = n, U = U, nw = nw, channels = chans, med_channels = med_ch, prior_only = po,
            all = c(chans, po),
            ref_total = c(vapply(chans, function(ch) ref$channels[[ch]]$total, numeric(1)),
                          vapply(po, function(ch) ref$prior_only[[ch]], numeric(1))),
            po_iroas = matrix(vapply(po, function(ch) prior_iroas(fit, ch), numeric(n)), nrow = n),
            uf_sum = kronecker(diag(U), matrix(1, nw, 1)))          # UF-weeks to UFs
  K$sets <- lapply(sets, function(idx) {
    i <- idx[1]
    ch <- lapply(seq_along(chans), function(c) {
      r <- ref$channels[[chans[c]]]
      list(z0 = r$slope[i] * (r$log_a[i, ] - r$log_kappa[i]), slope = r$slope[i],
           F = uf_factor(fit, c)[idx, , drop = FALSE])
    })
    names(ch) <- chans
    s <- list(idx = idx, ch = ch)
    if (length(med_ch)) {
      s$base_nm <- med$base_nm[idx, , drop = FALSE]
      s$b <- med$b[idx]
      s$gamma <- matrix(vapply(med_ch, function(m) med$gamma[[m]][idx], numeric(length(idx))), nrow = length(idx))
    }
    s
  })
  K
}

# Curves of one set at multipliers `mult` (named by channel): h (UF-weeks)
# and, with grad, dh/dm.
kernel_curves <- function(K, s, mult, grad = FALSE) {
  out <- lapply(K$channels, function(ch) {
    z0 <- s$ch[[ch]]$z0
    m <- mult[[ch]]
    if (m <= 0) return(list(h = numeric(length(z0)), dh = numeric(length(z0))))
    h <- stats::plogis(z0 + s$ch[[ch]]$slope * log(m))
    list(h = h, dh = if (grad) s$ch[[ch]]$slope * h * (1 - h) / m else NULL)
  })
  stats::setNames(out, K$channels)
}

#' Incremental sales by draw at multipliers `mult` of the reference year
#' (named by channel, every channel of K$all): mmm_response(fit, mult * ref_total).
kernel_value <- function(K, mult) {
  mult <- kernel_mult(K, mult)
  out <- numeric(K$n_draws)
  for (s in K$sets) {
    hs <- kernel_curves(K, s, mult)
    v <- numeric(length(s$idx))
    for (ch in K$channels) v <- v + as.vector(s$ch[[ch]]$F %*% crossprod(K$uf_sum, hs[[ch]]$h))
    if (length(K$med_channels)) {
      Hm <- do.call(rbind, lapply(K$med_channels, function(ch) hs[[ch]]$h))
      v <- v + rowSums(s$base_nm * expm1(s$b * (s$gamma %*% Hm)))
    }
    out[s$idx] <- v
  }
  for (j in seq_along(K$prior_only)) {
    ch <- K$prior_only[j]
    out <- out + (mult[[ch]] - 1) * K$ref_total[[ch]] * K$po_iroas[, j]
  }
  out
}

# The multipliers of every channel of a kernel, in K$all order.
kernel_mult <- function(K, mult) {
  chans <- if (is.null(K$all)) K$channels else K$all
  if (!all(chans %in% names(mult))) stop("multipliers needed for: ", paste(setdiff(chans, names(mult)), collapse = " "))
  mult[chans]
}

#' Gradient of kernel_value with respect to the multipliers: draws x channels.
kernel_grad <- function(K, mult) {
  mult <- kernel_mult(K, mult)
  G <- matrix(0, K$n_draws, length(mult), dimnames = list(NULL, names(mult)))
  for (s in K$sets) {
    hs <- kernel_curves(K, s, mult, grad = TRUE)
    for (ch in K$channels) G[s$idx, ch] <- as.vector(s$ch[[ch]]$F %*% crossprod(K$uf_sum, hs[[ch]]$dh))
    if (length(K$med_channels)) {
      Hm <- do.call(rbind, lapply(K$med_channels, function(ch) hs[[ch]]$h))
      A <- s$base_nm * exp(s$b * (s$gamma %*% Hm)) * s$b
      for (j in seq_along(K$med_channels)) {
        ch <- K$med_channels[j]
        G[s$idx, ch] <- G[s$idx, ch] + as.vector(A %*% hs[[ch]]$dh) * s$gamma[, j]
      }
    }
  }
  for (j in seq_along(K$prior_only)) G[, K$prior_only[j]] <- K$ref_total[[K$prior_only[j]]] * K$po_iroas[, j]
  G
}

# ---------------------------------------------------------------- O1, proposal, metrics

#' O1, the market rule: budget shares proportional to last-click ROAS
#' (`roas_lc`, named by channel; NA or negative counts as 0), each channel
#' clamped to its bounds (plan_box: max_change, tv_min, cap), the total
#' spread by water-filling: spend_c = clamp(lambda x roas_c), lambda set so
#' the plan spends `total`. If the channels with credit all reach their upper
#' bounds first, the rest goes to the channels without credit, in proportion
#' to their room.
rule_last_click <- function(roas_lc, current, total, max_change = 0.30, cap = NULL, tv_min = 0) {
  if (!all(names(current) %in% names(roas_lc))) stop("roas_lc needs a value for every channel of current")
  w <- roas_lc[names(current)]
  w[is.na(w) | w < 0] <- 0
  box <- plan_box(current, max_change, tv_min, cap)
  lo <- box$lower
  hi <- box$upper
  if (total < sum(lo) - 1e-6 || total > sum(hi) + 1e-6) stop("total is out of reach within the bounds")
  spend_at <- function(lam) pmin(pmax(lam * w, lo), hi)
  f <- function(lam) sum(spend_at(lam)) - total
  top <- 2 * max(hi / pmax(w, 1e-12))
  if (f(top) < 0) {
    s <- spend_at(top)
    free <- w == 0
    room <- hi[free] - s[free]
    s[free] <- s[free] + (total - sum(s)) * room / sum(room)
  } else if (f(0) >= 0) {
    s <- lo
  } else {
    lam <- stats::uniroot(f, c(0, top), tol = 1e-14 * top)$root
    s <- spend_at(lam)
    free <- s > lo + 1e-9 & s < hi - 1e-9
    if (any(free)) s[free] <- s[free] + (total - sum(s)) * s[free] / sum(s[free])
  }
  tibble::tibble(channel = names(current), spend = as.numeric(s))
}

#' A plan proposal (spec sections 4.5 and 6.5): the plan, its constraints and
#' assumptions, status "proposed" and no approval yet; written as JSON to
#' `path` when given. approve_plan() records who approved it and when.
plan_proposal <- function(plan, constraints, assumptions, path = NULL) {
  p <- list(plan = plan, constraints = constraints, assumptions = assumptions, status = "proposed",
            approved_by = NULL, approved_at = NULL,
            proposed_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S", tz = "UTC"))
  if (!is.null(path)) write_proposal(p, path)
  p
}

#' Approve the proposal at `path`: status "approved", the approver's name and
#' the time (UTC). A proposal approved already is not approved again.
approve_plan <- function(path, approver, at = Sys.time()) {
  if (!is.character(approver) || length(approver) != 1 || !nzchar(trimws(approver))) {
    stop("approve_plan needs the approver's name")
  }
  p <- jsonlite::read_json(path, simplifyVector = TRUE)
  if (!identical(p$status, "proposed")) stop("the proposal is ", p$status, ", not proposed: already approved")
  p$status <- "approved"
  p$approved_by <- approver
  p$approved_at <- format(at, "%Y-%m-%dT%H:%M:%S", tz = "UTC")
  write_proposal(p, path)
  invisible(p)
}

write_proposal <- function(p, path) {
  keys <- c("plan", "constraints", "assumptions", "status", "approved_by", "approved_at", "proposed_at")
  p <- p[c(intersect(keys, names(p)), setdiff(names(p), keys))]
  for (k in c("approved_by", "approved_at")) if (is.null(p[[k]])) p[k] <- list(NULL)
  txt <- jsonlite::toJSON(p, auto_unbox = TRUE, null = "null", na = "null", digits = NA, pretty = TRUE)
  writeLines(txt, path, useBytes = TRUE)
}

#' Budget metrics from the plans' truth (plan, incr_sales, spend_total, as
#' scripts/eval_plans.py writes it): regret in R$ and in % of the oracle's
#' incremental sales, and incremental margin over the current plan,
#' margin_rate x (incremental sales - the current plan's) - (realised spend -
#' the current plan's realised spend) (rulings R42, R71).
budget_metrics <- function(truth, oracle = "O5", current = "current", margin_rate = 0.25) {
  truth <- as.data.frame(truth)
  o <- truth$incr_sales[truth$plan == oracle]
  cur <- truth[truth$plan == current, ]
  if (length(o) != 1 || nrow(cur) != 1) stop("truth needs one row for the oracle and one for the current plan")
  tibble::tibble(plan = truth$plan, incr_sales = truth$incr_sales, spend_total = truth$spend_total,
                 regret = o - truth$incr_sales, regret_pct = 100 * (o - truth$incr_sales) / o,
                 incr_margin = margin_rate * (truth$incr_sales - cur$incr_sales) -
                   (truth$spend_total - cur$spend_total))
}
