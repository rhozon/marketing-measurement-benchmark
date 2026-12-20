# Expected value of sample information of candidate geo tests (Ades et al.
# 2004), on an MMM posterior: which test would most improve next year's plan.

#' For each candidate test, the expected gain in next year's incremental
#' sales from re-optimizing the plan after seeing the test's result.
#'
#' `candidates`: list of tests (test_id, channel, ufs, start, end, scale,
#' applied), whose outcome in the model is mmm_cell_iroas on `panel` (ruling
#' R70: a switch-off on the same UFs and calendar weeks of the fit window's
#' last year). `null_sd`: the design's null SD of the test's iROAS, by
#' channel. With `n_draws` draws taken evenly (theta_d, the model's cell
#' iROAS, by draw) and the plan m* that maximises the posterior mean:
#'   1. draw `n_outcomes` results y = theta_j + null_sd x e, j a draw at random
#'      and e standard normal (stream evsi_<test_id> of `seed`);
#'   2. weight the draws by the normal likelihood of y (reweight);
#'   3. re-optimize the plan under the weighted posterior, from m*;
#'   4. the gain is the weighted posterior mean at the new plan minus at m*
#'      (never negative: m* is kept when the new plan is not better).
#' EVSI is the mean gain. Weights equal to within 1e-12 (a degenerate
#' posterior, or a test that cannot move it) give a gain of exactly 0.
#' Returns tibble(channel, test_id, evsi, evsi_se, null_sd, theta_mean,
#' theta_sd, ess_mean, ess_min, share_moved, n_outcomes, value_star, note) in R$
#' of incremental sales; a test whose cells hold less than MIN_SPEND of the
#' channel is NA with the note "spend too small" (mmm_cell_iroas). For a
#' prior-only channel (ruling R73) theta is its prior iROAS draw (its
#' response is linear), and the re-optimized plan moves its budget through
#' the linear term of the response.
evsi <- function(fit, candidates, null_sd, n_outcomes = 200, panel, current, total, max_change = 0.30,
                 tv_min = 0, cap = NULL, k = NULL, min_reach = NULL, n_draws = 400, seed = 1) {
  sub <- thin_fit(fit, n_draws)
  current <- plan_current(sub, current)
  box <- plan_box(current, max_change, tv_min, cap)
  lower <- box$lower / current
  upper <- box$upper / current
  K <- response_kernel(sub)
  star <- optimize_kernel(K, current, total, lower, upper, k = k, min_reach = min_reach)
  kk <- star$k
  r_star <- kernel_value(K, star$m * kk)
  n <- K$n_draws
  rows <- lapply(candidates, function(test) {
    sd <- null_sd[[test$channel]]
    theta <- mmm_cell_iroas(sub, panel, test)
    if (any(!is.finite(theta))) {
      return(tibble::tibble(channel = test$channel, test_id = test$test_id, evsi = NA_real_, evsi_se = NA_real_,
                            null_sd = sd, theta_mean = NA_real_, theta_sd = NA_real_, ess_mean = NA_real_,
                            ess_min = NA_real_, share_moved = NA_real_, n_outcomes = n_outcomes,
                            value_star = mean(r_star), note = "spend too small"))
    }
    draws <- with_seed(stream_seed(seed, paste0("evsi_", test$test_id)), {
      j <- sample.int(n, n_outcomes, replace = TRUE)
      theta[j] + sd * stats::rnorm(n_outcomes)
    })
    gain <- numeric(n_outcomes)
    eff <- numeric(n_outcomes)
    moved <- logical(n_outcomes)
    for (i in seq_len(n_outcomes)) {
      w <- reweight(theta, draws[i], sd)
      eff[i] <- ess(w)
      if (max(abs(w - 1 / n)) < 1e-12) next
      o <- optimize_kernel(K, current, total, lower, upper, k = k, weights = w, min_reach = min_reach,
                           start = star$m)
      gain[i] <- max(0, sum(w * kernel_value(K, o$m * kk)) - sum(w * r_star))
      moved[i] <- gain[i] > 0
    }
    tibble::tibble(channel = test$channel, test_id = test$test_id, evsi = mean(gain),
                   evsi_se = stats::sd(gain) / sqrt(n_outcomes), null_sd = sd, theta_mean = mean(theta),
                   theta_sd = stats::sd(theta), ess_mean = mean(eff), ess_min = min(eff),
                   share_moved = mean(moved), n_outcomes = n_outcomes, value_star = mean(r_star),
                   note = if (is.null(attr(theta, "note"))) NA_character_ else attr(theta, "note"))
  })
  do.call(rbind, rows)
}

#' The update of a check-in test (ruling R68): the fit's draws (`n_draws`
#' taken evenly, as evsi takes them) reweighted by the normal likelihood of the
#' observed iROAS `y` with SD `sd`, the test's outcome in the model being
#' mmm_cell_iroas on `test` (its analogue cells, as in evsi); the effective
#' sample size of the weights, flagged below `ess_flag`; and the plan
#' re-optimized under the weighted posterior from `plan_star`, the plan that
#' maximises the unweighted posterior mean. No refit. Returns plan and
#' plan_star (tibbles channel, spend in plan units), ess, flag, the prior and
#' reweighted mean and SD of the model's cell iROAS, and gain_model, the
#' weighted posterior mean at the new plan minus at plan_star (R$). Cells
#' holding less than MIN_SPEND of the channel are an error ("spend too
#' small"); a prior-only channel (ruling R73) is updated through its prior
#' draws.
checkin_update <- function(fit, test, y, sd, panel, current, total, max_change = 0.30, tv_min = 0, cap = NULL,
                           k = NULL, min_reach = NULL, n_draws = 400, ess_flag = 50) {
  sub <- thin_fit(fit, n_draws)
  current <- plan_current(sub, current)
  box <- plan_box(current, max_change, tv_min, cap)
  lower <- box$lower / current
  upper <- box$upper / current
  K <- response_kernel(sub)
  star <- optimize_kernel(K, current, total, lower, upper, k = k, min_reach = min_reach)
  theta <- mmm_cell_iroas(sub, panel, test)
  if (any(!is.finite(theta))) stop("spend too small: the check-in test's cells hold less than R$ ", MIN_SPEND, " of ",
                                   test$channel)
  w <- reweight(theta, y, sd)
  o <- optimize_kernel(K, current, total, lower, upper, k = k, weights = w, min_reach = min_reach,
                       start = star$m)
  kk <- star$k
  post_mean <- sum(w * theta)
  as_plan <- function(m) tibble::tibble(channel = names(current), spend = as.numeric(m * current))
  list(plan = as_plan(o$m), plan_star = as_plan(star$m), ess = ess(w), flag = ess(w) < ess_flag,
       theta_mean = mean(theta), theta_sd = stats::sd(theta), post_mean = post_mean,
       post_sd = sqrt(sum(w * (theta - post_mean)^2)),
       gain_model = sum(w * kernel_value(K, o$m * kk)) - sum(w * kernel_value(K, star$m * kk)))
}

# `current` in the order of the fit's plan channels (the model's, then the
# prior-only ones), every one of them with a positive spend.
plan_current <- function(fit, current) {
  current <- current[plan_channels(fit)]
  if (anyNA(current) || any(current <= 0)) stop("current needs a positive spend for every channel of the fit")
  current
}

#' Normalised weights of draws whose outcome is `theta`, given a result `y`
#' with normal error of SD `sd` (the update EVSI assumes; ruling R68).
reweight <- function(theta, y, sd) {
  lw <- stats::dnorm(y, theta, sd, log = TRUE)
  w <- exp(lw - max(lw))
  w / sum(w)
}

#' Effective sample size of normalised weights, 1 / sum(w^2).
ess <- function(w) 1 / sum(w^2)

#' A fit whose draws are resampled by `weights` (normalised, one per draw of
#' `fit`), `n` draws with replacement under `seed`: the reweighted posterior
#' as an ordinary fit, for estimates other than the plan.
reweighted_fit <- function(fit, weights, n = length(weights), seed = 1) {
  idx <- with_seed(seed, sample.int(nrow(fit$draws), n, replace = TRUE, prob = weights))
  fit$draws <- fit$draws[sort(idx), ]
  fit$cache <- new.env(parent = emptyenv())
  fit
}

#' Candidate tests of ruling R70: one switch-off per channel, `n_treat` UFs
#' for `weeks` weeks from `start` (2025-01-06), drawn under the design rule
#' (`rule`, as geo_rule returns it; geo_draw from the stream
#' evsi_<channel> of `seed`), the UFs whose shocks overlap the test left out
#' (shock_exclusions) and tv's neighbours in the buffer (rule$adjacency).
#' `analogue_shift` days move the model's cells back to the same calendar
#' weeks of the fit window (364 days: the same Mondays a year earlier).
evsi_candidates <- function(channels, rule, start = as.Date("2025-01-06"), weeks = 8L, n_treat = 10L,
                            seed = DESIGN_SEED, adjacency = NULL, analogue_shift = 364) {
  start <- as.Date(start)
  lapply(channels, function(ch) {
    r <- rule_excluding(rule, shock_exclusions(start, weeks))
    r$adjacency <- if (ch == "tv") adjacency else NULL
    d <- geo_draw(r, n_treat, seed, paste0("evsi_", ch))
    end <- start + 7 * (weeks - 1)
    list(test_id = paste0("V_", ch), channel = ch, ufs = d$treat, controls = d$control, buffer = d$buffer,
         exclude = r$exclude, exclude_donors = sort(union(r$exclude, d$buffer)), n_treat = n_treat,
         weeks = weeks, start = start, end = end, scale = 0, applied = FALSE,
         analogue_start = start - analogue_shift, analogue_end = end - analogue_shift)
  })
}

#' The candidate as the model sees it: the same UFs on the analogue weeks.
analogue_test <- function(cand) {
  t <- cand
  t$start <- cand$analogue_start
  t$end <- cand$analogue_end
  t
}
