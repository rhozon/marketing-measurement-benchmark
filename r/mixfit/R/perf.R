# Monte Carlo performance (Task 12, spec section 5, ADEMP).
#
# perf() scores each method over the reps of a scenario after Morris, White and
# Crowther (2019, Statistics in Medicine 38(11): 2074-2102): bias, RMSE,
# coverage and width of the 95% interval, the Monte Carlo standard errors of
# bias and coverage, and the reps that gave a usable estimate (n_ok) or not
# (n_failed). Each rep is scored against its own truth (truth by intervention
# with common random numbers on that rep's seed), joined by key: a duplicate or
# missing truth key is an error, never a silent first match (carries 3).
#
# Failed fits (Review Focus 3) are kept: a rep whose fit failed, or whose fit
# ran but broke the Task 12 rule in any of its stacked fits (ruling R19,
# fit_failed), stays in the table with its diagnostics (fit_diagnostics, Pareto
# k counts included, carries 9) and is counted in n_failed, never in bias or
# coverage.
#
# The rest moved here from r/_targets.R so the Monte Carlo and the world-v1
# pipeline share one tested copy (carries 3): load_tests, fit_estimates,
# score_estimates, geo_priors.

#' Monte Carlo performance of each method, estimand and channel.
#'
#' `est`: one row per method and key `by` (default rep, estimand, channel),
#' with value, lo, hi (95% interval, NA when the method gives none) and
#' `failed` (TRUE when the rep's fit failed or broke the failure rule).
#' `truth`: one row per key `by` with column `truth`.
#'
#' A rep is ok when it did not fail, its value is finite and its truth is
#' finite. n_failed counts reps whose fit failed, and reps with no estimate
#' (NA value, e.g. spend too small) where the truth exists; a rep whose truth
#' is NA as well (spend too small in the world too) is neither ok nor failed.
#' Over the ok reps, with error = value - truth: bias = mean error, rmse =
#' sqrt(mean error^2), mcse_bias = sd(error) / sqrt(n_ok); over the ok reps
#' with a finite interval: coverage = share with lo <= truth <= hi, width =
#' mean(hi - lo), mcse_coverage = sqrt(coverage (1 - coverage) / n). Metrics
#' without reps are NA, and so are both MCSEs on fewer than 2 reps (ruling R93:
#' one rep's coverage is 0 or 1, and its formula MCSE of 0 would mean nothing). Returns tibble(method, estimand, channel, bias, rmse,
#' coverage, width, mcse_bias, mcse_coverage, n_ok, n_failed), one row per
#' method, estimand and channel in order of first appearance.
perf <- function(est, truth, by = c("rep", "estimand", "channel")) {
  need <- c("method", by, "value", "lo", "hi", "failed")
  miss <- setdiff(need, names(est))
  if (length(miss)) stop("perf needs the estimate columns ", paste(miss, collapse = ", "))
  if (!"truth" %in% names(truth)) stop("perf needs the truth column `truth`")
  dup <- duplicated(key_of(est, c("method", by)))
  if (any(dup)) stop("duplicate estimate for ", gsub("\r", " | ", key_of(est, c("method", by))[which(dup)[1]]))
  m <- match_truth(est, truth, by)
  failed <- as.logical(m$failed)
  if (anyNA(failed)) stop("`failed` must be TRUE or FALSE in every row")
  scorable <- is.finite(m$truth)
  ok <- scorable & !failed & is.finite(m$value)
  bad <- failed | (scorable & !is.finite(m$value))
  group <- key_of(m, c("method", "estimand", "channel"))
  rows <- lapply(unique(group), function(g) {
    i <- group == g
    k <- i & ok
    e <- m$value[k] - m$truth[k]
    n <- sum(k)
    iv <- k & is.finite(m$lo) & is.finite(m$hi)
    ni <- sum(iv)
    cover <- if (ni > 0) mean(m$lo[iv] <= m$truth[iv] & m$truth[iv] <= m$hi[iv]) else NA_real_
    first <- which(i)[1]
    tibble::tibble(method = m$method[first], estimand = m$estimand[first], channel = m$channel[first],
                   bias = if (n > 0) mean(e) else NA_real_,
                   rmse = if (n > 0) sqrt(mean(e^2)) else NA_real_,
                   coverage = cover,
                   width = if (ni > 0) mean(m$hi[iv] - m$lo[iv]) else NA_real_,
                   mcse_bias = if (n > 1) stats::sd(e) / sqrt(n) else NA_real_,
                   mcse_coverage = if (ni > 1) sqrt(cover * (1 - cover) / ni) else NA_real_,
                   n_ok = as.integer(n), n_failed = as.integer(sum(i & bad)))
  })
  if (!length(rows)) {
    return(tibble::tibble(method = character(), estimand = character(), channel = character(), bias = numeric(),
                          rmse = numeric(), coverage = numeric(), width = numeric(), mcse_bias = numeric(),
                          mcse_coverage = numeric(), n_ok = integer(), n_failed = integer()))
  }
  do.call(rbind, rows)
}

# One string per row from the columns `by` (NA reads "NA").
key_of <- function(d, by) {
  d <- as.data.frame(d)
  if (!length(by)) return(rep("", nrow(d)))
  do.call(paste, c(lapply(d[by], as.character), sep = "\r"))
}

# Row of `truth` for each row of `est` by the columns `by`; a duplicate truth
# key is an error (match() would take the first row without a word). NA where
# est has a key the truth lacks.
keyed_index <- function(est, truth, by, what = "truth") {
  tk <- key_of(truth, by)
  d <- anyDuplicated(tk)
  if (d) stop(sprintf("duplicate truth key in %s: %s", what, gsub("\r", " | ", tk[d])))
  match(key_of(est, by), tk)
}

#' `est` with the column `truth` of the row of `truth` sharing its key `by`.
#' A duplicate truth key or an estimate without truth is an error.
match_truth <- function(est, truth, by) {
  i <- keyed_index(est, truth, by)
  if (anyNA(i)) {
    miss <- unique(key_of(est, by)[is.na(i)])
    stop("no truth for ", length(miss), " key(s), first: ", gsub("\r", " | ", miss[1]))
  }
  est$truth <- truth$truth[i]
  est
}

#' TRUE when a fit counts as failed in the Monte Carlo: an `mmm_failed` fit
#' (error or time limit), or a Stan fit any of whose stacked fits breaks the
#' Task 12 rule (task12_failed: divergences above 1% of draws, rhat above
#' 1.01 or bulk ESS below 400; ruling R19). Fits that are not Stan (M1, M2)
#' have no such rule.
fit_failed <- function(fit) {
  if (inherits(fit, "mmm_failed")) return(TRUE)
  if (!identical(fit$type, "stan")) return(FALSE)
  st <- fit$stack
  failed <- if (!is.null(st$failed)) st$failed else task12_failed(st)
  any(is.na(failed) | failed) || isTRUE(fit$diag$n_fits_failed > 0)
}

#' Diagnostics of a fit for the rep record, one row per stacked fit: set,
#' label, weight, rhat_max, ess_bulk_min, n_divergent, n_draws,
#' n_max_treedepth, pareto_k_over_0.7 (LOO Pareto k above 0.7, carries 9),
#' seconds, failed and error. A failed fit is one row with its error.
fit_diagnostics <- function(fit) {
  cols <- c("set", "label", "weight", "rhat_max", "ess_bulk_min", "n_divergent", "n_draws", "n_max_treedepth",
            "pareto_k_over_0.7", "seconds", "failed")
  if (inherits(fit, "mmm_failed")) {
    return(tibble::tibble(set = NA_integer_, label = NA_character_, weight = NA_real_, rhat_max = NA_real_,
                          ess_bulk_min = NA_real_, n_divergent = NA_integer_, n_draws = NA_integer_,
                          n_max_treedepth = NA_integer_, pareto_k_over_0.7 = NA_integer_,
                          seconds = fit$diag$seconds, failed = TRUE, error = fit$error))
  }
  st <- tibble::as_tibble(fit$stack)
  if (is.null(st$failed)) st$failed <- task12_failed(st)
  for (cl in setdiff(cols, names(st))) st[[cl]] <- NA
  st <- st[cols]
  st$error <- NA_character_
  st
}

#' Which part of the failure rule each stacked fit breaks, and by how much
#' (ruling R85, for the flagged table): rhat_over = rhat_max - 1.01, ess_under
#' = 400 - ess_bulk_min, divergent_over = n_divergent / n_draws - 0.01, each
#' positive when that part is broken (task12_failed). criterion names the broken
#' parts ("rhat", "bulk ESS", "divergences"), "error: <message>" for a fit that
#' errored or ran out of time, and "" for a set that passes. `diag` as
#' fit_diagnostics gives it.
fail_criteria <- function(diag) {
  rhat_over <- diag$rhat_max - 1.01
  ess_under <- 400 - diag$ess_bulk_min
  divergent_over <- diag$n_divergent / diag$n_draws - 0.01
  err <- if (is.null(diag$error)) rep(NA_character_, nrow(diag)) else diag$error
  criterion <- vapply(seq_len(nrow(diag)), function(i) {
    if (!is.na(err[i])) return(paste("error:", err[i]))
    parts <- c("rhat", "bulk ESS", "divergences")[c(rhat_over[i] > 0, ess_under[i] > 0, divergent_over[i] > 0) %in% TRUE]
    paste(parts, collapse = ", ")
  }, "")
  tibble::tibble(set = diag$set, criterion = criterion, rhat_over = rhat_over, ess_under = ess_under,
                 divergent_over = divergent_over)
}

#' Attribution credit as shares of each rep's and method's total (ruling R56:
#' scored against E5's shares of incremental purchases), estimand "E5_share".
#' Rows are grouped by every column but the estimate fields; NA credit counts
#' as 0, as in attr_score; a total of 0 gives NA shares. lo and hi are NA: a
#' bootstrap interval of credit is not an interval of E5, so no coverage.
credit_shares <- function(est) {
  keys <- setdiff(names(est), c("estimand", "channel", "test_id", "value", "lo", "hi", "note"))
  grp <- if (length(keys)) interaction(est[keys], drop = TRUE, lex.order = TRUE) else factor(rep(1, nrow(est)))
  out <- lapply(split(est, grp), function(g) {
    credit <- g$value
    credit[is.na(credit)] <- 0
    total <- sum(credit)
    g$value <- if (total > 0) credit / total else NA_real_
    g$estimand <- "E5_share"
    g$lo <- NA_real_
    g$hi <- NA_real_
    g$note <- "credit share of the method's total; its bootstrap interval is not an interval of E5's share"
    g
  })
  do.call(rbind, unname(out))
}

# ---------------------------------------------------------------- moved from r/_targets.R

#' The geo tests of a design yaml (configs/experiments.yaml or a Monte Carlo
#' rep's design.yaml), named by test_id, each with its pre-test mask
#' (geo_pre_mask, `washout` weeks, ruling R65) and applied = TRUE.
load_tests <- function(path, washout = 4) {
  tests <- yaml::read_yaml(path)$tests
  names(tests) <- vapply(tests, `[[`, "", "test_id")
  masks <- lapply(names(tests), function(id) geo_pre_mask(tests, id, washout))
  for (i in seq_along(tests)) {
    tests[[i]]$pre_mask <- masks[[i]]
    tests[[i]]$applied <- TRUE
  }
  tests
}

#' Estimates of one MMM fit in the estimate schema with its data `arm`: E1
#' over `window`, E2, and for hierarchical fits the model's iROAS over each
#' test's cells (E4 analogue, ruling R67: lift between the test's arms over
#' the observed spend changed). Cells under MIN_SPEND are NA with the note
#' "spend too small". A failed fit gives NA rows for every estimand with the
#' note "fit failed: ...", E4 included when its spec was hierarchical, so a
#' failed rep is counted, never dropped (Review Focus 3).
fit_estimates <- function(fit, panel, arm, tests, window = c("2024-01-01", "2024-12-30")) {
  rows <- list(mmm_iroas(fit, panel, window), mmm_mroas(fit, panel))
  na_e4 <- function(t, note) {
    tibble::tibble(method = fit$method, estimand = "E4", channel = t$channel, test_id = t$test_id,
                   value = NA_real_, lo = NA_real_, hi = NA_real_, note = note)
  }
  if (inherits(fit, "mmm_failed") && isTRUE(fit$spec$hier)) {
    rows <- c(rows, lapply(tests, na_e4, note = paste("fit failed:", fit$error)))
  } else if (identical(fit$type, "stan") && isTRUE(fit$meta$hier)) {
    rows <- c(rows, lapply(tests, function(t) {
      v <- mmm_cell_iroas(fit, panel, t)
      note <- attr(v, "note")
      if (all(is.na(v))) return(na_e4(t, note))      # cells under MIN_SPEND: "spend too small"
      q <- stats::quantile(v, c(0.025, 0.975), names = FALSE)
      tibble::tibble(method = fit$method, estimand = "E4", channel = t$channel, test_id = t$test_id,
                     value = mean(v), lo = q[1], hi = q[2],
                     note = if (is.null(note)) {
                       "model iROAS over the test's cells: lift between its arms over the observed spend changed (R67)"
                     } else note)
    }))
  }
  out <- do.call(rbind, rows)
  out$test_id <- as.character(out$test_id)
  out$arm <- arm
  out
}

#' Scores of the world-v1 estimates against the truth tables (`truth`: list
#' E1 to E7 of truth records): E1 at both horizons (short13, total), E2, E4
#' (iROAS by test_id) and E3 from the response curves (multipliers above 0).
#' Truth rows are found by key; a duplicate truth key is an error (carries 3).
#' An estimate whose key the truth lacks gets truth NA.
score_estimates <- function(est, curves, truth) {
  t1 <- truth$E1[truth$E1$quantity == "iroas", c("channel", "horizon", "value")]
  t2 <- truth$E2[truth$E2$quantity == "mroas", c("channel", "value")]
  t4 <- truth$E4[truth$E4$quantity == "iroas", c("test_id", "value")]
  at <- function(e, t, by, what) t$value[keyed_index(e, t, by, what)]
  sc <- function(e, truth_value, horizon) {
    tibble::tibble(method = e$method, arm = e$arm, estimand = e$estimand, channel = e$channel, test_id = e$test_id,
                   horizon = horizon, value = e$value, lo = e$lo, hi = e$hi, truth = truth_value,
                   error = e$value - truth_value, rel_error = (e$value - truth_value) / abs(truth_value),
                   covered = truth_value >= e$lo & truth_value <= e$hi)
  }
  e1 <- est[est$estimand == "E1", ]
  e2 <- est[est$estimand == "E2", ]
  e4 <- est[est$estimand == "E4", ]
  h1 <- function(h) at(transform(as.data.frame(e1), horizon = rep(h, nrow(e1))), t1, c("channel", "horizon"), "E1")
  rows <- list(
    sc(e1, h1("short13"), "short13"),
    sc(e1, h1("total"), "total"),
    sc(e2, at(e2, t2, "channel", "E2"), "2024"),
    sc(e4, at(e4, t4, "test_id", "E4"), "test cells"))
  t3 <- truth$E3[truth$E3$quantity == "incr_sales", c("channel", "mult", "value")]
  t3$mult <- round(t3$mult, 6)
  cv <- curves[curves$mult > 0, ]
  tv <- at(transform(as.data.frame(cv), mult = round(cv$mult, 6)), t3, c("channel", "mult"), "E3")
  rows <- c(rows, list(tibble::tibble(method = cv$method, arm = cv$arm, estimand = "E3", channel = cv$channel,
                                      test_id = sprintf("mult %.1f", cv$mult), horizon = "2024", value = cv$mean,
                                      lo = cv$lo, hi = cv$hi, truth = tv, error = cv$mean - tv,
                                      rel_error = (cv$mean - tv) / abs(tv), covered = tv >= cv$lo & tv <= cv$hi)))
  do.call(rbind, rows)
}

#' M6's experiment priors (Task 11 carries, rulings R64, R65, R67) from geo
#' estimates `est` (rows of every method and setting, as results/geo
#' estimates.json or a Monte Carlo rep's G4 rows): G4 masked (a test with no
#' earlier test: "none"), with the design's buffer ("with", or "none"); mean =
#' lift / observed spend changed, sd = interval half-width / 1.96 / spend
#' changed; each prior on the lift between the test's arms in its cells.
#' `tests` as load_tests gives them; `spend`: test_id, uf, week,
#' spend_channel (marts.experiments). The observed spend changed must match
#' the estimates' spend_changed.
geo_priors <- function(est, tests, spend) {
  g4 <- est[est$method == "G4" & est$pre_mask %in% c("masked", "none") & est$buffer %in% c("with", "none"), ]
  if (!setequal(g4$test_id, names(tests)) || anyDuplicated(g4$test_id)) stop("one G4 main row per test expected")
  g4 <- g4[match(names(tests), g4$test_id), ]
  sc <- vapply(names(tests), function(id) geo_spend_changed(spend[spend$test_id == id, ], tests[[id]]), numeric(1))
  if (any(abs(sc / g4$spend_changed - 1) > 1e-6)) stop("observed spend changed differs from the geo estimates' spend_changed")
  tibble::tibble(channel = g4$channel, mean = g4$value / g4$spend_changed,
                 sd = (g4$hi - g4$lo) / (2 * stats::qnorm(0.975)) / g4$spend_changed,
                 ufs = lapply(tests, function(t) unlist(t$ufs)),
                 start = vapply(tests, function(t) as.character(t$start), ""),
                 end = vapply(tests, function(t) as.character(t$end), ""),
                 scale = vapply(tests, function(t) as.numeric(t$scale), numeric(1)), applied = TRUE,
                 controls = lapply(tests, function(t) unlist(t$controls)),
                 pre_mask = lapply(tests, `[[`, "pre_mask"), test_id = names(tests),
                 spend_changed = g4$spend_changed)
}

#' Metadata of one scenario's Monte Carlo results file, built from what was
#' scored (ruling R93). `est`: the scored estimate rows (columns rep and
#' method); `fast`, `bayes` and `geo`: the method sets; `bayes_planned`: the
#' scenario is one of the spec's Bayesian scenarios (a, b, e and f); `no_geo`:
#' the note of a scenario without geo tests, NULL otherwise. Returns
#' list(methods = list(fast, bayes) scored, bayes_reps = reps with a Bayesian
#' estimate, notes) with the notes that apply to the scenario.
mc_meta <- function(est, fast, bayes, bayes_planned, no_geo = NULL, geo = c("G1", "G3", "G4")) {
  scored <- unique(est$method)
  m_bayes <- intersect(bayes, scored)
  notes <- c(
    no_geo,
    if (bayes_planned && !length(m_bayes)) {
      "no Bayesian rep ran on this scenario: the 12 h clock ran out first (ruling R84)"
    },
    if (!bayes_planned) "no Bayesian MMM on this scenario: the spec's time rule runs it on scenarios a, b, e and f only",
    if (any(geo %in% scored)) {
      paste("E4_iroas of the geo methods divides the lift by the observed spend changed (R64); the truth divides",
            "the true lift by the true spend changed, so T3's switch-off carries the 18 to 22% gap of Task 10's carries")
    })
  list(methods = list(fast = intersect(fast, scored), bayes = m_bayes),
       bayes_reps = length(unique(est$rep[est$method %in% bayes])), notes = notes)
}

#' Puts a label in column `note` of the rows of `p` whose method is named in
#' `labels` (list method = text); other rows get NA (ruling R93: M4's
#' "indicative" label sits on its own rows).
mc_label <- function(p, labels) {
  p$note <- NA_character_
  for (m in names(labels)) p$note[p$method == m] <- labels[[m]]
  p
}
