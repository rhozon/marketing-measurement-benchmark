# Pilot gate (with its criteria as the study read them).
#
# Usage, after `python -X utf8 -m scripts.pilot_world --reps 20` in the repo root
# and `Rscript placebo_check.R`:
#   cd r && Rscript pilot.R [--bayes-reps N] [--root DIR] [--worlds DIR] [--sets K]
#                           [--parallel-chains N] [--run3 DIR]
#
# Fourth run, the last pilot run. As the third run,
# except that M6's iROAS priors apply to the model's iROAS over each
# experiment's own cells and weeks (the rep's treated UFs, channel off in the
# test weeks, lift counted in those cells, over the spend removed) and every
# Stan fit samples 2000 draws per chain (fit_mmm's defaults). The shape grid,
# its ranking (recomputed; it does not depend on the prior) and K are those of
# the third run, and the M4 timing is the third run's (--root must hold its
# m4_timing.rds, copied from $MIX_DATA/pilot/run3).
#
# Third run. The worlds, UF draws and truth are those of the
# second run (--worlds, by default $MIX_DATA/pilot/run2): the two
# geo tests (brand search off and social off, the same 6 UFs and 6 weeks) and
# the rule that draws their UFs for each rep are in scripts/pilot_world.py,
# and each rep's tests are read from pilot_truth.json. M1 (log-log), G3
# (synthetic control) and G4 (augmented synthetic control) are not refitted:
# their estimates are read from the second run's rep_NN/estimates.rds. Per
# rep, on the base world (no test), this run fits M3 (national Stan) and M6
# (hierarchical Stan with brand queries and PMC demand as controls and the
# iROAS priors G4 gives in both tests), each with fixed shapes: the shape grid
# is ranked on held-out weeks and the best K sets (--sets) are fitted and
# stacked (fit_mmm). It then splits the 2024 total across channels with the
# M3 and M6 posteriors and has scripts/eval_plans.py score both plans, the
# current split and the true optimum in the 2025 world. The Bayesian part runs
# on the first --bayes-reps reps. One M4 fit (hierarchical, no controls, 4
# chains) is timed for the time rule of spec 5.
#
# Each finished rep is saved to DIR/rep_NN/estimates.rds (--root, by default
# $MIX_DATA/pilot/run4), so a crash loses no rep, and its stacked M3 and M6
# fits to DIR/rep_NN/fits.rds. A Stan fit still running at FIT_TIME_LIMIT
# (60 minutes since the fourth run) is killed by fit_mmm's watchdog; that stops the
# run (stop rule of the plan) and is recorded in stop_rule.json, which
# pilot.json holds; a rerun with a smaller --bayes-reps scores what was
# finished. Writes ../results/pilot.json; the earlier runs stay in
# ../results/pilot_run1.json, ../results/pilot_run2.json and
# ../results/pilot_run3.json, the placebo check in ../results/pilot_placebo.json.

suppressPackageStartupMessages(pkgload::load_all("mixfit", quiet = TRUE))

args <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default) if (name %in% args) args[match(name, args) + 1] else default
bayes_reps <- as.integer(arg("--bayes-reps", NA_integer_))
n_sets <- as.integer(arg("--sets", N_SETS))
par_chains <- as.integer(arg("--parallel-chains", 4L))

mix_data <- Sys.getenv("MIX_DATA", file.path(Sys.getenv("USERPROFILE", Sys.getenv("HOME")), "data", "marketing-measurement"))
root <- arg("--root", file.path(mix_data, "pilot", "run4"))
run3 <- arg("--run3", file.path(mix_data, "pilot", "run3"))   # for the shape-ranking check
worlds <- arg("--worlds", file.path(mix_data, "pilot", "run2"))
dir.create(root, recursive = TRUE, showWarnings = FALSE)
repo <- normalizePath("..", winslash = "/")
python <- Sys.getenv("MIX_PYTHON", file.path(Sys.getenv("USERPROFILE", Sys.getenv("HOME")), "venvs", "mix312", "Scripts",
                                         "python.exe"))
design <- jsonlite::read_json(file.path(worlds, "design.json"), simplifyVector = TRUE)
truth <- jsonlite::read_json(file.path(worlds, "pilot_truth.json"), simplifyVector = FALSE)
n_reps <- length(design$seeds)
if (is.na(bayes_reps)) bayes_reps <- n_reps
window <- design$iroas_window
tests <- lapply(seq_len(nrow(design$tests)), function(i) as.list(design$tests[i, ]))
names(tests) <- vapply(tests, `[[`, "", "test_id")
# the tests of rep r (1-based): drawn UFs in the second run, the fixed design before
tests_of <- function(r) {
  ts <- truth$reps[[r]]$tests
  if (is.null(ts)) return(tests)
  stats::setNames(ts, vapply(ts, `[[`, "", "test_id"))
}
COVER_SHARE <- 0.9   # 18 of 20

say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")

cell_spend <- function(panel, test) {
  sum(panel[[paste0("spend_", test$channel)]][panel$uf %in% unlist(test$ufs) &
    panel$week >= as.Date(test$start) & panel$week <= as.Date(test$end)])
}

year_spend <- function(panel, year, channels) {
  rows <- format(panel$week, "%Y") == as.character(year)
  vapply(channels, function(ch) sum(panel[[paste0("spend_", ch)]][rows]), numeric(1))
}

# Platform-reported (last click) ROAS in the year: conversions the platform
# claims x average order value / spend. tv reports none.
last_click_roas <- function(panel, year, channels) {
  rows <- format(panel$week, "%Y") == as.character(year)
  aov <- sum(panel$sales[rows]) / sum(panel$orders[rows])
  vapply(channels, function(ch) {
    conv <- panel[[paste0("platform_conv_", ch)]]
    if (is.null(conv)) 0 else sum(conv[rows]) * aov / sum(panel[[paste0("spend_", ch)]][rows])
  }, numeric(1))
}

# Plans written to `dir`, scored in the world of `world` (a rep folder of --worlds).
eval_plans <- function(dir, plans, world) {
  plans_file <- file.path(dir, "plans.json")
  out_file <- file.path(dir, "plans_truth.json")
  jsonlite::write_json(list(world = file.path(world, "base"), year = 2025L, plans = plans),
                       plans_file, auto_unbox = TRUE, digits = NA, pretty = TRUE)
  processx::run(python, c("-X", "utf8", "-m", "scripts.eval_plans", "--world", file.path(world, "base"),
                          "--plans", plans_file, "--out", out_file), wd = repo)
  jsonlite::read_json(out_file, simplifyVector = TRUE)
}

plan_of <- function(name, spend) list(name = name, spend = as.list(spend))

# Stop rule of the brief: a single Stan fit over the limit stops the pilot.
# fit_mmm's watchdog kills a fit at the limit (error class mmm_timeout); the
# stop is recorded in stop_rule.json and the run ends. The limit is
# FIT_TIME_LIMIT, raised from 30 to 60 minutes with the 2000 draws of the fourth run.
FIT_LIMIT <- FIT_TIME_LIMIT
stop_file <- file.path(root, "stop_rule.json")
fit_or_stop <- function(expr, what, rep = NA) {
  tryCatch(expr, mmm_timeout = function(e) {
    jsonlite::write_json(list(fit = what, rep = rep, limit_seconds = FIT_LIMIT, note = conditionMessage(e)),
                         stop_file, auto_unbox = TRUE, pretty = TRUE)
    stop(sprintf("%s of rep %s killed at the %.0f minute limit: pilot stopped", what, rep, FIT_LIMIT / 60),
         call. = FALSE)
  })
}

# M1, G3 and G4 of a rep, with the rep's spend removed, test UFs and last
# click ROAS, as the second run computed them (not refitted).
CARRIED <- c("M1", "G3", "G4")
carried_from_run2 <- function(r) {
  prev <- readRDS(file.path(worlds, sprintf("rep_%02d", r - 1), "estimates.rds"))
  list(est = prev$est[prev$est$method %in% CARRIED, ], spend_removed = prev$spend_removed,
       test_ufs = prev$test_ufs, last_click = prev$last_click)
}

run_rep <- function(r) {
  world <- file.path(worlds, sprintf("rep_%02d", r - 1))
  dir <- file.path(root, sprintf("rep_%02d", r - 1))
  dir.create(dir, showWarnings = FALSE)
  done <- file.path(dir, "estimates.rds")
  bayes <- r <= bayes_reps
  if (file.exists(done)) {
    out <- readRDS(done)
    if (!bayes || isTRUE(out$bayes)) return(out)
  }
  tests <- tests_of(r)
  base <- read_panel(file.path(world, "base"))
  channels <- panel_channels(base)
  prev <- carried_from_run2(r)
  if (!identical(sort(prev$test_ufs), sort(unlist(tests[[1]]$ufs)))) stop("rep ", r - 1, ": UFs differ from run 2")
  spend_removed <- prev$spend_removed
  est <- list(prev$est)
  out <- list(rep = r - 1, bayes = bayes, spend_removed = spend_removed, test_ufs = prev$test_ufs,
              last_click = prev$last_click, carried = CARRIED)
  if (bayes) {
    m3 <- fit_or_stop(fit_mmm(base, mmm_spec(), seed = 1000 + r, n_sets = n_sets,
                              parallel_chains = par_chains), "M3", r - 1)
    g4 <- prev$est[prev$est$method == "G4", ]
    removed <- spend_removed[g4$test_id]
    # values as in the third run (G4's lift and interval over the spend
    # removed); since the fourth run each row also holds its experiment's cells,
    # so the prior applies to the model's iROAS over those UFs and weeks
    prior <- tibble::tibble(channel = g4$channel, mean = g4$value / removed,
                            sd = (g4$hi - g4$lo) / (2 * stats::qnorm(0.975)) / removed,
                            ufs = lapply(g4$test_id, function(id) unlist(tests[[id]]$ufs)),
                            start = vapply(g4$test_id, function(id) tests[[id]]$start, ""),
                            end = vapply(g4$test_id, function(id) tests[[id]]$end, ""))
    model_removed <- vapply(g4$test_id, function(id) cell_spend(base, tests[[id]]), numeric(1))
    if (any(abs(model_removed / removed - 1) > 1e-9)) stop("rep ", r - 1, ": spend removed differs from run 2")
    m6 <- fit_or_stop(fit_mmm(base, mmm_spec(hier = TRUE, controls = c("brand_queries", "pmc_demand"),
                                             roi_prior = prior), seed = 2000 + r, n_sets = n_sets,
                              parallel_chains = par_chains), "M6", r - 1)
    # the stacked fits, so plans and iROAS can be recomputed without refitting
    saveRDS(list(M3 = m3, M6 = m6), file.path(dir, "fits.rds"))
    est <- c(est, list(mmm_iroas(m3, base, window), mmm_iroas(m6, base, window)))
    current <- year_spend(base, design$current_year, channels)
    plan3 <- optimize_budget(m3, current, sum(current))
    plan6 <- optimize_budget(m6, current, sum(current))
    oracle <- jsonlite::read_json(file.path(world, "oracle.json"), simplifyVector = TRUE)$plans
    plans <- list(plan_of("current", current),
                  plan_of("M3", stats::setNames(plan3$spend, plan3$channel)),
                  plan_of("M6", stats::setNames(plan6$spend, plan6$channel)),
                  plan_of("oracle", unlist(oracle$spend[1, ])))
    out$prior <- prior
    m6c <- m6$draws
    # post_fit_window_iroas reads Stan's `iroas`, which for a channel in the brand queries equation
    # (social) is the direct part only; the total is in iroas_cell (its cells) and mmm_iroas
    out$prior_fit <- tibble::tibble(
      channel = prior$channel, prior_mean = prior$mean, prior_sd = prior$sd,
      post_cell_mean = vapply(prior$channel, function(ch) mean(m6c[[sprintf("iroas_cell[%d]", match(ch, m6$channels))]]), 0),
      post_cell_sd = vapply(prior$channel, function(ch) stats::sd(m6c[[sprintf("iroas_cell[%d]", match(ch, m6$channels))]]), 0),
      post_fit_window_iroas = vapply(prior$channel, function(ch) mean(m6c[[sprintf("iroas[%d]", match(ch, m6$channels))]]), 0))
    out$plans <- plans
    out$plan_truth <- eval_plans(dir, plans, world)
    out$diag <- rbind(cbind(method = "M3", m3$diag), cbind(method = "M6", m6$diag))
    out$stack <- rbind(cbind(method = "M3", m3$stack), cbind(method = "M6", m6$stack))
    out$ranking <- list(M3 = m3$ranking[, c("label", "heldout_rmse")], M6 = m6$ranking[, c("label", "heldout_rmse")],
                        cycles = c(M3 = attr(m3$ranking, "cycles"), M6 = attr(m6$ranking, "cycles")))
    # the ranking is recomputed; check that it picks the third run's sets
    old <- file.path(run3, sprintf("rep_%02d", r - 1), "estimates.rds")
    if (file.exists(old)) {
      st3 <- readRDS(old)$stack
      out$sets_as_run3 <- c(M3 = identical(st3$label[st3$method == "M3"], m3$stack$label),
                            M6 = identical(st3$label[st3$method == "M6"], m6$stack$label))
    }
  }
  out$est <- do.call(rbind, est)
  saveRDS(out, done)
  out
}

say("pilot gate:", n_reps, "reps,", bayes_reps, "with the Bayesian part,", n_sets, "shape sets per Stan model")
timing_file <- file.path(root, "m4_timing.rds")
# Fourth run: the M4 timing is the third run's (the time rule had
# already fired), so it is read, not refitted.
if (!file.exists(timing_file)) stop("copy the third run's m4_timing.rds to ", root)
m4_all <- readRDS(timing_file)
m4 <- m4_all$diag
say(sprintf("M4: %.0f s (%d fits, ranking %.0f s), worst rhat %.3f, worst ess %.0f, divergences %d",
            m4$seconds, m4$n_fits, m4$rank_seconds, m4$rhat_max, m4$ess_bulk_min, m4$n_divergent))

reps <- list()
for (r in seq_len(n_reps)) {
  reps[[r]] <- run_rep(r)
  say("rep", r - 1, "done")
}

# ---- scoring ------------------------------------------------------------

tr <- truth$reps
truth_iroas <- vapply(truth$iroas, function(t) t$value, numeric(1))
truth_iroas_mcse <- vapply(truth$iroas, function(t) t$mcse, numeric(1))
est <- do.call(rbind, lapply(reps, function(x) cbind(rep = x$rep, x$est)))
bayes_ids <- vapply(Filter(function(x) x$bayes, reps), `[[`, 0, "rep")

iroas_of <- function(method, channel) {
  e <- est[est$method == method & est$channel == channel & est$estimand == "E1", ]
  e[order(e$rep), ]
}

mean_mcse <- function(x) list(mean = mean(x), mcse = stats::sd(x) / sqrt(length(x)), n = length(x))

# Convergence rule, for every Stan fit (each of the K shape sets):
# rhat_max > 1.01, ESS bulk < 400 or divergences above 1% of the draws. A rep
# with any failed fit counts as failed. Failed fits stay in every
# metric here (the pilot has too few reps to drop any); counts are reported.
bayes_out <- Filter(function(x) x$bayes, reps)
diag_all <- do.call(rbind, lapply(bayes_out, function(x) cbind(rep = x$rep, x$diag)))
fits_all <- do.call(rbind, lapply(bayes_out, function(x) cbind(rep = x$rep, x$stack)))
fits_all$failed <- task12_failed(fits_all)
diag_all$failed <- vapply(seq_len(nrow(diag_all)), function(i) {
  any(fits_all$failed[fits_all$rep == diag_all$rep[i] & fits_all$method == diag_all$method[i]])
}, logical(1))
not_converged <- function(method) {
  f <- fits_all[fits_all$method == method, ]
  d <- diag_all[diag_all$method == method, ]
  list(n_reps = nrow(d), n_fits = nrow(f), n_fits_failed_convergence_rule = sum(f$failed),
       n_rhat_over_1.01 = sum(f$rhat_max > 1.01), n_ess_below_400 = sum(f$ess_bulk_min < 400),
       n_with_divergences = sum(f$n_divergent > 0),
       n_over_1pct_divergences = sum(f$n_divergent > 0.01 * f$n_draws),
       n_reps_failed = sum(d$failed), reps_failed = d$rep[d$failed],
       worst_rhat = max(f$rhat_max), worst_ess_bulk = min(f$ess_bulk_min), total_divergences = sum(f$n_divergent))
}

# 1. naive methods miss brand search
naive <- lapply(c("M1", "M3"), function(m) {
  e <- iroas_of(m, "search_brand")
  ratio <- mean(e$value) / truth_iroas[["search_brand"]]
  list(method = m, n_reps = nrow(e), truth = truth_iroas[["search_brand"]], truth_mcse = truth_iroas_mcse[["search_brand"]],
       mean_estimate = mean_mcse(e$value), ratio_to_truth = ratio,
       reps_missing_2x = sum(e$value / truth_iroas[["search_brand"]] >= 2 |
                               e$value / truth_iroas[["search_brand"]] <= 0.5),
       miss_2x = ratio >= 2 || ratio <= 0.5)
})
names(naive) <- c("M1", "M3")
lc <- do.call(rbind, lapply(reps, function(x) x$last_click))
lc_mean <- colMeans(lc)
lc_flip_reps <- sum(apply(lc, 1, function(v) names(which.max(v))) == "search_brand")
truth_last <- names(which.min(truth_iroas))
last_click <- list(mean_roas = as.list(lc_mean), top = names(which.max(lc_mean)),
                   truth_last = truth_last, reps_search_brand_on_top = lc_flip_reps,
                   flip = names(which.max(lc_mean)) == "search_brand" && truth_last == "search_brand")
crit1 <- (naive$M1$miss_2x && naive$M3$miss_2x) || last_click$flip

# 2 and 3. geo tests
geo_score <- function(test_id, method) {
  e <- est[est$method == method & est$test_id %in% test_id, ]
  e <- e[order(e$rep), ]
  lift <- vapply(e$rep, function(r) tr[[r + 1]]$geo_lift[[test_id]], numeric(1))
  err <- e$value - lift
  half <- (e$hi - e$lo) / 2
  list(method = method, n_reps = nrow(e), true_lift = mean_mcse(lift),
       covered = sum(e$lo <= lift & lift <= e$hi), mean_bias = mean_mcse(err),
       bias_over_lift = mean(err) / mean(lift), mean_half_width = mean(half),
       bias_over_half_width = mean(err) / mean(half), est = e, lift = lift)
}
so_id <- names(tests)[vapply(tests, function(t) t$channel == "social", TRUE)]
sb_id <- names(tests)[vapply(tests, function(t) t$channel == "search_brand", TRUE)]

social_geo <- lapply(c("G3", "G4"), function(m) {
  s <- geo_score(so_id, m)
  s$pass <- s$covered >= ceiling(COVER_SHARE * s$n_reps) && abs(s$bias_over_lift) < 0.20
  s
})
names(social_geo) <- c("G3", "G4")

m3_sb <- iroas_of("M3", "search_brand")
brand_geo <- lapply(c("G3", "G4"), function(m) {
  s <- geo_score(sb_id, m)
  b <- s$est[s$est$rep %in% m3_sb$rep, ]
  implied <- m3_sb$value[match(b$rep, m3_sb$rep)] *
    vapply(b$rep, function(r) reps[[r + 1]]$spend_removed[[sb_id]], numeric(1))
  s$m3_implied_lift <- mean(implied)
  s$excludes_m3_implied <- sum(implied < b$lo | implied > b$hi)
  s$n_reps_m3 <- nrow(b)
  s$pass <- s$covered >= ceiling(COVER_SHARE * s$n_reps) && abs(s$bias_over_half_width) < 0.20 &&
    s$excludes_m3_implied >= ceiling(COVER_SHARE * s$n_reps_m3)
  s
})
names(brand_geo) <- c("G3", "G4")

m6_err <- function(channel) {
  e6 <- iroas_of("M6", channel)
  e3 <- iroas_of("M3", channel)
  t <- truth_iroas[[channel]]
  stopifnot(identical(e6$rep, e3$rep))
  list(truth = t, truth_mcse = truth_iroas_mcse[[channel]], n_reps = nrow(e6), reps = e6$rep,
       M6_mean = mean_mcse(e6$value), M3_mean = mean_mcse(e3$value),
       M6_mean_abs_error = mean_mcse(abs(e6$value - t)), M3_mean_abs_error = mean_mcse(abs(e3$value - t)),
       M6_over_M3_abs_error = mean(abs(e6$value - t)) / mean(abs(e3$value - t)),
       M6_mean_abs_rel_error = mean(abs(e6$value - t)) / t,
       M6_rel_error_of_mean = (mean(e6$value) - t) / t,
       M6_covered = sum(e6$lo <= t & t <= e6$hi),
       M6_by_rep = e6$value, M3_by_rep = e3$value)
}
m6_social <- m6_err("social")
m6_brand <- m6_err("search_brand")

crit2 <- (social_geo$G3$pass || social_geo$G4$pass) && m6_social$M6_mean_abs_rel_error < 0.25
crit3 <- (brand_geo$G3$pass || brand_geo$G4$pass) &&
  m6_brand$M6_mean_abs_error$mean <= 0.25 * m6_brand$M3_mean_abs_error$mean

# 4. regret
regret <- do.call(rbind, lapply(Filter(function(x) x$bayes, reps), function(x) {
  pt <- x$plan_truth
  o <- pt$incr_sales[pt$plan == "oracle"]
  data.frame(rep = x$rep, plan = pt$plan, incr_sales = pt$incr_sales, spend_total = pt$spend_total,
             regret = o - pt$incr_sales, regret_pct = 100 * (o - pt$incr_sales) / o)
}))
regret_of <- function(p) {
  g <- regret[regret$plan == p, ]
  list(regret = mean_mcse(g$regret), regret_pct = mean(g$regret_pct),
       spend_total = mean(g$spend_total), incr_sales = mean(g$incr_sales))
}
regrets <- lapply(c("current", "M3", "M6", "oracle"), regret_of)
names(regrets) <- c("current", "M3", "M6", "oracle")
paired <- merge(regret[regret$plan == "M6", c("rep", "regret")], regret[regret$plan == "M3", c("rep", "regret")],
                by = "rep", suffixes = c("_M6", "_M3"))
regret_diff <- c(mean_mcse(paired$regret_M6 - paired$regret_M3),
                 list(reps_M6_lower = sum(paired$regret_M6 < paired$regret_M3 - 1),
                      reps_M3_lower = sum(paired$regret_M3 < paired$regret_M6 - 1),
                      reps_equal_within_1_real = sum(abs(paired$regret_M6 - paired$regret_M3) <= 1)))
crit4 <- regrets$M6$regret$mean < regrets$M3$regret$mean
# A fail of criterion 4 only because M6 and M3 choose the same
# allocation (every channel's spend within 0.5% in every rep) is a finding.
same_plan <- vapply(bayes_out, function(x) {
  s3 <- unlist(x$plans[[which(vapply(x$plans, `[[`, "", "name") == "M3")]]$spend)
  s6 <- unlist(x$plans[[which(vapply(x$plans, `[[`, "", "name") == "M6")]]$spend)
  max(abs(s6[names(s3)] / s3 - 1)) < 0.005
}, logical(1))
regret_diff$reps_same_allocation <- sum(same_plan)
crit4_tie_only <- !crit4 && all(same_plan)

drop_rows <- function(s) s[setdiff(names(s), c("est", "lift"))]
per_rep <- lapply(reps, function(x) {
  list(rep = x$rep, seed = design$seeds[x$rep + 1], test_ufs = x$test_ufs,
       spend_removed = as.list(x$spend_removed),
       estimates = x$est, prior = x$prior, prior_fit = x$prior_fit, plans = x$plans, plan_truth = x$plan_truth,
       shape_ranking_top = if (is.null(x$ranking)) NULL else
         list(M3 = utils::head(x$ranking$M3, 10), M6 = utils::head(x$ranking$M6, 10), cycles = as.list(x$ranking$cycles)))
})

result <- list(
  gate = "pilot, with its criteria as the study read them",
  run = paste("fourth run: M6 iROAS priors on each experiment's own cells and weeks, 2000 draws per chain;",
              "fixed shape grid ranked on held-out weeks, top sets stacked; worlds and draws of run 2"),
  reps = n_reps, bayes_reps = bayes_reps,
  design = design,
  truth = list(iroas = truth$iroas, geo_lift = truth$geo_lift),
  criteria = list(
    naive_methods_miss_brand_search = list(pass = crit1, M1 = naive$M1, M3 = naive$M3, last_click = last_click),
    social_off_test = list(pass = crit2, G3 = drop_rows(social_geo$G3), G4 = drop_rows(social_geo$G4),
                           M6_social_iroas = m6_social),
    brand_search_off_test = list(pass = crit3, G3 = drop_rows(brand_geo$G3), G4 = drop_rows(brand_geo$G4),
                                 M6_vs_M3_search_brand_iroas = m6_brand),
    regret_M6_below_M3 = list(pass = crit4, fails_only_by_same_allocation = crit4_tie_only,
                              plans = regrets, M6_minus_M3 = regret_diff)
  ),
  # the four criteria only; whether the fits converged is reported apart, in `convergence`
  gate_pass = crit1 && crit2 && crit3 && crit4 && !file.exists(stop_file),
  stop_rule = if (file.exists(stop_file)) jsonlite::read_json(stop_file) else NULL,
  convergence = list(M3 = not_converged("M3"), M6 = not_converged("M6"),
                     M4_timing = list(rhat_max = m4$rhat_max, ess_bulk_min = m4$ess_bulk_min,
                                      n_divergent = m4$n_divergent, n_fits = m4$n_fits,
                                      n_fits_failed = m4$n_fits_failed)),
  carried_from_run_2 = list(methods = CARRIED, file = "results/pilot_run2.json"),
  carried_from_run_3 = list(what = "M4 timing", file = "results/pilot_run3.json"),
  prior = list(estimand = paste("model iROAS over each experiment's cells and weeks: the rep's treated UFs,",
                                "channel off in the test weeks, lift counted in those cells, over the spend removed"),
               values = "G4 lift and 95% interval over the spend removed, as in run 3",
               by_rep = do.call(rbind, lapply(Filter(function(x) x$bayes, reps),
                                              function(x) cbind(rep = x$rep, x$prior_fit)))),
  shape_sets_as_run3 = do.call(rbind, lapply(Filter(function(x) x$bayes, reps), function(x) {
    if (is.null(x$sets_as_run3)) NULL else data.frame(rep = x$rep, M3 = x$sets_as_run3[["M3"]], M6 = x$sets_as_run3[["M6"]])
  })),
  other_files = list(run_1 = "results/pilot_run1.json", run_2 = "results/pilot_run2.json",
                     run_3 = "results/pilot_run3.json", placebo_check = "results/pilot_placebo.json"),
  shapes = list(grid = SHAPE_GRID, start = as.list(SHAPE_START), holdout_weeks = HOLDOUT_WEEKS,
                sets_fitted = n_sets, max_sets = MAX_SETS,
                search = "coordinate-wise over channels, 27 options each, until a cycle changes nothing (at most 4 cycles)",
                ranking_fit = "least squares of the model mean, errors relative to UF mean sales, media coefficients >= 0",
                weights = "stacking of leave one week out predictive densities (PSIS, loo package)"),
  sampler = list(chains = 4, parallel_chains = par_chains, threads_per_chain = formals(fit_mmm)$threads,
                 pathfinder_inits = TRUE,
                 stage_1 = list(warmup = formals(fit_mmm)$pre_warmup, metric = "diag_e", max_treedepth = 6),
                 stage_2 = list(warmup = formals(fit_mmm)$warmup, sampling = formals(fit_mmm)$sampling,
                                metric = sprintf("dense_e up to %d unconstrained parameters, diag_e above (M3 dense, M4 to M6 diagonal)",
                                                 DENSE_MAX_PARS),
                                adapt_delta = formals(fit_mmm)$adapt_delta,
                                max_treedepth = formals(fit_mmm)$max_treedepth),
                 watchdog_seconds = FIT_TIME_LIMIT),
  m4_timing = list(seconds = m4$seconds, rank_seconds = m4$rank_seconds, n_fits = m4$n_fits,
                   stan_seconds_max = m4$stan_seconds_max, chains = 4, threads_per_chain = formals(fit_mmm)$threads,
                   rhat_max = m4$rhat_max, ess_bulk_min = m4$ess_bulk_min, n_divergent = m4$n_divergent,
                   over_10_minutes = m4$seconds > 600, single_stan_fit_over_10_minutes = m4$stan_seconds_max > 600,
                   fits = m4_all$stack),
  stan_diagnostics = list(
    M3 = as.list(colMeans(diag_all[diag_all$method == "M3", c("rhat_max", "ess_bulk_min", "n_divergent", "seconds")])),
    M6 = as.list(colMeans(diag_all[diag_all$method == "M6", c("rhat_max", "ess_bulk_min", "n_divergent", "seconds")])),
    worst = list(rhat_max = max(fits_all$rhat_max), ess_bulk_min = min(fits_all$ess_bulk_min),
                 n_divergent_total = sum(fits_all$n_divergent)),
    by_rep = diag_all,
    by_fit = fits_all
  ),
  per_rep = per_rep
)
dir.create(file.path(repo, "results"), showWarnings = FALSE)
jsonlite::write_json(result, file.path(repo, "results", "pilot.json"), auto_unbox = TRUE,
                     digits = NA, pretty = TRUE, na = "null")
say("gate", if (result$gate_pass) "PASSES" else "FAILS", ": naive", crit1, "social", crit2,
    "brand", crit3, "regret", crit4, if (crit4_tie_only) "(same allocation)" else "",
    "; M6 fits failing the convergence rule:", result$convergence$M6$n_fits_failed_convergence_rule,
    if (file.exists(stop_file)) "; stop rule hit" else "")
