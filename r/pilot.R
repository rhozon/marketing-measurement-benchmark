# Pilot gate (spec 9 step 1, criteria as read by ruling R13).
#
# Usage, after `python -X utf8 -m scripts.pilot_world --reps 20` in the repo root
# and `Rscript placebo_check.R`:
#   cd r && Rscript pilot.R [--bayes-reps N] [--root DIR]
#
# Reads the worlds and truth in DIR, by default $MIX_DATA/pilot/run2 (second
# run, ruling R17). The two geo tests (brand search off and social off, the
# same 6 UFs and 6 weeks) and the rule that draws their UFs for each rep are in
# scripts/pilot_world.py; this script reads each rep's tests from
# pilot_truth.json (the first run had one fixed set, in design.json). Per rep
# it fits, on the base world (no test): M1 (log-log), M3 (national Stan) and
# M6 (hierarchical Stan with brand queries and PMC demand as controls and the
# iROAS priors of both tests); on each test world: G3
# (synthetic control) and G4 (augmented synthetic control). It then splits the
# 2024 total across channels with the M3 and M6 posteriors and has
# scripts/eval_plans.py score both plans, the current split and the true
# optimum in the 2025 world. The Bayesian part (M3, M6, plans) runs on the first
# --bayes-reps reps; M1, G3 and G4 run on every rep. One M4 fit (hierarchical,
# no controls, 4 chains) is timed for the time rule of spec 5.
#
# Each finished rep is saved to rep_NN/estimates.rds, so a crash loses no rep.
# A Stan fit still running at 30 minutes is killed by fit_mmm's watchdog; that
# stops the run (stop rule of the brief) and is recorded in stop_rule.json,
# which pilot.json carries; a rerun with a smaller --bayes-reps scores what was
# finished. Writes ../results/pilot.json; the first run's numbers stay in
# ../results/pilot_run1.json and the placebo check in ../results/pilot_placebo.json.

suppressPackageStartupMessages(pkgload::load_all("mixfit", quiet = TRUE))

args <- commandArgs(trailingOnly = TRUE)
bayes_reps <- if ("--bayes-reps" %in% args) as.integer(args[match("--bayes-reps", args) + 1]) else NA_integer_

mix_data <- Sys.getenv("MIX_DATA", file.path(Sys.getenv("USERPROFILE"), "data", "marketing-measurement"))
root <- if ("--root" %in% args) args[match("--root", args) + 1] else file.path(mix_data, "pilot", "run2")
repo <- normalizePath("..", winslash = "/")
python <- Sys.getenv("MIX_PYTHON", "C:/Users/rodri/venvs/mix312/Scripts/python.exe")
design <- jsonlite::read_json(file.path(root, "design.json"), simplifyVector = TRUE)
truth <- jsonlite::read_json(file.path(root, "pilot_truth.json"), simplifyVector = FALSE)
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

eval_plans <- function(dir, plans) {
  plans_file <- file.path(dir, "plans.json")
  out_file <- file.path(dir, "plans_truth.json")
  jsonlite::write_json(list(world = file.path(dir, "base"), year = 2025L, plans = plans),
                       plans_file, auto_unbox = TRUE, digits = NA, pretty = TRUE)
  processx::run(python, c("-X", "utf8", "-m", "scripts.eval_plans", "--world", file.path(dir, "base"),
                          "--plans", plans_file, "--out", out_file), wd = repo)
  jsonlite::read_json(out_file, simplifyVector = TRUE)
}

plan_of <- function(name, spend) list(name = name, spend = as.list(spend))

# Stop rule of the brief: a single Stan fit over 30 minutes stops the pilot.
# fit_mmm's watchdog kills a fit at the limit (error class mmm_timeout); the
# stop is recorded in stop_rule.json and the run ends.
FIT_LIMIT <- 30 * 60
stop_file <- file.path(root, "stop_rule.json")
fit_or_stop <- function(expr, what, rep = NA) {
  tryCatch(expr, mmm_timeout = function(e) {
    jsonlite::write_json(list(fit = what, rep = rep, limit_seconds = FIT_LIMIT, note = conditionMessage(e)),
                         stop_file, auto_unbox = TRUE, pretty = TRUE)
    stop(sprintf("%s of rep %s killed at the 30 minute limit: pilot stopped", what, rep), call. = FALSE)
  })
}

run_rep <- function(r) {
  dir <- file.path(root, sprintf("rep_%02d", r - 1))
  done <- file.path(dir, "estimates.rds")
  bayes <- r <= bayes_reps
  if (file.exists(done)) {
    out <- readRDS(done)
    if (!bayes || isTRUE(out$bayes)) return(out)
  }
  tests <- tests_of(r)
  base <- read_panel(file.path(dir, "base"))
  channels <- panel_channels(base)
  est <- list(mmm_iroas(fit_loglog(base), base, window))
  spend_removed <- vapply(tests, function(t) cell_spend(base, t), numeric(1))
  geo <- list()
  for (t in tests) {
    tp <- read_panel(file.path(dir, t$test_id))
    geo[[t$test_id]] <- rbind(geo_sc(tp, t), geo_asc(tp, t))
  }
  est <- c(est, geo)
  out <- list(rep = r - 1, bayes = bayes, spend_removed = spend_removed, test_ufs = unlist(tests[[1]]$ufs),
              last_click = last_click_roas(base, 2024, channels))
  if (bayes) {
    m3 <- fit_or_stop(fit_mmm(base, mmm_spec(), seed = 1000 + r), "M3", r - 1)
    g4 <- do.call(rbind, lapply(tests, function(t) geo[[t$test_id]][geo[[t$test_id]]$method == "G4", ]))
    removed <- spend_removed[g4$test_id]
    prior <- tibble::tibble(channel = g4$channel, mean = g4$value / removed,
                            sd = (g4$hi - g4$lo) / (2 * stats::qnorm(0.975)) / removed)
    m6 <- fit_or_stop(fit_mmm(base, mmm_spec(hier = TRUE, controls = c("brand_queries", "pmc_demand"),
                                             roi_prior = prior), seed = 2000 + r), "M6", r - 1)
    est <- c(est, list(mmm_iroas(m3, base, window), mmm_iroas(m6, base, window)))
    current <- year_spend(base, design$current_year, channels)
    plan3 <- optimize_budget(m3, current, sum(current))
    plan6 <- optimize_budget(m6, current, sum(current))
    oracle <- jsonlite::read_json(file.path(dir, "oracle.json"), simplifyVector = TRUE)$plans
    plans <- list(plan_of("current", current),
                  plan_of("M3", stats::setNames(plan3$spend, plan3$channel)),
                  plan_of("M6", stats::setNames(plan6$spend, plan6$channel)),
                  plan_of("oracle", unlist(oracle$spend[1, ])))
    out$prior <- prior
    out$plans <- plans
    out$plan_truth <- eval_plans(dir, plans)
    out$diag <- rbind(cbind(method = "M3", m3$diag), cbind(method = "M6", m6$diag))
  }
  out$est <- do.call(rbind, est)
  saveRDS(out, done)
  out
}

say("pilot gate:", n_reps, "reps,", bayes_reps, "with the Bayesian part")
timing_file <- file.path(root, "m4_timing.rds")
if (!file.exists(timing_file)) {
  say("timing one M4 fit, 4 chains")
  m4 <- fit_or_stop(fit_mmm(read_panel(file.path(root, "rep_00", "base")), mmm_spec(hier = TRUE), seed = 1),
                    "M4", 0)
  saveRDS(m4$diag, timing_file)
}
m4 <- readRDS(timing_file)
say(sprintf("M4: %.0f s, rhat max %.3f, ess min %.0f, divergences %d",
            m4$seconds, m4$rhat_max, m4$ess_bulk_min, m4$n_divergent))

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

# Task 12 failure rule: rhat_max > 1.01, ESS bulk < 400 or divergences above
# 1% of the draws. Failed fits stay in every metric here (the pilot has too few
# reps to drop any); the count is reported next to them.
diag_all <- do.call(rbind, lapply(Filter(function(x) x$bayes, reps), function(x) cbind(rep = x$rep, x$diag)))
n_draws_of <- function(d) if ("n_draws" %in% names(d)) d$n_draws else rep(2000, nrow(d))
diag_all$failed <- diag_all$rhat_max > 1.01 | diag_all$ess_bulk_min < 400 |
  diag_all$n_divergent > 0.01 * n_draws_of(diag_all)
not_converged <- function(method) {
  d <- diag_all[diag_all$method == method, ]
  list(n_fits = nrow(d), n_failed_task12_rule = sum(d$failed), n_rhat_over_1.01 = sum(d$rhat_max > 1.01),
       n_ess_below_400 = sum(d$ess_bulk_min < 400), n_with_divergences = sum(d$n_divergent > 0),
       reps_failed = d$rep[d$failed])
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

drop_rows <- function(s) s[setdiff(names(s), c("est", "lift"))]
per_rep <- lapply(reps, function(x) {
  list(rep = x$rep, seed = design$seeds[x$rep + 1], test_ufs = x$test_ufs,
       spend_removed = as.list(x$spend_removed),
       estimates = x$est, prior = x$prior, plans = x$plans, plan_truth = x$plan_truth)
})

result <- list(
  gate = "pilot, spec 9 step 1 as read by ruling R13",
  run = if (is.null(truth$reps[[1]]$tests)) "first run, fixed UFs" else "second run, UFs drawn per rep (ruling R17)",
  reps = n_reps, bayes_reps = bayes_reps,
  design = design,
  truth = list(iroas = truth$iroas, geo_lift = truth$geo_lift),
  criteria = list(
    naive_methods_miss_brand_search = list(pass = crit1, M1 = naive$M1, M3 = naive$M3, last_click = last_click),
    social_off_test = list(pass = crit2, G3 = drop_rows(social_geo$G3), G4 = drop_rows(social_geo$G4),
                           M6_social_iroas = m6_social),
    brand_search_off_test = list(pass = crit3, G3 = drop_rows(brand_geo$G3), G4 = drop_rows(brand_geo$G4),
                                 M6_vs_M3_search_brand_iroas = m6_brand),
    regret_M6_below_M3 = list(pass = crit4, plans = regrets, M6_minus_M3 = regret_diff)
  ),
  gate_pass = crit1 && crit2 && crit3 && crit4 && !file.exists(stop_file),
  stop_rule = if (file.exists(stop_file)) jsonlite::read_json(stop_file) else NULL,
  convergence = list(M3 = not_converged("M3"), M6 = not_converged("M6"),
                     M4_timing = list(rhat_max = m4$rhat_max, ess_bulk_min = m4$ess_bulk_min,
                                      n_divergent = m4$n_divergent)),
  other_files = list(run_1 = "results/pilot_run1.json", placebo_check = "results/pilot_placebo.json"),
  sampler = list(chains = 4, threads_per_chain = 2, pathfinder_inits = TRUE,
                 stage_1 = list(warmup = formals(fit_mmm)$pre_warmup, metric = "diag_e", max_treedepth = 6),
                 stage_2 = list(warmup = formals(fit_mmm)$warmup, sampling = "400 per chain for M4 and M6, 1000 for M3",
                                metric = "dense_e", adapt_delta = formals(fit_mmm)$adapt_delta,
                                max_treedepth = "7 for M4 and M6, 10 for M3"),
                 watchdog_seconds = FIT_TIME_LIMIT),
  m4_timing = list(seconds = m4$seconds, chains = 4, threads_per_chain = 2,
                   rhat_max = m4$rhat_max, ess_bulk_min = m4$ess_bulk_min, n_divergent = m4$n_divergent,
                   over_10_minutes = m4$seconds > 600),
  stan_diagnostics = list(
    M3 = as.list(colMeans(diag_all[diag_all$method == "M3", c("rhat_max", "ess_bulk_min", "n_divergent", "seconds")])),
    M6 = as.list(colMeans(diag_all[diag_all$method == "M6", c("rhat_max", "ess_bulk_min", "n_divergent", "seconds")])),
    worst = list(rhat_max = max(diag_all$rhat_max), ess_bulk_min = min(diag_all$ess_bulk_min),
                 n_divergent = sum(diag_all$n_divergent)),
    by_rep = diag_all
  ),
  per_rep = per_rep
)
dir.create(file.path(repo, "results"), showWarnings = FALSE)
jsonlite::write_json(result, file.path(repo, "results", "pilot.json"), auto_unbox = TRUE,
                     digits = NA, pretty = TRUE, na = "null")
say("gate", if (result$gate_pass) "PASSES" else "FAILS", ": naive", crit1, "social", crit2,
    "brand", crit3, "regret", crit4, if (file.exists(stop_file)) "; stop rule hit" else "")
