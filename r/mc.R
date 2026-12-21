# Monte Carlo of Task 12 (spec section 5, ADEMP): the page's core methods over the reps of one
# scenario, each rep scored against its own truth, with Monte Carlo standard errors and failed-fit
# counts (Morris, White and Crowther 2019; perf() in mixfit, R/perf.R).
#
# Usage (from r/, worlds written by scripts/mc_worlds.py, or by this script with --generate):
#   Rscript mc.R --scenario a --reps 100 --bayes-reps 10 --resume [--start 0] [--workers 1]
#                [--generate] [--journey-people 200000] [--root $MIX_DATA/mc] [--out ../results/mc]
#                [--methods A1,G4,M5] [--keep] [--score-only] [--no-score]
#
# Aims: bias, coverage and RMSE of each method, scenario and estimand, with their Monte Carlo
#   standard errors.
# Data-generating mechanisms: scenarios a to f of configs/world.yaml; rep r has seed 31120000 + r in
#   every scenario; the treated UFs of T1 to T3 are drawn again in every rep under the Task 5 rule
#   (ruling R18, scripts/mc_worlds.py).
# Estimands (each rep's own truth, truth.json):
#   E1_short13, E1_total: iROAS 2024 at both horizons;  E2: mROAS;
#   E4_lift: lift of each geo test in R$ (geo methods);  E4_iroas: iROAS over each test's cells
#   (geo: lift over the observed spend changed, R64; MMM: lift between the arms, R67); the channel
#   names the test (T1 search_brand, T2 social, T3 tv);
#   E5_share: attribution credit shares against E5's shares of incremental purchases (ruling R56);
#   E5_level: A9's incremental purchases of retargeting against E5.
# Methods (ruling R83): A1, A6, A7, A9; G1, G3, G4 in Task 10's main settings (T1 has no earlier
#   test; T2 and T3 masked, R65; T3 with its buffer); M1 in every rep; M4, M5 and M6 (Task 11's
#   specs and settings: 2000 draws per chain, R20; 1000 warmup for M5 and M6, R74; the shape grid
#   with loo stacking, R19) on reps 0 to --bayes-reps - 1 of scenarios a, b, e and f only (the time
#   rule of spec 5, fired in Task 3). M6's priors are this rep's G4 estimates over this rep's cells.
#   The full run (ruling R84) runs M5 and M6 only, one fit at a time, in the order and to the clock
#   r/mc_streams.R keeps; M4 keeps the quick run's 2 reps, labelled indicative on its rows. Scenario f
#   has no geo tests (ruling R86): no G1, G3, G4 or M6, with a note.
# Failure (Review Focus 3, R19): a Stan fit fails when it errors or runs out of time, or when any of
#   its stacked fits has divergences above 1% of draws, rhat above 1.01 or bulk ESS below 400. A
#   failed rep keeps its row and diagnostics, counts in n_failed and stays out of bias and coverage.
#   A second table, flagged (ruling R85), scores every Bayesian fit, failed ones included, with each
#   stacked fit's broken criterion and margin (fail_criteria); R67 and R82 are answered from it too.
#
# Checkpoints: <root>/<scenario>/rep_NNN/est/<method>.rds, list(est, failed, seconds, diag, ...).
# --resume skips methods already checkpointed. Once every method of a rep is checkpointed its
# journeys and marts are deleted (ruling R8) unless --keep; a later run that needs them again
# regenerates the rep (same seed, same world) with scripts/mc_worlds.py, keeping est/.
#
# Writes <out>/<scenario>.json: the perf table; G1, G3 and G4 by test type (R66); M5 against M6
# coverage (R67); M6's search_brand coverage (R82); each Bayesian fit's diagnostics and the failure
# share by method; the flagged table; the reps each method got; runtimes by method and stage. A
# partial run of methods (fewer than 100 reps, or fewer than 10 Bayesian reps where they run) refuses
# the repo's results folder: give --out elsewhere. --score-only writes the scores of what is
# checkpointed, anywhere; --no-score runs methods without scoring.

t_start <- proc.time()[["elapsed"]]
suppressPackageStartupMessages(pkgload::load_all("mixfit", quiet = TRUE))

# ---------------------------------------------------------------- arguments

args <- commandArgs(trailingOnly = TRUE)
FLAGS <- c("--resume", "--keep", "--generate", "--score-only", "--no-score")
OPTIONS <- c("--scenario", "--reps", "--bayes-reps", "--start", "--workers", "--journey-people", "--root",
             "--out", "--methods")
unknown <- setdiff(args[startsWith(args, "--")], c(FLAGS, OPTIONS))
if (length(unknown)) stop("unknown arguments: ", paste(unknown, collapse = " "))
arg <- function(name, default = NULL) {
  i <- match(name, args)
  if (is.na(i)) return(default)
  if (i == length(args) || startsWith(args[i + 1], "--")) stop(name, " needs a value")
  args[i + 1]
}
SCENARIO <- arg("--scenario")
if (is.null(SCENARIO) || !SCENARIO %in% letters[1:6]) stop("--scenario must be one of a to f")
REPS <- as.integer(arg("--reps", NA))
if (is.na(REPS) || REPS < 1) stop("--reps must be a positive integer")
BAYES_REPS <- as.integer(arg("--bayes-reps", "10"))
START <- as.integer(arg("--start", "0"))
WORKERS <- as.integer(arg("--workers", "1"))
PEOPLE <- as.integer(arg("--journey-people", "200000"))
RESUME <- "--resume" %in% args
KEEP <- "--keep" %in% args
GENERATE <- "--generate" %in% args
SCORE_ONLY <- "--score-only" %in% args
NO_SCORE <- "--no-score" %in% args
MIX_DATA <- Sys.getenv("MIX_DATA", file.path(Sys.getenv("USERPROFILE", Sys.getenv("HOME")), "data",
                                             "marketing-measurement"))
REPO <- normalizePath("..", winslash = "/")
ROOT <- arg("--root", file.path(MIX_DATA, "mc"))
OUT <- arg("--out", file.path(REPO, "results", "mc"))
PYTHON <- Sys.getenv("MIX_PYTHON", file.path(Sys.getenv("USERPROFILE"), "venvs", "mix312", "Scripts", "python.exe"))

METHODS_FAST <- c("A1", "A6", "A7", "A9", "G1", "G3", "G4", "M1")
METHODS_BAYES <- c("M4", "M5", "M6")
BAYES_SCENARIOS <- c("a", "b", "e", "f")         # time rule of spec 5 (fired in Task 3)
NO_GEO <- c(f = paste("G1, G3, G4 and M6 rows are absent: a 5-UF advertiser cannot meet the Task 5 rule (T1 alone",
                      "needs 6 treated UFs from the pool and 8 controls), so scenario f runs no geo tests (ruling R86)"))
GEO <- !SCENARIO %in% names(NO_GEO)
ONLY <- if (is.null(arg("--methods"))) NULL else strsplit(arg("--methods"), ",")[[1]]
if (length(setdiff(ONLY, c(METHODS_FAST, METHODS_BAYES)))) stop("unknown methods: ", paste(setdiff(ONLY, c(METHODS_FAST, METHODS_BAYES)), collapse = " "))

in_repo_results <- normalizePath(OUT, winslash = "/", mustWork = FALSE) == file.path(REPO, "results", "mc")
partial <- REPS < 100 || (SCENARIO %in% BAYES_SCENARIOS && BAYES_REPS < 10) || !is.null(ONLY) || START != 0
# a run of methods writes its scores outside the repo unless it is complete; --score-only writes the
# final scores of whatever was checkpointed (rulings R84 and R87 cut the reps), with the counts in the JSON
if (in_repo_results && partial && !SCORE_ONLY) stop("a partial Monte Carlo run writes outside the repo's results: give --out")
if (startsWith(normalizePath(ROOT, winslash = "/", mustWork = FALSE), REPO)) stop("--root must be outside the repo ($MIX_DATA)")

# Task 11's settings (r/_targets.R): M4 as fit_stan, M5 and M6 as fit_stan_refit
FIT <- list(warmup = 500, sampling = 2000, pre_warmup = 150, n_sets = N_SETS)
FIT_REFIT <- utils::modifyList(FIT, list(warmup = 1000))          # ruling R74
TIME_LIMIT <- 2 * 60 * 60                                          # seconds per Stan fit (R69)
CHAINS <- 4                                                        # at most 4 chains at a time
CONTROLS <- c("brand_queries", "pmc_demand")
PRIOR_ONLY <- "affiliate"                                          # ruling R73, M5 and M6
SPECS <- list(M4 = mmm_spec(hier = TRUE),
              M5 = mmm_spec(hier = TRUE, controls = CONTROLS, prior_only = PRIOR_ONLY))   # spec_m5()
BAYES_SEED <- c(M4 = 41000L, M5 = 51000L, M6 = 61000L)             # + 10 x rep; a fit's K sets use seed + k - 1
WASHOUT <- 4                                                       # ruling R65
E1_WINDOW <- c("2024-01-01", "2024-12-30")
ATTR_SEED <- 20261219L                                             # + rep (Task 9's seed)
N_BOOT <- 200
LOOKBACK <- 30
POP <- utils::read.csv(file.path(REPO, "public", "pop_uf.csv"))

log_step <- function(...) message(sprintf("[%7.0f s] ", proc.time()[["elapsed"]] - t_start), sprintf(...))
now <- function() proc.time()[["elapsed"]]
rep_path <- function(r, ...) file.path(ROOT, SCENARIO, sprintf("rep_%03d", r), ...)
ckpt <- function(r, m) rep_path(r, "est", paste0(m, ".rds"))
save_ckpt <- function(r, m, x) {
  dir.create(rep_path(r, "est"), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(ckpt(r, m), ".tmp")
  saveRDS(x, tmp)
  file.rename(tmp, ckpt(r, m))
}
methods_of <- function(r) {
  m <- METHODS_FAST
  if (SCENARIO %in% BAYES_SCENARIOS && r < BAYES_REPS) m <- c(m, METHODS_BAYES)
  if (!GEO) m <- setdiff(m, c("G1", "G3", "G4", "M6"))          # ruling R86
  if (!is.null(ONLY)) m <- intersect(m, ONLY)
  m
}
todo_of <- function(r, methods) methods[!file.exists(vapply(methods, function(m) ckpt(r, m), ""))]

# ---------------------------------------------------------------- worlds

# The rep's world, marts included: written (or written again after R8 deleted its marts, keeping
# est/) by scripts/mc_worlds.py. A rep never written is skipped unless --generate.
ensure_world <- function(r) {
  done <- rep_path(r, "done.json")
  has_marts <- file.exists(rep_path(r, "mixmarts.duckdb")) && file.exists(rep_path(r, "world", "journeys.parquet"))
  if (file.exists(done) && has_marts) return(TRUE)
  if (!file.exists(done) && !GENERATE) {
    log_step("rep %d: no world (run scripts/mc_worlds.py or pass --generate)", r)
    return(FALSE)
  }
  if (file.exists(done)) {
    log_step("rep %d: marts deleted after its checkpoints (R8): writing the world again", r)
    file.remove(done)
  }
  t0 <- now()
  processx::run(PYTHON, c("-X", "utf8", "-m", "scripts.mc_worlds", "--scenario", SCENARIO, "--reps", "1",
                          "--start", r, "--journey-people", PEOPLE, "--out", ROOT, "--resume"),
                wd = REPO, error_on_status = TRUE)
  log_step("rep %d: world written in %.0f s", r, now() - t0)
  TRUE
}

rep_inputs <- function(r) {
  marts <- rep_path(r, "mixmarts.duckdb")
  con <- DBI::dbConnect(duckdb::duckdb(), marts, read_only = TRUE)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  panel <- read_panel(con, DBI::Id(schema = "marts", table = "mmm_geo_week"))
  panel$tracking_flag <- NULL                                      # as read_mart in r/_targets.R
  if (anyNA(panel$sales) || nrow(panel) != length(unique(panel$uf)) * length(unique(panel$week))) {
    stop("rep ", r, ": the mart is not a full UF-week grid")
  }
  spend <- DBI::dbGetQuery(con, "select test_id, channel, uf, week, spend_channel from marts.experiments")
  spend$week <- as.Date(spend$week)
  list(panel = panel, spend = spend, marts = marts, tests = load_tests(rep_path(r, "design.yaml"), WASHOUT))
}

# R8: once every method of the rep is checkpointed, its journeys and marts go
cleanup <- function(r) {
  if (KEEP || length(todo_of(r, methods_of(r)))) return(invisible(FALSE))
  unlink(c(rep_path(r, "world", "journeys.parquet"), rep_path(r, "mixmarts.duckdb"),
           rep_path(r, "mixmarts.duckdb.wal")))
  unlink(rep_path(r, "mixmarts.design"), recursive = TRUE)
  invisible(TRUE)
}

# ---------------------------------------------------------------- methods

failed_est <- function(m, channels, tests, err, estimand) {
  tibble::tibble(method = m, estimand = estimand, channel = channels, test_id = NA_character_,
                 value = NA_real_, lo = NA_real_, hi = NA_real_, note = paste("error:", conditionMessage(err)))
}

window_days <- function(week) {
  d <- vapply(0:6, function(k) week + k, numeric(length(week)))
  rowSums(matrix(d >= as.Date("2024-10-01") & d <= as.Date("2024-12-31"), ncol = 7)) / 7
}

# A9's scale (Task 9): the platform's served retargeting impressions in the journey window per
# sampled person over the retargeting impressions in the tracked journeys
ghost_scale <- function(r, panel, ev) {
  sample <- journey_sample(rep_path(r, "world", "journeys.parquet"))
  pw <- panel[panel$week >= as.Date("2024-09-30") & panel$week <= as.Date("2024-12-30"), ]
  served <- sum(pw$impr_retarget * unname(sample[pw$uf]) / POP$pop[match(pw$uf, POP$uf)] * window_days(pw$week))
  served / sum(ev$value[ev$event == "impression" & ev$channel == "retarget"])
}

run_attribution <- function(r, inp, todo) {
  t0 <- now()
  ev <- signal_arm(NULL, read_journeys(inp$marts, "marts.journeys"), "observed")
  tch <- journey_touches(ev, lookback_days = LOOKBACK)
  paths <- journey_paths(tch)
  sets <- journey_sets(paths)
  prep <- now() - t0
  for (m in todo) {
    t1 <- now()
    est <- tryCatch(switch(m,
      A1 = attr_rule(tch, "last", n_boot = N_BOOT, seed = ATTR_SEED + r),
      A6 = attr_markov(paths, n_boot = N_BOOT, seed = ATTR_SEED + r),
      A7 = attr_shapley(sets, n_boot = N_BOOT, seed = ATTR_SEED + r),
      A9 = attr_ghost(ghost_cells(ev), scale = ghost_scale(r, inp$panel, ev))),
      error = function(e) failed_est(m, if (m == "A9") "retarget" else ATTR_CHANNELS, NULL, e, "E5"))
    save_ckpt(r, m, list(est = est, failed = any(grepl("^error:", est$note)), seconds = now() - t1,
                         prep_seconds = prep))
    log_step("rep %d %s: %.1f s (+ %.1f s journeys shared)", r, m, now() - t1, prep)
  }
}

geo_one <- function(m, t, inp) {
  fn <- switch(m, G1 = geo_did, G3 = geo_sc, G4 = geo_asc)
  e <- tryCatch(fn(inp$panel, t), error = function(err) {
    tibble::tibble(method = m, estimand = "E4", channel = t$channel, test_id = t$test_id, value = NA_real_,
                   lo = NA_real_, hi = NA_real_, note = paste("error:", conditionMessage(err)))
  })
  e <- geo_with_iroas(e, geo_spend_changed(inp$spend[inp$spend$test_id == t$test_id, ], t))
  e$pre_mask <- if (any(as.Date(unlist(t$pre_mask)) < as.Date(t$start))) "masked" else "none"
  e$buffer <- if (length(unlist(t$buffer))) "with" else "none"
  e$n_controls <- length(unlist(t$controls))
  e
}

run_geo <- function(r, inp, todo) {
  for (m in todo) {
    t1 <- now()
    est <- do.call(rbind, unname(lapply(inp$tests, function(t) geo_one(m, t, inp))))
    save_ckpt(r, m, list(est = est, failed = any(grepl("^error:", est$note)), seconds = now() - t1))
    log_step("rep %d %s: %.1f s", r, m, now() - t1)
  }
}

run_m1 <- function(r, inp) {
  t1 <- now()
  fit <- tryCatch(fit_loglog(inp$panel), error = function(e) mmm_failed(NULL, e, panel_channels(inp$panel), method = "M1"))
  est <- fit_estimates(fit, inp$panel, "mc", inp$tests, E1_WINDOW)
  save_ckpt(r, "M1", list(est = est, failed = fit_failed(fit), seconds = now() - t1))
  log_step("rep %d M1: %.1f s", r, now() - t1)
}

# M6's priors: this rep's G4 in its main setting over this rep's cells (geo_priors, as Task 11)
m6_spec <- function(r, inp) {
  g4 <- readRDS(ckpt(r, "G4"))$est
  mmm_spec(hier = TRUE, controls = CONTROLS, roi_prior = geo_priors(g4, inp$tests, inp$spend),
           prior_only = PRIOR_ONLY)
}

run_bayes <- function(r, inp, m) {
  t1 <- now()
  spec <- if (m == "M6") tryCatch(m6_spec(r, inp), error = function(e) e) else SPECS[[m]]
  s <- if (m == "M4") FIT else FIT_REFIT
  fit <- if (inherits(spec, "error")) {
    mmm_failed(SPECS$M5, simpleError(paste("no M6 prior:", conditionMessage(spec))), panel_channels(inp$panel),
               0, method = "M6")
  } else {
    fit_mmm_safe(inp$panel, spec, seed = BAYES_SEED[[m]] + 10L * r, chains = CHAINS, parallel_chains = CHAINS,
                 warmup = s$warmup, sampling = s$sampling, pre_warmup = s$pre_warmup, n_sets = s$n_sets,
                 time_limit = TIME_LIMIT)
  }
  est <- fit_estimates(fit, inp$panel, "mc", inp$tests, E1_WINDOW)
  dg <- fit_diagnostics(fit)
  save_ckpt(r, m, list(est = est, failed = fit_failed(fit), diag = dg, fit_diag = fit$diag,
                       error = if (inherits(fit, "mmm_failed")) fit$error else NA_character_,
                       seconds = now() - t1, settings = s, seed = BAYES_SEED[[m]] + 10L * r, chains = CHAINS))
  log_step("rep %d %s: %.0f s, failed %s, rhat max %.4f, ESS bulk min %.0f, divergences %s, Pareto k > 0.7: %s",
           r, m, now() - t1, fit_failed(fit), suppressWarnings(max(dg$rhat_max)), suppressWarnings(min(dg$ess_bulk_min)),
           paste(dg$n_divergent, collapse = "/"), paste(dg$pareto_k_over_0.7, collapse = "/"))
}

fast_rep <- function(r) {
  todo <- intersect(todo_of(r, methods_of(r)), METHODS_FAST)
  if (!length(todo) || !ensure_world(r)) return(invisible(NULL))
  inp <- rep_inputs(r)
  a <- intersect(todo, c("A1", "A6", "A7", "A9"))
  if (length(a)) run_attribution(r, inp, a)
  g <- intersect(todo, c("G1", "G3", "G4"))
  if (length(g)) run_geo(r, inp, g)
  if ("M1" %in% todo) run_m1(r, inp)
  cleanup(r)
  invisible(NULL)
}

bayes_rep <- function(r) {
  todo <- intersect(todo_of(r, methods_of(r)), METHODS_BAYES)
  if (!length(todo) || !ensure_world(r)) return(invisible(NULL))
  if ("M6" %in% todo && !file.exists(ckpt(r, "G4"))) stop("rep ", r, ": M6 needs this rep's G4 checkpoint")
  inp <- rep_inputs(r)
  for (m in todo) run_bayes(r, inp, m)
  cleanup(r)
  invisible(NULL)
}

reps <- START + seq_len(REPS) - 1L
if (!SCORE_ONLY && !RESUME) {
  found <- unlist(lapply(reps, function(r) {
    m <- methods_of(r)
    sprintf("rep %d %s", r, m[file.exists(vapply(m, function(x) ckpt(r, x), ""))])
  }))
  if (length(found)) stop("checkpoints exist (", paste(utils::head(found, 3), collapse = ", "), ", ...): pass --resume")
}
if (!SCORE_ONLY) {
  log_step("scenario %s, reps %d to %d, Bayesian reps 0 to %d, workers %d", SCENARIO, min(reps), max(reps),
           BAYES_REPS - 1L, WORKERS)
  if (WORKERS > 1) {
    cl <- parallel::makePSOCKcluster(WORKERS, outfile = "")
    parallel::clusterExport(cl, ls(globalenv()), envir = globalenv())
    parallel::clusterEvalQ(cl, suppressPackageStartupMessages(pkgload::load_all("mixfit", quiet = TRUE)))
    invisible(parallel::parLapplyLB(cl, reps, fast_rep))
    parallel::stopCluster(cl)
  } else {
    for (r in reps) fast_rep(r)
  }
  for (r in reps[reps < BAYES_REPS]) bayes_rep(r)
}
if (NO_SCORE) quit(save = "no")

# ---------------------------------------------------------------- scores

truth_of <- function(r) {
  tr <- jsonlite::fromJSON(rep_path(r, "truth.json"))
  tests <- yaml::read_yaml(rep_path(r, "design.yaml"))$tests
  ch <- stats::setNames(vapply(tests, `[[`, "", "channel"), vapply(tests, `[[`, "", "test_id"))
  q <- function(e, quantity) tr[tr$estimand == e & tr$quantity == quantity, ]
  e1 <- q("E1", "iroas")
  e2 <- q("E2", "mroas")
  lift <- q("E4", "lift_sales")
  e4i <- q("E4", "iroas")
  e5 <- q("E5", "incr_purchases")
  rbind(tibble::tibble(rep = r, estimand = paste0("E1_", e1$horizon), channel = e1$channel, truth = e1$value),
        tibble::tibble(rep = r, estimand = "E2", channel = e2$channel, truth = e2$value),
        tibble::tibble(rep = r, estimand = "E4_lift", channel = unname(ch[lift$test_id]), truth = lift$value),
        tibble::tibble(rep = r, estimand = "E4_iroas", channel = unname(ch[e4i$test_id]), truth = e4i$value),
        tibble::tibble(rep = r, estimand = "E5_share", channel = e5$channel, truth = e5$value / sum(e5$value)),
        tibble::tibble(rep = r, estimand = "E5_level", channel = e5$channel, truth = e5$value))
}

rows_of <- function(r, m, ck) {
  e <- ck$est
  pick <- function(d, estimand, value = d$value, lo = d$lo, hi = d$hi) {
    tibble::tibble(method = m, estimand = rep(estimand, nrow(d)), channel = d$channel, value = value, lo = lo, hi = hi,
                   row_failed = grepl("^error:", d$note))
  }
  out <- if (m == "A9") {
    pick(e, "E5_level")
  } else if (m %in% c("A1", "A6", "A7")) {
    pick(credit_shares(e[c("method", "estimand", "channel", "test_id", "value", "lo", "hi", "note")]), "E5_share")
  } else if (startsWith(m, "G")) {
    rbind(pick(e, "E4_lift"), pick(e, "E4_iroas", e$iroas, e$iroas_lo, e$iroas_hi))
  } else {
    e1 <- e[e$estimand == "E1", ]
    rbind(pick(e1, "E1_short13"), pick(e1, "E1_total"), pick(e[e$estimand == "E2", ], "E2"),
          pick(e[e$estimand == "E4", ], "E4_iroas"))
  }
  out$failed <- isTRUE(ck$failed) | out$row_failed
  out$errored <- out$row_failed | !is.na(ck$error %||% NA_character_)   # no estimate at all (flagged table)
  out$row_failed <- NULL
  tibble::add_column(out, rep = r, .before = 1)
}

scored <- reps[file.exists(vapply(reps, function(r) rep_path(r, "truth.json"), ""))]
cks <- list()
est <- list()
truth <- list()
for (r in scored) {
  ms <- methods_of(r)
  ms <- ms[file.exists(vapply(ms, function(m) ckpt(r, m), ""))]
  if (!length(ms)) next
  truth[[length(truth) + 1]] <- truth_of(r)
  for (m in ms) {
    ck <- readRDS(ckpt(r, m))
    cks[[length(cks) + 1]] <- list(rep = r, method = m, ck = ck)
    est[[length(est) + 1]] <- rows_of(r, m, ck)
  }
}
if (!length(est)) stop("no checkpointed rep to score")
est <- do.call(rbind, est)
truth <- do.call(rbind, truth)
p <- perf(est[setdiff(names(est), "errored")], truth)
# ruling R93: M4's label sits on its own rows (main and flagged tables)
labels <- if (any(est$method == "M4")) list(M4 = sprintf(paste(
  "indicative (quick run, %d reps): M4 has only the quick run's reps (ruling R84 runs M5 and M6 only),",
  "not a Monte Carlo estimate"), length(unique(est$rep[est$method == "M4"])))) else list()
p <- mc_label(p, labels)
log_step("scored %d estimate rows over %d reps", nrow(est), length(unique(est$rep)))

# Ruling R85: a second, flagged table scores every Bayesian fit, those that broke the failure rule
# included (only fits that errored, with no estimate, stay out); each fit's broken criterion and margin
bayes_est <- est[est$method %in% METHODS_BAYES, ]
flag_est <- bayes_est
flag_est$failed <- flag_est$errored
flag_est$errored <- NULL
p_flag <- if (nrow(flag_est)) mc_label(perf(flag_est, truth), labels) else NULL
criteria <- do.call(rbind, lapply(Filter(function(z) z$method %in% METHODS_BAYES, cks), function(z) {
  f <- fail_criteria(z$ck$diag)
  tibble::add_column(f, rep = z$rep, method = z$method, weight = z$ck$diag$weight, failed = isTRUE(z$ck$failed),
                     .before = 1)
}))
sb <- merge(flag_est[flag_est$method == "M6" & flag_est$channel == "search_brand", ], truth)
sb$covered <- sb$lo <= sb$truth & sb$truth <= sb$hi
m6_misses <- if (nrow(sb)) {
  do.call(rbind, lapply(split(sb, sb$estimand), function(d) {
    tibble::tibble(estimand = d$estimand[1], reps = nrow(d), missed = sum(!d$covered, na.rm = TRUE),
                   missed_above = sum(d$lo > d$truth, na.rm = TRUE), missed_below = sum(d$hi < d$truth, na.rm = TRUE))
  }))
} else NULL
reps_by_method <- do.call(rbind, lapply(split(est, est$method), function(d) {
  tibble::tibble(method = d$method[1], reps = length(unique(d$rep)), first = min(d$rep), last = max(d$rep))
}))

test_of <- c(search_brand = "T1", social = "T2", tv = "T3")
by_test <- p[startsWith(p$method, "G"), ]
by_test$test_id <- unname(test_of[by_test$channel])
m56 <- p[p$method %in% c("M5", "M6") & p$estimand %in% c("E1_short13", "E1_total", "E4_iroas"), ]

bayes <- lapply(METHODS_BAYES, function(m) {
  x <- Filter(function(z) z$method == m, cks)
  if (!length(x)) return(NULL)
  sets <- do.call(rbind, lapply(x, function(z) tibble::add_column(z$ck$diag, rep = z$rep, .before = 1)))
  worst <- function(f, v) if (all(is.na(v))) NA else f(v, na.rm = TRUE)
  list(fits = length(x), failed = sum(vapply(x, function(z) isTRUE(z$ck$failed), logical(1))),
       failed_share = mean(vapply(x, function(z) isTRUE(z$ck$failed), logical(1))),
       errors = unique(stats::na.omit(vapply(x, function(z) as.character(z$ck$error), ""))),
       seconds_per_fit = vapply(x, function(z) z$ck$seconds, numeric(1)),
       worst = list(rhat_max = worst(max, sets$rhat_max), ess_bulk_min = worst(min, sets$ess_bulk_min),
                    divergent_share_max = worst(max, sets$n_divergent / sets$n_draws),
                    pareto_k_over_0.7_max = worst(max, sets$pareto_k_over_0.7)),
       sets = sets)
})
names(bayes) <- METHODS_BAYES
bayes <- Filter(Negate(is.null), bayes)

runtime <- do.call(rbind, lapply(cks, function(z) {
  tibble::tibble(rep = z$rep, method = z$method, seconds = z$ck$seconds,
                 prep_seconds = if (is.null(z$ck$prep_seconds)) NA_real_ else z$ck$prep_seconds)
}))
runtime_by_method <- do.call(rbind, lapply(split(runtime, runtime$method), function(d) {
  tibble::tibble(method = d$method[1], reps = nrow(d), mean_s = mean(d$seconds), max_s = max(d$seconds),
                 shared_prep_mean_s = mean(d$prep_seconds))
}))
worlds <- do.call(rbind, lapply(scored, function(r) {
  d <- jsonlite::fromJSON(rep_path(r, "done.json"))
  tibble::as_tibble(c(list(rep = r), d$seconds, list(total_s = d$seconds_total, mb = d$bytes / 1e6)))
}))

plain <- function(x) {
  if (is.data.frame(x)) {
    x <- as.data.frame(x)
    rownames(x) <- NULL
    return(x)
  }
  if (is.list(x)) return(lapply(x, plain))
  x
}
# ruling R93: methods, Bayesian reps and the notes that depend on them come from the scored rows
meta <- mc_meta(est, fast = METHODS_FAST, bayes = METHODS_BAYES, bayes_planned = SCENARIO %in% BAYES_SCENARIOS,
                no_geo = if (!GEO) unname(NO_GEO[SCENARIO]))
res <- list(
  scenario = SCENARIO, n = length(unique(est$rep)),             # reps scored (rulings R87, R90)
  reps = list(first = min(reps), last = max(reps), scored = sort(unique(est$rep))),
  bayes_reps = meta$bayes_reps, methods = lapply(meta$methods, I),      # arrays even with one method
  settings = list(fit_m4 = FIT, fit_m5_m6 = FIT_REFIT, chains = CHAINS, time_limit = TIME_LIMIT, n_boot = N_BOOT,
                  lookback_days = LOOKBACK, journey_people = PEOPLE, washout = WASHOUT, e1_window = E1_WINDOW),
  reps_by_method = reps_by_method,
  perf = p, by_test_type = by_test, m5_vs_m6 = m56,
  m6_search_brand = p[p$method == "M6" & p$channel == "search_brand", ],
  flagged = if (!is.null(p_flag)) list(
    label = paste("FLAGGED (ruling R85): scores every Bayesian fit, those that broke the failure rule included;",
                  "the main table (perf) keeps the spec rule. criterion and margins per stacked fit in `criteria`",
                  "(rhat_over = rhat - 1.01, ess_under = 400 - bulk ESS, divergent_over = divergent share - 0.01;",
                  "positive breaks the rule)"),
    perf = p_flag, criteria = criteria,
    m5_vs_m6 = p_flag[p_flag$method %in% c("M5", "M6") & p_flag$estimand %in% c("E1_short13", "E1_total", "E4_iroas"), ],
    m6_search_brand = p_flag[p_flag$method == "M6" & p_flag$channel == "search_brand", ],
    m6_search_brand_misses = m6_misses, m6_search_brand_reps = sb),
  indicative = if (any(est$method == "M4")) list(M4 = paste(
    "M4 has only the quick run's reps (ruling R84 runs M5 and M6 only): indicative, not a Monte Carlo estimate")),
  bayes = bayes, runtime_by_method = runtime_by_method, runtime = runtime, worlds = worlds,
  notes = c(meta$notes,
    sprintf(paste("n = %d reps scored: the fast part ran 100 reps on scenarios a to c and the equal count that fit the 12 h mark on d to f (rulings R87, R90);",
                  "the Bayesian reps are in reps_by_method (rulings R84, R89, R91)"), length(unique(est$rep))),
    "perf after Morris, White and Crowther (2019): bias, RMSE, coverage and width of the 95% interval over the reps that gave an estimate; mcse_bias = sd(error) / sqrt(n_ok), mcse_coverage = sqrt(p (1 - p) / n)",
    "n_failed counts reps whose fit failed or broke the Task 12 rule in any stacked fit (ruling R19), and reps with no estimate where the truth exists; they stay out of bias and coverage (Review Focus 3)",
    "each rep is scored against its own truth: truth by intervention at the rep's seed (common random numbers), with the rep's re-drawn geo tests (ruling R18)",
    "E5_share has no coverage: a bootstrap interval of attribution credit is not an interval of E5's share (ruling R56)",
    paste("the marts use the oracle campaign mapping in every rep: the oracle arm (ruling R48). The Monte Carlo",
          "measures estimator error; classification error is measured on world-v1 (Tasks 8 and 11)"),
    "journeys: 200,000 people per rep (plan choice), attribution's observed arm only (Task 9)"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
path <- file.path(OUT, paste0(SCENARIO, ".json"))
jsonlite::write_json(plain(res), path, auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null", null = "null")
log_step("wrote %s", path)
