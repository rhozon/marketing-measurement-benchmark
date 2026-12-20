# Task 11 pipeline on world-v1 scenario a: MMM M1 to M6 (careful marts), M5 on the careless
# marts and on marts built with each classification arm; validation (prior and posterior
# predictive checks, LOO, simulation-based calibration); forecasts F1 and F2; budget plans O1 to O5
# evaluated in the world, regret against E6; value of information of candidate geo tests and
# the check in the world of four of them; regional reach and the cost of min_reach; sales
# decomposition; the plan proposal.
#
# Usage, from r/ (marts built by scripts/build_marts.py, Task 10 estimates in results/geo):
#   Rscript -e "targets::tar_config_set(store = file.path(Sys.getenv('MIX_DATA'), 'targets', 'case31'))"
#   Rscript -e "targets::tar_make()"
# The store lives under $MIX_DATA (ruling R71), never in the Drive folder; _targets.yaml, which
# holds its path, is not committed. MIX_SMOKE=1 runs every step with tiny settings (results go
# to $MIX_RESULTS, which must then be set elsewhere).
#
# Reads:
#   $MIX_DATA/world-v1/a/mixmarts.duckdb     careful (marts) and careless (careless_marts) marts;
#                                            staging.stg_campaign_map, the careful mart's mapping
#   $MIX_DATA/world-v1/a/raw, rep_0          raw exports and the world's controls, for the arm marts
#   $MIX_DATA/world-v1/a/_oracle/oracle_channel_mapping.csv   only to check that the embed_reviewed
#                                            mapping equals it campaign by campaign (ruling R69)
#   ../configs/experiments.yaml              the 2024 tests and the design rule
#   ../results/geo/estimates.json, design.json   G4 masked estimates (M6's priors), null SDs
#   ../results/attribution/estimates.json    A1 last-click conversions (O1)
#   ../results/classify/mapping_<arm>.csv    campaign-to-channel mapping of each arm
#   ../results/truth/world-v1/E1 to E7.json  read only to score estimates and plans
#   ../public/pop_uf.csv, uf_adjacency.csv   regions; neighbours (tv buffer)
# Writes:
#   ../results/mmm: estimates.json, curves.json, scores.json, coverage.json, validation.json,
#                   sbc.json, decomp.json, response_curves.json, meta.json, ppc_prior_<M>.png and
#                   ppc_posterior_<M>.png (M3 to M6)
#   ../results/budget: plans.json, truth_eval.json, metrics.json, evsi.json, checkin.json,
#                      reach.json, proposal.json
#   ../results/forecast: forecasts.json, scores.json
#   $MIX_DATA/world-v1/a/mixmarts_<arm>.duckdb, $MIX_DATA/world-v1/checkin/<test>, the store

library(targets)
suppressPackageStartupMessages(pkgload::load_all("mixfit", quiet = TRUE))

SMOKE <- identical(Sys.getenv("MIX_SMOKE"), "1")
MIX_DATA <- Sys.getenv("MIX_DATA", file.path(Sys.getenv("USERPROFILE", Sys.getenv("HOME")), "data",
                                             "marketing-measurement"))
REPO <- normalizePath("..", winslash = "/")
RESULTS <- Sys.getenv("MIX_RESULTS", file.path(REPO, "results"))
PYTHON <- Sys.getenv("MIX_PYTHON", file.path(Sys.getenv("USERPROFILE"), "venvs", "mix312", "Scripts", "python.exe"))
WORLD <- file.path(MIX_DATA, "world-v1", "a")
if (SMOKE && normalizePath(RESULTS, winslash = "/", mustWork = FALSE) == file.path(REPO, "results")) {
  stop("MIX_SMOKE=1 writes tiny-setting results: set MIX_RESULTS outside the repo")
}
store <- normalizePath(targets::tar_config_get("store"), winslash = "/", mustWork = FALSE)
if (!startsWith(tolower(store), tolower(normalizePath(MIX_DATA, winslash = "/", mustWork = FALSE)))) {
  stop("the targets store must be under $MIX_DATA (ruling R71); run tar_config_set(store = ...) first")
}

FIT <- if (SMOKE) list(warmup = 100, sampling = 100, pre_warmup = 50, n_sets = 1L) else
  list(warmup = 500, sampling = 2000, pre_warmup = 150, n_sets = N_SETS)
FIT_REFIT <- if (SMOKE) FIT else utils::modifyList(FIT, list(warmup = 1000))   # M5, M6 and arms (ruling R74)
PRIOR_FIT <- if (SMOKE) list(warmup = 100, sampling = 100, pre_warmup = 50) else
  list(warmup = 300, sampling = 250, pre_warmup = 100)                       # prior predictive fits
TIME_LIMIT <- 2 * 60 * 60                       # seconds per Stan fit (ruling R69)
CHAINS <- 4                                     # at most 4 chains at a time (shared laptop)
CONTROLS <- c("brand_queries", "pmc_demand")
PRIOR_ONLY <- "affiliate"                       # ruling R73, M5 and M6 only (R72's clicks: a variant)
E1_WINDOW <- c("2024-01-01", "2024-12-30")
GRID <- seq(0, 2, by = 0.2)                     # E3's multipliers
N_DRAWS_PLAN <- if (SMOKE) 60 else 400          # draws of the optimizers and of EVSI
EVSI_OUTCOMES <- if (SMOKE) 3 else 200
EVAL_REPS <- if (SMOKE) 2 else 20               # E6's reps (ruling R42: like for like)
SBC_SIMS <- if (SMOKE) 3 else 100
ROBYN <- if (SMOKE) list(iterations = 60, trials = 1) else list(iterations = 2000, trials = 5)
MIN_REACH <- 0.95                               # ruling R71
WASHOUT <- 4                                    # ruling R65
ESS_FLAG <- 50                                  # ruling R68
ARMS <- c("rules", "embed", "prior_only")       # embed_reviewed and oracle reuse M5 careful (R69)
# four 13-week windows covering 2024; STL needs more than two years (104
# weeks) of history, so the first origin is the first week of 2024
FORECAST_ORIGINS <- c("2024-01-01", "2024-04-01", "2024-07-01", "2024-09-30")
MARGIN_RATE <- 0.25                             # configs/world.yaml, ruling R71

# ---------------------------------------------------------------- glue

plain <- function(x) {
  if (is.data.frame(x)) {
    x <- as.data.frame(x)
    rownames(x) <- NULL
    return(x)
  }
  if (is.list(x)) return(lapply(x, plain))
  x
}

write_out <- function(x, dir, name) {
  path <- file.path(RESULTS, dir, name)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  jsonlite::write_json(plain(x), path, auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null", null = "null")
  path
}

plan_truth <- function(...) {
  processx::run(PYTHON, c("-X", "utf8", "-m", "scripts.plan_truth", ...), wd = REPO, error_on_status = TRUE)
  invisible(TRUE)
}

read_mart <- function(path, schema = "marts", grid = NULL) {
  con <- DBI::dbConnect(duckdb::duckdb(), path, read_only = TRUE)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  p <- DBI::dbGetQuery(con, sprintf("select * from %s.mmm_geo_week", schema))
  p$week <- as.Date(p$week)
  p$tracking_flag <- NULL
  dropped <- character()
  if (!is.null(grid)) {
    dropped <- sort(unique(format(p$week[!p$week %in% grid])))
    p <- p[p$week %in% grid, ]
  }
  p <- tibble::as_tibble(p[order(p$uf, p$week), ])
  if (anyNA(p$sales) || nrow(p) != length(unique(p$uf)) * length(unique(p$week))) stop("the mart is not a full UF-week grid")
  attr(p, "dropped_weeks") <- dropped
  p
}

read_experiment_spend <- function(path) {
  con <- DBI::dbConnect(duckdb::duckdb(), path, read_only = TRUE)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  s <- DBI::dbGetQuery(con, "select test_id, channel, uf, week, spend_channel from marts.experiments")
  s$week <- as.Date(s$week)
  s
}

load_tests <- function(path) {
  tests <- yaml::read_yaml(path)$tests
  names(tests) <- vapply(tests, `[[`, "", "test_id")
  masks <- lapply(names(tests), function(id) geo_pre_mask(tests, id, WASHOUT))
  for (i in seq_along(tests)) {
    tests[[i]]$pre_mask <- masks[[i]]
    tests[[i]]$applied <- TRUE
  }
  tests
}

# M6's experiment priors (carries, R64, R65, R67): G4 masked (T1 has no earlier test: "none"),
# with the design's buffer; mean = lift / observed spend changed, sd = interval half-width /
# 1.96 / spend changed; each prior on the lift between the test's arms in its cells.
geo_priors <- function(path, tests, spend) {
  est <- jsonlite::read_json(path, simplifyVector = TRUE)
  g4 <- est[est$method == "G4" & est$pre_mask %in% c("masked", "none") & est$buffer %in% c("with", "none"), ]
  if (!setequal(g4$test_id, names(tests)) || anyDuplicated(g4$test_id)) stop("one G4 main row per test expected")
  g4 <- g4[match(names(tests), g4$test_id), ]
  sc <- vapply(names(tests), function(id) geo_spend_changed(spend[spend$test_id == id, ], tests[[id]]), numeric(1))
  if (any(abs(sc / g4$spend_changed - 1) > 1e-6)) stop("observed spend changed differs from results/geo/estimates.json")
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

# R69: embed_reviewed reuses M5 careful only if its mapping equals the oracle mapping campaign
# by campaign, and so does the careful mart's own mapping.
check_reuse <- function(reviewed_csv, oracle_csv, marts_path) {
  rev <- utils::read.csv(reviewed_csv, stringsAsFactors = FALSE)
  ora <- utils::read.csv(oracle_csv, stringsAsFactors = FALSE)
  con <- DBI::dbConnect(duckdb::duckdb(), marts_path, read_only = TRUE)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  mart <- DBI::dbGetQuery(con, "select campaign_id, channel, mapping_arm from staging.stg_campaign_map")
  differ <- function(a) {
    m <- merge(a[c("campaign_id", "channel")], ora[c("campaign_id", "channel")], by = "campaign_id", all = TRUE)
    sum(is.na(m$channel.x) | is.na(m$channel.y) | m$channel.x != m$channel.y)
  }
  out <- list(n_campaigns = nrow(ora), differ_embed_reviewed = differ(rev), differ_careful_mart = differ(mart),
              careful_mart_arm = unique(mart$mapping_arm))
  if (out$differ_embed_reviewed > 0 || out$differ_careful_mart > 0) {
    stop("embed_reviewed or the careful mart differ from the oracle mapping: M5 careful cannot be reused")
  }
  out
}

build_arm_mart <- function(arm, mapping) {
  out <- file.path(WORLD, sprintf("mixmarts_%s.duckdb", arm))
  if (basename(out) == "mixmarts.duckdb") stop("never overwrite the canonical mart")
  processx::run(PYTHON, c("-X", "utf8", "scripts/build_marts.py", "--raw", file.path(WORLD, "raw"), "--duckdb", out,
                          "--world", file.path(WORLD, "rep_0"), "--mapping", mapping, "--mapping-arm", arm),
                wd = REPO, error_on_status = TRUE)
  out
}

fit_stan <- function(panel, spec, seed) {
  fit_mmm_safe(panel, spec, seed = seed, chains = CHAINS, parallel_chains = CHAINS, warmup = FIT$warmup,
               sampling = FIT$sampling, pre_warmup = FIT$pre_warmup, n_sets = FIT$n_sets, time_limit = TIME_LIMIT)
}

# M5, M6 and the arms with the longer warmup of ruling R74 (other settings as fit_stan); a fit
# that still breaks the strict rule keeps its flag and is not refitted again
fit_stan_refit <- function(panel, spec, seed) {
  fit_mmm_safe(panel, spec, seed = seed, chains = CHAINS, parallel_chains = CHAINS, warmup = FIT_REFIT$warmup,
               sampling = FIT_REFIT$sampling, pre_warmup = FIT_REFIT$pre_warmup, n_sets = FIT_REFIT$n_sets,
               time_limit = TIME_LIMIT)
}

# M3 at a rolling origin (ruling R79): the fit window ends at `fit_end`
fit_stan_at <- function(panel, spec, seed, fit_end) {
  fit_mmm_safe(panel, spec, seed = seed, chains = CHAINS, parallel_chains = CHAINS, warmup = FIT$warmup,
               sampling = FIT$sampling, pre_warmup = FIT$pre_warmup, n_sets = FIT$n_sets, time_limit = TIME_LIMIT,
               fit_end = fit_end)
}

# Robyn and nevergrad seeded (ruling R76: the seed as an integer, see fit_robyn)
fit_m2 <- function(panel) {
  t0 <- proc.time()[["elapsed"]]
  tryCatch(fit_robyn(panel, iterations = ROBYN$iterations, trials = ROBYN$trials, cores = CHAINS, seed = 1L,
                     python = dirname(dirname(PYTHON))),
           error = function(e) mmm_failed(NULL, e, panel_channels(panel), proc.time()[["elapsed"]] - t0, "M2"))
}

spec_m5 <- function() mmm_spec(hier = TRUE, controls = CONTROLS, prior_only = PRIOR_ONLY)

# Prior predictive check of a careful fit (spec 4.3): its heaviest shape set, likelihood off
prior_check_of <- function(fit, panel, seed) {
  out <- tryCatch(prior_check(fit, panel, n_draws = 400, seed = seed, chains = CHAINS, warmup = PRIOR_FIT$warmup,
                              sampling = PRIOR_FIT$sampling, pre_warmup = PRIOR_FIT$pre_warmup,
                              time_limit = TIME_LIMIT),
                  error = function(e) list(plot = NULL, ppc = NULL, diag = NULL, error = conditionMessage(e)))
  out$fit <- NULL
  out
}

save_plot <- function(plot, name) {
  path <- file.path(RESULTS, "mmm", name)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(path, plot, width = 9, height = 4.5, dpi = 120)
  path
}

# E1 and E2 coverage of the truth by method, arm, estimand and horizon, with and without
# affiliate (ruling R73: affiliate is prior only in M5 and M6); rows with an NA estimate are left out
coverage_table <- function(scores) {
  s <- as.data.frame(scores[scores$estimand %in% c("E1", "E2") & !is.na(scores$covered), ])
  one <- function(d, set) {
    key <- paste(d$method, d$arm, d$estimand, d$horizon, sep = "|")
    do.call(rbind, lapply(split(d, key), function(x) {
      tibble::tibble(method = x$method[1], arm = x$arm[1], estimand = x$estimand[1], horizon = x$horizon[1],
                     channels = set, n = nrow(x), covered = sum(x$covered), coverage = mean(x$covered))
    }))
  }
  out <- rbind(one(s, "with affiliate"), one(s[s$channel != "affiliate", ], "without affiliate"))
  out[order(out$method, out$arm, out$estimand, out$horizon, out$channels), ]
}

# E1 (fit window 2024), E2, and for hierarchical Stan fits the model's iROAS over each 2024
# test's cells (E4 analogue, ruling R67), with the data arm.
fit_estimates <- function(fit, panel, arm, tests) {
  rows <- list(mmm_iroas(fit, panel, E1_WINDOW), mmm_mroas(fit, panel))
  if (identical(fit$type, "stan") && isTRUE(fit$meta$hier)) {
    rows <- c(rows, lapply(tests, function(t) {
      v <- mmm_cell_iroas(fit, panel, t)
      note <- attr(v, "note")
      if (all(is.na(v))) {             # cells under MIN_SPEND: NA with the note "spend too small"
        return(tibble::tibble(method = fit$method, estimand = "E4", channel = t$channel, test_id = t$test_id,
                              value = NA_real_, lo = NA_real_, hi = NA_real_, note = note))
      }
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

curve_summary <- function(fit, panel, arm) {
  cv <- mmm_curve(fit, panel, GRID)
  s <- do.call(rbind, lapply(split(cv, list(cv$channel, cv$mult), drop = TRUE), function(d) {
    q <- if (all(is.na(d$incr))) c(NA_real_, NA_real_) else stats::quantile(d$incr, c(0.025, 0.975), names = FALSE)
    tibble::tibble(channel = d$channel[1], mult = d$mult[1], mean = mean(d$incr), lo = q[1], hi = q[2],
                   spend = d$spend[1])
  }))
  s$method <- fit$method
  s$arm <- arm
  s[order(s$channel, s$mult), ]
}

truth_rows <- function(dir) {
  out <- lapply(sprintf("E%d", 1:7), function(e) jsonlite::read_json(file.path(dir, paste0(e, ".json")), simplifyVector = TRUE))
  stats::setNames(out, sprintf("E%d", 1:7))
}

score_estimates <- function(est, curves, truth) {
  t1 <- truth$E1[truth$E1$quantity == "iroas", c("channel", "horizon", "value")]
  t2 <- truth$E2[truth$E2$quantity == "mroas", c("channel", "value")]
  t4 <- truth$E4[truth$E4$quantity == "iroas", c("test_id", "value")]
  sc <- function(e, truth_value, horizon) {
    tibble::tibble(method = e$method, arm = e$arm, estimand = e$estimand, channel = e$channel, test_id = e$test_id,
                   horizon = horizon, value = e$value, lo = e$lo, hi = e$hi, truth = truth_value,
                   error = e$value - truth_value, rel_error = (e$value - truth_value) / abs(truth_value),
                   covered = truth_value >= e$lo & truth_value <= e$hi)
  }
  e1 <- est[est$estimand == "E1", ]
  e2 <- est[est$estimand == "E2", ]
  e4 <- est[est$estimand == "E4", ]
  rows <- list(
    sc(e1, t1$value[match(paste(e1$channel, "short13"), paste(t1$channel, t1$horizon))], "short13"),
    sc(e1, t1$value[match(paste(e1$channel, "total"), paste(t1$channel, t1$horizon))], "total"),
    sc(e2, t2$value[match(e2$channel, t2$channel)], "2024"),
    sc(e4, t4$value[match(e4$test_id, t4$test_id)], "test cells"))
  t3 <- truth$E3[truth$E3$quantity == "incr_sales", c("channel", "mult", "value")]
  cv <- curves[curves$mult > 0, ]
  tv <- t3$value[match(paste(cv$channel, round(cv$mult, 6)), paste(t3$channel, round(t3$mult, 6)))]
  rows <- c(rows, list(tibble::tibble(method = cv$method, arm = cv$arm, estimand = "E3", channel = cv$channel,
                                      test_id = sprintf("mult %.1f", cv$mult), horizon = "2024", value = cv$mean,
                                      lo = cv$lo, hi = cv$hi, truth = tv, error = cv$mean - tv,
                                      rel_error = (cv$mean - tv) / abs(tv), covered = tv >= cv$lo & tv <= cv$hi)))
  do.call(rbind, rows)
}

fit_meta <- function(fit, arm) {
  d <- fit$diag
  base <- list(method = fit$method, arm = arm, type = fit$type, failed = inherits(fit, "mmm_failed"),
               error = if (inherits(fit, "mmm_failed")) fit$error else NULL, diag = as.list(d[1, ]))
  if (identical(fit$type, "stan")) {
    base$stack <- fit$stack[, c("set", "label", "heldout_rmse", "weight", "rhat_max", "ess_bulk_min", "n_divergent",
                                "n_draws", "seconds", "failed")]
    base$dropped_channels <- fit$meta$dropped
    base$drivers <- as.list(fit$meta$driver)
    base$commission <- fit$meta$commission
    if (!is.null(fit$meta$prior_only)) {
      base$prior_only <- list(channels = I(fit$meta$prior_only$channels), note = fit$meta$prior_only$note,
                              reference_cost = as.list(fit$meta$prior_only$ref_total))
    }
  }
  if (identical(fit$type, "robyn")) base$robyn <- list(selected = fit$selected, n_models = fit$n_models,
                                                       n_front = fit$n_front, check = fit$check)
  base
}

validation_rows <- function(fit, arm) {
  v <- validate_fit(fit)
  list(method = fit$method, arm = arm, ppc = v$ppc, loo = v$loo, diag = as.list(fit$diag[1, ]))
}

# O1's last-click ROAS (carries): A1 on the observed arm, raw release; credited conversions over
# all journey conversions (credited and unattributed) times Q4 2024 sales over the channel's Q4
# 2024 spend. Only the ratios matter to the rule.
last_click_roas <- function(path, panel) {
  a <- jsonlite::read_json(path, simplifyVector = TRUE)
  a1 <- a[a$method == "A1" & a$arm == "observed" & a$privacy == "raw", ]
  conv <- stats::setNames(as.numeric(a1$value), a1$channel)
  unattributed <- as.numeric(sub(".* ([0-9]+) conversion\\(s\\) without a click.*", "\\1", a1$note[1]))
  total <- sum(conv) + if (is.finite(unattributed)) unattributed else 0
  start <- as.Date(JOURNEY_START)
  q4 <- panel[panel$week + 6 >= start & panel$week <= start + JOURNEY_DAYS - 1, ]
  spend <- vapply(names(conv), function(ch) sum(q4[[paste0("spend_", ch)]]), numeric(1))
  list(roas = conv / total * sum(q4$sales) / spend, conversions = conv, unattributed = unattributed,
       q4_sales = sum(q4$sales), q4_spend = spend, weeks = range(q4$week))
}

named <- function(p) if (is.data.frame(p)) stats::setNames(p$spend, p$channel) else unlist(p)
plan_entry <- function(name, spend) list(name = name, spend = as.list(named(spend)))

# Posterior mean and 90% interval of the model's incremental sales of each plan (reference year).
plan_values <- function(fit, plans, current, k) {
  K <- response_kernel(thin_fit(fit, N_DRAWS_PLAN))
  do.call(rbind, lapply(names(plans), function(nm) {
    m <- named(plans[[nm]])[names(current)] / current
    v <- kernel_value(K, m * k[names(current)])
    q <- stats::quantile(v, c(0.05, 0.95), names = FALSE)
    tibble::tibble(plan = nm, model_incr_mean = mean(v), model_incr_lo = q[1], model_incr_hi = q[2])
  }))
}

yaml_rule <- function(path, adjacency) {
  r <- yaml::read_yaml(path)$rule
  strata <- unlist(r$strata)
  list(units = names(strata), strata = strata, k = r$k, capped = unlist(r$capped), pool = unlist(r$pool),
       exclude = character(), buffer = character(), adjacency = adjacency, min_donors = as.integer(r$min_donors))
}

null_sds <- function(path, n_treat = 10, weeks = 8) {
  cells <- jsonlite::read_json(path, simplifyVector = TRUE)$null_grid$cells
  cell <- cells[cells$n_treat == n_treat & cells$weeks == weeks, ]
  if (nrow(cell) != 1) stop("no null_grid cell at ", n_treat, " UFs x ", weeks, " weeks")
  cols <- grep("^null_sd_iroas_", names(cell), value = TRUE)
  stats::setNames(as.numeric(cell[1, cols]), sub("^null_sd_iroas_", "", cols))
}

checkin_world <- function(cand) {
  out <- file.path(MIX_DATA, "world-v1", "checkin", cand$test_id)
  plan_truth("checkin", "--test-id", cand$test_id, "--channel", cand$channel, "--ufs", paste(cand$ufs, collapse = " "),
             "--start", format(cand$start), "--end", format(cand$end), "--out", out)
  out
}

# The check-in test analysed as Task 10 did (G4, masked pre-period, observed spend changed),
# then M6 reweighted and the plan re-optimized (ruling R68).
checkin_analysis <- function(world_dir, cand, tests, sds, fit, panel, current, total, cap, k) {
  pw <- read_panel(world_dir)
  t <- cand
  t$pre_mask <- geo_pre_mask(c(unname(tests), list(t)), t$test_id, WASHOUT)
  g <- geo_asc(pw, t)
  spend <- data.frame(uf = pw$uf, week = pw$week, spend_channel = pw[[paste0("spend_", t$channel)]])
  changed <- geo_spend_changed(spend, t)
  if (!is.finite(changed) || changed < MIN_SPEND) stop("check-in test ", t$test_id, ": spend too small")
  y <- g$value / changed
  sd_ci <- (g$hi - g$lo) / (2 * stats::qnorm(0.975)) / changed
  up <- checkin_update(fit, analogue_test(cand), y = y, sd = sds[[t$channel]], panel = panel, current = current,
                       total = total, cap = cap, k = k, n_draws = N_DRAWS_PLAN, ess_flag = ESS_FLAG)
  list(test_id = t$test_id, channel = t$channel, ufs = t$ufs, controls = t$controls,
       exclude_donors = t$exclude_donors, start = format(t$start), end = format(t$end),
       lift = g$value, lift_lo = g$lo, lift_hi = g$hi, spend_changed = changed, iroas = y, sd_null = sds[[t$channel]],
       sd_interval = sd_ci, ess = up$ess, ess_flag = up$flag, theta_prior_mean = up$theta_mean,
       theta_prior_sd = up$theta_sd, theta_post_mean = up$post_mean, theta_post_sd = up$post_sd,
       gain_model = up$gain_model, plan = up$plan, plan_star = up$plan_star)
}

# M5 per classification arm, one element of fit_M5_arm's field per arm, named
# M5_<arm>
by_arm <- function(fits, field) {
  stats::setNames(lapply(fits, `[[`, field), paste0("M5_", vapply(fits, `[[`, "", "arm")))
}

# UF lists stay JSON arrays when they hold a single UF
as_arrays <- function(x) {
  for (v in intersect(c("ufs", "controls", "exclude_donors"), names(x))) x[[v]] <- I(as.character(x[[v]]))
  x
}

national_sales_by_week <- function(panel) {
  n <- national_panel(panel)
  tibble::tibble(week = n$week, sales = n$sales)
}

score_forecast <- function(fc, actual, train) {
  d <- merge(fc, actual, by = "week")
  do.call(rbind, lapply(split(d, d$model), function(x) {
    tibble::tibble(model = x$model[1], n_weeks = nrow(x), mase = mase(x$sales, x$mean, train),
                   mape = mean(abs(x$sales - x$mean) / x$sales), coverage80 = interval_coverage(x$sales, x$lo80, x$hi80),
                   coverage95 = interval_coverage(x$sales, x$lo95, x$hi95))
  }))
}

# Base forecasts from each 2024 origin, 13 weeks ahead, with M3 fitted at the origin (ruling
# R79; model "M3", its reference year's buying repeated); scored on observed national sales.
rolling_origins <- function(panel, m3_fits) {
  nat <- national_sales_by_week(panel)
  do.call(rbind, lapply(m3_fits, function(x) {
    o <- x$origin
    fc <- forecast_base(panel, h = 13, fit_end = o)
    if (identical(x$fit$type, "stan")) {
      m3 <- forecast_plan(x$fit, numeric(), panel, h = 13, n_draws = 1000)
      m3$model <- "M3"
      fc <- rbind(fc, m3)
    }
    s <- score_forecast(fc, nat, nat$sales[nat$week <= as.Date(o)])
    s$origin <- o
    s
  }))
}

e7_table <- function(truth_e7, extra) {
  base <- truth_e7[, c("plan", "week", "value")]
  ex <- extra[, c("plan", "week", "value")]
  out <- rbind(base, ex[!ex$plan %in% base$plan, ])
  out$week <- as.Date(out$week)
  names(out)[names(out) == "value"] <- "sales"
  out
}

# ---------------------------------------------------------------- pipeline

tar_option_set(format = "rds", memory = "auto", garbage_collection = 1L)

c(
  # data
  tar_target(marts_file, file.path(WORLD, "mixmarts.duckdb"), format = "file"),
  tar_target(experiments_file, file.path(REPO, "configs", "experiments.yaml"), format = "file"),
  tar_target(geo_file, file.path(REPO, "results", "geo", "estimates.json"), format = "file"),
  tar_target(design_file, file.path(REPO, "results", "geo", "design.json"), format = "file"),
  tar_target(attribution_file, file.path(REPO, "results", "attribution", "estimates.json"), format = "file"),
  tar_target(panel, read_mart(marts_file)),
  tar_target(panel_careless, read_mart(marts_file, "careless_marts", grid = sort(unique(panel$week)))),
  tar_target(exp_spend, read_experiment_spend(marts_file)),
  tar_target(tests, load_tests(experiments_file)),
  tar_target(priors, geo_priors(geo_file, tests, exp_spend)),
  tar_target(truth, truth_rows(file.path(REPO, "results", "truth", "world-v1"))),
  tar_target(regions, utils::read.csv(file.path(REPO, "public", "pop_uf.csv"), stringsAsFactors = FALSE)[c("uf", "region")]),
  tar_target(adjacency, {
    a <- utils::read.csv(file.path(REPO, "public", "uf_adjacency.csv"), stringsAsFactors = FALSE)
    stats::setNames(strsplit(a$neighbors, " "), a$uf)
  }),
  tar_target(bounds, {
    out <- file.path(dirname(store), "case31_bounds.json")
    plan_truth("bounds", "--out", out)
    b <- jsonlite::read_json(out, simplifyVector = TRUE)
    list(current = unlist(b$current), lower = vapply(b$bounds, `[[`, 0, "lower"),
         upper = vapply(b$bounds, `[[`, 0, "upper"))
  }),
  tar_target(reuse_check, check_reuse(file.path(REPO, "results", "classify", "mapping_embed_reviewed.csv"),
                                      file.path(WORLD, "_oracle", "oracle_channel_mapping.csv"), marts_file)),

  # fits on the careful marts (M5 first: the wall-time re-projection, ruling R69)
  tar_target(fit_M5, fit_stan_refit(panel, spec_m5(), seed = 1005)),
  tar_target(fit_M6, fit_stan_refit(panel, mmm_spec(hier = TRUE, controls = CONTROLS, roi_prior = priors,
                                                    prior_only = PRIOR_ONLY), seed = 1006)),
  tar_target(fit_M1, fit_loglog(panel)),
  tar_target(fit_M3, fit_stan(panel, mmm_spec(), seed = 1003)),
  tar_target(fit_M4, fit_stan(panel, mmm_spec(hier = TRUE), seed = 1004)),
  tar_target(fit_M2, fit_m2(panel)),
  # M5 on the careless marts and on each classification arm's marts
  tar_target(fit_M5_careless, fit_stan_refit(panel_careless, spec_m5(), seed = 1105)),
  tar_target(arm, ARMS),
  tar_target(arm_mart, build_arm_mart(arm, file.path(REPO, "results", "classify", sprintf("mapping_%s.csv", arm))),
             pattern = map(arm), format = "file", iteration = "list"),
  tar_target(fit_M5_arm, {
    p <- read_mart(arm_mart)
    f <- fit_stan_refit(p, spec_m5(), seed = 1205)
    list(arm = arm, fit = f, est = fit_estimates(f, p, arm, list()), meta = fit_meta(f, arm),
         validation = validation_rows(f, arm))
  }, pattern = map(arm, arm_mart), iteration = "list"),

  # estimates and scores
  tar_target(estimates, {
    careful <- lapply(list(M1 = fit_M1, M2 = fit_M2, M3 = fit_M3, M4 = fit_M4, M5 = fit_M5, M6 = fit_M6),
                      fit_estimates, panel = panel, arm = "careful", tests = tests)
    careless <- fit_estimates(fit_M5_careless, panel_careless, "careless", list())
    arms <- lapply(fit_M5_arm, `[[`, "est")
    m5 <- careful$M5[careful$M5$estimand %in% c("E1", "E2"), ]
    reused <- lapply(c("embed_reviewed", "oracle"), function(a) {
      r <- m5
      r$arm <- a
      r$note <- paste0(ifelse(is.na(r$note), "", paste0(r$note, "; ")),
                       "reuses M5 careful: the mapping equals the oracle mapping campaign by campaign (ruling R69)")
      r
    })
    do.call(rbind, c(careful, list(careless), arms, reused))
  }),
  tar_target(curves, rbind(do.call(rbind, lapply(list(fit_M3, fit_M4, fit_M5, fit_M6), curve_summary, panel = panel,
                                                  arm = "careful")),
                           curve_summary(fit_M5_careless, panel_careless, "careless"))),
  tar_target(scores, score_estimates(estimates, curves, truth)),
  tar_target(estimates_json, write_out(estimates, "mmm", "estimates.json"), format = "file"),
  tar_target(curves_json, write_out(curves, "mmm", "curves.json"), format = "file"),
  tar_target(scores_json, write_out(scores, "mmm", "scores.json"), format = "file"),
  tar_target(coverage, coverage_table(scores)),
  tar_target(coverage_json, write_out(list(coverage = coverage,
                                           note = paste("share of E1 and E2 intervals (95%) covering the truth, with and",
                                                        "without affiliate, whose M5 and M6 rows are its lognormal(0, 1)",
                                                        "prior (ruling R73); NA estimates left out")),
                                      "mmm", "coverage.json"), format = "file"),

  # validation
  tar_target(validation, c(lapply(list(M3 = fit_M3, M4 = fit_M4, M5 = fit_M5, M6 = fit_M6), validation_rows,
                                  arm = "careful"),
                           list(careless = validation_rows(fit_M5_careless, "careless")),
                           by_arm(fit_M5_arm, "validation"))),
  tar_target(ppc_plots, lapply(list(M3 = fit_M3, M4 = fit_M4, M5 = fit_M5, M6 = fit_M6),
                               function(f) validate_fit(f)$ppc_plot)),
  tar_target(prior_M3, prior_check_of(fit_M3, panel, seed = 2003)),
  tar_target(prior_M4, prior_check_of(fit_M4, panel, seed = 2004)),
  tar_target(prior_M5, prior_check_of(fit_M5, panel, seed = 2005)),
  tar_target(prior_M6, prior_check_of(fit_M6, panel, seed = 2006)),
  tar_target(validation_json, {
    pri <- list(M3 = prior_M3, M4 = prior_M4, M5 = prior_M5, M6 = prior_M6)
    out <- lapply(names(validation), function(nm) {
      v <- validation[[nm]][c("method", "arm", "ppc", "loo", "diag")]
      if (nm %in% names(pri)) {
        v$prior_ppc <- pri[[nm]]$ppc
        v$prior_diag <- if (is.null(pri[[nm]]$diag)) pri[[nm]]$error else as.list(pri[[nm]]$diag[1, ])
      }
      v
    })
    write_out(stats::setNames(out, names(validation)), "mmm", "validation.json")
  }, format = "file"),
  tar_target(check_plots, {
    pri <- list(M3 = prior_M3, M4 = prior_M4, M5 = prior_M5, M6 = prior_M6)
    c(unlist(lapply(names(ppc_plots), function(nm) {
      if (!is.null(ppc_plots[[nm]])) save_plot(ppc_plots[[nm]], sprintf("ppc_posterior_%s.png", nm))
    })), unlist(lapply(names(pri), function(nm) {
      if (!is.null(pri[[nm]]$plot)) save_plot(pri[[nm]]$plot, sprintf("ppc_prior_%s.png", nm))
    })))
  }, format = "file"),
  tar_target(sbc, {
    t0 <- proc.time()[["elapsed"]]
    res <- run_sbc(sbc_spec(), n_sims = SBC_SIMS, seed = 11)
    u <- sbc_uniformity(res)
    list(uniformity = u, threshold = 0.01 / nrow(u), pass = all(u$p_value > 0.01 / nrow(u)),
         n_sims = SBC_SIMS, seconds = proc.time()[["elapsed"]] - t0,
         n_divergent = sum(res$backend_diagnostics$n_divergent, na.rm = TRUE))
  }),
  tar_target(sbc_json, write_out(sbc, "mmm", "sbc.json"), format = "file"),
  tar_target(meta_json, write_out(list(
    fits = c(lapply(list(M1 = fit_M1, M2 = fit_M2, M3 = fit_M3, M4 = fit_M4, M5 = fit_M5, M6 = fit_M6), fit_meta,
                    arm = "careful"), list(careless = fit_meta(fit_M5_careless, "careless")),
             by_arm(fit_M5_arm, "meta")),
    reuse_check = reuse_check, careless_dropped_weeks = attr(panel_careless, "dropped_weeks"),
    priors = priors[c("test_id", "channel", "mean", "sd", "start", "end", "scale", "spend_changed")],
    settings = list(fit = FIT, fit_refit = FIT_REFIT, prior_fit = PRIOR_FIT, time_limit = TIME_LIMIT, chains = CHAINS,
                    controls = CONTROLS, prior_only = I(PRIOR_ONLY), smoke = SMOKE),
    notes = c("M1 to M4 take affiliate by its spend; in M5 and M6 affiliate is prior only (ruling R73): out of the sales and brand queries equations, its iROAS keeps the lognormal(0, 1) prior with no data update, and its response is linear in its cost (the export's commission rate times the sales the platform attributes to it), counted as a change against the reference year, never as a level",
              "affiliate's average sales sit in the M5 and M6 base, so the decomposition shows no affiliate level (not separable)",
              "the clicks-exposure results of ruling R72 (commit b7c34f3) are kept in results/mmm/variant_affiliate_clicks.json",
              "M5, M6, M5 careless and the arms use 1000 warmup iterations (ruling R74); M3 and M4 keep 500",
              "M6's test cells stay in its likelihood while the experiment prior also informs them (ruling R67): its intervals are optimistic",
              "T3's observed spend changed is 18 to 22% below E4's, so its prior iROAS runs about 1.2x the E4-based value (carries; not corrected with truth)")),
    "mmm", "meta.json"), format = "file"),

  # decomposition and response curves (M6)
  tar_target(decomp, mmm_decomp(fit_M6, panel)),
  tar_target(decomp_json, write_out(decomp, "mmm", "decomp.json"), format = "file"),

  # budget (plans in plan units, R26; the reference year is 2024 with the test cells restored)
  tar_target(ref_M5, with_reference(fit_M5, panel, tests)),
  tar_target(ref_M6, with_reference(fit_M6, panel, tests)),
  tar_target(response_draws, mmm_response_draws(ref_M6, n = N_DRAWS_PLAN)),
  tar_target(response_json, write_out(list(method = response_draws$method, grid = response_draws$grid,
                                           reference_spend = as.list(response_draws$reference_spend),
                                           curves = lapply(response_draws$curves, function(m) {
                                             list(mean = colMeans(m), lo = apply(m, 2, stats::quantile, 0.05, names = FALSE),
                                                  hi = apply(m, 2, stats::quantile, 0.95, names = FALSE))
                                           })), "mmm", "response_curves.json"), format = "file"),
  tar_target(current, bounds$current),
  tar_target(total, sum(bounds$current)),
  tar_target(cap, c(search_brand = bounds$upper[["search_brand"]])),
  tar_target(k5, plan_multipliers(ref_M5, current)),
  tar_target(k6, plan_multipliers(ref_M6, current)),
  tar_target(roas_lc, last_click_roas(attribution_file, panel)),
  tar_target(reach_rule, min_reach_of(panel, names(current), regions, floor = MIN_REACH)),
  tar_target(plan_O1, rule_last_click(roas_lc$roas, current, total, cap = cap)),
  tar_target(plan_O2, optimize_budget(ref_M5, current, total, cap = cap, k = k5, n_draws = N_DRAWS_PLAN)),
  tar_target(plan_O3, optimize_budget(ref_M6, current, total, cap = cap, k = k6, n_draws = N_DRAWS_PLAN)),
  tar_target(plan_O4, optimize_budget(ref_M6, current, total, cap = cap, k = k6, n_draws = N_DRAWS_PLAN,
                                      objective = "p20")),
  tar_target(plan_O3_reach, optimize_budget(ref_M6, current, total, cap = cap, k = k6, n_draws = N_DRAWS_PLAN,
                                            min_reach = reach_rule)),
  tar_target(plan_O5, {
    e6 <- truth$E6[truth$E6$quantity == "plan_spend" & truth$E6$plan == "oracle", ]
    stats::setNames(e6$value, e6$channel)[names(current)]
  }),
  tar_target(plans, list(O1 = named(plan_O1), O2 = named(plan_O2), O3 = named(plan_O3), O4 = named(plan_O4),
                         O5 = plan_O5, current = current, O3_reach = named(plan_O3_reach))),
  tar_target(plans_json, write_out(list(world = "world-v1", year = 2025L,
                                        plans = unname(Map(plan_entry, names(plans), plans))),
                                   "budget", "plans.json"), format = "file"),
  tar_target(plans_truth, {
    out <- file.path(RESULTS, "budget", "truth_eval.json")
    plan_truth("eval", "--plans", plans_json, "--out", out, "--reps", EVAL_REPS)
    jsonlite::read_json(out, simplifyVector = TRUE)
  }),
  tar_target(metrics, {
    m <- budget_metrics(plans_truth, oracle = "O5", current = "current", margin_rate = MARGIN_RATE)
    m$mcse <- plans_truth$mcse[match(m$plan, plans_truth$plan)]
    pv <- plan_values(ref_M6, plans, current, k6)
    m <- merge(m, pv, by = "plan", sort = FALSE)
    e6 <- truth$E6[truth$E6$quantity == "incr_sales", ]
    list(metrics = m, e6_incr_sales = stats::setNames(e6$value, e6$plan),
         note = paste("regret against O5, the E6 oracle plan, evaluated on E6's reps and base (T1 to T3) with common",
                      "random numbers; spend_total is realised 2025 spend (R26, R42); incremental margin =",
                      "margin_rate x (incremental sales - the current plan's) - (realised spend - the current plan's)",
                      "(R71); model_incr: M6's posterior of each plan's incremental sales over its reference year"),
         roas_lc = roas_lc, k_M5 = as.list(k5), k_M6 = as.list(k6),
         optimizer = lapply(list(O2 = plan_O2, O3 = plan_O3, O4 = plan_O4, O3_reach = plan_O3_reach),
                            function(p) list(value = attr(p, "value"), value_current = attr(p, "value_current"),
                                             mult = as.list(attr(p, "mult")))))
  }),
  tar_target(metrics_json, write_out(metrics, "budget", "metrics.json"), format = "file"),

  # regional reach and the cost of min_reach
  tar_target(reach, list(
    free = reach_by_region(plan_O3, panel, current, regions),
    held = reach_by_region(plan_O3_reach, panel, current, regions),
    cost_model = reach_cost(plan_O3, plan_O3_reach),
    cost_true = {
      tt <- stats::setNames(plans_truth$incr_sales, plans_truth$plan)
      list(incr_free = tt[["O3"]], incr_held = tt[["O3_reach"]], cost = tt[["O3"]] - tt[["O3_reach"]])
    },
    floor = MIN_REACH, note = "spend-based reach: a region's media spend, each channel spread by its 2024 UF pattern (R71)")),
  tar_target(reach_json, write_out(reach, "budget", "reach.json"), format = "file"),

  # value of information (R70) and the check in the world (R68)
  tar_target(null_sd, null_sds(design_file)),
  tar_target(candidates, evsi_candidates(names(current), yaml_rule(experiments_file, NULL), adjacency = adjacency)),
  tar_target(evsi_table, {
    t0 <- proc.time()[["elapsed"]]
    e <- evsi(ref_M6, lapply(candidates, analogue_test), null_sd, n_outcomes = EVSI_OUTCOMES, panel = panel,
              current = current, total = total, cap = cap, k = k6, n_draws = N_DRAWS_PLAN, seed = DESIGN_SEED)
    attr(e, "seconds") <- proc.time()[["elapsed"]] - t0
    e
  }),
  tar_target(checkin_ids, {
    e <- evsi_table[is.finite(evsi_table$evsi), ]
    e <- e[order(-e$evsi), ]
    unique(c(utils::head(e$test_id, 3), utils::tail(e$test_id, 1)))
  }),
  tar_target(checkin_dir, checkin_world(candidates[[match(checkin_ids, vapply(candidates, `[[`, "", "test_id"))]]),
             pattern = map(checkin_ids), format = "file", iteration = "list"),
  tar_target(checkin, {
    cand <- candidates[[match(checkin_ids, vapply(candidates, `[[`, "", "test_id"))]]
    checkin_analysis(checkin_dir, cand, tests, null_sd, ref_M6, panel, current, total, cap, k6)
  }, pattern = map(checkin_ids, checkin_dir), iteration = "list"),
  tar_target(checkin_truth, {
    pl <- c(list(plan_entry("O3", plan_O3)),
            unname(lapply(checkin, function(x) plan_entry(paste0("checkin_", x$channel), x$plan))))
    pf <- write_out(list(world = "world-v1", year = 2025L, plans = pl), "budget", "checkin_plans.json")
    out <- file.path(RESULTS, "budget", "checkin_truth.json")
    plan_truth("eval", "--plans", pf, "--out", out, "--reps", EVAL_REPS)
    jsonlite::read_json(out, simplifyVector = TRUE)
  }),
  tar_target(evsi_json, write_out(list(
    evsi = evsi_table, seconds = attr(evsi_table, "seconds"), null_sd = as.list(null_sd),
    candidates = lapply(candidates, function(cn) as_arrays(cn[c("test_id", "channel", "ufs", "controls",
                                                                "exclude_donors", "start", "end", "analogue_start",
                                                                "analogue_end")])),
    note = paste("EVSI: mean over simulated results of M6's weighted posterior mean at the re-optimized plan minus at",
                 "the current optimum (R$ of incremental sales over the reference year); each candidate a switch-off",
                 "of 10 UFs x 8 weeks from 2025-01-06, its outcome in the model the iROAS over the same UFs and",
                 "calendar weeks of 2024 (ruling R70)")), "budget", "evsi.json"), format = "file"),
  tar_target(checkin_json, {
    tt <- stats::setNames(checkin_truth$incr_sales, checkin_truth$plan)
    o5 <- stats::setNames(plans_truth$incr_sales, plans_truth$plan)[["O5"]]
    rows <- unname(lapply(checkin, function(x) {
      nm <- paste0("checkin_", x$channel)
      c(as_arrays(x[setdiff(names(x), c("plan", "plan_star"))]),
        list(plan = as.list(named(x$plan)), evsi = evsi_table$evsi[evsi_table$test_id == x$test_id],
             incr_true = tt[[nm]], incr_true_O3 = tt[["O3"]], gain_true = tt[[nm]] - tt[["O3"]],
             regret = o5 - tt[[nm]], regret_O3 = o5 - tt[["O3"]],
             spend_total = checkin_truth$spend_total[checkin_truth$plan == nm]))
    }))
    write_out(list(checkin = rows, ess_flag_below = ESS_FLAG,
                   note = paste("each test simulated in world-v1 (seed 20261216, T1 to T3 kept) with common random",
                                "numbers; analysed by G4 with the masked pre-period; M6's draws reweighted by the normal",
                                "likelihood of its iROAS with the design's null SD, no refit (ruling R68)")),
              "budget", "checkin.json")
  }, format = "file"),

  # forecasts: F1 base (2025, h = 52, scored on observed 2025 sales) and F2 under plans (scored on E7)
  tar_target(current_model, k6 * reference_spend(ref_M6)),
  tar_target(forecast_f1, forecast_base(panel, h = 52, fit = ref_M6, plan = current_model, n_draws = 1000)),
  tar_target(origin, FORECAST_ORIGINS),
  tar_target(fit_M3_origin, list(origin = origin, fit = fit_stan_at(panel, mmm_spec(), seed = 1303, fit_end = origin)),
             pattern = map(origin), iteration = "list"),
  tar_target(forecast_rolling, rolling_origins(panel, fit_M3_origin)),
  tar_target(e7_extra, {
    pf <- write_out(list(world = "world-v1", year = 2025L,
                         plans = list(plan_entry("O1", plan_O1), plan_entry("O2", plan_O2), plan_entry("O3", plan_O3),
                                      plan_entry("O4", plan_O4))), "forecast", "e7_plans.json")
    out <- file.path(dirname(store), "case31_e7.json")
    plan_truth("e7", "--plans", pf, "--out", out, "--reps", EVAL_REPS, "--jobs", CHAINS)
    jsonlite::read_json(out, simplifyVector = TRUE)
  }),
  tar_target(forecast_f2, {
    e7 <- e7_table(truth$E7, e7_extra)
    do.call(rbind, lapply(c("current", "O1", "O2", "O3", "O4"), function(nm) {
      p <- if (nm == "current") current else named(plans[[nm]])
      fc <- forecast_plan(ref_M6, k6 * reference_spend(ref_M6) * p[names(k6)] / current[names(k6)], panel, h = 52,
                          n_draws = 1000)
      fc$plan <- nm
      fc$e7 <- e7$sales[e7$plan == nm][match(fc$week, e7$week[e7$plan == nm])]
      fc
    }))
  }),
  tar_target(forecast_json, write_out(list(f1 = forecast_f1, f2 = forecast_f2), "forecast", "forecasts.json"),
             format = "file"),
  tar_target(forecast_scores_json, {
    nat <- national_sales_by_week(panel)
    train <- nat$sales[nat$week <= as.Date(FIT_END)]
    f2 <- plan_forecast_scores(forecast_f2, train)
    write_out(list(f1_2025 = score_forecast(forecast_f1, nat, train), f1_rolling_2024 = forecast_rolling, f2 = f2,
                   note = paste("F1 scored on observed 2025 national sales (MASE against the seasonal naive on the fit",
                                "window, lag 52); the 2024 rolling origins add M3 fitted at each origin, its reference",
                                "year's buying repeated (R79); F2 on E7, the expected sales of each plan, with weekly",
                                "MASE against E7 (R80; coverage of an expected value by a predictive interval runs",
                                "high); M6 holds pmc_demand at last year's values (R71) and draws brand queries from",
                                "their equation; affiliate enters M6's forecasts as its change against the reference",
                                "year (R73)")),
              "forecast", "scores.json")
  }, format = "file"),

  # the plan proposal (spec 4.5, 6.5): O3, status proposed, approval left to a person
  tar_target(proposal_json, {
    path <- file.path(RESULTS, "budget", "proposal.json")
    if (file.exists(path) && !identical(jsonlite::read_json(path)$status, "proposed")) {
      stop("results/budget/proposal.json was approved: it is not rewritten")
    }
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    plan_proposal(plan = as.list(named(plan_O3)),
                  constraints = list(total = total, max_change = 0.30, tv_min = 0, cap = as.list(cap),
                                     lower = as.list(bounds$lower), upper = as.list(bounds$upper)),
                  assumptions = list(model = "M6: hierarchical Stan MMM, brand queries as mediator, G4 experiment priors",
                                     objective = "posterior mean of incremental sales", n_draws = N_DRAWS_PLAN,
                                     reference_year = "2024, test cells restored to the planned arm",
                                     plan_units = "R$ of the team's plan; brand search and affiliates nominal (R26)",
                                     k = as.list(k6), margin_rate = MARGIN_RATE),
                  path = path)
    path
  }, format = "file")
)
