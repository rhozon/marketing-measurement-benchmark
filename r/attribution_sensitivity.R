# Re-anchored sensitivity of A6, A7 and A8 (ruling R61), raw estimates only (no privacy release).
#
# The main results keep the window-end convention: every open (non-converting) journey ends on
# day 92, so its 30-day lookback sits in December, the TV peak, while converting journeys end at
# purchases spread over the quarter. A6, A7 and A8 read the null journeys, so that calendar gap
# enters their credit. Here each open journey ends instead at a seeded day drawn from the
# converting journeys' end days (mixfit::reanchor_ends), with the same 30-day lookback. The rules
# A1 to A5 read converting journeys only and do not change.
#
# Usage (after attribution.R; same data):
#   cd r && MIX_SENS_CACHE=<folder> Rscript attribution_sensitivity.R          # A6 and A7 (minutes)
#   cd r && MIX_SENS_CACHE=<folder> MIX_SENS_A8=1 Rscript attribution_sensitivity.R   # adds A8 (hours)
# MIX_SENS_ARMS=none,observed,heavy picks arms. Each arm's part is saved in MIX_SENS_CACHE and read
# back on a rerun; the JSON is assembled from the parts present. MIX_SENS_QUICK=1 with MIX_SENS_OUT:
# a dry run on 1 person in 25 with small bootstraps, written to a scratch folder.
#
# Reads the same inputs as attribution.R: the oracle journeys (arm none, and the heavy design arm
# rebuilt with the same rule, seed and target), the journeys mart (arm observed), configs/world.yaml
# and E5. For A6 and A7 it also recomputes the window-end estimates, as a check against
# results/attribution/estimates.json, and a diagnostic of the null journeys under each anchoring.
#
# Writes ../results/attribution/sensitivity_reanchored.json. The main JSON files are not touched.

t_start <- proc.time()[["elapsed"]]
suppressPackageStartupMessages(pkgload::load_all("mixfit", quiet = TRUE))

SEED <- 20261219L
# The re-anchoring draws one U per person_id from its seed, the same scheme as the heavy arm's
# consent (signal_arm, seed SEED): with one seed the tracked people (high U) would also get late end
# days. So the re-anchoring has its own seed.
REANCHOR_SEED <- SEED + 61L
stopifnot(REANCHOR_SEED != SEED)
LOOKBACK <- 30
N_BOOT <- 200
LOSS <- 0.70
A8 <- list(chains = 4, iter = 1000, ratio = 4)
DO_A8 <- nzchar(Sys.getenv("MIX_SENS_A8"))
ARMS <- strsplit(Sys.getenv("MIX_SENS_ARMS", "none,observed,heavy"), ",")[[1]]
QUICK <- nzchar(Sys.getenv("MIX_SENS_QUICK"))
if (QUICK) {
  N_BOOT <- 10
  A8 <- list(chains = 2, iter = 400, ratio = 4)
}
cache_dir <- Sys.getenv("MIX_SENS_CACHE")
stopifnot(nzchar(cache_dir))
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

mix_data <- Sys.getenv("MIX_DATA", file.path(Sys.getenv("USERPROFILE", Sys.getenv("HOME")), "data", "marketing-measurement"))
world <- file.path(mix_data, "world-v1", "a")
marts <- file.path(world, "mixmarts.duckdb")
full_path <- file.path(world, "rep_0", "journeys_full.parquet")    # ORACLE: arm none and the heavy design arm
out_dir <- file.path("..", "results", "attribution")
json_dir <- if (QUICK) Sys.getenv("MIX_SENS_OUT") else out_dir
stopifnot(nzchar(json_dir))
cfg <- yaml::read_yaml(file.path("..", "configs", "world.yaml"))$world
e5 <- jsonlite::fromJSON(file.path("..", "results", "truth", "world-v1", "E5.json"))
truth <- e5[e5$quantity == "incr_purchases", c("channel", "value")]
main_est <- jsonlite::fromJSON(file.path(out_dir, "estimates.json"))

log_step <- function(...) message(sprintf("[%6.0f s] ", proc.time()[["elapsed"]] - t_start), sprintf(...))
timed <- function(expr) {
  t0 <- proc.time()[["elapsed"]]
  value <- expr
  list(value = value, seconds = proc.time()[["elapsed"]] - t0)
}
part_file <- function(arm, part) file.path(cache_dir, sprintf("sens_%s_%s.rds", arm, part))

# Null journeys and channel sets under one anchoring: how much TV the null journeys carry and how
# the conversion rate differs between journeys with and without TV.
null_diagnostic <- function(tch, paths) {
  by_j <- duck_query("select journey_id, bool_or(converted) as converted, min(t_end) as t_end,
                             bool_or(channel = 'tv') as tv
                      from tch where channel is not null group by journey_id",
                     tch = tch[, c("journey_id", "converted", "channel", "t_end")])
  nul <- by_j[!by_j$converted, ]
  has_tv <- grepl("(^| )tv( |$)", paths$path)
  rate <- function(rows) sum(paths$total_conversions[rows]) / sum(paths$total_conversions[rows] + paths$total_null[rows])
  list(null_journeys_with_touch = nrow(nul), null_share_with_tv = mean(nul$tv),
       null_t_end_mean = mean(nul$t_end), null_t_end_share_december = mean(nul$t_end >= 61),
       converted_t_end_mean = mean(by_j$t_end[by_j$converted]),
       conversion_rate_with_tv = rate(has_tv), conversion_rate_without_tv = rate(!has_tv))
}

thin <- function(ev) if (QUICK) ev[ev$person_id %% 25 == 0, ] else ev
arm_events <- function(arm) {
  if (arm == "observed") return(thin(read_journeys(marts, "marts.journeys")))
  ev <- thin(read_journeys(full_path))
  if (arm == "none") return(ev)
  mults <- vapply(ATTR_CHANNELS, function(ch) cfg$channel_params[[ch]]$untracked_mult, numeric(1))
  signal_arm(ev, NULL, "heavy", loss = LOSS, seed = SEED, untracked_mult = mults, tracking = cfg$tracking$untracked)
}

run_part <- function(arm, ev) {
  out <- list()
  if (!file.exists(part_file(arm, "cheap"))) {
    rt <- list()
    x <- timed(journey_touches(ev, lookback_days = LOOKBACK)); win <- x$value; rt$journeys_window_end <- x$seconds
    x <- timed(journey_touches(ev, lookback_days = LOOKBACK, reanchor_seed = REANCHOR_SEED)); re <- x$value
    rt$journeys_reanchored <- x$seconds
    p_win <- journey_paths(win)
    p_re <- journey_paths(re)
    est <- list()
    x <- timed(attr_shapley(journey_sets(p_win), n_boot = N_BOOT, seed = SEED)); est$A7_window_end <- x$value
    x <- timed(attr_shapley(journey_sets(p_re), n_boot = N_BOOT, seed = SEED)); est$A7_reanchored <- x$value
    rt$A7 <- x$seconds
    x <- timed(attr_markov(p_win, n_boot = N_BOOT, seed = SEED)); est$A6_window_end <- x$value
    x <- timed(attr_markov(p_re, n_boot = N_BOOT, seed = SEED)); est$A6_reanchored <- x$value
    rt$A6 <- x$seconds
    res <- list(est = est, runtime_s = rt,
                diagnostic = list(window_end = null_diagnostic(win, p_win), reanchored = null_diagnostic(re, p_re)),
                info = list(paths_window_end = nrow(p_win), paths_reanchored = nrow(p_re),
                            converted_with_touch = sum(p_re$total_conversions),
                            null_with_touch_window_end = sum(p_win$total_null),
                            null_with_touch_reanchored = sum(p_re$total_null)))
    saveRDS(res, part_file(arm, "cheap"))
    log_step("arm %s: A6 and A7, window end and re-anchored (%s)", arm,
             paste(names(rt), round(unlist(rt)), sep = " ", collapse = ", "))
    rm(win, p_win, p_re)
  } else {
    re <- NULL
  }
  if (DO_A8 && !file.exists(part_file(arm, "a8"))) {
    if (is.null(re)) re <- journey_touches(ev, lookback_days = LOOKBACK, reanchor_seed = REANCHOR_SEED)
    x <- timed(attr_conversion(re, ratio = A8$ratio, chains = A8$chains, iter = A8$iter, seed = SEED))
    saveRDS(list(est = list(A8_reanchored = x$value), runtime_s = list(A8 = x$seconds),
                 fit = attr(x$value, "fit"), calibration = attr(x$value, "calibration")), part_file(arm, "a8"))
    log_step("arm %s: A8 re-anchored %.0f s, calibration slope %.3f", arm, x$seconds, attr(x$value, "calibration")$slope)
  }
  invisible(NULL)
}

for (arm in ARMS) {
  need <- !file.exists(part_file(arm, "cheap")) || (DO_A8 && !file.exists(part_file(arm, "a8")))
  if (!need) next
  x <- timed(arm_events(arm))
  log_step("arm %s: %d events (%.0f s)", arm, nrow(x$value), x$seconds)
  run_part(arm, x$value)
  rm(x)
  invisible(gc())
}

# ---- assemble the parts present
rows <- list(); arms_out <- list()
for (arm in c("none", "observed", "heavy")) {
  parts <- Filter(file.exists, c(cheap = part_file(arm, "cheap"), a8 = part_file(arm, "a8")))
  if (!length(parts)) next
  pr <- lapply(parts, readRDS)
  info <- list(parts = names(parts))
  for (nm in names(pr)) {
    for (k in names(pr[[nm]]$est)) {
      e <- pr[[nm]]$est[[k]]
      e$arm <- arm
      e$anchoring <- sub("^A[0-9]_", "", k)
      rows[[length(rows) + 1]] <- e
    }
    info$runtime_s <- c(info$runtime_s, pr[[nm]]$runtime_s)
    for (f in setdiff(names(pr[[nm]]), c("est", "runtime_s"))) info[[f]] <- pr[[nm]][[f]]
  }
  arms_out[[arm]] <- info
}
est <- do.call(rbind, rows)
sc <- attr_score(est[, c("method", "arm", "anchoring", "estimand", "channel", "test_id", "value", "lo", "hi", "note")],
                 truth)
summary <- sc$summary[order(sc$summary$method, match(sc$summary$arm, c("none", "observed", "heavy")), sc$summary$anchoring), ]

# check: the window-end A6 and A7 recomputed here against the main raw estimates
mr <- main_est[main_est$privacy == "raw" & main_est$method %in% c("A6", "A7"), ]
we <- est[est$anchoring == "window_end", ]
key <- function(d) paste(d$method, d$arm, d$channel)
check <- if (nrow(we)) max(abs(we$value - mr$value[match(key(we), key(mr))])) else NA_real_
log_step("window-end A6 and A7 recomputed vs estimates.json: max abs difference %.3g", check)

jsonlite::write_json(list(
  ruling = "R61", note = paste(
    "Sensitivity of A6, A7 and A8 to the end day of the open (non-converting) journeys, raw estimates only.",
    "window_end: the main convention, open journeys end on day 92 (the extract date).",
    "reanchored: each open journey ends at a seeded day drawn from the converting journeys' end days",
    "(inverse CDF, one U per person; after a purchase, truncated to later end days), same 30-day lookback.",
    "A8 is run re-anchored only; its window-end estimates are in estimates.json (privacy raw)."),
  seed = SEED, reanchor_seed = REANCHOR_SEED, lookback_days = LOOKBACK, bootstrap = N_BOOT, a8 = A8, heavy_loss = LOSS, quick = QUICK,
  check_window_end_vs_main_max_abs_diff = check,
  truth = truth, estimates = est, channels = sc$channels, summary = summary, arms = arms_out,
  runtime_s_this_run = proc.time()[["elapsed"]] - t_start),
  file.path(json_dir, "sensitivity_reanchored.json"), auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
print(as.data.frame(summary[, c("method", "arm", "anchoring", "total_credit", "mae_share", "spearman", "level_error_share")]),
      digits = 3)
log_step("done")
