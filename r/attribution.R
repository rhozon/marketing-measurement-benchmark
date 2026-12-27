# Attribution A1 to A9 under signal loss and privacy noise (spec 4.1, 6.5), scored
# against E5, the purchases each channel brings when it is removed from the journeys.
#
# Usage (world-v1 built, marts built by scripts/build_marts.py):
#   cd r && Rscript attribution.R
#
# Reads, under $MIX_DATA/world-v1/a:
#   mixmarts.duckdb            marts.journeys (tracked rows: the observed and heavy arms) and
#                              marts.mmm_geo_week (the weekly panel, for the pre-check and the
#                              platform's served retargeting impressions);
#   rep_0/journeys_full.parquet  ORACLE: every journey row, tracked or not. Read for the
#                              no-signal-loss arm ("none"), for the heavy design arm
#                              (the world's loss rule re-applied to these rows with a fresh consent,
#                              the estimators seeing only the rows it marks tracked) and for the
#                              pre-check, which pins the journey layer to the panel (a data
#                              check). No estimator input of the observed arm comes from it.
#   rep_0/journeys.parquet     the observed export (tracked rows): only its metadata is read, the
#                              people sampled per UF (design metadata), which scale the
#                              panel's served retargeting impressions for A9 and the pre-check.
# and ../results/truth/world-v1/E5.json (rows with quantity incr_purchases).
#
# Arms: none (oracle), observed (the mart), heavy (design arm: the world's tracking rule with its
# schedule scaled to 70% of purchases untracked). Privacy: each arm raw, then released from the clean room with at least
# 50 units per cell (journeys in the path and set cells, person-weeks in the served and held-out
# cells, people or journeys behind a channel's credit) and Laplace noise at epsilon Inf (no noise), 1
# and 0.1; 20 noise draws per level, the first is the release shown. Its interval: the release plus or minus, in quadrature,
# the sampling half-width of the epsilon-Inf release and half the 2.5% to 97.5% range of the draws.
# Scores: credit shares against E5's incremental-purchase shares and Spearman rank
# (primary); credit rescaled to E5's total against E5 (secondary).
#
# Writes ../results/attribution: precheck.json, estimates.json, scores.json, meta.json.

t_start <- proc.time()[["elapsed"]]
suppressPackageStartupMessages(pkgload::load_all("mixfit", quiet = TRUE))

SEED <- 20261219L
LOOKBACK <- 30
K <- 50
EPS <- c(Inf, 1, 0.1)
N_NOISE <- 20
N_BOOT <- 200
LOSS <- 0.70
A8 <- list(chains = 4, iter = 1000, ratio = 4)
FULL_WEEKS <- c("2024-10-07", "2024-12-30")        # the pre-check's whole weeks inside the window
# MIX_ATTR_QUICK=1: a dry run on 1 person in 25 with small bootstraps, written to MIX_ATTR_OUT
# (a scratch folder), to exercise every step before the full run. MIX_ATTR_CACHE: a folder where
# each arm's results are saved and, on a rerun with the same settings, events and code, read back
# instead of recomputed.
QUICK <- nzchar(Sys.getenv("MIX_ATTR_QUICK"))
if (QUICK) {
  N_NOISE <- 3
  N_BOOT <- 10
  A8 <- list(chains = 2, iter = 400, ratio = 4)
}
cache_dir <- Sys.getenv("MIX_ATTR_CACHE")

mix_data <- Sys.getenv("MIX_DATA", file.path(Sys.getenv("USERPROFILE", Sys.getenv("HOME")), "data", "marketing-measurement"))
world <- file.path(mix_data, "world-v1", "a")
marts <- file.path(world, "mixmarts.duckdb")
full_path <- file.path(world, "rep_0", "journeys_full.parquet")    # ORACLE, see the header
obs_export <- file.path(world, "rep_0", "journeys.parquet")         # observed export: metadata only
out_dir <- if (QUICK) Sys.getenv("MIX_ATTR_OUT") else file.path("..", "results", "attribution")
stopifnot(nzchar(out_dir))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
cfg <- yaml::read_yaml(file.path("..", "configs", "world.yaml"))$world
pop <- utils::read.csv(file.path("..", "public", "pop_uf.csv"))
adjacency <- utils::read.csv(file.path("..", "public", "uf_adjacency.csv"), stringsAsFactors = FALSE)

log_step <- function(...) message(sprintf("[%6.0f s] ", proc.time()[["elapsed"]] - t_start), sprintf(...))
timed <- function(expr) {
  t0 <- proc.time()[["elapsed"]]
  value <- expr
  list(value = value, seconds = proc.time()[["elapsed"]] - t0)
}
write_json <- function(x, name) {
  jsonlite::write_json(x, file.path(out_dir, name), auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
}

con <- DBI::dbConnect(duckdb::duckdb(), marts, read_only = TRUE)
panel <- DBI::dbGetQuery(con, "select * from marts.mmm_geo_week")
mapping_arm <- DBI::dbGetQuery(con, "select distinct mapping_arm from staging.stg_campaign_map")$mapping_arm
DBI::dbDisconnect(con, shutdown = TRUE)
panel$week <- as.Date(panel$week)
# People sampled per UF: design metadata of the journey sample, read from the observed export;
# the oracle file holds the same counts.
sample <- journey_sample(obs_export)

# ---- pre-check: journeys against the weekly panel, per channel
measures <- journey_measures(full_path, FULL_WEEKS[1], FULL_WEEKS[2])
expected <- journey_expected(panel, sample, pop, adjacency, FULL_WEEKS[1], FULL_WEEKS[2],
                             tv_audience = cfg$channel_params$tv$audience$share,
                             tv_spillover = cfg$channel_params$tv$spillover,
                             holdout_share = cfg$channel_params$retarget$holdout$share)
pre <- attr_precheck(measures, expected, n_people = sum(sample), z_max = 4)
print(as.data.frame(pre), digits = 4)
if (!all(pre$pass)) {
  message("PRE-CHECK: these channel measures disagree with the panel: ",
          paste(pre$channel[!pre$pass], pre$measure[!pre$pass], collapse = "; "))
}
write_json(list(weeks = FULL_WEEKS, z_max = 4, n_people = sum(sample), mapping_arm = mapping_arm,
                tolerance = "journey total within 4 standard errors of the panel's expectation; the SE is sqrt(n var) of per-person totals over the 2,000,000 people sampled",
                rows = pre), "precheck.json")

e5 <- jsonlite::fromJSON(file.path("..", "results", "truth", "world-v1", "E5.json"))
truth <- e5[e5$quantity == "incr_purchases", c("channel", "value", "mcse")]
stopifnot(setequal(truth$channel, ATTR_CHANNELS))

# Platform-side served retargeting impressions in the journey window, per sampled person
# (panel impressions x sample / population, partial weeks by their days in the window).
window_days <- function(week) {
  d <- vapply(0:6, function(k) week + k, numeric(length(week)))
  rowSums(matrix(d >= as.Date("2024-10-01") & d <= as.Date("2024-12-31"), ncol = 7)) / 7
}
pw <- panel[panel$week >= as.Date("2024-09-30") & panel$week <= as.Date("2024-12-30"), ]
served_impr <- sum(pw$impr_retarget * unname(sample[pw$uf]) / pop$pop[match(pw$uf, pop$uf)] * window_days(pw$week))

# ---- one arm: raw estimates and clean-room releases
privacy_label <- function(eps) if (is.null(eps)) "raw" else paste0("eps=", format(eps))

thin <- function(ev) if (QUICK) ev[ev$person_id %% 25 == 0, ] else ev
cached_arms <- character()

run_arm <- function(ev, arm, ghost_scale) {
  cached <- if (nzchar(cache_dir)) file.path(cache_dir, paste0("arm_", arm, ".rds")) else ""
  key <- if (nzchar(cached)) list(seed = SEED, lookback = LOOKBACK, k = K, eps = EPS, n_noise = N_NOISE, n_boot = N_BOOT,
                                  loss = LOSS, a8 = A8, quick = QUICK, ghost_scale = ghost_scale, events = rlang::hash(ev),
                                  code = rlang::hash_file(file.path("mixfit", "R", c("attribution.R", "privacy.R"))))
  if (nzchar(cached) && file.exists(cached)) {
    hit <- readRDS(cached)
    if (identical(hit$key, key)) {
      log_step("arm %s: read from %s", arm, cached)
      cached_arms <<- c(cached_arms, arm)
      return(hit$value)
    }
    log_step("arm %s: %s was made with other settings, events or code, so it is computed again", arm, cached)
  }
  out <- run_arm_once(ev, arm, ghost_scale)
  if (nzchar(cached)) saveRDS(list(key = key, value = out), cached)
  out
}

run_arm_once <- function(ev, arm, ghost_scale) {
  log_step("arm %s: %d events, %d people", arm, nrow(ev), length(unique(ev$person_id)))
  tt <- timed(journey_touches(ev, lookback_days = LOOKBACK))
  tch <- tt$value
  gcells <- ghost_cells(ev)
  runtime <- list(journeys = tt$seconds)
  paths <- journey_paths(tch)
  sets <- journey_sets(paths)
  conv_j <- tch$converted & !is.na(tch$channel)
  n_conv_touch <- tapply(tch$journey_id[conv_j], factor(tch$channel[conv_j], ATTR_CHANNELS), function(x) length(unique(x)))
  n_conv_touch[is.na(n_conv_touch)] <- 0
  n_any_touch <- tapply(tch$journey_id[!is.na(tch$channel)], factor(tch$channel[!is.na(tch$channel)], ATTR_CHANNELS),
                        function(x) length(unique(x)))
  n_any_touch[is.na(n_any_touch)] <- 0
  people_note <- list(conv_with_touch = as.list(n_conv_touch), journeys_with_touch = as.list(n_any_touch))
  info <- list(arm = arm, events = nrow(ev), people = length(unique(ev$person_id)),
               journeys = length(unique(tch$journey_id)), converted_journeys = length(unique(tch$journey_id[tch$converted])),
               converted_with_touch = sum(paths$total_conversions), touches = sum(!is.na(tch$channel)),
               paths = nrow(paths), channel_sets = nrow(sets), ghost_scale = ghost_scale, people_by_channel = people_note,
               ghost_cells = gcells)
  log_step("arm %s: %d journeys, %d converted, %d paths", arm, info$journeys, info$converted_journeys, nrow(paths))

  raw <- list()
  for (r in names(RULE_METHODS)) {
    x <- timed(attr_rule(tch, r, n_boot = N_BOOT, seed = SEED))
    raw[[RULE_METHODS[[r]]]] <- x$value
    runtime[[RULE_METHODS[[r]]]] <- x$seconds
  }
  x <- timed(attr_markov(paths, n_boot = N_BOOT, seed = SEED)); raw$A6 <- x$value; runtime$A6 <- x$seconds
  log_step("arm %s: Markov %.0f s", arm, x$seconds)
  # cross-check: ChannelAttribution's simulated removal effects (one run) against the exact ones
  info$A6_simulation <- as.list(attr(attr_markov(paths, n_boot = 0, seed = SEED, engine = "simulation"), "removal_effects"))
  x <- timed(attr_shapley(sets, n_boot = N_BOOT, seed = SEED)); raw$A7 <- x$value; runtime$A7 <- x$seconds
  x <- timed(attr_conversion(tch, ratio = A8$ratio, chains = A8$chains, iter = A8$iter, seed = SEED))
  raw$A8 <- x$value
  runtime$A8 <- x$seconds
  info$A8_fit <- attr(raw$A8, "fit")
  info$A8_calibration <- attr(raw$A8, "calibration")
  log_step("arm %s: conversion model %.0f s, calibration slope %.3f", arm, x$seconds, info$A8_calibration$slope)
  x <- timed(attr_ghost(gcells, scale = ghost_scale)); raw$A9 <- x$value; runtime$A9 <- x$seconds
  info$removal_effects <- as.list(attr(raw$A6, "removal_effects"))
  rm(tch)
  invisible(gc())

  people <- list(A1 = stats::setNames(raw$A1$value, raw$A1$channel), A2 = stats::setNames(raw$A2$value, raw$A2$channel),
                 A3 = n_conv_touch, A4 = n_conv_touch, A5 = n_conv_touch, A8 = n_any_touch)
  rows <- list()
  add <- function(est, privacy, draw) {
    est$arm <- arm
    est$privacy <- privacy
    est$draw <- draw
    rows[[length(rows) + 1]] <<- est
  }
  for (m in names(raw)) add(raw[[m]], "raw", 1L)
  suppressed <- list()
  t_rel <- proc.time()[["elapsed"]]
  for (ie in seq_along(EPS)) {
    eps <- EPS[ie]
    lab <- privacy_label(eps)
    n_draw <- if (is.infinite(eps)) 1L else N_NOISE
    for (d in seq_len(n_draw)) {
      s <- SEED + 1000L * ie + 10L * d
      for (m in names(people)) {
        rel <- release_credit(raw[[m]], people[[m]], k = K, epsilon = eps, seed = s + match(m, names(raw)))
        if (is.infinite(eps)) {                         # no noise: the raw interval holds where not suppressed
          ok <- !grepl("^suppressed", rel$note)
          rel$lo[ok] <- raw[[m]]$lo[ok]
          rel$hi[ok] <- raw[[m]]$hi[ok]
        }
        add(rel, lab, d)
      }
      pc <- release_cells(paths, k = K, epsilon = eps, seed = s + 6L)
      mk <- attr_markov(pc, n_boot = if (is.infinite(eps)) N_BOOT else 0L, seed = SEED)
      mk$note <- paste0(mk$note, sprintf("; clean-room release, k %d, epsilon %s", K, format(eps)))
      add(mk, lab, d)
      sc <- release_cells(sets, k = K, epsilon = eps, seed = s + 7L)
      sh <- attr_shapley(sc, n_boot = if (is.infinite(eps)) N_BOOT else 0L, seed = SEED)
      sh$note <- paste0(sh$note, sprintf("; clean-room release, k %d, epsilon %s", K, format(eps)))
      add(sh, lab, d)
      gr <- release_cells(gcells[, c("group", "n", "purchases")], k = K, epsilon = eps, seed = s + 9L,
                          counts = c("n", "purchases"))
      gh <- if (nrow(gr) == 2) attr_ghost(gr, scale = ghost_scale) else
        tibble::tibble(method = "A9", estimand = "E5", channel = "retarget", test_id = NA_character_,
                       value = NA_real_, lo = NA_real_, hi = NA_real_, note = "suppressed: a cell below k")
      add(gh, lab, d)
      if (d == 1) suppressed[[lab]] <- list(paths = attr(pc, "suppressed"), sets = attr(sc, "suppressed"),
                                            paths_kept = nrow(pc), conversions_kept_paths = sum(pc$total_conversions),
                                            sets_kept = nrow(sc), conversions_kept_sets = sum(sc$total_conversions))
    }
  }
  runtime$releases <- proc.time()[["elapsed"]] - t_rel
  info$suppressed <- suppressed
  info$runtime_s <- runtime
  log_step("arm %s: releases %.0f s", arm, runtime$releases)
  list(est = do.call(rbind, rows), info = info)
}

# ---- arm none: the ORACLE full journeys (no signal loss)
x <- timed(read_journeys(full_path))
ev_full <- thin(x$value)
log_step("read oracle journeys: %.0f s", x$seconds)
impr_full <- sum(ev_full$value[ev_full$event == "impression" & ev_full$channel == "retarget"])
scale_of <- function(ev) served_impr / sum(ev$value[ev$event == "impression" & ev$channel == "retarget"])
res_none <- run_arm(signal_arm(ev_full, NULL, "none"), "none", ghost_scale = 1)
res_none$info$panel_over_journey_impressions <- served_impr / impr_full   # check only: the oracle arm uses 1

# ---- arm heavy: a DESIGN arm under the same oracle exception. The world's loss rule
# (mixsim journeys `finish`, world `channel_untracked`) is applied to the oracle rows with a fresh
# seeded person-level consent and the world's schedule scaled so 70% of the purchases are
# untracked (the schedule is the untracked share of conversions; the row share is
# reported beside it); untracked_mult and the schedule are read from configs/world.yaml. The
# estimators see only the rows it marks tracked.
mults <- vapply(ATTR_CHANNELS, function(ch) cfg$channel_params[[ch]]$untracked_mult, numeric(1))
x <- timed(signal_arm(ev_full, NULL, "heavy", loss = LOSS, seed = SEED, untracked_mult = mults,
                      tracking = cfg$tracking$untracked))
ev_heavy <- x$value
heavy_design <- list(rule = "tracked = U >= min(s_heavy[week] x untracked_mult[channel], 1), multiplier 1 for site rows",
                     consent_seed = SEED, untracked_mult = as.list(mults), schedule = cfg$tracking$untracked,
                     target = attr(ev_heavy, "target"), loss = LOSS, scale = attr(ev_heavy, "scale"),
                     scale_for_70pct_purchases = attr(ev_heavy, "scale_purchases"),
                     scale_for_70pct_rows = attr(ev_heavy, "scale_rows"),
                     untracked_rows = attr(ev_heavy, "untracked_rows"),
                     untracked_purchases = attr(ev_heavy, "untracked_purchases"),
                     untracked_by_channel = as.list(attr(ev_heavy, "untracked_by_channel")),
                     observed_untracked_rows = NA_real_, observed_untracked_purchases = NA_real_,
                     build_s = x$seconds)
n_full_rows <- nrow(ev_full)
n_full_purchases <- sum(ev_full$event == "purchase")
log_step("heavy arm (target %s): scale %.3f, untracked rows %.3f, purchases %.3f (%.0f s)",
         heavy_design$target, heavy_design$scale,
         heavy_design$untracked_rows, heavy_design$untracked_purchases, x$seconds)
rm(ev_full)
invisible(gc())
res_heavy <- run_arm(ev_heavy, "heavy", ghost_scale = scale_of(ev_heavy))
res_heavy$info$design <- heavy_design
rm(ev_heavy)
invisible(gc())

# ---- arm observed: the journeys mart (tracked rows)
x <- timed(read_journeys(marts, "marts.journeys"))
ev_obs <- thin(x$value)
log_step("read observed journeys: %.0f s", x$seconds)
res_heavy$info$design$observed_untracked_rows <- 1 - nrow(ev_obs) / n_full_rows
res_heavy$info$design$observed_untracked_purchases <- 1 - sum(ev_obs$event == "purchase") / n_full_purchases
res_obs <- run_arm(signal_arm(NULL, ev_obs, "observed"), "observed", ghost_scale = scale_of(ev_obs))
rm(ev_obs)
invisible(gc())

# ---- scores against E5
res <- list(none = res_none, observed = res_obs, heavy = res_heavy)
est_all <- do.call(rbind, lapply(res, `[[`, "est"))
credit_rows <- est_all[est_all$method != "A9", ]
sc <- attr_score(credit_rows[, c("method", "arm", "privacy", "draw", "estimand", "channel", "test_id", "value",
                                 "lo", "hi", "note")], truth[, c("channel", "value")])
sm <- sc$summary
by <- interaction(sm$method, sm$arm, sm$privacy, drop = TRUE)
agg <- do.call(rbind, lapply(split(sm, by), function(g) {
  first <- g[g$draw == 1, ]
  tibble::tibble(method = g$method[1], arm = g$arm[1], privacy = g$privacy[1], draws = nrow(g),
                 total_credit = first$total_credit, mae_share = first$mae_share, spearman = first$spearman,
                 level_error_share = first$level_error_share,
                 mae_share_mean = mean(g$mae_share), spearman_mean = mean(g$spearman, na.rm = TRUE),
                 level_error_share_mean = mean(g$level_error_share))
}))
base_none <- agg[agg$arm == "none" & agg$privacy == "raw", c("method", "mae_share")]
base_arm <- agg[agg$privacy == "raw", c("method", "arm", "mae_share")]
agg$growth_vs_no_loss <- agg$mae_share_mean - base_none$mae_share[match(agg$method, base_none$method)]
agg$growth_vs_raw <- agg$mae_share_mean - base_arm$mae_share[match(paste(agg$method, agg$arm),
                                                                   paste(base_arm$method, base_arm$arm))]
agg <- agg[order(agg$method, match(agg$arm, names(res)), match(agg$privacy, c("raw", sapply(EPS, privacy_label)))), ]

# Released rows: draw 1 of each method, arm and privacy level. At epsilon 1 and 0.1 the interval is
# the release plus or minus, in quadrature, the sampling half-width of the epsilon-Inf release of the
# same method, arm and channel (bootstrap, posterior or the ghost's normal interval) and the noise
# half-width (half the 2.5% to 97.5% range of the noise draws). Suppressed channels have none (NA).
shown <- est_all[est_all$draw == 1, ]
key4 <- function(d, priv = d$privacy) paste(d$method, d$arm, priv, d$channel)
noise_iv <- est_all[est_all$privacy %in% c("eps=1", "eps=0.1"), ]
if (nrow(noise_iv)) {
  q <- stats::aggregate(value ~ method + arm + privacy + channel, data = noise_iv,
                        FUN = function(v) diff(stats::quantile(v, c(0.025, 0.975), names = FALSE)) / 2)
  noisy <- shown$privacy %in% c("eps=1", "eps=0.1")
  h_n <- q$value[match(key4(shown), key4(q))]
  inf <- shown[shown$privacy == "eps=Inf", ]
  h_s <- ((inf$hi - inf$lo) / 2)[match(key4(shown, "eps=Inf"), key4(inf))]
  h <- sqrt(h_s^2 + h_n^2)
  shown$lo[noisy] <- (shown$value - h)[noisy]
  shown$hi[noisy] <- (shown$value + h)[noisy]
  noisy <- noisy & !is.na(h)                          # suppressed rows keep their note and no interval
  shown$note[noisy] <- paste0(shown$note[noisy], sprintf(
    "; interval: release plus or minus the sampling half-width of the epsilon Inf release and the noise half-width of %d draws, in quadrature",
    N_NOISE))
}
ret <- truth$value[truth$channel == "retarget"]
ghost <- shown[shown$method == "A9", ]
ghost$truth <- ret
ghost$rel_error <- ghost$value / ret - 1
ghost$covers <- ghost$lo <= ret & ret <= ghost$hi
ghost$draw <- NULL
shown$draw <- NULL
write_json(shown[, c("method", "estimand", "channel", "test_id", "value", "lo", "hi", "note", "arm", "privacy")],
           "estimates.json")
first_ch <- sc$channels[sc$channels$draw == 1, ]
first_ch$draw <- NULL
write_json(list(truth = truth, truth_note = "E5 incr_purchases: every purchase, tracked or not",
                channels = first_ch, summary = agg, ghost = ghost), "scores.json")

methods <- c(A1 = "last click", A2 = "first click", A3 = "linear", A4 = "time decay (half-life 7 days)",
             A5 = "position 40/20/40", A6 = "Markov order 1, removal effects (ChannelAttribution)",
             A7 = "exact Shapley on path-level conversion rates",
             A8 = "touchpoint conversion model, brms bernoulli with UF intercepts", A9 = "ghost-ads holdout, retargeting")
write_json(list(methods = as.list(methods), seed = SEED, lookback_days = LOOKBACK, k = K, epsilons = vapply(EPS, format, ""),
                noise_draws = N_NOISE, bootstrap = N_BOOT, a8 = A8, quick = QUICK, heavy_loss = LOSS,
                served_retarget_impressions_per_sample = served_impr,
                arms = lapply(res, `[[`, "info"),
                versions = list(R = paste(R.version$major, R.version$minor, sep = "."),
                                ChannelAttribution = as.character(utils::packageVersion("ChannelAttribution")),
                                brms = as.character(utils::packageVersion("brms")),
                                cmdstan = cmdstanr::cmdstan_version(), duckdb = as.character(utils::packageVersion("duckdb"))),
                runtime_s_this_run = proc.time()[["elapsed"]] - t_start, arms_read_from_cache = cached_arms,
                runtime_note = "per-arm runtimes are in arms$<arm>$runtime_s; an arm read from the cache keeps those of the run that computed it"),
           "meta.json")
print(as.data.frame(agg[agg$privacy == "raw", c("method", "arm", "mae_share", "spearman", "level_error_share")]), digits = 3)
print(as.data.frame(ghost[, c("arm", "privacy", "value", "lo", "hi", "truth", "rel_error")]), digits = 4)
log_step("done")
