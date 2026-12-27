# Geo-test design of world-v1.
#
# Usage, after `python -X utf8 -m scripts.design_world` in the repo root:
#   cd r && Rscript design_tests.R [--workers N] [--n-sim N] [--grid-n-sim N]
# (--n-sim defaults to 300 and --grid-n-sim to 1000; smaller values are for a smoke run.)
#
# Reads the design world ($MIX_DATA/design: scenario a, seed 20261216, no test
# running, weeks before 2024-01-01 only) and designs the three geo tests of
# spec 4.2:
#   T1 search_brand off in 6 UFs, Monday 2024-03-04 to Sunday 2024-04-14;
#   T2 social +50%, 2024-08-05 to 2024-09-29, RS in neither arm (the test
#      overlaps May to August 2024, the RS floods);
#   T3 tv off, 2024-10-07 to 2024-11-17, the neighbours of the treated praças
#      as buffer (public/uf_adjacency.csv, the adjacency mixsim reads for the
#      tv spillover), RS in neither arm (the test follows the floods, whose
#      months sit in its pre-period).
# Each test's treated UFs are one draw under the rule of mixfit's geo.R
# (k-means strata, pool cap, exclusions, buffer, minimum controls), from the
# stream geo_design_<test> of the design seed. The null SD of a design comes
# from N_SIM ASC placebos that re-draw the treated UFs under the same rule in
# the test weeks a year earlier, moved by whole weeks to keep the test's
# distance to the next calendar event of configs/calendar.yaml
# (mixfit's placebo_window). T1 keeps 6 UFs; T2
# and T3 take the smallest n_treat in 3..10 whose power for the expected effect
# reaches 0.80 at alpha 0.10, or 10 when none does. Expected effects come from
# the public priors of ASSUMPTIONS.md through the 2023 sales-to-spend ratio,
# never from the world's truth (scripts/truth.py computes it later).
#
# Then the null-SD grid for the app: n_treat 3..10 x weeks 4, 6, 8, 10 under
# the base rule, placebos in windows drawn among the 2023 Mondays, fitted by
# GRID_METHOD (see below). Each cell's fits are made once and converted to
# every channel by the spend each placebo would remove.
#
# Writes ../configs/experiments.yaml (the rule and the three fixed sets, which
# mixsim's load_experiments reads) and ../results/geo/design.json. Each set of
# placebo fits is saved under $MIX_DATA/design/placebos and reused by a rerun
# with the same settings, so a crash loses no finished set.

if (!dir.exists("mixfit")) stop("run this script from the r folder: cd r && Rscript design_tests.R")
suppressPackageStartupMessages(pkgload::load_all("mixfit", quiet = TRUE))
t_start <- Sys.time()
args <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default) if (name %in% args) args[match(name, args) + 1] else default
workers <- as.integer(arg("--workers", 6L))

mix_data <- Sys.getenv("MIX_DATA", file.path(Sys.getenv("USERPROFILE"), "data", "marketing-measurement"))
design_dir <- file.path(mix_data, "design")
cache_dir <- file.path(design_dir, "placebos")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
repo <- normalizePath("..", winslash = "/")
say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")

K <- 3L                # strata; a draw of 3 or more UFs has one in each
MAX_SHARE <- 0.15      # a UF above this share of pre-period sales is not treated (SP, 0.22)
MIN_DONORS <- 8L
METHOD <- "asc"
N_SIM <- as.integer(arg("--n-sim", 300L))
ALPHA <- 0.10
TARGET_POWER <- 0.80
N_TREAT_SCAN <- 3:10
# Grid method and size from measured runtime. One ASC placebo fit
# took 0.8 to 2 s in one process on an idle machine, but under sustained load
# on this laptop (Intel Core 7 150U, 15 W, 2 performance and 8 efficiency
# cores) 6 workers gave 0.22 to 1.8 s of wall time per fit: the designs' 5,100
# ASC fits took 1 h 20 and 9,600 ASC grid fits would add about 3 hours. The
# grid uses "scm" (augsynth without the ridge outcome model, about 60 times
# cheaper per fit); its null SD is checked against ASC on the designs' own
# draws below (grid_method_check in design.json). At 0.026 s of wall time per
# SCM fit the grid affords 1,000 placebos per cell (32,000 fits, about 15
# minutes), which keeps the Monte Carlo error of each cell's SD near 2%; the
# whole script then ends in about 1 h 40.
GRID_METHOD <- "scm"
GRID_N_SIM <- as.integer(arg("--grid-n-sim", 1000L))
GRID_N_TREAT <- 3:10
GRID_WEEKS <- c(4L, 6L, 8L, 10L)
BAND_FLOOR <- 0.02     # floor of the elasticity band of ASSUMPTIONS.md target 1

PRIORS <- list(
  search_brand = list(elasticity = 0, source = paste(
    "Blake et al. (2015): brand keyword ads had no measurable short-term benefit (ASSUMPTIONS.md target 3)")),
  social = list(elasticity = 0.05, source = paste(
    "Sethuraman et al. (2011): median short-term advertising elasticity (ASSUMPTIONS.md target 1)")),
  tv = list(elasticity = 0.014, source = paste(
    "Shapiro et al. (2021): median TV elasticity, baseline specification (ASSUMPTIONS.md target 2);",
    "long run, so the part inside a 6-week window is smaller"))
)
# Naive search_brand iROAS a reader may hold: the pilot's
# last-click ROAS and the value M3 implies. T1 reports how surely its 90%
# interval leaves each out when the true iROAS is 0.
NAIVE_T1 <- list(list(name = "pilot last-click ROAS of search_brand", iroas = 48),
                 list(name = "M3-implied iROAS of search_brand", iroas = 200))
# T2's RS exclusion is the plan's; the design extends it to every test that
# overlaps or follows May to August 2024 (mixfit's SHOCKS, shock_exclusions).
TESTS <- list(
  T1 = list(channel = "search_brand", scale = 0, start = "2024-03-04", weeks = 6L, n_treat = 6L,
            exclude = character(), spill = FALSE, naive = NAIVE_T1),
  T2 = list(channel = "social", scale = 1.5, start = "2024-08-05", weeks = 8L, n_treat = NA_integer_,
            exclude = "RS", spill = FALSE),
  T3 = list(channel = "tv", scale = 0, start = "2024-10-07", weeks = 6L, n_treat = NA_integer_,
            exclude = character(), spill = TRUE)
)

world <- jsonlite::read_json(file.path(design_dir, "world.json"))
stopifnot(world$seed == DESIGN_SEED, world$weeks_before == format(PRE_END))
panel <- read_panel(design_dir)
say("design world:", length(unique(panel$uf)), "UFs,", format(min(panel$week)), "to", format(max(panel$week)))
channels <- panel_channels(panel)
adj_csv <- utils::read.csv(file.path(repo, "public", "uf_adjacency.csv"), stringsAsFactors = FALSE,
                           na.strings = character())
adjacency <- stats::setNames(strsplit(adj_csv$neighbors, " "), adj_csv$uf)
calendar <- yaml::read_yaml(file.path(repo, "configs", "calendar.yaml"))$events
events <- data.frame(date = as.Date(vapply(calendar, function(e) as.character(e$date), "")),
                     event = vapply(calendar, function(e) as.character(e$event), ""))

cl <- parallel::makePSOCKcluster(workers)
invisible(parallel::clusterCall(cl, function(lib, path) {
  .libPaths(lib)
  suppressPackageStartupMessages(pkgload::load_all(path, quiet = TRUE))
  NULL
}, .libPaths(), normalizePath("mixfit")))
say("cluster of", workers, "workers up")

fits <- list(n = 0, seconds = 0)   # placebo fits made in this run and their wall time
cached <- function(name, key, expr) {
  file <- file.path(cache_dir, paste0(name, ".rds"))
  if (file.exists(file)) {
    hit <- readRDS(file)
    if (identical(hit$key, key)) return(hit$value)
  }
  t0 <- Sys.time()
  value <- expr
  attr(value, "seconds") <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  fits$n <<- fits$n + nrow(value)
  fits$seconds <<- fits$seconds + attr(value, "seconds")
  saveRDS(list(key = key, value = value), file)
  value
}
# the panel and the code that makes a placebo: a change in either makes the saved sets stale
panel_key <- rlang::hash(list(panel, lapply(
  list(geo_placebos, placebo_gap, draw_once, allocate_strata, geo_series, asc_fit, stream_seed, with_seed), deparse)))
placebos_of <- function(name, rule, n, weeks, start, method, n_sim, stream) {
  key <- list(panel = panel_key, rule = rule, n = n, weeks = weeks, start = start, method = method,
              n_sim = n_sim, seed = DESIGN_SEED, stream = stream)
  cached(name, key, geo_placebos(panel, n, weeks, rule, method, n_sim, start, DESIGN_SEED, stream, cl))
}

# ---- rule, strata and the pool cap --------------------------------------------------
rule0 <- geo_rule(panel, k = K, max_share = MAX_SHARE, min_donors = MIN_DONORS)
groups <- data.frame(uf = rule0$units, group = unname(rule0$strata), share = unname(rule0$share),
                     in_pool = rule0$units %in% rule0$pool)
say("strata:", paste(groups$uf, groups$group, sep = "=", collapse = " "), "; capped:", rule0$capped)

# Why the cap: concentration. Draws of 6 UFs with and without it; the effective
# number of treated UFs is (sum of shares)^2 / sum of squared shares.
concentration <- function(rule, reps = 2000, n = 6L) {
  m <- with_seed(stream_seed(DESIGN_SEED, "pool_check"), vapply(seq_len(reps), function(i) {
    treat <- draw_once(rule, n)$treat
    s <- rule$share[treat]
    c(n_eff = sum(s)^2 / sum(s^2), top_share = max(s) / sum(s), has_sp = as.numeric("SP" %in% treat))
  }, numeric(3)))
  sp <- m["has_sp", ] == 1
  list(draws = reps, n_treat = n, median_n_eff = stats::median(m["n_eff", ]),
       share_of_draws_with_sp = mean(sp),
       median_n_eff_with_sp = if (any(sp)) stats::median(m["n_eff", sp]) else NA_real_,
       median_top_share_with_sp = if (any(sp)) stats::median(m["top_share", sp]) else NA_real_)
}
rule_nocap <- geo_rule(panel, k = K, max_share = 1, min_donors = MIN_DONORS)
conc <- list(with_cap = concentration(rule0), without_cap = concentration(rule_nocap))
say("n_eff of 6 drawn UFs: with cap", round(conc$with_cap$median_n_eff, 2), "; without cap",
    round(conc$without_cap$median_n_eff, 2), "and", round(conc$without_cap$median_n_eff_with_sp, 2), "when SP is drawn")

# Match quality by UF: each UF alone as the treated unit, ASC against all
# others, in the three placebo windows. Pre-period RMSPE and mean post gap are
# in units of the UF's pre-test mean.
uf_match_one <- function(job, panel) {
  test <- list(test_id = "uf_match", channel = NA_character_, ufs = job$uf, start = job$start,
               end = job$start + 7 * (job$weeks - 1), scale = 0)
  g <- geo_series(panel, test)
  att <- stats::predict(suppressMessages(asc_fit(g)), att = TRUE)
  data.frame(uf = job$uf, window = format(job$start), pre_rmspe = sqrt(mean(att[g$pre]^2)),
             post_gap = mean(att[g$post]))
}
placebo_starts <- lapply(TESTS, function(t) placebo_window(t$start, t$weeks, events)$start)
uf_match <- cached("uf_match", list(panel = panel_key, method = "asc", starts = placebo_starts), {
  jobs <- list()
  for (id in names(TESTS)) for (u in rule0$units) {
    jobs[[length(jobs) + 1]] <- list(uf = u, start = placebo_starts[[id]], weeks = TESTS[[id]]$weeks)
  }
  do.call(rbind, parallel::parLapply(cl, jobs, uf_match_one, panel = panel))
})
uf_match_by_uf <- stats::aggregate(cbind(pre_rmspe, abs_post_gap = abs(post_gap)) ~ uf, uf_match, mean)
uf_match_by_uf$share <- unname(rule0$share[uf_match_by_uf$uf])
uf_match_by_uf <- uf_match_by_uf[order(-uf_match_by_uf$share), ]
say("pre RMSPE: SP", round(uf_match_by_uf$pre_rmspe[uf_match_by_uf$uf == "SP"], 4), "; median of UFs",
    round(stats::median(uf_match_by_uf$pre_rmspe), 4))

# ---- seconds per placebo fit, one process ------------------------------------------
t0 <- Sys.time()
invisible(geo_placebos(panel, 6L, 6L, rule0, METHOD, 10L, placebo_starts$T1, DESIGN_SEED, "timing"))
sec_per_fit <- as.numeric(difftime(Sys.time(), t0, units = "secs")) / 10
say("ASC placebo fit, one process:", round(sec_per_fit, 2), "s")

# ---- the three tests ---------------------------------------------------------------
ratio_2023 <- function(channel) {
  y <- format(panel$week, "%Y") == "2023"
  sum(panel$sales[y]) / sum(panel[[paste0("spend_", channel)]][y])
}
# iROAS a design team would expect from a prior elasticity e: for a channel
# switched off, the marginal ROAS e x sales / spend (ASSUMPTIONS.md target 1;
# a concave response's average iROAS is at least that); for spend x scale,
# the return of the added spend on a constant-elasticity curve.
prior_iroas <- function(e, channel, scale) {
  r <- ratio_2023(channel)
  if (scale == 0) e * r else r * (scale^e - 1) / (scale - 1)
}
cells_2023 <- function(ufs, start, weeks, col) {
  rows <- panel$uf %in% ufs & panel$week >= start & panel$week <= start + 7 * (weeks - 1)
  sum(panel[[col]][rows])
}

designs <- list()
for (id in names(TESTS)) {
  t <- TESTS[[id]]
  exclude <- union(t$exclude, shock_exclusions(t$start, t$weeks))
  say(id, "excluded from both arms:", if (length(exclude)) paste(exclude, collapse = " ") else "none")
  rule <- geo_rule(panel, k = K, max_share = MAX_SHARE, exclude = exclude,
                   adjacency = if (t$spill) adjacency else NULL, min_donors = MIN_DONORS)
  stream <- paste0("geo_design_", id)
  window <- placebo_window(t$start, t$weeks, events)
  placebo_start <- window$start
  say(id, "placebo window", format(window$start), "to", format(window$end), ":", window$rule,
      if (!is.na(window$event)) paste0("(", window$event, " ", format(window$event_date), ", ",
                                       window$weeks_before_event, " weeks after the last week)") else "")
  expected <- prior_iroas(PRIORS[[t$channel]]$elasticity, t$channel, t$scale)
  floor_iroas <- prior_iroas(BAND_FLOOR, t$channel, t$scale)
  scan <- list()
  pls <- list()
  for (n in if (is.na(t$n_treat)) N_TREAT_SCAN else t$n_treat) {
    pl <- tryCatch(placebos_of(sprintf("%s_n%02d", id, n), rule, n, t$weeks, placebo_start, METHOD, N_SIM,
                               paste0(stream, "_null")),
                   error = function(e) {
                     # only a design the rule cannot draw is skipped; any other error stops the run
                     if (!grepl("^no draw of |UFs in the pool$", conditionMessage(e))) stop(e)
                     say(id, "n_treat", n, "has no valid draw:", conditionMessage(e))
                     NULL
                   })
    if (is.null(pl)) {
      scan[[length(scan) + 1]] <- data.frame(n_treat = n, feasible = FALSE, null_sd = NA_real_, null_mean = NA_real_,
                                             null_sd_rel = NA_real_, mde = NA_real_, power = NA_real_,
                                             power_band_floor = NA_real_, median_controls = NA_real_,
                                             seconds = NA_real_)
      next
    }
    pls[[as.character(n)]] <- pl
    ir <- placebo_iroas(pl, t$channel, t$scale)
    s <- stats::sd(ir, na.rm = TRUE)
    scan[[length(scan) + 1]] <- data.frame(
      n_treat = n, feasible = TRUE, null_sd = s, null_mean = mean(ir, na.rm = TRUE),
      null_sd_rel = stats::sd(pl$gap / pl$sales), mde = geo_mde(s, TARGET_POWER, ALPHA),
      power = geo_power(s, expected, ALPHA), power_band_floor = geo_power(s, floor_iroas, ALPHA),
      median_controls = stats::median(lengths(pl$control)), seconds = attr(pl, "seconds"))
    say(id, "n_treat", n, ": null SD", round(s, 3), "iROAS, MDE", round(geo_mde(s), 3), ", power",
        round(geo_power(s, expected, ALPHA), 3), "at expected iROAS", round(expected, 3))
  }
  scan <- do.call(rbind, scan)
  n_treat <- if (!is.na(t$n_treat)) t$n_treat else {
    ok <- scan$n_treat[scan$feasible & scan$power >= TARGET_POWER]
    if (length(ok)) min(ok) else max(scan$n_treat[scan$feasible])
  }
  d <- geo_design(panel, t$channel, n_treat, t$weeks, t$start, scale = t$scale, rule = rule, method = METHOD,
                  n_sim = N_SIM, seed = DESIGN_SEED, stream = stream, events = events,
                  placebos = pls[[as.character(n_treat)]])
  changed <- abs(1 - t$scale) * cells_2023(d$treat, placebo_start, t$weeks, paste0("spend_", t$channel))
  sales <- cells_2023(d$treat, placebo_start, t$weeks, "sales")
  d$id <- id
  d$rule <- rule
  d$pool <- rule$pool
  d$buffer_rule <- if (t$spill) "neighbors_of_treated" else "none"
  d$expected <- list(elasticity = PRIORS[[t$channel]]$elasticity, source = PRIORS[[t$channel]]$source,
                     sales_to_spend_2023 = ratio_2023(t$channel), iroas = expected,
                     band_floor_elasticity = BAND_FLOOR, iroas_band_floor = floor_iroas,
                     lift_rs_at_2023_cells = expected * changed, lift_share_of_cell_sales = expected * changed / sales)
  d$power <- geo_power(d$null_sd, expected, ALPHA)
  d$power_band_floor <- geo_power(d$null_sd, floor_iroas, ALPHA)
  if (!is.null(t$naive)) {
    d$naive <- lapply(t$naive, function(v) {
      c(v, list(prob_interval_excludes = geo_prob_excludes(d$null_sd, v$iroas, truth = 0, alpha = ALPHA)))
    })
    for (v in d$naive) say(id, "P(90% interval excludes", v$iroas, "| true iROAS 0) =", signif(v$prob_interval_excludes, 6))
  }
  d$cells_2023 <- list(window = c(format(placebo_start), format(placebo_start + 7 * (t$weeks - 1))),
                       sales = sales, spend_changed = changed, mde_rs = d$mde * changed)
  d$scan <- scan
  designs[[id]] <- d
  say(id, "chosen:", n_treat, "UFs:", paste(d$treat, collapse = " "), "| buffer:", paste(d$buffer, collapse = " "),
      "| null SD", round(d$null_sd, 3), "MDE", round(d$mde, 3), "power", round(d$power, 3))
}

# ---- grid method check: SCM against ASC on the designs' draws ------------------------
# The draws come before the fits, so SCM fits from the same seed and stream
# see the same treated UFs, controls and weeks as the designs' ASC fits.
grid_method_check <- lapply(designs, function(d) {
  pl <- placebos_of(sprintf("%s_n%02d_scm", d$id, d$n_treat), d$rule, d$n_treat, d$weeks, d$placebo_start,
                    "scm", N_SIM, paste0("geo_design_", d$id, "_null"))
  s <- stats::sd(placebo_iroas(pl, d$channel, d$scale), na.rm = TRUE)
  say(d$id, "null SD on the same draws: ASC", round(d$null_sd, 3), ", SCM", round(s, 3))
  list(same_draws = identical(pl$treat, d$placebos$treat) && identical(pl$start, d$placebos$start),
       null_sd_iroas_asc = d$null_sd, null_sd_iroas_scm = s, ratio_asc_to_scm = d$null_sd / s,
       null_sd_rel_asc = d$null_sd_rel, null_sd_rel_scm = stats::sd(pl$gap / pl$sales),
       cor_gap = stats::cor(pl$gap, d$placebos$gap), seconds_scm = attr(pl, "seconds"))
})

# ---- null-SD grid for the app ------------------------------------------
grid <- list()
for (n in GRID_N_TREAT) for (w in GRID_WEEKS) {
  pl <- placebos_of(sprintf("grid_n%02d_w%02d", n, w), rule0, n, w, NULL, GRID_METHOD, GRID_N_SIM, "grid_null")
  row <- list(n_treat = n, weeks = w, n_sim = nrow(pl), null_sd_sales = stats::sd(pl$gap),
              null_mean_sales = mean(pl$gap), null_sd_rel = stats::sd(pl$gap / pl$sales),
              mean_cell_sales = mean(pl$sales), seconds = attr(pl, "seconds"))
  for (ch in channels) {
    ir <- placebo_iroas(pl, ch, 0)
    row[[paste0("null_sd_iroas_", ch)]] <- stats::sd(ir, na.rm = TRUE)
    row[[paste0("mean_spend_removed_", ch)]] <- mean(pl[[paste0("spend_", ch)]])
    row[[paste0("n_spend_too_small_", ch)]] <- sum(is.na(ir))
  }
  grid[[length(grid) + 1]] <- as.data.frame(row)
  say("grid n_treat", n, "weeks", w, ": sales null SD R$", format(round(row$null_sd_sales), big.mark = ","))
}
grid <- do.call(rbind, grid)
parallel::stopCluster(cl)

# ---- configs/experiments.yaml ----------------------------------------------------------
uf_list <- function(x) as.list(sort(as.character(x)))
ALLOCATION <- paste(
  "one treated UF per stratum when n_treat >= k, then one at a time to the stratum furthest below its",
  "proportional share of the pool UFs (ties: larger stratum, then lower group number); n_treat < k:",
  "by proportional share alone; within a stratum uniform without replacement")
experiments <- list(
  design_seed = as.integer(DESIGN_SEED),
  design_world = world[c("scenario", "seed", "interventions", "weeks_before")],
  rule = list(
    strata = as.list(stats::setNames(as.integer(rule0$strata), rule0$units)),
    k = K,
    features = paste("k-means (100 starts) on standardised pre-period features: 2 principal components of",
                     "weekly sales over the UF's mean, log mean weekly sales, internet share"),
    max_share = MAX_SHARE,
    capped = uf_list(rule0$capped),
    pool = uf_list(rule0$pool),
    allocation = ALLOCATION,
    buffer_neighbors_of_treated = "tests with buffer_rule neighbors_of_treated: non-treated neighbours of the treated UFs are in neither arm",
    adjacency = "public/uf_adjacency.csv",
    min_donors = MIN_DONORS,
    max_tries = 10000L,
    shock_exclusions = list(
      rule = paste("ruling R35: the UFs listed are in neither arm (nor in the pool) of any test whose window",
                   "overlaps or follows their shock, that is whose last day is on or after `from`; it extends",
                   "the brief's RS exclusion for T2 to T3 and to every later test, Task 12's re-draws included"),
      shocks = lapply(seq_len(nrow(SHOCKS)), function(i) list(
        uf = as.character(SHOCKS$uf[i]), from = format(SHOCKS$from[i]),
        to = format(SHOCKS$to[i]), why = as.character(SHOCKS$why[i]), ruling = "R35"))),
    stream = paste("each test draws from stream <stream> of the seed: design_seed for world-v1;",
                   "the Monte Carlo (Task 12) re-draws per rep from the rep seed")
  ),
  tests = lapply(designs, function(d) list(
    test_id = d$id, channel = d$channel, scale = d$scale, start = format(d$start), end = format(d$end),
    weeks = as.integer(d$weeks), n_treat = as.integer(d$n_treat), ufs = uf_list(d$treat),
    controls = uf_list(d$control), exclude = uf_list(d$exclude), buffer = uf_list(d$buffer),
    exclude_donors = uf_list(union(d$exclude, d$buffer)), pool = uf_list(d$pool),
    buffer_rule = d$buffer_rule, stream = paste0("geo_design_", d$id)))
)
names(experiments$tests) <- NULL
header <- c(
  "# Geo experiments of world-v1 (Task 5). Written by r/design_tests.R: rerun it, do not edit by hand.",
  "# Designed on the design world (scenario a, seed 20261216, no test running, weeks before 2024-01-01;",
  "# ruling R5). Dates are week Mondays, inclusive, as mixsim's GeoTest reads them: a test whose last",
  "# Monday is 2024-04-08 runs through Sunday 2024-04-14. scale 0 switches the channel off, 1.5 is +50%.",
  "# ufs are treated, controls are the donors; exclude and buffer are in neither arm (exclude_donors is",
  "# their union, as mixfit's geo_series reads it). The rule (ruling R30) drew the three sets once with",
  "# R's generator from each test's stream of design_seed; Python applies the same rule with its own",
  "# generator (the two need not match). rule.shock_exclusions (ruling R35) puts RS in neither arm of",
  "# any test that overlaps or follows May to August 2024.")
dir.create(file.path(repo, "configs"), showWarnings = FALSE)
writeLines(c(header, yaml::as.yaml(experiments, indent.mapping.sequence = TRUE)),
           file.path(repo, "configs", "experiments.yaml"), useBytes = TRUE)

# ---- results/geo/design.json ---------------------------------------------------------
total_seconds <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))
test_json <- lapply(designs, function(d) list(
  test_id = d$id, channel = d$channel, scale = d$scale, start = format(d$start), end = format(d$end),
  weeks = d$weeks, n_treat = d$n_treat, treat = I(d$treat), control = I(d$control), buffer = I(d$buffer),
  exclude = I(d$exclude), buffer_rule = d$buffer_rule, draw_tries = d$draw_tries,
  placebo_window = d$cells_2023$window,
  placebo_alignment = list(rule = d$placebo_window$rule, event = d$placebo_window$event,
                           event_date = format(d$placebo_window$event_date),
                           placebo_event_date = format(d$placebo_window$placebo_event_date),
                           weeks_before_event = d$placebo_window$weeks_before_event),
  method = d$method, n_sim = d$n_sim,
  n_sim_spend_too_small = d$n_sim_spend_too_small,
  null_sd_iroas = d$null_sd, null_mean_iroas = d$null_mean, null_sd_rel = d$null_sd_rel,
  mde_iroas = d$mde, mde_rel = d$mde_rel, expected = d$expected,
  power_at_expected = d$power, power_at_band_floor = d$power_band_floor,
  naive_iroas_check = if (is.null(d$naive)) NA else list(
    ruling = "R33", truth_iroas = 0, alpha = ALPHA,
    what = "probability that the test's 1 - alpha interval leaves out each naive iROAS when the true iROAS is 0",
    values = d$naive),
  cells_2023 = d$cells_2023[c("sales", "spend_changed", "mde_rs")],
  power_by_lift = d$power_grid, n_treat_scan = d$scan))
names(test_json) <- names(designs)
design_json <- list(
  task = "Task 5: geo-test design on the pre-period (rulings R5, R10, R30, R31, R32, R33, R35)",
  written = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  design_world = experiments$design_world,
  settings = list(
    k = K, max_share = MAX_SHARE, min_donors = MIN_DONORS, method = METHOD, n_sim = N_SIM, alpha = ALPHA,
    target_power = TARGET_POWER, n_treat_scan = N_TREAT_SCAN,
    effect_units = "iROAS: R$ of sales per R$ of spend changed in the treated UFs and weeks",
    power = "two-sided normal test at alpha with the placebo SD: power = P(|estimate| > z SD)",
    placebo_window = paste("ruling R32: the test's Mondays a year earlier (start - 364 days), moved by whole weeks",
                           "so that the last week is as many weeks before the next calendar event (configs/calendar.yaml,",
                           "recurring in the earlier year) as the test's last week; the 364-day shift stays when no event",
                           "falls in the window plus one week in either year"),
    n_treat_rule = "T1 fixed at 6; T2 and T3: smallest n_treat in 3..10 with power >= 0.80 at the expected iROAS, else 10"),
  groups = groups,
  pool_check = list(
    why = "the cap is about concentration and cost; per-UF match error does not single out SP",
    concentration = conc, uf_match = uf_match_by_uf),
  tests = test_json,
  null_grid = list(
    method = GRID_METHOD, n_sim = GRID_N_SIM,
    rule = "base rule (strata, pool cap, no exclusion or buffer); windows drawn among the 2023 Mondays",
    conversion = paste("one set of fits per (n_treat, weeks); null_sd_iroas_<channel> is the SD of each",
                       "placebo's gap over the channel spend it would remove (ruling R31)"),
    method_check = grid_method_check,
    cells = grid),
  runtime = list(
    seconds_per_fit_one_process = sec_per_fit, workers = workers,
    placebo_fits_this_run = fits$n, placebo_wall_seconds_this_run = fits$seconds,
    wall_seconds_per_fit_parallel = if (fits$n > 0) fits$seconds / fits$n else NA_real_,
    total_seconds = total_seconds,
    note_cache = paste("sets reused from $MIX_DATA/design/placebos keep the seconds they took when made;",
                       "placebo_wall_seconds_all_sets adds them up whether made in this run or before"),
    placebo_wall_seconds_all_sets = attr(uf_match, "seconds") +
      sum(unlist(lapply(designs, function(d) d$scan$seconds)), na.rm = TRUE) +
      sum(vapply(grid_method_check, `[[`, numeric(1), "seconds_scm")) + sum(grid$seconds))
)
dir.create(file.path(repo, "results", "geo"), recursive = TRUE, showWarnings = FALSE)
jsonlite::write_json(design_json, file.path(repo, "results", "geo", "design.json"), auto_unbox = TRUE, na = "null",
                     digits = NA, pretty = TRUE)
say("done in", round(total_seconds / 60, 1), "min;", fits$n, "placebo fits this run,",
    round(sec_per_fit, 2), "s per fit in one process")
