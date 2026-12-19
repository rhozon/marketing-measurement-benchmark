# Geo analysis G1 to G6 of the three 2024 geo tests of world-v1, Task 10: lift by six estimators,
# space placebo p-values and the conformal interval, scored against E4.
#
# Usage (world-v1 built, marts built by scripts/build_marts.py):
#   cd r && Rscript geo_analysis.R
#
# Reads:
#   $MIX_DATA/world-v1/a/mixmarts.duckdb  marts.mmm_geo_week, the careful mart (read only): the observed
#                                         UF-week panel; only uf, week and sales reach the estimators;
#   ../configs/experiments.yaml           the tests: treated UFs, controls, exclude, buffer, window, scale;
#   ../results/geo/design.json            each test's power, MDE and placebo bias, written beside its
#                                         estimates (ruling R37 for T3); never rewritten here;
#   ../results/truth/world-v1/E4.json     read only after every estimate is made: the truth to score
#                                         against and the iROAS denominator, spend changed (ruling R36).
#
# Buffer settings: "with" is the design (buffer UFs in neither arm), "without" puts the buffer UFs in the
# controls. Only T3 has a buffer (buffer_rule neighbors_of_treated); T1 and T2 run once, setting "none".
# RS stays out of T2 and T3 in both settings, as donor and as placebo (ruling R35).
#
# Writes ../results/geo: estimates.json, scores.json, meta.json.

t_start <- proc.time()[["elapsed"]]
suppressPackageStartupMessages(pkgload::load_all("mixfit", quiet = TRUE))

METHODS <- c(G1 = "geo_did", G2 = "geo_tbr", G3 = "geo_sc", G4 = "geo_asc", G5 = "geo_sdid", G6 = "geo_causalimpact")
mix_data <- Sys.getenv("MIX_DATA", file.path(Sys.getenv("USERPROFILE", Sys.getenv("HOME")), "data", "marketing-measurement"))
marts <- file.path(mix_data, "world-v1", "a", "mixmarts.duckdb")
out_dir <- file.path("..", "results", "geo")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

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
DBI::dbDisconnect(con, shutdown = TRUE)
panel$week <- as.Date(panel$week)
panel <- tibble::as_tibble(panel[order(panel$uf, panel$week), ])
stopifnot(!anyNA(panel$sales), nrow(panel) == length(unique(panel$uf)) * length(unique(panel$week)))

tests <- yaml::read_yaml(file.path("..", "configs", "experiments.yaml"))$tests
names(tests) <- vapply(tests, `[[`, "", "test_id")

# ---- settings: each test with its buffer and, when it has one, without
settings <- list()
for (tst in tests) {
  if (length(unlist(tst$buffer))) {
    settings[[paste(tst$test_id, "with")]] <- list(test = tst, buffer = "with")
    settings[[paste(tst$test_id, "without")]] <- list(test = geo_unbuffered(tst), buffer = "without")
  } else {
    settings[[paste(tst$test_id, "none")]] <- list(test = tst, buffer = "none")
  }
}
for (s in settings) {
  g <- geo_series(panel, s$test)
  donors <- setdiff(unique(g$long$geo), "treated")
  if (!setequal(donors, unlist(s$test$controls))) stop(s$test$test_id, " ", s$buffer, ": donors differ from the yaml controls")
  if ("RS" %in% c(donors, unlist(s$test$ufs)) && s$test$test_id != "T1") stop("RS in an arm of ", s$test$test_id)
}
BUFFER_NOTE <- c(none = "no buffer in the design (buffer_rule none): with and without the buffer coincide, run once",
                 with = "buffer UFs in neither arm (the design)",
                 without = "buffer UFs joined to the controls")

# ---- estimates, placebo p-values and conformal intervals
rows <- list()
runtime <- list()
for (key in names(settings)) {
  s <- settings[[key]]
  for (m in names(METHODS)) {
    e <- timed(get(METHODS[[m]])(panel, s$test))
    p <- timed(geo_placebo(panel, s$test, m))
    log_step("%s %s: lift %.0f [%.0f, %.0f], placebo p %.3f (%d placebos); %.0f s + %.0f s",
             key, m, e$value$value, e$value$lo, e$value$hi, p$value, attr(p$value, "n_placebo"),
             e$seconds, p$seconds)
    est <- e$value
    est$buffer <- s$buffer
    est$buffer_note <- BUFFER_NOTE[[s$buffer]]
    est$n_controls <- length(unlist(s$test$controls))
    est$placebo_p <- as.numeric(p$value)
    est$n_placebo <- attr(p$value, "n_placebo")
    rows[[length(rows) + 1]] <- est
    runtime[[length(runtime) + 1]] <- list(test_id = s$test$test_id, buffer = s$buffer, method = m,
                                           estimate_s = e$seconds, placebo_s = p$seconds)
  }
  ci <- timed(geo_conformal(panel, s$test))
  log_step("%s conformal: [%.0f, %.0f]; %.0f s", key, ci$value[1], ci$value[2], ci$seconds)
  last <- seq(length(rows) - length(METHODS) + 1, length(rows))
  for (i in last) {
    rows[[i]]$conformal_lo <- ci$value[1]
    rows[[i]]$conformal_hi <- ci$value[2]
  }
  runtime[[length(runtime) + 1]] <- list(test_id = s$test$test_id, buffer = s$buffer, method = "conformal",
                                         estimate_s = ci$seconds, placebo_s = NA_real_)
}
est <- do.call(rbind, rows)
estimation_s <- proc.time()[["elapsed"]] - t_start

# ---- after estimation: E4 (spend changed for iROAS, truth for scores) and the design
e4 <- jsonlite::fromJSON(file.path("..", "results", "truth", "world-v1", "E4.json"))
e4 <- e4[e4$estimand == "E4", ]
truth_of <- function(q) {
  x <- e4[e4$quantity == q, ]
  stats::setNames(x$value, x$test_id)
}
lift_truth <- truth_of("lift_sales")
lift_mcse <- stats::setNames(e4$mcse[e4$quantity == "lift_sales"], e4$test_id[e4$quantity == "lift_sales"])
spend_changed <- truth_of("spend_changed")
iroas_truth <- truth_of("iroas")
stopifnot(setequal(names(lift_truth), names(tests)))

est <- geo_with_iroas(est, unname(spend_changed[est$test_id]))

design <- jsonlite::fromJSON(file.path("..", "results", "geo", "design.json"), simplifyVector = FALSE)$tests
design_row <- function(id) {
  d <- design[[id]]
  list(power_at_expected = d$power_at_expected, mde_iroas = d$mde_iroas,
       placebo_bias_iroas = d$null_mean_iroas, placebo_sd_iroas = d$null_sd_iroas,
       placebo_bias_sd = d$null_mean_iroas / d$null_sd_iroas)
}
d3 <- design_row("T3")
R37_NOTE <- sprintf(paste0("ruling R37: T3's residual placebo bias is %+.2f iROAS (%.2f SD of the placebo estimates) ",
                           "and its power at the expected iROAS is %.3f: T3 is underpowered by design; the estimate ",
                           "is not corrected for the bias"), d3$placebo_bias_iroas, d3$placebo_bias_sd, d3$power_at_expected)
for (f in c("power_at_expected", "mde_iroas", "placebo_bias_iroas", "placebo_sd_iroas", "placebo_bias_sd")) {
  est[[paste0("design_", f)]] <- vapply(est$test_id, function(id) design_row(id)[[f]], numeric(1))
}
est$design_note <- ifelse(est$test_id == "T3", R37_NOTE, NA_character_)

cols <- c("method", "estimand", "channel", "test_id", "value", "lo", "hi", "note", "buffer", "buffer_note",
          "n_controls", "spend_changed", "iroas", "iroas_lo", "iroas_hi", "placebo_p", "n_placebo",
          "conformal_lo", "conformal_hi", grep("^design_", names(est), value = TRUE))
est <- est[, cols]
write_json(est, "estimates.json")

# ---- scores against E4 lift_sales
sc <- est[, c("method", "test_id", "buffer", "value", "lo", "hi", "conformal_lo", "conformal_hi", "placebo_p",
              "iroas", "design_note")]
sc$truth <- unname(lift_truth[sc$test_id])
sc$truth_mcse <- unname(lift_mcse[sc$test_id])
sc$error <- sc$value - sc$truth
sc$rel_error <- sc$error / sc$truth
sc$covers <- sc$lo <= sc$truth & sc$truth <= sc$hi
sc$conformal_covers <- sc$conformal_lo <= sc$truth & sc$truth <= sc$conformal_hi
sc$truth_iroas <- unname(iroas_truth[sc$test_id])
sc$iroas_error <- sc$iroas - sc$truth_iroas
design_setting <- sc$buffer %in% c("none", "with")
summary <- do.call(rbind, unname(lapply(split(sc[design_setting, ], sc$method[design_setting]), function(x) {
  tibble::tibble(method = x$method[1], tests = nrow(x), mean_abs_rel_error = mean(abs(x$rel_error)),
                 mean_abs_iroas_error = mean(abs(x$iroas_error)), covered = sum(x$covers),
                 conformal_covered = sum(x$conformal_covers), placebo_p_below_0.10 = sum(x$placebo_p < 0.10))
})))
spillover <- do.call(rbind, lapply(names(METHODS), function(m) {
  w <- sc[sc$method == m & sc$test_id == "T3", ]
  tibble::tibble(method = m, with_buffer = w$value[w$buffer == "with"], without_buffer = w$value[w$buffer == "without"],
                 difference = w$value[w$buffer == "without"] - w$value[w$buffer == "with"])
}))
write_json(list(truth = lapply(names(lift_truth), function(id) list(test_id = id, lift_sales = lift_truth[[id]],
                                                                    mcse = lift_mcse[[id]],
                                                                    spend_changed = spend_changed[[id]],
                                                                    iroas = iroas_truth[[id]])),
                truth_note = "E4 lift_sales: sales of the higher-spend arm minus the lower-spend arm in the test UFs and weeks (positive for a switch-off)",
                t3_note = R37_NOTE,
                rows = sc, summary = summary, summary_note = "design settings only (T1 and T2 none, T3 with buffer); T1's true lift is near zero (0.09% of its cell sales), so its relative error is large and the iROAS error is the comparable scale",
                t3_spillover = spillover,
                t3_spillover_note = "T3 lift without the buffer minus with it: buffer UFs lose TV spillover in the test, so as controls they pull the counterfactual and the lift down"),
           "scores.json")

# ---- meta: spend check, settings, runtimes
cell_spend <- function(tst) {
  rows <- panel$uf %in% unlist(tst$ufs) & panel$week >= as.Date(tst$start) & panel$week <= as.Date(tst$end)
  sum(panel[[paste0("spend_", tst$channel)]][rows])
}
spend_check <- lapply(tests, function(tst) {
  observed <- cell_spend(tst)
  list(test_id = tst$test_id, scale = tst$scale, observed_cell_spend = observed,
       observed_spend_changed = if (tst$scale > 0) abs(1 - tst$scale) * observed / tst$scale else NA_real_,
       e4_spend_changed = spend_changed[[tst$test_id]])
})
methods <- c(G1 = "difference in differences on series over their pre-test means; Newey-West interval",
             G2 = "time-based regression (Kerman et al. 2017), treated total on control total; t interval",
             G3 = "synthetic control (Abadie et al. 2010) by tidysynth; in-space placebo interval",
             G4 = "augmented synthetic control (Ben-Michael et al. 2021) by augsynth, ridge; conformal block interval",
             G5 = "synthetic difference in differences (Arkhangelsky et al. 2021) by synthdid; placebo SE",
             G6 = "structural time series by CausalImpact (Brodersen et al. 2015), donors as covariates; posterior interval")
write_json(list(methods = as.list(methods),
                input = "marts.mmm_geo_week of the careful mart, world-v1 scenario a; columns uf, week, sales",
                buffer_settings = as.list(BUFFER_NOTE),
                placebo = "space placebo: each control UF in turn treated, the other controls its donors; statistic |mean post-test gap| / pre-test RMSPE; p = (1 + placebos at least the test's) / (1 + placebos)",
                conformal = "Chernozhukov, Wuthrich and Zhu (2021): constant weekly effect, synthetic control (simplex weights) refitted on every week under each null, |sum of post-test residuals|, every circular shift of the residuals; 95%; the same interval for every method of a test and setting",
                iroas = "ruling R36: lift over E4 spend_changed (|1 - scale| x spend in the test UFs and weeks); NA with note 'spend too small' below R$ 1,000",
                seeds = list(sdid_placebo = stream_seed(DESIGN_SEED, "geo_sdid"),
                             causalimpact = stream_seed(DESIGN_SEED, "geo_causalimpact"),
                             note = "streams of DESIGN_SEED; the other estimators are deterministic"),
                spend_check = unname(spend_check),
                spend_check_note = "an off test's observed cell spend is 0, so its spend changed is the E4 value; for T2 the observed cell spend gives |1 - 1.5| / 1.5 of it",
                runtime = runtime, estimation_s = estimation_s, total_s = proc.time()[["elapsed"]] - t_start,
                versions = list(R = paste(R.version$major, R.version$minor, sep = "."),
                                tidysynth = as.character(utils::packageVersion("tidysynth")),
                                augsynth = as.character(utils::packageVersion("augsynth")),
                                synthdid = as.character(utils::packageVersion("synthdid")),
                                CausalImpact = as.character(utils::packageVersion("CausalImpact")),
                                bsts = as.character(utils::packageVersion("bsts")),
                                quadprog = as.character(utils::packageVersion("quadprog")))),
           "meta.json")
print(as.data.frame(sc[, c("method", "test_id", "buffer", "value", "lo", "hi", "truth", "rel_error", "covers",
                           "placebo_p", "conformal_lo", "conformal_hi")]), digits = 4)
print(as.data.frame(summary), digits = 3)
log_step("done")
