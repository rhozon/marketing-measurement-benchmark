# Geo analysis G1 to G6 of the three 2024 geo tests of world-v1: lift by six estimators,
# space placebo p-values and the conformal interval, scored against E4.
#
# Usage (world-v1 built, marts built by scripts/build_marts.py):
#   cd r && Rscript geo_analysis.R
#
# Reads:
#   $MIX_DATA/world-v1/a/mixmarts.duckdb  the careful mart (read only): marts.mmm_geo_week, the observed
#                                         UF-week panel, of which only uf, week and sales reach the
#                                         estimators; marts.experiments spend_channel, the observed spend
#                                         of each test's channel, for the spend changed;
#   ../configs/experiments.yaml           the tests: treated UFs, controls, exclude, buffer, window, scale;
#   ../results/geo/design.json            each test's power, MDE and placebo bias, written beside its
#                                         estimates (T3's placebo bias note); never rewritten here;
#   ../results/truth/world-v1/E4.json     read only after every estimate is made, for the scores: true
#                                         lift, true spend changed and true iROAS (their ratio).
#
# Settings of each test:
# - pre-test mask: "masked" leaves out of the pre-test weeks every week of each earlier
#   2024 test and 4 washout weeks after it, for every unit; "unmasked" keeps them (a sensitivity). T1 has
#   no earlier test: "none", run once. The masked run is the main result.
# - buffer: "with" is the design (buffer UFs in neither arm), "without" puts the buffer UFs in the
#   controls. Only T3 has a buffer (buffer_rule neighbors_of_treated); T1 and T2 have "none".
# RS stays out of T2 and T3 in every setting, as donor and as placebo.
#
# Writes ../results/geo: estimates.json, scores.json, meta.json.

t_start <- proc.time()[["elapsed"]]
suppressPackageStartupMessages(pkgload::load_all("mixfit", quiet = TRUE))

METHODS <- c(G1 = "geo_did", G2 = "geo_tbr", G3 = "geo_sc", G4 = "geo_asc", G5 = "geo_sdid", G6 = "geo_causalimpact")
WASHOUT <- 4   # weeks after an earlier test that stay out of a later test's pre-test weeks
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
spend <- DBI::dbGetQuery(con, "select test_id, channel, uf, week, spend_channel from marts.experiments")
DBI::dbDisconnect(con, shutdown = TRUE)
panel$week <- as.Date(panel$week)
panel <- tibble::as_tibble(panel[order(panel$uf, panel$week), ])
stopifnot(!anyNA(panel$sales), nrow(panel) == length(unique(panel$uf)) * length(unique(panel$week)))
spend$week <- as.Date(spend$week)
stopifnot(!anyNA(spend$spend_channel))

tests <- yaml::read_yaml(file.path("..", "configs", "experiments.yaml"))$tests
names(tests) <- vapply(tests, `[[`, "", "test_id")
masks <- lapply(names(tests), function(id) geo_pre_mask(tests, id, WASHOUT))
names(masks) <- names(tests)

# ---- settings: pre-test mask x buffer
settings <- list()
for (tst in tests) {
  mask <- masks[[tst$test_id]]
  mask_sets <- if (any(mask < as.Date(tst$start))) c("masked", "unmasked") else "none"
  buffer_sets <- if (length(unlist(tst$buffer))) c("with", "without") else "none"
  for (mk in mask_sets) for (bf in buffer_sets) {
    st <- if (bf == "without") geo_unbuffered(tst) else tst
    st$pre_mask <- if (mk == "masked") mask else NULL
    settings[[paste(tst$test_id, bf, mk)]] <- list(test = st, buffer = bf, pre_mask = mk)
  }
}
for (s in settings) {
  g <- geo_series(panel, s$test)
  donors <- setdiff(unique(g$long$geo), "treated")
  if (!setequal(donors, unlist(s$test$controls))) stop(s$test$test_id, " ", s$buffer, ": donors differ from the yaml controls")
  shocked <- intersect(shock_exclusions(s$test$start, s$test$weeks), c(donors, unlist(s$test$ufs)))
  if (length(shocked)) {
    stop(paste(shocked, collapse = " "), " in an arm of ", s$test$test_id, ", which overlaps or follows a local shock")
  }
}
BUFFER_NOTE <- c(none = "no buffer in the design (buffer_rule none): with and without the buffer coincide, run once",
                 with = "buffer UFs in neither arm (the design)",
                 without = "buffer UFs joined to the controls")
MASK_NOTE <- c(none = "no earlier 2024 test: masked and unmasked coincide, run once",
               masked = sprintf("pre-test weeks leave out every earlier 2024 test and %d washout weeks after it (main result)", WASHOUT),
               unmasked = "every week before the test is a pre-test week (sensitivity)")

# ---- estimates, placebo p-values, conformal intervals and observed spend changed
rows <- list()
runtime <- list()
for (key in names(settings)) {
  s <- settings[[key]]
  id <- s$test$test_id
  n_pre <- length(geo_series(panel, s$test)$pre)
  changed <- geo_spend_changed(spend[spend$test_id == id, ], s$test)
  setting_rows <- list()
  for (m in names(METHODS)) {
    e <- timed(get(METHODS[[m]])(panel, s$test))
    p <- timed(geo_placebo(panel, s$test, m))
    log_step("%s %s: lift %.0f [%.0f, %.0f], placebo p %.3f (%d placebos); %.0f s + %.0f s",
             key, m, e$value$value, e$value$lo, e$value$hi, p$value, attr(p$value, "n_placebo"),
             e$seconds, p$seconds)
    row <- e$value
    row$buffer <- s$buffer
    row$buffer_note <- BUFFER_NOTE[[s$buffer]]
    row$pre_mask <- s$pre_mask
    row$pre_mask_note <- MASK_NOTE[[s$pre_mask]]
    row$n_pre_weeks <- n_pre
    row$n_controls <- length(unlist(s$test$controls))
    row$placebo_p <- as.numeric(p$value)
    row$n_placebo <- attr(p$value, "n_placebo")
    setting_rows[[m]] <- row
    runtime[[length(runtime) + 1]] <- list(test_id = id, buffer = s$buffer, pre_mask = s$pre_mask, method = m,
                                           estimate_s = e$seconds, placebo_s = p$seconds)
  }
  ci <- timed(geo_conformal(panel, s$test))
  log_step("%s conformal: [%.0f, %.0f]; %.0f s; spend changed %.0f", key, ci$value[1], ci$value[2], ci$seconds, changed)
  setting_rows <- geo_with_iroas(do.call(rbind, unname(setting_rows)), rep(changed, length(METHODS)))
  if (!is.null(attr(ci$value, "note"))) {                  # no interval found: say why on every row
    log_step("%s %s", key, attr(ci$value, "note"))
    setting_rows$note <- paste0(ifelse(setting_rows$note == "", "", paste0(setting_rows$note, "; ")), attr(ci$value, "note"))
  }
  setting_rows$conformal_lo <- ci$value[1]
  setting_rows$conformal_hi <- ci$value[2]
  rows[[key]] <- setting_rows
  runtime[[length(runtime) + 1]] <- list(test_id = id, buffer = s$buffer, pre_mask = s$pre_mask, method = "conformal",
                                         estimate_s = ci$seconds, placebo_s = NA_real_)
}
est <- do.call(rbind, unname(rows))
estimation_s <- proc.time()[["elapsed"]] - t_start

# ---- after estimation: E4 (truth for scores) and the design
e4 <- jsonlite::fromJSON(file.path("..", "results", "truth", "world-v1", "E4.json"))
e4 <- e4[e4$estimand == "E4", ]
truth_of <- function(q, col = "value") {
  x <- e4[e4$quantity == q, ]
  stats::setNames(x[[col]], x$test_id)
}
lift_truth <- truth_of("lift_sales")
lift_mcse <- truth_of("lift_sales", "mcse")
spend_truth <- truth_of("spend_changed")
iroas_truth <- lift_truth / spend_truth     # true lift over true spend changed
stopifnot(setequal(names(lift_truth), names(tests)))

design <- jsonlite::fromJSON(file.path("..", "results", "geo", "design.json"), simplifyVector = FALSE)$tests
design_row <- function(id) {
  d <- design[[id]]
  list(power_at_expected = d$power_at_expected, mde_iroas = d$mde_iroas,
       placebo_bias_iroas = d$null_mean_iroas, placebo_sd_iroas = d$null_sd_iroas,
       placebo_bias_sd = d$null_mean_iroas / d$null_sd_iroas)
}
d3 <- design_row("T3")
R37_NOTE <- sprintf(paste0("T3's residual placebo bias is %+.2f iROAS (%.2f SD of the placebo estimates) ",
                           "and its power at the expected iROAS is %.3f: T3 is underpowered by design; the estimate ",
                           "is not corrected for the bias"), d3$placebo_bias_iroas, d3$placebo_bias_sd, d3$power_at_expected)
for (f in c("power_at_expected", "mde_iroas", "placebo_bias_iroas", "placebo_sd_iroas", "placebo_bias_sd")) {
  est[[paste0("design_", f)]] <- vapply(est$test_id, function(id) design_row(id)[[f]], numeric(1))
}
est$design_note <- ifelse(est$test_id == "T3", R37_NOTE, NA_character_)

cols <- c("method", "estimand", "channel", "test_id", "value", "lo", "hi", "note", "pre_mask", "pre_mask_note",
          "n_pre_weeks", "buffer", "buffer_note", "n_controls", "spend_changed", "iroas", "iroas_lo", "iroas_hi",
          "placebo_p", "n_placebo", "conformal_lo", "conformal_hi", grep("^design_", names(est), value = TRUE))
est <- est[, cols]
write_json(est, "estimates.json")

# ---- scores against E4: lift error first, then iROAS error and the spend changed gap
sc <- est[, c("method", "test_id", "pre_mask", "buffer", "value", "lo", "hi", "conformal_lo", "conformal_hi",
              "placebo_p", "spend_changed", "iroas", "design_note")]
sc$truth <- unname(lift_truth[sc$test_id])
sc$truth_mcse <- unname(lift_mcse[sc$test_id])
sc$error <- sc$value - sc$truth
sc$rel_error <- sc$error / sc$truth
sc$covers <- sc$lo <= sc$truth & sc$truth <= sc$hi
sc$conformal_covers <- sc$conformal_lo <= sc$truth & sc$truth <= sc$conformal_hi
sc$truth_spend_changed <- unname(spend_truth[sc$test_id])
sc$truth_iroas <- unname(iroas_truth[sc$test_id])
sc$iroas_error <- sc$iroas - sc$truth_iroas

summarise_scores <- function(x) {
  do.call(rbind, unname(lapply(split(x, x$method), function(y) {
    tibble::tibble(method = y$method[1], tests = nrow(y), mean_abs_error = mean(abs(y$error)),
                   mean_abs_rel_error = mean(abs(y$rel_error)), mean_abs_iroas_error = mean(abs(y$iroas_error)),
                   covered = sum(y$covers), conformal_covered = sum(y$conformal_covers),
                   placebo_p_below_0.10 = sum(y$placebo_p < 0.10))
  })))
}
design_buffer <- sc$buffer %in% c("none", "with")
main <- design_buffer & sc$pre_mask %in% c("none", "masked")
unmasked <- design_buffer & sc$pre_mask %in% c("none", "unmasked")
# masked against unmasked, same test and buffer
key <- function(x) paste(x$method, x$test_id, x$buffer)
with_mask <- sc[sc$pre_mask == "masked", ]
without_mask <- sc[sc$pre_mask == "unmasked", ]
mask_sens <- tibble::tibble(method = with_mask$method, test_id = with_mask$test_id, buffer = with_mask$buffer,
                            masked = with_mask$value,
                            unmasked = without_mask$value[match(key(with_mask), key(without_mask))])
mask_sens$difference <- mask_sens$unmasked - mask_sens$masked
# T3 with against without the buffer, same mask
t3 <- sc[sc$test_id == "T3", ]
spill <- do.call(rbind, lapply(c("masked", "unmasked"), function(m) {
  w <- t3[t3$pre_mask == m & t3$buffer == "with", ]
  o <- t3[t3$pre_mask == m & t3$buffer == "without", ]
  out <- tibble::tibble(pre_mask = m, method = w$method, with_buffer = w$value,
                        without_buffer = o$value[match(w$method, o$method)])
  out$difference <- out$without_buffer - out$with_buffer
  out
}))
spend_rows <- unique(sc[, c("test_id", "pre_mask", "buffer", "spend_changed", "truth_spend_changed")])
spend_rows$gap <- spend_rows$spend_changed - spend_rows$truth_spend_changed
spend_rows$gap_rel <- spend_rows$gap / spend_rows$truth_spend_changed

write_json(list(truth = lapply(names(lift_truth), function(id) list(test_id = id, lift_sales = lift_truth[[id]],
                                                                    mcse = lift_mcse[[id]],
                                                                    spend_changed = spend_truth[[id]],
                                                                    iroas = iroas_truth[[id]])),
                truth_note = paste("E4 lift_sales: sales of the higher-spend arm minus the lower-spend arm in the test UFs and",
                                   "weeks (positive for a switch-off); true iROAS = E4 lift_sales / E4 spend_changed"),
                primary_score = "lift error against E4 lift_sales (R$); iROAS error and the spend changed gap are secondary",
                t3_note = R37_NOTE,
                rows = sc,
                summary = summarise_scores(sc[main, ]),
                summary_note = paste("main settings: T1 none, T2 masked, T3 masked with buffer. T1's true lift is near zero",
                                     "(0.09% of its cell sales), so its relative error is large; the R$ and iROAS errors compare across tests"),
                summary_unmasked = summarise_scores(sc[unmasked, ]),
                summary_unmasked_note = "sensitivity: the same settings without the pre-test mask",
                mask_sensitivity = mask_sens,
                mask_sensitivity_note = "unmasked minus masked lift, same test and buffer",
                t3_spillover = spill,
                t3_spillover_note = paste("T3 lift without the buffer minus with it: buffer UFs lose TV spillover in the test, so as",
                                          "controls they pull the counterfactual and the lift down; the donor pool also grows from 9 to 16"),
                spend_changed = spend_rows,
                spend_changed_note = paste("observed spend changed (T2 observed test-cell spend x |1 - scale| / scale; T1 and",
                                           "T3 treated pre-test spend x control test over pre-test spend, pre-test weeks as in the estimate)",
                                           "against E4 spend_changed; the gap comes from price noise in spend-to-exposure")),
           "scores.json")

# ---- meta: settings, masks, runtimes
methods <- c(G1 = "difference in differences on series over their pre-test means; Newey-West interval",
             G2 = "time-based regression (Kerman et al. 2017), treated total on control total; t interval",
             G3 = "synthetic control (Abadie et al. 2010) by tidysynth; in-space placebo interval",
             G4 = "augmented synthetic control (Ben-Michael et al. 2021) by augsynth, ridge; conformal block interval",
             G5 = "synthetic difference in differences (Arkhangelsky et al. 2021) by synthdid; placebo SE",
             G6 = "structural time series by CausalImpact (Brodersen et al. 2015), donors as covariates; posterior interval")
write_json(list(methods = as.list(methods),
                input = paste("careful mart, world-v1 scenario a: marts.mmm_geo_week (uf, week, sales) for the estimators,",
                              "marts.experiments (spend_channel) for the spend changed"),
                buffer_settings = as.list(BUFFER_NOTE),
                pre_mask_settings = as.list(MASK_NOTE),
                pre_masks = lapply(names(tests), function(id) list(test_id = id, washout_weeks = WASHOUT,
                                                                    weeks = format(masks[[id]][masks[[id]] < as.Date(tests[[id]]$start)]))),
                pre_mask_handling = paste("masked weeks leave the series of every unit before any fit: G1 to G5, the placebos and the",
                                          "conformal interval run on the kept weeks in time order, renumbered; G6 (CausalImpact) keeps",
                                          "the whole timeline for its local level, with the treated series NA in the masked weeks and",
                                          "the donor covariates complete; the conformal moving blocks shift over the kept weeks, so a",
                                          "block may join weeks on either side of a masked stretch"),
                placebo = "space placebo: each control UF in turn treated, the other controls its donors; statistic |mean post-test gap| / pre-test RMSPE; p = (1 + placebos at least the test's) / (1 + placebos)",
                conformal = "Chernozhukov, Wuthrich and Zhu (2021): constant weekly effect, synthetic control (simplex weights) refitted on every kept week under each null, |sum of post-test residuals|, every circular shift of the residuals; the set is every effect with p > 0.05 (the same rule as G4's interval); the same interval for every method of a test and setting",
                iroas = "estimated lift over the observed spend changed (geo_spend_changed); NA with note 'spend too small' below R$ 1,000 of spend changed",
                seeds = list(sdid_placebo = stream_seed(DESIGN_SEED, "geo_sdid"),
                             causalimpact = stream_seed(DESIGN_SEED, "geo_causalimpact"),
                             note = "streams of DESIGN_SEED; the other estimators are deterministic"),
                runtime = runtime, estimation_s = estimation_s, total_s = proc.time()[["elapsed"]] - t_start,
                versions = list(R = paste(R.version$major, R.version$minor, sep = "."),
                                tidysynth = as.character(utils::packageVersion("tidysynth")),
                                augsynth = as.character(utils::packageVersion("augsynth")),
                                synthdid = as.character(utils::packageVersion("synthdid")),
                                CausalImpact = as.character(utils::packageVersion("CausalImpact")),
                                bsts = as.character(utils::packageVersion("bsts")),
                                quadprog = as.character(utils::packageVersion("quadprog")))),
           "meta.json")
print(as.data.frame(sc[, c("method", "test_id", "pre_mask", "buffer", "value", "lo", "hi", "truth", "covers",
                           "placebo_p", "conformal_lo", "conformal_hi", "iroas", "truth_iroas")]), digits = 4)
print(as.data.frame(summarise_scores(sc[main, ])), digits = 3)
print(as.data.frame(spend_rows), digits = 6)
log_step("done")
