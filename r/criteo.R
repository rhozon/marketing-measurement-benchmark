# Real data of Task 14 (spec 6.6; rulings R101 to R105): the public Criteo attribution dataset
# (Diemert, Meynet, Galland and Lefortier 2017; CC BY-NC-SA 4.0), run outside the targets pipeline,
# like r/mc.R. The code is in mixfit (R/criteo.R), tested on a fixture built by code
# (tests/testthat/test-criteo.R): no row of the file enters the repo.
#
# Usage (from r/):
#   Rscript criteo.R [--data $MIX_DATA/criteo] [--out ../results/criteo]
#
# Reads <data>/criteo_attribution_dataset.tsv in place with duckdb under a 4 GB memory limit.
# Writes <out>, aggregates only, each file with the source, revision, licence and citation:
#   counts.json      counts read from the file, beside the README's key figures (R101)
#   credit.json      last click against 40/20/40 within display, by click position and click age,
#                    on complete journeys, and the advertiser's attribution share (R103)
#   privacy.json     campaign conversions released with at least 50 converting users and Laplace
#                    noise at epsilon Inf, 1 and 0.1, 200 draws each (R104)
#   propensity.json  P(conversion | click): leak check, campaign split 60/20/20, ridge penalty from
#                    campaign folds, AUC and calibration before and after recalibration with
#                    bootstrap intervals over test campaigns, reliability table (R102)
#   meta.json        settings, run times, peak memory, package versions

t_start <- proc.time()[["elapsed"]]
suppressPackageStartupMessages(pkgload::load_all("mixfit", quiet = TRUE))

args <- commandArgs(trailingOnly = TRUE)
OPTIONS <- c("--data", "--out")
unknown <- setdiff(args[startsWith(args, "--")], OPTIONS)
if (length(unknown)) stop("unknown arguments: ", paste(unknown, collapse = " "))
arg <- function(name, default) {
  i <- match(name, args)
  if (is.na(i)) return(default)
  if (i == length(args) || startsWith(args[i + 1], "--")) stop(name, " needs a value")
  args[i + 1]
}
MIX_DATA <- Sys.getenv("MIX_DATA", file.path(Sys.getenv("USERPROFILE", Sys.getenv("HOME")), "data",
                                             "marketing-measurement"))
DATA <- arg("--data", file.path(MIX_DATA, "criteo"))
OUT <- arg("--out", file.path("..", "results", "criteo"))
FILE <- file.path(DATA, "criteo_attribution_dataset.tsv")
REPO <- normalizePath("..", winslash = "/")
if (startsWith(normalizePath(DATA, winslash = "/", mustWork = FALSE), REPO)) stop("--data must be outside the repo")

SEED <- 20261222L
MEMORY_LIMIT <- "4GB"
THREADS <- 4L
K <- 50
EPS <- c(Inf, 1, 0.1)
N_DRAWS <- 200
TOP <- 20
N_BOOT <- 200
HASH_BITS <- 18
N_FOLDS <- 5
NLAMBDA <- 30
README <- list(impressions = "16.5M", conversions = "45K", campaigns = "700", days = 30,
               note = "key figures printed in the dataset's README.md; the file does not match them (ruling R101)")

log_step <- function(...) message(sprintf("[%6.0f s] ", proc.time()[["elapsed"]] - t_start), sprintf(...))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
write_json <- function(x, name) {
  jsonlite::write_json(c(list(source = CRITEO_SOURCE), x), file.path(OUT, name), auto_unbox = TRUE, digits = NA,
                       pretty = TRUE, na = "null")
}
seconds <- list()
timed <- function(name, expr) {
  t0 <- proc.time()[["elapsed"]]
  value <- expr
  seconds[[name]] <<- round(proc.time()[["elapsed"]] - t0, 1)
  log_step("%s done in %.0f s", name, seconds[[name]])
  value
}

con <- criteo_connect(FILE, memory_limit = MEMORY_LIMIT, threads = THREADS)

# ---- counts (R101)
counts <- timed("counts", criteo_counts(con))
write_json(list(
  ruling = "R101: published counts come from the file, not from its README",
  file = counts, readme = README,
  definitions = list(
    rows = "impressions (one row each)",
    journeys = "pairs (conversion_id, uid): conversion ids repeat across users",
    attributed_conversion_ids = "conversion ids with attribution = 1 on a row: the advertiser gave the conversion to this network",
    conversions_without_click = "rows with conversion = 1 and click = 0",
    impression_days = "last impression timestamp minus the first, in days",
    conversion_days = "last conversion timestamp, in days from the first impression")), "counts.json")

# ---- credit within display (R103)
credit <- timed("credit", criteo_position_credit(con))
cs <- attr(credit, "summary")
write_json(list(
  ruling = "R103",
  rules = list(last_click = "the last click of the journey takes the conversion",
               position_based = "40/20/40: first and last click 0.4 each, middle clicks share 0.2; two clicks 50/50, one click takes all (A5)"),
  journey = "a journey is the pair (conversion_id, uid); complete when its rows number click_nb, carry one click_nb and hold positions 0 to click_nb - 1 once each; only complete journeys are credited",
  age = "time from the click to the conversion",
  share = "credit over complete journeys",
  rows = as.data.frame(credit), summary = cs,
  finding = sprintf(paste("%d of the %d complete journeys with two or more clicks span more than one campaign, so",
                          "the credit rule cannot move a conversion between campaigns here; the rules differ only in",
                          "which click, and how old a click, takes the credit"),
                    as.integer(cs$complete_multi_click_across_campaigns), as.integer(cs$complete_multi_click)),
  caveat = paste("The data are sub-sampled and anonymised by the publisher; the attribution share describes this",
                 "sample, not the network's traffic.")), "credit.json")

# ---- privacy (R104)
privacy <- timed("privacy", criteo_privacy(con, k = K, eps = EPS, n_draws = N_DRAWS, seed = SEED, top = TOP))
cpu <- attr(privacy, "conversions_per_user")
rows <- as.data.frame(privacy)
rows$epsilon <- as.character(rows$epsilon)
write_json(list(
  ruling = "R104",
  release = sprintf(paste("conversions (journeys) per campaign; campaigns with fewer than %d converting users are",
                          "suppressed; kept counts get Laplace noise of scale 1/epsilon (sensitivity 1 per count),",
                          "rounded and floored at 0; %d seeded draws per epsilon, draw d with seed %d + d - 1 at",
                          "every epsilon"), K, N_DRAWS, SEED),
  measures = list(
    spearman = "rank correlation of released and raw counts over the kept campaigns",
    top_overlap = sprintf("share of the raw top %d campaigns (all campaigns) found in the released top %d", TOP, TOP),
    mare = "median absolute relative error of the released counts over the kept campaigns",
    q05_q95 = "5% and 95% of the draws; the plain column is their mean"),
  rows = rows, conversions_per_user = cpu,
  limit = sprintf(paste("Sensitivity 1 assumes one conversion per user and campaign. A converting user has up to",
                        "%.2f conversions on average in one campaign (%.2f over campaigns), and %d journeys count in",
                        "more than one campaign; protecting a user rather than a conversion would need a smaller",
                        "epsilon per count. The k threshold is applied to true counts and is not itself",
                        "differentially private."), cpu$max, cpu$mean, as.integer(cpu$journeys_in_several_campaigns))),
  "privacy.json")

# ---- propensity (R102)
prop <- timed("propensity", criteo_propensity(con, seed = SEED, hash_bits = HASH_BITS, n_folds = N_FOLDS,
                                              nlambda = NLAMBDA, n_boot = N_BOOT))
DBI::dbDisconnect(con, shutdown = TRUE)
write_json(list(
  ruling = "R102",
  model = paste("P(conversion | click) on clicked rows (no unclicked impression converts): ridge logistic",
                "(glmnet, alpha 0) on cat1 to cat9 hashed into 2^18 buckets, log(1 + time since the last click)",
                "with a missing flag, and log(cost), the last two only if the leak check clears them"),
  barred = CRITEO_BARRED,
  split = "campaigns split 60/20/20 into fit, recalibration and test parts, seeded; no campaign in two parts",
  penalty = sprintf(paste("lambda.min of the binomial deviance over %d campaign folds inside the fit part, each fold",
                          "fitted at the penalties of the path on every fit click (criteo_cv_ridge)"), N_FOLDS),
  recalibration = "logistic: intercept and slope on logit p, fitted on the recalibration part",
  recalibration_fit = prop$recalibration_fit,
  calibration = "slope of logit P(y) on logit p; intercept with the slope fixed at 1 (Van Calster et al. 2019)",
  intervals = sprintf("95%%, %d bootstrap draws of the test campaigns", N_BOOT),
  auc = prop$auc, calibration_slope = prop$calibration_slope, calibration_intercept = prop$calibration_intercept,
  recalibrated = c(prop$recalibrated[c("auc", "calibration_slope", "calibration_intercept")],
                   list(map = as.list(prop$recalibrated$map))), measures = as.data.frame(prop$intervals),
  reliability = as.data.frame(prop$reliability), sizes = as.data.frame(prop$sizes), n_fit_used = prop$n_fit_used,
  fit_sample = if (prop$n_fit_used == prop$sizes$clicks[1]) "every click of the fit campaigns" else "seeded sample",
  test_users_in_fit = prop$test_users_in_fit, lambda = prop$lambda, features = prop$features,
  leak_check = as.data.frame(prop$leak), hash_bits = prop$hash_bits, columns = prop$columns, seed = prop$seed),
  "propensity.json")

write_json(list(
  seed = SEED, duckdb = list(memory_limit = MEMORY_LIMIT, threads = THREADS), k = K, epsilons = as.character(EPS),
  n_draws = N_DRAWS, top = TOP, n_boot = N_BOOT, hash_bits = HASH_BITS, n_folds = N_FOLDS, nlambda = NLAMBDA,
  seconds = seconds, total_seconds = round(proc.time()[["elapsed"]] - t_start, 1),
  peak_working_set_gb = round(ps::ps_memory_info()[["peak_wset"]] / 2^30, 2),
  r = R.version.string,
  packages = lapply(c(duckdb = "duckdb", glmnet = "glmnet", Matrix = "Matrix", digest = "digest"),
                    function(p) as.character(utils::packageVersion(p)))), "meta.json")
log_step("written to %s", normalizePath(OUT, winslash = "/"))
