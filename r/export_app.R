# Task 15: the browser app's data (spec section 7). Reads the fits from the targets store with
# targets::tar_read (never tar_make: the store stays current) and the results JSON of Tasks 5 to 14;
# the code is in mixfit (R/export.R), tested in tests/testthat/test-export.R.
#
# Usage (from r/, the store as r/_targets.yaml names it):
#   Rscript export_app.R              data.json, the CSV and the JS fixtures (about 6 min: R optimizers)
#   Rscript export_app.R --data-only  data.json and the CSV; the fixtures stay as they are
#
# Writes:
#   ../app/data.json            M1, M5 and M6 posterior draws for the live planner (400 each), the plan
#                               box, the marked plans and their truth, E3, the geo null-SD grid and tile
#                               grid, attribution credit, the M6 decomposition, data quality, Monte Carlo
#   ../app/sample-52w.csv       the observed UF-week panel of the reference year, allow-listed columns
#   ../tests/js/fixtures.json   R's values that tests/js/parity.test.js checks app/core.js against

t_start <- proc.time()[["elapsed"]]
suppressPackageStartupMessages(pkgload::load_all("mixfit", quiet = TRUE))
log_step <- function(...) message(sprintf("[%5.0f s] ", proc.time()[["elapsed"]] - t_start), sprintf(...))

fits <- list(M1 = targets::tar_read(fit_M1), M5 = targets::tar_read(ref_M5), M6 = targets::tar_read(ref_M6))
panel <- targets::tar_read(panel)
log_step("fits and panel read from the store")

x <- export_app(out = file.path("..", "app", "data.json"), fits = fits, panel = panel,
                results = file.path("..", "results"), public = file.path("..", "public"),
                sample_out = file.path("..", "app", "sample-52w.csv"))
log_step("app/data.json written: %.2f MB", file.size(file.path("..", "app", "data.json")) / 2^20)

if ("--data-only" %in% commandArgs(trailingOnly = TRUE)) {
  log_step("--data-only: tests/js/fixtures.json left as it is")
  quit(save = "no")
}
budget <- list(plans = jsonlite::read_json(file.path("..", "results", "budget", "plans.json"), simplifyVector = TRUE),
               metrics = jsonlite::read_json(file.path("..", "results", "budget", "metrics.json"), simplifyVector = TRUE))
fx <- app_fixtures(x, budget = budget)
app_write_json(fx, file.path("..", "tests", "js", "fixtures.json"), digits = NA)
log_step("tests/js/fixtures.json written: %d points, %d optimizer budgets", length(fx$points), length(fx$optimize))
