# Two fields of the public Criteo attribution dataset that its README does not describe, cpo and
# time_since_last_click, counted on the real file (criteo_field_checks in mixfit, R/criteo_fields.R;
# tests in tests/testthat/test-criteo.R). Run outside the targets pipeline, like r/criteo.R.
#
# Usage (from r/):
#   Rscript criteo_fields.R [--data $MIX_DATA/criteo] [--out ../results/criteo]
#
# Reads <data>/criteo_attribution_dataset.tsv in place with duckdb under a 4 GB memory limit and
# writes <out>/fields.json: counts only, with the source, revision, licence and citation.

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

con <- criteo_connect(FILE, memory_limit = "4GB", threads = 4L)
fc <- criteo_field_checks(con)
DBI::dbDisconnect(con, shutdown = TRUE)

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
jsonlite::write_json(list(
  source = CRITEO_SOURCE,
  counts = fc,
  definitions = list(
    cpo_set = "rows whose cpo is not missing and not negative",
    cpo_set_without_conversion = "the same among rows with conversion = 0",
    clicks_with_previous = "clicked rows whose user has an earlier click on the same campaign in the file",
    equals_gap = "of those, rows whose time_since_last_click equals the time since that earlier click",
    first_clicks = "a user's first click on a campaign in the file",
    first_minus_one = "of those, rows whose time_since_last_click is -1; the others carry a time from a click the file does not hold"),
  seconds = round(proc.time()[["elapsed"]] - t_start, 1),
  r = R.version.string,
  duckdb = as.character(utils::packageVersion("duckdb"))),
  file.path(OUT, "fields.json"), auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
message(sprintf("written %s in %.0f s", normalizePath(file.path(OUT, "fields.json"), winslash = "/"),
                proc.time()[["elapsed"]] - t_start))
