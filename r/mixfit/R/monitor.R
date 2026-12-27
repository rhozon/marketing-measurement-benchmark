# Monitoring of the weekly run (spec 6.4): each new week of observed sales against the
# forecast interval, an alert after k weeks outside, drift of the parameters between two fits,
# and the run summary the weekly DAG's report task writes.

#' Observed sales against a forecast interval, week by week.
#'
#' `fc` is a forecast as forecast_base or forecast_plan give it (one model): `week` and the
#' interval of `level` in the columns `lo<p>` and `hi<p>`, p = 100 x level (lo90 and hi90 for
#' 0.90). `actual` holds `week` and `sales`. Only weeks in both are read, in week order; a week with
#' missing sales is not observed yet and is left out. A week
#' is `inside` when its sales lie in [lo, hi] (the bounds count as inside, as in
#' interval_coverage); `alert` is TRUE from the k-th week of a run of consecutive weeks outside
#' until the run ends. tibble(week, inside, alert).
monitor_intervals <- function(fc, actual, level = 0.90, k = 3) {
  if (!is.numeric(k) || length(k) != 1 || is.na(k) || k < 1 || k != round(k)) {
    stop("k must be a whole number of weeks, at least 1")
  }
  cols <- sprintf(c("lo%d", "hi%d"), as.integer(round(100 * level)))
  missing <- setdiff(c("week", cols), names(fc))
  if (length(missing)) stop("the forecast has no ", 100 * level, "% interval: missing ", paste(missing, collapse = ", "))
  d <- merge(as.data.frame(fc)[c("week", cols)], as.data.frame(actual)[c("week", "sales")], by = "week")
  d <- d[!is.na(d$sales), , drop = FALSE]
  d <- d[order(d$week), , drop = FALSE]
  inside <- d$sales >= d[[cols[1]]] & d$sales <= d[[cols[2]]]
  run <- integer(length(inside))                 # consecutive weeks outside, up to each week
  for (i in seq_along(inside)) run[i] <- if (inside[i]) 0L else (if (i > 1) run[i - 1] else 0L) + 1L
  tibble::tibble(week = d$week, inside = inside, alert = run >= k)
}

#' Drift of each parameter between two fits: the change of its posterior mean in posterior
#' standard deviations of the old fit, (mean(new) - mean(old)) / sd(old).
#'
#' `old` and `new` are fits (their `draws`) or data frames of draws; the columns both hold are
#' compared, the draw indices (.chain, .iteration, .draw) left out. A column constant in the
#' old fit (a fixed shape of a single shape set) has no SD to scale by: 0 when its value is
#' unchanged, NA otherwise. Two fits must have the same channels in the same order, since beta[k] is
#' read by position. tibble(param, shift_sd), in the old fit's column order.
param_drift <- function(old, new) {
  if (inherits(old, "mmm_fit") && inherits(new, "mmm_fit") && !identical(old$channels, new$channels)) {
    stop("the two fits have different channels, or the same in another order: their beta[k] are not comparable")
  }
  draws <- function(x) as.data.frame(if (inherits(x, "mmm_fit")) x$draws else x, check.names = FALSE)
  a <- draws(old)
  b <- draws(new)
  keep <- intersect(names(a), names(b))
  keep <- keep[!keep %in% c(".chain", ".iteration", ".draw") & vapply(a[keep], is.numeric, logical(1))]
  shift <- vapply(keep, function(p) {
    d <- mean(b[[p]]) - mean(a[[p]])
    s <- stats::sd(a[[p]])
    if (is.na(s) || s == 0) return(if (d == 0) 0 else NA_real_)
    d / s
  }, numeric(1))
  tibble::tibble(param = keep, shift_sd = unname(shift))
}

#' Run summary of the weekly DAG (its report task): the targets metadata of `store` and the
#' forecast monitor, written as JSON to `out`.
#'
#' Targets: how many stems and branches the store holds, their seconds, the names of those
#' that errored or warned, and the last build time. Monitor: the stored forecast `forecast`
#' (rows of model `model`) against the national weekly sales of the stored `panel`, by
#' monitor_intervals at each of `levels` with `k`: weeks read, share inside, alert weeks. The
#' pipeline's forecasts carry 80% and 95% intervals, hence the default levels. Returns the
#' summary (a list) invisibly.
run_summary <- function(out, store = targets::tar_config_get("store"), forecast = "forecast_f1", panel = "panel",
                        model = "mmm", levels = c(0.80, 0.95), k = 3) {
  meta <- targets::tar_meta(fields = c("type", "seconds", "warnings", "error", "time"), store = store)
  meta <- meta[meta$type %in% c("stem", "branch"), , drop = FALSE]
  flagged <- function(x) I(sort(meta$name[!is.na(x) & nzchar(x)]))
  fc <- targets::tar_read_raw(forecast, store = store)
  fc <- fc[fc$model == model, , drop = FALSE]
  nat <- national_panel(targets::tar_read_raw(panel, store = store))
  actual <- tibble::tibble(week = nat$week, sales = nat$sales)
  monitor <- lapply(levels, function(level) {
    m <- monitor_intervals(fc, actual, level = level, k = k)
    list(level = level, k = k, weeks = nrow(m), inside = mean(m$inside), alert_weeks = I(format(m$week[m$alert])))
  })
  s <- list(written_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S", tz = "UTC"), store = store,
            targets = list(n = nrow(meta), seconds = sum(meta$seconds, na.rm = TRUE), errored = flagged(meta$error),
                           warned = flagged(meta$warnings),
                           last_built = if (all(is.na(meta$time))) NA_character_ else
                             format(max(meta$time, na.rm = TRUE), "%Y-%m-%d %H:%M:%S", tz = "UTC")),
            monitor = list(forecast = forecast, model = model,
                           level = vapply(monitor, `[[`, 0, "level"), weeks = vapply(monitor, `[[`, 0L, "weeks"),
                           inside = vapply(monitor, `[[`, 0, "inside"), alert_weeks = lapply(monitor, `[[`, "alert_weeks")))
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  jsonlite::write_json(s, out, auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
  invisible(s)
}
