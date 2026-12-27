# Monitoring of the weekly forecasts (spec 6.4: observed sales against the forecast
# interval, an alert after k weeks outside, parameter drift), the run summary of the weekly
# DAG's report task, and MLflow tracking from R.

weekly_fc <- function(n = 10) {
  tibble::tibble(week = seq(as.Date("2025-01-06"), by = 7, length.out = n), model = "mmm", mean = 100,
                 lo80 = 93, hi80 = 107, lo90 = 90, hi90 = 110, lo95 = 88, hi95 = 112)
}

test_that("test_alert_after_k_weeks_outside", {
  fc <- weekly_fc()
  # weeks 2-3 outside (a run of 2), weeks 5-8 outside (a run of 4), the bounds count as inside
  actual <- tibble::tibble(week = fc$week, sales = c(100, 120, 125, 110, 80, 85, 70, 115, 90, 100))
  m <- monitor_intervals(fc, actual, level = 0.90, k = 3)
  expect_named(m, c("week", "inside", "alert"))
  expect_equal(m$week, fc$week)
  expect_equal(m$inside, c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE))
  expect_equal(m$alert, c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE))
  # k = 2 alerts on the second week of each run; k = 5 never
  expect_equal(which(monitor_intervals(fc, actual, k = 2)$alert), c(3L, 6L, 7L, 8L))
  expect_false(any(monitor_intervals(fc, actual, k = 5)$alert))
  # the level picks the interval: at 80% weeks 4 (110) and 9 (90) are outside too, so weeks 2 to 9
  # are one run, alerting from its third week
  expect_equal(which(monitor_intervals(fc, actual, level = 0.80, k = 3)$alert), 4:9)
})

test_that("monitor_intervals reads only weeks observed, in week order, and needs the level's interval", {
  fc <- weekly_fc()
  actual <- tibble::tibble(week = rev(fc$week[1:6]), sales = c(80, 80, 80, 100, 100, 100))
  m <- monitor_intervals(fc[sample(nrow(fc)), ], actual, k = 3)
  expect_equal(m$week, fc$week[1:6])
  expect_equal(m$alert, c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE))
  expect_error(monitor_intervals(fc[c("week", "mean", "lo80", "hi80")], actual), "lo90")
  expect_error(monitor_intervals(fc, actual, k = 0), "k")
  expect_error(monitor_intervals(fc, actual, k = 2.5), "whole number")
  # a week whose sales are missing is not observed yet
  actual$sales[actual$week == fc$week[2]] <- NA
  expect_equal(monitor_intervals(fc, actual, k = 3)$week, fc$week[c(1, 3:6)])
})

test_that("test_param_drift_zero_on_same_fit", {
  fit <- fake_fit(fake_panel())
  d <- param_drift(fit, fit)
  expect_named(d, c("param", "shift_sd"))
  expect_true(all(c("beta[1]", "alpha[1]", "sigma", "decay[1]") %in% d$param))
  expect_false(any(d$param %in% c(".chain", ".iteration", ".draw")))
  expect_true(all(d$shift_sd == 0))
})

test_that("param_drift measures the shift of the mean in posterior SDs of the old fit", {
  old <- fake_fit(fake_panel())
  new <- old
  b <- old$draws[["beta[1]"]]
  new$draws[["beta[1]"]] <- b + 2 * stats::sd(b)
  new$draws[["decay[1]"]] <- 0.8                 # a fixed shape that changed: no SD to scale by
  d <- param_drift(old, new)
  expect_equal(d$shift_sd[d$param == "beta[1]"], 2, tolerance = 1e-12)
  expect_true(is.na(d$shift_sd[d$param == "decay[1]"]))
  expect_equal(d$shift_sd[d$param == "sigma"], 0)
  # plain data frames of draws work too, and only the columns both hold are compared
  d2 <- param_drift(as.data.frame(old$draws)[c("sigma", "beta[1]")], as.data.frame(new$draws)[c("beta[1]")])
  expect_equal(d2$param, "beta[1]")
})

test_that("param_drift refuses fits whose channels differ: beta[k] is not the same channel in both", {
  old <- fake_fit(fake_panel())
  new <- old
  new$channels <- rev(old$channels)
  expect_gt(length(old$channels), 1)
  expect_error(param_drift(old, new), "channels")
})

test_that("run_summary writes the targets metadata and the monitor's alerts of the stored forecast", {
  skip_if_not_installed("targets")
  dir <- withr::local_tempdir()
  fc <- weekly_fc()
  panel <- rbind(tibble::tibble(uf = "AA", week = fc$week, sales = c(60, 60, 60, 50, 40, 40, 40, 50, 50, 50)),
                 tibble::tibble(uf = "BB", week = fc$week, sales = 50))
  saveRDS(list(fc = rbind(fc, transform(fc, model = "snaive", lo80 = 0, hi80 = 1e9)), panel = panel),
          file.path(dir, "inputs.rds"))
  script <- file.path(dir, "_targets.R")
  writeLines(c("library(targets)", "tar_option_set(error = 'continue')",
               sprintf("inputs <- readRDS('%s')", normalizePath(file.path(dir, "inputs.rds"), winslash = "/")),
               "list(tar_target(panel, inputs$panel), tar_target(forecast_f1, inputs$fc),",
               "     tar_target(broken, if (TRUE) stop('boom') else 1))"), script)
  store <- file.path(dir, "_targets")
  suppressMessages(try(targets::tar_make(script = script, store = store, callr_function = NULL, reporter = "silent",
                                         envir = new.env(parent = globalenv())), silent = TRUE))
  out <- file.path(dir, "reports", "weekly_mix.json")
  s <- run_summary(out, store = store, levels = c(0.80, 0.95), k = 3)
  expect_true(file.exists(out))
  j <- jsonlite::read_json(out, simplifyVector = TRUE)
  expect_equal(j$targets$n, 3L)
  expect_equal(j$targets$errored, "broken")
  # national sales 110, 110, 110, 100, 90, 90, 90, 100, 100, 100 against the mmm rows only
  expect_equal(j$monitor$level, c(0.80, 0.95))
  expect_equal(j$monitor$weeks, c(10L, 10L))
  expect_equal(j$monitor$inside, c(0.4, 1.0))
  expect_equal(j$monitor$alert_weeks[[1]], format(fc$week[c(3, 7)]))
  expect_length(j$monitor$alert_weeks[[2]], 0)
  expect_identical(as.character(s$targets$errored), "broken")
})

test_that("each score row gets its own MLflow metric keys", {
  # E3 rows name both a channel and a point of the response curve (test_id "mult 0.2"): the key
  # holds both, so the channels do not overwrite each other; a non-finite error is left out
  fit <- fake_fit(fake_panel(), spec = mmm_spec(hier = TRUE))
  scores <- tibble::tibble(estimand = c("E3", "E3", "E3", "E4", "E1"), channel = c("tv", "social", "tv", "tv", "tv"),
                           test_id = c("mult 0.2", "mult 0.2", "mult 0.4", "T1", NA), horizon = c("2024", "2024", "2024", "test", "short13"),
                           error = c(1, 2, 3, NA, 0.5), covered = c(TRUE, FALSE, TRUE, NA, TRUE))
  m <- fit_metrics(fit, scores)
  expect_equal(m[["E3.2024.tv.mult_0.2.error"]], 1)
  expect_equal(m[["E3.2024.social.mult_0.2.error"]], 2)
  expect_equal(m[["E3.2024.tv.mult_0.4.covered"]], 1)
  expect_equal(m[["E1.short13.tv.error"]], 0.5)
  expect_false("E4.test.tv.T1.error" %in% names(m))
  expect_equal(m[["E3.2024.mae"]], 2)
  expect_equal(sum(grepl("^E3\\.2024\\..*\\.error$", names(m))), 3)
})

test_that("test_log_fit_mlflow_writes_params_metrics_and_role", {
  uri <- Sys.getenv("MLFLOW_TRACKING_URI")
  skip_if(uri == "", "MLFLOW_TRACKING_URI not set")
  panel <- fake_panel()
  prior <- tibble::tibble(channel = "tv", mean = 2, sd = 0.5)
  fit <- fake_fit(panel, spec = mmm_spec(hier = TRUE, controls = "brand_queries", roi_prior = prior))
  fit$diag <- tibble::tibble(rhat_max = 1.004, ess_bulk_min = 812, n_divergent = 0L, seconds = 12.5,
                             init = "pathfinder", n_chains_replaced = 0L, n_fits = 2L, n_fits_failed = 0L)
  fit$stack <- tibble::tibble(set = 1:2, label = c("tv 0.5/1/1", "tv 0.8/1/1"), heldout_rmse = c(0.05, 0.06),
                              weight = c(0.25, 0.75), rhat_max = c(1.002, 1.004), elpd_loo = c(-310.5, -309.1),
                              decay_tv = c(0.5, 0.8), failed = c(FALSE, FALSE))
  scores <- tibble::tibble(method = fit$method, arm = "careful", estimand = "E1", channel = c("tv", "social"),
                           test_id = NA_character_, horizon = "short13", value = c(2, 1), truth = c(1.5, 1.2),
                           error = c(0.5, -0.2), covered = c(TRUE, FALSE))
  id <- log_fit_mlflow(fit, "test M6 challenger", tracking_uri = uri, scores = scores, role = "challenger",
                       experiment = "mixfit-tests")
  expect_true(is.character(id) && nzchar(id))
  run <- httr2::request(uri) |>
    httr2::req_url_path_append("api", "2.0", "mlflow", "runs", "get") |>
    httr2::req_url_query(run_id = id) |>
    httr2::req_perform() |>
    httr2::resp_body_json(simplifyVector = TRUE)
  kv <- function(x) stats::setNames(x$value, x$key)
  params <- kv(run$run$data$params)
  metrics <- kv(run$run$data$metrics)
  tags <- kv(run$run$data$tags)
  expect_identical(run$run$info$status, "FINISHED")
  expect_identical(tags[["role"]], "challenger")
  expect_identical(tags[["method"]], fit$method)
  expect_identical(tags[["mlflow.runName"]], "test M6 challenger")
  expect_identical(params[["spec.hier"]], "TRUE")
  expect_identical(params[["spec.controls"]], "brand_queries")
  expect_identical(params[["prior.tv.mean"]], "2")
  expect_identical(params[["prior.tv.sd"]], "0.5")
  expect_identical(params[["shapes.set2"]], "tv 0.8/1/1")
  expect_identical(params[["diag.init"]], "pathfinder")
  expect_equal(metrics[["diag.rhat_max"]], 1.004)
  expect_equal(metrics[["diag.n_chains_replaced"]], 0)
  expect_equal(metrics[["set2.weight"]], 0.75)
  expect_equal(metrics[["set1.elpd_loo"]], -310.5)
  expect_false("set1.decay_tv" %in% names(metrics))
  expect_equal(metrics[["E1.short13.tv.error"]], 0.5)
  expect_equal(metrics[["E1.short13.social.covered"]], 0)
  expect_equal(metrics[["E1.short13.mae"]], 0.35)
  expect_equal(metrics[["E1.short13.coverage"]], 0.5)
})

test_that("log_fit_mlflow needs a tracking URI", {
  expect_error(log_fit_mlflow(fake_fit(fake_panel()), "x", tracking_uri = ""), "tracking URI")
})

# A stand-in for the tracking server: `answers` maps an endpoint to its response.
fake_mlflow <- function(answers) {
  function(req) {
    hit <- which(vapply(names(answers), grepl, logical(1), x = req$url, fixed = TRUE))
    if (length(hit)) answers[[hit[1]]] else httr2::response_json(200, body = list(ok = TRUE))
  }
}

test_that("an experiment is created only when the server says it has none", {
  id_with <- function(answer) httr2::with_mocked_responses(
    fake_mlflow(list("experiments/get-by-name" = answer,
                     "experiments/create" = httr2::response_json(200, body = list(experiment_id = "7")))),
    mlflow_experiment_id("http://mlflow.test", "x"))
  expect_identical(id_with(httr2::response_json(200, body = list(experiment = list(experiment_id = "3")))), "3")
  expect_identical(id_with(httr2::response_json(404, body = list(error_code = "RESOURCE_DOES_NOT_EXIST",
                                                                 message = "no such name"))), "7")
  expect_error(id_with(httr2::response_json(401, body = list(error_code = "UNAUTHENTICATED",
                                                             message = "log in first"))), "HTTP 401.*log in first")
})

test_that("an error page that is not JSON still gives the HTTP status", {
  page <- httr2::response(502, headers = "Content-Type: text/html", body = charToRaw("<html>Bad gateway</html>"))
  expect_error(httr2::with_mocked_responses(function(req) page,
                                            mlflow_call("http://mlflow.test", "runs/create", list(a = 1))),
               "HTTP 502.*Bad gateway")
})

test_that("a run that cannot be closed does not hide the error that stopped it", {
  answers <- list(
    "experiments/get-by-name" = httr2::response_json(200, body = list(experiment = list(experiment_id = "3"))),
    "runs/create" = httr2::response_json(200, body = list(run = list(info = list(run_id = "r1")))),
    "runs/log-batch" = httr2::response_json(400, body = list(message = "bad param")),
    "runs/update" = httr2::response_json(500, body = list(message = "server down")))
  expect_warning(
    expect_error(httr2::with_mocked_responses(fake_mlflow(answers),
                                              log_fit_mlflow(fake_fit(fake_panel()), "x",
                                                             tracking_uri = "http://mlflow.test")),
                 "bad param"),
    "r1.*not closed.*server down")
})
