# MLflow tracking from R (spec 6.4): each MMM fit is logged as an MLflow run through the
# tracking server's REST API (version 2.0 endpoints) with httr2, no MLflow client in R.

#' Log a fit to MLflow; returns the run id.
#'
#' The run goes to experiment `experiment` (created when the server has none of that name)
#' with the name `run_name` and the tags `role` ("champion" or "challenger"), `method` and
#' `fit_type`. Params: the spec (hier, controls, max_lag, exposure, prior_only), the iROAS
#' priors of `roi_prior` by channel (mean, sd and the experiment's test_id, cells and scale when
#' given), the default iROAS prior of mmm.stan, the shape label of each stacked set and the
#' text diagnostics (such as `init`). Metrics: the numeric diagnostics of `fit$diag` (diag.*),
#' each stacked set's diagnostics, weight and leave one week out elpd (set<k>.*, with the elpd
#' SE when the fit keeps its loo objects) and, given `scores` (rows of score_estimates for this
#' fit), each estimate's error and coverage against the truth and their mean by estimand and
#' horizon (<estimand>.<horizon>.<channel>.<test>.error and .covered, with the channel or the
#' test left out when the row has none, <estimand>.<horizon>.mae and .coverage). Non-finite
#' values are left out. The run ends FINISHED, or FAILED if a call
#' fails after it was created; a run that cannot be closed gives a warning, so the first error stands.
log_fit_mlflow <- function(fit, run_name, tracking_uri = Sys.getenv("MLFLOW_TRACKING_URI"), scores = NULL,
                           role = c("challenger", "champion"), experiment = "case31-mmm") {
  role <- match.arg(role)
  if (!nzchar(tracking_uri)) stop("no MLflow tracking URI: set MLFLOW_TRACKING_URI or pass tracking_uri")
  exp_id <- mlflow_experiment_id(tracking_uri, experiment)
  tags <- mlflow_pairs(c(role = role, method = as.character(fit$method), fit_type = as.character(fit$type)))
  run <- mlflow_call(tracking_uri, "runs/create", list(experiment_id = exp_id, run_name = run_name,
                                                       start_time = mlflow_now(), tags = tags))
  run_id <- run$run$info$run_id
  status <- "FAILED"
  on.exit(tryCatch(
    mlflow_call(tracking_uri, "runs/update", list(run_id = run_id, status = status, end_time = mlflow_now())),
    error = function(e) warning("MLflow run ", run_id, " was not closed: ", conditionMessage(e), call. = FALSE)))
  params <- mlflow_pairs(fit_params(fit))
  metrics <- fit_metrics(fit, scores)
  now <- mlflow_now()
  metrics <- lapply(names(metrics), function(k) list(key = k, value = metrics[[k]], timestamp = now, step = 0))
  # log-batch takes at most 100 params and 1000 metrics per request
  chunks <- function(x, n) split(x, ceiling(seq_along(x) / n))
  for (p in chunks(params, 100)) mlflow_call(tracking_uri, "runs/log-batch", list(run_id = run_id, params = unname(p)))
  for (m in chunks(metrics, 1000)) mlflow_call(tracking_uri, "runs/log-batch", list(run_id = run_id, metrics = unname(m)))
  status <- "FINISHED"
  run_id
}

# Params of a fit, a named character vector.
fit_params <- function(fit) {
  p <- character()
  s <- fit$spec
  if (inherits(s, "mmm_spec")) {
    p[["spec.hier"]] <- as.character(s$hier)
    p[["spec.controls"]] <- paste(s$controls, collapse = ",")
    p[["spec.max_lag"]] <- as.character(s$max_lag)
    p[["spec.exposure"]] <- paste(names(s$exposure), s$exposure, sep = "=", collapse = ",")
    p[["spec.prior_only"]] <- paste(s$prior_only, collapse = ",")
    p[["prior.iroas_default"]] <- "lognormal(0, 1)"
    pr <- s$roi_prior
    for (i in seq_len(if (is.null(pr)) 0 else nrow(pr))) {
      key <- paste0("prior.", pr$channel[i], ".")
      p[[paste0(key, "mean")]] <- as.character(pr$mean[i])
      p[[paste0(key, "sd")]] <- as.character(pr$sd[i])
      for (v in intersect(c("test_id", "start", "end", "scale"), names(pr))) {
        p[[paste0(key, v)]] <- as.character(pr[[v]][i])
      }
      if ("ufs" %in% names(pr)) p[[paste0(key, "ufs")]] <- paste(unlist(pr$ufs[[i]]), collapse = " ")
    }
  }
  if (length(fit$channels)) p[["channels"]] <- paste(fit$channels, collapse = ",")
  st <- fit$stack
  for (k in seq_len(if (is.null(st$label)) 0 else nrow(st))) p[[paste0("shapes.set", st$set[k])]] <- st$label[k]
  d <- fit$diag
  for (v in names(d)[vapply(d, is.character, logical(1))]) p[[paste0("diag.", v)]] <- d[[v]][1]
  p[!is.na(p)]
}

# Metrics of a fit, a named numeric vector of finite values.
fit_metrics <- function(fit, scores = NULL) {
  m <- numeric()
  num <- function(x) vapply(x, function(v) is.numeric(v) || is.logical(v), logical(1))
  d <- fit$diag
  for (v in names(d)[num(d)]) m[[paste0("diag.", v)]] <- as.numeric(d[[v]][1])
  st <- fit$stack
  if (!is.null(st) && nrow(st)) {
    cols <- names(st)[num(st) & !grepl("^(set|decay_|kappa_|slope_)", names(st))]
    for (k in seq_len(nrow(st))) {
      for (v in cols) m[[sprintf("set%d.%s", st$set[k], v)]] <- as.numeric(st[[v]][k])
      lo <- fit$loos[[k]]
      if (!is.null(lo)) m[[sprintf("set%d.elpd_loo_se", st$set[k])]] <- lo$estimates["elpd_loo", "SE"]
    }
  }
  if (!is.null(scores) && nrow(scores)) {
    s <- as.data.frame(scores)
    # channel and test both when a row names both (E3 names a channel and a point of its curve)
    key <- mlflow_key(apply(s[c("estimand", "horizon", "channel", "test_id")], 1, function(r) {
      paste(r[!is.na(r)], collapse = ".")
    }))
    if (anyDuplicated(key)) stop("score rows with the same estimand, horizon, channel and test: ", key[duplicated(key)][1])
    for (i in seq_len(nrow(s))) {
      m[[paste0(key[i], ".error")]] <- s$error[i]
      m[[paste0(key[i], ".covered")]] <- as.numeric(s$covered[i])
    }
    for (g in split(s, list(s$estimand, s$horizon), drop = TRUE)) {
      base <- mlflow_key(paste(g$estimand[1], g$horizon[1], sep = "."))
      m[[paste0(base, ".mae")]] <- mean(abs(g$error), na.rm = TRUE)
      m[[paste0(base, ".coverage")]] <- mean(g$covered, na.rm = TRUE)
    }
  }
  m[is.finite(m)]
}

# MLflow keys hold letters, digits, underscores, dashes, periods, spaces and slashes; spaces
# become underscores here.
mlflow_key <- function(x) gsub("[^A-Za-z0-9_./-]", "_", x)

mlflow_pairs <- function(x) unname(Map(function(k, v) list(key = k, value = v), names(x), unname(x)))

mlflow_now <- function() round(as.numeric(Sys.time()) * 1000)

# Stop on an HTTP error with the server's message: the JSON's `message`, or the start of a body
# that is not JSON (a proxy's error page).
mlflow_check <- function(resp, endpoint) {
  if (httr2::resp_status(resp) < 400) return(invisible(resp))
  text <- if (length(resp$body)) httr2::resp_body_string(resp) else ""
  msg <- tryCatch(jsonlite::fromJSON(text, simplifyVector = FALSE)$message, error = function(e) NULL)
  stop(sprintf("MLflow %s failed (HTTP %d): %s", endpoint, httr2::resp_status(resp),
               if (is.null(msg)) substr(text, 1, 200) else msg), call. = FALSE)
}

# One POST to the REST API with a JSON body.
mlflow_call <- function(uri, endpoint, body) {
  resp <- httr2::request(uri) |>
    httr2::req_url_path_append("api", "2.0", "mlflow", strsplit(endpoint, "/")[[1]]) |>
    httr2::req_body_json(body, auto_unbox = TRUE) |>
    httr2::req_error(is_error = function(resp) FALSE) |>
    httr2::req_perform()
  mlflow_check(resp, endpoint)
  if (length(resp$body)) httr2::resp_body_json(resp) else list()
}

# Id of the experiment called `name`, created when the server says it has none (HTTP 404); any
# other error stops.
mlflow_experiment_id <- function(uri, name) {
  req <- httr2::request(uri) |>
    httr2::req_url_path_append("api", "2.0", "mlflow", "experiments", "get-by-name") |>
    httr2::req_url_query(experiment_name = name) |>
    httr2::req_error(is_error = function(resp) FALSE)
  resp <- httr2::req_perform(req)
  if (httr2::resp_status(resp) == 404) {
    return(mlflow_call(uri, "experiments/create", list(name = name))$experiment_id)
  }
  mlflow_check(resp, "experiments/get-by-name")
  httr2::resp_body_json(resp)$experiment$experiment_id
}
