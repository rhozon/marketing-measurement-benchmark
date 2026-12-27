# The app export (R/export.R). The JavaScript side (app/core.js) is
# checked against R by tests/js/parity.test.js on fixtures from r/export_app.R.

# A fit with brand queries, a prior-only affiliate and two shape sets (the
# second half of the draws with tv's slope at 2), on three UFs in two regions.
export_fit <- function(n_draws = 120) {
  panel <- affiliate_panel(channels = c("tv", "social", "affiliate"))
  fit <- fake_fit(panel, spec = mmm_spec(hier = TRUE, controls = c("brand_queries", "pmc_demand"),
                                         prior_only = "affiliate"), n_draws = n_draws)
  half <- seq_len(nrow(fit$draws)) > nrow(fit$draws) / 2
  fit$draws[["slope[1]"]][half] <- 2
  list(panel = panel, fit = fit, regions = data.frame(uf = c("AA", "BB", "CC"), region = c("N", "SE", "SE")))
}

test_that("test_export_no_hidden_columns", {
  panel <- fake_panel(channels = c("tv", "social", "search_brand"))
  panel$base_demand <- 1
  panel$competitor_promo <- 0.5
  panel$brand_memory <- 2
  panel$channel_true <- "tv"
  panel$tracked <- TRUE
  weeks <- sort(unique(panel$week))[53:104]
  s <- app_sample(panel, weeks)
  expect_false(any(APP_HIDDEN %in% names(s)))
  expect_true(all(c("uf", "week", "sales", "spend_tv", "spend_social", "spend_search_brand") %in% names(s)))
  expect_equal(nrow(s), 52 * 3)
  expect_equal(sort(unique(as.character(s$week))), format(weeks))
  # the export refuses any hidden name anywhere in what it writes
  expect_error(app_check_hidden(list(a = 1, b = list(c = data.frame(brand_memory = 1)))), "hidden")
  expect_error(app_check_hidden(list(tracked = TRUE)), "hidden")
  expect_silent(app_check_hidden(list(a = 1, b = list(c = data.frame(sales = 1)))))
  # and the committed app/data.json names none
  path <- file.path("..", "..", "..", "..", "app", "data.json")
  skip_if_not(file.exists(path), "app/data.json not built")
  expect_silent(app_check_hidden(jsonlite::read_json(path)))
})

test_that("test_export_nan_to_null", {
  path <- withr::local_tempfile(fileext = ".json")
  app_write_json(list(x = c(1.5, NA, NaN, Inf, -Inf), t = data.frame(a = c(1, NaN), b = c("u", NA)), z = NULL), path)
  txt <- paste(readLines(path, warn = FALSE), collapse = "\n")
  expect_false(app_nonfinite(txt))
  back <- jsonlite::read_json(path, simplifyVector = TRUE)
  expect_equal(back$x, c(1.5, NA, NA, NA, NA))
  expect_equal(back$t$a, c(1, NA))
  expect_null(back$z)
  # the token check sees bare values only, not words inside strings ("eps=Inf" is a label)
  expect_true(app_nonfinite('{"a":[1,NaN]}'))
  expect_true(app_nonfinite('{"a":-Inf}'))
  expect_true(app_nonfinite('{"a":[NA,2]}'))
  expect_false(app_nonfinite('{"privacy":"eps=Inf","n":"NA note"}'))
  # the committed app/data.json has no non-finite number either
  app <- file.path("..", "..", "..", "..", "app", "data.json")
  skip_if_not(file.exists(app), "app/data.json not built")
  expect_false(app_nonfinite(readLines(app, warn = FALSE)))
})

test_that("test_export_carries_no_clock", {
  # the same fits and results give the same data.json, byte for byte: no time of writing in it
  expect_false(any(grepl("Sys\\.(time|Date)|date\\(\\)", deparse(body(export_app)))))
})

test_that("test_export_kernel_reproduces_response", {
  ef <- export_fit()
  model <- app_kernel_model(ef$fit, k = c(tv = 1.1, social = 0.9, affiliate = 1), regions = ef$regions, n_draws = 100)
  K <- response_kernel(thin_fit(ef$fit, 100))
  expect_equal(length(model$sets), 2)
  expect_equal(model$all, c("tv", "social", "affiliate"))
  for (mult in list(c(tv = 1, social = 1, affiliate = 1), c(tv = 0.7, social = 1.3, affiliate = 1.2),
                    c(tv = 0, social = 2, affiliate = 0.5))) {
    v <- app_kernel_value(model, mult)
    expect_equal(v$total, kernel_value(K, mult), tolerance = 1e-12)
    expect_equal(rowSums(v$region), v$total, tolerance = 1e-12)
  }
  # the regional split: UF AA is region N, the others SE; the prior-only term
  # follows affiliate's reference cost by region
  v <- app_kernel_value(model, c(tv = 1, social = 1, affiliate = 1.5))
  expect_equal(colnames(v$region), APP_REGIONS)
  expect_true(all(v$region[, c("NE", "CO", "S")] == 0))
  aa <- model$med
  expect_equal(length(aa$b), 100)
  share <- model$po_region_share$affiliate
  expect_equal(sum(share), 1, tolerance = 1e-12)
  w <- rowSums(ef$fit$meta$prior_only$ref_wide$affiliate)
  expect_equal(share[1], w[1] / sum(w), tolerance = 1e-12)
})

test_that("test_loglog_response_counts_against_no_media", {
  panel <- fake_panel(channels = c("tv", "social", "search_brand"), n_weeks = 157)
  fit <- fit_loglog(panel, fit_end = max(panel$week))
  weekly <- app_reference_weekly(NULL, panel, fit$channels, fit_end = max(panel$week))
  expect_equal(dim(weekly), c(52L, 3L))
  model <- app_loglog_model(fit, weekly, k = c(tv = 1, social = 1, search_brand = 1), n_draws = 50, seed = 7,
                            region_share = c(N = 0.1, NE = 0.2, CO = 0.1, SE = 0.4, S = 0.2))
  expect_equal(dim(model$beta), c(50L, 3L))
  zero <- c(tv = 0, social = 0, search_brand = 0)
  expect_equal(loglog_response(model, zero), rep(0, 50))
  # the coefficient draws centre on the lm estimate (4 standard errors of a 50-draw mean)
  b <- stats::coef(fit$lm)[paste0("log_spend_", fit$channels)]
  se <- sqrt(diag(stats::vcov(fit$lm)))[names(b)]
  expect_true(all(abs(colMeans(model$beta) - b) < 4 * se / sqrt(50)))
  # by hand for one draw
  m <- c(tv = 1.2, social = 0.8, search_brand = 1)
  base <- exp(model$base_x %*% model$base_coef[3, ])
  media <- as.vector(log1p(sweep(weekly, 2, m[colnames(weekly)], `*`)) %*% model$beta[3, ])
  expect_equal(loglog_response(model, m)[3], sum(base * expm1(media)), tolerance = 1e-12)
  # analytic gradient against central differences
  g <- colMeans(loglog_grad(model, m))
  num <- vapply(names(m), function(ch) {
    e <- replace(m * 0, ch, 1e-5)
    (mean(loglog_response(model, m + e)) - mean(loglog_response(model, m - e))) / 2e-5
  }, numeric(1))
  expect_equal(unname(g), unname(num), tolerance = 1e-5)
  # same seed, same draws
  again <- app_loglog_model(fit, weekly, k = c(tv = 1, social = 1, search_brand = 1), n_draws = 50, seed = 7,
                            region_share = c(N = 0.1, NE = 0.2, CO = 0.1, SE = 0.4, S = 0.2))
  expect_identical(again$beta, model$beta)
})

test_that("test_export_reference_weekly_restores_test_cells", {
  ef <- export_fit()
  T <- length(ef$fit$meta$weeks)
  cols <- (T - 51L):T + ef$fit$meta$L
  moved <- ef$fit
  moved$meta$ref_x <- moved$meta$x
  moved$meta$ref_x[[1]][1, cols] <- 2 * moved$meta$ref_x[[1]][1, cols]
  w <- app_reference_weekly(moved, ef$panel, c("tv", "social", "affiliate"))
  expect_equal(unname(colSums(w)[c("tv", "social")]), unname(reference_spend(moved)[c("tv", "social")]),
               tolerance = 1e-12)
  ref_weeks <- ef$fit$meta$weeks[(T - 51L):T]
  aff <- national_panel(ef$panel[ef$panel$week %in% ref_weeks, ])$spend_affiliate
  expect_equal(unname(w[, "affiliate"]), aff, tolerance = 1e-12)
})

test_that("test_export_tiles_cover_the_27_ufs", {
  regions <- utils::read.csv(file.path("..", "..", "..", "..", "public", "pop_uf.csv"), stringsAsFactors = FALSE)
  t <- app_tiles(regions)
  expect_equal(sort(t$uf), sort(regions$uf))
  expect_false(anyDuplicated(paste(t$col, t$row)) > 0)
  expect_equal(t$region, regions$region[match(t$uf, regions$uf)])
  expect_true(all(t$region %in% APP_REGIONS))
})

test_that("test_export_k_names_match_the_budget_results", {
  path <- file.path("..", "..", "..", "..", "results", "budget", "metrics.json")
  app <- file.path("..", "..", "..", "..", "app", "data.json")
  skip_if_not(file.exists(path) && file.exists(app), "results or app/data.json absent")
  m <- jsonlite::read_json(path, simplifyVector = TRUE)
  d <- jsonlite::read_json(app, simplifyVector = TRUE)
  for (nm in c("M5", "M6")) {
    k <- unlist(d$models[[nm]]$k)
    ref <- unlist(m[[paste0("k_", nm)]])
    expect_equal(names(k), names(ref))
    expect_equal(k, ref, tolerance = 1e-9)
  }
  expect_equal(names(unlist(d$models$M1$k)), d$channels)
})

# The page shows only the methods of the case's page set (the spec's decision 7); the
# rest stay in the repo.
PAGE_METHODS <- c("A1", "A6", "A7", "A9", "G1", "G3", "G4", "M1", "M4", "M5", "M6", paste0("O", 1:5))

# Every value stored under a name in `keys`, anywhere in a parsed JSON list.
json_values_named <- function(x, keys) {
  out <- character(0)
  if (is.list(x)) {
    for (nm in intersect(names(x), keys)) out <- c(out, as.character(unlist(x[[nm]])))
    for (e in x) out <- c(out, json_values_named(e, keys))
  }
  out
}

# Every string (values and names) anywhere in a parsed JSON list.
json_strings <- function(x) {
  out <- names(x)
  if (is.list(x)) for (e in x) out <- c(out, json_strings(e))
  else if (is.character(x)) out <- c(out, x)
  out
}

INTERNAL_LABELS <- "ruling|\\bR\\d{2,3}\\b|Task \\d|Tasks \\d|Review Focus|carries|ledger|controller"

test_that("test_export_page_methods_only", {
  app <- file.path("..", "..", "..", "..", "app", "data.json")
  skip_if_not(file.exists(app), "app/data.json not built")
  d <- jsonlite::read_json(app)
  m <- unique(json_values_named(d, c("method", "methods")))
  expect_true(length(m) > 0)
  expect_equal(setdiff(m, PAGE_METHODS), character(0))
  # the tabs read their method lists from data.json
  expect_equal(unlist(d$channel_view$methods), c("M1", "M4", "M5", "M6"))
  expect_equal(unlist(d$geo$methods), c("G1", "G3", "G4"))
})

test_that("test_export_no_internal_labels", {
  # the export refuses a string carrying our process labels, in values or names
  expect_error(app_check_labels(list(a = "fine", b = list(note = "as ruling R73 says"))), "internal label")
  expect_error(app_check_labels(list(Task_note = list(`Task 9` = 1))), "internal label")
  expect_silent(app_check_labels(list(a = "R$ 1,5 mi", uf = c("RR", "RO", "RS"), week = "2024-01-08")))
  app <- file.path("..", "..", "..", "..", "app", "data.json")
  skip_if_not(file.exists(app), "app/data.json not built")
  s <- unique(json_strings(jsonlite::read_json(app)))
  hits <- s[grepl(INTERNAL_LABELS, s, perl = TRUE, ignore.case = TRUE)]
  expect_equal(hits, character(0))
})
