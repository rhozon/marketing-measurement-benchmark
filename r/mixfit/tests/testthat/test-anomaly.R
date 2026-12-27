# Synthetic UF-week panel with the defects of spec 6.1: tracking broken in two
# UFs for three weeks (platform conversions fall, ERP orders do not), a bot-like
# spike in visits and a level shift in one UF.
make_panel <- function(seed = 5, n_week = 157, ufs = c("SP", "RJ", "BA", "RS", "PE", "GO")) {
  set.seed(seed)
  week <- as.Date("2022-01-03") + 7 * (seq_len(n_week) - 1)
  rows <- lapply(ufs, function(u) {
    t <- seq_len(n_week)
    level <- 400 * (1 + 0.1 * match(u, ufs))
    season <- 1 + 0.25 * sin(2 * pi * t / 52)
    orders <- rpois(n_week, level * season)
    sales <- orders * 700 * exp(rnorm(n_week, 0, 0.02))
    visits <- rpois(n_week, orders * 50)
    conv_a <- rbinom(n_week, orders, 0.5)
    conv_b <- rbinom(n_week, orders, 0.2)
    data.frame(uf = u, week = week, orders = orders, sales = sales, visits = visits,
               platform_conv_search = conv_a, platform_conv_social = conv_b)
  })
  do.call(rbind, rows)
}

break_tracking <- function(panel, ufs, from, n = 3) {
  for (u in ufs) {
    i <- which(panel$uf == u)[from + 0:(n - 1)]
    panel$platform_conv_search[i] <- rbinom(n, panel$platform_conv_search[i], 0.05)
    panel$platform_conv_social[i] <- rbinom(n, panel$platform_conv_social[i], 0.05)
  }
  panel
}

test_that("detects tracking break", {
  skip_if_not_installed("changepoint")
  panel <- break_tracking(make_panel(), c("RJ", "PE"), from = 70)
  truth <- expand.grid(uf = c("RJ", "PE"), week = as.Date("2022-01-03") + 7 * (69 + 0:2),
                       stringsAsFactors = FALSE)
  found <- detect_anomalies(panel)
  expect_named(found, c("uf", "week", "series", "kind", "score"))
  expect_true(all(found$kind %in% c("stl_resid", "changepoint", "reconcile")))
  rec <- found[found$kind == "reconcile", ]
  # reconciliation flags exactly the six broken UF-weeks and nothing else
  expect_equal(nrow(rec), 6)
  expect_setequal(paste(rec$uf, rec$week), paste(truth$uf, truth$week))
  expect_true(all(rec$score > 0.8))
  # the changepoint on the platform series finds the start of the break in both UFs
  cp <- found[found$kind == "changepoint" & found$series == "platform_conv_search", ]
  for (u in c("RJ", "PE")) {
    w <- cp$week[cp$uf == u]
    expect_true(any(abs(as.numeric(w - as.Date("2022-01-03") - 7 * 69)) <= 7), info = u)
  }
  # the ERP series of the same UFs shows nothing at the break
  erp <- found[found$series == "orders" & found$uf %in% c("RJ", "PE") &
                 found$week %in% truth$week & found$kind != "changepoint", ]
  expect_equal(nrow(erp), 0)
})

test_that("reconciles on platform_conv_total when the mart gives it", {
  skip_if_not_installed("changepoint")
  panel <- break_tracking(make_panel(), "BA", from = 100)
  panel$platform_conv_total <- panel$platform_conv_search + panel$platform_conv_social
  panel$platform_conv_search <- panel$platform_conv_social <- NULL
  rec <- detect_anomalies(panel, series = "orders")
  rec <- rec[rec$kind == "reconcile", ]
  expect_equal(rec$uf, rep("BA", 3))
  expect_equal(rec$week, as.Date("2022-01-03") + 7 * (99 + 0:2))
})

test_that("the marts file written by Python opens in R and the break shows in it", {
  skip_if(Sys.getenv("MIX_DUCKDB") == "", "MIX_DUCKDB not set")
  skip_if_not_installed("duckdb")
  con <- DBI::dbConnect(duckdb::duckdb(), Sys.getenv("MIX_DUCKDB"), read_only = TRUE)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  mart <- DBI::dbGetQuery(con, "select * from marts.mmm_geo_week")
  mart$week <- as.Date(mart$week)
  found <- detect_anomalies(mart, series = "orders")
  flagged <- mart[mart$tracking_flag, c("uf", "week")]
  rec <- found[found$kind == "reconcile", ]
  expect_setequal(paste(rec$uf, rec$week), paste(flagged$uf, flagged$week))
})

test_that("a clean panel has no reconcile flags and few other detections", {
  skip_if_not_installed("changepoint")
  found <- detect_anomalies(make_panel())
  expect_equal(sum(found$kind == "reconcile"), 0)
  expect_lt(sum(found$kind == "stl_resid"), 3)
})

test_that("a spike is a robust STL outlier", {
  skip_if_not_installed("changepoint")
  panel <- make_panel()
  i <- which(panel$uf == "BA")[40]
  panel$visits[i] <- panel$visits[i] * 6
  found <- detect_anomalies(panel, series = "visits")
  hit <- found[found$kind == "stl_resid" & found$uf == "BA", ]
  expect_true(panel$week[i] %in% hit$week)
  expect_true(hit$score[hit$week == panel$week[i]] > 0)
})

test_that("short panels fall back to a 13-week period and never fail", {
  panel <- make_panel(n_week = 60)
  found <- detect_anomalies(panel[panel$uf == "SP", ])
  expect_s3_class(found, "tbl_df")
})

test_that("a warning of the changepoint package reaches the caller", {
  skip_if_not_installed("changepoint")
  x <- c(rep(0, 30), rep(5, 30)) + rep(c(-0.1, 0.1, 0, 0.05), 15)
  expect_silent(cp <- changepoints(x, 3))
  expect_true(31 %in% cp$start)
  expect_warning(changepoints(x, 1), "segment length")        # segments of 1 week are raised to 2
})
