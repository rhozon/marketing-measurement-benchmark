# Functions defined in the scripts of r/ (mc.R, _targets.R), read from their source without running
# the script: the Monte Carlo's scoring and resume, last-click ROAS and the check-in analysis.

# The functions and constants `names` of r/<file>, over `...` (what the script defines before them).
script_env <- function(file, names, ...) {
  path <- testthat::test_path("..", "..", "..", file)
  skip_if_not(file.exists(path), paste("no", file, "beside the package"))
  env <- list2env(list(...), parent = asNamespace("mixfit"))
  found <- character()
  for (e in parse(path, keep.source = FALSE)) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]])[1] %in% names) {
      eval(e, env)
      found <- c(found, as.character(e[[2]]))
    }
  }
  stopifnot(setequal(found, names))
  env
}

test_that("test_mc_truth_of_reads_each_estimand_of_a_rep", {
  root <- withr::local_tempdir()
  dir <- file.path(root, "a", "rep_003")
  dir.create(dir, recursive = TRUE)
  tr <- data.frame(estimand = c("E1", "E1", "E2", "E4", "E4", "E5", "E5"),
                   quantity = c("iroas", "iroas", "mroas", "lift_sales", "iroas", "incr_purchases", "incr_purchases"),
                   horizon = c("short13", "total", NA, NA, NA, NA, NA),
                   test_id = c(NA, NA, NA, "T2", "T2", NA, NA),
                   channel = c("tv", "tv", "tv", NA, NA, "tv", "social"), value = c(1, 2, 0.5, 900, 3, 30, 10))
  jsonlite::write_json(tr, file.path(dir, "truth.json"), digits = NA)
  yaml::write_yaml(list(tests = list(list(test_id = "T1", channel = "search_brand"),
                                     list(test_id = "T2", channel = "social"))), file.path(dir, "design.yaml"))
  mc <- script_env("mc.R", c("rep_path", "truth_of"), ROOT = root, SCENARIO = "a")
  t <- mc$truth_of(3)
  expect_equal(unique(t$rep), 3)
  at <- function(estimand, channel) t$truth[t$estimand == estimand & t$channel == channel]
  expect_equal(at("E1_short13", "tv"), 1)
  expect_equal(at("E1_total", "tv"), 2)
  expect_equal(at("E2", "tv"), 0.5)
  expect_equal(at("E4_lift", "social"), 900)            # the channel names the test
  expect_equal(at("E4_iroas", "social"), 3)
  expect_equal(at("E5_share", "tv"), 0.75)
  expect_equal(at("E5_level", "tv"), 30)
  expect_equal(nrow(t), 9)
})

test_that("test_mc_rows_of_gives_each_method_its_estimands_and_flags", {
  mc <- script_env("mc.R", "rows_of")
  est <- tibble::tibble(method = "M5", estimand = c("E1", "E2", "E4"), channel = c("tv", "tv", "social"),
                        test_id = c(NA, NA, "T2"), value = 1:3, lo = 0, hi = 9, note = NA_character_)
  ck <- list(est = est, failed = FALSE, error = NA_character_)
  m <- mc$rows_of(4, "M5", ck)
  expect_equal(m$estimand, c("E1_short13", "E1_total", "E2", "E4_iroas"))
  expect_equal(m$value, c(1, 1, 2, 3))
  expect_true(all(m$rep == 4 & !m$failed & !m$errored))
  # a fit that broke the convergence rule has estimates: failed, not errored
  ck$failed <- TRUE
  b <- mc$rows_of(4, "M5", ck)
  expect_true(all(b$failed & !b$errored))
  # a fit that errored has none
  ck$error <- "time limit"
  expect_true(all(mc$rows_of(4, "M5", ck)$errored))
  # one geo test that errored fails its own rows only
  geo <- tibble::tibble(method = "G4", estimand = "E4", channel = c("social", "tv"), test_id = c("T2", "T3"),
                        value = c(10, NA), lo = c(5, NA), hi = c(15, NA), iroas = c(2, NA), iroas_lo = c(1, NA),
                        iroas_hi = c(3, NA), note = c(NA, "error: no donors"))
  g <- mc$rows_of(0, "G4", list(est = geo, failed = FALSE))
  expect_equal(g$estimand, rep(c("E4_lift", "E4_iroas"), each = 2))
  expect_equal(g$value, c(10, NA, 2, NA))
  expect_equal(g$failed, c(FALSE, TRUE, FALSE, TRUE))
  # attribution: shares of credit; A9 in levels
  a <- tibble::tibble(method = "A1", estimand = "E5", channel = c("tv", "social"), test_id = NA_character_,
                      value = c(1, 3), lo = 0, hi = 1, note = NA_character_)
  expect_equal(mc$rows_of(0, "A1", list(est = a, failed = FALSE))$value, c(0.25, 0.75))
  expect_equal(mc$rows_of(0, "A9", list(est = a, failed = FALSE))$estimand, rep("E5_level", 2))
})

test_that("test_mc_resume_runs_only_the_methods_without_a_checkpoint", {
  root <- withr::local_tempdir()
  names <- c("rep_path", "ckpt", "save_ckpt", "methods_of", "todo_of", "METHODS_FAST", "METHODS_BAYES", "BAYES_SCENARIOS")
  mc <- script_env("mc.R", names, ROOT = root, SCENARIO = "a", BAYES_REPS = 2, GEO = TRUE, ONLY = NULL)
  expect_equal(mc$todo_of(0, mc$methods_of(0)), c(mc$METHODS_FAST, mc$METHODS_BAYES))
  expect_equal(mc$methods_of(2), mc$METHODS_FAST)       # past --bayes-reps
  mc$save_ckpt(0, "A1", list(est = 1))
  mc$save_ckpt(0, "M5", list(est = 2))
  expect_equal(mc$todo_of(0, mc$methods_of(0)), setdiff(c(mc$METHODS_FAST, mc$METHODS_BAYES), c("A1", "M5")))
  expect_equal(readRDS(mc$ckpt(0, "M5"))$est, 2)
  expect_equal(mc$todo_of(1, "A1"), "A1")               # another rep's checkpoint does not count
  # a file cut off while it was written is not a checkpoint
  file.create(paste0(mc$ckpt(1, "A1"), ".tmp"), showWarnings = FALSE)
  expect_equal(mc$todo_of(1, "A1"), "A1")
})

test_that("test_last_click_roas_counts_unattributed_conversions", {
  tg <- script_env("_targets.R", "last_click_roas")
  start <- as.Date(JOURNEY_START)
  week <- start - as.integer(format(start, "%u")) + 1 + 7 * c(-1, 0, 1)      # Mondays: one before the window
  panel <- tibble::tibble(uf = "AA", week = week, sales = c(999, 400, 600), spend_tv = c(7, 10, 10),
                          spend_social = c(7, 25, 25))
  a1 <- data.frame(method = c("A1", "A1", "A6"), arm = "observed", privacy = "raw", channel = c("tv", "social", "tv"),
                   value = c(1, 4, 99), note = "last click; 5 conversion(s) without a click")
  path <- withr::local_tempfile(fileext = ".json")
  jsonlite::write_json(a1, path)
  r <- tg$last_click_roas(path, panel)
  expect_equal(r$unattributed, 5)
  expect_equal(r$q4_sales, 1000)
  expect_equal(r$q4_spend, c(tv = 20, social = 50))
  # conversions over all of them (1 + 4 + 5) times sales over spend
  expect_equal(r$roas, c(tv = 1 / 10 * 1000 / 20, social = 4 / 10 * 1000 / 50))
  # the committed attribution file still has the note the count is read from
  file <- testthat::test_path("..", "..", "..", "..", "results", "attribution", "estimates.json")
  skip_if_not(file.exists(file), "no committed attribution estimates")
  weeks <- seq(as.Date("2024-09-30"), as.Date("2024-12-30"), by = 7)
  full <- tibble::tibble(uf = "AA", week = weeks, sales = 1)
  for (ch in ATTR_CHANNELS) full[[paste0("spend_", ch)]] <- 1
  expect_gt(tg$last_click_roas(file, full)$unattributed, 0)
})

test_that("test_checkin_analysis_divides_the_lift_by_the_spend_changed", {
  week <- seq(as.Date("2024-11-04"), by = 7, length.out = 12)
  panel <- expand.grid(week = week, uf = c("AA", "BB", "CC"), stringsAsFactors = FALSE)
  panel$spend_tv <- 1e5
  cand <- list(test_id = "V_tv", channel = "tv", ufs = "AA", controls = c("BB", "CC"), exclude_donors = character(),
               start = as.Date("2025-01-06"), end = as.Date("2025-01-20"), scale = 0, applied = FALSE)
  off <- panel$uf == "AA" & panel$week >= cand$start & panel$week <= cand$end
  panel$spend_tv[off] <- 0
  seen <- NULL
  tg <- script_env("_targets.R", "checkin_analysis", WASHOUT = 4, N_DRAWS_PLAN = 10, ESS_FLAG = 50,
                   read_panel = function(dir) panel,
                   geo_asc = function(p, t) list(value = 6e5, lo = 3e5, hi = 9e5),
                   checkin_update = function(fit, test, y, sd, ...) {
                     seen <<- list(y = y, sd = sd)
                     list(ess = 40, flag = TRUE, theta_mean = 1, theta_sd = 1, post_mean = 1.5, post_sd = 0.5,
                          gain_model = 0, plan = NULL, plan_star = NULL)
                   }, analogue_test = identity)
  run <- function() tg$checkin_analysis("world", cand, list(), list(tv = 0.7), NULL, panel, NULL, NULL, NULL, NULL)
  out <- run()
  expect_equal(out$spend_changed, 3e5)                  # three weeks of one UF at R$ 100,000
  expect_equal(out$iroas, 2)
  expect_equal(out$sd_interval, 3e5 / stats::qnorm(0.975) / 3e5)
  expect_equal(seen, list(y = 2, sd = 0.7))             # the update uses the design's null SD
  expect_true(out$ess_flag)
  panel$spend_tv[panel$uf == "AA"] <- 1e-3
  expect_error(run(), "spend too small")
})
