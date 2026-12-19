geo_toy_panel <- function() {
  weeks <- seq(as.Date("2024-01-01"), by = 7, length.out = 30)
  ufs <- c("AA", "BB", "CC", "DD", "RS")
  tibble::tibble(uf = rep(ufs, each = length(weeks)), week = rep(weeks, length(ufs)),
                 sales = 100 + seq_along(ufs)[rep(seq_along(ufs), each = length(weeks))])
}

test_that("test_excluded_uf_is_not_a_donor", {
  test <- list(test_id = "t", channel = "social", ufs = c("AA", "BB"), start = "2024-06-03",
               end = "2024-07-08", scale = 0, exclude_donors = "RS")
  g <- geo_series(geo_toy_panel(), test)
  expect_setequal(unique(g$long$geo), c("treated", "CC", "DD"))
  test$exclude_donors <- NULL
  expect_setequal(unique(geo_series(geo_toy_panel(), test)$long$geo), c("treated", "CC", "DD", "RS"))
  test$exclude_donors <- "AA"
  expect_error(geo_series(geo_toy_panel(), test), "excluded")
})

# 12 UFs, 60 weeks from 2023-01-02, sizes 500 to 2,000 a week in a seeded order, one shared
# season and 0.4% independent noise. The test switches a channel off in U01 to U03 for the last
# 8 weeks and takes `lift` R$ in all from their sales in those weeks, in equal parts, so E4 (the
# higher-spend arm minus the lower-spend arm) is `lift`. With scale > 1 the treated UFs are the
# higher-spend arm and gain `lift`. lift = 0 is a world with no effect.
geo_lift_toy <- function(lift = 1000, seed = 31, scale = 0, noise = 0.004) {
  with_seed(seed, {
    ufs <- sprintf("U%02d", 1:12)
    weeks <- seq(as.Date("2023-01-02"), by = 7, length.out = 60)
    t <- seq_along(weeks)
    season <- 1 + 0.15 * sin(2 * pi * t / 52) + 0.05 * cos(2 * pi * t / 13)
    size <- sample(seq(500, 2000, length.out = length(ufs)))
    sales <- unlist(lapply(size, function(s) s * season * (1 + noise * stats::rnorm(length(t)))))
    p <- tibble::tibble(uf = rep(ufs, each = length(t)), week = rep(weeks, length(ufs)), sales = sales)
    cell <- p$uf %in% ufs[1:3] & p$week >= weeks[53]
    p$sales[cell] <- p$sales[cell] + (if (scale > 1) 1 else -1) * lift / sum(cell)
    list(panel = p, test = list(test_id = "toy", channel = "tv", ufs = ufs[1:3], start = weeks[53],
                                end = weeks[60], scale = scale, exclude_donors = character()))
  })
}

geo_estimators <- function() {
  list(G1 = geo_did, G2 = geo_tbr, G3 = geo_sc, G4 = geo_asc, G5 = geo_sdid, G6 = geo_causalimpact)
}

test_that("test_each_estimator_recovers_an_additive_lift_of_1000", {
  toy <- geo_lift_toy(1000)
  estimators <- geo_estimators()
  for (m in names(estimators)) {
    est <- estimators[[m]](toy$panel, toy$test)
    expect_s3_class(est, "tbl_df")
    expect_named(est, c("method", "estimand", "channel", "test_id", "value", "lo", "hi", "note"))
    expect_identical(est$method, m)
    expect_identical(est$estimand, "E4")
    expect_lt(abs(est$value / 1000 - 1), 0.15, label = paste(m, "relative error"))
    expect_true(is.finite(est$lo) && is.finite(est$hi) && est$lo <= est$value && est$value <= est$hi,
                label = paste(m, "interval"))
  }
})

test_that("test_asc_does_not_depend_on_collation", {
  # augsynth orders outcome rows with the session's collation and treatment flags with C's;
  # the toy's donors (U01...) sort before "treated" in C and after it in most other locales
  toy <- geo_lift_toy(1000)
  in_c <- geo_asc(toy$panel, toy$test)$value
  old <- Sys.getlocale("LC_COLLATE")
  on.exit(Sys.setlocale("LC_COLLATE", old), add = TRUE)
  other <- c("English_United States.utf8", "Portuguese_Brazil.utf8", "en_US.UTF-8", "pt_BR.UTF-8")
  found <- FALSE
  for (loc in other) {
    if (nzchar(suppressWarnings(Sys.setlocale("LC_COLLATE", loc))) && sort(c("U01", "treated"))[1] == "treated") {
      found <- TRUE
      break
    }
  }
  skip_if_not(found, "no locale that sorts lower case before upper case")
  expect_equal(geo_asc(toy$panel, toy$test)$value, in_c, tolerance = 1e-6)
})

test_that("test_lift_sign_follows_E4_for_a_spend_increase", {
  # T2-like: +50% spend, the treated UFs are the higher-spend arm and gain the lift
  toy <- geo_lift_toy(1000, scale = 1.5)
  for (m in c("G1", "G2")) {
    expect_lt(abs(geo_estimators()[[m]](toy$panel, toy$test)$value / 1000 - 1), 0.15, label = m)
  }
})

test_that("test_stochastic_estimators_are_seeded", {
  toy <- geo_lift_toy(1000)
  expect_identical(geo_sdid(toy$panel, toy$test), geo_sdid(toy$panel, toy$test))
  expect_identical(geo_causalimpact(toy$panel, toy$test), geo_causalimpact(toy$panel, toy$test))
})

test_that("test_conformal_covers_on_null", {
  covers <- vapply(1:10, function(s) {
    toy <- geo_lift_toy(0, seed = 100 + s)
    ci <- geo_conformal(toy$panel, toy$test)
    expect_length(ci, 2)
    expect_true(all(is.finite(ci)) && ci[1] < ci[2])
    ci[1] <= 0 && 0 <= ci[2]
  }, logical(1))
  expect_gte(sum(covers), 9)
  # with the lift, the interval holds 1,000 and leaves out 0
  toy <- geo_lift_toy(1000)
  ci <- geo_conformal(toy$panel, toy$test)
  expect_true(ci[1] <= 1000 && 1000 <= ci[2])
  expect_gt(ci[1], 0)
  # the smallest permutation p-value is 1 / weeks: fewer than 20 weeks cannot reject at 5%
  short <- toy$panel[toy$panel$week >= as.Date("2023-10-16"), ]   # 19 weeks, 11 before the test
  expect_error(geo_conformal(short, toy$test), "at least 20 weeks")
})

# 12 UFs on a 3 x 4 grid (rook adjacency), U06 and U07 treated: tv off for the last 8 weeks takes
# 5% of their sales, and the spillover takes 2% from each of their six neighbours (U02, U03, U05,
# U08, U10, U11), which the design buffers. U01, U04, U09 and U12 are the clean controls.
spill_toy <- function(seed = 7) {
  toy <- geo_lift_toy(0, seed = seed)
  p <- toy$panel
  post <- p$week >= toy$test$start
  base <- p$sales
  p$sales[post & p$uf %in% c("U06", "U07")] <- 0.95 * base[post & p$uf %in% c("U06", "U07")]
  nb <- c("U02", "U03", "U05", "U08", "U10", "U11")
  p$sales[post & p$uf %in% nb] <- 0.98 * base[post & p$uf %in% nb]
  test <- list(test_id = "spill", channel = "tv", ufs = c("U06", "U07"), start = toy$test$start,
               end = toy$test$end, scale = 0, exclude = character(), buffer = nb, exclude_donors = nb,
               controls = c("U01", "U04", "U09", "U12"))
  # E4 counts the treated UFs only: their sales lost to the switch-off
  list(panel = p, test = test, truth = sum((base - p$sales)[p$uf %in% test$ufs]))
}

test_that("test_spillover_biases_neighbor_control_down", {
  toy <- spill_toy()
  open <- geo_unbuffered(toy$test)
  expect_setequal(open$controls, c("U01", "U04", "U09", "U12", toy$test$buffer))
  expect_length(unlist(open$exclude_donors), 0)
  expect_setequal(unique(geo_series(toy$panel, open)$long$geo), c("treated", open$controls))
  for (f in list(geo_did, geo_tbr)) {
    with_buffer <- f(toy$panel, toy$test)$value
    without <- f(toy$panel, open)$value
    expect_lt(abs(with_buffer / toy$truth - 1), 0.15)
    # neighbours in the controls lose sales too, so the counterfactual and the lift come out low
    expect_lt(without, 0.9 * toy$truth)
    expect_lt(without, with_buffer)
  }
})

test_that("test_unbuffered_keeps_exclusions_out", {
  test <- list(test_id = "t", ufs = "AA", buffer = c("BB", "CC"), exclude = "RS",
               exclude_donors = c("BB", "CC", "RS"), controls = "DD")
  open <- geo_unbuffered(test)
  expect_identical(unlist(open$exclude_donors), "RS")
  expect_setequal(open$controls, c("BB", "CC", "DD"))
  expect_length(open$buffer, 0)
})

test_that("test_space_placebo_pvalue", {
  toy <- geo_lift_toy(1000)
  toy$test$exclude_donors <- "U12"
  for (m in c("G1", "G2")) {
    p <- geo_placebo(toy$panel, toy$test, m)
    # every control is a placebo once; treated and excluded UFs never are
    expect_setequal(attr(p, "units"), sprintf("U%02d", 4:11))
    expect_identical(attr(p, "n_placebo"), 8L)
    # the lift is far larger than any placebo gap: the smallest p-value the 8 placebos allow
    expect_equal(as.numeric(p), 1 / 9)
  }
  expect_error(geo_placebo(toy$panel, toy$test, "G9"), "unknown")
})

test_that("test_iroas_na_when_spend_changed_too_small", {
  est <- tibble::tibble(method = c("G1", "G1", "G1"), estimand = "E4", channel = "tv", test_id = c("a", "b", "c"),
                        value = c(5000, 5000, 5000), lo = c(1000, 1000, 1000), hi = c(9000, 9000, 9000),
                        note = c("x", NA, "x"))
  out <- geo_with_iroas(est, spend_changed = c(2000, 999, 0))
  expect_equal(out$iroas, c(2.5, NA, NA))
  expect_equal(out$iroas_lo, c(0.5, NA, NA))
  expect_equal(out$iroas_hi, c(4.5, NA, NA))
  expect_false(any(is.infinite(c(out$iroas, out$iroas_lo, out$iroas_hi))))
  expect_identical(out$note, c("x", "spend too small", "x; spend too small"))
})
