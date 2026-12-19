# MMM outputs on fits whose draws are made up (helper-fake-fit.R): marginal
# ROAS, curves, the sales decomposition, the experiment arms of ruling R67,
# the roi_prior checks, the plan proposal; then the slow ones: SBC, the
# affiliate exposure toy of ruling R72 and the acceptance check on world-v1.

test_that("test_mroas_na_on_zero_spend", {
  panel <- fake_panel(channels = c("tv", "social", "search_brand"), zero = "social")
  # tv has spend in the fit window but none in 2024
  panel$spend_tv[panel$week >= as.Date("2024-01-01")] <- 0
  fit <- fake_fit(panel)
  expect_false("social" %in% fit$channels)          # no spend at all: left out of the model
  expect_equal(fit$meta$dropped, "social")
  m <- mmm_mroas(fit, panel, step = 0.10)
  expect_setequal(m$channel, c("tv", "social", "search_brand"))
  for (ch in c("tv", "social")) {
    expect_true(is.na(m$value[m$channel == ch]))
    expect_equal(m$note[m$channel == ch], "spend too small")
  }
  sb <- m[m$channel == "search_brand", ]
  expect_true(is.finite(sb$value) && sb$value > 0)
  expect_true(sb$lo <= sb$value && sb$value <= sb$hi)
  expect_true(all(m$estimand == "E2"))
  i <- mmm_iroas(fit, panel, c("2024-01-01", "2024-12-30"))
  expect_true(is.na(i$value[i$channel == "social"]))
  expect_equal(i$note[i$channel == "social"], "spend too small")
  expect_false(any(is.infinite(c(m$value, m$lo, m$hi, i$value, i$lo, i$hi))))
})

test_that("test_curve_is_zero_at_zero_and_rises", {
  panel <- fake_panel()
  fit <- fake_fit(panel)
  cv <- mmm_curve(fit, panel, grid = c(0, 0.5, 1, 1.5))
  expect_named(cv, c("channel", "mult", "draw", "incr", "spend"))
  expect_true(all(cv$incr[cv$mult == 0] == 0))
  avg <- tapply(cv$incr, list(cv$channel, cv$mult), mean)
  expect_true(all(apply(avg, 1, function(v) all(diff(v) > 0))))
  # at mult 1 the curve is the 2024 sales the channel brings (iROAS x spend)
  i <- mmm_iroas(fit, panel, c("2024-01-01", "2024-12-30"))
  one <- cv[cv$mult == 1 & cv$channel == "tv", ]
  # (the curve keeps 2023 carryover in both arms and counts no tail past 2024: a few % apart)
  expect_equal(mean(one$incr) / one$spend[1], i$value[i$channel == "tv"], tolerance = 0.05)
})

test_that("test_decomp_sums_to_media_contribution", {
  panel <- fake_panel()
  fit <- fake_fit(panel, spec = mmm_spec(hier = TRUE, controls = c("brand_queries", "pmc_demand")))
  expect_false(is.null(fit$meta$med))
  dd <- mmm_decomp_draws(fit, panel)
  meta <- fit$meta
  U <- length(meta$ufs)
  T <- length(meta$weeks)
  cols <- seq_len(T) + meta$L
  # media contribution written out: predicted sales minus the sales with every channel off
  lb <- log_base_draws(fit, meta$design)
  h <- lapply(seq_along(meta$channels), function(c) curve_draws(fit, c, meta$x[[c]], cols))
  direct <- Reduce(`+`, lapply(seq_along(meta$channels), function(c) {
    h[[c]] * uf_factor(fit, c)[, rep(seq_len(U), each = T), drop = FALSE]
  }))
  b <- fit$draws[[sprintf("ctrl_coef[%d]", meta$med$p)]]
  eta <- Reduce(`+`, lapply(meta$med$channels, function(c) fit$draws[[sprintf("gamma[%d]", c)]] * h[[c]]))
  media <- meta$y_scale * (exp(lb) - exp(lb - b * eta)) + direct
  by_week <- function(m) m %*% kronecker(matrix(1, U, 1), diag(T))   # sum over UFs, by week
  total <- Reduce(`+`, dd$channels)
  expect_equal(total, by_week(media), tolerance = 1e-6)
  dec <- mmm_decomp(fit, panel)
  expect_named(dec, c("week", "channel", "mean", "lo", "hi"))
  expect_setequal(unique(dec$channel), c(meta$channels, "base"))
  expect_true(all(dec$lo <= dec$mean + 1e-9 & dec$mean <= dec$hi + 1e-9))
})

test_that("test_proposal_starts_unapproved_and_approve_records_name", {
  path <- tempfile(fileext = ".json")
  plan <- tibble::tibble(channel = c("tv", "social"), spend = c(30e6, 20e6))
  p <- plan_proposal(plan, constraints = list(total = 50e6, max_change = 0.3),
                     assumptions = list(model = "M6"), path = path)
  expect_equal(p$status, "proposed")
  expect_null(p$approved_by)
  expect_null(p$approved_at)
  on_disk <- jsonlite::read_json(path)
  expect_equal(on_disk$status, "proposed")
  expect_true(is.null(on_disk$approved_by))
  expect_true(is.null(on_disk$approved_at))
  approve_plan(path, "Rodrigo Hermont Ozon")
  done <- jsonlite::read_json(path)
  expect_equal(done$status, "approved")
  expect_equal(done$approved_by, "Rodrigo Hermont Ozon")
  expect_false(is.na(as.POSIXct(done$approved_at, format = "%Y-%m-%dT%H:%M:%S", tz = "UTC")))
  expect_equal(done$plan[[1]]$channel, "tv")
  expect_error(approve_plan(path, "someone else"), "already approved")
  expect_error(approve_plan(path, ""), "approver")
})

test_that("test_roi_prior_is_validated", {
  ok <- tibble::tibble(channel = "tv", mean = 2, sd = 1, ufs = list(c("AA", "BB")),
                       start = "2023-03-06", end = "2023-04-10")
  expect_s3_class(mmm_spec(hier = TRUE, roi_prior = ok), "mmm_spec")
  dup <- rbind(ok, ok)
  expect_error(mmm_spec(hier = TRUE, roi_prior = dup), "more than one row")
  expect_error(mmm_spec(hier = TRUE, roi_prior = ok[, c("channel", "mean", "sd", "ufs")]),
               "all of ufs, start and end")
  nul <- ok
  nul$ufs <- list(NULL)
  expect_error(mmm_spec(hier = TRUE, roi_prior = nul), "no UFs")
  nad <- ok
  nad$end <- NA_character_
  expect_error(mmm_spec(hier = TRUE, roi_prior = nad), "start and end")
  bad <- ok
  bad$sd <- 0
  expect_error(mmm_spec(hier = TRUE, roi_prior = bad), "sd")
  s0 <- ok
  s0$scale <- 0
  s0$applied <- TRUE
  expect_error(mmm_spec(hier = TRUE, roi_prior = s0), "controls")
})

# Six UFs, AA and BB treated, the others controls; spend of tv as the panel
# holds it, the test already in the data (ruling R67).
arm_panel <- function(scale) {
  panel <- fake_panel(channels = c("tv", "social"), ufs = c("AA", "BB", "CC", "DD", "EE", "FF"))
  test <- list(test_id = "TX", channel = "tv", ufs = c("AA", "BB"), controls = c("CC", "DD", "EE", "FF"),
               start = as.Date("2023-03-06"), end = as.Date("2023-04-10"), scale = scale, applied = TRUE,
               pre_mask = seq(as.Date("2022-06-06"), by = 7, length.out = 5))
  cell <- panel$uf %in% test$ufs & panel$week >= test$start & panel$week <= test$end
  panel$spend_tv[cell] <- panel$spend_tv[cell] * scale
  list(panel = panel, test = test)
}

test_that("test_arm_spend_sums_to_geo_spend_changed", {
  for (scale in c(0, 1.5)) {
    ap <- arm_panel(scale)
    spend <- data.frame(uf = ap$panel$uf, week = ap$panel$week, spend_channel = ap$panel$spend_tv)
    ufs <- sort(unique(ap$panel$uf))
    weeks <- sort(unique(ap$panel$week))
    s <- wide(ap$panel, "spend_tv", ufs, weeks)
    arms <- test_arms(s, ap$test, ufs, weeks)
    expect_equal(sum(arms$high - arms$low), geo_spend_changed(spend, ap$test), tolerance = 1e-9)
    expect_equal(arms$up, scale == 0)            # a switch-off in the data: the panel holds the lower arm
    expect_true(all(arms$high >= arms$low))
    out <- !(rep(ufs %in% ap$test$ufs, length(weeks)) &
               rep(weeks >= ap$test$start & weeks <= ap$test$end, each = length(ufs)))
    expect_equal(arms$high[out], s[out])          # outside the cells both arms are the panel
    expect_equal(arms$low[out], s[out])
  }
})

test_that("test_applied_switch_off_enters_m6_with_imputed_spend", {
  ap <- arm_panel(0)
  prior <- tibble::tibble(channel = "tv", mean = 2, sd = 1, ufs = list(ap$test$ufs), start = ap$test$start,
                          end = ap$test$end, scale = 0, applied = TRUE, controls = list(ap$test$controls),
                          pre_mask = list(ap$test$pre_mask))
  spec <- mmm_spec(hier = TRUE, controls = "brand_queries", roi_prior = prior)
  dat <- mmm_data(ap$panel, spec, fit_end = max(ap$panel$week))
  spend <- data.frame(uf = ap$panel$uf, week = ap$panel$week, spend_channel = ap$panel$spend_tv)
  c <- match("tv", dat$meta$channels)
  expect_equal(dat$stan$cell_spend[c] * dat$meta$y_scale, geo_spend_changed(spend, ap$test), tolerance = 1e-9)
  expect_equal(dat$stan$cell_up[c], 1L)
  g <- cell_gain(dat, c, 0.5, 1, 1, mediated = TRUE)
  expect_true(all(g$dh >= 0) && sum(g$dh) > 0)
  expect_equal(sort(unique(g$u)), match(ap$test$ufs, dat$meta$ufs))
})

test_that("test_cell_iroas_of_applied_switch_off_uses_higher_arm", {
  ap <- arm_panel(0)
  fit <- fake_fit(ap$panel, spec = mmm_spec(hier = TRUE, controls = "brand_queries"))
  cell <- mmm_cell_iroas(fit, ap$panel, ap$test)
  expect_true(all(is.finite(cell)) && mean(cell) > 0)
  # the same cells with the higher arm in the data and the switch-off as the
  # counterfactual: without brand queries (no base path) the two agree exactly
  on <- ap$panel
  ufs <- sort(unique(on$uf))
  weeks <- sort(unique(on$week))
  arms <- test_arms(wide(on, "spend_tv", ufs, weeks), ap$test, ufs, weeks)
  on$spend_tv <- arms$high[cbind(match(on$uf, ufs), match(on$week, weeks))]
  off_test <- ap$test
  off_test$applied <- FALSE
  fit0 <- fake_fit(ap$panel, spec = mmm_spec(hier = TRUE))
  expect_equal(mmm_cell_iroas(fit0, ap$panel, ap$test), mmm_cell_iroas(fit0, on, off_test), tolerance = 1e-9)
})

test_that("test_exposure_channel_reads_its_driver", {
  panel <- fake_panel(channels = c("tv", "affiliate"))
  panel$clicks_affiliate <- panel$spend_affiliate / 0.6 * exp(0.2 * stats::rnorm(nrow(panel)))
  panel$platform_conv_affiliate <- panel$spend_affiliate / 0.07 / 650
  panel$orders <- panel$sales / 650
  spec <- mmm_spec(hier = TRUE, exposure = c(affiliate = "clicks_affiliate"))
  dat <- mmm_data(panel, spec, fit_end = max(panel$week))
  c <- match("affiliate", dat$meta$channels)
  ufs <- dat$meta$ufs
  clicks <- wide(panel, "clicks_affiliate", ufs, dat$meta$weeks)
  expect_equal(dat$meta$x[[c]][, -seq_len(dat$meta$L)], clicks / rowMeans(clicks), tolerance = 1e-12)
  expect_equal(sum(dat$meta$xbar[c, ]) * length(dat$meta$weeks), sum(panel$spend_affiliate), tolerance = 1e-9)
  expect_equal(dat$meta$commission$affiliate$rate, 0.07, tolerance = 1e-9)
  expect_error(mmm_data(panel, mmm_spec(hier = TRUE, exposure = c(affiliate = "visits_affiliate")),
                        fit_end = max(panel$week)), "visits_affiliate")
  # a week whose platform report is missing costs its exported spend
  late <- panel
  gap <- which(late$week == max(late$week))[1]
  late$platform_conv_affiliate[gap] <- NA
  cost <- cost_wide(dat$meta, c, late, dat$meta$weeks)
  spend <- wide(late, "spend_affiliate", ufs, dat$meta$weeks)
  expect_false(anyNA(cost))
  expect_equal(cost, spend, tolerance = 1e-9)
})

test_that("test_failed_fit_gives_na_rows", {
  panel <- fake_panel()
  bad <- mmm_failed(mmm_spec(hier = TRUE), simpleError("chains did not start"), channels = panel_channels(panel))
  i <- mmm_iroas(bad, panel, c("2024-01-01", "2024-12-30"))
  expect_true(all(is.na(i$value)))
  expect_true(all(grepl("fit failed", i$note)))
  expect_true(all(is.na(mmm_mroas(bad, panel)$value)))
  expect_true(isTRUE(bad$diag$failed))
})

# ---------------------------------------------------------------- slow

test_that("test_sbc_ranks_uniform", {
  skip_if_no_cmdstan()
  skip_if_not(Sys.getenv("MIX_SLOW") == "1", "slow: set MIX_SLOW=1")
  res <- run_sbc(sbc_spec(), n_sims = 100, seed = 11)
  p <- sbc_uniformity(res)
  expect_gt(nrow(p), 2)
  expect_true(all(p$p_value > 0.01), info = paste(p$variable, signif(p$p_value, 3), collapse = "; "))
})

# Toy of ruling R72: affiliate spend is 7% of the sales of members who clicked
# through the portal, so it follows sales (here sales carry a demand shock the
# base does not see); the clicks themselves are set by the portal and drive a
# small true effect. Spend as the regressor over-credits affiliate; its
# exposure (clicks) does not.
sim_affiliate <- function(seed = 72, n_weeks = 156) {
  set.seed(seed)
  week <- seq(as.Date("2022-01-03"), by = 7, length.out = n_weeks)
  years <- as.numeric(week - week[1]) / 365.25
  shock <- as.numeric(stats::arima.sim(list(ar = 0.8), n_weeks, sd = 0.04))
  base <- 5e7 * exp(0.10 * sin(2 * pi * years) + 0.05 * cos(2 * pi * years) + shock)
  tv <- 7e5 * exp(0.5 * stats::rnorm(n_weeks)) * (stats::runif(n_weeks) > 0.2)
  clicks <- 2e5 * exp(0.4 * stats::rnorm(n_weeks)) * (stats::runif(n_weeks) > 0.2)
  hill <- function(x, kappa = 1, slope = 1) {
    xt <- x / mean(x)
    padded <- c(rep(mean(xt[1:13]), 8), xt)
    w <- 0.5^(0:8)
    w <- w / sum(w)
    a <- vapply(seq_along(xt), function(t) sum(w * padded[8 + t - 0:8]), 0)
    stats::plogis(slope * (log(a + 1e-9) - log(kappa)))
  }
  c_tv <- 6 * mean(tv) * hill(tv)
  c_aff <- 0.8e6 * hill(clicks)
  sales <- base + c_tv + c_aff + 0.005 * mean(base) * stats::rt(n_weeks, df = 5)
  attributed <- 0.25 * sales * (0.5 + 0.5 * clicks / mean(clicks))   # sales of members with a portal click
  panel <- tibble::tibble(uf = "XX", week = week, spend_tv = tv, spend_affiliate = 0.07 * attributed,
                          clicks_affiliate = clicks, platform_conv_affiliate = attributed / 650,
                          orders = sales / 650, sales = sales, promo_depth = 0)
  list(panel = panel, iroas = sum(c_aff) / sum(panel$spend_affiliate))
}

test_that("test_affiliate_exposure_does_not_over_credit", {
  skip_if_no_cmdstan()
  sim <- sim_affiliate()
  shapes <- tibble::tibble(channel = c("tv", "affiliate"), decay = 0.5, kappa = 1, slope = 1)
  fit_of <- function(spec) {
    fit_mmm(sim$panel, spec, shapes = shapes, chains = 4, warmup = 300, sampling = 500, threads = 1,
            seed = 9, fit_end = max(sim$panel$week))
  }
  window <- range(sim$panel$week)
  by_spend <- mmm_iroas(fit_of(mmm_spec()), sim$panel, window)
  by_clicks <- mmm_iroas(fit_of(mmm_spec(exposure = c(affiliate = "clicks_affiliate"))), sim$panel, window)
  s <- by_spend$value[by_spend$channel == "affiliate"]
  k <- by_clicks$value[by_clicks$channel == "affiliate"]
  expect_gt(s, 1.5 * sim$iroas)
  expect_lt(abs(k - sim$iroas), abs(s - sim$iroas))
})

test_that("test_m6_covers_search_brand_e1_and_m1_does_not", {
  skip_if_not(Sys.getenv("MIX_SLOW") == "1", "slow: set MIX_SLOW=1")
  root <- file.path(testthat::test_path(), "..", "..", "..", "..")
  est_file <- file.path(root, "results", "mmm", "estimates.json")
  skip_if_not(file.exists(est_file), "the pipeline's estimates are not written yet")
  est <- jsonlite::read_json(est_file, simplifyVector = TRUE)
  est <- est[est$estimand == "E1" & est$channel == "search_brand" & est$arm == "careful", ]
  truth <- jsonlite::read_json(file.path(root, "results", "truth", "world-v1", "E1.json"), simplifyVector = TRUE)
  tv <- truth$value[truth$quantity == "iroas" & truth$channel == "search_brand" & truth$horizon == "short13"]
  covers <- function(m) {
    r <- est[est$method == m, ]
    stopifnot(nrow(r) == 1)
    isTRUE(r$lo <= tv && tv <= r$hi)
  }
  expect_true(covers("M6"))
  expect_false(covers("M1"))
})
