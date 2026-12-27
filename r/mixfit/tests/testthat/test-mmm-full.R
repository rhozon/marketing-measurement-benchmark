# MMM outputs on fits whose draws are made up (helper-fake-fit.R): marginal
# ROAS, curves, the sales decomposition, the experiment arms already in the
# panel, the roi_prior checks, the plan proposal, the prior-only affiliate
# and the floor on cell iROAS; then the slow ones: SBC, Robyn's seed
# and the acceptance check on world-v1.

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
# holds it, the test already in the data.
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

# ---------------------------------------------------------------- prior-only affiliate

PO_NOTE <- "prior only: exposure follows demand, not identified"
po_spec <- function(...) mmm_spec(hier = TRUE, controls = c("brand_queries", "pmc_demand"), prior_only = "affiliate", ...)

test_that("test_prior_only_channel_leaves_the_likelihood", {
  panel <- affiliate_panel()
  dat <- mmm_data(panel, po_spec(), fit_end = max(panel$week))
  expect_equal(dat$meta$channels, c("tv", "social"))
  expect_equal(dat$stan$C, 2L)
  expect_equal(dat$meta$channels[dat$meta$med$channels], c("tv", "social"))   # nor in brand queries' equation
  po <- dat$meta$prior_only
  expect_equal(po$channels, "affiliate")
  expect_equal(po$note, PO_NOTE)
  # its reference cost is the commission rate times attributed sales (cost_wide), not the exported spend
  weeks <- dat$meta$weeks
  T <- length(weeks)
  cost <- channel_cost(dat$meta, "affiliate", panel, weeks)
  expect_equal(po$ref_total[["affiliate"]], sum(cost[, (T - 51):T]), tolerance = 1e-12)
  spend <- wide(panel, "spend_affiliate", dat$meta$ufs, weeks)
  expect_gt(abs(po$ref_total[["affiliate"]] / sum(spend[, (T - 51):T]) - 1), 1e-3)
  expect_equal(dim(po$ref_wide$affiliate), c(length(dat$meta$ufs), 52L))
  expect_error(mmm_spec(hier = TRUE, prior_only = "affiliate", exposure = c(affiliate = "clicks_affiliate")),
               "prior only")
  expect_error(mmm_spec(hier = TRUE, prior_only = "affiliate",
                        roi_prior = tibble::tibble(channel = "affiliate", mean = 1, sd = 1)), "prior only")
  expect_error(mmm_data(panel, mmm_spec(hier = TRUE, prior_only = "radio"), fit_end = max(panel$week)), "radio")
})

test_that("test_prior_only_iroas_reproduces_its_prior_with_its_note", {
  panel <- affiliate_panel()
  fit <- fake_fit(panel, spec = po_spec(), n_draws = 4000)
  v <- prior_iroas(fit, "affiliate")
  expect_length(v, 4000)
  expect_lt(abs(mean(log(v))), 0.05)                       # lognormal(0, 1), no data update
  expect_lt(abs(stats::sd(log(v)) - 1), 0.05)
  expect_gt(stats::ks.test(log(v), "pnorm")$p.value, 0.01)
  window <- c("2024-01-01", "2024-12-30")
  i <- mmm_iroas(fit, panel, window)
  a <- i[i$channel == "affiliate", ]
  expect_equal(a$value, mean(v))
  expect_equal(c(a$lo, a$hi), stats::quantile(v, c(0.025, 0.975), names = FALSE))
  expect_equal(a$note, PO_NOTE)
  expect_false(any(i$note[i$channel != "affiliate"] == PO_NOTE, na.rm = TRUE))
  m <- mmm_mroas(fit, panel, window = window)
  b <- m[m$channel == "affiliate", ]
  expect_equal(b$value, mean(v))                           # linear: the marginal return is the average
  expect_equal(b$note, PO_NOTE)
  # its draws do not depend on the data
  other <- affiliate_panel(seed = 9)
  expect_equal(prior_iroas(fake_fit(other, spec = po_spec(), n_draws = 4000), "affiliate"), v)
})

test_that("test_prior_only_response_is_linear_in_its_cost", {
  panel <- affiliate_panel()
  fit <- fake_fit(panel, spec = po_spec(), n_draws = 300)
  sub <- thin_fit(fit, 100)
  v <- prior_iroas(sub, "affiliate")
  ref <- reference_spend(sub)
  expect_named(ref, c("tv", "social", "affiliate"))
  r0 <- mmm_response(sub, ref)
  for (d in c(-2e6, 1e6, 5e6)) {
    r1 <- mmm_response(sub, replace(ref, "affiliate", ref[["affiliate"]] + d))
    expect_equal(as.vector(r1 - r0), d * v, tolerance = 1e-10)
  }
  # the fast kernel gives the same values; its gradient in affiliate is the reference cost times iROAS
  K <- response_kernel(sub)
  expect_equal(K$ref_total, ref)
  for (mult in list(c(tv = 1, social = 1, affiliate = 1), c(tv = 0.8, social = 1.2, affiliate = 1.3))) {
    expect_equal(kernel_value(K, mult), as.vector(mmm_response(sub, mult * ref)), tolerance = 1e-8)
  }
  G <- kernel_grad(K, c(tv = 0.9, social = 1.1, affiliate = 0.7))
  expect_equal(unname(G[, "affiliate"]), ref[["affiliate"]] * v, tolerance = 1e-12)
  # E3: the window's cost times the multiplier times iROAS
  cv <- mmm_curve(fit, panel, grid = c(0, 0.5, 1, 2))
  a <- cv[cv$channel == "affiliate", ]
  cost <- a$spend[a$mult == 1][1]
  for (m in c(0, 0.5, 1, 2)) expect_equal(a$incr[a$mult == m], m * cost * prior_iroas(fit, "affiliate"))
  # the response curves the app reads: a straight line through 0
  rd <- mmm_response_draws(fit, n = 100, grid = c(0, 1, 2))
  expect_equal(rd$curves$affiliate[, 1], numeric(100))
  expect_equal(rd$curves$affiliate[, 3], 2 * rd$curves$affiliate[, 2], tolerance = 1e-10)
})

test_that("test_prior_only_channel_has_no_level_in_the_decomposition", {
  panel <- affiliate_panel()
  fit <- fake_fit(panel, spec = po_spec())
  dd <- mmm_decomp_draws(fit, panel)
  expect_named(dd$channels, c("tv", "social"))
  expect_equal(dd$not_separable, c(affiliate = PO_NOTE))
  dec <- mmm_decomp(fit, panel)
  expect_false("affiliate" %in% dec$channel)
  expect_equal(attr(dec, "not_separable"), dd$not_separable)
})

test_that("test_prior_only_cell_iroas_is_its_prior", {
  panel <- affiliate_panel(ufs = c("AA", "BB", "CC", "DD"))
  fit <- fake_fit(panel, spec = po_spec())
  test <- list(test_id = "V_affiliate", channel = "affiliate", ufs = c("AA", "BB"), start = as.Date("2024-01-08"),
               end = as.Date("2024-02-26"), scale = 0, applied = FALSE)
  v <- mmm_cell_iroas(fit, panel, test)
  expect_equal(as.vector(v), prior_iroas(fit, "affiliate"))
  expect_equal(attr(v, "note"), PO_NOTE)
})

test_that("test_cell_iroas_na_below_min_spend", {
  panel <- fake_panel(ufs = c("AA", "BB", "CC", "DD"))
  test <- list(test_id = "VX", channel = "tv", ufs = c("AA", "BB"), start = as.Date("2024-01-08"),
               end = as.Date("2024-02-26"), scale = 0, applied = FALSE)
  cell <- panel$uf %in% test$ufs & panel$week >= test$start & panel$week <= test$end
  expect_equal(sum(cell), 16)
  for (per_cell in c(0, 50)) {                     # R$ 0 and R$ 800 in the test's 16 cells
    p <- panel
    p$spend_tv[cell] <- per_cell
    v <- mmm_cell_iroas(fake_fit(p), p, test)
    expect_true(all(is.na(v)) && !any(is.nan(v)))
    expect_equal(attr(v, "note"), "spend too small")
  }
})

# ---------------------------------------------------------------- slow

test_that("test_sbc_ranks_uniform", {
  skip_if_no_cmdstan()
  skip_if_not(Sys.getenv("MIX_SLOW") == "1", "slow: set MIX_SLOW=1")
  # CI runs the statistical tests at 3 reps (MIX_REPS=3, spec 6.4): there the run checks the SBC
  # machinery end to end, and the threshold below has almost no power (with 3 ranks per variable
  # only all three in one of the ten bins, p = 0.0014, can fail it); the 100 reps run locally
  n_sims <- as.integer(Sys.getenv("MIX_REPS", "100"))
  res <- run_sbc(sbc_spec(), n_sims = n_sims, seed = 11)
  p <- sbc_uniformity(res)
  expect_gt(nrow(p), 2)
  # the SBC threshold, as the pipeline: Bonferroni over the variables
  expect_true(all(p$p_value > 0.01 / nrow(p)), info = paste(p$variable, signif(p$p_value, 3), collapse = "; "))
})

test_that("test_robyn_asks_for_its_python_environment", {
  expect_error(fit_robyn(fake_panel()), "needs `python`")
})

test_that("test_robyn_selects_the_same_model_twice", {
  skip_if_not(Sys.getenv("MIX_SLOW") == "1", "slow: set MIX_SLOW=1")
  skip_if_not_installed("Robyn")
  # the environment of MIX_PYTHON (its bin or Scripts folder's parent), else the study laptop's
  py <- Sys.getenv("MIX_PYTHON", file.path(Sys.getenv("USERPROFILE"), "venvs", "mix312", "Scripts", "python.exe"))
  skip_if_not(file.exists(py), "no Python environment with nevergrad (set MIX_PYTHON to its interpreter)")
  py <- dirname(dirname(py))
  panel <- fake_panel(n_weeks = 156)
  panel$promo_depth <- 0.1 * (as.integer(panel$week - min(panel$week)) %/% 7 %% 6 == 0)   # Robyn refuses a constant
  run <- function() {
    fit_robyn(panel, fit_end = max(panel$week), iterations = 60, trials = 1, cores = 2, seed = 7, python = py)
  }
  a <- run()
  b <- run()
  # Robyn seeds numpy (nevergrad) only for an integer seed
  expect_identical(names(a$models), names(b$models))
  expect_identical(a$selected, b$selected)
  expect_equal(a$models[[a$selected]]$coef, b$models[[b$selected]]$coef)
})

# Whether M6 covers search_brand is one world's result (a page finding); only its record is checked.
test_that("test_m1_misses_search_brand_e1_and_coverage_records_m6", {
  skip_if_not(Sys.getenv("MIX_SLOW") == "1", "slow: set MIX_SLOW=1")
  root <- file.path(testthat::test_path(), "..", "..", "..", "..")
  est_file <- file.path(root, "results", "mmm", "estimates.json")
  skip_if_not(file.exists(est_file), "the pipeline's estimates are not written yet")
  est_all <- jsonlite::read_json(est_file, simplifyVector = TRUE)
  est_all <- est_all[est_all$estimand == "E1" & est_all$arm == "careful", ]
  est <- est_all[est_all$channel == "search_brand", ]
  truth <- jsonlite::read_json(file.path(root, "results", "truth", "world-v1", "E1.json"), simplifyVector = TRUE)
  truth <- truth[truth$quantity == "iroas" & truth$horizon == "short13", ]
  tv <- truth$value[truth$channel == "search_brand"]
  covers <- function(m) {
    r <- est[est$method == m, ]
    stopifnot(nrow(r) == 1)
    isTRUE(r$lo <= tv && tv <= r$hi)
  }
  expect_false(covers("M1"))

  # coverage.json keeps counts by method, arm, estimand, horizon and channel set; the per-channel
  # flag it counts is in scores.json. A missing row fails here, it never skips.
  sc <- jsonlite::read_json(file.path(root, "results", "mmm", "scores.json"), simplifyVector = TRUE)
  row <- sc[sc$method == "M6" & sc$arm == "careful" & sc$estimand == "E1" & sc$channel == "search_brand" &
              sc$horizon == "short13", ]
  expect_equal(nrow(row), 1L)
  expect_identical(isTRUE(row$covered[1]), covers("M6"))

  cov <- jsonlite::read_json(file.path(root, "results", "mmm", "coverage.json"), simplifyVector = TRUE)$coverage
  crow <- cov[cov$method == "M6" & cov$arm == "careful" & cov$estimand == "E1" & cov$horizon == "short13" &
                cov$channels == "with affiliate", ]
  expect_equal(nrow(crow), 1L)
  m6 <- merge(est_all[est_all$method == "M6" & !is.na(est_all$lo) & !is.na(est_all$hi), ],
              truth[c("channel", "value")], by = "channel", suffixes = c("", "_truth"))
  expect_equal(crow$n[1], nrow(m6))
  expect_equal(crow$covered[1], sum(m6$lo <= m6$value_truth & m6$value_truth <= m6$hi))
})
