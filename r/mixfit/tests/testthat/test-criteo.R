# Real data: the public Criteo attribution dataset (Diemert, Meynet, Galland and Lefortier
# 2017). Its licence (CC BY-NC-SA 4.0) keeps every row of the file out of the repo, so the tests
# run on a fixture built by code with the 22 documented columns and the quirks measured on the file:
# only clicked impressions convert; click_pos and click_nb are -1 unless conversion = 1; cpo is set
# on every row; time_since_last_click is -1 until a user's first click on a campaign and otherwise
# the time since that user's previous click on it (each fixture user sees one campaign); a journey
# is the pair (conversion_id, uid); one conversion_id is shared by two users; one journey misses a
# click. signal = TRUE makes cat1 carry the user's chance to convert; leak names a feature rebuilt
# from the outcome ("time_since_last_click" or "cost").
criteo_fixture <- function(n = 1000, n_campaigns = 20, seed = 1, signal = FALSE, leak = "none") {
  with_seed(seed, {
    sizes <- c(9, 67, 60, 19, 51, 30, 150, 10, 30)
    pools <- lapply(sizes, function(m) sample(1e5:3e7, m))
    pools[[8]][1] <- pools[[4]][1]                     # one value in two columns, as in the file
    campaigns <- sample(1e5:3e7, n_campaigns)
    blocks <- list()
    total <- 0
    u <- 0
    while (total < n) {
      u <- u + 1
      m <- min(1 + stats::rpois(1, 2), n - total)
      b <- data.frame(timestamp = sort(sample(0:(30 * 86400), m)), uid = 1e6 + u,
                      campaign = sample(campaigns, 1), click = stats::rbinom(m, 1, 0.4),
                      cat1 = sample(pools[[1]], 1, prob = c(0.4, rep(0.6 / 8, 8))))
      for (j in 2:9) b[[paste0("cat", j)]] <- sample(pools[[j]], m, replace = TRUE)
      blocks[[u]] <- b
      total <- total + m
    }
    d <- do.call(rbind, blocks)
    d <- d[order(d$uid, d$timestamp), ]
    n_rows <- nrow(d)
    d$conversion <- 0
    d$conversion_timestamp <- -1
    d$conversion_id <- -1
    d$attribution <- 0
    d$click_pos <- -1
    d$click_nb <- -1
    ids <- sample(1e5:3e7, u)
    for (i in seq_len(u)) {
      rows <- which(d$uid == 1e6 + i & d$click == 1)
      if (!length(rows)) next
      p <- if (signal) ifelse(d$cat1[rows[1]] == pools[[1]][1], 0.9, 0.05) else 0.3
      if (stats::runif(1) > p) next
      d$conversion[rows] <- 1
      d$conversion_timestamp[rows] <- max(d$timestamp[rows]) + sample(60:(10 * 86400), 1)
      d$conversion_id[rows] <- ids[i]
      d$attribution[rows] <- stats::rbinom(1, 1, 0.55)
      d$click_pos[rows] <- seq_along(rows) - 1
      d$click_nb[rows] <- length(rows)
    }
    # time since the user's previous click, -1 before the first one
    d$time_since_last_click <- -1
    for (i in seq_len(u)) {
      rows <- which(d$uid == 1e6 + i)
      last <- -1
      for (r in rows) {
        if (last >= 0) d$time_since_last_click[r] <- d$timestamp[r] - last
        if (d$click[r] == 1) last <- d$timestamp[r]
      }
    }
    d$cost <- stats::rlnorm(n_rows, log(2e-4), 1)
    d$cpo <- stats::runif(n_rows, 0.004, 1)
    conv_users <- unique(d$uid[d$conversion == 1])
    multi <- unique(d$uid[d$conversion == 1 & d$click_nb >= 2])
    shared <- setdiff(conv_users, multi)[1:2]          # two single-click journeys share an id
    d$conversion_id[d$uid == shared[2] & d$conversion == 1] <- d$conversion_id[d$uid == shared[1] & d$conversion == 1]
    gap <- multi[1]                                    # a journey that misses a click
    d$click_nb[d$uid == gap & d$conversion == 1] <- d$click_nb[d$uid == gap & d$conversion == 1] + 1
    if (leak == "time_since_last_click") {
      d$time_since_last_click <- ifelse(d$conversion == 1, d$conversion_timestamp - d$timestamp, -1)
    } else if (leak == "cost") {
      d$cost <- ifelse(d$conversion == 1, 1e-3, 1e-4) * stats::runif(n_rows, 0.9, 1.1)
    }
    d <- d[order(d$timestamp, d$uid), CRITEO_COLUMNS]
    rownames(d) <- NULL
    d
  })
}

# The fixture written as a tab-separated file and read back through criteo_connect().
fixture_con <- function(d, env = parent.frame()) {
  f <- tempfile(fileext = ".tsv")
  w <- DBI::dbConnect(duckdb::duckdb())
  DBI::dbWriteTable(w, "f", d)
  DBI::dbExecute(w, sprintf("COPY f TO '%s' (DELIMITER '\t', HEADER)", gsub("\\\\", "/", f)))
  DBI::dbDisconnect(w, shutdown = TRUE)
  con <- criteo_connect(f, memory_limit = "1GB", threads = 1)
  withr::defer({
    DBI::dbDisconnect(con, shutdown = TRUE)
    unlink(f)
  }, envir = env)
  con
}

# A small table of rows given by hand, as the table criteo of an in-memory connection.
table_con <- function(rows, env = parent.frame()) {
  d <- as.data.frame(matrix(0, nrow(rows), length(CRITEO_COLUMNS), dimnames = list(NULL, CRITEO_COLUMNS)))
  d[c("conversion_timestamp", "conversion_id", "click_pos", "click_nb", "time_since_last_click")] <- -1
  d$cost <- 1e-4
  d$cpo <- 0.1
  for (v in names(rows)) d[[v]] <- rows[[v]]
  con <- DBI::dbConnect(duckdb::duckdb())
  DBI::dbWriteTable(con, "criteo", d)
  withr::defer(DBI::dbDisconnect(con, shutdown = TRUE), envir = env)
  con
}

test_that("the fixture keeps the file's quirks", {
  d <- criteo_fixture()
  expect_equal(nrow(d), 1000)
  expect_equal(names(d), CRITEO_COLUMNS)
  expect_true(all(d$click[d$conversion == 1] == 1))
  expect_true(all(d$click_pos[d$conversion == 0] == -1 & d$click_nb[d$conversion == 0] == -1))
  expect_true(all(d$cpo > 0))
  j <- unique(d[d$conversion == 1, c("conversion_id", "uid")])
  expect_gt(nrow(j), length(unique(j$conversion_id)))   # one id under two users
  expect_true(all(d$timestamp == sort(d$timestamp)))
})

test_that("criteo_connect reads the documented columns and refuses a file without one", {
  d <- criteo_fixture()
  con <- fixture_con(d)
  got <- DBI::dbGetQuery(con, "SELECT * FROM criteo")
  expect_equal(names(got), CRITEO_COLUMNS)
  expect_equal(nrow(got), 1000)
  expect_equal(sum(got$conversion), sum(d$conversion))
  expect_equal(sort(got$cost), sort(d$cost))
  f <- tempfile(fileext = ".tsv")
  utils::write.table(d[, setdiff(CRITEO_COLUMNS, "click_pos")], f, sep = "\t", quote = FALSE, row.names = FALSE)
  expect_error(criteo_connect(f), "click_pos")
  unlink(f)
})

test_that("counts are read from the file, not from its README", {
  d <- criteo_fixture()
  con <- fixture_con(d)
  cn <- criteo_counts(con)
  conv <- d[d$conversion == 1, ]
  expect_equal(cn$rows, 1000)
  expect_equal(cn$campaigns, length(unique(d$campaign)))
  expect_equal(cn$users, length(unique(d$uid)))
  expect_equal(cn$clicks, sum(d$click))
  expect_equal(cn$conversion_rows, nrow(conv))
  expect_equal(cn$conversion_ids, length(unique(conv$conversion_id)))
  expect_equal(cn$journeys, nrow(unique(conv[, c("conversion_id", "uid")])))
  expect_equal(cn$conversion_ids_under_several_users, 1)
  expect_equal(cn$attributed_conversion_ids, length(unique(conv$conversion_id[conv$attribution == 1])))
  expect_equal(cn$conversions_without_click, 0)
  expect_equal(cn$impression_days, (max(d$timestamp) - min(d$timestamp)) / 86400)
  expect_equal(cn$conversion_days, (max(d$conversion_timestamp) - min(d$timestamp)) / 86400)
  # days are counted from the first impression, wherever the clock starts
  late <- d
  late$timestamp <- late$timestamp + 5 * 86400
  late$conversion_timestamp <- ifelse(late$conversion == 1, late$conversion_timestamp + 5 * 86400, -1)
  expect_equal(criteo_counts(fixture_con(late))$conversion_days, cn$conversion_days)
})

test_that("field checks: cpo on every row, the time since the last click read from the previous click", {
  d <- criteo_fixture()
  fc <- criteo_field_checks(fixture_con(d))
  cl <- d[d$click == 1, ]
  first <- !duplicated(cl[, c("uid", "campaign")])          # d is in time order within a user
  expect_equal(fc$rows, nrow(d))
  expect_equal(fc$cpo_set, nrow(d))
  expect_equal(fc$rows_without_conversion, sum(d$conversion == 0))
  expect_equal(fc$cpo_set_without_conversion, sum(d$conversion == 0))
  expect_equal(fc$clicks, nrow(cl))
  expect_equal(fc$first_clicks, sum(first))
  expect_equal(fc$clicks_with_previous, sum(!first))
  expect_gt(fc$clicks_with_previous, 0)
  expect_equal(fc$equals_gap, fc$clicks_with_previous)    # each fixture user sees one campaign
  expect_equal(fc$first_minus_one, fc$first_clicks)

  # one click off its gap, one first click carrying a time, one cpo missing: each count drops by one
  i_later <- which(d$click == 1)[!first][1]
  i_first <- which(d$click == 1)[first][1]
  i_cpo <- which(d$conversion == 0)[1]
  d$time_since_last_click[i_later] <- d$time_since_last_click[i_later] + 1
  d$time_since_last_click[i_first] <- 5
  d$cpo[i_cpo] <- -1
  fc2 <- criteo_field_checks(fixture_con(d))
  expect_equal(fc2$equals_gap, fc$equals_gap - 1)
  expect_equal(fc2$first_minus_one, fc$first_minus_one - 1)
  expect_equal(fc2$cpo_set, fc$cpo_set - 1)
  expect_equal(fc2$cpo_set_without_conversion, fc$cpo_set_without_conversion - 1)
  expect_equal(fc2[c("clicks", "clicks_with_previous", "first_clicks")], fc[c("clicks", "clicks_with_previous", "first_clicks")])
})

# Hand-built converting journeys (conversion = 1, click = 1) with their expected credit:
#   J1 uid 1, id 10, one click, 1,800 s before the conversion
#   J2 uid 2, id 20, two clicks, 100,000 s and 10,000 s before
#   J3 uid 3, id 30, four clicks, 700,100, 700,090, 700,080 and 100 s before
#   J4 uid 4, id 40, click_nb 3 but positions 0 and 2 only: incomplete, left out
#   J5 uid 5, id 20 again (another user), one click exactly 3,600 s before
#   J6 uid 6, id 60, two clicks in two campaigns, 20 s and 10 s before
# plus two rows that did not convert.
credit_rows <- function() {
  data.frame(
    uid =                  c(1,    2,      2,      3,      3,      3,      3,      4, 4, 5,    6,  6,   7,  8),
    conversion_id =        c(10,   20,     20,     30,     30,     30,     30,     40, 40, 20,  60, 60, -1, -1),
    campaign =             c(100,  100,    100,    200,    200,    200,    200,    100, 100, 300, 100, 200, 100, 200),
    click_pos =            c(0,    0,      1,      0,      1,      2,      3,      0, 2, 0,    0,  1,  -1, -1),
    click_nb =             c(1,    2,      2,      4,      4,      4,      4,      3, 3, 1,    2,  2,  -1, -1),
    timestamp =            c(0,    0,      90000,  0,      10,     20,     700000, 0, 5, 50,   0,  10,  3,  4),
    conversion_timestamp = c(1800, 100000, 100000, 700100, 700100, 700100, 700100, 9, 9, 3650, 20, 20, -1, -1),
    attribution =          c(1,    1,      1,      0,      0,      0,      0,      1, 1, 0,    0,  0,   0,  0),
    conversion =           c(1,    1,      1,      1,      1,      1,      1,      1, 1, 1,    1,  1,   0,  0),
    click =                c(1,    1,      1,      1,      1,      1,      1,      1, 1, 1,    1,  1,   1,  0))
}

test_that("position-based credit splits 40/20/40 within complete journeys, last click takes it all", {
  con <- table_con(credit_rows())
  cr <- criteo_position_credit(con)
  expect_named(cr, c("view", "group", "rule", "credit", "share"))
  get <- function(view, rule) {
    x <- cr[cr$view == view & cr$rule == rule, ]
    stats::setNames(x$share, x$group)
  }
  pos <- c("single", "first", "middle", "last")
  expect_equal(get("position", "last_click")[pos], stats::setNames(c(2, 0, 0, 3) / 5, pos))
  expect_equal(get("position", "position_based")[pos], stats::setNames(c(2, 1.4, 0.2, 1.4) / 5, pos))
  age <- c("under 1 hour", "1 to 24 hours", "1 to 7 days", "over 7 days")
  expect_equal(get("age", "last_click")[age], stats::setNames(c(3, 2, 0, 0) / 5, age))
  expect_equal(get("age", "position_based")[age], stats::setNames(c(2.4, 1.5, 0.5, 0.6) / 5, age))
  expect_equal(sum(cr$credit[cr$view == "age" & cr$rule == "position_based"]), 5)
  s <- attr(cr, "summary")
  expect_equal(s$journeys, 6)
  expect_equal(s$complete_journeys, 5)
  expect_equal(s$incomplete_share, 1 / 6)
  expect_equal(s$complete_multi_click, 3)
  expect_equal(s$complete_multi_click_across_campaigns, 1)   # J6; 0 on the real file
  expect_equal(s$conversion_ids, 5)
  expect_equal(s$attributed_conversion_ids, 3)             # 10, 20 (one of its two users) and 40
  expect_equal(s$attributed_share, 3 / 5)
  expect_equal(s$conversion_ids_mixed_attribution, 1)
})

test_that("credit on the fixture adds up and leaves the incomplete journey out", {
  d <- criteo_fixture()
  con <- fixture_con(d)
  cr <- criteo_position_credit(con)
  tot <- tapply(cr$share, paste(cr$view, cr$rule), sum)
  expect_equal(as.vector(tot), rep(1, 4))
  s <- attr(cr, "summary")
  conv <- d[d$conversion == 1, ]
  expect_equal(s$journeys, nrow(unique(conv[, c("conversion_id", "uid")])))
  expect_equal(s$journeys - s$complete_journeys, 1)
  expect_equal(s$complete_multi_click_across_campaigns, 0)
})

test_that("conversions and converting users per campaign", {
  d <- criteo_fixture()
  con <- fixture_con(d)
  agg <- criteo_campaign_conversions(con)
  expect_named(agg, c("campaign", "n", "conversions"))
  expect_equal(sort(agg$campaign), sort(unique(d$campaign)))   # campaigns without a conversion too
  conv <- d[d$conversion == 1, ]
  for (c in agg$campaign) {
    x <- conv[conv$campaign == c, ]
    expect_equal(agg$n[agg$campaign == c], length(unique(x$uid)))
    expect_equal(agg$conversions[agg$campaign == c], nrow(unique(x[, c("conversion_id", "uid")])))
  }
})

test_that("k counts people: a campaign below k users is suppressed whatever its conversions", {
  agg <- tibble::tibble(campaign = 1:30, n = c(10, 30, rep(60, 3), round(seq(100, 2500, length.out = 25))),
                        conversions = c(40, 60, 61, 70, 80, round(seq(120, 3000, length.out = 25))))
  pr <- criteo_privacy_table(agg, k = 50, eps = c(Inf, 1, 0.1), n_draws = 200, seed = 3)
  expect_equal(pr$epsilon, c(Inf, 1, 0.1))
  expect_equal(pr$campaigns_suppressed, rep(2, 3))
  expect_equal(pr$users_suppressed, rep(40, 3))
  expect_equal(pr$conversions_suppressed, rep(100, 3))
  expect_equal(pr$conversions_suppressed_share, rep(100 / sum(agg$conversions), 3))
  raw <- pr[1, ]
  expect_equal(c(raw$spearman, raw$spearman_q05, raw$spearman_q95), c(1, 1, 1))
  expect_equal(c(raw$top_overlap, raw$mare), c(1, 0))
  noisy <- pr[3, ]
  expect_lt(noisy$spearman, 1)
  expect_gt(noisy$mare, 0)
  expect_true(noisy$spearman_q05 <= noisy$spearman && noisy$spearman <= noisy$spearman_q95)
  expect_true(noisy$mare_q05 <= noisy$mare && noisy$mare <= noisy$mare_q95)
  expect_gt(pr$mare[3], pr$mare[2])
  expect_equal(pr$n_draws, rep(200, 3))
  expect_identical(criteo_privacy_table(agg, eps = 0.1, n_draws = 20, seed = 3),
                   criteo_privacy_table(agg, eps = 0.1, n_draws = 20, seed = 3))
  expect_false(identical(criteo_privacy_table(agg, eps = 0.1, n_draws = 20, seed = 3)$mare,
                         criteo_privacy_table(agg, eps = 0.1, n_draws = 20, seed = 4)$mare))
  # the top 20 is the raw top 20 of every campaign: suppressing a big one costs overlap
  big <- agg
  big$conversions[1] <- 1e5
  expect_equal(criteo_privacy_table(big, eps = Inf, n_draws = 1)$top_overlap, 19 / 20)
})

test_that("a campaign with exactly k converting users is kept, one with k - 1 is not", {
  agg <- tibble::tibble(campaign = 1:4, n = c(49, 50, 51, 200), conversions = c(70, 55, 60, 220))
  pr <- criteo_privacy_table(agg, k = 50, eps = Inf, n_draws = 1)
  expect_equal(pr$campaigns_suppressed, 1)
  expect_equal(pr$users_suppressed, 49)
  expect_equal(pr$conversions_suppressed, 70)
})

test_that("privacy on the fixture: every campaign below k is suppressed without an error", {
  con <- fixture_con(criteo_fixture())
  pr <- criteo_privacy(con, k = 50, n_draws = 5)
  expect_equal(pr$campaigns_suppressed, pr$campaigns)
  expect_true(all(is.na(pr$spearman) & is.na(pr$mare)))
  expect_equal(pr$top_overlap, rep(0, 3))
  pr2 <- criteo_privacy(con, k = 2, n_draws = 5)
  expect_true(all(pr2$campaigns_suppressed < pr2$campaigns))
  # one conversion per converting user in the fixture, each in one campaign
  expect_equal(attr(pr2, "conversions_per_user"), list(max = 1, mean = 1, journeys_in_several_campaigns = 0))
})

test_that("campaigns split 60/20/20, seeded, none in two parts", {
  camps <- c(3000011, 21000013, 700019, 15000017, 1e5 + 1:16)
  s <- criteo_split(rep(camps, 3), seed = 9)                  # one row per click: campaigns repeat
  expect_named(s, c("campaign", "part"))
  expect_equal(s$campaign, sort(camps))                         # each campaign once, in one part
  count <- function(s) as.vector(table(factor(s$part, c("fit", "recal", "test"))))
  expect_equal(count(s), c(12, 4, 4))
  expect_identical(criteo_split(camps, seed = 9), s)
  expect_false(identical(criteo_split(camps, seed = 10), s))
  expect_equal(count(criteo_split(1:675, seed = 1)), c(405, 135, 135))
  expect_error(criteo_split(camps, seed = 1, shares = c(fit = 0.5, recal = 0.2, test = 0.2)), "sum to 1")
})

test_that("hashing is fixed, inside the buckets and tells the columns apart", {
  v <- c(4100023, 26000027, 26000027, 120029)
  h <- criteo_hash(v, feature = 4, bits = 18)
  expect_identical(criteo_hash(v, feature = 4, bits = 18), h)
  expect_true(all(h >= 1 & h <= 2^18 & h == round(h)))
  expect_equal(h[2], h[3])
  expect_false(h[2] == criteo_hash(26000027, feature = 8, bits = 18))
  expect_true(all(criteo_hash(1:5000, feature = 7, bits = 4) %in% 1:16))
})

test_that("the design matrix takes features only, never an outcome field", {
  d <- criteo_fixture()
  cl <- d[d$click == 1, ]
  for (f in CRITEO_BARRED) {
    expect_error(criteo_design(cl, features = c("cat1", f), bits = 10), "outcome")
  }
  x <- criteo_design(cl, features = CRITEO_FEATURES, bits = 10)
  expect_s4_class(x, "dgCMatrix")
  expect_equal(nrow(x), nrow(cl))
  src <- attr(x, "source")
  expect_equal(length(src), ncol(x))
  expect_setequal(unique(src), c("hashed", "time_since_last_click", "time_since_last_click_missing", "cost"))
  miss <- x[, src == "time_since_last_click_missing"]
  expect_equal(as.vector(miss), as.numeric(cl$time_since_last_click < 0))
  expect_equal(as.vector(x[, src == "cost"]), log(cl$cost))
  expect_equal(unname(Matrix::rowSums(x[, src == "hashed"])), rep(9, nrow(cl)))   # one bucket per column and row
  x2 <- criteo_design(cl, features = paste0("cat", 1:9), bits = 10)
  expect_equal(unique(attr(x2, "source")), "hashed")
  expect_equal(attr(x2, "features"), paste0("cat", 1:9))
})

test_that("the fold-by-fold ridge path gives cv.glmnet's deviance and penalty", {
  set.seed(6)
  n <- 3000
  x <- Matrix::rsparsematrix(n, 40, density = 0.1)
  y <- stats::rbinom(n, 1, stats::plogis(as.vector(x %*% stats::rnorm(40)) - 1))
  fold <- sample(rep_len(1:5, n))
  mine <- criteo_cv_ridge(x, y, fold, nlambda = 25)
  expect_equal(mine$lambda, glmnet::glmnet(x, y, family = "binomial", alpha = 0, nlambda = 25)$lambda)
  # the folds are fitted at the penalties of the path on all rows: cv.glmnet given those penalties
  ref <- glmnet::cv.glmnet(x, y, family = "binomial", alpha = 0, lambda = mine$lambda, foldid = fold,
                           type.measure = "deviance")
  expect_equal(mine$cvm, unname(ref$cvm), tolerance = 1e-8)
  expect_equal(mine$cvsd, unname(ref$cvsd), tolerance = 1e-8)
  expect_equal(mine$lambda_min, ref$lambda.min)
  expect_equal(mine$lambda_1se, ref$lambda.1se)
  expect_equal(mine$fold_size, as.vector(table(fold)))
  expect_equal(as.vector(stats::predict(mine$fit, x[1:5, ], s = mine$lambda_min, type = "response")),
               as.vector(stats::predict(ref, x[1:5, ], s = "lambda.min", type = "response")), tolerance = 1e-4)
})

test_that("AUC matches the pairwise count, ties and weights included", {
  set.seed(4)
  p <- round(stats::runif(300), 1)
  y <- stats::rbinom(300, 1, p)
  pair <- outer(p[y == 1], p[y == 0], function(a, b) (a > b) + 0.5 * (a == b))
  expect_equal(criteo_auc(p, y), mean(pair))
  w <- stats::rpois(300, 1)
  rep_i <- rep(seq_along(p), w)
  expect_equal(criteo_auc(p, y, w), criteo_auc(p[rep_i], y[rep_i]))
  expect_true(is.na(criteo_auc(p, rep(1, 300))))
  # bootstrap counts are integers: a million weighted rows must not overflow
  big <- rep(c(0.2, 0.8), each = 1e5)
  yb <- rep(c(0, 1), each = 1e5)
  expect_equal(criteo_auc(big, yb, rep(5L, 2e5)), 1)
  expect_equal(criteo_logistic(stats::qlogis(rep(c(0.3, 0.6), 1e5)), rep(c(0, 1, 1, 0), 5e4), rep(7L, 2e5)),
               criteo_logistic(stats::qlogis(rep(c(0.3, 0.6), 1e5)), rep(c(0, 1, 1, 0), 5e4)))
})

test_that("the two-parameter logistic fit gives glm.fit's coefficients, weights and offset included", {
  set.seed(8)
  n <- 2e4
  x <- stats::rnorm(n, -1.5, 1)
  y <- stats::rbinom(n, 1, stats::plogis(0.3 + 0.8 * x))
  w <- stats::rpois(n, 1)                                  # a bootstrap draw: zeros included
  ref <- stats::glm.fit(cbind(1, x), y, weights = w, family = stats::binomial(),
                        control = stats::glm.control(epsilon = 1e-14, maxit = 100))$coefficients
  expect_equal(criteo_logistic(x, y, w), unname(ref), tolerance = 1e-8)
  ref_off <- stats::glm.fit(matrix(1, n), y, weights = w, offset = x, family = stats::binomial(),
                            control = stats::glm.control(epsilon = 1e-14, maxit = 100))$coefficients
  expect_equal(criteo_logistic(x, y, w, slope = FALSE), unname(ref_off), tolerance = 1e-8)
  expect_equal(criteo_logistic(x, y), criteo_logistic(x, y, rep(1, n)))
  # a warm start (the bootstrap starts each draw at the point estimate) reaches the same answer
  expect_equal(criteo_logistic(x, y, w, start = c(5, -3)), unname(ref), tolerance = 1e-8)
  expect_equal(criteo_logistic(x, y, w, slope = FALSE, start = 4), unname(ref_off), tolerance = 1e-8)
  cal <- criteo_calibration(stats::plogis(x), y, w)
  expect_equal(criteo_calibration(stats::plogis(x), y, w, start = cal$coef)[1:2], cal[1:2], tolerance = 1e-8)
  expect_true(all(is.na(criteo_logistic(x, rep(0, n)))))  # one class: no finite answer
  expect_true(all(is.na(criteo_logistic(rep(1, n), y))))  # no spread: the slope is not identified
  # an offset so large that the first Newton step is infinite: no halving lowers the deviance, so NA
  expect_true(is.na(criteo_logistic(rep(800, 10), rep(0:1, 5), slope = FALSE)))
})

test_that("calibration slope and intercept read 1 and 0 on calibrated predictions", {
  set.seed(5)
  p <- stats::plogis(stats::rnorm(2e5, -1.5, 1))
  y <- stats::rbinom(2e5, 1, p)
  cal <- criteo_calibration(p, y)
  expect_equal(cal$slope, 1, tolerance = 0.03)
  expect_equal(cal$intercept, 0, tolerance = 0.03)
  over <- criteo_calibration(stats::plogis(2 * stats::qlogis(p)), y)   # too extreme: slope 0.5
  expect_equal(over$slope, 0.5, tolerance = 0.03)
  high <- criteo_calibration(stats::plogis(stats::qlogis(p) + 1), y)    # too high: intercept -1
  expect_equal(high$intercept, -1, tolerance = 0.03)
})

test_that("recalibration fits intercept and slope, or the intercept alone when predictions do not vary", {
  set.seed(7)
  truth <- stats::plogis(stats::rnorm(5e4, -1.5, 1))
  y <- stats::rbinom(5e4, 1, truth)
  r <- criteo_recalibrate(stats::plogis(0.5 * stats::qlogis(truth) - 0.3), y)   # too flat and too low
  expect_equal(unname(r$map), c(0.6, 2), tolerance = 0.05)
  expect_named(r$map, c("intercept", "slope"))
  expect_match(r$fit, "intercept and slope")
  flat <- criteo_recalibrate(rep(0.1, 5e4), y)
  expect_equal(unname(flat$map), c(stats::qlogis(mean(y)) - stats::qlogis(0.1), 1), tolerance = 1e-6)
  expect_match(flat$fit, "intercept alone.*do not vary")
  # predictions that separate the outcomes vary, but the two-parameter fit has no finite answer
  sep <- criteo_recalibrate(rep(c(0.2, 0.8), each = 50), rep(0:1, each = 50))
  expect_match(sep$fit, "intercept alone.*did not converge")
  expect_equal(criteo_apply_recalibration(0.1, flat$map), mean(y), tolerance = 1e-6)
  expect_equal(criteo_apply_recalibration(0.3, c(intercept = 0.2, slope = 2)), stats::plogis(0.2 + 2 * stats::qlogis(0.3)))
})

test_that("the leak check keeps honest features and drops one rebuilt from the outcome", {
  ok <- criteo_leak_check(fixture_con(criteo_fixture()))
  expect_named(ok, c("feature", "auc_alone", "missing_conv", "missing_noconv", "past_consistent",
                     "equals_time_to_conversion", "leaks", "note"))
  expect_equal(ok$feature, c("time_since_last_click", "cost"))
  expect_equal(ok$leaks, c(FALSE, FALSE))
  expect_equal(ok$past_consistent[1], 1)
  bad <- criteo_leak_check(fixture_con(criteo_fixture(leak = "time_since_last_click")))
  expect_equal(bad$leaks, c(TRUE, FALSE))
  expect_match(bad$note[1], "conversion")
  # the share is over the converting clicks that carry a value, and the note says so
  expect_match(ok$note[1], "converting clicks where it is set")
  bad_cost <- criteo_leak_check(fixture_con(criteo_fixture(leak = "cost")))
  expect_equal(bad_cost$leaks, c(FALSE, TRUE))
})

test_that("propensity: campaign-grouped split, calibrated measures, recalibration, bootstrap", {
  con <- fixture_con(criteo_fixture(signal = TRUE))
  pr <- criteo_propensity(con, seed = 11, hash_bits = 12, n_boot = 30, nlambda = 20)
  expect_true(all(c("auc", "calibration_slope", "reliability") %in% names(pr)))
  expect_gt(pr$auc, 0.75)
  expect_true(is.finite(pr$calibration_slope) && is.finite(pr$calibration_intercept))
  expect_named(pr$recalibrated, c("auc", "calibration_slope", "calibration_intercept", "map"))
  expect_equal(pr$recalibrated$auc, pr$auc)                   # recalibration is monotone
  rel <- pr$reliability
  expect_named(rel, c("bin", "n", "conversions", "mean_predicted", "mean_recalibrated", "observed"))
  sz <- pr$sizes
  expect_equal(sz$part, c("fit", "recal", "test"))
  expect_equal(sum(rel$n), sz$clicks[sz$part == "test"])
  expect_equal(sz$campaigns, c(12, 4, 4))
  expect_equal(sum(sz$clicks), sum(criteo_fixture(signal = TRUE)$click))
  expect_equal(pr$n_fit_used, sz$clicks[1])
  iv <- pr$intervals
  expect_equal(iv$measure, rep(c("auc", "calibration_slope", "calibration_intercept"), 2))
  expect_equal(iv$value, c(pr$auc, pr$calibration_slope, pr$calibration_intercept, pr$recalibrated$auc,
                           pr$recalibrated$calibration_slope, pr$recalibrated$calibration_intercept))
  expect_true(all(iv$lo <= iv$hi))
  expect_true(all(iv$n_valid > 0 & iv$n_valid <= 30))
  expect_true(pr$test_users_in_fit >= 0 && pr$test_users_in_fit <= 1)
  expect_false(any(pr$features %in% CRITEO_BARRED))
  expect_equal(pr$features, CRITEO_FEATURES)
  small <- criteo_propensity(con, seed = 11, hash_bits = 12, n_boot = 5, nlambda = 20, n_fit_max = 100)
  expect_equal(small$n_fit_used, 100)
})

test_that("outcome fields cannot carry the model: they predict the fixture perfectly, the AUC stays low", {
  # in the plain fixture conversion is a coin flip per user: the barred fields (click_nb >= 1,
  # conversion_id > 0, click_pos >= 0) separate it perfectly and the allowed ones do not
  con <- fixture_con(criteo_fixture(seed = 2))
  pr <- criteo_propensity(con, seed = 11, hash_bits = 12, n_boot = 5, nlambda = 20)
  expect_lt(pr$auc, 0.95)
})

test_that("a leaking feature is dropped from the model with a note", {
  con <- fixture_con(criteo_fixture(signal = TRUE, leak = "time_since_last_click"))
  pr <- criteo_propensity(con, seed = 11, hash_bits = 12, n_boot = 5, nlambda = 20)
  expect_equal(pr$features, setdiff(CRITEO_FEATURES, "time_since_last_click"))
  expect_match(pr$leak$note[1], "dropped")
})
