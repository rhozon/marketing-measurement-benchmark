# Clean-room releases (spec 6.5): cells of at least k people, Laplace noise on counts.

test_that("test_dp_variance_matches_epsilon", {
  x <- rep(10, 2e5)
  for (eps in c(1, 0.1)) {
    noise <- dp_counts(x, epsilon = eps, seed = 7) - x
    # Laplace with sensitivity 1: scale 1 / epsilon, variance 2 / epsilon^2
    expect_equal(stats::var(noise), 2 / eps^2, tolerance = 0.03)
    expect_equal(mean(noise), 0, tolerance = 0.05 / eps)
    expect_equal(stats::median(abs(noise)), log(2) / eps, tolerance = 0.03)
  }
  expect_identical(dp_counts(x[1:5], epsilon = Inf, seed = 7), x[1:5])
  # the seed fixes the draw and the caller's random stream is left alone
  set.seed(1); before <- stats::runif(1); set.seed(1)
  a <- dp_counts(1:3, 1, seed = 3)
  expect_equal(stats::runif(1), before)
  expect_identical(dp_counts(1:3, 1, seed = 3), a)
  expect_false(identical(dp_counts(1:3, 1, seed = 4), a))
  expect_error(dp_counts(1:3, 0, seed = 1), "epsilon")
})

test_that("test_k_anon_drops_small_cells", {
  agg <- tibble::tibble(path = c("a", "b", "c", "d"), n = c(10, 49, 50, 200), total_conversions = c(1, 2, 3, 4))
  kept <- k_anon(agg, k = 50)
  expect_equal(kept$path, c("c", "d"))
  expect_equal(attr(kept, "suppressed"), list(cells = 2L, people = 59))
  expect_equal(nrow(k_anon(agg, k = 1000)), 0)
  expect_error(k_anon(agg[, -2], k = 50), "column `n`")
})

test_that("path cells are released with k people and noisy counts", {
  cells <- tibble::tibble(path = c("tv", "tv > social", "social"),
                          total_conversions = c(30, 2, 400), total_null = c(5000, 20, 9000))
  raw <- release_cells(cells, k = 50, epsilon = Inf)
  expect_equal(raw$path, c("tv", "social"))        # 22 journeys on "tv > social": suppressed
  expect_equal(raw$total_conversions, c(30, 400))
  noisy <- release_cells(cells, k = 50, epsilon = 0.1, seed = 2)
  expect_true(all(noisy$total_conversions >= 0 & noisy$total_null >= 0))
  expect_true(all(noisy$total_conversions == round(noisy$total_conversions)))
  expect_false(identical(noisy$total_conversions, raw$total_conversions))
  expect_equal(attr(noisy, "suppressed")$cells, 1L)
})

test_that("channel credit is suppressed below k people and noised above", {
  est <- tibble::tibble(method = "A1", estimand = "E5", channel = c("tv", "social", "video"), test_id = NA_character_,
                        value = c(120, 33.5, 4), lo = 100, hi = 140, note = c("last; 158 credited", "", "x"))
  people <- c(tv = 300, social = 80, video = 12)
  rel <- release_credit(est, people, k = 50, epsilon = Inf)
  expect_equal(rel$value, c(120, 33.5, 0))
  expect_match(rel$note[3], "^suppressed")
  # the estimate's own note (the fit and calibration of the conversion model) stays before the release's
  expect_match(rel$note[1], "^last; 158 credited; clean-room release, k 50")
  expect_match(rel$note[2], "^clean-room release, k 50")
  expect_true(all(is.na(rel$lo) & is.na(rel$hi)))
  noisy <- release_credit(est, people, k = 50, epsilon = 1, seed = 5)
  expect_equal(noisy$value[3], 0)
  expect_false(isTRUE(all.equal(noisy$value[1:2], est$value[1:2])))
  expect_equal(noisy$value[1:2], est$value[1:2] + dp_counts(c(0, 0, 0), 1, 5)[1:2])
})

test_that("signed credit (a conversion model's removal credit) is noised, never floored", {
  est <- tibble::tibble(method = "A8", estimand = "E5", channel = c("tv", "social"), test_id = NA_character_,
                        value = c(-40, 0.2), lo = NA_real_, hi = NA_real_, note = "")
  people <- c(tv = 300, social = 300)
  expect_equal(release_credit(est, people, epsilon = Inf)$value, c(-40, 0.2))
  noise <- dp_counts(c(0, 0), 0.1, 3)
  expect_equal(release_credit(est, people, epsilon = 0.1, seed = 3)$value, c(-40, 0.2) + noise)
})

test_that("cells with their own count of people are kept or dropped by it, not by their counts", {
  cells <- tibble::tibble(group = c("served", "held_out"), n = c(60, 49), purchases = c(3, 900))
  rel <- release_cells(cells, k = 50, epsilon = Inf, counts = c("n", "purchases"))
  expect_equal(rel$group, "served")                       # 49 person-weeks: dropped whatever its purchases
  expect_equal(rel$n, 60)                                 # n is a released count and stays in the result
  expect_equal(attr(rel, "suppressed"), list(cells = 1L, people = 49))
})
