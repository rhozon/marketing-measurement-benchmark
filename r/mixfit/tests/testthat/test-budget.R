current <- c(tv = 36e6, social = 18e6, search_brand = 9785054)

test_that("test_split_keeps_best_start_when_solver_stalls", {
  # a solver that returns its start unchanged, as SLSQP did on the rep 0 M3
  # response of the third pilot run (it evaluated the corner and returned the start)
  stalled <- function(x0, fn, lower, upper, heq) x0
  value <- function(m) sum(c(1, 2, 9) * m * current)   # search_brand pays most
  out <- split_budget(value, current, sum(current), lower = rep(0.7, 3), upper = rep(1.3, 3), solver = stalled)
  expect_equal(sum(out * current), sum(current), tolerance = 1e-9)
  expect_true(all(out >= 0.7 - 1e-9 & out <= 1.3 + 1e-9))
  expect_gt(value(out), value(rep(1, 3)))
  expect_equal(unname(which.max(out)), 3L)
})

test_that("test_split_reaches_corner_of_linear_value", {
  value <- function(m) 2.95e9 + sum(c(102, 447, 1802) * 1e6 * m)
  out <- split_budget(value, current, sum(current), lower = rep(0.7, 3), upper = rep(1.3, 3))
  expect_equal(unname(out[2:3]), c(1.3, 1.3), tolerance = 1e-4)
  expect_equal(sum(out * current), sum(current), tolerance = 1e-9)
})
