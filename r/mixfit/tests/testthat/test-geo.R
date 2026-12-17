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
