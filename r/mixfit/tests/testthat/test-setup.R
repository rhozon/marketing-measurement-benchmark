test_that("stan compiles", {
  skip_if_not_installed("cmdstanr")
  code <- cmdstanr::write_stan_file("parameters{real y;} model{y ~ std_normal();}")
  expect_s3_class(cmdstanr::cmdstan_model(code), "CmdStanModel")
})

test_that("the R inference stack is installed", {
  pkgs <- c("cmdstanr", "rstan", "brms", "posterior", "bayesplot", "loo", "SBC",
            "augsynth", "synthdid", "tidysynth", "CausalImpact", "ChannelAttribution",
            "Robyn", "fable", "changepoint", "nloptr", "targets", "duckdb", "pointblank",
            "jsonlite", "httr2", "testthat")
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  expect_equal(missing, character(0))
})

test_that("MIX_DATA default is outside the repo", {
  d <- Sys.getenv("MIX_DATA", file.path(Sys.getenv("USERPROFILE", Sys.getenv("HOME")),
                                        "data", "marketing-measurement"))
  expect_false(grepl("marketing-measurement-benchmark", normalizePath(d, winslash = "/", mustWork = FALSE)))
})
