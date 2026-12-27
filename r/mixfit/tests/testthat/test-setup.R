# no skip: a machine without CmdStan must fail here, since the Stan tests elsewhere skip on it
test_that("stan compiles", {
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

test_that("every script's MIX_DATA default is outside the repo", {
  withr::local_envvar(MIX_DATA = NA)
  dir <- testthat::test_path("..", "..", "..")
  repo <- normalizePath(file.path(dir, ".."), winslash = "/")
  # the default each script of r/ itself assigns, evaluated with the variable unset
  default_of <- function(file) {
    for (e in parse(file, keep.source = FALSE)) {
      if (is.call(e) && identical(e[[1]], as.name("<-")) && tolower(as.character(e[[2]])[1]) == "mix_data") {
        return(eval(e[[3]], baseenv()))
      }
    }
    NULL
  }
  scripts <- list.files(dir, pattern = "[.]R$", full.names = TRUE)
  skip_if(!length(scripts), "the scripts of r/ are not beside the package")
  defaults <- unlist(lapply(stats::setNames(scripts, basename(scripts)), default_of))
  expect_true(all(c("_targets.R", "mc.R", "mc_streams.R", "pilot.R") %in% names(defaults)))
  for (d in defaults) {
    expect_true(nzchar(d))
    expect_false(startsWith(tolower(normalizePath(d, winslash = "/", mustWork = FALSE)), tolower(repo)))
  }
})
