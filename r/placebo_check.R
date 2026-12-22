# Placebo check of the geo estimators before the second pilot run.
#
# Usage, after `python -X utf8 -m scripts.pilot_world --reps 20` in the repo root:
#   cd r && Rscript placebo_check.R
#
# G3 and G4 run on the no-test (base) world of every rep, so the true lift is
# zero and the mean estimate is the bias. Two designs, both with RS out of the
# donors:
#   (a) the first run's fixed UFs (CE, PB, PA, GO, ES, SC), for the page: it
#       separates the effect of removing RS from the effect of the draw;
#   (b) the UFs drawn for each rep (scripts/pilot_world.py).
# (b) is scored against the limits the gate will apply: |mean bias| below 0.20 of
# the mean true social lift of the drawn cells and below 0.20 of the mean 95%
# half-width. If both G3 and G4 break either limit, the second run stops before
# any Stan fit. Writes ../results/pilot_placebo.json; each rep is saved under
# $MIX_DATA/pilot/run2/placebo.

suppressPackageStartupMessages(pkgload::load_all("mixfit", quiet = TRUE))

mix_data <- Sys.getenv("MIX_DATA", file.path(Sys.getenv("USERPROFILE"), "data", "marketing-measurement"))
root <- file.path(mix_data, "pilot", "run2")
repo <- normalizePath("..", winslash = "/")
truth <- jsonlite::read_json(file.path(root, "pilot_truth.json"), simplifyVector = FALSE)
RUN1_UFS <- c("CE", "PB", "PA", "GO", "ES", "SC")
LIMIT <- 0.20
out_dir <- file.path(root, "placebo")
dir.create(out_dir, showWarnings = FALSE)

say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")

placebo_test <- function(ufs, rep_test) {
  list(test_id = "placebo", channel = rep_test$channel, ufs = ufs, start = rep_test$start,
       end = rep_test$end, scale = 0, exclude_donors = unlist(rep_test$exclude_donors))
}

rows <- list()
for (x in truth$reps) {
  file <- file.path(out_dir, sprintf("rep_%02d.rds", x$rep))
  if (!file.exists(file)) {
    social <- Filter(function(t) t$channel == "social", x$tests)[[1]]
    base <- read_panel(file.path(root, sprintf("rep_%02d", x$rep), "base"))
    one <- lapply(c(a = "fixed", b = "drawn"), function(v) {
      ufs <- if (v == "fixed") RUN1_UFS else unlist(social$ufs)
      t <- placebo_test(ufs, social)
      e <- rbind(geo_sc(base, t), geo_asc(base, t))
      data.frame(rep = x$rep, variant = v, method = e$method, value = e$value, lo = e$lo, hi = e$hi,
                 ufs = paste(ufs, collapse = " "),
                 social_lift = if (v == "drawn") x$geo_lift[["T2_social_off"]] else NA_real_)
    })
    saveRDS(do.call(rbind, one), file)
  }
  rows[[length(rows) + 1]] <- readRDS(file)
  say("rep", x$rep, "done")
}
d <- do.call(rbind, rows)

mean_mcse <- function(v) list(mean = mean(v), mcse = stats::sd(v) / sqrt(length(v)), n = length(v))

score <- function(variant, method) {
  e <- d[d$variant == variant & d$method == method, ]
  half <- (e$hi - e$lo) / 2
  s <- list(n_reps = nrow(e), mean_lift_no_test = mean_mcse(e$value),
            covers_zero = sum(e$lo <= 0 & 0 <= e$hi), mean_half_width = mean(half),
            by_rep = data.frame(rep = e$rep, ufs = e$ufs, value = e$value, lo = e$lo, hi = e$hi))
  if (variant == "drawn") {
    lift <- mean(e$social_lift)
    bias <- abs(mean(e$value))
    s$mean_true_social_lift <- lift
    s$bias_over_social_lift <- bias / lift
    s$bias_over_half_width <- bias / mean(half)
    s$within_social_limit <- bias < LIMIT * lift
    s$within_half_width_limit <- bias < LIMIT * mean(half)
    s$breaks_a_limit <- !(s$within_social_limit && s$within_half_width_limit)
  }
  s
}

res <- list(
  check = "placebo on the no-test worlds, before the second pilot run",
  limit = LIMIT,
  reps = length(truth$reps),
  fixed_ufs = RUN1_UFS,
  excluded_from_donors = unlist(truth$reps[[1]]$tests[[1]]$exclude_donors),
  a_fixed = list(G3 = score("fixed", "G3"), G4 = score("fixed", "G4")),
  b_drawn = list(G3 = score("drawn", "G3"), G4 = score("drawn", "G4"))
)
res$stop <- res$b_drawn$G3$breaks_a_limit && res$b_drawn$G4$breaks_a_limit
jsonlite::write_json(res, file.path(repo, "results", "pilot_placebo.json"), auto_unbox = TRUE,
                     digits = NA, pretty = TRUE)
for (v in c("a_fixed", "b_drawn")) for (m in c("G3", "G4")) {
  s <- res[[v]][[m]]
  say(v, m, sprintf("mean %.0f (mcse %.0f), covers 0 in %d of %d, half-width %.0f", s$mean_lift_no_test$mean,
                    s$mean_lift_no_test$mcse, s$covers_zero, s$n_reps, s$mean_half_width),
      if (v == "b_drawn") sprintf("; bias/social lift %.3f, bias/half-width %.3f", s$bias_over_social_lift,
                                  s$bias_over_half_width) else "")
}
say(if (res$stop) "STOP: both G3 and G4 break a limit" else "placebo check passes: go on")
