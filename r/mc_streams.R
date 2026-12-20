# The two streams of Task 12's full run (rulings R84 and R87), each calling r/mc.R:
#
#   Rscript mc_streams.R fast  --start-epoch <s> [--workers 5] [--hours 12]
#   Rscript mc_streams.R bayes --start-epoch <s> [--hours 12]
#   (for a trial: [--scenarios a,f] [--reps 100] [--journey-people 200000]; MIX_DATA sets the root)
#
# Both count the wall-clock mark from --start-epoch, the start of the full run (seconds since 1970).
#
# fast (R87): A1, A6, A7, A9, G1, G3, G4 and M1 (no geo methods in f, R86) on 100 reps of each of
#   scenarios a to f, in that order, worlds written inside the workers (--generate). --workers stays
#   at most 8 so that 4 of the 12 threads are free for the Bayesian stream. After scenario a, if its
#   measured rate projects the remaining scenarios past the mark, the reps are cut to the count that
#   fits, the same in every scenario, never below 50 (below 50 the stream stops and says so).
# bayes (R84, order amended by R88): M5 and M6 only, both shape sets with loo stacking (R19), one
#   fit at a time (4 chains). Order: a reps 2 to 4 (reps 0 and 1 are the quick run's); then the f
#   reps 0 to 9 (M5 only: f has no geo tests, R86) as soon as each is ready; then b pairs, reps 0 to
#   9, until the mark, an f rep going first whenever one is ready. A rep is ready once the fast
#   stream has checkpointed and cleaned it (M6 needs its G4; no two processes in one rep); the stream
#   then writes its world again (same seed, same world). A rep starts (M5 and M6 as a pair) only if
#   it can end before the mark, judged from the rolling mean of the last 3 fits of each method
#   (from the checkpoints, by time written; f's fits apart, as they are about a tenth of a or b's;
#   the quick run's fits and the f trial seed them) plus the rolling mean of the time a rep spends
#   outside its fits. A fit is never killed. A fit that errors (rather than failing the rule) stops
#   the stream. A restarted stream keeps the items of its state file.
#
# Each stream logs to $MIX_DATA/mc/logs and keeps its state in $MIX_DATA/mc/streams/<stream>.json.

args <- commandArgs(trailingOnly = TRUE)
STREAM <- args[1]
if (!STREAM %in% c("fast", "bayes")) stop("first argument: fast or bayes")
arg <- function(name, default = NULL) {
  i <- match(name, args)
  if (is.na(i)) default else args[i + 1]
}
START <- as.numeric(arg("--start-epoch", NA))
if (is.na(START)) stop("--start-epoch is required")
HOURS <- as.numeric(arg("--hours", "12"))
MARK <- START + HOURS * 3600
WORKERS <- as.integer(arg("--workers", "5"))
SCENARIOS <- strsplit(arg("--scenarios", "a,b,c,d,e,f"), ",")[[1]]
REPS <- as.integer(arg("--reps", "100"))
PEOPLE <- arg("--journey-people", "200000")
if (WORKERS > 8) stop("--workers above 8 would leave fewer than 4 threads for the Bayesian stream (R87)")
MIX_DATA <- Sys.getenv("MIX_DATA", file.path(Sys.getenv("USERPROFILE", Sys.getenv("HOME")), "data",
                                             "marketing-measurement"))
ROOT <- file.path(MIX_DATA, "mc")
LOGS <- file.path(ROOT, "logs")
STATE <- file.path(ROOT, "streams")
dir.create(LOGS, recursive = TRUE, showWarnings = FALSE)
dir.create(STATE, recursive = TRUE, showWarnings = FALSE)
RSCRIPT <- file.path(R.home("bin"), "Rscript")
FAST <- c("A1", "A6", "A7", "A9", "G1", "G3", "G4", "M1")
NO_GEO <- "f"                                          # ruling R86
FLOOR <- 50L                                           # ruling R87

now <- function() as.numeric(Sys.time())
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")
say <- function(...) {
  line <- sprintf("[%s, %.2f h] %s", stamp(), (now() - START) / 3600, sprintf(...))
  message(line)
  cat(line, "\n", sep = "", file = file.path(LOGS, paste0("stream_", STREAM, ".log")), append = TRUE)
}
save_state <- function(x) {
  jsonlite::write_json(x, file.path(STATE, paste0(STREAM, ".json")), auto_unbox = TRUE, pretty = TRUE,
                       digits = NA, null = "null", na = "null")
}
rep_dir <- function(s, r) file.path(ROOT, s, sprintf("rep_%03d", r))
has_ckpt <- function(s, r, m) file.exists(file.path(rep_dir(s, r), "est", paste0(m, ".rds")))
fast_methods <- function(s) if (s %in% NO_GEO) setdiff(FAST, c("G1", "G3", "G4")) else FAST
mc <- function(log, ...) {
  a <- c("mc.R", ..., "--root", ROOT, "--out", file.path(ROOT, "stream_out"), "--journey-people", PEOPLE, "--no-score")
  system2(RSCRIPT, a, stdout = paste0(log, ".out"), stderr = log)
}

# ---------------------------------------------------------------- fast stream (R87)

if (STREAM == "fast") {
  state <- list(start_epoch = START, mark_epoch = MARK, workers = WORKERS, reps = REPS, scenarios = list())
  for (s in SCENARIOS) {
    done_before <- sum(vapply(0:(state$reps - 1L), function(r) all(vapply(fast_methods(s), has_ckpt, TRUE, s = s, r = r)),
                              logical(1)))
    t0 <- now()
    say("fast %s: reps 0 to %d (%d already checkpointed), %d workers", s, state$reps - 1L, done_before, WORKERS)
    status <- mc(file.path(LOGS, sprintf("fast_%s.log", s)), "--scenario", s, "--reps", state$reps,
                 "--bayes-reps", "0", "--workers", WORKERS, "--generate", "--resume")
    secs <- now() - t0
    state$scenarios[[s]] <- list(reps = state$reps, computed = state$reps - done_before, seconds = secs,
                                 status = status, ended = stamp())
    say("fast %s: exit %s, %.0f s for %d reps", s, status, secs, state$reps - done_before)
    if (status != 0) {
      save_state(state)
      stop("fast stream: mc.R failed on scenario ", s)
    }
    if (s == SCENARIOS[1] && length(SCENARIOS) > 1) {
      rate <- secs / max(1, state$reps - done_before)
      left <- MARK - now()
      need <- (length(SCENARIOS) - 1) * state$reps * rate
      state$rate_a_s_per_rep <- rate
      if (need > left) {
        n <- as.integer(floor(left / ((length(SCENARIOS) - 1) * rate)))
        state$cut <- list(reason = sprintf("scenario %s ran %.1f s a rep: %d more scenarios of %d reps need %.1f h, %.1f h left",
                                           s, rate, length(SCENARIOS) - 1, state$reps, need / 3600, left / 3600), reps = n)
        if (n < FLOOR) {
          state$needs_context <- sprintf("the fast part cannot reach %d reps inside %g h (%d fit)", FLOOR, HOURS, n)
          save_state(state)
          say("STOP: %s", state$needs_context)
          quit(save = "no", status = 3)
        }
        state$reps <- n
        say("cut: fast reps to %d in every scenario (%s)", n, state$cut$reason)
      }
    }
    save_state(state)
  }
  state$ended <- stamp()
  save_state(state)
  say("fast stream done")
}

# ---------------------------------------------------------------- Bayesian stream (R84, R88)

if (STREAM == "bayes") {
  seed_fits <- list(M5 = c(2423.14, 2419.30), M6 = c(2690.23, 2689.62), M5_f = 292)   # quick run, f trial
  roll <- function(x) mean(utils::tail(x, 3))
  fit_times <- function(m, small) {
    sc <- if (small) NO_GEO else c("a", "b")
    f <- unlist(lapply(sc, function(s) Sys.glob(file.path(ROOT, s, "rep_*", "est", paste0(m, ".rds")))))
    f <- f[order(file.mtime(f))]
    x <- vapply(f, function(p) as.numeric(readRDS(p)$seconds), 0)
    c(seed_fits[[if (small) paste0(m, "_f") else m]], unname(x))
  }
  state_file <- file.path(STATE, "bayes.json")
  old <- if (file.exists(state_file)) jsonlite::read_json(state_file) else NULL
  state <- list(start_epoch = START, mark_epoch = MARK, items = if (is.null(old)) list() else old$items,
                restarts = c(if (!is.null(old)) old$restarts, stamp()))
  outside <- c(90, vapply(state$items, function(it) as.numeric(it$outside_s %||% NA_real_), 0))
  outside <- outside[!is.na(outside)]
  methods_for <- function(s) if (s %in% NO_GEO) "M5" else c("M5", "M6")
  done <- function(s, r) all(vapply(methods_for(s), has_ckpt, TRUE, s = s, r = r))
  ready <- function(s, r) all(vapply(fast_methods(s), has_ckpt, TRUE, s = s, r = r)) &&
    !file.exists(file.path(rep_dir(s, r), "mixmarts.duckdb"))
  projected <- function(s) sum(vapply(methods_for(s), function(m) roll(fit_times(m, s %in% NO_GEO)), 0)) + roll(outside)
  todo <- function() {
    q <- rbind(data.frame(s = "a", r = 2:4), data.frame(s = "f", r = 0:9), data.frame(s = "b", r = 0:9))
    q <- q[q$s %in% SCENARIOS, ]
    q[!mapply(done, q$s, q$r), , drop = FALSE]
  }
  repeat {
    q <- todo()
    if (!nrow(q)) {
      say("queue empty")
      break
    }
    # a reps in order first; then a ready f rep; then the next b rep (in order)
    a_left <- q[q$s == "a", ]
    cand <- if (nrow(a_left)) a_left[1, ] else rbind(q[q$s %in% NO_GEO, ], q[q$s == "b", ][1, ])
    cand <- cand[!is.na(cand$r), , drop = FALSE]
    fits <- vapply(cand$s, function(s) now() + projected(s) <= MARK, logical(1))
    ok <- mapply(ready, cand$s, cand$r) & fits
    if (!any(fits)) {
      state$stopped <- sprintf("no rep left can end before the mark (%s); %.0f s to the mark",
                               paste(sprintf("%s rep %d %.0f s", cand$s, cand$r, vapply(cand$s, projected, 0)),
                                     collapse = ", "), MARK - now())
      say("stop: %s", state$stopped)
      break
    }
    if (!any(ok)) {
      Sys.sleep(60)
      next
    }
    s <- cand$s[ok][1]
    r <- cand$r[ok][1]
    ms <- methods_for(s)
    est <- projected(s)
    t0 <- now()
    say("bayes %s rep %d: %s start (projected %.0f s, %.0f s to the mark)", s, r, paste(ms, collapse = " and "),
        est, MARK - now())
    status <- mc(file.path(LOGS, sprintf("bayes_%s_%03d.log", s, r)), "--scenario", s, "--reps", "1", "--start", r,
                 "--bayes-reps", "10", "--methods", paste(ms, collapse = ","), "--generate", "--resume")
    wall <- now() - t0
    item <- list(scenario = s, rep = r, methods = ms, started = format(as.POSIXct(t0, origin = "1970-01-01")),
                 projected_s = est, wall_s = wall, status = status)
    errors <- character()
    fit_s <- 0
    for (m in ms) {
      if (!has_ckpt(s, r, m)) {
        errors <- c(errors, paste(m, "has no checkpoint"))
        next
      }
      ck <- readRDS(file.path(rep_dir(s, r), "est", paste0(m, ".rds")))
      fit_s <- fit_s + ck$seconds
      item[[m]] <- list(seconds = ck$seconds, failed = ck$failed, error = ck$error)
      if (isTRUE(!is.na(ck$error %||% NA_character_))) errors <- c(errors, paste(m, "errored:", ck$error))
    }
    item$outside_s <- wall - fit_s
    outside <- c(outside, item$outside_s)
    state$items[[length(state$items) + 1]] <- item
    save_state(state)
    say("bayes %s rep %d: exit %s, %.0f s (%s)", s, r, status, wall,
        paste(vapply(ms, function(m) if (is.null(item[[m]])) paste(m, "none") else
          sprintf("%s %.0f s failed %s", m, item[[m]]$seconds, item[[m]]$failed), ""), collapse = "; "))
    if (status != 0 || length(errors)) {
      state$needs_context <- paste(c(sprintf("%s rep %d exit %s", s, r, status), errors), collapse = "; ")
      save_state(state)
      say("STOP: %s", state$needs_context)
      quit(save = "no", status = 3)
    }
  }
  state$ended <- stamp()
  save_state(state)
  say("bayes stream done")
}
