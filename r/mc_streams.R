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
#   at most 8 so that 4 of the 12 threads are free for the Bayesian stream. After each scenario, if
#   its rate (its reps of this run) projects the remaining scenarios past the mark (a rep of f
#   counted at F_WEIGHT of one of a), the reps are cut to the count that fits, never below 50 (below
#   50 the stream stops and says so); the scenarios before the cut keep their 100 reps (R90). A
#   restarted stream resumes from the checkpoints.
# bayes (R84, order amended by R88, R89 and R91): M5 and M6 only, both shape sets with loo stacking (R19),
#   one fit at a time (4 chains). Order: a rep 2 (reps 0 and 1 are the quick run's); f reps 0 to 9
#   (M5 only: f has no geo tests, R86); a reps 3 and 4; then b pairs, reps 0 to 9. A rep is ready
#   once the fast stream has checkpointed and cleaned it (M6 needs its G4; no two processes in one
#   rep); the stream then writes its world again (same seed, same world). A rep starts (M5 and M6 as
#   a pair) only if it can end before the mark, judged from the rolling mean of the last 3 fits of
#   each method (f's fits apart) plus that of the time a rep spends outside its fits. While the fast
#   stream runs, the fits are those of this run, beside it; once it has ended, this run's fits run
#   alone, the quick run's (and the f trial's) until one exists (R89). A rep that cannot end before
#   the mark is passed over for a later, shorter one. An f rep runs only if a rep 3's pair, projected
#   after it, still ends before the mark; otherwise, if a rep 3 can still start, the rest of f is
#   skipped (R91). A fit is never killed. A fit that errors (rather than failing the rule) stops the
#   stream. A restarted stream keeps its state's items.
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
F_WEIGHT <- 0.4    # a rep of f against one of a in the fast part: no geo methods (f's first 10 reps took 148 s
                   # each on one worker beside the stream's 5 workers, which took about 440 s a rep each)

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
DRY <- "--dry" %in% args                               # trials: log the mc.R call, run nothing
mc <- function(log, ...) {
  a <- c("mc.R", ..., "--root", ROOT, "--out", file.path(ROOT, "stream_out"), "--journey-people", PEOPLE, "--no-score")
  if (DRY) return(say("dry: Rscript %s", paste(a, collapse = " ")) %||% 0L)
  system2(RSCRIPT, a, stdout = paste0(log, ".out"), stderr = log)
}

# ---------------------------------------------------------------- fast stream (R87)

if (STREAM == "fast") {
  prev_file <- file.path(STATE, "fast.json")
  state <- list(start_epoch = START, mark_epoch = MARK, workers = WORKERS, reps = REPS, scenarios = list(),
                previous_runs = if (file.exists(prev_file)) {
                  old <- jsonlite::read_json(prev_file)
                  c(old$previous_runs, list(old[setdiff(names(old), "previous_runs")]))
                })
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
    rest <- SCENARIOS[seq_along(SCENARIOS) > match(s, SCENARIOS)]
    if (length(rest)) {
      # after each scenario, its rate: the span of the last checkpoints (M1) written in this run over
      # their count, start and drain included, as the next scenario has them too (its last 20 reps
      # run faster than the rest, so a tail alone projects short)
      t <- sort(as.numeric(file.mtime(Sys.glob(file.path(ROOT, s, "rep_*", "est", "M1.rds")))))
      t <- t[t >= START]
      rate <- if (length(t) > 1) (t[length(t)] - t[1]) / (length(t) - 1) else secs / max(1, state$reps - done_before)
      weight <- ifelse(rest %in% NO_GEO, F_WEIGHT, 1)
      need_n <- function(n) sum(vapply(seq_along(rest), function(k) {
        left_k <- sum(!vapply(0:(n - 1L), function(r) all(vapply(fast_methods(rest[k]), has_ckpt, TRUE, s = rest[k], r = r)),
                              logical(1)))
        left_k * rate * weight[k]
      }, 0))
      left <- MARK - now()
      need <- need_n(state$reps)
      state$projection <- sprintf("%s: %.1f s a rep over its %d reps of this run; the rest need %.1f h, %.1f h left",
                                  s, rate, length(t), need / 3600, left / 3600)
      state$projections[[s]] <- list(rate_s_per_rep = rate, text = state$projection)
      say("projection: %s", state$projection)
      if (need > left) {
        n <- state$reps
        while (n > FLOOR && need_n(n) > left) n <- n - 1L
        state$cut <- list(reason = state$projection, reps = n)
        if (need_n(n) > left) {
          state$needs_context <- sprintf("the fast part cannot reach %d reps inside %g h (%s)", FLOOR, HOURS, state$projection)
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
  seed_fits <- list(M5 = c(2423.14, 2419.30), M6 = c(2690.23, 2689.62), M5_f = 292)   # quick run, f trial (alone)
  roll <- function(x) mean(utils::tail(x, 3))
  # the fast stream's end (seconds since 1970), NA while it runs
  fast_end <- function() {
    f <- file.path(STATE, "fast.json")
    e <- if (file.exists(f)) jsonlite::read_json(f)$ended
    if (is.null(e)) NA_real_ else as.numeric(as.POSIXct(e, format = "%Y-%m-%d %H:%M:%S"))
  }
  # This run's fits of method m (f's apart: small), from the checkpoints, by time written
  run_fits <- function(m, small) {
    sc <- if (small) NO_GEO else c("a", "b")
    f <- unlist(lapply(sc, function(s) Sys.glob(file.path(ROOT, s, "rep_*", "est", paste0(m, ".rds")))))
    f <- f[order(file.mtime(f))]
    secs <- unname(vapply(f, function(p) as.numeric(readRDS(p)$seconds), 0))
    begin <- as.numeric(file.mtime(f)) - secs
    list(secs = secs[begin >= START], begin = begin[begin >= START])
  }
  # R89: while the fast stream runs, a fit is projected from this run's fits measured beside it (none
  # yet: the alone time scaled by the slowdown this run measured on a's fits); once it has ended,
  # from this run's fits started after its end, the quick run's until one exists
  fit_times <- function(m, small, solo) {
    seed <- seed_fits[[if (small) paste0(m, "_f") else m]]
    x <- run_fits(m, small)
    if (solo) {
      e <- fast_end()
      own <- if (is.na(e)) numeric() else x$secs[x$begin >= e]
      return(if (length(own)) own else seed)
    }
    if (length(x$secs)) return(x$secs)
    big <- unlist(lapply(c("M5", "M6"), function(k) run_fits(k, FALSE)$secs / mean(seed_fits[[k]])))
    seed * if (length(big)) mean(big) else 1
  }
  state_file <- file.path(STATE, "bayes.json")
  old <- if (file.exists(state_file)) jsonlite::read_json(state_file) else NULL
  state <- list(start_epoch = START, mark_epoch = MARK, items = if (is.null(old)) list() else old$items,
                restarts = c(if (!is.null(old)) old$restarts, stamp()))
  # time a rep spends outside its fits (world written again, the R8 cleanup), f's apart
  outside_of <- function(small) {
    x <- vapply(state$items, function(it) if ((it$scenario %in% NO_GEO) == small) as.numeric(it$outside_s %||% NA) else NA_real_, 0)
    x <- x[!is.na(x)]
    if (length(x)) x else 90
  }
  methods_for <- function(s) if (s %in% NO_GEO) "M5" else c("M5", "M6")
  done <- function(s, r) all(vapply(methods_for(s), has_ckpt, TRUE, s = s, r = r))
  ready <- function(s, r) all(vapply(fast_methods(s), has_ckpt, TRUE, s = s, r = r)) &&
    !file.exists(file.path(rep_dir(s, r), "mixmarts.duckdb"))
  projected <- function(s, solo = !is.na(fast_end())) {
    small <- s %in% NO_GEO
    sum(vapply(methods_for(s), function(m) roll(fit_times(m, small, solo)), 0)) + roll(outside_of(small))
  }
  # R89: a rep 2 (running at the restart), f's M5 reps 0 to 9, a reps 3 and 4, then b pairs
  ORDER <- rbind(data.frame(s = "a", r = 2L), data.frame(s = "f", r = 0:9), data.frame(s = "a", r = 3:4),
                 data.frame(s = "b", r = 0:9))
  state$f_skipped <- old$f_skipped
  todo <- function() {
    q <- ORDER[ORDER$s %in% SCENARIOS, ]
    if (!is.null(state$f_skipped)) q <- q[!q$s %in% NO_GEO, ]
    q[!mapply(done, q$s, q$r), , drop = FALSE]
  }
  repeat {
    q <- todo()
    if (!nrow(q)) {
      say("queue empty")
      break
    }
    # the first rep in the order that can end before the mark (one that cannot is passed over for a
    # later, shorter one: an f rep); it waits until it is ready
    proj <- vapply(unique(q$s), projected, 0)
    fits <- now() + proj[q$s] <= MARK
    if (!any(fits)) {
      alone <- vapply(unique(q$s), projected, 0, solo = TRUE)
      if (is.na(fast_end()) && any(now() + alone <= MARK)) {
        Sys.sleep(60)    # beside the fast stream nothing fits, alone something would: wait for its end
        next
      }
      state$stopped <- sprintf("no rep left can end before the mark (%s); %.0f s to the mark",
                               paste(sprintf("%s %.0f s a rep", names(proj), proj), collapse = ", "), MARK - now())
      say("stop: %s", state$stopped)
      break
    }
    k <- which(fits)[1]
    # R91: an f rep runs only if a rep 3's pair, projected after it, still ends before the mark;
    # otherwise, if a rep 3 can still start now, the rest of f is skipped and a rep 3 goes next (M6
    # exists only on a)
    if (q$s[k] %in% NO_GEO && "a" %in% SCENARIOS && !done("a", 3L) && now() + projected("a") <= MARK &&
        now() + proj[["f"]] + projected("a") > MARK) {
      state$f_skipped <- list(reps = q$r[q$s %in% NO_GEO], at = stamp(),
                              reason = sprintf("f rep %d (%.0f s) then a rep 3 (%.0f s) would end %.0f s past the mark",
                                               q$r[k], proj[["f"]], projected("a"), now() + proj[["f"]] + projected("a") - MARK))
      save_state(state)
      say("skip: f reps %s (%s), ruling R91", paste(state$f_skipped$reps, collapse = ", "), state$f_skipped$reason)
      next
    }
    if (!ready(q$s[k], q$r[k])) {
      Sys.sleep(60)
      next
    }
    s <- q$s[k]
    r <- q$r[k]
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
