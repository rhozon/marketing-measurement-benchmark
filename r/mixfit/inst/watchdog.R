# Wall-clock watchdog of a CmdStan fit, run as its own R process by fit_mmm().
#
#   Rscript watchdog.R <parent pid> <limit seconds> <executable name> <flag file>
#
# Sleeps for the limit, writes the flag file (so the parent knows the time ran
# out) and from then on kills, every second, any process named like the model
# executable among the descendants of the parent R process. The loop covers a
# fit with more than one sampling stage. fit_mmm() kills the watchdog when the
# fit ends, in time or not.
args <- commandArgs(trailingOnly = TRUE)
parent <- as.integer(args[1])
limit <- as.numeric(args[2])
exe <- args[3]
flag <- args[4]
Sys.sleep(limit)
writeLines(sprintf("time limit of %.0f s reached", limit), flag)
repeat {
  handle <- tryCatch(ps::ps_handle(parent), error = function(e) NULL)
  if (is.null(handle) || !isTRUE(tryCatch(ps::ps_is_running(handle), error = function(e) FALSE))) break
  kids <- tryCatch(ps::ps_children(handle, recursive = TRUE), error = function(e) list())
  kids <- Filter(function(k) isTRUE(tryCatch(ps::ps_name(k) == exe, error = function(e) FALSE)), kids)
  for (k in kids) try(ps::ps_kill(k), silent = TRUE)
  Sys.sleep(1)
}
