# Clean-room releases (spec 6.5). Person-level journeys stay inside the clean
# room; what leaves is an aggregate with at least k units per cell and Laplace
# noise on its counts (Dwork and Roth 2014). The unit is what the cell's `n`
# counts: journeys for path and channel-set cells, person-weeks for ghost cells. Each attribution method reads the
# aggregate it needs: path cells (Markov), channel-set cells (Shapley), channel
# credit (the rules and the conversion model), served and held-out cells (ghost
# holdout). Noise is added with sensitivity 1 per released count: one person
# moves one cell of a path or set histogram by one, and one conversion moves
# the credit of a rule by at most 1 in total over the channels. A person with
# several journeys, or the seven credits of the conversion model read as one
# query, would need a smaller epsilon per count; the release does not split
# the budget for them (stated on the page as a limit). The k threshold is
# applied to true counts, as clean rooms do, and is not itself differentially
# private.

# Run `expr` with the random stream seeded, leaving the caller's stream as it was.
with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (had) assign(".Random.seed", old, envir = globalenv())
          else rm(".Random.seed", envir = globalenv()), add = TRUE)
  set.seed(seed)
  expr
}

#' Laplace noise of scale 1 / epsilon on counts (sensitivity 1).
#'
#' Returns `x` plus noise, unrounded and unclamped so the noise has its exact
#' variance 2 / epsilon^2; callers round and clamp at zero after (post-processing
#' keeps the guarantee). `epsilon = Inf` returns `x` unchanged. The seed fixes the
#' draw without touching the caller's random stream.
dp_counts <- function(x, epsilon, seed) {
  if (!is.numeric(epsilon) || length(epsilon) != 1 || is.na(epsilon) || epsilon <= 0) {
    stop("epsilon must be one positive number (Inf for no noise)")
  }
  if (is.infinite(epsilon)) return(x)
  u <- with_seed(seed, stats::runif(length(x), -0.5, 0.5))
  x - sign(u) * log(1 - 2 * abs(u)) / epsilon
}

#' Drop the cells with fewer than k people.
#'
#' `agg` needs a column `n`, the people in each cell. Returns the kept rows in
#' their order, with attribute `suppressed` = list(cells, people) dropped.
k_anon <- function(agg, k = 50) {
  if (!"n" %in% names(agg)) stop("k_anon needs a column `n` with the people in each cell")
  small <- agg$n < k
  out <- agg[!small, , drop = FALSE]
  attr(out, "suppressed") <- list(cells = sum(small), people = sum(agg$n[small]))
  out
}

#' Release cells of journeys: at least k units per cell, noisy counts.
#'
#' `cells` has one row per cell (a path or a channel set) and the count columns
#' `counts` (default conversions and nulls of path cells). People per cell are
#' the column `n` when the cells have one (ghost cells: person-weeks), else the
#' sum of the counts (path and set cells: journeys). Kept counts get Laplace noise (epsilon, sensitivity 1),
#' are rounded and floored at 0 (a released count is not negative; the floor
#' lifts the mean of cells whose count is small next to 1 / epsilon). Attribute `suppressed` as in [k_anon()].
release_cells <- function(cells, k = 50, epsilon = Inf, seed = 1,
                          counts = c("total_conversions", "total_null")) {
  own_n <- "n" %in% names(cells)
  if (!own_n) cells$n <- rowSums(as.matrix(cells[, counts, drop = FALSE]))
  kept <- k_anon(cells, k)
  sup <- attr(kept, "suppressed")
  for (i in seq_along(counts)) {
    v <- dp_counts(as.numeric(kept[[counts[i]]]), epsilon, seed + i - 1)
    kept[[counts[i]]] <- if (is.infinite(epsilon)) v else pmax(round(v), 0)
  }
  if (!own_n) kept$n <- NULL
  attr(kept, "suppressed") <- sup
  kept
}

#' Release a channel credit estimate from the clean room.
#'
#' `people` (named by channel) counts the people behind each channel's credit:
#' a channel with fewer than k is suppressed (value 0, with a note); the others
#' get Laplace noise (epsilon, sensitivity 1), not floored: credit may be signed
#' (a conversion model's removal credit) and flooring would bias small channels
#' upward. `lo`/`hi` become NA: the sampling interval of the raw estimate does
#' not describe the release. A kept channel's own note stays before the release's.
release_credit <- function(est, people, k = 50, epsilon = Inf, seed = 1) {
  n <- unname(people[est$channel])
  n[is.na(n)] <- 0
  small <- n < k
  v <- dp_counts(est$value, epsilon, seed)
  est$value <- ifelse(small, 0, v)
  est$lo <- NA_real_
  est$hi <- NA_real_
  tag <- sprintf("clean-room release, k %g, epsilon %s", k, format(epsilon))
  est$note <- ifelse(small, sprintf("suppressed: %d people, fewer than %g; %s", as.integer(n), k, tag),
                     ifelse(is.na(est$note) | est$note == "", tag, paste0(est$note, "; ", tag)))
  est
}
