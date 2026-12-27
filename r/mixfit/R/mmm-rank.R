# Ranking of the shape sets of a Stan MMM on held-out weeks (rank_shapes), with the fast
# non-Bayesian fit it scores them by. The grid and its constants are in mmm.R.

truth_columns_error <- function(found) {
  stop(structure(class = c("truth_columns", "error", "condition"), list(
    message = paste0("the shape ranking reads observed data only; the panel has truth columns: ",
                     paste(found, collapse = ", ")),
    call = NULL)))
}

#' Rank shape sets of a Stan MMM on held-out weeks.
#'
#' Observed data only: a panel with truth or hidden-state columns is an error.
#' The last `holdout` weeks of the fit window are held out. For a shape set,
#' a fast non-Bayesian fit of the model's mean (log base with UF levels,
#' trend, Fourier terms, events, promotion and controls; one nonnegative media
#' coefficient per channel, pooled over UFs) minimises the squared error over
#' the earlier weeks, each UF's error relative to its mean sales; the set is
#' scored by the root mean squared relative error on the held-out weeks.
#'
#' The full product of the grid (27 options per channel, 27^C sets) is too
#' big, so the search is coordinate-wise: every channel starts at
#' SHAPE_START; in each cycle each channel in turn tries its 27 options with
#' the other channels fixed and keeps the best; cycles stop when one changes
#' nothing, or after `max_cycles`. Returns every set evaluated, best first:
#' `label`, `heldout_rmse` and `shapes` (a list of tibbles).
rank_shapes <- function(panel, spec, fit_end = FIT_END, holdout = HOLDOUT_WEEKS, grid = SHAPE_GRID,
                        max_cycles = 4L) {
  found <- c(intersect(names(panel), TRUTH_COLUMNS), grep(TRUTH_PATTERN, names(panel), value = TRUE))
  if (length(found) > 0) truth_columns_error(unique(found))
  dat <- mmm_data(panel, spec, fit_end)
  channels <- dat$meta$channels
  C <- length(channels)
  options <- expand.grid(decay = grid$decay, kappa = grid$kappa, slope = grid$slope)
  start <- which(options$decay == SHAPE_START[["decay"]] & options$kappa == SHAPE_START[["kappa"]] &
                   options$slope == SHAPE_START[["slope"]])
  if (length(start) != 1) stop("SHAPE_START is not on the grid")
  prep <- fast_prep(dat, holdout)
  curves <- lapply(seq_len(C), function(c) {
    w <- dat$stan$xbar[c, prep$uf_of]
    lapply(seq_len(nrow(options)), function(j) {
      w * media_curve(dat, c, options$decay[j], options$kappa[j], options$slope[j])
    })
  })
  seen <- new.env(parent = emptyenv())
  score <- function(idx) {
    key <- paste(idx, collapse = "-")
    if (is.null(seen[[key]])) {
      M <- vapply(seq_len(C), function(c) curves[[c]][[idx[c]]], numeric(prep$N))
      assign(key, fast_fit(prep, matrix(M, prep$N, C)), envir = seen)
    }
    seen[[key]]
  }
  cur <- rep(start, C)
  score(cur)
  cycles <- 0L
  repeat {
    cycles <- cycles + 1L
    changed <- FALSE
    for (c in seq_len(C)) {
      errs <- vapply(seq_len(nrow(options)), function(j) {
        idx <- cur
        idx[c] <- j
        score(idx)
      }, numeric(1))
      best <- which.min(errs)
      if (errs[best] < errs[cur[c]] - 1e-12) {
        cur[c] <- best
        changed <- TRUE
      }
    }
    if (!changed || cycles >= max_cycles) break
  }
  keys <- ls(seen)
  rows <- lapply(keys, function(key) {
    idx <- as.integer(strsplit(key, "-", fixed = TRUE)[[1]])
    sh <- tibble::tibble(channel = channels, decay = options$decay[idx], kappa = options$kappa[idx],
                         slope = options$slope[idx])
    list(label = shape_label(sh), heldout_rmse = seen[[key]], shapes = sh)
  })
  out <- tibble::tibble(label = vapply(rows, `[[`, "", "label"),
                        heldout_rmse = vapply(rows, `[[`, 0, "heldout_rmse"),
                        shapes = lapply(rows, `[[`, "shapes"))
  out <- out[order(out$heldout_rmse, out$label), ]
  attr(out, "cycles") <- cycles
  attr(out, "holdout_weeks") <- holdout
  out
}

# Design of the fast fit: long (UF-major) response, UF of each row, base
# design matrix and the train / held-out split by week.
fast_prep <- function(dat, holdout) {
  s <- dat$stan
  U <- s$U
  T <- s$T
  if (holdout >= T - 26) stop("too few weeks before the held-out weeks")
  uf_of <- rep(seq_len(U), each = T)
  t_of <- rep(seq_len(T), times = U)
  ctrl <- if (s$P > 0) vapply(s$ctrl, function(m) as.vector(t(m)), numeric(U * T)) else NULL
  X <- cbind(diag(U)[uf_of, , drop = FALSE], s$trend[t_of], s$fourier[t_of, , drop = FALSE],
             s$holidays[t_of, , drop = FALSE], s$promo[t_of], ctrl)
  y <- unlist(s$y, use.names = FALSE)
  train <- t_of <= T - holdout
  X <- X[, colSums(X[train, , drop = FALSE]^2) > 0, drop = FALSE]  # terms absent before the held-out weeks
  list(N = U * T, uf_of = uf_of, X = X, y = y, size = s$size[uf_of], train = train,
       spend = s$spend)
}

# Fast fit at one shape set: M (N x C) is xbar times the media curve. Least
# squares, each row's error over its UF's mean sales, with the media
# coefficients kept nonnegative (Levenberg-Marquardt). Returns the
# root mean squared relative error on the held-out weeks.
fast_fit <- function(prep, M) {
  tr <- prep$train
  X <- prep$X[tr, , drop = FALSE]
  y <- prep$y[tr]
  s <- prep$size[tr]
  Mt <- M[tr, , drop = FALSE]
  k <- ncol(X)
  C <- ncol(M)
  b0 <- prep$spend / colSums(M)                    # every channel at iROAS 1
  z <- log(pmax(y - as.vector(Mt %*% b0), 0.5 * y))
  th0 <- qr.coef(qr(X), z)
  th0[is.na(th0)] <- 0
  resid <- function(p) {
    (y - exp(as.vector(X %*% p[seq_len(k)])) - as.vector(Mt %*% p[k + seq_len(C)])) / s
  }
  # Levenberg-Marquardt steps, the media coefficients kept >= 0: a coefficient
  # at 0 whose gradient points below 0 stays out of the step (active set)
  p <- c(th0, b0)
  r <- resid(p)
  sse <- sum(r^2)
  lambda <- 1e-3
  for (it in seq_len(200)) {
    e <- exp(as.vector(X %*% p[seq_len(k)]))
    J <- cbind(X * (e / s), Mt / s)
    A <- crossprod(J)
    g <- as.vector(crossprod(J, r))
    free <- c(rep(TRUE, k), p[k + seq_len(C)] > 0 | g[k + seq_len(C)] > 0)
    Af <- A[free, free, drop = FALSE]
    accepted <- FALSE
    repeat {
      step <- tryCatch(solve(Af + lambda * diag(diag(Af)), g[free]), error = function(e) NULL)
      if (!is.null(step)) {
        q <- p
        q[free] <- p[free] + step
        q[k + seq_len(C)] <- pmax(q[k + seq_len(C)], 0)
        rq <- resid(q)
        sq <- sum(rq^2)
        if (is.finite(sq) && sq < sse) {
          accepted <- TRUE
          break
        }
      }
      lambda <- lambda * 10
      if (lambda > 1e10) break
    }
    if (!accepted) break
    gain <- (sse - sq) / sse
    p <- q
    r <- rq
    sse <- sq
    lambda <- max(lambda / 10, 1e-9)
    if (gain < 1e-9) break
  }
  ho <- !tr
  r <- (prep$y[ho] - exp(as.vector(prep$X[ho, , drop = FALSE] %*% p[seq_len(k)])) -
          as.vector(M[ho, , drop = FALSE] %*% p[k + seq_len(C)])) / prep$size[ho]
  sqrt(mean(r^2))
}
