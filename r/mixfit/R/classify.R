# Campaign-name classification into channels by rules and by embeddings (spec 6.1, 6.7).
# No generative model: regular expressions, and nnet::multinom on e5 embeddings
# (computed in Python, scripts/embed_campaigns.py). The true labels are used only to
# train the multinom on the hand-labelled sample and to score the rest.

CLASS_CHANNELS <- c("tv", "video", "social", "retarget", "search_generic", "search_brand", "affiliate")

# Which channels each export can hold. The analyst knows the export a campaign came from.
PLATFORM_CHANNELS <- list(
  search = c("search_brand", "search_generic"),
  display = c("retarget", "video"),
  social = "social",
  affiliate = "affiliate",
  tv_grp = "tv"
)

# Rules as an analyst reads the tokens of a name, written from what the words mean and not
# tuned on the labels. A token that fits several channels lists all of them: the match then
# splits its weight between them, so it is less than certain.
CLASS_RULES <- list(
  list(pattern = "\\b(kw|keyword|exact|exata)\\b", channels = c("search_generic", "search_brand")),
  list(pattern = "\\bdsa\\b", channels = "search_generic"),
  list(pattern = "\\b(marca|brand)\\b", channels = "search_brand"),
  list(pattern = "\\b(rmkt|remarketing|retargeting|retarget|dinamico)\\b", channels = "retarget"),
  list(pattern = "\\b(lookalike|lal)\\b", channels = "social"),
  list(pattern = "\\bprospecting\\b", channels = c("social", "video", "search_generic")),
  list(pattern = "\\b(cupom|cupons|coupon|cashback|parceiro|parceiros|afiliado|afiliados)\\b", channels = "affiliate"),
  list(pattern = "\\b(15s|30s)\\b", channels = c("tv", "video")),
  list(pattern = "\\b(praca|nacional)\\b", channels = "tv")
)

# Lower case, utm prefix removed, every run of other characters one space.
clean_tokens <- function(x) {
  s <- sub("^utm[^a-z0-9]+campaign=", "", tolower(trimws(x)))
  trimws(gsub("[^a-z0-9]+", " ", s))
}

#' Rule scores: one row per name, one column per channel.
#'
#' Each rule that matches gives `1 / length(channels)` to each channel it lists.
regex_scores <- function(names) {
  s <- clean_tokens(names)
  sc <- matrix(0, length(s), length(CLASS_CHANNELS), dimnames = list(names, CLASS_CHANNELS))
  for (r in CLASS_RULES) {
    hit <- grepl(r$pattern, s, perl = TRUE)
    sc[hit, r$channels] <- sc[hit, r$channels] + 1 / length(r$channels)
  }
  sc
}

#' Classify campaign names by rules.
#'
#' Returns `tibble(name, channel, conf)`. The channel is the one with the largest rule score and
#' `conf` is its share of the total score: 1 when the matches agree on one channel, 0.5 when a
#' rule splits between two channels or two rules disagree evenly, and so on. A name no rule
#' matches has channel `NA` and `conf` 0. The rule scores are kept in `attr(, "scores")`.
classify_regex <- function(names) {
  sc <- regex_scores(names)
  tot <- unname(rowSums(sc))
  top <- max.col(sc, ties.method = "first")
  out <- tibble::tibble(
    name = names,
    channel = ifelse(tot > 0, CLASS_CHANNELS[top], NA_character_),
    conf = ifelse(tot > 0, sc[cbind(seq_along(names), top)] / pmax(tot, 1e-12), 0)
  )
  attr(out, "scores") <- sc
  out
}

#' A seeded sample stratified by label: `frac` of each label (at least one), as row indices.
stratified_split <- function(labels, frac = 0.3, seed = 3108L) {
  idx <- with_seed(seed, unlist(lapply(split(seq_along(labels), labels), function(i) {
    n <- max(1L, as.integer(round(frac * length(i))))
    i[sample.int(length(i), n)]
  }), use.names = FALSE))
  sort(idx)
}

# multinom probabilities on all channels (zero for a channel the training rows lack). A fit that
# stops at `maxit` iterations warns.
fit_multinom_probs <- function(x_train, y_train, x_new, decay, maxit = 500) {
  d <- data.frame(y = factor(y_train), x_train)
  fit <- nnet::multinom(y ~ ., data = d, decay = decay, maxit = maxit, MaxNWts = 1e6, trace = FALSE)
  if (fit$convergence != 0) warning("multinom (decay ", decay, ") did not converge in ", maxit, " iterations", call. = FALSE)
  p <- stats::predict(fit, newdata = data.frame(x_new), type = "probs")
  if (is.null(dim(p))) {                        # two levels: P(second level) by row; more levels: the one new row
    p <- if (nlevels(d$y) == 2) cbind(1 - p, p) else matrix(p, nrow = 1)
    colnames(p) <- levels(d$y)
  }
  out <- matrix(0, nrow(x_new), length(CLASS_CHANNELS), dimnames = list(NULL, CLASS_CHANNELS))
  out[, colnames(p)] <- p
  out
}

#' Classify campaigns from their embeddings with `nnet::multinom`.
#'
#' `emb` is a matrix with one row per campaign (row names are the campaign names), `train_idx`
#' the rows that were hand-labelled and `labels_train` their channels. The embedding is reduced
#' to its first `k` principal components (computed without labels) and the number of components
#' and the ridge `decay` are chosen by stratified cross-validation inside the training rows only.
#' Returns `tibble(name, channel, conf)` for every row, `conf` being the largest class
#' probability; the probabilities are in `attr(, "scores")` and the choice in `attr(, "tuning")`.
classify_embed <- function(emb, labels_train, train_idx, k_grid = c(5, 10, 20, 30),
                           decay_grid = c(0.01, 0.1, 1), folds = 5, seed = 3108L) {
  stopifnot(length(labels_train) == length(train_idx), !is.null(rownames(emb)))
  pc <- stats::prcomp(emb, center = TRUE, scale. = FALSE)$x
  k_grid <- k_grid[k_grid <= min(ncol(pc), length(train_idx) - 1)]
  y <- labels_train
  fold <- integer(length(y))
  with_seed(seed, for (i in split(seq_along(y), y)) fold[i] <- sample(rep_len(seq_len(folds), length(i))))
  grid <- expand.grid(k = k_grid, decay = decay_grid)
  grid$cv_accuracy <- vapply(seq_len(nrow(grid)), function(g) {
    x <- pc[train_idx, seq_len(grid$k[g]), drop = FALSE]
    hit <- vapply(seq_len(folds), function(f) {
      tr <- fold != f
      p <- fit_multinom_probs(x[tr, , drop = FALSE], y[tr], x[!tr, , drop = FALSE], grid$decay[g])
      sum(CLASS_CHANNELS[max.col(p, ties.method = "first")] == y[!tr])
    }, numeric(1))
    sum(hit) / length(y)
  }, numeric(1))
  best <- grid[order(-grid$cv_accuracy, grid$k, -grid$decay)[1], ]
  x <- pc[, seq_len(best$k), drop = FALSE]
  p <- fit_multinom_probs(x[train_idx, , drop = FALSE], y, x, best$decay)
  rownames(p) <- rownames(emb)
  top <- max.col(p, ties.method = "first")
  out <- tibble::tibble(name = rownames(emb), channel = CLASS_CHANNELS[top],
                        conf = p[cbind(seq_len(nrow(p)), top)])
  attr(out, "scores") <- p
  attr(out, "tuning") <- list(k = best$k, decay = best$decay, cv_accuracy = best$cv_accuracy, grid = grid)
  out
}

#' Classifications below the confidence threshold, least sure first. A name with no match
#' (`NA` confidence) is always in the queue.
review_queue <- function(cls, threshold = 0.8) {
  q <- cls[is.na(cls$conf) | cls$conf < threshold, , drop = FALSE]
  q <- q[order(q$conf, na.last = FALSE), , drop = FALSE]
  tibble::as_tibble(q)
}

#' The most probable channel among those the export can hold.
#'
#' `scores` is a matrix over `CLASS_CHANNELS` (rule scores or probabilities), `platform` the export
#' of each row. Scores are renormalised over the allowed channels; `conf` is the top share. An
#' export that holds one channel gives that channel with `conf` 1. When the allowed channels all
#' score 0 or tie, `prior` (named by channel) breaks the tie, and `conf` stays low (0 when nothing
#' scored), so the row falls in the review queue.
classify_within_platform <- function(scores, platform, prior = stats::setNames(rep(0, length(CLASS_CHANNELS)), CLASS_CHANNELS)) {
  ch <- character(nrow(scores)); cf <- numeric(nrow(scores)); fp <- logical(nrow(scores))
  for (i in seq_len(nrow(scores))) {
    allowed <- PLATFORM_CHANNELS[[platform[i]]]
    s <- scores[i, allowed]
    if (length(allowed) == 1L) { ch[i] <- allowed; cf[i] <- 1; next }
    tot <- sum(s)
    p <- if (tot > 0) s / tot else rep(0, length(allowed))
    pick <- which.max(p + 1e-6 * prior[allowed])
    ch[i] <- allowed[pick]
    cf[i] <- if (tot > 0) p[pick] else 0
    fp[i] <- tot == 0 || sum(p >= max(p) - 1e-9) > 1      # nothing scored, or a tie: the prior decided
  }
  tibble::tibble(channel = ch, conf = cf, from_prior = fp)
}

#' The baseline that reads no name: each export's most common channel in the hand-labelled sample.
#'
#' `prior` is the channel frequency in the training sample. `conf` is that channel's share among
#' the channels the export can hold (1 for an export that holds one channel).
classify_prior_only <- function(platform, prior) {
  ch <- vapply(platform, function(p) { a <- PLATFORM_CHANNELS[[p]]; a[which.max(prior[a])] }, character(1))
  cf <- vapply(platform, function(p) { a <- PLATFORM_CHANNELS[[p]]; if (sum(prior[a]) > 0) max(prior[a]) / sum(prior[a]) else 1 / length(a) }, numeric(1))
  tibble::tibble(channel = unname(ch), conf = unname(cf))
}

#' Accuracy, macro-F1 and confusion matrix (rows truth, columns prediction; `NA` predictions in
#' the column "none"). A channel with no prediction and no truth counts F1 0 only when it exists
#' in the truth, so macro-F1 averages over the channels present in the truth.
class_metrics <- function(truth, pred, levels = CLASS_CHANNELS) {
  conf <- table(truth = factor(truth, levels), pred = factor(ifelse(is.na(pred), "none", pred), c(levels, "none")))
  tp <- diag(conf[levels, levels])
  prec <- ifelse(colSums(conf[, levels, drop = FALSE]) > 0, tp / colSums(conf[, levels, drop = FALSE]), 0)
  rec <- ifelse(rowSums(conf) > 0, tp / rowSums(conf), 0)
  f1 <- ifelse(prec + rec > 0, 2 * prec * rec / (prec + rec), 0)
  present <- rowSums(conf) > 0
  list(n = length(truth), accuracy = sum(tp) / length(truth), macro_f1 = mean(f1[present]),
       per_class = lapply(stats::setNames(levels, levels), function(l)
         list(precision = unname(prec[l]), recall = unname(rec[l]), f1 = unname(f1[l]), n = unname(sum(conf[l, ])))),
       confusion = conf)
}

#' Queue size and agreement with the truth after a simulated reviewer gives the true label to
#' every queued item. Returns `list(queue_size, agreement_before, agreement_after)`.
review_agreement <- function(truth, pred, conf, threshold = 0.8) {
  queued <- is.na(conf) | conf < threshold
  ok <- !is.na(pred) & pred == truth
  list(queue_size = sum(queued), agreement_before = mean(ok),
       agreement_after = mean(ifelse(queued, TRUE, ok)))
}

#' The two mappings of the embedding arm, one channel per campaign: `embed` is the prediction with
#' the hand-labelled rows (`train`) at their label; `embed_reviewed` also gives the true label to
#' every other row under the confidence threshold or without a confidence.
embed_mappings <- function(truth, pred, conf, train, threshold = 0.8) {
  labelled <- seq_along(truth) %in% train
  embed <- ifelse(labelled, truth, pred)
  queued <- !labelled & (is.na(conf) | conf < threshold)
  list(embed = embed, embed_reviewed = ifelse(queued, truth, embed))
}

#' The best possible single-token rule: one token per channel, a campaign taking the channel
#' whose token its name contains when exactly one of the tokens does (else no answer). Tokens
#' are chosen with the truth, by coordinate ascent from several starts, so the accuracy is an
#' upper bound for rules of this form. With `platform`, only the channels its export can hold
#' count, and an export that holds one channel needs no token. With `prior` (channel frequency in
#' the training sample) a campaign no token settles takes its export's most common channel, as the
#' classifiers do; without it such a campaign gets no answer.
best_single_token <- function(names, truth, platform = NULL, min_docs = 3, restarts = 30, seed = 3108L, prior = NULL) {
  toks <- strsplit(clean_tokens(names), " ", fixed = TRUE)
  pool <- names(which(table(unlist(lapply(toks, unique))) >= min_docs))
  pool <- pool[!grepl("^[0-9]+$|^v[0-9]+$", pool)]
  has <- vapply(pool, function(t) vapply(toks, function(x) t %in% x, logical(1)), logical(length(names)))
  colnames(has) <- pool
  allowed <- if (is.null(platform)) NULL else lapply(platform, function(p) PLATFORM_CHANNELS[[p]])
  predict_with <- function(tok) {                     # tok: named character, channel -> token
    m <- has[, tok, drop = FALSE]
    if (!is.null(allowed)) for (i in seq_along(names)) m[i, !(names(tok) %in% allowed[[i]])] <- FALSE
    n <- rowSums(m)
    out <- ifelse(n == 1, names(tok)[max.col(m, ties.method = "first")], NA_character_)
    if (!is.null(allowed)) {
      one <- lengths(allowed) == 1L
      out[one] <- vapply(allowed[one], function(a) a, character(1))
      if (!is.null(prior)) {                           # fallback: the export's most common channel
        miss <- which(is.na(out))
        out[miss] <- vapply(allowed[miss], function(a) a[which.max(prior[a])], character(1))
      }
    }
    out
  }
  acc <- function(tok) mean(!is.na(p <- predict_with(tok)) & p == truth)
  chans <- CLASS_CHANNELS[CLASS_CHANNELS %in% truth]
  best <- NULL; best_acc <- -1
  with_seed(seed, for (r in seq_len(restarts)) {
    tok <- stats::setNames(sample(pool, length(chans)), chans)
    cur <- acc(tok)
    repeat {
      moved <- FALSE
      for (ch in sample(chans)) {
        a <- vapply(pool, function(t) { z <- tok; z[ch] <- t; acc(z) }, numeric(1))
        if (max(a) > cur + 1e-12) { tok[ch] <- pool[which.max(a)]; cur <- max(a); moved <- TRUE }
      }
      if (!moved) break
    }
    if (cur > best_acc) { best <- tok; best_acc <- cur }
  })
  pred <- predict_with(best)
  list(tokens = as.list(best), accuracy = best_acc, pred = pred)
}
