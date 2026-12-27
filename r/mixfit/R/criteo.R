# Real data (spec 6.6): the public Criteo attribution dataset (Diemert, Meynet, Galland and
# Lefortier 2017), read with duckdb where it lies ($MIX_DATA/criteo) and never copied into the repo
# (CC BY-NC-SA 4.0: only aggregates leave). One display network, so it serves three checks and no
# cross-channel attribution; r/criteo.R runs them outside the targets pipeline, like r/mc.R.
# - Propensity: P(conversion | click), on clicked rows, since no unclicked impression
#   converts. Ridge logistic (glmnet) on hashed categories, the time since the last click with a
#   missing flag and the cost, each of the last two kept only if the leak check clears it. Campaigns
#   split 60/20/20 into fit, recalibration and test parts; the penalty is chosen with campaign folds.
# - Credit within display: last click against 40/20/40 by click position and click age, on
#   complete journeys only. A journey is the pair (conversion_id, uid).
# - Privacy: at least k converting users per campaign, then Laplace noise on its conversions
#   (k_anon and dp_counts of R/privacy.R), and how counts and ranks move.
# Counts come from the file, not from its README. All names here start with criteo_ so that
# nothing in the tracked pipeline can resolve to them.

CRITEO_COLUMNS <- c("timestamp", "uid", "campaign", "conversion", "conversion_timestamp", "conversion_id",
                    "attribution", "click", "click_pos", "click_nb", "cost", "cpo", "time_since_last_click",
                    paste0("cat", 1:9))
CRITEO_FEATURES <- c(paste0("cat", 1:9), "time_since_last_click", "cost")
# set only with an outcome (click_pos, click_nb, conversion_timestamp, conversion_id, attribution,
# cpo) or identifiers of the split and of people (campaign, uid): never features
CRITEO_BARRED <- c("click_pos", "click_nb", "conversion_timestamp", "conversion_id", "attribution", "cpo",
                   "campaign", "uid")
CRITEO_AGE_BINS <- c("under 1 hour", "1 to 24 hours", "1 to 7 days", "over 7 days")
CRITEO_SOURCE <- list(
  dataset = "Criteo Attribution Modeling for Bidding Dataset",
  url = "https://huggingface.co/datasets/criteo/criteo-attribution-dataset",
  revision = "904188a63cbad78bee43cd26ff5ee4ac77903986",
  licence = "CC BY-NC-SA 4.0",
  citation = paste("Diemert, E., Meynet, J., Galland, P. and Lefortier, D. (2017). Attribution Modeling",
                   "Increases Efficiency of Bidding in Display Advertising. AdKDD and TargetAd Workshop,",
                   "KDD 2017. arXiv:1707.06409."),
  note = "Derived aggregates only; no row of the file is published. Same licence terms apply.")

#' Open the Criteo file as the view `table` of an in-memory duckdb connection.
#'
#' Checks that every documented column is in the header and stops naming the missing ones (a field
#' the analyses need must be ruled on, not guessed). Columns are read as BIGINT, `cost` and `cpo`
#' as DOUBLE. duckdb runs under `memory_limit` with `threads` threads.
criteo_connect <- function(path, memory_limit = "4GB", threads = 4L, table = "criteo") {
  if (!file.exists(path)) stop("Criteo file not found: ", path)
  con <- DBI::dbConnect(duckdb::duckdb())
  ok <- FALSE
  on.exit(if (!ok) DBI::dbDisconnect(con, shutdown = TRUE))
  DBI::dbExecute(con, sprintf("SET memory_limit = '%s'", memory_limit))
  DBI::dbExecute(con, sprintf("SET threads = %d", as.integer(threads)))
  # a sort that spills goes to the session's temporary folder, never the working folder
  DBI::dbExecute(con, sprintf("SET temp_directory = '%s'", gsub("\\\\", "/", file.path(tempdir(), "duckdb"))))
  src <- sprintf("read_csv('%s', delim = '\t', header = true", gsub("'", "''", normalizePath(path, winslash = "/")))
  header <- names(DBI::dbGetQuery(con, paste0("SELECT * FROM ", src, ", all_varchar = true) LIMIT 0")))
  missing <- setdiff(CRITEO_COLUMNS, header)
  if (length(missing)) {
    stop("the Criteo file lacks the documented column(s) ", paste(missing, collapse = ", "),
         ": record the gap and drop the analysis that needs it")
  }
  types <- ifelse(CRITEO_COLUMNS %in% c("cost", "cpo"), "DOUBLE", "BIGINT")
  DBI::dbExecute(con, sprintf("CREATE VIEW %s AS SELECT %s FROM %s, types = {%s})", table,
                              paste(CRITEO_COLUMNS, collapse = ", "), src,
                              paste(sprintf("'%s': '%s'", CRITEO_COLUMNS, types), collapse = ", ")))
  ok <- TRUE
  con
}

#' Counts read from the file: rows (impressions), campaigns, users, clicks, rows with
#' a conversion, distinct conversion ids, journeys (conversion_id, uid), conversion ids under more
#' than one user, conversion ids attributed to this network, conversions on unclicked rows, and the
#' days spanned by impressions (first to last) and by conversions (from the first impression).
criteo_counts <- function(con, table = "criteo") {
  a <- DBI::dbGetQuery(con, sprintf(
    "SELECT count(*) AS rows, count(DISTINCT campaign) AS campaigns, count(DISTINCT uid) AS users,
            sum(click) AS clicks, sum(conversion) AS conversion_rows,
            count(DISTINCT conversion_id) FILTER (WHERE conversion = 1) AS conversion_ids,
            count(DISTINCT conversion_id) FILTER (WHERE conversion = 1 AND attribution = 1) AS attributed_conversion_ids,
            count(*) FILTER (WHERE conversion = 1 AND click = 0) AS conversions_without_click,
            (max(timestamp) - min(timestamp)) / 86400.0 AS impression_days,
            (max(conversion_timestamp) - min(timestamp)) / 86400.0 AS conversion_days
     FROM %s", table))
  j <- DBI::dbGetQuery(con, sprintf(
    "SELECT sum(users) AS journeys, count(*) FILTER (WHERE users > 1) AS conversion_ids_under_several_users
     FROM (SELECT conversion_id, count(DISTINCT uid) AS users FROM %s WHERE conversion = 1 GROUP BY conversion_id)",
    table))
  lapply(c(as.list(a), as.list(j)), as.numeric)
}

#' Credit within display on complete journeys.
#'
#' A journey is the pair (conversion_id, uid): conversion ids repeat across users. It is complete
#' when its rows number click_nb, carry one click_nb and hold the positions 0 to click_nb - 1 once
#' each; the others are left out. Last click gives the conversion to position click_nb - 1;
#' position-based gives `position[1]` to the first click, `position[3]` to the last and shares
#' `position[2]` over the middle ones (two clicks 50/50, one click takes all, as A5).
#' Returns a tibble (view, group, rule, credit, share): view `position` (single, first, middle,
#' last) and `age` (time from the click to the conversion: under 1 hour, 1 to 24 hours, 1 to 7
#' days, over 7 days); share is credit over complete journeys. Attribute `summary`: journey counts,
#' the incomplete share, the complete multi-click journeys and how many of them span more than one
#' campaign (a campaign comparison of the two rules needs some), and the share of conversion ids
#' the advertiser's own attribution gave to this network (`attribution`, any of the id's rows).
criteo_position_credit <- function(con, table = "criteo", position = c(0.4, 0.2, 0.4)) {
  if (length(position) != 3 || abs(sum(position) - 1) > 1e-9) stop("position weights must sum to 1")
  d <- DBI::dbGetQuery(con, sprintf(
    "SELECT conversion_id, uid, campaign, timestamp, conversion_timestamp, click_pos, click_nb, attribution
     FROM %s WHERE conversion = 1", table))
  key <- paste(d$conversion_id, d$uid)
  keys <- unique(key)
  j <- match(key, keys)
  nj <- length(keys)
  n <- tabulate(j, nj)
  distinct <- function(v) n - tabulate(j[duplicated(cbind(j, v))], nj)
  o <- order(j, d$click_pos)
  p0 <- d$click_pos[o][!duplicated(j[o])]
  p1 <- d$click_pos[o][!duplicated(j[o], fromLast = TRUE)]
  nb <- d$click_nb[o][!duplicated(j[o])]
  n_campaigns <- distinct(d$campaign)
  complete <- n == nb & distinct(d$click_nb) == 1 & distinct(d$click_pos) == n & p0 == 0 & p1 == nb - 1
  att <- as.vector(rowsum(d$attribution, j, reorder = TRUE)) > 0

  r <- d[complete[j], ]
  nr <- nb[j[complete[j]]]
  pos <- r$click_pos
  age <- r$conversion_timestamp - r$timestamp
  if (any(age < 0)) stop(sum(age < 0), " converting click(s) come after their conversion")
  w <- list(last_click = as.numeric(pos == nr - 1),
            position_based = ifelse(nr == 1, 1, ifelse(nr == 2, 0.5, ifelse(pos == 0, position[1],
                             ifelse(pos == nr - 1, position[3], position[2] / pmax(nr - 2, 1))))))
  groups <- list(
    position = factor(ifelse(nr == 1, "single", ifelse(pos == 0, "first", ifelse(pos == nr - 1, "last", "middle"))),
                      c("single", "first", "middle", "last")),
    age = cut(age, c(0, 3600, 86400, 7 * 86400, Inf), right = FALSE, labels = CRITEO_AGE_BINS))
  n_complete <- sum(complete)
  out <- do.call(rbind, lapply(names(groups), function(v) do.call(rbind, lapply(names(w), function(rule) {
    credit <- vapply(split(w[[rule]], groups[[v]]), sum, 0)
    tibble::tibble(view = v, group = names(credit), rule = rule, credit = unname(credit),
                   share = unname(credit) / n_complete)
  }))))
  ids <- unique(d$conversion_id)
  att_ids <- unique(d$conversion_id[d$attribution == 1])
  mixed <- intersect(att_ids, unique(d$conversion_id[d$attribution == 0]))
  attr(out, "summary") <- list(
    journeys = nj, conversion_ids = length(ids), complete_journeys = n_complete,
    incomplete_journeys = nj - n_complete, incomplete_share = (nj - n_complete) / nj,
    complete_conversion_rows = nrow(r),
    complete_multi_click = sum(complete & nb >= 2),
    complete_multi_click_across_campaigns = sum(complete & nb >= 2 & n_campaigns > 1),
    journeys_across_campaigns = sum(n_campaigns > 1),
    attributed_conversion_ids = length(att_ids), attributed_share = length(att_ids) / length(ids),
    attributed_share_complete = mean(att[complete]),
    conversion_ids_mixed_attribution = length(mixed),
    position = position)
  out
}

#' Converting users (`n`) and conversions (journeys: distinct conversion_id and uid) per campaign,
#' every campaign of the file included, with zeros where nobody converted.
criteo_campaign_conversions <- function(con, table = "criteo") {
  a <- DBI::dbGetQuery(con, sprintf(
    "WITH c AS (SELECT DISTINCT campaign FROM %1$s),
          j AS (SELECT DISTINCT campaign, conversion_id, uid FROM %1$s WHERE conversion = 1),
          a AS (SELECT campaign, count(DISTINCT uid) AS n, count(*) AS conversions FROM j GROUP BY campaign)
     SELECT c.campaign, coalesce(a.n, 0) AS n, coalesce(a.conversions, 0) AS conversions
     FROM c LEFT JOIN a USING (campaign) ORDER BY c.campaign", table))
  tibble::tibble(campaign = as.numeric(a$campaign), n = as.numeric(a$n), conversions = as.numeric(a$conversions))
}

# mean and 5% and 95% of the draws; NA when no draw gives a value
criteo_draw_summary <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return(c(NA_real_, NA_real_, NA_real_))
  c(mean(x), stats::quantile(x, c(0.05, 0.95), names = FALSE))
}

#' Release campaign conversions from a clean room and measure what moves.
#'
#' `agg` has one row per campaign: `campaign`, `n` (converting users) and `conversions`. Campaigns
#' with fewer than `k` converting users are suppressed ([k_anon()]: k counts people); the others get
#' Laplace noise with sensitivity 1 per count ([dp_counts()], draw d seeded `seed + d - 1` at every
#' epsilon), rounded and floored at 0. For each epsilon, over `n_draws` draws: Spearman correlation of
#' the released counts with the raw counts of the kept campaigns, overlap of the released top `top`
#' with the raw top `top` of every campaign, and median absolute relative error of the kept counts;
#' mean and 5% and 95% of the draws.
criteo_privacy_table <- function(agg, k = 50, eps = c(Inf, 1, 0.1), n_draws = 200, seed = 1, top = 20) {
  agg <- agg[order(agg$campaign), ]
  raw_top <- agg$campaign[order(-agg$conversions, agg$campaign)][seq_len(min(top, nrow(agg)))]
  kept <- k_anon(agg, k)
  sup <- attr(kept, "suppressed")
  conv_small <- sum(agg$conversions) - sum(kept$conversions)
  one_draw <- function(e, s) {
    rel <- if (nrow(kept)) pmax(round(dp_counts(kept$conversions, e, s)), 0) else numeric(0)
    sp <- if (nrow(kept) >= 3 && stats::sd(rel) > 0 && stats::sd(kept$conversions) > 0) {
      stats::cor(rel, kept$conversions, method = "spearman")
    } else NA_real_
    rel_top <- kept$campaign[order(-rel, kept$campaign)][seq_len(min(top, nrow(kept)))]
    pos <- kept$conversions > 0
    mare <- if (any(pos)) stats::median(abs(rel[pos] - kept$conversions[pos]) / kept$conversions[pos]) else NA_real_
    c(spearman = sp, top_overlap = length(intersect(rel_top, raw_top)) / length(raw_top), mare = mare)
  }
  rows <- lapply(eps, function(e) {
    m <- vapply(seq_len(n_draws), function(d) one_draw(e, seed + d - 1), numeric(3))
    s <- lapply(c("spearman", "top_overlap", "mare"), function(v) criteo_draw_summary(m[v, ]))
    tibble::tibble(epsilon = e, k = k, campaigns = nrow(agg), campaigns_suppressed = sup$cells,
                   users_suppressed = sup$people, conversions = sum(agg$conversions),
                   conversions_suppressed = conv_small,
                   conversions_suppressed_share = conv_small / sum(agg$conversions),
                   spearman = s[[1]][1], spearman_q05 = s[[1]][2], spearman_q95 = s[[1]][3],
                   top_overlap = s[[2]][1], top_overlap_q05 = s[[2]][2], top_overlap_q95 = s[[2]][3],
                   mare = s[[3]][1], mare_q05 = s[[3]][2], mare_q95 = s[[3]][3], n_draws = n_draws)
  })
  do.call(rbind, rows)
}

#' The clean-room check on the file: [criteo_privacy_table()] over
#' [criteo_campaign_conversions()]. Attribute `conversions_per_user`: the most and the mean, over
#' campaigns with a conversion, of conversions per converting user (one user's several conversions
#' move a count by more than 1, so they would need a smaller epsilon per count), plus the journeys
#' counted in more than one campaign (the same reason).
criteo_privacy <- function(con, k = 50, eps = c(Inf, 1, 0.1), table = "criteo", n_draws = 200,
                           seed = 20261222, top = 20) {
  agg <- criteo_campaign_conversions(con, table)
  out <- criteo_privacy_table(agg, k = k, eps = eps, n_draws = n_draws, seed = seed, top = top)
  ratio <- agg$conversions[agg$n > 0] / agg$n[agg$n > 0]
  across <- DBI::dbGetQuery(con, sprintf(
    "SELECT count(*) AS n FROM (SELECT conversion_id, uid FROM %s WHERE conversion = 1
     GROUP BY conversion_id, uid HAVING count(DISTINCT campaign) > 1)", table))$n
  attr(out, "conversions_per_user") <- list(max = max(ratio), mean = mean(ratio),
                                            journeys_in_several_campaigns = as.numeric(across))
  out
}

#' Split campaigns into fit, recalibration and test parts, seeded; no campaign in two parts.
#' Returns a tibble (campaign, part) over the sorted distinct campaigns.
criteo_split <- function(campaigns, seed, shares = c(fit = 0.6, recal = 0.2, test = 0.2)) {
  if (!identical(names(shares), c("fit", "recal", "test")) || abs(sum(shares) - 1) > 1e-9) {
    stop("shares must be named fit, recal, test and sum to 1")
  }
  u <- sort(unique(campaigns))
  perm <- u[with_seed(seed, sample.int(length(u)))]
  n_fit <- round(shares[["fit"]] * length(u))
  n_recal <- round(shares[["recal"]] * length(u))
  part <- rep(c("fit", "recal", "test"), c(n_fit, n_recal, length(u) - n_fit - n_recal))
  out <- tibble::tibble(campaign = perm, part = part)
  out[order(out$campaign), ]
}

#' Hashing trick: bucket 1 to 2^bits of each value of categorical column `feature` (cat1 to cat9),
#' from xxhash32 of "cat<feature>=<value>". The column index is in the key, so one value in two
#' columns lands in different buckets; the buckets are shared by all columns.
criteo_hash <- function(values, feature, bits = 18) {
  if (bits < 1 || bits > 24) stop("bits must be between 1 and 24")
  u <- unique(values)
  key <- paste0("cat", feature, "=", sprintf("%.0f", as.numeric(u)))
  h <- vapply(key, digest::digest, "", algo = "xxhash32", serialize = FALSE, USE.NAMES = FALSE)
  b <- strtoi(substr(h, 3, 8), 16L) %% 2^bits + 1
  b[match(values, u)]
}

#' Sparse design matrix of the propensity model over clicked rows.
#'
#' `features` must be among CRITEO_FEATURES; an outcome or identifier field (CRITEO_BARRED) stops
#' it. Categorical columns are hashed ([criteo_hash()]) into the buckets present; the time since the
#' last click enters as log(1 + seconds) with a missing flag for -1; the cost as its log. Attribute
#' `source` names each column: "hashed", "time_since_last_click", "time_since_last_click_missing",
#' "cost"; attribute `features` the input columns.
criteo_design <- function(clicks, features = CRITEO_FEATURES, bits = 18) {
  barred <- intersect(features, CRITEO_BARRED)
  if (length(barred)) {
    stop(paste(barred, collapse = ", "), ": outcome or identifier field, never a feature of the propensity model")
  }
  other <- setdiff(features, CRITEO_FEATURES)
  if (length(other)) stop("not a feature of the propensity model: ", paste(other, collapse = ", "))
  n <- nrow(clicks)
  cats <- intersect(paste0("cat", 1:9), features)
  ii <- list()
  jj <- list()
  xx <- list()
  source <- character(0)
  if (length(cats)) {
    b <- unlist(lapply(cats, function(f) criteo_hash(clicks[[f]], as.integer(sub("cat", "", f)), bits)))
    used <- sort(unique(b))
    ii$cat <- rep(seq_len(n), length(cats))
    jj$cat <- match(b, used)
    xx$cat <- rep(1, length(b))
    source <- rep("hashed", length(used))
  }
  add <- function(name, rows, values) {
    source <<- c(source, name)
    ii[[name]] <<- rows
    jj[[name]] <<- rep(length(source), length(rows))
    xx[[name]] <<- values
  }
  if ("time_since_last_click" %in% features) {
    t <- clicks$time_since_last_click
    seen <- which(t > 0)
    add("time_since_last_click", seen, log1p(t[seen]))
    add("time_since_last_click_missing", which(t < 0), rep(1, sum(t < 0)))
  }
  if ("cost" %in% features) {
    if (any(clicks$cost <= 0)) stop("cost must be positive to enter as its log")
    add("cost", seq_len(n), log(clicks$cost))
  }
  x <- Matrix::sparseMatrix(i = unlist(ii, use.names = FALSE), j = unlist(jj, use.names = FALSE),
                            x = unlist(xx, use.names = FALSE), dims = c(n, length(source)))
  attr(x, "source") <- source
  attr(x, "features") <- features
  x
}

#' Area under the ROC curve, with ties counted half and optional case weights (a bootstrap draw's
#' counts). NA when one class is absent.
criteo_auc <- function(p, y, w = NULL) {
  w <- if (is.null(w)) rep(1, length(p)) else as.numeric(w)    # integer counts would overflow below
  keep <- w > 0
  p <- p[keep]
  y <- y[keep]
  w <- w[keep]
  w1 <- sum(w[y == 1])
  w0 <- sum(w[y == 0])
  if (w1 == 0 || w0 == 0) return(NA_real_)
  o <- order(p)
  g <- cumsum(c(TRUE, diff(p[o]) != 0))
  neg <- as.vector(rowsum(w[o] * (y[o] == 0), g, reorder = FALSE))
  pos <- as.vector(rowsum(w[o] * (y[o] == 1), g, reorder = FALSE))
  sum(pos * (cumsum(neg) - neg + 0.5 * neg)) / (w1 * w0)
}

#' Calibration of predicted probabilities `p` against outcomes `y` (Van Calster et al. 2019): the
#' slope of logit P(y) on logit p, and the intercept with the slope fixed at 1 (calibration in the
#' large). Optional case weights. NA when one class is absent or a fit does not converge. `coef`
#' holds the three fitted coefficients (intercept and slope of the first fit, intercept of the
#' second), which a later call can take as `start`.
criteo_calibration <- function(p, y, w = NULL, start = NULL) {
  lp <- criteo_logit(p)
  ok <- length(start) == 3
  s <- criteo_logistic(lp, y, w, start = if (ok && !anyNA(start[1:2])) start[1:2])
  i <- criteo_logistic(lp, y, w, slope = FALSE, start = if (ok && !is.na(start[3])) start[3])
  list(slope = s[2], intercept = i[1], coef = c(s, i))
}

#' Weighted logistic regression of `y` on an intercept and `x` (`slope = TRUE`, returns intercept
#' and slope), or on an intercept with `x` as offset (returns the intercept). Newton steps with step
#' halving to the maximum of the likelihood: glm.fit's coefficients, in a fraction of its time on a
#' million rows (the bootstrap of [criteo_propensity()] needs four fits per draw, each started at the
#' point estimate through `start`). NA when it does not converge to a finite answer (one class only,
#' or no spread in `x` for the slope).
criteo_logistic <- function(x, y, w = NULL, slope = TRUE, start = NULL, tol = 1e-10, maxit = 100) {
  if (!is.null(w)) {
    keep <- w > 0
    x <- x[keep]
    y <- y[keep]
    w <- as.numeric(w[keep])
  } else w <- rep(1, length(x))
  k <- if (slope) 2 else 1
  fail <- rep(NA_real_, k)
  if (!length(x) || sum(w * y) == 0 || sum(w * (1 - y)) == 0) return(fail)
  log1pexp <- function(e) pmax(e, 0) + log1p(exp(-abs(e)))
  eta_of <- function(b) if (slope) b[1] + b[2] * x else b[1] + x
  dev_of <- function(b) {
    e <- eta_of(b)
    -2 * sum(w * (y * e - log1pexp(e)))
  }
  b <- if (slope) c(stats::qlogis(sum(w * y) / sum(w)), 0) else 0
  if (!is.null(start)) {
    if (length(start) != k) stop("start needs ", k, " value(s)")
    if (is.finite(dev_of(start))) b <- start
  }
  dev <- dev_of(b)
  for (it in seq_len(maxit)) {
    mu <- stats::plogis(eta_of(b))
    r <- w * (y - mu)
    v <- w * mu * (1 - mu)
    step <- if (slope) {
      h <- matrix(c(sum(v), sum(v * x), sum(v * x), sum(v * x^2)), 2)
      if (!is.finite(det(h)) || abs(det(h)) < 1e-12 * max(1, sum(v))^2) return(fail)
      solve(h, c(sum(r), sum(r * x)))
    } else sum(r) / sum(v)
    if (!all(is.finite(step))) return(fail)
    full <- max(abs(step))
    lower <- FALSE
    for (half in 0:30) {
      new_dev <- dev_of(b + step)
      if (is.finite(new_dev) && new_dev <= dev + 1e-12 * abs(dev)) {
        lower <- TRUE
        break
      }
      step <- step / 2
    }
    # no step lowers the deviance: at the minimum up to rounding when the full step was already
    # small, else not a solution
    if (!lower && full > sqrt(tol) * (1 + max(abs(b)))) return(fail)
    b <- b + step
    if (max(abs(step)) < tol * (1 + max(abs(b)))) return(b)
    dev <- new_dev
  }
  fail
}

# How well a field alone ranks clicks: AUC of the conversion rate of its quantile bins (missing
# values, flagged by `missing`, in a bin of their own), in sample.
criteo_auc_alone <- function(x, y, missing = rep(FALSE, length(x)), bins = 20) {
  b <- rep(0L, length(x))
  v <- x[!missing]
  if (length(v)) {
    br <- unique(stats::quantile(v, seq(0, 1, length.out = bins + 1), names = FALSE))
    b[!missing] <- if (length(br) > 1) findInterval(v, br, rightmost.closed = TRUE) else 1L
  }
  rate <- tapply(y, b, mean)
  criteo_auc(unname(rate[as.character(b)]), y)
}

#' Leak check of the two non-categorical features before they enter the model.
#'
#' On clicked rows: `auc_alone`, how well the field alone ranks clicks ([criteo_auc_alone()]); the
#' share of -1 (missing) among converting and other clicks. For the time since the last click, on
#' converting journeys: `past_consistent`, the share of clicks after the first whose value is set and
#' at most the gap to the journey's previous click (a time read from the past cannot exceed it), and
#' `equals_time_to_conversion`, the share, among converting clicks where it is set, whose value is
#' their time to the conversion. A field leaks when it alone ranks clicks with AUC of at least `max_auc_alone`, or
#' (time since the last click) when more than `max_violations` of the journey clicks break the past
#' or match the time to the conversion. Returns a tibble, one row per feature, with a note.
criteo_leak_check <- function(con, table = "criteo", max_auc_alone = 0.9, max_violations = 0.01) {
  cl <- DBI::dbGetQuery(con, sprintf("SELECT conversion, time_since_last_click, cost FROM %s WHERE click = 1", table))
  y <- cl$conversion
  t_miss <- cl$time_since_last_click < 0
  past <- DBI::dbGetQuery(con, sprintf(
    "WITH j AS (SELECT timestamp, time_since_last_click AS t, click_pos,
                       lag(timestamp) OVER w AS prev_ts, lag(click_pos) OVER w AS prev_pos
                FROM %s WHERE conversion = 1
                WINDOW w AS (PARTITION BY conversion_id, uid ORDER BY click_pos, timestamp))
     SELECT count(*) AS n,
            count(*) FILTER (WHERE t >= 0 AND t <= timestamp - prev_ts) AS ok,
            count(*) FILTER (WHERE t = timestamp - prev_ts) AS equal
     FROM j WHERE click_pos > 0 AND prev_pos = click_pos - 1", table))
  ttc <- DBI::dbGetQuery(con, sprintf(
    "SELECT count(*) AS n, count(*) FILTER (WHERE time_since_last_click = conversion_timestamp - timestamp) AS eq
     FROM %s WHERE conversion = 1 AND time_since_last_click >= 0", table))
  auc_t <- criteo_auc_alone(cl$time_since_last_click, y, missing = t_miss)
  auc_c <- criteo_auc_alone(cl$cost, y)
  past_ok <- if (past$n > 0) past$ok / past$n else NA_real_
  past_eq <- if (past$n > 0) past$equal / past$n else NA_real_
  eq_ttc <- if (ttc$n > 0) ttc$eq / ttc$n else NA_real_
  pct <- function(x) sprintf("%.3g%%", 100 * x)
  why_t <- c(if (auc_t >= max_auc_alone) sprintf("alone it ranks clicks with AUC %.3f", auc_t),
             if (!is.na(past_ok) && past_ok < 1 - max_violations)
               sprintf("%s of journey clicks after the first have it missing or above the gap to the previous click", pct(1 - past_ok)),
             if (!is.na(eq_ttc) && eq_ttc > max_violations)
               sprintf("it equals the time to the conversion on %s of the converting clicks where it is set", pct(eq_ttc)))
  why_c <- if (auc_c >= max_auc_alone) sprintf("alone it ranks clicks with AUC %.3f", auc_c)
  note_t <- if (length(why_t)) paste("dropped from the model:", paste(why_t, collapse = "; ")) else {
    sprintf(paste("kept: read from the past (set and at most the gap to the previous journey click on %s of",
                  "%d journey clicks after the first, equal to it on %s); equals the time to the conversion on",
                  "%s of the converting clicks where it is set; missing on %s of converting and %s of other clicks; alone AUC %.3f"),
            pct(past_ok), as.integer(past$n), pct(past_eq), pct(eq_ttc), pct(mean(t_miss[y == 1])),
            pct(mean(t_miss[y == 0])), auc_t)
  }
  # that the cost is set before the click is how the publisher describes the field, not tested here
  note_c <- if (length(why_c)) paste("dropped from the model:", why_c) else {
    sprintf("kept: the price of the display, set at the auction before the click; alone AUC %.3f", auc_c)
  }
  tibble::tibble(feature = c("time_since_last_click", "cost"), auc_alone = c(auc_t, auc_c),
                 missing_conv = c(mean(t_miss[y == 1]), NA), missing_noconv = c(mean(t_miss[y == 0]), NA),
                 past_consistent = c(past_ok, NA), equals_time_to_conversion = c(eq_ttc, NA),
                 leaks = c(length(why_t) > 0, length(why_c) > 0), note = c(note_t, note_c))
}

criteo_logit <- function(p) stats::qlogis(pmin(pmax(p, 1e-10), 1 - 1e-10))

#' Logistic recalibration of predicted probabilities `p` on outcomes `y`: intercept and slope on
#' logit p. When the predictions do not vary (a penalty that keeps the intercept alone) the slope
#' cannot be fitted, and the intercept is fitted alone with slope 1. Returns `map` (intercept,
#' slope) and `fit`, which of the two was fitted.
criteo_recalibrate <- function(p, y) {
  l <- criteo_logit(p)
  varies <- stats::sd(l) > 1e-8
  b <- if (varies) criteo_logistic(l, y) else c(NA, NA)
  fit <- "intercept and slope on logit p"
  if (anyNA(b)) {
    b <- c(criteo_logistic(l, y, slope = FALSE), 1)
    fit <- paste("intercept alone, slope 1:", if (varies) "the intercept and slope fit did not converge" else
      "the predictions do not vary on the recalibration part")
  }
  list(map = c(intercept = unname(b[1]), slope = unname(b[2])), fit = fit)
}

criteo_apply_recalibration <- function(p, map) stats::plogis(map[["intercept"]] + map[["slope"]] * criteo_logit(p))

#' Ridge logistic path with the penalty chosen by fold (glmnet, alpha 0).
#'
#' `fit` is the path on all rows; each fold is fitted at its penalties and scored on the rows it
#' leaves out by the binomial deviance as cv.glmnet scores it (probabilities clamped to 1e-5 and
#' 1 - 1e-5, fold means weighted by fold size, lambda.min and lambda.1se), which is what cv.glmnet
#' gives when handed those penalties. One fold at a time: cv.glmnet holds matrices of every fit row
#' by every penalty, several GB on millions of clicks.
criteo_cv_ridge <- function(x, y, foldid, nlambda = 30) {
  fit <- glmnet::glmnet(x, y, family = "binomial", alpha = 0, nlambda = nlambda)
  lambda <- fit$lambda
  folds <- sort(unique(foldid))
  dev <- matrix(NA_real_, length(folds), length(lambda))
  size <- numeric(length(folds))
  for (k in seq_along(folds)) {
    out <- foldid == folds[k]
    g <- glmnet::glmnet(x[!out, , drop = FALSE], y[!out], family = "binomial", alpha = 0, lambda = lambda)
    eta <- stats::predict(g, x[out, , drop = FALSE], s = lambda, type = "link")
    yk <- y[out]
    for (l in seq_along(lambda)) {
      p <- pmin(pmax(stats::plogis(eta[, l]), 1e-5), 1 - 1e-5)
      dev[k, l] <- -2 * mean(yk * log(p) + (1 - yk) * log(1 - p))
    }
    size[k] <- sum(out)
    rm(g, eta)
  }
  cvm <- colSums(dev * size) / sum(size)
  cvsd <- sqrt(colSums(size * sweep(dev, 2, cvm)^2) / sum(size) / (length(folds) - 1))
  lambda_min <- max(lambda[cvm <= min(cvm)])
  lambda_1se <- max(lambda[cvm <= (cvm + cvsd)[match(lambda_min, lambda)]])
  list(fit = fit, lambda = lambda, cvm = cvm, cvsd = cvsd, lambda_min = lambda_min, lambda_1se = lambda_1se,
       fold_size = size)
}

#' Calibrated conversion propensity on real clicks.
#'
#' P(conversion | click) by ridge logistic regression (glmnet, alpha 0) on [criteo_design()] over
#' the features the leak check keeps. Campaigns are split by [criteo_split()] (seed); the penalty is
#' lambda.min of [criteo_cv_ridge()] with `n_folds` campaign folds (seed + 1) inside the fit part,
#' fitted on every fit click or on a seeded sample of `n_fit_max` (seed + 2). A logistic recalibration (slope
#' and intercept on logit p) is fitted on the recalibration part. On the test part: AUC, calibration
#' slope and intercept ([criteo_calibration()]) before and after recalibration, with 95% intervals
#' from `n_boot` bootstrap draws of test campaigns (seed + 3), and a reliability table of `bins`
#' equal-count bins of the predicted probability. Also the part sizes, the share of test users
#' (among clicks) also clicking in the fit part, the penalty and the leak check.
criteo_propensity <- function(con, table = "criteo", seed = 20261222, shares = c(fit = 0.6, recal = 0.2, test = 0.2),
                              hash_bits = 18, n_folds = 5, nlambda = 30, n_boot = 200, n_fit_max = Inf,
                              bins = 10, max_auc_alone = 0.9) {
  leak <- criteo_leak_check(con, table, max_auc_alone = max_auc_alone)
  features <- setdiff(CRITEO_FEATURES, leak$feature[leak$leaks])
  cols <- c("conversion", "campaign", "uid", features)
  # every column read is in the order: a fixed row order whatever duckdb's threads do
  clicks <- DBI::dbGetQuery(con, sprintf("SELECT %1$s FROM %2$s WHERE click = 1 ORDER BY %1$s",
                                         paste(cols, collapse = ", "), table))
  y <- clicks$conversion
  split <- criteo_split(clicks$campaign, seed, shares)
  part <- split$part[match(clicks$campaign, split$campaign)]
  fit_campaigns <- split$campaign[split$part == "fit"]
  if (length(fit_campaigns) < n_folds) stop("fewer fit campaigns than folds")
  fold <- with_seed(seed + 1, sample(rep_len(seq_len(n_folds), length(fit_campaigns))))
  idx <- lapply(c(fit = "fit", recal = "recal", test = "test"), function(p) which(part == p))
  fit_rows <- idx$fit
  if (length(fit_rows) > n_fit_max) fit_rows <- sort(fit_rows[with_seed(seed + 2, sample.int(length(fit_rows), n_fit_max))])
  x <- criteo_design(clicks, features, bits = hash_bits)
  n_columns <- ncol(x)
  # one matrix per part, then the whole one and the feature columns go, to keep memory down
  xs <- list(fit = x[fit_rows, , drop = FALSE], recal = x[idx$recal, , drop = FALSE], test = x[idx$test, , drop = FALSE])
  rm(x)
  clicks <- clicks[c("conversion", "campaign", "uid")]
  invisible(gc())
  cv <- criteo_cv_ridge(xs$fit, y[fit_rows], fold[match(clicks$campaign[fit_rows], fit_campaigns)], nlambda = nlambda)
  xs$fit <- NULL
  predict_p <- function(part) as.vector(stats::predict(cv$fit, xs[[part]], s = cv$lambda_min, type = "response"))
  recal <- criteo_recalibrate(predict_p("recal"), y[idx$recal])
  map <- recal$map
  p <- predict_p("test")
  p_r <- criteo_apply_recalibration(p, map)
  yt <- y[idx$test]
  start_raw <- start_rec <- NULL
  measures <- function(w = NULL) {
    raw <- criteo_calibration(p, yt, w, start = start_raw)
    rec <- criteo_calibration(p_r, yt, w, start = start_rec)
    structure(c(criteo_auc(p, yt, w), raw$slope, raw$intercept, criteo_auc(p_r, yt, w), rec$slope, rec$intercept),
              coef = list(raw = raw$coef, rec = rec$coef))
  }
  point <- measures()
  # each draw starts at the point estimate: same answer, fewer Newton steps
  start_raw <- attr(point, "coef")$raw
  start_rec <- attr(point, "coef")$rec
  point <- as.vector(point)
  test_campaigns <- sort(unique(clicks$campaign[idx$test]))
  cidx <- match(clicks$campaign[idx$test], test_campaigns)
  draws <- with_seed(seed + 3, replicate(n_boot, tabulate(sample.int(length(test_campaigns), replace = TRUE),
                                                          length(test_campaigns)), simplify = "matrix"))
  boot <- vapply(seq_len(n_boot), function(b) as.vector(measures(draws[cidx, b])), numeric(6))
  intervals <- tibble::tibble(
    stage = rep(c("raw", "recalibrated"), each = 3),
    measure = rep(c("auc", "calibration_slope", "calibration_intercept"), 2), value = point,
    lo = apply(boot, 1, stats::quantile, 0.025, na.rm = TRUE, names = FALSE),
    hi = apply(boot, 1, stats::quantile, 0.975, na.rm = TRUE, names = FALSE),
    n_valid = rowSums(!is.na(boot)))
  bin_of <- factor(cut(rank(p, ties.method = "first"), bins, labels = FALSE), seq_len(bins))
  by_bin <- function(v, f) as.vector(tapply(v, bin_of, f))
  reliability <- tibble::tibble(
    bin = seq_len(bins), n = tabulate(bin_of, bins), conversions = by_bin(yt, sum),
    mean_predicted = by_bin(p, mean), mean_recalibrated = by_bin(p_r, mean), observed = by_bin(yt, mean))
  sizes <- do.call(rbind, lapply(names(idx), function(p) {
    r <- idx[[p]]
    users <- length(unique(clicks$uid[r]))
    tibble::tibble(part = p, campaigns = sum(split$part == p), clicks = length(r), conversions = sum(y[r]),
                   users = users)
  }))
  list(auc = point[1], calibration_slope = point[2], calibration_intercept = point[3], reliability = reliability,
       recalibrated = list(auc = point[4], calibration_slope = point[5], calibration_intercept = point[6], map = map),
       recalibration_fit = recal$fit, intervals = intervals, n_boot = n_boot,
       lambda = list(min = cv$lambda_min, one_se = cv$lambda_1se, used = "lambda.min", n_lambda = length(cv$lambda),
                     at_path_end = cv$lambda_min == min(cv$lambda), at_path_start = cv$lambda_min == max(cv$lambda),
                     n_folds = n_folds,
                     cv_deviance_at_min = cv$cvm[match(cv$lambda_min, cv$lambda)],
                     cv_deviance_largest_lambda = cv$cvm[1]),
       sizes = sizes, n_fit_used = length(fit_rows),
       test_users_in_fit = mean(unique(clicks$uid[idx$test]) %in% unique(clicks$uid[idx$fit])),
       features = features, leak = leak, hash_bits = hash_bits, columns = n_columns, seed = seed)
}
