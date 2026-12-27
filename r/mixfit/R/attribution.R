# Attribution on the person-level journeys (spec 4.1): rules A1 to A5,
# Markov A6, Shapley A7, the conversion model A8 and the ghost holdout A9, each
# scored against E5, the purchases a channel brings when it is removed.
#
# Journeys are event rows (person_id, uf, t, event, channel[, value]): the
# journeys mart with time `t` in days since the window start (2024-10-01, day 0
# to day 92). journey_touches() cuts them into journeys: each purchase closes
# one, and the person's last journey stays open until the window ends. A
# journey keeps the media touches (impressions and clicks of the seven
# channels) of the `lookback_days` before its end and after the previous
# purchase. Consecutive touches of one channel form a run; the runs are the
# path (ChannelAttribution also drops repeats). A journey without a media
# touch is one row with channel NA. Every method returns an estimate in the
# common schema (method, estimand, channel, test_id, value, lo, hi, note): the
# credit of each of the seven channels in purchases, estimand E5.
#
# The heavy SQL runs in an in-memory DuckDB over the R tables (the full world
# has about 16 million touches).

ATTR_CHANNELS <- c("tv", "video", "social", "retarget", "search_generic", "search_brand", "affiliate")
RULE_METHODS <- c(last = "A1", first = "A2", linear = "A3", time_decay = "A4", position = "A5")
JOURNEY_START <- "2024-10-01"
JOURNEY_DAYS <- 92

duck_query <- function(sql, ...) {
  con <- DBI::dbConnect(duckdb::duckdb())
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  DBI::dbExecute(con, "set memory_limit = '4GB'")       # spills to disk past it; the laptop is shared
  tabs <- list(...)
  for (nm in names(tabs)) duckdb::duckdb_register(con, nm, as.data.frame(tabs[[nm]]))
  tibble::as_tibble(DBI::dbGetQuery(con, sql))
}

sql_list <- function(x) paste0("'", x, "'", collapse = ", ")

#' Read journey events from the journeys mart or a journeys parquet file.
#'
#' `src` is a DuckDB file (the `table` is read, default the observed mart
#' `marts.journeys`: tracked rows only) or a parquet file. Returns a tibble
#' person_id, uf, t (days since `start`), event, channel, value, with factors
#' for uf, event and channel. The oracle file `journeys_full.parquet` holds the
#' untracked rows too: only the no-signal-loss arm may read it.
read_journeys <- function(src, table = "marts.journeys", start = JOURNEY_START) {
  con <- DBI::dbConnect(duckdb::duckdb())
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  if (grepl("\\.parquet$", src)) {
    from <- sprintf("read_parquet('%s')", src)
  } else {
    DBI::dbExecute(con, sprintf("attach '%s' as src (read_only)", src))
    from <- sprintf("src.%s", table)
  }
  DBI::dbExecute(con, sprintf("create type uf_t as enum (select distinct cast(uf as varchar) from %s order by 1)", from))
  DBI::dbExecute(con, "create type ev_t as enum ('impression', 'click', 'visit', 'purchase', 'ghost')")
  DBI::dbExecute(con, sprintf("create type ch_t as enum (%s)", sql_list(c(ATTR_CHANNELS, "direct", "organic_search"))))
  tibble::as_tibble(DBI::dbGetQuery(con, sprintf(
    "select cast(person_id as integer) as person_id, cast(cast(uf as varchar) as uf_t) as uf,
            (epoch(ts) - epoch(timestamp '%s')) / 86400.0 as t,
            cast(cast(event as varchar) as ev_t) as event, cast(cast(channel as varchar) as ch_t) as channel,
            cast(value as double) as value
     from %s", start, from)))
}

# Events with a numeric `t`; `ts` (POSIXct) is converted from the window start.
events_frame <- function(ev) {
  if (!"t" %in% names(ev)) {
    if (!"ts" %in% names(ev)) stop("journey events need `t` (days) or `ts`")
    ev$t <- as.numeric(difftime(ev$ts, as.POSIXct(JOURNEY_START, tz = "UTC"), units = "days"))
  }
  ev
}

#' Cut journey events into journeys of media touches.
#'
#' Returns a `mix_touches` tibble with one row per touch (an impression row,
#' that is a person-day of exposures to a channel, or a click): journey_id,
#' person_id, uf, t, channel, click, run (index of the run of the channel within
#' the journey), converted, t_end (the purchase that closes the journey, or
#' `horizon` for the open one). Touches older than `lookback_days` before t_end
#' are left out. Every person with an event has an open journey; a journey
#' without a touch is one row with channel, t, click and run NA.
#'
#' The open journeys ending at `horizon` is the main convention: it is how an
#' export truncated at the extract date looks, and it puts every non-converting
#' journey's lookback in the last 30 days of the window (the December TV peak),
#' while converting journeys end at purchases spread over the quarter. With
#' `reanchor_seed` (the re-anchoring sensitivity) each open journey ends instead
#' at a seeded day drawn from the converting journeys' end days (reanchor_ends);
#' the lookback is the same. The result then has attribute `reanchored` TRUE.
journey_touches <- function(ev, lookback_days = 30, horizon = JOURNEY_DAYS, reanchor_seed = NULL) {
  ev <- events_frame(ev)
  ev <- ev[, c("person_id", "uf", "t", "event", "channel")]
  opn <- if (is.null(reanchor_seed)) data.frame(person_id = integer(0), t_end = numeric(0)) else
    reanchor_ends(ev, reanchor_seed, horizon)
  sql <- sprintf("
    with e as (
      select cast(person_id as integer) as person_id, cast(uf as varchar) as uf, cast(t as double) as t,
             cast(event as varchar) as event, cast(channel as varchar) as channel
      from ev),
    people as (
      select person_id, min(uf) as uf, count(*) filter (where event = 'purchase') as n_p
      from e group by person_id),
    buys as (
      select person_id, t, cast(row_number() over (partition by person_id order by t) - 1 as bigint) as k
      from e where event = 'purchase'),
    jr0 as (select person_id, uf, unnest(generate_series(0, n_p)) as k from people),
    jr as (
      select jr0.person_id, jr0.uf, cast(jr0.k as bigint) as k, b.t is not null as converted,
             coalesce(b.t, cast(o.t_end as double), %1$.10g) as t_end
      from jr0 left join buys b on b.person_id = jr0.person_id and b.k = jr0.k
               left join opn o on cast(o.person_id as integer) = jr0.person_id),
    seg as (
      select person_id, t, event, channel,
             cast(coalesce(sum(case when event = 'purchase' then 1 else 0 end) over (
               partition by person_id order by t, case when event = 'purchase' then 1 else 0 end
               rows between unbounded preceding and 1 preceding), 0) as bigint) as k
      from e where event in ('impression', 'click', 'purchase')),
    tch as (
      select s.person_id, s.k, s.t, s.channel, s.event = 'click' as click
      from seg s join jr on jr.person_id = s.person_id and jr.k = s.k
      where s.event <> 'purchase' and s.channel in (%2$s) and s.t > jr.t_end - %3$.10g and s.t <= jr.t_end),
    flag as (
      select *, case when channel is distinct from lag(channel) over (
                  partition by person_id, k order by t, channel, click) then 1 else 0 end as new_run
      from tch),
    runs as (
      select *, sum(new_run) over (partition by person_id, k order by t, channel, click
                                   rows between unbounded preceding and current row) as run
      from flag)
    select cast(dense_rank() over (order by jr.person_id, jr.k) as integer) as journey_id,
           jr.person_id, jr.uf, r.t, r.channel, r.click, cast(r.run as integer) as run, jr.converted, jr.t_end
    from jr left join runs r on r.person_id = jr.person_id and r.k = jr.k
    order by journey_id, r.t, r.channel, r.click", horizon, sql_list(ATTR_CHANNELS), lookback_days)
  out <- duck_query(sql, ev = ev, opn = opn)
  class(out) <- c("mix_touches", class(out))
  if (!is.null(reanchor_seed)) attr(out, "reanchored") <- TRUE
  out
}

#' End days of the open journeys under re-anchoring (sensitivity).
#'
#' Every person in `ev` has one open journey (after their last purchase, or
#' their only one). It ends at a day drawn from the converting journeys' end
#' days (the purchase days in `ev`, up to `horizon`), by inverse CDF with one
#' seeded U ~ Uniform(0, 1) per person_id, so the draws do not depend on the
#' row order. After a purchase the draw is truncated to later end days; a person
#' with no later end day keeps `horizon`. Returns person_id, t_end. signal_arm
#' draws its consent the same way: give the two different seeds, or the people
#' the heavy arm tracks (high U) also get the late end days.
reanchor_ends <- function(ev, seed, horizon = JOURNEY_DAYS) {
  ev <- events_frame(ev)
  pid <- as.integer(ev$person_id)
  is_p <- as.character(ev$event) == "purchase"
  ends <- sort(ev$t[is_p & ev$t <= horizon])
  if (!length(ends)) stop("re-anchoring needs converting journeys (purchase rows)")
  people <- sort(unique(pid))
  last_p <- rep(-Inf, length(people))
  lp <- tapply(ev$t[is_p], pid[is_p], max)
  last_p[match(as.integer(names(lp)), people)] <- lp
  u <- with_seed(seed, stats::runif(max(people) + 1))[people + 1]
  n_le <- findInterval(last_p, ends)                  # end days at or before the last purchase
  idx <- pmax(ceiling(n_le + u * (length(ends) - n_le)), n_le + 1)
  t_end <- ends[pmin(idx, length(ends))]
  t_end[n_le >= length(ends)] <- horizon
  tibble::tibble(person_id = people, t_end = t_end)
}

as_touches <- function(j) if (inherits(j, "mix_touches")) j else journey_touches(j)

#' Path cells of journeys: one row per path of runs ("tv > search_brand"),
#' with its converting and non-converting journeys (total_conversions,
#' total_null), the input of ChannelAttribution. Journeys without a touch have
#' no path and are left out.
journey_paths <- function(j) {
  j <- as_touches(j)
  duck_query("
    with r as (select distinct journey_id, converted, run, channel from tch where channel is not null),
    p as (select journey_id, bool_or(converted) as converted, string_agg(channel, ' > ' order by run) as path
          from r group by journey_id)
    select path, cast(sum(case when converted then 1 else 0 end) as double) as total_conversions,
           cast(sum(case when converted then 0 else 1 end) as double) as total_null
    from p group by path order by path", tch = j[, c("journey_id", "converted", "run", "channel")])
}

path_channels <- function(path) strsplit(path, "\\s*[>+]\\s*")

#' Channel-set cells: path cells merged by the set of channels on the path
#' ("search_brand + tv"), the aggregate Shapley needs.
journey_sets <- function(cells) {
  sets <- vapply(path_channels(cells$path), function(p) {
    paste(ATTR_CHANNELS[ATTR_CHANNELS %in% p], collapse = " + ")
  }, character(1))
  agg <- stats::aggregate(cbind(total_conversions, total_null) ~ path,
                          data = data.frame(path = sets, total_conversions = cells$total_conversions,
                                            total_null = cells$total_null), FUN = sum)
  tibble::as_tibble(agg[order(agg$path), ])
}

as_path_cells <- function(j) {
  if (all(c("path", "total_conversions", "total_null") %in% names(j))) {
    cells <- tibble::as_tibble(j[, c("path", "total_conversions", "total_null")])
    return(cells[!is.na(cells$path) & nzchar(cells$path), ])
  }
  journey_paths(j)
}

touched_channels <- function(j) {
  if ("channel" %in% names(j)) return(intersect(ATTR_CHANNELS, unique(as.character(j$channel))))
  intersect(ATTR_CHANNELS, unique(unlist(path_channels(j$path))))
}

# Estimate rows for the seven channels. `value`, `lo`, `hi` are named by channel
# (missing channels count 0); a channel absent from every path has credit 0,
# no interval width and a note saying so.
make_est <- function(method, value, lo = NULL, hi = NULL, note = "", present = ATTR_CHANNELS) {
  pick <- function(x, fill) {
    if (is.null(x)) return(rep(fill, length(ATTR_CHANNELS)))
    v <- unname(x[ATTR_CHANNELS])
    v[is.na(v)] <- fill
    v
  }
  absent <- !ATTR_CHANNELS %in% present
  v <- pick(value, 0)
  v[absent] <- 0
  lo <- pick(lo, NA_real_)
  hi <- pick(hi, NA_real_)
  lo[absent] <- 0
  hi[absent] <- 0
  tibble::tibble(method = method, estimand = "E5", channel = ATTR_CHANNELS, test_id = NA_character_,
                 value = v, lo = lo, hi = hi,
                 note = ifelse(absent, paste0("absent from every path: credit 0; ", note), note))
}

boot_note <- function(over, n_boot) {
  if (n_boot > 0) sprintf("95%% bootstrap over %s (%d reps)", over, n_boot) else "no bootstrap"
}

# Credit matrix (journeys x channels) from long rows of journey index, channel and weight.
credit_matrix <- function(jj, channel, w, n_j) {
  cc <- match(channel, ATTR_CHANNELS)
  m <- numeric(n_j * length(ATTR_CHANNELS))
  if (length(w)) {
    s <- rowsum(w, (cc - 1) * n_j + jj)
    m[as.integer(rownames(s))] <- s[, 1]
  }
  matrix(m, n_j, length(ATTR_CHANNELS), dimnames = list(NULL, ATTR_CHANNELS))
}

boot_quantiles <- function(reps) {
  list(lo = apply(reps, 1, stats::quantile, 0.025, names = FALSE),
       hi = apply(reps, 1, stats::quantile, 0.975, names = FALSE))
}

#' Rule-based attribution A1 to A5.
#'
#' `last` (A1) and `first` (A2) give a conversion to its last or first click
#' (a conversion with no click in its journey is unattributed, as in last-click
#' reports); `linear` (A3), `time_decay` (A4: a run weighs 0.5^(age /
#' half_life_days) at its last contact) and `position` (A5: first and last run
#' `position[1]` and `position[3]`, the middle runs share `position[2]`; two
#' runs split 50/50, one run takes all) split it over the runs of its path,
#' impressions included. `lo`/`hi`: 95% bootstrap over converting journeys
#' (Poisson weights, `n_boot` reps).
attr_rule <- function(j, rule = c("last", "first", "linear", "time_decay", "position"), half_life_days = 7,
                      position = c(0.4, 0.2, 0.4), n_boot = 200, seed = 1) {
  rule <- match.arg(rule)
  if (length(position) != 3 || abs(sum(position) - 1) > 1e-9) stop("position weights must sum to 1")
  j <- as_touches(j)
  n_conv <- length(unique(j$journey_id[j$converted]))
  tc <- j[j$converted & !is.na(j$channel), c("journey_id", "t", "channel", "click", "run", "t_end")]
  if (rule %in% c("last", "first")) {
    cl <- tc[tc$click, ]
    pick <- !duplicated(cl$journey_id, fromLast = rule == "last")
    rows <- data.frame(journey_id = cl$journey_id[pick], channel = cl$channel[pick], w = 1)
    what <- "a click"
  } else {
    key <- tc$journey_id * 1e6 + tc$run
    r <- tc[!duplicated(key, fromLast = TRUE), ]           # one row per run, at its last contact
    first <- !duplicated(r$journey_id)
    idx <- seq_len(nrow(r))
    pos <- idx - cummax(ifelse(first, idx, 0L)) + 1
    n <- as.vector(table(r$journey_id)[as.character(r$journey_id)])
    w <- switch(rule,
      linear = 1 / n,
      time_decay = {
        d <- 0.5^((r$t_end - r$t) / half_life_days)
        d / as.vector(tapply(d, r$journey_id, sum)[as.character(r$journey_id)])
      },
      position = ifelse(n == 1, 1, ifelse(n == 2, 0.5,
                        ifelse(pos == 1, position[1], ifelse(pos == n, position[3], position[2] / pmax(n - 2, 1))))))
    rows <- data.frame(journey_id = r$journey_id, channel = r$channel, w = w)
    what <- "a touch"
  }
  ids <- unique(rows$journey_id)
  m <- credit_matrix(match(rows$journey_id, ids), rows$channel, rows$w, length(ids))
  value <- colSums(m)
  b <- if (length(ids) && n_boot > 0) {
    wts <- with_seed(seed, matrix(stats::rpois(length(ids) * n_boot, 1), length(ids), n_boot))
    boot_quantiles(crossprod(m, wts))
  } else list(lo = NULL, hi = NULL)
  note <- sprintf("%s; %d conversions credited, %d conversion(s) without %s unattributed; %s",
                  rule, length(ids), n_conv - length(ids), what, boot_note("journeys", n_boot))
  make_est(RULE_METHODS[[rule]], value, stats::setNames(b$lo, ATTR_CHANNELS), stats::setNames(b$hi, ATTR_CHANNELS),
           note, present = touched_channels(j))
}

run_markov <- function(cells, seed, nsim, engine = "exact") {
  cells <- cells[cells$total_conversions + cells$total_null > 0, ]
  if (!nrow(cells) || sum(cells$total_conversions) <= 0) return(NULL)
  if (engine == "exact") return(markov_exact(cells))
  r <- ChannelAttribution::markov_model(as.data.frame(cells), "path", "total_conversions", var_null = "total_null",
                                        order = 1, out_more = TRUE, verbose = FALSE, flg_pro = FALSE,
                                        seed = seed, nsim_start = nsim)
  list(credit = stats::setNames(r$result$total_conversions, r$result$channel_name),
       re = stats::setNames(r$removal_effects$removal_effects, r$removal_effects$channel_name))
}

# Removal effects computed exactly from ChannelAttribution's first-order
# transition matrix: P(conversion) from (start) in the absorbing chain, and
# again with each channel's row and column dropped (its arrivals go to null).
# Same definition as markov_model's, without its simulation noise.
markov_exact <- function(cells) {
  out <- utils::capture.output(   # transition_matrix prints an advert for its paid version
    tm <- ChannelAttribution::transition_matrix(as.data.frame(cells), "path", "total_conversions",
                                                var_null = "total_null", order = 1))
  ids <- stats::setNames(tm$channels$channel_name, tm$channels$id)
  tr <- tm$transition_matrix
  relabel <- function(x) ifelse(x %in% names(ids), ids[x], x)
  from <- relabel(tr$channel_from)
  to <- relabel(tr$channel_to)
  st <- c("(start)", unname(ids))
  q <- matrix(0, length(st), length(st), dimnames = list(st, st))
  r <- stats::setNames(numeric(length(st)), st)
  inner <- to %in% st
  q[cbind(from[inner], to[inner])] <- tr$transition_probability[inner]
  conv <- to == "(conversion)"
  r[from[conv]] <- tr$transition_probability[conv]
  p_conv <- function(drop) {
    keep <- setdiff(st, drop)
    solve(diag(length(keep)) - q[keep, keep, drop = FALSE], r[keep])[[1]]
  }
  base <- p_conv(character())
  re <- vapply(unname(ids), function(ch) 1 - p_conv(ch) / base, numeric(1))
  total <- sum(cells$total_conversions)
  list(credit = stats::setNames(total * re / sum(re), names(re)), re = re)
}

#' Markov chain attribution A6 (first order, removal effects; ChannelAttribution).
#'
#' `j` is journey events, touches or path cells (path, total_conversions,
#' total_null). Credit is each channel's removal effect scaled so the credits
#' sum to the conversions of journeys with a touch (attribute
#' `removal_effects`). `engine = "exact"` (default) solves the absorbing chain
#' of ChannelAttribution's transition matrix; `"simulation"` uses
#' `markov_model()`, whose removal effects move by about 5% between seeds on the
#' benchmark's paths. `lo`/`hi`: 95% bootstrap over path cells (Poisson
#' counts, `n_boot` reps); NA when `n_boot` is 0.
attr_markov <- function(j, n_boot = 100, seed = 1, nsim = 1e5, engine = c("exact", "simulation")) {
  engine <- match.arg(engine)
  cells <- as_path_cells(j)
  present <- touched_channels(cells)
  fit <- run_markov(cells, seed, nsim, engine)
  if (is.null(fit)) {
    est <- make_est("A6", NULL, note = "no converting path: no credit", present = present)
    est$lo <- 0
    est$hi <- 0
    attr(est, "removal_effects") <- stats::setNames(rep(0, length(ATTR_CHANNELS)), ATTR_CHANNELS)
    return(est)
  }
  b <- list(lo = NULL, hi = NULL)
  if (n_boot > 0) {
    counts <- with_seed(seed, list(c = matrix(stats::rpois(nrow(cells) * n_boot, cells$total_conversions), nrow(cells)),
                                   n = matrix(stats::rpois(nrow(cells) * n_boot, cells$total_null), nrow(cells))))
    reps <- vapply(seq_len(n_boot), function(i) {
      cb <- cells
      cb$total_conversions <- counts$c[, i]
      cb$total_null <- counts$n[, i]
      r <- run_markov(cb, seed + i, nsim, engine)
      v <- if (is.null(r)) numeric(0) else r$credit
      out <- unname(v[ATTR_CHANNELS])
      out[is.na(out)] <- 0
      out
    }, numeric(length(ATTR_CHANNELS)))
    b <- lapply(boot_quantiles(reps), stats::setNames, ATTR_CHANNELS)
  }
  re <- unname(fit$re[ATTR_CHANNELS])
  re[is.na(re)] <- 0
  note <- sprintf("removal effect %s (%s); credits sum to %g conversions with a touch; %s",
                  formatC(re, format = "f", digits = 3), engine, sum(cells$total_conversions),
                  boot_note("path cells", n_boot))
  est <- make_est("A6", fit$credit, b$lo, b$hi, note, present)
  attr(est, "removal_effects") <- stats::setNames(re, ATTR_CHANNELS)
  est
}

# Exact Shapley values over the seven channels. Cells are channel-set bitmasks
# with journeys n and conversions conv. The rate of a set is its conversions over
# its journeys; v(S) is the conversions if every journey converted at the rate
# of its channels inside S. A set with no journeys takes the highest rate of its
# subsets, the empty set 0 (journeys without a channel are not credited). Then
# v(all) is the conversions of the cells and the values sum to it.
shapley_values <- function(mask, n, conv) {
  k <- length(ATTR_CHANNELS)
  sets <- 0:(2^k - 1)
  nn <- as.numeric(rowsum(n, mask))
  cc <- as.numeric(rowsum(conv, mask))
  mm <- sort(unique(mask))
  rate <- rep(NA_real_, 2^k)
  seen <- nn > 0
  rate[mm[seen] + 1] <- cc[seen] / nn[seen]
  rate[1] <- 0
  bits <- 2^(0:(k - 1))
  size <- vapply(sets, function(s) sum(bitwAnd(s, bits) > 0), numeric(1))
  for (s in sets[order(size)][-1]) {
    if (is.na(rate[s + 1])) {
      sub <- s - bits[bitwAnd(s, bits) > 0]
      rate[s + 1] <- max(rate[sub + 1])
    }
  }
  v <- vapply(sets, function(s) sum(nn * rate[bitwAnd(mm, s) + 1]), numeric(1))
  w <- factorial(size) * factorial(pmax(k - size - 1, 0)) / factorial(k)   # used only for sets missing a channel
  phi <- vapply(seq_len(k), function(c) {
    out <- sets[bitwAnd(sets, bits[c]) == 0]
    sum(w[out + 1] * (v[out + bits[c] + 1] - v[out + 1]))
  }, numeric(1))
  stats::setNames(phi, ATTR_CHANNELS)
}

#' Data-driven Shapley attribution A7, exact over the seven channels (128 coalitions).
#'
#' `j` is journey events, touches, path cells or channel-set cells; only the
#' set of channels of each path matters. v(S) is built from path-level
#' conversion rates (see shapley_values): a coalition with no observed paths
#' takes the highest rate among its subsets, the empty coalition 0, so credits
#' sum to the conversions of journeys with a touch. `lo`/`hi`: 95% bootstrap
#' over cells (Poisson counts, `n_boot` reps).
attr_shapley <- function(j, n_boot = 200, seed = 1) {
  cells <- as_path_cells(j)
  present <- touched_channels(cells)
  bits <- 2^(seq_along(ATTR_CHANNELS) - 1)
  mask <- vapply(path_channels(cells$path), function(p) sum(bits[ATTR_CHANNELS %in% p]), numeric(1))
  n <- cells$total_conversions + cells$total_null
  value <- if (nrow(cells)) shapley_values(mask, n, cells$total_conversions) else NULL
  b <- list(lo = NULL, hi = NULL)
  if (nrow(cells) && n_boot > 0) {
    cb <- with_seed(seed, list(c = matrix(stats::rpois(nrow(cells) * n_boot, cells$total_conversions), nrow(cells)),
                               n = matrix(stats::rpois(nrow(cells) * n_boot, cells$total_null), nrow(cells))))
    reps <- vapply(seq_len(n_boot), function(i) shapley_values(mask, cb$c[, i] + cb$n[, i], cb$c[, i]),
                   numeric(length(ATTR_CHANNELS)))
    b <- lapply(boot_quantiles(reps), stats::setNames, ATTR_CHANNELS)
  }
  note <- sprintf("exact Shapley on path-level conversion rates; credits sum to %g conversions with a touch; a coalition with no paths takes the best rate of its subsets; %s",
                  sum(cells$total_conversions), boot_note("cells", n_boot))
  make_est("A7", value, b$lo, b$hi, note, present)
}

# Journey-level decayed touch counts: x_<channel> = log(1 + sum over the
# journey's touches of 0.5^(age / half_life_days)), age = t_end - t.
conversion_features <- function(j, half_life_days) {
  cols <- paste(sprintf("ln(1 + coalesce(sum(case when channel = '%1$s' then pow(0.5, (t_end - t) / %2$.10g) end), 0)) as x_%1$s",
                        ATTR_CHANNELS, half_life_days), collapse = ",\n")
  duck_query(sprintf("select journey_id, min(person_id) as person_id, min(uf) as uf, bool_or(converted) as converted, %s
                      from tch group by journey_id order by journey_id", cols),
             tch = j[, c("journey_id", "person_id", "uf", "t", "channel", "converted", "t_end")])
}

# Rows of a stratified sample: every converted row of `rows` and `ratio` times
# as many of the others, drawn at random and weighted back to their count.
case_sample <- function(rows, converted, ratio, seed) {
  conv <- rows[converted[rows]]
  null <- rows[!converted[rows]]
  k <- min(length(null), ceiling(ratio * max(length(conv), 1)))
  take <- if (k < length(null)) with_seed(seed, sort(sample(null, k))) else null
  list(idx = c(conv, take), w = c(rep(1, length(conv)), rep(length(null) / max(k, 1), length(take))))
}

# Linear predictor of journeys (rows of x) under draws: intercept, slopes, UF intercepts.
draw_eta <- function(x, uf_idx, b0, b, r) {
  ruf <- if (is.null(r)) 0 else {
    m <- t(r)[uf_idx, , drop = FALSE]
    m[is.na(m)] <- 0
    m
  }
  x %*% t(b) + rep(b0, each = nrow(x)) + ruf
}

#' Touchpoint conversion model A8 (Li and Kannan 2014): hierarchical logistic in brms.
#'
#' One row per journey: converted ~ decayed touch counts by channel (see
#' conversion_features, half-life `half_life_days`) + (1 | uf), bernoulli,
#' normal(0, `prior_sd`) slopes. People are split into a fit set and a
#' `holdout` share; each set is a stratified sample, every converted journey
#' and `ratio` times as many others drawn with the seed and weighted back
#' (brms `weights()`). Credit of a channel: expected conversions lost when its
#' touches are set to zero, summed over every journey with a touch, posterior
#' mean and 95% interval over `draws` draws. A channel with no touch is left out
#' of the model and gets 0. Attributes: `calibration` (slope and intercept of the
#' held-out outcome on the predicted log-odds, weighted, with a 95% interval) and
#' `fit` (sizes, runtime, worst R-hat, divergences).
attr_conversion <- function(j, half_life_days = 7, ratio = 4, holdout = 0.2, chains = 4, iter = 1000,
                            draws = 200, seed = 1, prior_sd = 1) {
  t0 <- proc.time()[["elapsed"]]
  j <- as_touches(j)
  d <- conversion_features(j, half_life_days)
  xcols <- paste0("x_", ATTR_CHANNELS)
  present <- ATTR_CHANNELS[vapply(xcols, function(x) any(d[[x]] > 0), logical(1))]
  use <- paste0("x_", present)
  if (!length(use) || !any(d$converted)) {
    est <- make_est("A8", NULL, note = "no touch or no conversion: no credit", present = present)
    est$lo <- 0
    est$hi <- 0
    return(est)
  }
  persons <- sort(unique(d$person_id))
  hold <- d$person_id %in% with_seed(seed, sample(persons, round(holdout * length(persons))))
  fs <- case_sample(which(!hold), d$converted, ratio, seed + 1)
  hs <- case_sample(which(hold), d$converted, ratio, seed + 2)
  dat <- as.data.frame(d[fs$idx, c("uf", use)])
  dat$y <- as.integer(d$converted[fs$idx])
  dat$w <- fs$w
  form <- stats::as.formula(paste("y | weights(w) ~ 1 +", paste(use, collapse = " + "), "+ (1 | uf)"))
  cache <- file.path(tools::R_user_dir("mixfit", "cache"), "brms")
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  old <- options(cmdstanr_write_stan_file_dir = cache)   # compiled programs are reused across sessions
  on.exit(options(old), add = TRUE)
  # brms attaches rstan, whose banner and "built under R 4.4.3" warnings (the environment's
  # binaries) are muffled; any other warning passes. Divergences are counted in `fit`, so
  # cmdstanr's own diagnostic print is off.
  fit <- withCallingHandlers(
    brms::brm(form, data = dat, family = brms::bernoulli(),
              prior = brms::set_prior(sprintf("normal(0, %g)", prior_sd), class = "b"),
              backend = "cmdstanr", chains = chains, cores = chains, iter = iter, warmup = floor(iter / 2),
              init = 0, seed = seed, refresh = 0, silent = 2, control = list(adapt_delta = 0.95),
              diagnostics = NULL),
    packageStartupMessage = function(m) invokeRestart("muffleMessage"),
    warning = function(w) {
      if (grepl("(built under|compilado no) R vers", conditionMessage(w))) invokeRestart("muffleWarning")
    })
  dm <- posterior::as_draws_matrix(fit)
  keep <- unique(round(seq(1, nrow(dm), length.out = min(draws, nrow(dm)))))
  b0 <- as.numeric(dm[keep, "b_Intercept"])
  b <- matrix(as.numeric(dm[keep, paste0("b_", use)]), length(keep))
  ufs <- sort(unique(as.character(dat$uf)))
  r <- matrix(as.numeric(dm[keep, sprintf("r_uf[%s,Intercept]", ufs)]), length(keep), dimnames = list(NULL, ufs))
  x <- as.matrix(d[, use])
  uf_idx <- match(as.character(d$uf), ufs)
  touched <- which(rowSums(x) > 0)
  cred <- matrix(0, length(keep), length(use))
  for (rows in split(touched, ceiling(seq_along(touched) / 50000))) {
    xc <- x[rows, , drop = FALSE]
    eta <- draw_eta(xc, uf_idx[rows], b0, b, r)
    p <- stats::plogis(eta)
    for (k in seq_along(use)) {
      nz <- xc[, k] > 0
      if (!any(nz)) next
      cut <- eta[nz, , drop = FALSE] - outer(xc[nz, k], b[, k])
      cred[, k] <- cred[, k] + colSums(p[nz, , drop = FALSE] - stats::plogis(cut))
    }
  }
  ph <- rowMeans(stats::plogis(draw_eta(x[hs$idx, , drop = FALSE], uf_idx[hs$idx], b0, b, r)))
  lp <- stats::qlogis(pmin(pmax(ph, 1e-12), 1 - 1e-12))
  yh <- as.numeric(d$converted[hs$idx])
  cal_fit <- stats::glm(yh ~ lp, weights = hs$w, family = stats::quasibinomial())
  co <- summary(cal_fit)$coefficients
  cal <- list(slope = co["lp", 1], slope_lo = co["lp", 1] - 1.96 * co["lp", 2],
              slope_hi = co["lp", 1] + 1.96 * co["lp", 2], intercept = co["(Intercept)", 1],
              n_holdout = length(hs$idx), n_holdout_conv = sum(d$converted[hs$idx]))
  np <- brms::nuts_params(fit)
  info <- list(runtime_s = proc.time()[["elapsed"]] - t0, n_journeys = nrow(d), n_fit = length(fs$idx),
               n_fit_conv = sum(dat$y), n_fit_null = sum(dat$y == 0), null_weight = max(fs$w),
               max_rhat = max(brms::rhat(fit), na.rm = TRUE),
               divergences = sum(np$Value[np$Parameter == "divergent__"]),
               draws = length(keep), chains = chains, iter = iter, channels = present)
  value <- stats::setNames(colMeans(cred), present)
  q <- apply(cred, 2, stats::quantile, c(0.025, 0.975), names = FALSE)
  note <- sprintf("removal credit, posterior mean and 95%% interval (%d draws); fit on %d journeys (%d converted, %d others weighted %.1f); calibration slope %.2f [%.2f, %.2f] on %d held-out journeys",
                  length(keep), info$n_fit, info$n_fit_conv, info$n_fit_null, info$null_weight,
                  cal$slope, cal$slope_lo, cal$slope_hi, cal$n_holdout)
  est <- make_est("A8", value, stats::setNames(q[1, ], present), stats::setNames(q[2, ], present), note, present)
  attr(est, "calibration") <- cal
  attr(est, "fit") <- info
  est
}

#' Served and held-out cells of the retargeting ghost holdout.
#'
#' Person-weeks (weeks from Monday 2024-09-30, day -1) with a retargeting
#' impression are served; those with a ghost row (an impression the platform
#' would have shown, logged and withheld) are held out. Purchases count in the
#' same week. Returns group, n (person-weeks), purchases, purchases2 (sum of squares).
ghost_cells <- function(ev) {
  ev <- events_frame(ev)
  ev <- ev[(ev$event %in% c("impression", "ghost") & ev$channel == "retarget") | ev$event == "purchase",
           c("person_id", "t", "event", "channel")]
  week <- floor((ev$t + 1) / 7)
  key <- ev$person_id * 100 + week
  ch <- as.character(ev$channel)
  ev_t <- as.character(ev$event)
  bk <- key[ev_t == "purchase"]
  ub <- unique(bk)
  nb <- tabulate(match(bk, ub), length(ub))
  cell <- function(rows) {
    k <- unique(key[rows])
    y <- nb[match(k, ub)]
    y[is.na(y)] <- 0
    c(n = length(k), purchases = sum(y), purchases2 = sum(y^2))
  }
  s <- cell(ev_t == "impression" & ch == "retarget")
  h <- cell(ev_t == "ghost" & ch == "retarget")
  tibble::tibble(group = c("served", "held_out"), n = c(s[["n"]], h[["n"]]),
                 purchases = c(s[["purchases"]], h[["purchases"]]), purchases2 = c(s[["purchases2"]], h[["purchases2"]]))
}

#' Retargeting lift from the ghost holdout A9 (Johnson, Lewis and Nubbemeyer 2017).
#'
#' `j` is journey events or ghost cells (group served / held_out, n,
#' purchases[, purchases2]). Extra purchases = (purchases per served
#' person-week - per held-out person-week) x served person-weeks x `scale`,
#' where `scale` is the platform's served impressions over the impressions
#' in `j` (1 when `j` holds every person). 95% normal interval; the variance per
#' person-week is the sample variance, or the mean (Poisson) when only counts
#' were released.
attr_ghost <- function(j, scale = 1) {
  cells <- if ("group" %in% names(j)) j else ghost_cells(j)
  s <- cells[cells$group == "served", ]
  h <- cells[cells$group == "held_out", ]
  var_of <- function(x) {
    m <- x$purchases / x$n
    if ("purchases2" %in% names(x) && !is.na(x$purchases2)) (x$purchases2 - x$n * m^2) / (x$n - 1) else m
  }
  ms <- s$purchases / s$n
  mh <- h$purchases / h$n
  lift <- ms - mh
  value <- lift * s$n * scale
  se <- sqrt(var_of(s) / s$n + var_of(h) / h$n) * s$n * scale
  note <- sprintf("ghost holdout: %d served and %d held-out person-weeks; purchases per person-week %.5f vs %.5f (lift %.5f) x %d served x scale %.3f",
                  as.integer(s$n), as.integer(h$n), ms, mh, lift, as.integer(s$n), scale)
  tibble::tibble(method = "A9", estimand = "E5", channel = "retarget", test_id = NA_character_,
                 value = value, lo = value - 1.96 * se, hi = value + 1.96 * se, note = note)
}

#' Journeys of a signal-loss arm.
#'
#' `none` returns `j_full`: the ORACLE journeys, tracked or not
#' (journeys_full.parquet), the no-signal-loss arm of spec 4.1. `observed`
#' returns `j_obs`, the tracked rows (the journeys mart). `heavy` is a design
#' arm under the same oracle exception: it applies the world's
#' own loss rule (mixsim journeys `finish`, world `channel_untracked`) to the
#' oracle rows with a fresh seeded person-level consent U ~ Uniform(0, 1): a row
#' is tracked when U >= min(s_heavy[week] x untracked_mult[channel], 1), with
#' multiplier 1 for site rows (visits and purchases). s_heavy is the world's
#' schedule (`tracking`: start, end, rise_from, rise_to) times one scale,
#' chosen so that `loss` of the purchases is untracked (`target = "purchases"`,
#' the default: the schedule is the untracked share of conversions)
#' or `loss` of the journey rows (`target = "rows"`, which TV impressions
#' dominate). The estimators see only the rows it marks tracked. Attributes:
#' target, scale (the one used), scale_purchases and scale_rows (both targets),
#' untracked_rows, untracked_purchases, untracked_by_channel (share of media
#' rows lost), loss.
signal_arm <- function(j_full, j_obs, arm = c("none", "observed", "heavy"), loss = 0.70, seed = 20261219,
                       untracked_mult = NULL, tracking = NULL, target = c("purchases", "rows")) {
  arm <- match.arg(arm)
  target <- match.arg(target)
  if (arm == "none") return(j_full)
  if (arm == "observed") return(j_obs)
  if (is.null(untracked_mult) || is.null(tracking)) {
    stop("the heavy arm needs the world's untracked_mult by channel and its tracking schedule")
  }
  ev <- events_frame(j_full)
  # weeks from Monday 2024-09-30 (day -1), as the world logs them
  n_weeks <- floor((JOURNEY_DAYS + 1) / 7) + 1
  week <- pmin(pmax(floor((ev$t + 1) / 7), 0), n_weeks - 1)
  monday <- as.Date(JOURNEY_START) - 1 + 7 * (0:(n_weeks - 1))
  t0 <- as.Date(tracking$rise_from)
  t1 <- as.Date(tracking$rise_to)
  frac <- pmin(pmax(as.numeric(monday - t0) / as.numeric(t1 - t0), 0), 1)
  sched <- tracking$start + (tracking$end - tracking$start) * frac
  ev_t <- as.character(ev$event)
  ch <- as.character(ev$channel)
  mult <- unname(untracked_mult[ch])
  mult[is.na(mult) | ev_t %in% c("visit", "purchase")] <- 1
  base <- sched[week + 1] * mult
  u <- with_seed(seed, stats::runif(max(ev$person_id) + 1))[ev$person_id + 1]
  # U < min(c x base, 1) iff U / base < c (U < 1), so the scale c leaving `loss`
  # of the purchases (or of the rows) untracked is that quantile of U / base
  # over the purchase rows (or over all rows)
  is_p <- ev_t == "purchase"
  if (!any(is_p)) stop("the heavy arm needs purchase rows in the oracle journeys")
  scale_p <- stats::quantile((u / base)[is_p], loss, type = 1, names = FALSE)
  scale_r <- stats::quantile(u / base, loss, type = 1, names = FALSE)
  scale <- if (target == "purchases") scale_p else scale_r
  tracked <- u >= pmin(scale * base, 1)
  media <- !ev_t %in% c("visit", "purchase", "ghost")
  lost <- vapply(names(untracked_mult), function(c) {
    m <- media & ch == c
    if (any(m)) 1 - mean(tracked[m]) else NA_real_
  }, numeric(1))
  out <- j_full[tracked, , drop = FALSE]
  attr(out, "target") <- target
  attr(out, "scale") <- scale
  attr(out, "scale_purchases") <- scale_p
  attr(out, "scale_rows") <- scale_r
  attr(out, "untracked_rows") <- 1 - mean(tracked)
  attr(out, "untracked_purchases") <- 1 - mean(tracked[is_p])
  attr(out, "untracked_by_channel") <- lost
  attr(out, "loss") <- loss
  out
}

#' People sampled per UF in a journeys parquet file (its mixsim metadata).
journey_sample <- function(path) {
  meta <- arrow::read_parquet(path, as_data_frame = FALSE)$metadata
  unlist(jsonlite::fromJSON(meta[["mixsim.sample_per_uf"]]))
}

#' Per-person totals of the journey measures, summed over people.
#'
#' Events of the parquet file `path` with ts in [from, to): impressions (sum of
#' exposures), clicks, ghost impressions and purchases by channel, visits and
#' purchases of all channels. Returns channel, measure, s (sum of the per-person
#' totals) and s2 (sum of their squares), for the pre-check's standard errors.
journey_measures <- function(path, from, to) {
  con <- DBI::dbConnect(duckdb::duckdb())
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  tibble::as_tibble(DBI::dbGetQuery(con, sprintf("
    with e as (
      select person_id, cast(event as varchar) as ev, cast(channel as varchar) as ch, value
      from read_parquet('%s') where ts >= timestamp '%s' and ts < timestamp '%s'),
    m as (
      select person_id, ch, 'impressions' as measure, sum(value) as x from e where ev = 'impression' group by all
      union all select person_id, ch, 'clicks', count(*) from e where ev = 'click' group by all
      union all select person_id, ch, 'ghost', sum(value) from e where ev = 'ghost' group by all
      union all select person_id, ch, 'purchases', count(*) from e where ev = 'purchase' group by all
      union all select person_id, 'all', 'visits', count(*) from e where ev = 'visit' group by all
      union all select person_id, 'all', 'purchases', count(*) from e where ev = 'purchase' group by all)
    select ch as channel, measure, cast(sum(x) as double) as s, cast(sum(x * x) as double) as s2
    from m group by all order by all", path, from, to)))
}

#' What the journey sample should hold, from the weekly panel.
#'
#' Weeks of `panel` (the mart mmm_geo_week) in [from, to), each UF scaled by
#' people sampled over population (`sample` named by UF, `pop` with uf and
#' pop). TV exposures: `tv_audience` x sampled people x effective GRP / 100,
#' effective GRP being own GRP plus `tv_spillover` x the mean GRP of the
#' adjacent UFs (`adjacency`: uf, neighbors separated by spaces). Ghost
#' impressions: served impressions x holdout / (1 - holdout). Affiliate
#' purchases: the network's reported conversions. Returns channel, measure, expected.
journey_expected <- function(panel, sample, pop, adjacency, from, to, tv_audience, tv_spillover, holdout_share) {
  p <- panel[panel$week >= as.Date(from) & panel$week < as.Date(to), ]
  w <- unname(sample[p$uf] / pop$pop[match(p$uf, pop$uf)])
  ex <- function(col) sum(p[[col]] * w)
  ufs <- sort(unique(p$uf))
  a <- matrix(0, length(ufs), length(ufs), dimnames = list(ufs, ufs))
  for (i in seq_len(nrow(adjacency))) {
    if (!adjacency$uf[i] %in% ufs) next
    nb <- intersect(strsplit(adjacency$neighbors[i], " ")[[1]], ufs)
    if (length(nb)) a[adjacency$uf[i], nb] <- 1 / length(nb)
  }
  g <- tapply(p$grp_tv, list(p$uf, as.character(p$week)), sum)[ufs, , drop = FALSE]
  eff <- (g + tv_spillover * a %*% g) / 100
  tv <- tv_audience * sum(unname(sample[ufs]) * rowSums(eff))
  rows <- list(
    c("tv", "impressions", tv),
    c("video", "impressions", ex("impr_video")), c("video", "clicks", ex("clicks_video")),
    c("social", "impressions", ex("impr_social")), c("social", "clicks", ex("clicks_social")),
    c("retarget", "impressions", ex("impr_retarget")), c("retarget", "clicks", ex("clicks_retarget")),
    c("retarget", "ghost", ex("impr_retarget") * holdout_share / (1 - holdout_share)),
    c("search_generic", "impressions", ex("impr_search_generic")),
    c("search_generic", "clicks", ex("clicks_search_generic")),
    c("search_brand", "impressions", ex("impr_search_brand")), c("search_brand", "clicks", ex("clicks_search_brand")),
    c("affiliate", "clicks", ex("clicks_affiliate")), c("affiliate", "purchases", ex("platform_conv_affiliate")),
    c("all", "visits", ex("visits")), c("all", "purchases", ex("orders")))
  tibble::tibble(channel = vapply(rows, `[`, "", 1), measure = vapply(rows, `[`, "", 2),
                 expected = as.numeric(vapply(rows, `[`, "", 3)))
}

#' Pre-check: journeys against the weekly panel, per channel and measure.
#'
#' `measures` from journey_measures(), `expected` from journey_expected(),
#' `n_people` the people sampled (those without the event count as 0). The
#' standard error of a journey total is sqrt(n var) of the per-person totals;
#' a row passes when the journey total is within `z_max` standard errors of the
#' panel's expectation (the panel's own noise, at population scale, is negligible).
attr_precheck <- function(measures, expected, n_people, z_max = 4) {
  m <- measures[match(paste(expected$channel, expected$measure), paste(measures$channel, measures$measure)), ]
  s <- ifelse(is.na(m$s), 0, m$s)
  s2 <- ifelse(is.na(m$s2), 0, m$s2)
  se <- sqrt(n_people * (s2 - s^2 / n_people) / (n_people - 1))
  e <- expected$expected
  z <- (s - e) / se
  tibble::tibble(channel = expected$channel, measure = expected$measure, journeys = s, expected = e,
                 rel_diff = s / e - 1, se = se, z = z, pass = !is.na(z) & abs(z) <= z_max)
}

#' Score attribution credit against E5.
#'
#' `truth` has channel and value (E5 incremental purchases). Rows of `est` are
#' grouped by every column but the estimate fields (method and, when present,
#' arm, privacy level or draw). Per channel: credit share against E5's share
#' (primary), and credit rescaled to E5's total against E5 (secondary). Per
#' group: mean absolute share error, Spearman rank correlation of credit and
#' E5 (NA when credit is constant), mean absolute level error and its sum over
#' E5's total. Returns list(channels, summary).
attr_score <- function(est, truth) {
  keys <- setdiff(names(est), c("estimand", "channel", "test_id", "value", "lo", "hi", "note"))
  if (anyDuplicated(truth$channel)) stop("the truth has a channel more than once")
  tv <- unname(truth$value[match(ATTR_CHANNELS, truth$channel)])
  grp <- interaction(est[keys], drop = TRUE, lex.order = TRUE)
  parts <- lapply(split(est, grp), function(g) {
    credit <- unname(g$value[match(ATTR_CHANNELS, g$channel)])
    credit[is.na(credit)] <- 0
    total <- sum(credit)
    share <- if (total > 0) credit / total else rep(NA_real_, length(credit))
    tshare <- tv / sum(tv)
    level <- share * sum(tv)
    ch <- tibble::tibble(g[rep(1, length(ATTR_CHANNELS)), keys], channel = ATTR_CHANNELS, credit = credit,
                         share = share, truth = tv, truth_share = tshare, share_error = share - tshare,
                         level = level, level_error = level - tv)
    rho <- if (total > 0 && stats::sd(credit) > 0) stats::cor(credit, tv, method = "spearman") else NA_real_
    sm <- tibble::tibble(g[1, keys], total_credit = total, mae_share = mean(abs(share - tshare)),
                         max_share_error = max(abs(share - tshare)), spearman = rho,
                         mae_level = mean(abs(level - tv)), level_error_share = sum(abs(level - tv)) / sum(tv))
    list(ch = ch, sm = sm)
  })
  list(channels = do.call(rbind, lapply(parts, `[[`, "ch")), summary = do.call(rbind, lapply(parts, `[[`, "sm")))
}
