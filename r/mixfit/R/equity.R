# Regional reach of a plan (spec section 4.5): where the media money lands by
# region, before and after a plan, and the min_reach constraint of the
# optimizer. Reach here is spend-based (ruling R71): a region's media spend,
# each channel keeping its UF pattern of the reference year.

#' Each channel's share of its spend by region over `year` of `panel`
#' (channels x regions). `regions`: data frame (uf, region).
region_shares <- function(panel, channels, regions, year = 2024) {
  d <- panel[format(panel$week, "%Y") == as.character(year), ]
  reg <- regions$region[match(d$uf, regions$uf)]
  if (anyNA(reg)) stop("regions lack UFs of the panel: ", paste(unique(d$uf[is.na(reg)]), collapse = " "))
  levels <- sort(unique(regions$region))
  S <- t(vapply(channels, function(ch) {
    s <- tapply(d[[paste0("spend_", ch)]], factor(reg, levels = levels), sum)
    s[is.na(s)] <- 0
    if (sum(s) > 0) s / sum(s) else rep(1 / length(levels), length(levels))
  }, numeric(length(levels))))
  dimnames(S) <- list(channels, levels)
  S
}

#' Media spend by region before (the `current` plan) and after `plan` (both
#' named by channel, or tibbles channel, spend), each channel spread by its
#' shares of `year` (region_shares). tibble(region, before, after, change,
#' change_pct).
reach_by_region <- function(plan, panel, current, regions, year = 2024) {
  as_named <- function(p) if (is.data.frame(p)) stats::setNames(p$spend, p$channel) else p
  plan <- as_named(plan)
  current <- as_named(current)
  ch <- intersect(names(current), names(plan))
  S <- region_shares(panel, ch, regions, year)
  before <- colSums(current[ch] * S)
  after <- colSums(plan[ch] * S)
  tibble::tibble(region = colnames(S), before = as.numeric(before), after = as.numeric(after),
                 change = as.numeric(after - before), change_pct = as.numeric(100 * (after / before - 1)))
}

#' The min_reach argument of optimize_budget: every region keeps at least
#' `floor` of its current media spend (ruling R71: 0.95).
min_reach_of <- function(panel, channels, regions, floor = 0.95, year = 2024) {
  list(shares = region_shares(panel, channels, regions, year), floor = floor)
}

#' Cost of min_reach: the objective (posterior mean of incremental sales)
#' given up by the constrained plan against the free one, in R$ and in % of
#' the free plan's gain over the current plan.
reach_cost <- function(free, held) {
  v_free <- attr(free, "value")
  v_held <- attr(held, "value")
  gain <- v_free - attr(free, "value_current")
  tibble::tibble(value_free = v_free, value_held = v_held, cost = v_free - v_held,
                 cost_pct_of_gain = if (gain > 0) 100 * (v_free - v_held) / gain else NA_real_)
}
