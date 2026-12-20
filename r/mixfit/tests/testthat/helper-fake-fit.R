# A Stan-shaped mmm_fit without Stan: the meta of mmm_data() on a small panel
# and posterior draws made up here, with plausible magnitudes. The functions
# that read a fit (response, decomposition, budget, value of information) are
# accounting on the draws, so they can be checked on these fits in seconds.

skip_if_no_cmdstan <- function() {
  skip_if_not_installed("cmdstanr")
  skip_if(is.na(cmdstanr::cmdstan_version(error_on_NA = FALSE)), "CmdStan not installed")
}

# Small UF-week panel: `ufs` of different sizes, 156 weekly rows each from
# 2022-01-03, spend of `channels` (some weeks dark), brand queries and a
# demand control. `zero` names channels with no spend at all.
fake_panel <- function(channels = c("tv", "social", "search_brand"), ufs = c("AA", "BB", "CC"),
                       n_weeks = 156, zero = character(), seed = 3) {
  set.seed(seed)
  week <- seq(as.Date("2022-01-03"), by = 7, length.out = n_weeks)
  size <- stats::setNames(seq(1, 0.4, length.out = length(ufs)), ufs)
  rows <- lapply(ufs, function(u) {
    d <- tibble::tibble(uf = u, week = week)
    for (ch in channels) {
      s <- 3e5 * size[[u]] * exp(0.4 * stats::rnorm(n_weeks)) * (stats::runif(n_weeks) > 0.2)
      d[[paste0("spend_", ch)]] <- if (ch %in% zero) 0 else s
    }
    d$brand_queries <- 2e5 * size[[u]] * exp(0.1 * stats::rnorm(n_weeks))
    d$pmc_demand <- 1e6 * size[[u]] * exp(0.05 * sin(2 * pi * seq_len(n_weeks) / 52))
    d$sales <- 5e7 * size[[u]] * exp(0.05 * stats::rnorm(n_weeks))
    d$promo_depth <- 0
    d
  })
  do.call(rbind, rows)
}

# fake_panel with affiliate paid by sale (ruling R72): its attributed
# conversions are about its spend over 7% commission and a R$ 650 order, with
# noise, so its cost (commission rate x attributed sales) differs week by week
# from the exported spend.
affiliate_panel <- function(channels = c("tv", "social", "affiliate"), seed = 3, ...) {
  panel <- fake_panel(channels = channels, seed = seed, ...)
  set.seed(seed + 100)
  panel$orders <- panel$sales / 650
  panel$platform_conv_affiliate <- panel$spend_affiliate / 0.07 / 650 * exp(0.2 * stats::rnorm(nrow(panel)))
  panel
}

# A fit of `spec` on `panel` whose draws are made up: `beta` (sales per unit of
# mean spend at full saturation, by channel) times lognormal noise of SD
# `spread` across draws (one number, or named by channel), UF deviations of SD 0.05; base at 80% of each UF's
# sales; brand queries path (when spec has brand_queries) with b = 0.1 and
# gamma = 0.2. `same = TRUE` repeats one draw (a degenerate posterior).
# Prior-only channels (spec$prior_only) get their lognormal(0, 1) draws.
fake_fit <- function(panel, spec = mmm_spec(hier = TRUE), beta = NULL, spread = 0.2, n_draws = 200,
                     shapes = NULL, same = FALSE, seed = 1, fit_end = max(panel$week)) {
  set.seed(seed)
  dat <- mmm_data(panel, spec, fit_end)
  ch <- dat$meta$channels
  C <- length(ch)
  U <- length(dat$meta$ufs)
  if (is.null(beta)) beta <- stats::setNames(seq(4, 1, length.out = C), ch)
  if (is.null(shapes)) shapes <- tibble::tibble(channel = ch, decay = 0.5, kappa = 1, slope = 1)
  n <- if (same) 1 else n_draws
  d <- list()
  for (c in seq_len(C)) {
    sp <- if (length(spread) > 1) spread[[ch[c]]] else spread
    b <- beta[[ch[c]]] * exp(sp * stats::rnorm(n))
    d[[sprintf("beta[%d]", c)]] <- b
    for (u in seq_len(U)) d[[sprintf("beta_u[%d,%d]", c, u)]] <- b * exp(0.05 * stats::rnorm(n))
    d[[sprintf("decay[%d]", c)]] <- rep(shapes$decay[match(ch[c], shapes$channel)], n)
    d[[sprintf("kappa[%d]", c)]] <- rep(shapes$kappa[match(ch[c], shapes$channel)], n)
    d[[sprintf("slope[%d]", c)]] <- rep(shapes$slope[match(ch[c], shapes$channel)], n)
    d[[sprintf("gamma[%d]", c)]] <- if (c %in% dat$meta$med$channels) 0.2 + 0.02 * stats::rnorm(n) else rep(0, n)
    d[[sprintf("iroas[%d]", c)]] <- b
  }
  s <- dat$stan
  for (u in seq_len(U)) d[[sprintf("alpha[%d]", u)]] <- log(0.8 * s$size[u]) + 0.01 * stats::rnorm(n)
  d$trend_coef <- 0.01 * stats::rnorm(n)
  for (k in seq_len(s$K)) d[[sprintf("fourier_coef[%d]", k)]] <- 0.02 * stats::rnorm(n)
  for (h in seq_len(s$H)) d[[sprintf("holiday_coef[%d]", h)]] <- 0.02 * stats::rnorm(n)
  d$promo_coef <- 0.01 * stats::rnorm(n)
  for (p in seq_len(s$P)) d[[sprintf("ctrl_coef[%d]", p)]] <- 0.1 + 0.01 * stats::rnorm(n)
  d$sigma <- 0.05 + 0.001 * abs(stats::rnorm(n))
  if (s$med == 1) {
    for (u in seq_len(U)) d[[sprintf("bq_alpha[%d]", u)]] <- 0.01 * stats::rnorm(n)
    for (k in seq_len(2 + s$K + s$H)) d[[sprintf("bq_season[%d]", k)]] <- 0.01 * stats::rnorm(n)
    d[["sigma_bq[1]"]] <- 0.5 + 0.01 * abs(stats::rnorm(n))
  }
  d <- as.data.frame(d, check.names = FALSE)
  if (same) d <- d[rep(1, n_draws), , drop = FALSE]
  po <- prior_only_draws(dat$meta, nrow(d), seed)          # ruling R73: as fit_mmm draws them
  if (ncol(po)) d <- cbind(d, po)
  structure(list(draws = posterior::as_draws_df(d), spec = spec, diag = tibble::tibble(rhat_max = 1),
                 method = method_label(spec), channels = ch, all_channels = panel_channels(panel),
                 meta = dat$meta, type = "stan", cache = new.env(parent = emptyenv())),
            class = "mmm_fit")
}
