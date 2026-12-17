// Marketing mix model: one program with switches (hier, controls, roi_prior).
//
// Sales in UF u and week t (UF-major long vectors, observation i = (u-1)*T + t):
//   sales[u,t] = exp(log_base[u,t]) + sum_c beta[c,u] * xbar[c,u] * hill(adstock_geo(x[c,u,t]))
//   log_base   = UF intercept + trend + Fourier(52, K pairs) + holidays + promo + controls
// with Student-t errors whose scale is sigma times the UF's mean sales.
//
// x is spend over the UF's mean weekly spend of the channel (xbar), so the
// half saturation kappa is in units of the usual pressure and saturation is
// per head in every UF; beta is the sales one unit of mean spend brings at
// full saturation, comparable across UFs. hier = 0: one beta per channel;
// hier = 1: beta[c,u] = beta_c * exp(z[c,u] * tau_c).
//
// Each channel is parameterised by its iROAS over the fit window (incremental
// sales over spend, both summed over UFs and weeks), so an experiment's ROI
// enters as a prior directly (normal, truncated at 0); beta follows from it.
// Default prior: lognormal(log 1, 1).
//
// Sampling coordinates: the data pin down the sales all media bring together
// far better than its split across channels (spend of every channel follows
// demand), so the sampler moves on the media total (sum of iroas x spend) and
// its split across channels (a simplex). iroas = total x share / spend; the
// log Jacobian of that map, (C - 1) log(total), is added to the target, so
// the priors on iroas and the posterior are unchanged.
//
// Within-chain parallelism: reduce_sum over UFs for the likelihood. The
// media terms are computed once per gradient for every UF, because beta needs
// the saturation summed over all UFs.
functions {
  // geometric adstock weights over lags 0..L, normalised to sum 1
  vector adstock_weights(real decay, int L) {
    vector[L + 1] w;
    for (l in 0:L) w[l + 1] = decay ^ l;
    return w / sum(w);
  }

  // Hill saturation z^s / (z^s + kappa^s), written as a logistic in log z
  vector hill(vector z, real kappa, real slope) {
    return inv_logit(slope * (log(z + 1e-9) - log(kappa)));
  }

  real partial_sum(array[] vector mu_slice, int start, int end,
                   array[] vector y, vector size, real sigma, real nu) {
    real lp = 0;
    for (i in 1:size(mu_slice)) {
      int u = start + i - 1;
      lp += student_t_lpdf(y[u] | nu, mu_slice[i], sigma * size[u]);
    }
    return lp;
  }
}
data {
  int<lower=1> U;                        // UFs (1 for the national model)
  int<lower=1> T;                        // weeks in the fit window
  int<lower=1> C;                        // channels
  int<lower=0> L;                        // max adstock lag
  int<lower=0, upper=1> hier;
  array[C] matrix[U, T + L] x;           // spend / xbar; the first L columns pad the start
  matrix<lower=0>[C, U] xbar;            // mean weekly spend by channel and UF, sales units
  vector<lower=0>[C] spend;              // channel spend over the window, sales units
  array[U] vector[T] y;                  // sales, sales units
  vector<lower=0>[U] size;               // mean weekly sales by UF, sales units
  vector[T] trend;                       // years from the middle of the window
  int<lower=0> K;
  matrix[T, K] fourier;
  int<lower=0> H;
  matrix[T, H] holidays;
  vector[T] promo;
  int<lower=0> P;
  array[P] matrix[U, T] ctrl;            // standardised controls
  array[C] int<lower=0, upper=1> has_prior;
  vector[C] prior_mean;
  vector<lower=0>[C] prior_sd;
  real<lower=1> nu;                      // Student-t degrees of freedom
  int<lower=1> grainsize;
}
transformed data {
  int N = U * T;
  array[N] int uf_of;
  array[N] int t_of;
  array[C] matrix[N, L + 1] xlag;        // xlag[c][i, l + 1] = x at lag l
  matrix[N, P] ctrl_long;
  for (u in 1:U) {
    for (t in 1:T) {
      int i = (u - 1) * T + t;
      uf_of[i] = u;
      t_of[i] = t;
      for (c in 1:C) {
        for (l in 0:L) xlag[c][i, l + 1] = x[c][u, L + t - l];
      }
      for (p in 1:P) ctrl_long[i, p] = ctrl[p][u, t];
    }
  }
  vector[U] log_size = log(size);
}
parameters {
  vector[U] alpha;
  real trend_coef;
  vector[K] fourier_coef;
  vector[H] holiday_coef;
  real promo_coef;
  vector[P] ctrl_coef;
  real<lower=0> media_total;             // sum over channels of iroas x spend, sales units
  simplex[C] media_share;                // split of media_total across channels
  vector<lower=0, upper=1>[C] decay;
  vector<lower=0>[C] kappa;
  vector<lower=0>[C] slope;
  vector<lower=0>[hier ? C : 0] tau;
  array[hier ? C : 0] vector[hier ? U : 0] z;
  real<lower=0> sigma;
}
transformed parameters {
  vector<lower=0>[C] iroas = media_total * media_share ./ spend;
}
model {
  vector[T] season = trend * trend_coef + fourier * fourier_coef + holidays * holiday_coef
                     + promo * promo_coef;
  vector[N] mu = exp(alpha[uf_of] + season[t_of] + ctrl_long * ctrl_coef);
  for (c in 1:C) {
    vector[N] h = hill(xlag[c] * adstock_weights(decay[c], L), kappa[c], slope[c]);
    vector[U] w = xbar[c]';
    if (hier) w = w .* exp(z[c] * tau[c]);
    vector[N] wh = w[uf_of] .* h;
    mu += (iroas[c] * spend[c] / sum(wh)) * wh;
  }
  array[U] vector[T] mu_uf;
  for (u in 1:U) mu_uf[u] = mu[((u - 1) * T + 1):(u * T)];
  target += reduce_sum(partial_sum, mu_uf, grainsize, y, size, sigma, nu);

  alpha ~ normal(log_size, 1);
  trend_coef ~ normal(0, 0.5);
  fourier_coef ~ normal(0, 0.5);
  holiday_coef ~ normal(0, 0.5);
  promo_coef ~ normal(0, 2);
  ctrl_coef ~ normal(0, 1);
  target += (C - 1) * log(media_total);   // Jacobian of (total, share) to iroas
  for (c in 1:C) {
    if (has_prior[c]) target += normal_lpdf(iroas[c] | prior_mean[c], prior_sd[c]);
    else target += lognormal_lpdf(iroas[c] | 0, 1);
  }
  decay ~ beta(2, 2);
  kappa ~ lognormal(0, 0.5);
  slope ~ lognormal(0, 0.5);
  if (hier) {
    tau ~ normal(0, 0.5);
    for (c in 1:C) z[c] ~ std_normal();
  }
  sigma ~ normal(0, 0.2);
}
generated quantities {
  vector[C] beta;                        // beta_c
  matrix[C, U] beta_u;                   // beta[c,u]
  for (c in 1:C) {
    vector[N] h = hill(xlag[c] * adstock_weights(decay[c], L), kappa[c], slope[c]);
    vector[U] m = rep_vector(1, U);
    if (hier) m = exp(z[c] * tau[c]);
    vector[U] w = xbar[c]' .* m;
    beta[c] = iroas[c] * spend[c] / sum(w[uf_of] .* h);
    beta_u[c] = beta[c] * m';
  }
}
