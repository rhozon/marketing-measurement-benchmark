// Marketing mix model: one program with switches (hier, controls, roi_prior).
//
// Sales in UF u and week t:
//   sales[u,t] = exp(log_base[u,t]) + sum_c beta[c,u] * xbar[c,u] * h[c][u,t]
//   log_base   = UF intercept + trend + Fourier(52, K pairs) + holidays + promo + controls
// with Student-t errors whose scale is sigma times the UF's mean sales.
//
// h[c] is the channel's media curve, Hill saturation of the geometric adstock
// of spend over the UF's mean weekly spend of the channel (xbar). Since ruling
// R19 the adstock decay and the Hill half saturation and slope are not sampled:
// R/mmm.R computes h for one fixed shape set (from a grid ranked on held-out
// weeks) and passes it as data; several shape sets are fitted separately and
// combined by stacking weights. beta is the sales one unit of mean spend
// brings at full saturation, comparable across UFs. hier = 0: one beta per
// channel; hier = 1: beta[c,u] = beta_c * exp(z[c,u] * tau_c).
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
// Computation: the media term of UF u is h_uf[u] (weeks x channels, data)
// times one coefficient per channel and UF, and the likelihood is summed over
// UFs in parallel (reduce_sum), each UF's mean computed inside its slice.
//
// log_lik[t] is the log density of week t summed over UFs, for leave one week
// out cross validation (stacking weights).
functions {
  // Coefficient of channel c in UF u, so that the media term of UF u is
  // h_uf[u] * coef[, u]: iroas[c] * spend[c] spread over UFs and weeks in
  // proportion to w[c,u] * h, with w = xbar (times exp(z * tau) when hier).
  matrix media_coef(matrix xbar, matrix hsum, vector spend, vector iroas, int hier, vector tau,
                    array[] vector z) {
    int C = rows(xbar);
    int U = cols(xbar);
    matrix[C, U] coef;
    for (c in 1:C) {
      row_vector[U] w = xbar[c];
      if (hier) w = w .* exp(z[c] * tau[c])';
      coef[c] = (iroas[c] * spend[c] / dot_product(w, hsum[c])) * w;
    }
    return coef;
  }

  // mean sales of UF u, by week
  vector uf_mean(int u, vector alpha, vector season, array[] matrix ctrl_uf, vector ctrl_coef,
                 array[] matrix h_uf, matrix coef) {
    vector[rows(season)] lb = alpha[u] + season;
    if (cols(ctrl_uf[u]) > 0) lb += ctrl_uf[u] * ctrl_coef;
    return exp(lb) + h_uf[u] * coef[, u];
  }

  real partial_sum(array[] vector y_slice, int start, int end, vector alpha, vector season,
                   array[] matrix ctrl_uf, vector ctrl_coef, array[] matrix h_uf, matrix coef,
                   vector size, real sigma, real nu) {
    real lp = 0;
    for (i in 1:size(y_slice)) {
      int u = start + i - 1;
      lp += student_t_lpdf(y_slice[i] | nu, uf_mean(u, alpha, season, ctrl_uf, ctrl_coef, h_uf, coef),
                           sigma * size[u]);
    }
    return lp;
  }
}
data {
  int<lower=1> U;                        // UFs (1 for the national model)
  int<lower=1> T;                        // weeks in the fit window
  int<lower=1> C;                        // channels
  int<lower=0, upper=1> hier;
  array[C] vector<lower=0>[U * T] h;     // media curve at the fixed shapes, UF-major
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
  array[U] matrix[T, P] ctrl_uf;         // controls of UF u, weeks x controls
  array[U] matrix[T, C] h_uf;            // media curves of UF u, weeks x channels
  matrix[C, U] hsum;                     // sum over weeks of h, by channel and UF
  for (u in 1:U) {
    for (p in 1:P) ctrl_uf[u][, p] = ctrl[p][u]';
    for (c in 1:C) {
      h_uf[u][, c] = h[c][((u - 1) * T + 1):(u * T)];
      hsum[c, u] = sum(h_uf[u][, c]);
    }
  }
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
  matrix[C, U] coef = media_coef(xbar, hsum, spend, iroas, hier, tau, z);
  target += reduce_sum(partial_sum, y, grainsize, alpha, season, ctrl_uf, ctrl_coef, h_uf, coef,
                       size, sigma, nu);

  alpha ~ normal(log(size), 1);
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
  if (hier) {
    tau ~ normal(0, 0.5);
    for (c in 1:C) z[c] ~ std_normal();
  }
  sigma ~ normal(0, 0.2);
}
generated quantities {
  vector[C] beta;                        // beta_c
  matrix[C, U] beta_u;                   // beta[c,u]
  vector[T] log_lik = rep_vector(0, T);  // by week, summed over UFs
  {
    matrix[C, U] coef = media_coef(xbar, hsum, spend, iroas, hier, tau, z);
    for (c in 1:C) {
      vector[U] m = rep_vector(1, U);
      if (hier) m = exp(z[c] * tau[c]);
      beta[c] = iroas[c] * spend[c] / dot_product(xbar[c]' .* m, hsum[c]');
      beta_u[c] = beta[c] * m';
    }
    vector[T] season = trend * trend_coef + fourier * fourier_coef + holidays * holiday_coef
                       + promo * promo_coef;
    for (u in 1:U) {
      vector[T] mu = uf_mean(u, alpha, season, ctrl_uf, ctrl_coef, h_uf, coef);
      for (t in 1:T) log_lik[t] += student_t_lpdf(y[u][t] | nu, mu[t], sigma * size[u]);
    }
  }
}
