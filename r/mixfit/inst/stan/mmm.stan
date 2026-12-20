// Marketing mix model: one program with switches (hier, controls, roi_prior, med).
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
// sales over spend, both summed over UFs and weeks); beta follows from it.
// Default prior: lognormal(log 1, 1).
//
// An experiment's ROI enters as a prior on the model's iROAS over the
// experiment's own cells and weeks (ruling R20): sales lost in the test UFs and
// weeks when the channel is switched off there, over the spend removed. With
// the shapes fixed that lift is linear in the channel's coefficients:
// sum_u coef[c,u] * cell_h[c,u], where cell_h (data) is the media curve with
// the channel on minus off, summed over the test weeks, in each test UF. So
// iroas_cell[c] = iroas[c] * g[c], g depending on the UF weights only, and the
// prior is normal(iroas_cell | mean, sd) (truncated at 0) with log g added: the
// Jacobian of iroas to iroas_cell given the UF weights, so that the prior on
// iroas_cell is the normal itself. A prior without cells uses the whole fit
// window (cell_h = sum over weeks of h, cell_spend = spend, g = 1).
//
// Brand queries as a mediator (ruling R21, the causal graph of Chen et al.
// 2018). When brand queries are a control (M5, M6), med = 1 and a second
// equation, fitted jointly, explains them:
//   bq[u,t] = bq_alpha[u] + calendar[t] * bq_season + sum over c in med_c of gamma[c] * h[c][u,t] + e
// with e ~ normal(0, sigma_bq), where bq is the standardised log brand
// queries the base conditions on, calendar holds the trend, Fourier terms,
// holidays and promotion, and med_c are the channels other than search (no
// search channel enters it). The sales base keeps brand queries as a control
// with coefficient b. Switching channel c off lowers its curve by dh, brand
// queries by gamma[c] * dh (their noise held) and the log base by
// b * gamma[c] * dh, so the channel's lift is its direct term plus
//   exp(log_base[u,t]) * (1 - exp(-b * gamma[c] * dh[u,t]))
// summed over the counted cells. The two likelihoods share no parameter: the
// mediator equation is a linear regression on data (h is fixed per shape set).
//
// Arms (ruling R67). An experiment's lift is between its two arms in its
// cells, over the spend changed. When the panel holds the lower arm (a
// switch-off or a cut already in the data), the higher arm is the
// counterfactual: cell_dh is the curve of the higher arm minus the observed
// one, the base rises through brand queries, and the lift through them is
// exp(log_base) * (exp(b * gamma * dh) - 1); cell_up[c] = 1 marks it. With
// cell_up[c] = 0 the panel holds the higher arm and the lift is
// exp(log_base) * (1 - exp(-b * gamma * dh)), as above.
//
// Calibration of a channel in med_c (ruling R21): its experiment enters as a
// likelihood term normal(total cell iROAS | mean, sd), the total cell iROAS
// being the model's lift over the experiment's cells (direct plus through
// brand queries) over the spend removed. It is a term on a derived quantity,
// so no Jacobian is added, and the channel keeps the default prior on iroas.
// A channel in med_c without an experiment counts every UF and week of the
// fit window, switched off in all of them. Channels outside med_c keep R20's
// prior.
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
// log_lik[t] is the log density of the sales of week t summed over UFs, for
// leave one week out cross validation (stacking weights); the brand queries
// equation does not enter it.
//
// likelihood = 0 leaves the sales and brand queries equations out of the
// target: the draws are then from the prior (experiment priors included),
// for the prior predictive check.
functions {
  // UF weights of each channel: w = xbar (times exp(z * tau) when hier).
  matrix media_weights(matrix xbar, int hier, vector tau, array[] vector z) {
    matrix[rows(xbar), cols(xbar)] w = xbar;
    if (hier) {
      for (c in 1:rows(xbar)) w[c] = w[c] .* exp(z[c] * tau[c])';
    }
    return w;
  }

  // Coefficient of channel c in UF u, so that the media term of UF u is
  // h_uf[u] * coef[, u]: iroas[c] * spend[c] spread over UFs and weeks in
  // proportion to w[c,u] * h.
  matrix media_coef(matrix w, matrix hsum, vector spend, vector iroas) {
    matrix[rows(w), cols(w)] coef;
    for (c in 1:rows(w)) coef[c] = (iroas[c] * spend[c] / dot_product(w[c], hsum[c])) * w[c];
    return coef;
  }

  // iroas_cell[c] / iroas[c]: the share of channel c's coefficient mass in the
  // experiment's cells over its share in the fit window, times spend over the
  // spend removed.
  vector cell_ratio(matrix w, matrix hsum, matrix cell_h, vector spend, vector cell_spend) {
    vector[rows(w)] g;
    for (c in 1:rows(w)) {
      g[c] = spend[c] * dot_product(w[c], cell_h[c]) / (dot_product(w[c], hsum[c]) * cell_spend[c]);
    }
    return g;
  }

  // Lift through brand queries over the cells first to first + n - 1 (sales
  // units), bg being b * gamma of the channel: the base with brand queries as
  // observed minus the base with them lowered by gamma * dh (up = 0), or the
  // base with them raised by gamma * dh minus the observed one (up = 1).
  real med_lift(int first, int n, array[] int cell_u, array[] int cell_t, vector cell_dh,
                vector alpha, vector season, array[] matrix ctrl_uf, vector ctrl_coef, real bg, int up) {
    real s = 0;
    for (i in first:(first + n - 1)) {
      int u = cell_u[i];
      real lb = alpha[u] + season[cell_t[i]];
      if (cols(ctrl_uf[u]) > 0) lb += ctrl_uf[u][cell_t[i]] * ctrl_coef;
      if (up) s += exp(lb) * expm1(bg * cell_dh[i]);
      else s += exp(lb) * -expm1(-bg * cell_dh[i]);
    }
    return s;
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
  matrix<lower=0>[C, U] cell_h;          // curve of the higher arm minus the lower, summed over the test weeks, by UF
  vector<lower=0>[C] cell_spend;         // spend changed in the test cells, sales units
  int<lower=0, upper=1> med;             // brand queries mediate media (ruling R21)
  int<lower=0, upper=P> med_p;           // brand queries among the controls (0 when med = 0)
  int<lower=0, upper=C> M;               // channels in the brand queries equation
  array[M] int<lower=1, upper=C> med_c;
  int<lower=0> N_cell;                   // counted cells of the channels in med_c, channel by channel
  array[C] int<lower=0> cell_n;          // counted cells of each channel (0 outside med_c)
  array[N_cell] int<lower=1, upper=U> cell_u;
  array[N_cell] int<lower=1, upper=T> cell_t;
  vector<lower=0>[N_cell] cell_dh;       // curve of the higher arm minus the lower at the cell
  array[C] int<lower=0, upper=1> cell_up;  // 1: the panel holds the lower arm (ruling R67)
  real<lower=1> nu;                     // Student-t degrees of freedom
  int<lower=1> grainsize;
  int<lower=0, upper=1> likelihood;      // 0: sales and brand queries leave the target (prior predictive)
}
transformed data {
  array[U] matrix[T, P] ctrl_uf;         // controls of UF u, weeks x controls
  array[U] matrix[T, C] h_uf;            // media curves of UF u, weeks x channels
  matrix[C, U] hsum;                     // sum over weeks of h, by channel and UF
  int D = 2 + K + H;
  matrix[T, D] calendar = append_col(append_col(append_col(trend, fourier), holidays), promo);
  array[C] int is_med = rep_array(0, C);
  array[C] int cell_first;               // first cell of each channel
  if (med && med_p == 0) reject("med = 1 needs brand queries among the controls (med_p)");
  if (!med && M > 0) reject("channels in the brand queries equation need med = 1");
  if (sum(cell_n) != N_cell) reject("cell_n must sum to N_cell");
  for (m in 1:M) is_med[med_c[m]] = 1;
  for (c in 1:C) {
    if (!is_med[c] && cell_n[c] > 0) reject("only channels in med_c have counted cells");
    if (c == 1) cell_first[c] = 1;
    else cell_first[c] = cell_first[c - 1] + cell_n[c - 1];
  }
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
  vector[med ? U : 0] bq_alpha;          // brand queries equation: UF levels
  vector[med ? D : 0] bq_season;         // calendar coefficients
  vector[M] gamma_m;                     // brand queries per unit of media curve, channels in med_c
  vector<lower=0>[med] sigma_bq;
}
transformed parameters {
  vector<lower=0>[C] iroas = media_total * media_share ./ spend;  // direct iROAS over the fit window
  vector[C] gamma = rep_vector(0, C);    // gamma_m by channel, 0 outside med_c
  for (m in 1:M) gamma[med_c[m]] = gamma_m[m];
}
model {
  vector[T] season = trend * trend_coef + fourier * fourier_coef + holidays * holiday_coef
                     + promo * promo_coef;
  matrix[C, U] w = media_weights(xbar, hier, tau, z);
  matrix[C, U] coef = media_coef(w, hsum, spend, iroas);
  vector[C] g = cell_ratio(w, hsum, cell_h, spend, cell_spend);
  if (likelihood) {
    target += reduce_sum(partial_sum, y, grainsize, alpha, season, ctrl_uf, ctrl_coef, h_uf, coef,
                         size, sigma, nu);
  }
  if (med) {
    vector[T] bq_cal = calendar * bq_season;
    if (likelihood) {
      for (u in 1:U) {
        target += normal_lpdf(ctrl[med_p][u]' | bq_alpha[u] + bq_cal + h_uf[u][, med_c] * gamma_m, sigma_bq[1]);
      }
    }
    bq_alpha ~ normal(0, 1);
    bq_season ~ normal(0, 1);
    gamma_m ~ normal(0, 1);
    sigma_bq ~ normal(0, 1);
  }

  alpha ~ normal(log(size), 1);
  trend_coef ~ normal(0, 0.5);
  fourier_coef ~ normal(0, 0.5);
  holiday_coef ~ normal(0, 0.5);
  promo_coef ~ normal(0, 2);
  ctrl_coef ~ normal(0, 1);
  target += (C - 1) * log(media_total);   // Jacobian of (total, share) to iroas
  for (c in 1:C) {
    if (has_prior[c] && is_med[c]) {
      real lift = med_lift(cell_first[c], cell_n[c], cell_u, cell_t, cell_dh, alpha, season, ctrl_uf,
                           ctrl_coef, ctrl_coef[med_p] * gamma[c], cell_up[c]);
      target += lognormal_lpdf(iroas[c] | 0, 1)
                + normal_lpdf(iroas[c] * g[c] + lift / cell_spend[c] | prior_mean[c], prior_sd[c]);
    } else if (has_prior[c]) {
      target += normal_lpdf(iroas[c] * g[c] | prior_mean[c], prior_sd[c]) + log(g[c]);
    } else {
      target += lognormal_lpdf(iroas[c] | 0, 1);
    }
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
  vector[C] iroas_cell;                  // iROAS over the experiment's cells (the fit window without one),
                                         // total (through brand queries too) for channels in med_c
  vector[T] log_lik = rep_vector(0, T);  // by week, summed over UFs
  {
    matrix[C, U] w = media_weights(xbar, hier, tau, z);
    matrix[C, U] coef = media_coef(w, hsum, spend, iroas);
    vector[T] season = trend * trend_coef + fourier * fourier_coef + holidays * holiday_coef
                       + promo * promo_coef;
    iroas_cell = iroas .* cell_ratio(w, hsum, cell_h, spend, cell_spend);
    for (c in 1:C) {
      if (is_med[c]) {
        iroas_cell[c] += med_lift(cell_first[c], cell_n[c], cell_u, cell_t, cell_dh, alpha, season, ctrl_uf,
                                  ctrl_coef, ctrl_coef[med_p] * gamma[c], cell_up[c]) / cell_spend[c];
      }
    }
    for (c in 1:C) {
      vector[U] m = rep_vector(1, U);
      if (hier) m = exp(z[c] * tau[c]);
      beta[c] = iroas[c] * spend[c] / dot_product(xbar[c]' .* m, hsum[c]');
      beta_u[c] = beta[c] * m';
    }
    for (u in 1:U) {
      vector[T] mu = uf_mean(u, alpha, season, ctrl_uf, ctrl_coef, h_uf, coef);
      for (t in 1:T) log_lik[t] += student_t_lpdf(y[u][t] | nu, mu[t], sigma * size[u]);
    }
  }
}
