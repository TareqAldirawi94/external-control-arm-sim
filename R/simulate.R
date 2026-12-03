# simulate.R
# Data-generating model: a single-arm oncology trial (all treated) plus an external
# control arm drawn from real-world data (RWD). The RWD patients are older and sicker,
# and in the RWD, sicker patients are also more likely to be lost to follow-up.
#
# Overall survival (months) follows a Weibull proportional hazards model:
#   h(t | x, a) = lambda * gamma * t^(gamma - 1) * exp(b_age*(age-60)/10 + b_ecog*ecog + b_liver*liver + b_trt*a)

pars <- list(
  gamma = 1.2, lambda = 0.03,                     # baseline median about 14 months
  b_age = 0.3, b_ecog = 0.6, b_liver = 0.5,       # prognostic effects (log hazard ratios)
  b_trt = log(0.7),                               # conditional treatment hazard ratio 0.70
  admin_cutoff = 36                               # data cut-off (months)
)

gen_covariates <- function(n, source) {
  if (source == "trial") {
    data.frame(age = rnorm(n, 60, 8), ecog = rbinom(n, 1, 0.30), liver = rbinom(n, 1, 0.30))
  } else {
    data.frame(age = rnorm(n, 66, 9), ecog = rbinom(n, 1, 0.55), liver = rbinom(n, 1, 0.45))
  }
}

gen_event_times <- function(x, a, p = pars) {
  lp <- p$b_age * (x$age - 60) / 10 + p$b_ecog * x$ecog + p$b_liver * x$liver + p$b_trt * a
  u <- runif(nrow(x))
  (-log(u) / (p$lambda * exp(lp)))^(1 / p$gamma)
}

simulate_study <- function(n_trial = 120, n_rwd = 360, p = pars) {
  xt <- gen_covariates(n_trial, "trial"); xt$trial <- 1
  xc <- gen_covariates(n_rwd, "rwd");     xc$trial <- 0
  d <- rbind(xt, xc)
  t_event <- gen_event_times(d, a = d$trial, p)
  # Censoring: trial = small random dropout; RWD = loss to follow-up that depends on ECOG and liver mets
  rate_c <- ifelse(d$trial == 1, 0.005, 0.02 * exp(0.8 * d$ecog + 0.5 * d$liver))
  t_cens <- pmin(rexp(nrow(d), rate_c), p$admin_cutoff)
  d$time  <- pmin(t_event, t_cens)
  d$event <- as.integer(t_event <= t_cens)
  d
}

# True estimands in the trial population (ATT), from a very large simulated population
true_values <- function(t_star = 12, n = 1e6, p = pars, seed = 1) {
  set.seed(seed)
  x <- gen_covariates(n, "trial")
  t1 <- gen_event_times(x, 1, p); t0 <- gen_event_times(x, 0, p)
  m <- 2e5                                         # marginal HR from uncensored potential outcomes
  hr <- exp(coef(survival::coxph(survival::Surv(c(t1[1:m], t0[1:m]), rep(1, 2 * m)) ~ rep(1:0, each = m))))
  c(S1 = mean(t1 > t_star), S0 = mean(t0 > t_star),
    diff = mean(t1 > t_star) - mean(t0 > t_star), marginal_HR = unname(hr))
}
