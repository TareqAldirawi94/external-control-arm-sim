# simulate.R
# Simulate one study under a scenario, and compute the true estimands.
#
# Overall survival (months) follows a Weibull proportional hazards model:
#   h(t | x, a) = lambda * gamma * t^(gamma - 1) * exp(lp(x, a)),  lambda = 0.03, gamma = 1.2
# The conditional treatment hazard ratio is 0.70 in every scenario. Data cut-off: 36 months.

source("R/scenarios.R")

weib <- list(lambda = 0.03, gamma = 1.2, admin_cutoff = 36)

gen_event_times <- function(x, a, lp_fun) {
  u <- runif(nrow(x))
  (-log(u) / (weib$lambda * exp(lp_fun(x, a))))^(1 / weib$gamma)
}

simulate_study <- function(scn, n_trial = 120, n_rwd = 360) {
  xt <- scn$gen_trial(n_trial); xt$trial <- 1
  xc <- scn$gen_rwd(n_rwd);     xc$trial <- 0
  d <- rbind(xt, xc)
  t_event <- gen_event_times(d, a = d$trial, scn$lp)
  t_cens  <- pmin(rexp(nrow(d), cens_rate(d, d$trial)), weib$admin_cutoff)
  d$time  <- pmin(t_event, t_cens)
  d$event <- as.integer(t_event <= t_cens)
  d
}

# True ATT estimands: potential outcomes for a very large trial population
true_values <- function(scn, t_star = 12, n = 1e6, seed = 1) {
  set.seed(seed)
  x <- scn$gen_trial(n)
  t1 <- gen_event_times(x, 1, scn$lp); t0 <- gen_event_times(x, 0, scn$lp)
  m <- 2e5   # marginal HR from uncensored potential outcomes (non-collapsible, so not 0.70)
  hr <- exp(coef(survival::coxph(survival::Surv(c(t1[1:m], t0[1:m]), rep(1, 2 * m)) ~ rep(1:0, each = m))))
  c(S1 = mean(t1 > t_star), S0 = mean(t0 > t_star),
    diff = mean(t1 > t_star) - mean(t0 > t_star), marginal_HR = unname(hr))
}
