# estimators.R
# Estimators of the treatment effect in the trial population (ATT):
#   1. naive          : compare the arms directly
#   2. PS (ATT)       : reweight external controls to look like trial patients
#   3. PS (ATT) + IPCW: also correct for covariate-dependent censoring in the RWD

library(survival)

# ATT weights: trial patients weight 1, external controls weight e/(1-e),
# where e = P(trial | covariates) from a logistic propensity model
att_weights <- function(d) {
  ps <- fitted(glm(trial ~ age + ecog + liver, data = d, family = binomial()))
  list(w = ifelse(d$trial == 1, 1, ps / (1 - ps)), ps = ps)
}

# Survival at t_star from a (weighted) Kaplan-Meier curve
km_at <- function(time, event, w, t_star) {
  fit <- survfit(Surv(time, event) ~ 1, weights = w)
  summary(fit, times = t_star, extend = TRUE)$surv
}

# IPCW estimator of S(t_star) within one arm:
#   S(t) = 1 - sum_i w_i * event_i * I(T_i <= t) / G(T_i- | X_i) / sum_i w_i
# where G(t | X) = P(not censored by t | X) comes from a Cox model for censoring.
# If an arm has fewer than 10 censorings before t_star (the trial arm, here), the
# covariate model is unstable, so censoring is modelled without covariates (Kaplan-Meier).
ipcw_at <- function(da, w, t_star) {
  n_cens <- sum(da$event == 0 & da$time <= t_star)
  if (n_cens >= 10) {
    cfit <- coxph(Surv(time, 1 - event) ~ age + ecog + liver, data = da)
    lp <- predict(cfit, newdata = da, type = "lp", reference = "zero")
  } else {
    cfit <- coxph(Surv(time, 1 - event) ~ 1, data = da)
    lp <- rep(0, nrow(da))
  }
  bh <- basehaz(cfit, centered = FALSE)
  idx <- findInterval(da$time - 1e-9, bh$time)          # left limit G(T_i-)
  H0 <- c(0, bh$hazard)[idx + 1]
  G <- exp(-H0 * exp(lp))
  contrib <- w * da$event * (da$time <= t_star) / G
  1 - sum(contrib) / sum(w)
}

estimate_all <- function(d, t_star = 12) {
  aw <- att_weights(d); w <- aw$w
  tr <- d$trial == 1; ct <- !tr

  # survival difference at t_star
  naive_diff <- km_at(d$time[tr], d$event[tr], rep(1, sum(tr)), t_star) -
                km_at(d$time[ct], d$event[ct], rep(1, sum(ct)), t_star)
  ps_diff    <- km_at(d$time[tr], d$event[tr], w[tr], t_star) -
                km_at(d$time[ct], d$event[ct], w[ct], t_star)
  ipcw_diff  <- ipcw_at(d[tr, ], w[tr], t_star) - ipcw_at(d[ct, ], w[ct], t_star)

  # hazard ratios (robust SE for the weighted model)
  f_naive <- coxph(Surv(time, event) ~ trial, data = d)
  f_ps    <- coxph(Surv(time, event) ~ trial, data = d, weights = w, robust = TRUE)
  hr_ci <- function(f) { b <- coef(f)[1]; se <- sqrt(f$var[1, 1]); exp(b + c(0, -1.96, 1.96) * se) }

  c(naive_diff = naive_diff, ps_diff = ps_diff, ps_ipcw_diff = ipcw_diff,
    setNames(hr_ci(f_naive), c("naive_hr", "naive_lo", "naive_hi")),
    setNames(hr_ci(f_ps),    c("ps_hr", "ps_lo", "ps_hi")))
}
