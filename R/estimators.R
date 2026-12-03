# estimators.R
# Target: the effect in the trial population (ATT), 12-month survival difference S1(12) - S0(12).
# Every method estimates the trial arm's S1(12) with Kaplan-Meier (censoring in the trial is
# non-informative). They differ in how they estimate S0(12), the survival the trial patients
# would have had under the external control's standard of care:
#
#   1. Naive          unweighted Kaplan-Meier in the RWD controls
#   2. PS weighting   Kaplan-Meier in the RWD controls with ATT weights e/(1-e)
#   3. PS + IPCW      ATT-weighted mean of the IPCW outcome I(T > t) / G(t | X)
#   4. Outcome model  g-computation: Cox model in RWD controls, averaged over trial patients
#   5. Doubly robust  outcome model + ATT-weighted IPCW residual correction (AIPW form);
#                     consistent if EITHER the propensity OR the outcome model is correct,
#                     given a correct censoring model

library(survival)

# ATT weights from a main-effects logistic propensity score for trial membership
att_weights <- function(d) {
  ps <- fitted(glm(trial ~ age + ecog + liver, data = d, family = binomial()))
  ifelse(d$trial == 1, 1, ps / (1 - ps))
}

km_at <- function(time, event, w, t_star) {
  summary(survfit(Surv(time, event) ~ 1, weights = w), times = t_star, extend = TRUE)$surv
}

# Cox model -> predicted survival at t_star for new covariate values
cox_surv_at <- function(fit, newdata, t_star) {
  bh <- basehaz(fit, centered = FALSE)
  H0 <- c(0, bh$hazard)[findInterval(t_star, bh$time) + 1]
  lp <- predict(fit, newdata = newdata, type = "lp", reference = "zero")
  exp(-H0 * exp(lp))
}

# Censoring survival G(t_star | X) in the RWD controls, from a Cox model for the censoring time
censoring_G <- function(dc, t_star) {
  cfit <- coxph(Surv(time, 1 - event) ~ age + ecog + liver, data = dc)
  cox_surv_at(cfit, dc, t_star)
}

# 12-month survival difference for all five methods (used by the simulation and the bootstrap)
diff_estimates <- function(d, t_star = 12, w = att_weights(d)) {
  tr <- d$trial == 1; dc <- d[!tr, ]; wc <- w[!tr]

  S1 <- km_at(d$time[tr], d$event[tr], rep(1, sum(tr)), t_star)

  # IPCW outcome: known to be alive at t_star, inflated by 1 / P(still followed at t_star | X)
  G <- censoring_G(dc, t_star)
  y_ipcw <- (dc$time > t_star) / G

  # outcome model fitted on RWD controls, predicted for controls and trial patients
  ofit <- coxph(Surv(time, event) ~ age + ecog + liver, data = dc)
  m0_trial <- cox_surv_at(ofit, d[tr, ], t_star)
  m0_ctrl  <- cox_surv_at(ofit, dc, t_star)

  S0 <- c(
    naive   = km_at(dc$time, dc$event, rep(1, nrow(dc)), t_star),
    ps      = km_at(dc$time, dc$event, wc, t_star),
    ps_ipcw = sum(wc * y_ipcw) / sum(wc),
    outcome = mean(m0_trial),
    dr      = mean(m0_trial) + sum(wc * (y_ipcw - m0_ctrl)) / sum(wc)
  )
  setNames(S1 - S0, names(S0))
}

# Everything recorded in one simulated study: the five survival differences, naive and
# ATT-weighted Cox hazard ratios (robust SE), and weight diagnostics for the controls
estimate_all <- function(d, t_star = 12) {
  w  <- att_weights(d)
  wc <- w[d$trial == 0]
  hr_ci <- function(f) { b <- coef(f)[1]; se <- sqrt(f$var[1, 1]); exp(b + c(0, -1.96, 1.96) * se) }
  f_naive <- coxph(Surv(time, event) ~ trial, data = d)
  f_ps    <- coxph(Surv(time, event) ~ trial, data = d, weights = w, robust = TRUE)
  c(setNames(diff_estimates(d, t_star, w), paste0("diff_", c("naive", "ps", "ps_ipcw", "outcome", "dr"))),
    setNames(hr_ci(f_naive), c("naive_hr", "naive_lo", "naive_hi")),
    setNames(hr_ci(f_ps),    c("ps_hr", "ps_lo", "ps_hi")),
    ess = sum(wc)^2 / sum(wc^2), max_w_share = max(wc) / sum(wc))
}
