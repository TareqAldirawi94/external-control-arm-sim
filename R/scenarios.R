# scenarios.R
# Six data-generating scenarios for a single-arm trial (all treated) compared with an
# external control arm from real-world data (RWD).
#
# Observed baseline covariates: age, ECOG performance status (0/1), liver metastases (0/1).
# u is a prognostic factor the analyst does NOT observe (it only matters in scenario 6).
# The analyst always fits main-effects models:
#   propensity score:  logit P(trial | X) = age + ecog + liver
#   outcome model:     Cox on RWD controls with age + ecog + liver
#   censoring model:   Cox on RWD controls with age + ecog + liver

# ---- covariate generators ----------------------------------------------------
gen_trial_std <- function(n) data.frame(age = rnorm(n, 60, 8), ecog = rbinom(n, 1, 0.30),
                                        liver = rbinom(n, 1, 0.30), u = rbinom(n, 1, 0.2))
gen_rwd_std   <- function(n) data.frame(age = rnorm(n, 66, 8), ecog = rbinom(n, 1, 0.55),
                                        liver = rbinom(n, 1, 0.45), u = rbinom(n, 1, 0.2))
gen_rwd_far   <- function(n) data.frame(age = rnorm(n, 70, 8), ecog = rbinom(n, 1, 0.75),
                                        liver = rbinom(n, 1, 0.65), u = rbinom(n, 1, 0.2))

# Trial that rarely enrols patients with BOTH ECOG 1 and liver metastases, and has a narrower
# age range. True selection then involves an ecog x liver interaction and age^2, which the
# main-effects propensity model cannot capture.
gen_trial_selective <- function(n) {
  cell <- sample(1:4, n, replace = TRUE, prob = c(0.55, 0.20, 0.20, 0.05))  # 00, 10, 01, 11
  data.frame(age = rnorm(n, 60, 5), ecog = as.integer(cell %in% c(2, 4)),
             liver = as.integer(cell %in% c(3, 4)), u = rbinom(n, 1, 0.2))
}
gen_rwd_wide <- function(n) data.frame(age = rnorm(n, 64, 11), ecog = rbinom(n, 1, 0.55),
                                       liver = rbinom(n, 1, 0.45), u = rbinom(n, 1, 0.2))

gen_trial_u <- function(n) { x <- gen_trial_std(n); x$u <- rbinom(n, 1, 0.2); x }
gen_rwd_u   <- function(n) { x <- gen_rwd_std(n);   x$u <- rbinom(n, 1, 0.5); x }

# ---- outcome models (log hazard; Weibull shape 1.2, scale 0.03) --------------------
lp_main <- function(x, a) 0.3 * (x$age - 60) / 10 + 0.6 * x$ecog + 0.5 * x$liver + log(0.7) * a
lp_nonlinear <- function(x, a) lp_main(x, a) + 0.8 * x$ecog * x$liver + 0.25 * ((x$age - 60) / 10)^2
lp_unmeasured <- function(x, a) lp_main(x, a) + 0.7 * x$u

# ---- censoring: small random dropout in the trial; prognosis-dependent loss to follow-up in RWD
cens_rate <- function(x, trial) ifelse(trial == 1, 0.005, 0.02 * exp(0.8 * x$ecog + 0.5 * x$liver))

scenarios <- list(
  base = list(label = "1. Base: both models correct",
              gen_trial = gen_trial_std, gen_rwd = gen_rwd_std, lp = lp_main),
  overlap = list(label = "2. Poor overlap",
                 gen_trial = gen_trial_std, gen_rwd = gen_rwd_far, lp = lp_main),
  ps_wrong = list(label = "3. Propensity model misspecified",
                  gen_trial = gen_trial_selective, gen_rwd = gen_rwd_wide, lp = lp_main),
  or_wrong = list(label = "4. Outcome model misspecified",
                  gen_trial = gen_trial_std, gen_rwd = gen_rwd_std, lp = lp_nonlinear),
  both_wrong = list(label = "5. Both models misspecified",
                    gen_trial = gen_trial_selective, gen_rwd = gen_rwd_wide, lp = lp_nonlinear),
  unmeasured = list(label = "6. Unmeasured confounder",
                    gen_trial = gen_trial_u, gen_rwd = gen_rwd_u, lp = lp_unmeasured)
)
