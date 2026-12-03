# example_analysis.R
# One simulated study from the base scenario, analysed step by step: covariate balance
# before and after ATT weighting, effective sample size, and naive vs weighted Kaplan-Meier curves.

library(survival)
library(ggplot2)
source("R/simulate.R")
source("R/estimators.R")
dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

set.seed(2026)
d <- simulate_study(scenarios$base)
d$w <- att_weights(d)

smd <- function(x, g, w = rep(1, length(x))) {
  m1 <- weighted.mean(x[g == 1], w[g == 1]); m0 <- weighted.mean(x[g == 0], w[g == 0])
  (m1 - m0) / sqrt((var(x[g == 1]) + var(x[g == 0])) / 2)
}
bal <- data.frame(covariate = c("Age", "ECOG 1", "Liver metastases"),
                  smd_before = sapply(c("age", "ecog", "liver"), function(v) smd(d[[v]], d$trial)),
                  smd_after  = sapply(c("age", "ecog", "liver"), function(v) smd(d[[v]], d$trial, d$w)))
bal[, 2:3] <- round(bal[, 2:3], 3)
print(bal, row.names = FALSE)
write.csv(bal, "results/example_balance.csv", row.names = FALSE)
cat("Effective sample size of weighted external controls:",
    round(sum(d$w[d$trial == 0])^2 / sum(d$w[d$trial == 0]^2)), "of", sum(d$trial == 0), "\n")

# Kaplan-Meier: trial arm vs external control, unweighted and ATT-weighted
km_df <- function(fit, label) {
  data.frame(time = fit$time, surv = fit$surv, analysis = label,
             arm = rep(c("External control", "Trial (treated)"), fit$strata))
}
k1 <- survfit(Surv(time, event) ~ trial, data = d)
k2 <- survfit(Surv(time, event) ~ trial, data = d, weights = w)
kk <- rbind(km_df(k1, "Unweighted"), km_df(k2, "ATT-weighted controls"))
kk$analysis <- factor(kk$analysis, levels = c("Unweighted", "ATT-weighted controls"))
p <- ggplot(kk, aes(time, surv, colour = arm)) +
  geom_step() + facet_wrap(~analysis) +
  labs(x = "Months", y = "Overall survival", colour = NULL,
       title = "Single-arm trial vs external control (one simulated study)") +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom")
ggsave("figures/example_km.png", p, width = 8, height = 4, dpi = 150)
