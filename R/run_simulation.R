# run_simulation.R
# Monte Carlo evaluation: bias, empirical SE, RMSE, and (for hazard ratios) 95% CI coverage.

library(ggplot2)
source("R/simulate.R")
source("R/estimators.R")
dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

n_rep <- 1000
t_star <- 12
truth <- true_values(t_star)
print(round(truth, 4))

set.seed(42)
est <- t(replicate(n_rep, estimate_all(simulate_study(), t_star)))

summ <- function(x, true) {
  true <- unname(true)
  c(mean = mean(x), bias = mean(x) - true, emp_se = sd(x),
    rmse = sqrt(mean((x - true)^2)), mc_se_bias = sd(x) / sqrt(length(x)))
}
diff_tab <- rbind(
  Naive                = summ(est[, "naive_diff"],   truth["diff"]),
  `PS ATT weights`     = summ(est[, "ps_diff"],      truth["diff"]),
  `PS ATT weights + IPCW` = summ(est[, "ps_ipcw_diff"], truth["diff"]))
hr_tab <- rbind(
  Naive            = c(summ(est[, "naive_hr"], truth["marginal_HR"]),
                       coverage = mean(est[, "naive_lo"] <= truth["marginal_HR"] & est[, "naive_hi"] >= truth["marginal_HR"])),
  `PS ATT weights` = c(summ(est[, "ps_hr"], truth["marginal_HR"]),
                       coverage = mean(est[, "ps_lo"] <= truth["marginal_HR"] & est[, "ps_hi"] >= truth["marginal_HR"])))

cat("\n12-month survival difference (true =", round(truth["diff"], 4), ")\n"); print(round(diff_tab, 4))
cat("\nMarginal hazard ratio (true =", round(truth["marginal_HR"], 4), ")\n");  print(round(hr_tab, 4))
write.csv(round(diff_tab, 4), "results/survival_difference_12m.csv")
write.csv(round(hr_tab, 4),   "results/hazard_ratio.csv")
write.csv(data.frame(t(round(truth, 4))), "results/true_values.csv", row.names = FALSE)

# Distribution of the estimates for the survival difference
long <- data.frame(estimate = c(est[, "naive_diff"], est[, "ps_diff"], est[, "ps_ipcw_diff"]),
                   method = factor(rep(c("Naive", "PS ATT", "PS ATT + IPCW"), each = n_rep),
                                   levels = c("Naive", "PS ATT", "PS ATT + IPCW")))
p <- ggplot(long, aes(method, estimate)) +
  geom_boxplot(outlier.size = 0.6) +
  geom_hline(yintercept = truth["diff"], linetype = "dashed", colour = "red") +
  labs(x = NULL, y = "Estimated 12-month survival difference",
       title = sprintf("%d simulated studies (dashed line = true value)", n_rep)) +
  theme_minimal(base_size = 10)
ggsave("figures/simulation_survival_difference.png", p, width = 6, height = 4, dpi = 150)
