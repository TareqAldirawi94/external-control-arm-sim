# run_simulation.R
# Monte Carlo study: 1,000 simulated studies in each of six scenarios.
# Each replicate uses its own seed, so results are identical with or without parallel cores.

library(ggplot2)
library(parallel)
source("R/simulate.R")
source("R/estimators.R")
dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

n_rep  <- 1000
t_star <- 12
cores  <- if (.Platform$OS.type == "windows") 1 else detectCores()
methods <- c(naive = "Naive", ps = "PS weighting", ps_ipcw = "PS + IPCW",
             outcome = "Outcome model", dr = "Doubly robust")

summ <- function(x, true) {
  true <- unname(true)
  c(mean = mean(x), bias = mean(x) - true, emp_se = sd(x),
    rmse = sqrt(mean((x - true)^2)), mc_se_bias = sd(x) / sqrt(length(x)))
}

all_summ <- list(); all_hr <- list(); all_w <- list(); all_err <- list(); truths <- list()
for (nm in names(scenarios)) {
  scn <- scenarios[[nm]]
  truth <- true_values(scn, t_star)
  truths[[nm]] <- data.frame(scenario = scn$label, t(round(truth, 4)))
  est <- do.call(rbind, mclapply(seq_len(n_rep), function(i) {
    set.seed(10000 + i)
    estimate_all(simulate_study(scn), t_star)
  }, mc.cores = cores))

  # 12-month survival difference
  s <- t(sapply(names(methods), function(m) summ(est[, paste0("diff_", m)], truth["diff"])))
  all_summ[[nm]] <- data.frame(scenario = scn$label, method = methods, true = round(unname(truth["diff"]), 4),
                               round(s, 4), row.names = NULL)
  all_err[[nm]] <- data.frame(scenario = scn$label,
                              method = factor(rep(methods, each = n_rep), levels = methods),
                              error = as.vector(est[, paste0("diff_", names(methods))]) - truth["diff"])

  # marginal hazard ratio: naive vs ATT-weighted Cox
  hr <- truth["marginal_HR"]
  all_hr[[nm]] <- data.frame(
    scenario = scn$label, method = c("Naive Cox", "ATT-weighted Cox"), true = round(unname(hr), 4),
    rbind(round(summ(est[, "naive_hr"], hr), 4), round(summ(est[, "ps_hr"], hr), 4)),
    coverage = c(mean(est[, "naive_lo"] <= hr & est[, "naive_hi"] >= hr),
                 mean(est[, "ps_lo"] <= hr & est[, "ps_hi"] >= hr)), row.names = NULL)

  # weight diagnostics for the external controls
  all_w[[nm]] <- data.frame(scenario = scn$label, n_controls = 360,
                            mean_ess = round(mean(est[, "ess"])),
                            mean_max_weight_share = round(mean(est[, "max_w_share"]), 4))
  cat("done:", scn$label, "\n")
}

summary_tab <- do.call(rbind, all_summ)
write.csv(summary_tab, "results/simulation_summary.csv", row.names = FALSE)
write.csv(do.call(rbind, all_hr), "results/hazard_ratio.csv", row.names = FALSE)
write.csv(do.call(rbind, all_w), "results/weight_diagnostics.csv", row.names = FALSE)
write.csv(do.call(rbind, truths), "results/true_values.csv", row.names = FALSE)
print(summary_tab[, c("scenario", "method", "true", "bias", "emp_se", "rmse")], row.names = FALSE)

# Figure: estimation error (estimate - truth) by method and scenario
err <- do.call(rbind, all_err)
err$scenario <- factor(err$scenario, levels = sapply(scenarios, `[[`, "label"))
p <- ggplot(err, aes(error, method)) +
  geom_vline(xintercept = 0, colour = "red", linetype = "dashed") +
  geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3) +
  facet_wrap(~scenario, ncol = 2) +
  scale_y_discrete(limits = rev(methods)) +
  coord_cartesian(xlim = c(-0.35, 0.40)) +   # a few poor-overlap outliers fall outside this range
  labs(x = "Estimate minus true 12-month survival difference", y = NULL,
       title = sprintf("Error of five estimators across six scenarios (%d simulated studies each)", n_rep)) +
  theme_minimal(base_size = 10)
ggsave("figures/simulation_error_by_scenario.png", p, width = 9, height = 8, dpi = 150)
