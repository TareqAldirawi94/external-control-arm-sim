# bootstrap_coverage.R
# Do 95% bootstrap confidence intervals for the 12-month survival difference cover the truth?
# Percentile bootstrap, resampling trial patients and external controls separately
# (the propensity, censoring and outcome models are refitted in every resample).
# 200 simulated studies x 200 bootstrap resamples, in the base and poor-overlap scenarios.

library(parallel)
source("R/simulate.R")
source("R/estimators.R")
dir.create("results", showWarnings = FALSE)

n_rep <- 200; B <- 200; t_star <- 12
cores <- if (.Platform$OS.type == "windows") 1 else detectCores()
methods <- c(ps = "PS weighting", ps_ipcw = "PS + IPCW", outcome = "Outcome model", dr = "Doubly robust")

boot_ci <- function(d) {
  i1 <- which(d$trial == 1); i0 <- which(d$trial == 0)
  bs <- t(replicate(B, {
    db <- d[c(sample(i1, replace = TRUE), sample(i0, replace = TRUE)), ]
    diff_estimates(db, t_star)[names(methods)]
  }))
  apply(bs, 2, quantile, probs = c(0.025, 0.975))
}

out <- list()
for (nm in c("base", "overlap")) {
  scn <- scenarios[[nm]]
  truth <- true_values(scn, t_star)["diff"]
  res <- mclapply(seq_len(n_rep), function(i) {
    set.seed(20000 + i)
    d <- simulate_study(scn)
    ci <- boot_ci(d)
    rbind(covered = ci[1, ] <= truth & ci[2, ] >= truth, width = ci[2, ] - ci[1, ])
  }, mc.cores = cores)
  cov <- Reduce(`+`, lapply(res, function(r) r["covered", ])) / n_rep
  wid <- Reduce(`+`, lapply(res, function(r) r["width", ])) / n_rep
  out[[nm]] <- data.frame(scenario = scn$label, method = methods,
                          coverage = round(cov, 3), mean_ci_width = round(wid, 3),
                          mc_se_coverage = round(sqrt(cov * (1 - cov) / n_rep), 3), row.names = NULL)
  cat("done:", scn$label, "\n")
}
tab <- do.call(rbind, out)
print(tab, row.names = FALSE)
write.csv(tab, "results/bootstrap_coverage.csv", row.names = FALSE)
