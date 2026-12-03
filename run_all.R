# run_all.R: reproduces every table and figure.
# Packages: survival, ggplot2 (parallel is part of base R).
source("R/example_analysis.R")     # one simulated study: balance and Kaplan-Meier curves (seconds)
source("R/run_simulation.R")       # 6 scenarios x 1,000 studies (a few minutes)
source("R/bootstrap_coverage.R")   # bootstrap CI coverage, 2 scenarios (about 15 minutes on 2 cores)
