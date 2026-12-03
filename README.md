# External control arm for a single-arm oncology trial: a simulation study

*Tareq Aldirawi*

When a single-arm trial is compared with an **external control arm** built from real-world data (RWD), two problems appear:

1. **Confounding:** RWD patients are often older and sicker than trial patients.
2. **Informative censoring:** in RWD, sicker patients are more often lost to follow-up, so Kaplan-Meier estimates in the control arm look too good.

This project simulates that setting and compares three estimators of the treatment effect **in the trial population** (the ATT): a naive comparison, propensity-score weighting, and propensity-score weighting combined with inverse probability of censoring weighting (IPCW). Everything is written in R with the `survival` package.

## Data-generating model

| | Trial (single arm, treated) | External control (RWD) |
|---|---|---|
| Patients | 120 | 360 |
| Age | Normal(60, 8) | Normal(66, 9) |
| ECOG 1 | 30% | 55% |
| Liver metastases | 30% | 45% |
| Censoring | 0.5% per month dropout | loss to follow-up at rate 0.02 x exp(0.8 ECOG + 0.5 liver) per month |

* Overall survival: Weibull proportional hazards (shape 1.2, baseline median about 14 months), with log hazard ratios 0.3 per 10 years of age, 0.6 for ECOG 1, 0.5 for liver metastases, and a **conditional treatment HR of 0.70**. Data cut-off at 36 months.
* **Estimands (trial population):** the difference in 12-month survival, S1(12) - S0(12), and the **marginal** hazard ratio. True values come from one million simulated potential outcomes: **difference = 0.115** and **marginal HR = 0.733** (the marginal HR differs from 0.70 because the hazard ratio is non-collapsible).

## Methods

* **Naive:** unweighted Kaplan-Meier and Cox comparison of trial vs external control.
* **PS ATT weights:** logistic propensity score for being in the trial; external controls get weight e/(1-e), trial patients weight 1. Weighted Kaplan-Meier and weighted Cox with robust standard errors.
* **PS ATT weights + IPCW:** within each arm, a Cox model for the censoring time gives G(t | X), and the 12-month survival is estimated as one minus the weighted sum of event indicators divided by G(T-|X). With fewer than 10 censorings before month 12 (the trial arm here), censoring is modelled without covariates.

## Results (1,000 simulated studies)

**12-month survival difference (true value 0.115)**

| Method | Mean | Bias | Empirical SE | RMSE |
|---|---|---|---|---|
| Naive | 0.237 | +0.122 | 0.054 | 0.133 |
| PS ATT weights | 0.100 | -0.015 | 0.064 | 0.066 |
| PS ATT weights + IPCW | 0.111 | -0.004 | 0.063 | 0.063 |

**Marginal hazard ratio (true value 0.733)**

| Method | Mean | Bias | Empirical SE | 95% CI coverage |
|---|---|---|---|---|
| Naive | 0.545 | -0.188 | 0.069 | 31.8% |
| PS ATT weights | 0.770 | +0.037 | 0.122 | 94.5% |

Monte Carlo standard errors of the bias are about 0.002 (survival difference) and 0.004 (HR).

**Takeaways**

* The naive comparison roughly doubles the apparent benefit because the external controls are sicker; its confidence intervals cover the truth only 32% of the time.
* Propensity-score weighting removes most of the bias. In the example study, standardized mean differences drop from up to 0.87 to below 0.08, but the effective sample size of the weighted controls falls from 360 to about 126.
* A small bias remains after weighting because RWD censoring depends on prognosis. Adding IPCW cuts that remaining bias by about 70% at almost no cost in variance.

![Kaplan-Meier, one simulated study](figures/example_km.png)

![Estimates across 1,000 simulated studies](figures/simulation_survival_difference.png)

## Repository layout

```
R/simulate.R          data-generating model and true values
R/estimators.R        ATT weights, weighted Kaplan-Meier, IPCW estimator, Cox models
R/example_analysis.R  one simulated study: balance table and Kaplan-Meier curves
R/run_simulation.R    Monte Carlo study (1,000 replicates), tables and figure
results/              CSV tables
figures/              example_km.png, simulation_survival_difference.png
```

## How to run

```r
source("run_all.R")   # about 30 seconds; packages: survival, ggplot2
```

## Possible extensions

Overlap weights or trimming when overlap is poor; doubly robust (augmented) estimators; unmeasured confounding and quantitative bias analysis (e.g., E-values); restricted mean survival time as an alternative estimand.
