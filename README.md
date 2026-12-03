# External control arms for single-arm oncology trials: a simulation study

*Tareq Aldirawi*

Single-arm oncology trials are often compared with an **external control arm** built from real-world data (RWD). That comparison can go wrong in four ways:

1. **Confounding:** RWD patients are usually older and sicker than trial patients.
2. **Informative censoring:** in RWD, sicker patients are more often lost to follow-up, so Kaplan-Meier curves in the control arm look too good.
3. **Model misspecification:** propensity and outcome models are approximations.
4. **Unmeasured confounding:** some prognostic factors are not recorded in RWD.

This project is a methods study: **five estimators** of the treatment effect in the trial population, evaluated in **six scenarios** that switch these problems on one at a time, with **bootstrap confidence-interval coverage**. Everything is written in R with the `survival` package.

## Study protocol (target trial emulation)

| Protocol element | Target trial | Emulation with a single-arm trial plus RWD controls |
|---|---|---|
| Eligibility | Adults with advanced cancer meeting the trial criteria | Trial patients; RWD patients meeting the same criteria (in practice, the trial's inclusion and exclusion rules applied to the RWD) |
| Treatment strategies | Experimental drug vs standard of care | Trial arm vs standard of care recorded in RWD |
| Assignment | Randomized | Not randomized: adjusted for age, ECOG performance status and liver metastases |
| Time zero | Randomization | Trial enrolment; start of the matching line of therapy in RWD, aligned to avoid immortal time bias |
| Outcome | Overall survival | Death from any cause |
| Follow-up | Until death or data cut-off | Until death, loss to follow-up, or the 36-month cut-off |
| Estimand | Effect in the trial population | **ATT**: 12-month survival difference S1(12) - S0(12), and the marginal hazard ratio |
| Analysis | Kaplan-Meier, Cox | The five estimators below |

## Estimators

All five estimate the trial arm's 12-month survival with Kaplan-Meier (censoring in the trial is non-informative). They differ in how they estimate **S0(12)**, the survival trial patients would have had on the external standard of care.

| Method | How S0(12) is estimated | Valid if |
|---|---|---|
| Naive | Kaplan-Meier in the RWD controls | the two populations are exchangeable (never, here) |
| PS weighting | Kaplan-Meier in the controls with ATT weights e/(1-e) | propensity model correct and censoring non-informative |
| PS + IPCW | ATT-weighted mean of I(T > 12) / G(12 \| X), with G from a Cox model for censoring | propensity and censoring models correct |
| Outcome model | g-computation: Cox model fitted in the controls, averaged over trial patients | outcome model correct |
| Doubly robust | outcome model plus an ATT-weighted IPCW residual correction (AIPW form) | **either** the propensity **or** the outcome model correct (and the censoring model correct) |

The analyst always fits main-effects models (logistic propensity score; Cox outcome and censoring models with age, ECOG and liver metastases).

## Scenarios

| Scenario | What changes |
|---|---|
| 1. Base | Both working models correct. RWD patients are older (mean 66 vs 60) and sicker (ECOG 1: 55% vs 30%; liver metastases: 45% vs 30%), and RWD censoring depends on ECOG and liver metastases |
| 2. Poor overlap | RWD patients much sicker (mean age 70; ECOG 1: 75%; liver metastases: 65%) |
| 3. PS model wrong | The trial rarely enrols patients with both ECOG 1 and liver metastases and has a narrower age range, so true selection involves an interaction and age squared |
| 4. Outcome model wrong | True hazard includes an ECOG x liver-metastases interaction and an age-squared term |
| 5. Both wrong | Scenarios 3 and 4 together |
| 6. Unmeasured confounder | A prognostic factor (hazard ratio 2.0) present in 50% of RWD vs 20% of trial patients, not available to the analyst |

**Data-generating model.** 120 trial patients and 360 RWD controls per study. Overall survival is Weibull proportional hazards (shape 1.2, baseline median about 14 months) with log hazard ratios 0.3 per 10 years of age, 0.6 for ECOG 1, 0.5 for liver metastases, and a **conditional treatment hazard ratio of 0.70**. Censoring: 0.5% per month in the trial; 0.02 x exp(0.8 ECOG + 0.5 liver) per month in RWD; data cut-off at 36 months. True values come from one million simulated potential outcomes per scenario (12-month survival difference 0.110 to 0.116; marginal HR 0.72 to 0.74, which differs from 0.70 because the hazard ratio is non-collapsible).

## Results

**Bias (empirical SE) of the 12-month survival difference, 1,000 simulated studies per scenario**

| Method | 1. Base | 2. Poor overlap | 3. PS model wrong | 4. Outcome model wrong | 5. Both wrong | 6. Unmeasured confounder |
|---|---|---|---|---|---|---|
| Naive | +0.122 (0.055) | +0.231 (0.053) | +0.121 (0.054) | +0.142 (0.052) | +0.189 (0.052) | +0.175 (0.052) |
| PS weighting | -0.011 (0.064) | -0.003 (0.120) | -0.023 (0.063) | -0.010 (0.063) | +0.047 (0.062) | +0.060 (0.065) |
| PS + IPCW | -0.001 (0.066) | +0.005 (0.136) | -0.015 (0.063) | +0.001 (0.063) | +0.054 (0.062) | +0.069 (0.066) |
| Outcome model | 0.000 (0.057) | +0.001 (0.064) | -0.001 (0.057) | -0.047 (0.055) | +0.026 (0.057) | +0.067 (0.057) |
| Doubly robust | -0.001 (0.066) | +0.002 (0.128) | -0.002 (0.063) | 0.000 (0.065) | +0.078 (0.063) | +0.069 (0.065) |

The true effect is about 0.11 to 0.12, so a bias of +0.12 doubles the apparent benefit. Monte Carlo standard errors of the bias are about 0.002 (0.004 with poor overlap).

![Estimation error by method and scenario](figures/simulation_error_by_scenario.png)

**95% percentile bootstrap intervals (200 studies x 200 resamples, trial and RWD resampled separately, all models refitted)**

| Method | Base: coverage | Base: CI width | Poor overlap: coverage | Poor overlap: CI width |
|---|---|---|---|---|
| PS weighting | 95.5% | 0.25 | 90.5% | 0.39 |
| PS + IPCW | 95.5% | 0.26 | 90.0% | 0.45 |
| Outcome model | 94.0% | 0.22 | 94.0% | 0.25 |
| Doubly robust | 94.5% | 0.25 | 88.5% | 0.44 |

Monte Carlo standard error of coverage is about 1.5 to 2.5 percentage points.

**Weights and hazard ratios.** The effective sample size of the 360 weighted controls is about 152 in the base scenario but only 37 with poor overlap, where the largest single weight carries 12% of the total. For the marginal hazard ratio (base scenario, true 0.73), the naive Cox estimate averages 0.54 with 32% CI coverage; the ATT-weighted Cox estimate averages 0.76 with 94% coverage. All scenarios are in `results/hazard_ratio.csv`.

## Takeaways

* **A naive external comparison roughly doubles the apparent benefit**, and its hazard-ratio confidence intervals cover the truth in at most 38% of studies.
* **Informative censoring matters.** Propensity weighting alone leaves a bias of -0.011 (about 10% of the effect) because sicker RWD patients drop out; adding IPCW removes it.
* **Poor overlap is a variance problem first.** The weighting estimators stay nearly unbiased, but their SE doubles, effective sample size falls to about 10% of the controls, and bootstrap intervals under-cover (88 to 91%). The outcome model looks precise only because it extrapolates through a parametric model to patients unlike any RWD control, so its precision depends entirely on that model being right.
* **Double robustness protects against one wrong model, not two.** The doubly robust estimator was unbiased when either the propensity model (scenario 3) or the outcome model (scenario 4) was wrong. When both were wrong it was the most biased adjusted estimator (+0.078), as Kang and Schafer (2007) warned.
* **No estimator fixes unmeasured confounding.** Every adjusted method overstated the benefit by 0.06 to 0.07, more than half the true effect. External control analyses need sensitivity analyses (E-values, quantitative bias analysis) and careful choice of the RWD source.

![Kaplan-Meier, one simulated study](figures/example_km.png)

In the example study above, ATT weighting reduces the standardized mean differences from up to 0.88 to below 0.05, with an effective sample size of 138 of 360 controls.

## Repository layout

```
R/scenarios.R           six data-generating scenarios (covariates, outcome and censoring models)
R/simulate.R            simulate one study; true values from one million potential outcomes
R/estimators.R          ATT weights, IPCW, outcome model, doubly robust estimator, Cox models
R/example_analysis.R    one simulated study: balance table and Kaplan-Meier curves
R/run_simulation.R      6 scenarios x 1,000 studies: bias, SE, RMSE, HR coverage, weight diagnostics
R/bootstrap_coverage.R  bootstrap CI coverage in the base and poor-overlap scenarios
results/                CSV tables
figures/                simulation_error_by_scenario.png, example_km.png
```

## How to run

```r
source("run_all.R")   # packages: survival, ggplot2
```

The main simulation takes a few minutes; the bootstrap study about 15 minutes on two cores. Each simulated study has its own seed, so results are identical with or without parallel processing.

## Limitations and possible extensions

* IPCW and the doubly robust estimator assume the censoring model is correct; a censoring-robust augmentation would remove that assumption.
* One sample size, one time point (12 months) and no time-varying confounding.
* Possible extensions: overlap weights or trimming under poor overlap, targeted maximum likelihood estimation, restricted mean survival time as an estimand, and an E-value analysis for scenario 6.
