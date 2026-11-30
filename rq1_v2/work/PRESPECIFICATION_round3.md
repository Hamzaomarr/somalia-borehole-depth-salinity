# Round 3 analysis plan (written before running; 2026-10-21)

Question: after allowing the depth effect to differ by survey and counting uncertainty at the cluster level, what can the paper claim about depth and groundwater salinity (EC)?
Data: RQ1_data_package_v2 (1,754 boreholes). Reference depths 105 m and 206 m (25th and 75th percentile). Estimand for the association: ratio of median EC at 206 m versus 105 m.

## Analyses (all will be reported, whatever they show)
A. Survey heterogeneity
  A1  Primary-model variant with a random depth slope by survey (mgcv, `s(survey, ld_c, bs="re")`); survey-specific ratios and between-survey slope SD.
  A2  Survey-stratified OLS (spline 3 df, unit + covariates, cluster-robust by district) for the four large surveys plus a pooled "other surveys" group; random-effects meta-analysis (DerSimonian-Laird) of the log ratios: pooled ratio, tau^2, I^2, 95% prediction interval.
  A3  Leave-one-survey-out re-fits of the common ratio (already done in the audit) are retained.
B. Honest uncertainty and harder validation
  B1  Cluster bootstrap (resampling districts) for the OLS ratio, with and without survey fixed effects.
  B2  Leave-one-survey-out CV (10 folds) and district-grouped CV (16 folds, seeded) for models M1 (no depth), M2 (common smooth), M2lin (linear log depth), M2r (random depth slope by survey). Metrics: CRPS, negative log score, Brier score (EC <= 1,500), RMSE. Paired differences with a bootstrap over the held-out groups (surveys / districts).
C. Other methods (checks on A and B, not replacements)
  C1  Quantile regression (tau = 0.25, 0.5, 0.75), survey fixed effects, cluster bootstrap by district.
  C2  Gradient boosting with versus without depth under the same grouped CV (RMSE, MAE; paired cluster bootstrap).
  C3  Fully Bayesian hierarchical model with survey-specific depth slopes (PyMC) to handle few groups (10 surveys) properly.

## Decision rules (fixed in advance)
* Heterogeneity is declared if any of: meta-analysis I^2 > 50%; between-survey slope SD interval excludes 0; depth x survey interaction p < 0.05.
* Depth is declared predictively useful only if the paired difference in CRPS (M2 - M1) has a 95% interval that excludes 0 in the favourable direction under BOTH leave-one-survey-out and district-grouped CV (cluster bootstrap over held-out groups).
* An association claim requires the 95% interval of the pooled/prediction-aware estimate to exclude a ratio of 1; otherwise it is described as "not clearly different from no association".
* If methods disagree, the disagreement is the finding; no method is dropped for disagreeing.

## Not done (and why)
INLA/brms refits (software not installed and not needed for the questions); causal modelling (depth is a drilling decision; EC exists only for working boreholes).
