# Round 3 summary

## Ratio of median EC at 206 m versus 105 m, by method

| Method | Estimand | Ratio | 95% interval | Note |
|---|---|---|---|---|
| GAM, common depth smooth (round 2 primary) | all surveys, one common effect | 1.099 | 1.032 to 1.170 | model-based interval; assumes one slope for all surveys |
| GAM, leave the Strategic Boreholes Survey out | all other surveys | 1.060 | 0.997 to 1.126 | audit |
| GAM with random depth slope by survey | population average | 1.092 | 0.946 to 1.258 | interval includes between-survey slope variation |
| Random-effects meta-analysis of survey-stratified OLS | average survey | 1.061 | 0.932 to 1.209 | tau=0.130 (log scale), I2=80% |
| Random-effects meta-analysis: prediction interval | a new survey | 1.061 | 0.666 to 1.691 | 95% prediction interval for the ratio in a survey not yet seen |
| Fixed-effect pooled survey-stratified OLS | larger surveys weighted more | 1.174 | 1.114 to 1.237 | weights by precision, so dominated by the largest surveys |
| OLS, district-cluster bootstrap | all boreholes | 1.170 | 0.986 to 1.385 | no survey terms |
| OLS + survey fixed effects, district-cluster bootstrap | within-survey comparison | 1.225 | 1.061 to 1.407 |  |
| Quantile regression, quantile 0.25 | within-survey comparison | 1.245 | 1.019 to 1.410 | survey fixed effects; district-cluster bootstrap |
| Quantile regression, quantile 0.50 | within-survey comparison | 1.215 | 1.063 to 1.343 | survey fixed effects; district-cluster bootstrap |
| Quantile regression, quantile 0.75 | within-survey comparison | 1.171 | 1.008 to 1.320 | survey fixed effects; district-cluster bootstrap |
| Bayesian hierarchical, survey-specific slopes | population average | 1.198 | 1.049 to 1.390 | 23 divergences, max r_hat 1.010 |
| Bayesian hierarchical: prediction | a new survey | 1.196 | 0.749 to 1.949 | posterior predictive for a survey not yet seen |

## Predictive validation, change in CRPS (negative favours the first model), bootstrap over held-out groups

| Design | Comparison | Change | 95% interval |
|---|---|---|---|
| Leave-one-survey-out | M2 - M1 (common depth smooth vs none) | +0.0011 | -0.0022 to +0.0063 |
| Leave-one-survey-out | M2lin - M1 (linear log depth vs none) | -0.0020 | -0.0052 to +0.0007 |
| Leave-one-survey-out | M2r - M2 (random survey slope vs common) | -0.0072 | -0.0151 to -0.0019 |
| Leave-one-survey-out | M2r - M1 | -0.0061 | -0.0151 to -0.0000 |
| District-grouped | M2 - M1 (common depth smooth vs none) | -0.0024 | -0.0084 to +0.0040 |
| District-grouped | M2lin - M1 (linear log depth vs none) | -0.0036 | -0.0071 to -0.0002 |
| District-grouped | M2r - M2 (random survey slope vs common) | -0.0089 | -0.0157 to -0.0038 |
| District-grouped | M2r - M1 | -0.0113 | -0.0195 to -0.0031 |