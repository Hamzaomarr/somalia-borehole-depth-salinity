"""Round 3 summary: one table of the depth effect under every method, the heterogeneity evidence, and the predictive-validation results.  Writes round3_summary.md and round3_methods.csv."""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
ROOT = Path(__file__).resolve().parents[2]; W = ROOT / "rq1_v2/work"; R3 = W / "round3"
rows = []
def add(method, group, ratio, lo, hi, note=""): rows.append(dict(method=method, estimand=group, ratio=ratio, lo=lo, hi=hi, note=note))
sens = pd.read_csv(W / "sensitivity_common_effect.csv").iloc[0]; add("GAM, common depth smooth (round 2 primary)", "all surveys, one common effect", sens.ratio, sens.lo95, sens.hi95, "model-based interval; assumes one slope for all surveys")
loso = pd.read_csv(W / "audit_loso_surveys.csv"); b = loso[loso.left_out.str.contains("BHS")].iloc[0]; add("GAM, leave the Strategic Boreholes Survey out", "all other surveys", b.ratio, b.lo, b.hi, "audit")
m2r = pd.read_csv(R3 / "m2r_survey_ratios.csv"); p = m2r.iloc[0]; add("GAM with random depth slope by survey", "population average", p.ratio, p.lo, p.hi, "interval includes between-survey slope variation")
meta = pd.read_csv(R3 / "meta_survey_ratios.csv"); m = meta.iloc[0]
add("Random-effects meta-analysis of survey-stratified OLS", "average survey", m.pooled_re_ratio, m.pooled_lo, m.pooled_hi, f"tau={np.sqrt(m.tau2):.3f} (log scale), I2={m.I2:.0f}%")
add("Random-effects meta-analysis: prediction interval", "a new survey", m.pooled_re_ratio, m.pred_lo, m.pred_hi, "95% prediction interval for the ratio in a survey not yet seen")
txt = (R3 / "other_methods_report.txt").read_text(encoding="utf-8")
import re
def grab(pattern): mm = re.search(pattern, txt); return [float(x) for x in mm.groups()] if mm else [np.nan] * 3
r1 = grab(r"fixed-effect pooled ratio ([\d.]+) \[([\d.]+), ([\d.]+)\]"); add("Fixed-effect pooled survey-stratified OLS", "larger surveys weighted more", *r1, "weights by precision, so dominated by the largest surveys")
r2 = grab(r"spline 4 df \+ covariates \+ unit\s+point ([\d.]+); district-cluster bootstrap 95% \[([\d.]+), ([\d.]+)\]"); add("OLS, district-cluster bootstrap", "all boreholes", *r2, "no survey terms")
r3 = grab(r"\.\.\. \+ survey fixed effects\s+point ([\d.]+); district-cluster bootstrap 95% \[([\d.]+), ([\d.]+)\]"); add("OLS + survey fixed effects, district-cluster bootstrap", "within-survey comparison", *r3)
q = pd.read_csv(R3 / "quantile_regression_ratios.csv")
for _, r in q.iterrows(): add(f"Quantile regression, quantile {r['quantile']:.2f}", "within-survey comparison", r.ratio, r.lo, r.hi, "survey fixed effects; district-cluster bootstrap")
if (R3 / "bayes_population.csv").exists():
    bp = pd.read_csv(R3 / "bayes_population.csv").iloc[0]
    add("Bayesian hierarchical, survey-specific slopes", "population average", bp.population_ratio_median, bp.pop_lo, bp.pop_hi, f"{int(bp.divergences)} divergences, max r_hat {bp.max_rhat:.3f}")
    add("Bayesian hierarchical: prediction", "a new survey", bp.new_survey_median, bp.new_lo, bp.new_hi, "posterior predictive for a survey not yet seen")
M = pd.DataFrame(rows); M.to_csv(R3 / "round3_methods.csv", index=False)
cmp_ = pd.read_csv(R3 / "cv_grouped_comparison.csv"); cmp_ = cmp_[(cmp_.metric == "CRPS") & (((cmp_.design == "survey") & (cmp_.cluster == "survey")) | ((cmp_.design == "district") & (cmp_.cluster == "district")))]
out = ["# Round 3 summary\n", "## Ratio of median EC at 206 m versus 105 m, by method\n", "| Method | Estimand | Ratio | 95% interval | Note |", "|---|---|---|---|---|"]
for _, r in M.iterrows(): out.append(f"| {r.method} | {r.estimand} | {r.ratio:.3f} | {r.lo:.3f} to {r.hi:.3f} | {r.note} |")
out += ["\n## Predictive validation, change in CRPS (negative favours the first model), bootstrap over held-out groups\n", "| Design | Comparison | Change | 95% interval |", "|---|---|---|---|"]
for _, r in cmp_.iterrows(): out.append(f"| {'Leave-one-survey-out' if r.design == 'survey' else 'District-grouped'} | {r.comparison} | {r['diff']:+.4f} | {r.lo:+.4f} to {r.hi:+.4f} |")
(R3 / "round3_summary.md").write_text("\n".join(out), encoding="utf-8"); print("\n".join(out))
