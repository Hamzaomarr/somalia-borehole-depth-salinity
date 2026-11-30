"""
Round 3, step 2 (Python): survey-stratified estimates with random-effects meta-analysis (A2), district-cluster bootstrap of the OLS ratio (B1), quantile regression (C1).
Estimand: ratio of median EC at 206 m versus 105 m, covariates at their means.  Outputs in rq1_v2/work/round3/.
"""
import sys, warnings, json
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.meta_analysis import combine_effects
from scipy import stats
import patsy
sys.stdout.reconfigure(encoding="utf-8"); warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]; R3 = ROOT / "rq1_v2/work/round3"; a = pd.read_csv(ROOT / "rq1_v2/work/analytic_v2.csv"); lines = []
def P(*x):
    s = " ".join(str(v) for v in x); lines.append(s); print(s)
COV = ["z_elev", "z_rain", "z_coast", "z_river"]; D1, D2 = np.log(105.0), np.log(206.0); a["dist_id"] = pd.factorize(a.district)[0]
base = "logec ~ C(unit) + z_elev + z_rain + z_coast + z_river"
def design_contrast(di, d):
    r1, r2 = d.iloc[[0]].copy(), d.iloc[[0]].copy(); r1["ld"], r2["ld"] = D1, D2
    for c in COV: r1[c] = r2[c] = 0.0
    return (np.asarray(patsy.build_design_matrices([di], r2)[0]) - np.asarray(patsy.build_design_matrices([di], r1)[0])).ravel()
def fit_ols(f, d):
    y, X = patsy.dmatrices(f, d, return_type="dataframe"); m = sm.OLS(y, X).fit(cov_type="cluster", cov_kwds={"groups": d.dist_id.values}); return m, X.design_info
def log_ratio(f, d):
    m, di = fit_ols(f, d); L = design_contrast(di, d); est = float(L @ m.params.values); se = float(np.sqrt(L @ m.cov_params().values @ L)); return est, se

P("=== A2. Survey-stratified estimates and random-effects meta-analysis (spline 3 df; cluster-robust by district within each group)")
big = ["Strategic Water Sources Survey – WSS_NATl", "No survey tag", "Strategic Boreholes Survey – BHS", "Strategic Water Sources Survey in Galmudug, Hiran, Middle and Lower Shabelle – WSS_GMHS"]
groups = {s.split(" – ")[-1] if " – " in s else s: a[a.survey == s] for s in big}; groups["No survey tag"] = a[a.survey == "No survey tag"]
other = a[~a.survey.isin(big)].copy(); groups["Other six surveys (pooled)"] = other
rows = []
for name, d in groups.items():
    f = base + " + bs(ld, df=3)" + (" + C(survey)" if name.startswith("Other") else "")
    try:
        e, s = log_ratio(f, d); rows.append(dict(group=name, n=len(d), districts=d.district.nunique(), log_ratio=e, se=s, ratio=np.exp(e), lo=np.exp(e - 1.96 * s), hi=np.exp(e + 1.96 * s)))
    except Exception as ex: P("group", name, "failed:", ex)
st = pd.DataFrame(rows); P(st.round(3).to_string(index=False))
ce = combine_effects(st.log_ratio.values, st.se.values ** 2, method_re="dl", row_names=list(st.group)); sf = ce.summary_frame()
k = len(st); Q = float(((st.log_ratio - np.average(st.log_ratio, weights=1 / st.se ** 2)) ** 2 / st.se ** 2).sum()); I2 = max(0.0, (Q - (k - 1)) / Q) * 100
pooled, tau2 = float(ce.eff[-1] if hasattr(ce, "eff") else sf.loc["random effect", "eff"]), float(ce.tau2)
re_row = sf.loc["random effect"]; pse = float(re_row["sd_eff"]); tcrit = stats.t.ppf(.975, k - 2); pi = (pooled - tcrit * np.sqrt(tau2 + pse ** 2), pooled + tcrit * np.sqrt(tau2 + pse ** 2))
P(f"\nrandom-effects (DL) pooled ratio {np.exp(pooled):.3f} [{np.exp(pooled - 1.96 * pse):.3f}, {np.exp(pooled + 1.96 * pse):.3f}]; tau^2 = {tau2:.4f} (tau = {np.sqrt(tau2):.3f} on the log scale); Q = {Q:.2f} (df {k - 1}, p = {1 - stats.chi2.cdf(Q, k - 1):.4f}); I^2 = {I2:.0f}%")
P(f"95% prediction interval for the ratio in a new survey: [{np.exp(pi[0]):.3f}, {np.exp(pi[1]):.3f}]  (t with {k - 2} df)")
fixed = sf.loc["fixed effect"]; P(f"fixed-effect pooled ratio {np.exp(fixed['eff']):.3f} [{np.exp(fixed['ci_low']):.3f}, {np.exp(fixed['ci_upp']):.3f}]")
st.assign(pooled_re_ratio=np.exp(pooled), pooled_lo=np.exp(pooled - 1.96 * pse), pooled_hi=np.exp(pooled + 1.96 * pse), tau2=tau2, I2=I2, pred_lo=np.exp(pi[0]), pred_hi=np.exp(pi[1])).to_csv(R3 / "meta_survey_ratios.csv", index=False)

P("\n=== B1. District-cluster bootstrap of the pooled OLS ratio (1000 resamples of whole districts)")
rng = np.random.default_rng(5); dist_rows = {d: g.index.values for d, g in a.groupby("district")}; names = list(dist_rows)
for lab, f in {"spline 4 df + covariates + unit": base + " + bs(ld, df=4)", "... + survey fixed effects": base + " + bs(ld, df=4) + C(survey)"}.items():
    est = []
    for _ in range(1000):
        pick = np.concatenate([dist_rows[names[i]] for i in rng.integers(0, len(names), len(names))]); d = a.loc[pick].reset_index(drop=True); d["dist_id"] = pd.factorize(d.district)[0]
        try:
            y, X = patsy.dmatrices(f, d, return_type="dataframe"); m = sm.OLS(y, X).fit(); est.append(float(design_contrast(X.design_info, d) @ m.params.values))
        except Exception: pass
    e0, _ = log_ratio(f, a); est = np.array(est)
    P(f"{lab:34s} point {np.exp(e0):.3f}; district-cluster bootstrap 95% [{np.exp(np.percentile(est, 2.5)):.3f}, {np.exp(np.percentile(est, 97.5)):.3f}]  ({len(est)} successful resamples)")

P("\n=== C1. Quantile regression (spline 4 df + covariates + unit + survey fixed effects); ratio at 206 m vs 105 m; district-cluster bootstrap (300)")
f = base + " + bs(ld, df=4) + C(survey)"; y, X = patsy.dmatrices(f, a, return_type="dataframe"); di = X.design_info; L = design_contrast(di, a); out = []
for tau in (0.25, 0.5, 0.75):
    m = sm.QuantReg(y, X).fit(q=tau, max_iter=2000); e0 = float(L @ m.params.values); bs_ = []
    for _ in range(300):
        pick = np.concatenate([dist_rows[names[i]] for i in rng.integers(0, len(names), len(names))]); d = a.loc[pick].reset_index(drop=True)
        try:
            yb, Xb = patsy.dmatrices(f, d, return_type="dataframe"); mb = sm.QuantReg(yb, Xb).fit(q=tau, max_iter=1000); bs_.append(float(design_contrast(Xb.design_info, d) @ mb.params.values))
        except Exception: pass
    bs_ = np.array(bs_); out.append(dict(quantile=tau, ratio=np.exp(e0), lo=np.exp(np.percentile(bs_, 2.5)), hi=np.exp(np.percentile(bs_, 97.5)), resamples=len(bs_)))
    P(f"tau = {tau:.2f}: ratio {np.exp(e0):.3f} [{np.exp(np.percentile(bs_, 2.5)):.3f}, {np.exp(np.percentile(bs_, 97.5)):.3f}]  ({len(bs_)} resamples)")
pd.DataFrame(out).to_csv(R3 / "quantile_regression_ratios.csv", index=False)
(R3 / "other_methods_report.txt").write_text("\n".join(lines), encoding="utf-8")
