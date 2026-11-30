"""
Independent audit checks on the RQ1 v2 re-analysis (read-only). Uses a different estimator (OLS with cluster-robust SEs) and different resampling units.
Output printed and saved to rq1_v2/work/audit_v2_report.txt
"""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
import patsy
sys.stdout.reconfigure(encoding="utf-8"); warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]; W = ROOT / "rq1_v2/work"; lines = []
def P(*a):
    s = " ".join(str(x) for x in a); lines.append(s); print(s)
def H(t): P("\n" + "=" * 6, t, "=" * 6)
a = pd.read_csv(W / "analytic_v2.csv"); cv = pd.read_csv(W / "cv_predictions_v2.csv"); Q1, Q3 = 105.0, 206.0
a["blk"] = a.block; a["district_c"] = pd.factorize(a.district)[0]; a["survey_c"] = pd.factorize(a.survey)[0]
COV = ["z_elev", "z_rain", "z_coast", "z_river"]

H("A. Reproduce Table 2 from the raw CV file (different code path)")
P(cv.groupby("model").agg(crps=("crps", "mean"), nls=("nlog_score", "mean"), rmse=("sqerr", lambda s: np.sqrt(s.mean())), cov=("covered90", "mean"), brier=("brier", "mean")).round(4).to_string())
P("observations per model and partition (should be 1754):", cv.groupby(["model", "rep"]).size().unique().tolist(), "| duplicated (model,rep,Id):", int(cv.duplicated(["model", "rep", "Id"]).sum()))

H("B. Is the CRPS difference robust to the resampling unit? (paired bootstrap, 2000 draws)")
avg = cv.groupby(["model", "Id"]).crps.mean().unstack(0).loc[a.Id]; rng = np.random.default_rng(3)
def boot(diff, groups, n=2000):
    ug, inv = np.unique(groups, return_inverse=True); idx = [np.where(inv == i)[0] for i in range(len(ug))]
    out = [diff[np.concatenate([idx[i] for i in rng.integers(0, len(ug), len(ug))])].mean() for _ in range(n)]
    return diff.mean(), np.percentile(out, 2.5), np.percentile(out, 97.5), len(ug)
for lab, (m1, m0) in {"M1 - M0": ("M1", "M0"), "M2 - M1": ("M2", "M1"), "M3c - M2": ("M3c", "M2")}.items():
    d = (avg[m1] - avg[m0]).values
    for gname, g in (("site", a.Site_ID.values), ("50 km block", a.blk.values), ("district", a.district.values), ("survey", a.survey.values)):
        e, lo, hi, k = boot(d, g); P(f"{lab:10s} cluster = {gname:12s} ({k:4d} clusters): {e:+.4f} [{lo:+.4f}, {hi:+.4f}]  {'excludes 0' if lo > 0 or hi < 0 else 'includes 0'}")

H("C. Independent estimator: OLS with cluster-robust SEs (clusters = districts); ratio of median EC at 206 m vs 105 m")
def fit(f, d, groups):
    y, X = patsy.dmatrices(f, d, return_type="dataframe"); return sm.OLS(y, X).fit(cov_type="cluster", cov_kwds={"groups": groups}), X.design_info
def contrast(m, di, d, d1, d2):
    r1, r2 = d.iloc[[0]].copy(), d.iloc[[0]].copy(); r1["ld"], r2["ld"] = np.log(d1), np.log(d2)
    for c in COV: r1[c] = r2[c] = 0.0
    L = (np.asarray(patsy.build_design_matrices([di], r2)[0]) - np.asarray(patsy.build_design_matrices([di], r1)[0])).ravel()
    est = float(L @ m.params.values); se = float(np.sqrt(L @ m.cov_params().values @ L)); return np.exp(est), np.exp(est - 1.96 * se), np.exp(est + 1.96 * se)
base = "logec ~ C(unit) + z_elev + z_rain + z_coast + z_river"
specs = {"spline (4 df) + covariates + unit": base + " + bs(ld, df=4)", "linear log-depth": base + " + ld", "spline + survey fixed effects": base + " + bs(ld, df=4) + C(survey)",
         "spline + district fixed effects": base + " + bs(ld, df=4) + C(district)", "spline + survey + district fixed effects": base + " + bs(ld, df=4) + C(survey) + C(district)",
         "spline + 50 km block fixed effects": base + " + bs(ld, df=4) + C(blk)"}
for lab, f in specs.items():
    m, di = fit(f, a, a.district_c.values); r, lo, hi = contrast(m, di, a, Q1, Q3); P(f"{lab:44s} ratio {r:.3f} [{lo:.3f}, {hi:.3f}]  (n={int(m.nobs)}, R2 {m.rsquared:.3f})")
mS = smf.ols(base + " + bs(ld, df=4)", data=a).fit(); mL = smf.ols(base + " + ld", data=a).fit()
P(f"spline vs linear (no clustering): AIC {mS.aic:.1f} vs {mL.aic:.1f}; F-test p = {mS.compare_f_test(mL)[1]:.4f}")
m, di = fit(base + " + bs(ld, df=4)", a, a.district_c.values); grid = np.exp(np.linspace(np.log(25), np.log(400), 60)); row = a.iloc[[0]].copy()
for c in COV: row[c] = 0.0
pr = []
for g in grid:
    r = row.copy(); r["ld"] = np.log(g); pr.append(float(np.asarray(patsy.build_design_matrices([di], r)[0]).ravel() @ m.params.values))
pr = np.array(pr); P(f"OLS spline curve: minimum EC at {grid[pr.argmin()]:.0f} m; EC at 25 m vs minimum x{np.exp(pr[0] - pr.min()):.2f}; at 400 m vs minimum x{np.exp(pr[-1] - pr.min()):.2f}")

H("D. Does the depth association hold within each large survey? (OLS, spline 3 df, clusters = districts)")
for s_, d in a.groupby("survey"):
    if len(d) < 250: continue
    try:
        m, di = fit(base + " + bs(ld, df=3)", d, d.district_c.values); r, lo, hi = contrast(m, di, d, Q1, Q3)
        P(f"{s_[:42]:42s} n={len(d):4d}  depth IQR {d.depth.quantile(.25):.0f}-{d.depth.quantile(.75):.0f} m  ratio {r:.2f} [{lo:.2f}, {hi:.2f}]")
    except Exception as e: P(s_, "failed", e)
P("depth by survey (n, median, Q1, Q3):"); P(a.groupby("survey").depth.agg(["size", "median", lambda s: s.quantile(.25), lambda s: s.quantile(.75)]).round(0).to_string())

H("E. Selection: is EC availability or borehole functioning related to depth? (all in-scope boreholes with depth > 0 and coordinates)")
v = pd.read_csv(ROOT / "gwpi_v1/swims_water_sources_with_gwpi_v6.csv", dtype=str, keep_default_na=False).replace("", np.nan)
EC = [c for c in v.columns if c.startswith("Electrical Conductivity")][0]; FS = "Is this water source currently functioning?"; DEP = "What is the depth of this borehole (m)?"
b = v[(v.In_Groundwater_Scope == "1") & (v["Select the type of water source being inspected"] == "Borehole") & v.Latitude_clean.notna()].copy()
b["depth"] = pd.to_numeric(b[DEP], errors="coerce"); b = b[b.depth > 0].copy(); b["ec"] = pd.to_numeric(b[EC], errors="coerce"); b["has_ec"] = b.ec > 0; b["has_status"] = b[FS].notna(); b["nf"] = b[FS].isin(["No", "Abandoned"])
b["dq"] = pd.qcut(b.depth, 5, labels=["Q1 shallow", "Q2", "Q3", "Q4", "Q5 deep"])
tab = b.groupby("dq", observed=True).apply(lambda g: pd.Series({"n": len(g), "depth_median": g.depth.median(), "share_with_EC": g.has_ec.mean(), "share_nonfunctional": g[g.has_status].nf.mean(), "share_with_EC_among_functioning": g[g.has_status & ~g.nf].has_ec.mean()}))
P(tab.round(3).to_string()); nf = b[b.has_status]; P("non-functional boreholes: median depth %.0f m (n=%d) vs functioning %.0f m (n=%d)" % (nf[nf.nf].depth.median(), nf.nf.sum(), nf[~nf.nf].depth.median(), (~nf.nf).sum()))

H("F. Depth, year and survey structure")
a["yr"] = pd.to_datetime(a.Inspection_Date_ISO, errors="coerce").dt.year
P("Spearman(depth, year) = %.3f; Spearman(log EC, year) = %.3f (n=%d)" % (a.depth.corr(a.yr, method="spearman"), a.logec.corr(a.yr, method="spearman"), a.yr.notna().sum()))
P("share of log-EC variance explained by survey: %.3f; by district: %.3f; by unit: %.3f" % tuple(smf.ols(f"logec ~ C({c})", data=a).fit().rsquared for c in ("survey", "district", "unit")))
open(W / "audit_v2_report.txt", "w", encoding="utf-8").write("\n".join(lines))
