"""
Round 3, step 3: (B2) paired model comparison under leave-one-survey-out and district-grouped CV with cluster bootstrap over the held-out groups,
(C2) gradient boosting with versus without depth under the same grouped folds.  Outputs in rq1_v2/work/round3/.
"""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor
sys.stdout.reconfigure(encoding="utf-8"); warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]; R3 = ROOT / "rq1_v2/work/round3"; lines = []
def P(*x):
    s = " ".join(str(v) for v in x); lines.append(s); print(s)
cv = pd.read_csv(R3 / "cv_grouped_predictions.csv"); a = pd.read_csv(ROOT / "rq1_v2/work/analytic_v2.csv"); rng = np.random.default_rng(9); NB = 4000
P("rows", len(cv), "| models", sorted(cv.model.unique()), "| designs", sorted(cv.design.unique()), "| NaN", int(cv.isna().sum().sum()))
def boot(diff, cl):
    ug, inv = np.unique(cl, return_inverse=True); idx = [np.where(inv == i)[0] for i in range(len(ug))]
    out = [diff[np.concatenate([idx[i] for i in rng.integers(0, len(ug), len(ug))])].mean() for _ in range(NB)]
    return diff.mean(), np.percentile(out, 2.5), np.percentile(out, 97.5), len(ug)
res = []
for dsg in ("survey", "district"):
    d = cv[cv.design == dsg]; wide = {m: d[d.model == m].set_index("Id") for m in ("M1", "M2", "M2lin", "M2r")}; idx = wide["M1"].index
    P(f"\n=== {'Leave-one-survey-out' if dsg == 'survey' else 'District-grouped (16 folds)'} CV: mean scores (lower is better)")
    P(pd.DataFrame({m: {"CRPS": w.loc[idx, "crps"].mean(), "neg log score": w.loc[idx, "nlog_score"].mean(), "Brier": w.loc[idx, "brier"].mean(), "RMSE": np.sqrt(w.loc[idx, "sqerr"].mean()), "coverage90": w.loc[idx, "covered90"].mean()} for m, w in wide.items()}).round(4).T.to_string())
    for cname in (["survey"] if dsg == "survey" else ["district", "survey"]):
        cl = wide["M1"].loc[idx, cname].values
        for lab, (m1, m0) in {"M2 - M1 (common depth smooth vs none)": ("M2", "M1"), "M2lin - M1 (linear log depth vs none)": ("M2lin", "M1"), "M2r - M2 (random survey slope vs common)": ("M2r", "M2"), "M2r - M1": ("M2r", "M1")}.items():
            for met, col in (("CRPS", "crps"), ("neg log score", "nlog_score"), ("Brier", "brier")):
                e, lo, hi, k = boot((wide[m1].loc[idx, col] - wide[m0].loc[idx, col]).values, cl)
                res.append(dict(design=dsg, cluster=cname, comparison=lab, metric=met, diff=e, lo=lo, hi=hi, clusters=k))
                if met == "CRPS": P(f"  {lab:46s} dCRPS {e:+.4f} [{lo:+.4f}, {hi:+.4f}]  (bootstrap over {k} held-out {cname}s)  {'EXCLUDES 0' if lo > 0 or hi < 0 else 'includes 0'}")
pd.DataFrame(res).to_csv(R3 / "cv_grouped_comparison.csv", index=False)
d = cv[(cv.design == "survey") & cv.model.isin(["M1", "M2"])]; piv = d.pivot_table(index="survey", columns="model", values="crps", aggfunc="mean"); n_s = d[d.model == "M1"].groupby("survey").size()
tab = pd.DataFrame({"n": n_s, "CRPS_M1": piv.M1, "CRPS_M2": piv.M2, "M2_minus_M1": piv.M2 - piv.M1}).round(4); tab.index = [s[:45] for s in tab.index]
P("\nPer held-out survey: CRPS of M1 (no depth) vs M2 (common depth smooth); negative = depth helps\n" + tab.to_string()); tab.to_csv(R3 / "loso_per_survey_crps.csv")

P("\n=== C2. Gradient boosting with versus without depth (same grouped folds); RMSE and MAE of log EC")
X0 = pd.concat([a[["x_km", "y_km", "z_elev", "z_rain", "z_coast", "z_river"]], pd.get_dummies(a.unit).astype(float)], axis=1); X1 = X0.copy(); X1["ld"] = a.ld.values; y = a.logec.values
for dsg in ("survey", "district"):
    fm = cv[(cv.design == dsg) & (cv.model == "M1")].set_index("Id").fold; f = a.Id.map(fm).values; pred0, pred1 = np.zeros(len(a)), np.zeros(len(a))
    for k in np.unique(f):
        tr, te = f != k, f == k
        for X, pr in ((X0, pred0), (X1, pred1)):
            g = HistGradientBoostingRegressor(max_depth=3, learning_rate=0.05, max_iter=300, l2_regularization=1.0, min_samples_leaf=20, random_state=0).fit(X[tr], y[tr]); pr[te] = g.predict(X[te])
    cl = a.survey.values if dsg == "survey" else a.district.values; se0, se1 = (y - pred0) ** 2, (y - pred1) ** 2; ae0, ae1 = np.abs(y - pred0), np.abs(y - pred1)
    e1, l1, h1, k1 = boot(se1 - se0, cl); e2, l2, h2, _ = boot(ae1 - ae0, cl)
    P(f"{dsg:9s}: RMSE without depth {np.sqrt(se0.mean()):.4f}, with depth {np.sqrt(se1.mean()):.4f} | MSE change {e1:+.4f} [{l1:+.4f}, {h1:+.4f}] | MAE without {ae0.mean():.4f}, with {ae1.mean():.4f}, change {e2:+.4f} [{l2:+.4f}, {h2:+.4f}]  (bootstrap over {k1} {dsg}s)")
(R3 / "cv_compare_report.txt").write_text("\n".join(lines), encoding="utf-8")
