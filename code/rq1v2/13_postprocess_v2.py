"""
RQ1 re-analysis (v2), step 3: paired model comparison, cross-fitted recalibration, depth-aware area of applicability.
Inputs : rq1_v2/work/{cv_predictions_v2.csv, analytic_v2.csv, grid_predictions_v2.csv}
Outputs: rq1_v2/work/{model_comparison.csv, rep_stability.csv, calibration_summary.json, reliability_before_after.csv, grid_aoa_v2.csv, calibrated_grid_v2.csv, aoa_summary_v2.json}
"""
import json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.spatial.distance import cdist
from sklearn.ensemble import RandomForestRegressor
from sklearn.inspection import permutation_importance
from sklearn.linear_model import LogisticRegression

ROOT = Path(__file__).resolve().parents[2]; W = ROOT / "rq1_v2/work"
a = pd.read_csv(W / "analytic_v2.csv"); cv = pd.read_csv(W / "cv_predictions_v2.csv"); des = json.load(open(W / "design.json"))
MODELS = ["M0", "M1", "M2", "M3c"]; rng = np.random.default_rng(7); NB = 2000
print("CV rows", len(cv), "| per model", cv.groupby("model").size().to_dict(), "| reps", sorted(cv.rep.unique()), "| NaN cells", int(cv.isna().sum().sum()))

# ---------------------------------------------------------------- 1 paired comparison (scores averaged over the 5 partitions per borehole)
avg = cv.groupby(["model", "Id"])[["crps", "nlog_score", "brier", "sqerr", "covered90"]].mean().reset_index()
site = a.set_index("Id").Site_ID; piv = {m: avg[avg.model == m].set_index("Id") for m in MODELS}; idx = piv["M0"].index
sites = site.reindex(idx).values; us = np.unique(sites); pos = {s: np.where(sites == s)[0] for s in us}
def boot(x, y):
    d = (x.loc[idx].values - y.loc[idx].values); out = []
    for _ in range(NB):
        pick = np.concatenate([pos[s] for s in rng.choice(us, len(us))]); out.append(d[pick].mean())
    return d.mean(), np.percentile(out, 2.5), np.percentile(out, 97.5)
rows = []
for m in MODELS:
    d = cv[cv.model == m]; rep = d.groupby("rep").agg(crps=("crps", "mean"), nls=("nlog_score", "mean"), mse=("sqerr", "mean"), cov=("covered90", "mean"), br=("brier", "mean"))
    r = dict(model=m, crps=d.crps.mean(), crps_sd=rep.crps.std(), nls=d.nlog_score.mean(), nls_sd=rep.nls.std(), rmse=np.sqrt(d.sqerr.mean()), rmse_sd=np.sqrt(rep.mse).std(),
             coverage=100 * d.covered90.mean(), coverage_sd=100 * rep["cov"].std(), brier=d.brier.mean(), brier_sd=rep.br.std())
    rows.append(r)
mc = pd.DataFrame(rows)
cmp_pairs = {"M0": None, "M1": "M0", "M2": "M1", "M3c": "M2"}
for m, ref in cmp_pairs.items():
    for met, col in (("crps", "crps"), ("nls", "nlog_score"), ("brier", "brier")):
        if ref is None: mc.loc[mc.model == m, [f"d_{met}", f"d_{met}_lo", f"d_{met}_hi"]] = np.nan; continue
        e, lo, hi = boot(piv[m][col], piv[ref][col]); mc.loc[mc.model == m, [f"d_{met}", f"d_{met}_lo", f"d_{met}_hi"]] = [e, lo, hi]
extra = {}
for lab, (m, ref) in {"M2_vs_M0": ("M2", "M0"), "M3c_vs_M1": ("M3c", "M1")}.items():
    extra[lab] = {met: dict(zip(["est", "lo", "hi"], map(float, boot(piv[m][col], piv[ref][col])))) for met, col in (("crps", "crps"), ("nls", "nlog_score"), ("brier", "brier"))}
mc.to_csv(W / "model_comparison.csv", index=False); json.dump(extra, open(W / "model_comparison_extra.json", "w"), indent=1)
print(mc.round(4).to_string(index=False)); print(json.dumps(extra, indent=1)[:900])
st = cv.groupby(["model", "rep"]).crps.mean().unstack(); stab = pd.DataFrame({"M2_minus_M1": st.loc["M2"] - st.loc["M1"], "M3c_minus_M2": st.loc["M3c"] - st.loc["M2"], "M1_minus_M0": st.loc["M1"] - st.loc["M0"]}); stab.to_csv(W / "rep_stability.csv")
print("\nDelta CRPS by partition:\n", stab.round(4).to_string())

# ---------------------------------------------------------------- 2 cross-fitted Platt recalibration of P(EC <= 1,500) for the primary model
def logit(p): p = np.clip(p, 1e-4, 1 - 1e-4); return np.log(p / (1 - p))
m2 = cv[cv.model == "M2"].copy(); m2["y"] = (m2.logec <= np.log(1500)).astype(int); m2["lp"] = logit(m2.p_fresh); m2["p_cal"] = np.nan
for rp in sorted(m2.rep.unique()):
    for k in range(1, 5):
        tr = m2[(m2.rep == rp) & (m2.fold != k)]; te = (m2.rep == rp) & (m2.fold == k)
        lr = LogisticRegression(C=1e6).fit(tr[["lp"]], tr.y); m2.loc[te, "p_cal"] = lr.predict_proba(m2.loc[te, ["lp"]])[:, 1]
b0 = ((m2.p_fresh - m2.y) ** 2).mean(); b1 = ((m2.p_cal - m2.y) ** 2).mean()
full = LogisticRegression(C=1e6).fit(m2[["lp"]], m2.y); slope, icpt = float(full.coef_[0][0]), float(full.intercept_[0])
print(f"\nrecalibration (cross-fitted): Brier {b0:.4f} -> {b1:.4f}; calibration slope {slope:.3f}, intercept {icpt:.3f}; mean predicted {m2.p_fresh.mean():.3f} -> {m2.p_cal.mean():.3f} vs observed {m2.y.mean():.3f}")
m2["bin"] = pd.qcut(m2.p_fresh, 10, duplicates="drop", labels=False)
rel = m2.groupby("bin").agg(pred_before=("p_fresh", "mean"), pred_after=("p_cal", "mean"), obs=("y", "mean"), n=("y", "size")).reset_index(); rel.to_csv(W / "reliability_before_after.csv", index=False)
m2["bin2"] = pd.qcut(m2.p_cal, 10, duplicates="drop", labels=False); rel2 = m2.groupby("bin2").agg(pred=("p_cal", "mean"), obs=("y", "mean"), n=("y", "size")).reset_index(); rel2.to_csv(W / "reliability_after_deciles.csv", index=False)
json.dump({"brier_before": float(b0), "brier_after_crossfitted": float(b1), "calibration_slope": slope, "calibration_intercept": icpt, "mean_pred_before": float(m2.p_fresh.mean()), "mean_pred_after": float(m2.p_cal.mean()), "observed": float(m2.y.mean())}, open(W / "calibration_summary.json", "w"), indent=1)
g = pd.read_csv(W / "grid_predictions_v2.csv")
for dn in ("q1", "q3"):
    for c_ in ("p", "lo", "hi"): g[f"{c_}_{dn}_cal"] = full.predict_proba(logit(g[f"{c_}_{dn}"].values).reshape(-1, 1))[:, 1]

# ---------------------------------------------------------------- 3 depth-aware area of applicability
units = des["units"]; num = ["z_elev", "z_rain", "z_coast", "z_river"]
def design(df): return df[num].values, np.column_stack([(df.unit == u).astype(float) for u in units])
Xn, Xo = design(a); Gn, Go = design(g)
rf = RandomForestRegressor(n_estimators=300, min_samples_leaf=5, random_state=1, n_jobs=-1).fit(np.c_[Xn, Xo], a.logec)
base = permutation_importance(rf, np.c_[Xn, Xo], a.logec, n_repeats=20, random_state=1, n_jobs=-1); imp = {n: max(base.importances_mean[j], 0) for j, n in enumerate(num)}
r_ = np.random.default_rng(1); ref = ((rf.predict(np.c_[Xn, Xo]) - a.logec) ** 2).mean(); imp["unit"] = max(float(np.mean([((rf.predict(np.c_[Xn, Xo[r_.permutation(len(a))]]) - a.logec) ** 2).mean() - ref for _ in range(20)])), 0)
w = {k: v / sum(imp.values()) for k, v in imp.items()}; sd, mu = Xn.std(0), Xn.mean(0)
emb = lambda Zn, Zo: np.c_[(Zn - mu) / sd * np.array([w[n] for n in num]), Zo * (w["unit"] / np.sqrt(2))]
T, G = emb(Xn, Xo), emb(Gn, Go); dbar = cdist(T, T).mean(); D = cdist(T, T); fold = a.fold_rep1.values
di_tr = np.array([D[i, fold != fold[i]].min() / dbar for i in range(len(a))]); q1_, q3_ = np.percentile(di_tr, [25, 75]); thr = float(di_tr[di_tr <= q3_ + 1.5 * (q3_ - q1_)].max())
di_g = cdist(G, T).min(1) / dbar; g["inside_cov_aoa"] = (di_g <= thr).astype(int)
rng_u = a.groupby("unit").depth.quantile([.05, .95]).unstack(); rng_u.columns = ["p05", "p95"]
for dn, dep in (("q1", des["ref_depth_q1"]), ("q3", des["ref_depth_q3"])):
    ok = g.unit.map(lambda u: bool(rng_u.loc[u, "p05"] <= dep <= rng_u.loc[u, "p95"])).astype(int); g[f"depth_supported_{dn}"] = ok; g[f"inside_final_{dn}"] = g.inside_cov_aoa * ok
summ = {"threshold": thr, "weights": w, "share_inside_covariates": float(g.inside_cov_aoa.mean()), "unit_depth_range_p05_p95": rng_u.round(1).to_dict("index"),
        "share_depth_supported_q1": float(g.depth_supported_q1.mean()), "share_depth_supported_q3": float(g.depth_supported_q3.mean()), "share_inside_final_q1": float(g.inside_final_q1.mean()), "share_inside_final_q3": float(g.inside_final_q3.mean()), "n_cells": int(len(g))}
json.dump(summ, open(W / "aoa_summary_v2.json", "w"), indent=1); print("\nAOA:", json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in summ.items() if k != "unit_depth_range_p05_p95"}))
g.to_csv(W / "calibrated_grid_v2.csv", index=False)
