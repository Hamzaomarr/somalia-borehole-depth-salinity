"""
Revision analyses requested by the pre-submission assessment.
 S9  survey by unit counts and within-unit depth slopes (does survey heterogeneity persist inside hydrogeological units?)
 S10 coverage of the 90% predictive intervals by validation design
 S11 selection sensitivity (inverse-probability weighting for EC availability)
 S12 random-effects meta-analysis over all 10 surveys
Writes rq1_v2/work/revision/*.csv and revision_report.txt
"""
import sys, warnings, json
from pathlib import Path
import numpy as np, pandas as pd, patsy
import statsmodels.api as sm, statsmodels.formula.api as smf
from scipy import stats
sys.stdout.reconfigure(encoding="utf-8"); warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]; W = ROOT / "rq1_v2/work"; RV = W / "revision"; RV.mkdir(exist_ok=True)
a = pd.read_csv(W / "analytic_v2.csv"); des = json.load(open(W / "design.json")); dld = np.log(206.0 / 105.0); lines = []
def P(*x):
    s = " ".join(str(v) for v in x); lines.append(s); print(s)
COV = "z_elev + z_rain + z_coast + z_river"
def code(s):
    import re
    m = re.search(r"(WSS_\w+|BHS|WSD_\w+|WSIS|HASP)\s*$", s.strip()); return m.group(1) if m else ("HASP" if s.startswith("Hydro") else s)
a["sv"] = [code(s) for s in a.survey]; a["dist_id"] = pd.factorize(a.district)[0]

# ---------------------------------------------------------------- S9
P("=== S9a. Boreholes by survey and hydrogeological unit")
ct = pd.crosstab(a.sv, a.unit)[des["units"]]; P(ct.to_string()); ct.to_csv(RV / "survey_by_unit_counts.csv")
rows = []
for u in ["CSFK-M/H", "U-L/M", "CSF-M"]:
    d0 = a[a.unit == u]; cells = d0.sv.value_counts(); keep = cells[cells >= 30].index.tolist(); d = d0[d0.sv.isin(keep)].copy(); d["dist_id"] = pd.factorize(d.district)[0]
    for s in keep:
        g = d[d.sv == s].copy(); g["dist_id"] = pd.factorize(g.district)[0]
        m = smf.ols(f"logec ~ ld + {COV}", data=g).fit(cov_type="cluster", cov_kwds={"groups": g.dist_id.values}); b, se = m.params["ld"], m.bse["ld"]
        rows.append(dict(unit=u, survey=s, n=len(g), ratio=np.exp(b * dld), lo=np.exp((b - 1.96 * se) * dld), hi=np.exp((b + 1.96 * se) * dld)))
    m0 = smf.ols(f"logec ~ ld + C(sv) + {COV}", data=d).fit(); m1 = smf.ols(f"logec ~ ld * C(sv) + {COV}", data=d).fit(); f, p, _ = m1.compare_f_test(m0)
    rows.append(dict(unit=u, survey="F test of depth by survey", n=len(d), ratio=f, lo=np.nan, hi=p))
S9 = pd.DataFrame(rows); S9.to_csv(RV / "within_unit_slopes.csv", index=False); P("\n=== S9b. Within-unit depth ratio (206 m vs 105 m, linear log depth) by survey, cells with at least 30 boreholes; last row of each unit is the F test (ratio col = F, hi col = p)\n" + S9.round(4).to_string(index=False))

# ---------------------------------------------------------------- S10
cv = pd.read_csv(W / "round3/cv_grouped_predictions.csv"); cvb = pd.read_csv(W / "cv_predictions_v2.csv")
cov_rows = []
for dsg, dn in (("survey", "Leave-one-survey-out"), ("district", "District-grouped")):
    for m in ("M1", "M2", "M2lin", "M2r"): cov_rows.append((dn, m, 100 * cv[(cv.design == dsg) & (cv.model == m)].covered90.mean()))
for m in ("M0", "M1", "M2", "M3c"): cov_rows.append(("Spatial block", m, 100 * cvb[cvb.model == m].covered90.mean()))
S10 = pd.DataFrame(cov_rows, columns=["design", "model", "coverage_pct"]); S10.to_csv(RV / "coverage_by_design.csv", index=False); P("\n=== S10. Coverage of 90% predictive intervals\n" + S10.round(1).to_string(index=False))

# ---------------------------------------------------------------- S11
v = pd.read_csv(ROOT / "gwpi_v1/swims_water_sources_with_gwpi_v6.csv", dtype=str, keep_default_na=False).replace("", np.nan)
EC = [c for c in v.columns if c.startswith("Electrical Conductivity")][0]; DEP = "What is the depth of this borehole (m)?"
b = v[(v.In_Groundwater_Scope == "1") & (v["Select the type of water source being inspected"] == "Borehole") & v.Latitude_clean.notna()].copy()
b["depth"] = pd.to_numeric(b[DEP], errors="coerce"); b = b[b.depth > 0].copy(); b["has_ec"] = (pd.to_numeric(b[EC], errors="coerce") > 0).astype(int); b["ld"] = np.log(b.depth)
b["tag"] = b["Metadata Tag"].fillna("No survey tag"); b["tag"] = [t if t in set(v["Metadata Tag"].dropna()) else "No survey tag" for t in b.tag]
hg = b["GWPIin_HG_Code"]; b["unit"] = np.where(hg.isin(des["pooled_classes"]), "Other units", hg)
for c, name in (("elev", "Elevation_final_m"), ("rain", "CHIRPS_MeanAnnualPrecip_mm_1991_2020"), ("coast", "GWPIin_Dist_Coast_km"), ("river", "GWPIin_Dist_River_km")): b[c] = pd.to_numeric(b[name], errors="coerce")
b["lrain"] = np.log(b.rain.clip(lower=1)); b["lriver"] = np.log1p(b.river); b["x"] = pd.to_numeric(b.Longitude_clean); b["y"] = pd.to_numeric(b.Latitude_clean)
bb = b.dropna(subset=["elev", "lrain", "coast", "lriver", "unit", "x", "y"]).copy(); P(f"\n=== S11. In-scope boreholes with depth > 0: {len(b)}; with complete covariates: {len(bb)}; with EC: {int(bb.has_ec.sum())}")
sel = smf.logit("has_ec ~ bs(ld, df=4) + C(unit) + C(tag) + elev + lrain + coast + lriver + x + y", data=bb).fit(disp=0)
bb["p_ec"] = sel.predict(bb); P("selection model pseudo R2 %.3f; mean P(EC) %.3f" % (sel.prsquared, bb.p_ec.mean()))
bb["Id"] = bb["Id"].astype(str); a["Id"] = a["Id"].astype(str); w = bb[["Id", "p_ec"]].copy(); w["w"] = 1 / w.p_ec; lo, hi = w.w.quantile([.01, .99]); w["w"] = w.w.clip(lo, hi); w["w"] = w.w / w.loc[w.Id.isin(a.Id), "w"].mean()
d = a.merge(w[["Id", "w"]], on="Id", how="left"); P("analysed boreholes with a weight: %d of %d; weight range %.2f to %.2f" % (d.w.notna().sum(), len(d), d.w.min(), d.w.max())); d = d[d.w.notna()].copy(); d["dist_id"] = pd.factorize(d.district)[0]
rows = []
def ratio(formula, data, weights=None, label=""):
    y, X = patsy.dmatrices(formula, data, return_type="dataframe")
    m = (sm.WLS(y, X, weights=weights) if weights is not None else sm.OLS(y, X)).fit(cov_type="cluster", cov_kwds={"groups": data.loc[X.index, "dist_id"].values})
    ref = X.mean(0).to_frame().T; base = {c: ref[c].iloc[0] for c in X.columns}; di = X.design_info
    r1 = pd.DataFrame([{"ld": np.log(105.0), **{k: data[k].mean() for k in ("z_elev", "z_rain", "z_coast", "z_river")}, "unit": data.unit.mode()[0], "sv": data.sv.mode()[0]}]); r2 = r1.copy(); r2["ld"] = np.log(206.0)
    X1, X2 = [np.asarray(patsy.build_design_matrices([di], r)[0]) for r in (r1, r2)]; L = (X2 - X1).ravel(); e = float(L @ m.params.values); se = float(np.sqrt(L @ m.cov_params().values @ L))
    rows.append(dict(model=label, ratio=np.exp(e), lo=np.exp(e - 1.96 * se), hi=np.exp(e + 1.96 * se), n=len(data)))
f0 = f"logec ~ bs(ld, df=4) + C(unit) + {COV}"; f1 = f0 + " + C(sv)"
ratio(f0, d, None, "OLS, no weights, no survey terms"); ratio(f0, d, d.w.values, "OLS, inverse-probability weights, no survey terms"); ratio(f1, d, None, "OLS with survey fixed effects, no weights"); ratio(f1, d, d.w.values, "OLS with survey fixed effects, inverse-probability weights")
S11 = pd.DataFrame(rows); S11.to_csv(RV / "ipw_sensitivity.csv", index=False); P(S11.round(3).to_string(index=False))

# ---------------------------------------------------------------- S12
rows = []
for s, g in a.groupby("sv"):
    g = g.copy(); m = smf.ols(f"logec ~ ld + {COV}", data=g).fit(cov_type="HC3"); rows.append(dict(survey=s, n=len(g), est=m.params["ld"] * dld, se=m.bse["ld"] * dld))
S12 = pd.DataFrame(rows); k = len(S12); wts = 1 / S12.se ** 2; fe = (wts * S12.est).sum() / wts.sum(); Q = (wts * (S12.est - fe) ** 2).sum(); C = wts.sum() - (wts ** 2).sum() / wts.sum(); tau2 = max(0, (Q - (k - 1)) / C)
ws = 1 / (S12.se ** 2 + tau2); mu = (ws * S12.est).sum() / ws.sum(); se_mu = np.sqrt(1 / ws.sum()); I2 = max(0, (Q - (k - 1)) / Q) * 100; tcrit = stats.t.ppf(.975, k - 2)
res = dict(k=k, pooled=np.exp(mu), lo=np.exp(mu - 1.96 * se_mu), hi=np.exp(mu + 1.96 * se_mu), tau=np.sqrt(tau2), I2=I2, pred_lo=np.exp(mu - tcrit * np.sqrt(tau2 + se_mu ** 2)), pred_hi=np.exp(mu + tcrit * np.sqrt(tau2 + se_mu ** 2)))
S12["ratio"] = np.exp(S12.est); S12["lo"] = np.exp(S12.est - 1.96 * S12.se); S12["hi"] = np.exp(S12.est + 1.96 * S12.se); S12.to_csv(RV / "meta10_surveys.csv", index=False); pd.DataFrame([res]).to_csv(RV / "meta10_pooled.csv", index=False)
P("\n=== S12. Random-effects meta-analysis over all 10 surveys (linear log depth plus covariates, HC3)\n" + S12.round(3).to_string(index=False)); P({k_: round(float(v_), 3) for k_, v_ in res.items()})
(RV / "revision_report.txt").write_text("\n".join(lines), encoding="utf-8")
