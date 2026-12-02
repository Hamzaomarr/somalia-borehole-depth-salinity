"""
Editor round (decision letter of 2026-12-02): additional analyses.
A  selection into the EC sample: selection model that includes functioning status; analytic sample restricted to functioning boreholes (data written for the R refit);
   multiple imputation of missing EC under MAR with a delta adjustment for non-functional boreholes (tipping-point check)
B  recalibration of the 90% predictive intervals: leave-one-group-out conformal intervals for each validation design
C  size of the predictive interval of the national maps when survey and district variation is added
Writes rq1_v2/work/editor_round/*.csv and analytic_rr2.csv (analytic sample + functioning status)
"""
import sys, re
from pathlib import Path
import numpy as np, pandas as pd, statsmodels.api as sm, statsmodels.formula.api as smf, patsy
from scipy import stats
sys.stdout.reconfigure(encoding="utf-8")
ROOT = Path(__file__).resolve().parents[2]; W = ROOT / "rq1_v2/work"; RR = W / "reviewer_round"; ER = W / "editor_round"; ER.mkdir(exist_ok=True)
import json; des = json.load(open(W / "design.json"))
a = pd.read_csv(RR / "analytic_rr.csv")
v = pd.read_csv(ROOT / "gwpi_v1/swims_water_sources_with_gwpi_v6.csv", dtype=str, keep_default_na=False).replace("", np.nan)
FUN = "Is this water source currently functioning?"; EC = [c for c in v.columns if c.startswith("Electrical Conductivity")][0]; DEP = "What is the depth of this borehole (m)?"
def code(s):
    m = re.search(r"(WSS_\w+|BHS|WSD_\w+|WSIS|HASP)\s*$", s.strip()); return m.group(1) if m else ("HASP" if s.startswith("Hydro") else "No survey tag")
b = v[(v.In_Groundwater_Scope == "1") & (v["Select the type of water source being inspected"] == "Borehole") & v.Latitude_clean.notna()].copy()
b["depth"] = pd.to_numeric(b[DEP], errors="coerce"); b = b[b.depth > 0].copy(); b["has_ec"] = (pd.to_numeric(b[EC], errors="coerce") > 0).astype(int); b["ld"] = np.log(b.depth)
tags = set(v["Metadata Tag"].dropna()); b["tag"] = [t if t in tags else "No survey tag" for t in b["Metadata Tag"].fillna("No survey tag")]; b["sv"] = [code(s) for s in b.tag]
hg = b["GWPIin_HG_Code"]; b["unit"] = np.where(hg.isin(des["pooled_classes"]), "Other units", hg)
for c, name in (("elev", "Elevation_final_m"), ("rain", "CHIRPS_MeanAnnualPrecip_mm_1991_2020"), ("coast", "GWPIin_Dist_Coast_km"), ("river", "GWPIin_Dist_River_km")): b[c] = pd.to_numeric(b[name], errors="coerce")
b["lrain"] = np.log(b.rain.clip(lower=1)); b["lriver"] = np.log1p(b.river); b["x"] = pd.to_numeric(b.Longitude_clean); b["y"] = pd.to_numeric(b.Latitude_clean)
b["district"] = b["District"].fillna("NA").astype(str).str.strip().str.replace("_", " ").str.lower()
b["func"] = b[FUN].map({"Yes": "yes", "No": "no"}).fillna("unknown")
bb = b.dropna(subset=["elev", "lrain", "coast", "lriver", "unit", "x", "y"]).copy(); bb["Id"] = bb["Id"].astype(str); a["Id"] = a["Id"].astype(str)
print("in-scope boreholes with depth > 0 and covariates:", len(bb), "with EC:", int(bb.has_ec.sum()))
print(pd.crosstab(bb.func, bb.has_ec, margins=True))
fa = bb[["Id", "func"]]; a2 = a.merge(fa, on="Id", how="left"); a2["func"] = a2.func.fillna("unknown"); a2["district"] = a2["district"].astype(str).str.lower(); a2.to_csv(RR / "analytic_rr2.csv", index=False)
print("analytic sample by functioning:", a2.func.value_counts().to_dict())
# ---------- A1 selection model with functioning status
COV = "z_elev + z_rain + z_coast + z_river"
dld = np.log(206.0) - np.log(105.0)
rows = []
def ratio(formula, data, weights=None, label="", extra=""):
    y, X = patsy.dmatrices(formula, data, return_type="dataframe")
    m = (sm.WLS(y, X, weights=weights) if weights is not None else sm.OLS(y, X)).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(data.loc[X.index, "district"])[0]})
    di = X.design_info; r1 = pd.DataFrame([{"ld": np.log(105.0), **{k: data[k].mean() for k in ("z_elev", "z_rain", "z_coast", "z_river")}, "unit": data.unit.mode()[0], "sv": data.sv.mode()[0]}]); r2 = r1.copy(); r2["ld"] = np.log(206.0)
    X1, X2 = [np.asarray(patsy.build_design_matrices([di], r)[0]) for r in (r1, r2)]; L = (X2 - X1).ravel(); e = float(L @ m.params.values); se = float(np.sqrt(L @ m.cov_params().values @ L))
    rows.append(dict(model=label, ratio=np.exp(e), lo=np.exp(e - 1.96 * se), hi=np.exp(e + 1.96 * se), n=len(data))); return m, e, se
f0 = f"logec ~ bs(ld, df=4) + C(unit) + {COV}"; f1 = f0 + " + C(sv)"
d = a2.copy(); d["district"] = d.district
sel1 = smf.logit("has_ec ~ bs(ld, df=4) + C(unit) + C(tag) + elev + lrain + coast + lriver + x + y", data=bb).fit(disp=0)
sel2 = smf.logit("has_ec ~ bs(ld, df=4) + C(unit) + C(tag) + elev + lrain + coast + lriver + x + y + C(func)", data=bb).fit(disp=0)
print("selection model pseudo R2: without functioning %.3f, with %.3f" % (sel1.prsquared, sel2.prsquared))
for lab, sel in (("with", sel2),):
    bb["p"] = sel.predict(bb); w = bb[["Id", "p"]].copy(); w["w"] = 1 / w.p; lo, hi = w.w.quantile([.01, .99]); w["w"] = w.w.clip(lo, hi); w["w"] = w.w / w.loc[w.Id.isin(a2.Id), "w"].mean()
dd = a2.merge(w[["Id", "w"]], on="Id", how="left"); dd = dd[dd.w.notna()].copy(); print("weights: n", len(dd), "range %.2f-%.2f" % (dd.w.min(), dd.w.max()))
ratio(f0, a2, None, "No weights, no survey terms"); ratio(f1, a2, None, "No weights, survey fixed effects")
ratio(f0, dd, dd.w.values, "Weights including functioning status, no survey terms"); ratio(f1, dd, dd.w.values, "Weights including functioning status, survey fixed effects")
fn = a2[a2.func == "yes"].copy(); ratio(f0, fn, None, "Functioning boreholes only, no survey terms"); ratio(f1, fn, None, "Functioning boreholes only, survey fixed effects")
ratio(f0, dd[dd.func == "yes"], dd[dd.func == "yes"].w.values, "Functioning boreholes only, weighted, no survey terms")
# interaction functioning x depth in the analytic sample (EC recorded)
nf = a2[a2.func != "unknown"]; m0 = smf.ols(f"logec ~ ld + C(func) + C(unit) + C(sv) + {COV}", data=nf).fit(); m1 = smf.ols(f"logec ~ ld * C(func) + C(unit) + C(sv) + {COV}", data=nf).fit()
print("functioning x depth interaction p:", m1.pvalues.filter(like="ld:").round(3).to_dict(), "| n non-functional with EC:", int((nf.func == "no").sum()))
# ---------- A2 multiple imputation under MAR with delta adjustment
rng = np.random.default_rng(20261202); M = 30
miss = bb[(bb.has_ec == 0)].copy(); print("boreholes without EC:", len(miss), "of which non-functional:", int((miss.func == "no").sum()), "unknown:", int((miss.func == "unknown").sum()))
base = smf.ols(f1, data=a2).fit(); DI = patsy.dmatrices(f1, a2, return_type='dataframe')[1].design_info; sig = np.sqrt(base.scale)
def mi(delta_const=0.0, delta_slope=0.0, which="no"):
    ests, ses = [], []
    for _ in range(M):
        beta = rng.multivariate_normal(base.params.values, base.cov_params().values)
        mm = miss.copy(); mm["z_elev"] = (mm.elev - a2.elev.mean()) / a2.elev.std(ddof=0); mm["z_rain"] = (mm.lrain - np.log(a2.rain.clip(lower=1)).mean()) / np.log(a2.rain.clip(lower=1)).std(ddof=0)
        mm["z_coast"] = (mm.coast - a2.coast.mean()) / a2.coast.std(ddof=0); mm["z_river"] = (mm.lriver - np.log1p(a2.river).mean()) / np.log1p(a2.river).std(ddof=0)
        di = DI; mp = mm.copy(); mp["ld"] = mp.ld.clip(a2.ld.min(), a2.ld.max()); X = np.asarray(patsy.build_design_matrices([di], mp[["ld", "unit", "sv", "z_elev", "z_rain", "z_coast", "z_river"]])[0])
        mm["logec"] = X @ beta + rng.normal(0, sig, len(mm))
        sh = (mm.func == which) if which != "all" else np.ones(len(mm), bool)
        mm.loc[sh, "logec"] += delta_const + delta_slope * (mm.loc[sh, "ld"] - a2.ld.mean())
        full = pd.concat([a2[["logec", "ld", "unit", "sv", "district", "z_elev", "z_rain", "z_coast", "z_river"]], mm[["logec", "ld", "unit", "sv", "district", "z_elev", "z_rain", "z_coast", "z_river"]]], ignore_index=True)
        global rows
        keep = rows; rows = []; _, e, se = ratio(f1, full, None, "tmp"); rows = keep; ests.append(e); ses.append(se)
    ests = np.array(ests); ses = np.array(ses); qb = ests.mean(); U = (ses ** 2).mean(); B = ests.var(ddof=1); T = U + (1 + 1 / M) * B; df = (M - 1) * (1 + U / ((1 + 1 / M) * B)) ** 2
    t = stats.t.ppf(.975, df); return np.exp(qb), np.exp(qb - t * np.sqrt(T)), np.exp(qb + t * np.sqrt(T))
mirows = []
for lab, kw in (("MAR, no adjustment", dict()), ("Non-functional shifted +0.5 in log EC", dict(delta_const=.5)), ("Non-functional shifted +1.0 in log EC", dict(delta_const=1.0)),
                ("Non-functional shifted by +0.5 per unit log depth", dict(delta_slope=.5)), ("Non-functional shifted by -0.5 per unit log depth", dict(delta_slope=-.5)),
                ("Non-functional shifted by +1.0 per unit log depth", dict(delta_slope=1.0)), ("Non-functional shifted by -1.0 per unit log depth", dict(delta_slope=-1.0))):
    r, lo, hi = mi(**kw); mirows.append(dict(scenario=lab, ratio=r, lo=lo, hi=hi, n_imputed=len(miss), n_total=len(a2) + len(miss))); print(lab, round(r, 3), round(lo, 3), round(hi, 3))
S = pd.DataFrame(rows); S.to_csv(ER / "selection_sensitivity.csv", index=False); print(S.round(3).to_string(index=False)); pd.DataFrame(mirows).to_csv(ER / "selection_mi_delta.csv", index=False)
pd.DataFrame([dict(model="without functioning", pseudo_r2=sel1.prsquared), dict(model="with functioning", pseudo_r2=sel2.prsquared)]).to_csv(ER / "selection_model_fit.csv", index=False)
# ---------- B conformal recalibration
cv = pd.read_csv(W / "round3/cv_grouped_predictions.csv"); cvb = pd.read_csv(W / "cv_predictions_v2.csv"); nu, sg = 3.0, 0.387
half_model = stats.t.ppf(.95, nu) * sg; brow = []
def conf(g, grp, label):
    r = (g.logec - g.mu).abs().values; cov = []; qs = []
    for k in g[grp].unique():
        te = (g[grp] == k).values; q = np.quantile(r[~te], 0.9); cov.append((r[te] <= q).sum()); qs.append(q)
    brow.append(dict(design=label, model_coverage=100 * g.covered90.mean(), model_halfwidth=half_model, conformal_coverage=100 * sum(cov) / len(g), conformal_halfwidth_median=np.median(qs), width_ratio=np.median(qs) / half_model))
g = cv[(cv.design == "survey") & (cv.model == "M2")]; conf(g, "survey", "Leave-one-survey-out")
g = cv[(cv.design == "district") & (cv.model == "M2")]; conf(g, "district", "District-grouped")
g = cvb[(cvb.model == "M2") & (cvb.rep == 1)].copy(); conf(g, "fold", "Spatial block (partition 1)")
B_ = pd.DataFrame(brow); B_.to_csv(ER / "conformal_recalibration.csv", index=False); print(B_.round(3).to_string(index=False))
# ---------- C national map interval with group variation
nsim = 400000; z = stats.t.rvs(nu, size=nsim, random_state=1) * sg; sd_s, sd_d = .728, .262
tot = z + rng.normal(0, np.sqrt(sd_s ** 2 + sd_d ** 2), nsim); h0 = np.quantile(z, .95); h1 = np.quantile(tot, .95) ; q = np.quantile(tot - 0, [.05, .95])
pd.DataFrame([dict(halfwidth_model=h0, halfwidth_with_group_variation=(q[1] - q[0]) / 2, ratio=((q[1] - q[0]) / 2) / h0)]).to_csv(ER / "map_interval_inflation.csv", index=False); print("map predictive half-width", round(h0, 3), "->", round((q[1] - q[0]) / 2, 3))
