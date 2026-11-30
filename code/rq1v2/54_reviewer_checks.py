"""
Reviewer round (journal major revision): checks that need no additive-model refit.
 A. depth by survey interaction and meta-analysis without BHS and WSS_BA (Reviewer 1)
 B. missing data by variable and comparison of boreholes with and without EC (Reviewer 2, comment 6)
 C. static water level availability, TDS/EC ratio by survey, timing of inspection vs establishment (Reviewer 1 questions)
 D. survey representation by latitude band (Reviewer 2, comment 1)
 E. Bayesian convergence diagnostics (Reviewer 2, comment 3)
Writes rq1_v2/work/reviewer_round/*.csv and checks_report.txt
"""
import sys, re, warnings, json
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
from scipy import stats
sys.stdout.reconfigure(encoding="utf-8"); warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]; W = ROOT / "rq1_v2/work"; RR = W / "reviewer_round"; lines = []
def P(*x):
    s = " ".join(str(v) for v in x); lines.append(s); print(s)
a = pd.read_csv(RR / "analytic_rr.csv"); des = json.load(open(W / "design.json")); dld = np.log(206.0 / 105.0); COV = "z_elev + z_rain + z_coast + z_river"
def code(s):
    s = str(s); m = re.search(r"(WSS_\w+|BHS|WSD_\w+|WSIS|HASP)\s*$", s.strip()); return m.group(1) if m else ("HASP" if s.startswith("Hydro") else "No survey tag")

# ---------------------------------------------------------------- A
P("=== A1. Depth by survey interaction among the 3 largest survey groups, spline 3 df of log depth (as Table S6)")
def ftest(d, label):
    m0 = smf.ols(f"logec ~ bs(ld, df=3) + C(sv) + C(unit) + {COV}", data=d).fit(); m1 = smf.ols(f"logec ~ bs(ld, df=3) * C(sv) + C(unit) + {COV}", data=d).fit(); f, p, df = m1.compare_f_test(m0)
    P(f"{label}: surveys {sorted(d.sv.unique())}, n = {len(d)}, F = {f:.3f}, df = {int(df)}, p = {p:.3g}"); return dict(analysis=label, n=len(d), surveys=", ".join(sorted(d.sv.unique())), F=f, df=int(df), p=p)
rowsA = []
top = a.sv.value_counts().index[:3]; rowsA.append(ftest(a[a.sv.isin(top)], "All surveys, 3 largest groups (original check)"))
b = a[~a.sv.isin(["BHS", "WSS_BA"])]; top2 = b.sv.value_counts().index[:3]; rowsA.append(ftest(b[b.sv.isin(top2)], "Without BHS and WSS_BA, 3 largest remaining groups"))
# all remaining surveys, linear log depth
def ftest_lin(d, label):
    m0 = smf.ols(f"logec ~ ld + C(sv) + C(unit) + {COV}", data=d).fit(); m1 = smf.ols(f"logec ~ ld * C(sv) + C(unit) + {COV}", data=d).fit(); f, p, df = m1.compare_f_test(m0)
    P(f"{label}: n = {len(d)}, surveys {d.sv.nunique()}, F = {f:.3f}, df = {int(df)}, p = {p:.3g}"); return dict(analysis=label, n=len(d), surveys=", ".join(sorted(d.sv.unique())), F=f, df=int(df), p=p)
rowsA.append(ftest_lin(a, "All 10 surveys, linear log depth by survey"))
rowsA.append(ftest_lin(b, "8 surveys without BHS and WSS_BA, linear log depth by survey"))
rowsA.append(ftest_lin(a[a.sv != "WSS_BA"], "9 surveys without WSS_BA, linear log depth by survey"))
# within districts, as 39_within_district_test.py
def within_district(d0, label):
    ns = d0.groupby("district").sv.nunique(); d = d0[d0.district.isin(ns[ns >= 2].index)].copy(); cnt = d.sv.value_counts(); d = d[d.sv.isin(cnt[cnt >= 25].index)].copy()
    ns = d.groupby("district").sv.nunique(); d = d[d.district.isin(ns[ns >= 2].index)].copy(); d["dist_id"] = pd.factorize(d.district)[0]; ref = "WSS_NATl"
    f0 = f"logec ~ C(district) + C(sv) + C(unit) + {COV} + ld"; f1 = f0 + f" + ld:C(sv, Treatment('{ref}'))"
    m0 = smf.ols(f0, data=d).fit(); m1 = smf.ols(f1, data=d).fit(); f, p, df = m1.compare_f_test(m0)
    mc = smf.ols(f1, data=d).fit(cov_type="cluster", cov_kwds={"groups": d.dist_id.values}); names = [n for n in mc.params.index if n.startswith("ld:")]
    R = np.zeros((len(names), len(mc.params))); [R.__setitem__((i, list(mc.params.index).index(n)), 1) for i, n in enumerate(names)]; w = mc.wald_test(R, scalar=True)
    P(f"{label}: districts {d.district.nunique()}, n = {len(d)}, surveys {sorted(d.sv.unique())}; F = {f:.3f} (df {int(df)}), p = {p:.3g}; cluster-robust chi2 = {float(w.statistic):.2f} (df {len(names)}), p = {float(w.pvalue):.3g}")
    return dict(analysis=label, n=len(d), surveys=", ".join(sorted(d.sv.unique())), F=f, df=int(df), p=p, districts=d.district.nunique(), chi2=float(w.statistic), p_wald=float(w.pvalue))
rowsA.append(within_district(a, "Within districts, all surveys (original check, Table S11)"))
rowsA.append(within_district(b, "Within districts, without BHS and WSS_BA"))
pd.DataFrame(rowsA).to_csv(RR / "interaction_without_BHS_WSSBA.csv", index=False)

P("\n=== A2. Random-effects meta-analysis, linear log depth per survey (as Table S10), with and without BHS and WSS_BA")
def meta(d, label):
    rows = []
    for s, g in d.groupby("sv"):
        m = smf.ols(f"logec ~ ld + {COV}", data=g).fit(cov_type="HC3"); rows.append(dict(survey=s, n=len(g), est=m.params["ld"] * dld, se=m.bse["ld"] * dld))
    S = pd.DataFrame(rows); k = len(S); wts = 1 / S.se ** 2; fe = (wts * S.est).sum() / wts.sum(); Q = (wts * (S.est - fe) ** 2).sum(); C = wts.sum() - (wts ** 2).sum() / wts.sum(); tau2 = max(0, (Q - (k - 1)) / C)
    ws = 1 / (S.se ** 2 + tau2); mu = (ws * S.est).sum() / ws.sum(); se = np.sqrt(1 / ws.sum()); I2 = max(0, (Q - (k - 1)) / Q) * 100; t = stats.t.ppf(.975, k - 2); pq = 1 - stats.chi2.cdf(Q, k - 1)
    r = dict(analysis=label, k=k, n=len(d), pooled=np.exp(mu), lo=np.exp(mu - 1.96 * se), hi=np.exp(mu + 1.96 * se), tau=np.sqrt(tau2), I2=I2, Q=Q, p_Q=pq, pred_lo=np.exp(mu - t * np.sqrt(tau2 + se ** 2)), pred_hi=np.exp(mu + t * np.sqrt(tau2 + se ** 2)))
    P({k_: (round(v_, 4) if isinstance(v_, float) else v_) for k_, v_ in r.items()}); return r
pd.DataFrame([meta(a, "All 10 surveys"), meta(a[a.sv != "WSS_BA"], "Without WSS_BA"), meta(b, "Without BHS and WSS_BA")]).to_csv(RR / "meta_without_BHS_WSSBA.csv", index=False)

# ---------------------------------------------------------------- B
P("\n=== B. Missing data among boreholes (all in-scope groundwater sources of type borehole)")
v = pd.read_csv(ROOT / "gwpi_v1/swims_water_sources_with_gwpi_v6.csv", dtype=str, keep_default_na=False).replace("", np.nan)
ECc = [c for c in v.columns if c.startswith("Electrical Conductivity")][0]; DEP = "What is the depth of this borehole (m)?"; FUN = "Is this water source currently functioning?"
bh = v[(v.In_Groundwater_Scope == "1") & (v["Select the type of water source being inspected"] == "Borehole")].copy(); P("boreholes:", len(bh))
bh["ec"] = pd.to_numeric(bh[ECc], errors="coerce"); bh["depth"] = pd.to_numeric(bh[DEP], errors="coerce"); bh["swl"] = pd.to_numeric(bh["Static_Water_Level_Borehole_m_clean"], errors="coerce")
bh["has_coord"] = bh.Latitude_clean.notna(); bh["has_ec"] = bh.ec > 0; bh["has_depth"] = bh.depth > 0; bh["has_hg"] = bh["GWPIin_HG_Code"].notna()
cov_cols = {"Elevation": "Elevation_final_m", "Rainfall": "CHIRPS_MeanAnnualPrecip_mm_1991_2020", "Distance to coast": "GWPIin_Dist_Coast_km", "Distance to river": "GWPIin_Dist_River_km"}
rows = [dict(variable="Valid coordinates", missing=int((~bh.has_coord).sum())), dict(variable="EC", missing=int((~bh.has_ec).sum())), dict(variable="Depth greater than 0 m", missing=int((~bh.has_depth).sum())),
        dict(variable="Hydrogeological class (within 10 km)", missing=int((~bh.has_hg).sum()))]
for k_, c in cov_cols.items(): rows.append(dict(variable=k_, missing=int(pd.to_numeric(bh[c], errors="coerce").isna().sum())))
rows += [dict(variable="Survey tag (coded as No survey tag, not excluded)", missing=int(bh["Metadata Tag"].isna().sum())), dict(variable="Static water level (not used for eligibility)", missing=int(bh.swl.isna().sum())),
         dict(variable="Functioning status (not used for eligibility)", missing=int(bh[FUN].isna().sum()))]
M = pd.DataFrame(rows); M["of"] = len(bh); M["missing_pct"] = 100 * M.missing / len(bh); M.to_csv(RR / "missing_by_variable.csv", index=False); P(M.round(1).to_string(index=False))
P("missing EC and depth together:", int((~bh.has_ec & ~bh.has_depth).sum()), "; complete on all eligibility variables:", int((bh.has_coord & bh.has_ec & bh.has_depth & bh.has_hg).sum()))
# boreholes with coordinates and depth: EC recorded vs not
c = bh[bh.has_coord & bh.has_depth].copy(); c["sv"] = [code(s) for s in c["Metadata Tag"].fillna("No survey tag")]; c["lat"] = pd.to_numeric(c.Latitude_clean)
c["band"] = pd.cut(c.lat, [-10, 6, 9, 20], labels=["south of 6°N", "6 to 9°N", "north of 9°N"]); c["func"] = c[FUN].map({"Yes": 1, "No": 0})
c["year"] = pd.to_datetime(c.Inspection_Date_ISO, errors="coerce").dt.year
def summ(g):
    return pd.Series(dict(n=len(g), depth_median=g.depth.median(), nonfunctional_pct=100 * (1 - g.func.mean()), swl_available_pct=100 * g.swl.notna().mean(), swl_median=g.swl.median(),
                          south_pct=100 * (g.band == "south of 6°N").mean(), central_pct=100 * (g.band == "6 to 9°N").mean(), north_pct=100 * (g.band == "north of 9°N").mean(), year_median=g.year.median()))
cmp_ = c.groupby(c.has_ec.map({True: "EC recorded", False: "EC not recorded"})).apply(summ).T; P("\nboreholes with coordinates and depth > 0, by EC availability\n" + cmp_.round(1).to_string()); cmp_.to_csv(RR / "ec_recorded_vs_not.csv")
bysv = c.groupby("sv").agg(n=("has_ec", "size"), ec_pct=("has_ec", lambda x: 100 * x.mean())).sort_values("n", ascending=False); P("\nshare with EC by survey\n" + bysv.round(1).to_string()); bysv.to_csv(RR / "ec_share_by_survey.csv")
byband = c.groupby("band").agg(n=("has_ec", "size"), ec_pct=("has_ec", lambda x: 100 * x.mean())); P("\nshare with EC by latitude band\n" + byband.round(1).to_string())
# chi-square tests
for var in ["sv", "band"]:
    tab = pd.crosstab(c[var], c.has_ec); chi2, p, dof, _ = stats.chi2_contingency(tab); P(f"EC availability by {var}: chi2 = {chi2:.1f}, df = {dof}, p = {p:.3g}")
ff = c.dropna(subset=["func"]); tab = pd.crosstab(ff.func, ff.has_ec); chi2, p, dof, _ = stats.chi2_contingency(tab); P(f"EC availability by functioning: chi2 = {chi2:.1f}, df = {dof}, p = {p:.3g}; % with EC functioning {100*ff[ff.func==1].has_ec.mean():.1f}, non-functional {100*ff[ff.func==0].has_ec.mean():.1f}")
P(f"Mann-Whitney depth EC vs no EC: p = {stats.mannwhitneyu(c[c.has_ec].depth, c[~c.has_ec].depth).pvalue:.3g}")

# ---------------------------------------------------------------- C
P("\n=== C1. Static water level in the analytic sample")
sw = a.groupby("sv").agg(n=("swl", "size"), swl_n=("swl", "count"), swl_median=("swl", "median"), depth_median=("depth", "median")); sw["swl_pct"] = 100 * sw.swl_n / sw.n
tot = pd.DataFrame([dict(n=len(a), swl_n=a.swl.notna().sum(), swl_median=a.swl.median(), depth_median=a.depth.median(), swl_pct=100 * a.swl.notna().mean())], index=["All"]); sw = pd.concat([sw.sort_values("n", ascending=False), tot]); P(sw.round(1).to_string()); sw.to_csv(RR / "swl_by_survey.csv")
s_ = a.dropna(subset=["swl"]); rho = stats.spearmanr(s_.depth, s_.swl); P(f"Spearman depth vs SWL: rho = {rho.correlation:.3f}, n = {len(s_)}; median depth below SWL {np.median(s_.depth - s_.swl):.0f} m")
rr = stats.spearmanr(s_.swl, s_.logec); P(f"Spearman SWL vs log EC: rho = {rr.correlation:.3f}, p = {rr.pvalue:.3g}")
P("\n=== C2. TDS/EC ratio by survey (analytic sample, TDS > 0)")
t = a[a.tds > 0].copy(); t["ratio"] = t.tds / t.ec
tr = t.groupby("sv").agg(n_tds=("ratio", "size"), ratio_median=("ratio", "median"), ratio_q1=("ratio", lambda x: x.quantile(.25)), ratio_q3=("ratio", lambda x: x.quantile(.75)), tds_gt_ec=("ratio", lambda x: int((x > 1).sum())))
ec_sv = a.groupby("sv").ec.agg(["size", "median"]).rename(columns={"size": "n", "median": "ec_median"}); tr = ec_sv.join(tr).sort_values("n", ascending=False); P(tr.round(2).to_string()); tr.to_csv(RR / "tds_ec_ratio_by_survey.csv")
ba = a[a.sv == "WSS_BA"]; P("WSS_BA districts:", ba.district.value_counts().to_dict(), "; inspection dates", ba.Inspection_Date_ISO.min(), "to", ba.Inspection_Date_ISO.max(), "; EC < 500:", int((ba.ec < 500).sum()))
P("\n=== C3. Timing: inspection date vs establishment date (analytic sample)")
r5 = pd.read_csv(ROOT / "cleaned_v5/swims_water_sources_cleaned_v5.csv", low_memory=False)[["Id", "Enter the date when the source was established", "Year established"]]
t3 = a.merge(r5, on="Id", how="left"); est = pd.to_datetime(t3["Enter the date when the source was established"], errors="coerce"); ins = pd.to_datetime(t3.Inspection_Date_ISO, errors="coerce")
gap = (ins - est).dt.days / 365.25; ok = gap.notna() & (est.dt.year >= 1950)
P(f"establishment date recorded and plausible: {int(ok.sum())} of {len(t3)}; years from establishment to inspection: median {gap[ok].median():.1f}, IQR {gap[ok].quantile(.25):.1f} to {gap[ok].quantile(.75):.1f}; inspected within 1 year of establishment: {int((ok & (gap.abs() <= 1)).sum())}")
pd.DataFrame([dict(est_recorded=int(ok.sum()), n=len(t3), gap_median=gap[ok].median(), gap_q1=gap[ok].quantile(.25), gap_q3=gap[ok].quantile(.75), within_1y=int((ok & (gap.abs() <= 1)).sum()))]).to_csv(RR / "inspection_timing.csv", index=False)

# ---------------------------------------------------------------- D
P("\n=== D. Survey representation by latitude band (analytic sample)")
a["band"] = pd.cut(a.lat, [-10, 6, 9, 20], labels=["south of 6°N", "6 to 9°N", "north of 9°N"]); a["svg"] = np.where(a.sv.isin(["No survey tag", "WSS_NATl", "BHS"]), a.sv, "7 smaller surveys")
ct = pd.crosstab(a.band, a.svg, margins=True); P(ct.to_string()); ct.to_csv(RR / "survey_by_latitude_band.csv")
reg = a.Region.value_counts(); P("boreholes per region:\n" + reg.to_string()); reg.to_csv(RR / "boreholes_by_region.csv")

# ---------------------------------------------------------------- E
P("\n=== E. Bayesian convergence diagnostics")
R3 = W / "round3"; s0 = pd.read_csv(R3 / "bayes_summary.csv", index_col=0); P(s0.to_string()); P(open(R3 / "bayes_report.txt", encoding="utf-8").read().splitlines()[1])
try:
    import arviz as az
    for tag, pat in (("main", "bayes_chain{}.nc"), ("wider prior", "bayes_prior1_chain{}.nc")):
        ids = [az.from_netcdf(R3 / pat.format(i)) for i in range(4)]; idata = az.concat(ids, dim="chain")
        div = idata.sample_stats.diverging.values; per = div.sum(axis=1).tolist()
        sm_ = az.summary(idata, var_names=["~mu"], filter_vars=None, round_to=4) if False else az.summary(idata, round_to=4)
        sm_.to_csv(RR / f"bayes_full_summary_{tag.replace(' ', '_')}.csv")
        P(f"{tag}: parameters {len(sm_)}; divergences per chain {per}; max r_hat {sm_.r_hat.max():.3f}; min bulk ESS {sm_.ess_bulk.min():.0f}; min tail ESS {sm_.ess_tail.min():.0f}; share r_hat > 1.01: {(sm_.r_hat > 1.01).mean():.3f}")
        sub = sm_.loc[[i for i in sm_.index if i.split('[')[0] in ("ratio_pop", "tau_slope", "sigma_survey", "sigma_district", "gp_sd", "gp_range", "sigma", "nu")]]
        sub.to_csv(RR / f"bayes_key_summary_{tag.replace(' ', '_')}.csv"); P(sub[["mean", "sd", "r_hat", "ess_bulk", "ess_tail"]].to_string())
except Exception as ex: P("arviz full summary failed:", repr(ex))
(RR / "checks_report.txt").write_text("\n".join(lines), encoding="utf-8")
