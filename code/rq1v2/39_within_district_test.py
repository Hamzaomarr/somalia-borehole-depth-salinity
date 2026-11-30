"""
Does the survey-specific depth slope persist when surveys are compared inside the same district?
Districts with boreholes from at least 2 surveys, district fixed effects, linear log depth by survey, unit and the four covariates.
Writes rq1_v2/work/revision/within_district.csv and within_district_report.txt
"""
import sys, re, warnings
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
sys.stdout.reconfigure(encoding="utf-8"); warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]; W = ROOT / "rq1_v2/work"; RV = W / "revision"; RV.mkdir(exist_ok=True)
a = pd.read_csv(W / "analytic_v2.csv"); dld = np.log(206.0 / 105.0); lines = []
def P(*x):
    s = " ".join(str(v) for v in x); lines.append(s); print(s)
def code(s):
    m = re.search(r"(WSS_\w+|BHS|WSD_\w+|WSIS|HASP)\s*$", s.strip()); return m.group(1) if m else ("HASP" if s.startswith("Hydro") else s)
a["sv"] = [code(s) for s in a.survey]; ns = a.groupby("district").sv.nunique(); d = a[a.district.isin(ns[ns >= 2].index)].copy()
cnt = d.sv.value_counts(); keep = cnt[cnt >= 25].index.tolist(); d = d[d.sv.isin(keep)].copy(); ns = d.groupby("district").sv.nunique(); d = d[d.district.isin(ns[ns >= 2].index)].copy()
d["dist_id"] = pd.factorize(d.district)[0]; P(f"districts with at least 2 surveys of 25 or more boreholes: {d.district.nunique()}; boreholes: {len(d)}; surveys: {sorted(d.sv.unique())}")
COV = "z_elev + z_rain + z_coast + z_river"
ref = "WSS_NATl"; m0 = smf.ols(f"logec ~ C(district) + C(sv) + C(unit) + {COV} + ld", data=d).fit(); m1 = smf.ols(f"logec ~ C(district) + C(sv) + C(unit) + {COV} + ld + ld:C(sv, Treatment('{ref}'))", data=d).fit()
f, p, df = m1.compare_f_test(m0); P(f"F test of depth by survey with district fixed effects: F = {f:.3f}, df = {int(df)}, p = {p:.4g}")
mc = smf.ols(f"logec ~ C(district) + C(sv) + C(unit) + {COV} + ld + ld:C(sv, Treatment('{ref}'))", data=d).fit(cov_type="cluster", cov_kwds={"groups": d.dist_id.values})
names = [n for n in mc.params.index if n.startswith("ld:")]; R = np.zeros((len(names), len(mc.params)))
for i, n in enumerate(names): R[i, list(mc.params.index).index(n)] = 1
w = mc.wald_test(R, scalar=True); P(f"cluster-robust Wald test of the same interaction: chi2 = {float(w.statistic):.3f}, df = {len(names)}, p = {float(w.pvalue):.4g}")
rows = []
for s in sorted(d.sv.unique()):
    g = d[d.sv == s].copy(); gg = d[d.district.isin(g.district.unique())].copy(); gg["dist_id"] = pd.factorize(gg.district)[0]
    # survey-specific slope: ld effect from the interaction model, reference slope plus the survey contrast
    b = mc.params["ld"] + (0 if s == ref else mc.params[f"ld:C(sv, Treatment('{ref}'))[T.{s}]"])
    L = np.zeros(len(mc.params)); L[list(mc.params.index).index("ld")] = 1
    if s != ref: L[list(mc.params.index).index(f"ld:C(sv, Treatment('{ref}'))[T.{s}]")] = 1
    se = float(np.sqrt(L @ mc.cov_params().values @ L)); rows.append(dict(survey=s, n=len(g), districts=g.district.nunique(), ratio=np.exp(b * dld), lo=np.exp((b - 1.96 * se) * dld), hi=np.exp((b + 1.96 * se) * dld)))
S = pd.DataFrame(rows); S.to_csv(RV / "within_district.csv", index=False); P(S.round(3).to_string(index=False))
pd.DataFrame([dict(districts=d.district.nunique(), boreholes=len(d), F=f, df=int(df), p_F=p, chi2=float(w.statistic), p_wald=float(w.pvalue))]).to_csv(RV / "within_district_tests.csv", index=False)
(RV / "within_district_report.txt").write_text("\n".join(lines), encoding="utf-8")
