"""Audit: formal test of depth x survey heterogeneity among the three large surveys (OLS, 3-df spline) and a pooled spline-by-survey comparison."""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.anova import anova_lm
sys.stdout.reconfigure(encoding="utf-8"); warnings.filterwarnings("ignore")
W = Path(__file__).resolve().parents[2] / "rq1_v2/work"; a = pd.read_csv(W / "analytic_v2.csv")
big = a.survey.value_counts(); keep = big[big >= 250].index; d = a[a.survey.isin(keep)].copy(); d["sv"] = d.survey.str[:22]
base = "logec ~ C(unit) + z_elev + z_rain + z_coast + z_river + C(sv)"
m0 = smf.ols(base + " + bs(ld, df=3)", data=d).fit(); m1 = smf.ols(base + " + bs(ld, df=3):C(sv) + bs(ld, df=3)", data=d).fit()
print("surveys:", list(keep.str[:30]), "n =", len(d))
print(anova_lm(m0, m1).round(4).to_string())
# distribution of depth and EC by survey for the three surveys (is the depth range comparable?)
print(d.groupby("sv").agg(n=("depth", "size"), depth_med=("depth", "median"), ec_med=("ec", "median"), share_unit_CSFK=("unit", lambda s: (s == "CSFK-M/H").mean()), share_unit_ULM=("unit", lambda s: (s == "U-L/M").mean())).round(2).to_string())
