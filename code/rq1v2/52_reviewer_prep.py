"""
Reviewer round (journal major revision): attach static water level and TDS to the analytic sample.
Writes rq1_v2/work/reviewer_round/analytic_rr.csv (analytic_v2 + swl, tds, survey code).
"""
import sys, re
from pathlib import Path
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
ROOT = Path(__file__).resolve().parents[2]; W = ROOT / "rq1_v2/work"; RR = W / "reviewer_round"; RR.mkdir(exist_ok=True)
a = pd.read_csv(W / "analytic_v2.csv"); r = pd.read_csv(ROOT / "cleaned_v5/swims_water_sources_cleaned_v5.csv", low_memory=False)
r = r[["Id", "Static_Water_Level_Borehole_m_clean", "Total Dissolved Solids (mg/l)"]].rename(columns={"Static_Water_Level_Borehole_m_clean": "swl", "Total Dissolved Solids (mg/l)": "tds"})
r["tds"] = pd.to_numeric(r.tds, errors="coerce")
a = a.merge(r, on="Id", how="left"); assert len(a) == 1754
def code(s):
    m = re.search(r"(WSS_\w+|BHS|WSD_\w+|WSIS|HASP)\s*$", s.strip()); return m.group(1) if m else ("HASP" if s.startswith("Hydro") else "No survey tag")
a["sv"] = [code(s) for s in a.survey]
a["lswl"] = np.log(a.swl.where(a.swl > 0))
print(a.sv.value_counts()); print("SWL available:", a.swl.notna().sum(), "of", len(a), "; SWL < depth in all:", bool((a.swl.dropna() < a.depth[a.swl.notna()]).all()))
a.to_csv(RR / "analytic_rr.csv", index=False)
