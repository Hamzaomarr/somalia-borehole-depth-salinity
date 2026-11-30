"""
Reviewer round (Reviewer 2, comment 3): approximate check of why 90% predictive intervals under-cover.
Re-simulates predictive draws from the saved out-of-fold posterior means with the primary-model Student-t (df 3, scale 0.387), then adds
normal variation with the estimated survey (SD 0.728) and district (SD 0.262) standard deviations for groups that were held out.
Approximate: parameter uncertainty and fold-specific scale estimates are not re-simulated. Writes rq1_v2/work/reviewer_round/coverage_check.csv
"""
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; W = ROOT / "rq1_v2/work"
cv = pd.read_csv(W / "round3/cv_grouped_predictions.csv"); cvb = pd.read_csv(W / "cv_predictions_v2.csv"); rng = np.random.default_rng(1)
nu, sg, sd_s, sd_d = 3.0, 0.387, 0.728, 0.262
def cov(sim, y): lo, hi = np.quantile(sim, [.05, .95], axis=1); return ((y >= lo) & (y <= hi)).mean()
rows = []
for dsg, g, v in (("Leave-one-survey-out", cv[(cv.design == "survey") & (cv.model == "M2")], sd_s ** 2 + sd_d ** 2), ("District-grouped", cv[(cv.design == "district") & (cv.model == "M2")], sd_d ** 2), ("Spatial block", cvb[cvb.model == "M2"], 0.0)):
    mu = g.mu.values[:, None]; y = g.logec.values; n = len(g); base = mu + sg * rng.standard_t(nu, (n, 2000)); add = base + (rng.normal(0, np.sqrt(v), (n, 2000)) if v else 0)
    rows.append(dict(design=dsg, n=n, reported=100 * g.covered90.mean(), approx_resimulated=100 * cov(base, y), with_heldout_group_variance=100 * cov(add, y)))
r = pd.DataFrame(rows); r.to_csv(W / "reviewer_round/coverage_check.csv", index=False); print(r.round(1).to_string(index=False))
