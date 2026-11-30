"""
Revision: prior-sensitivity rerun of Round 3 step 4 (C3): fully Bayesian hierarchical model (PyMC) with survey-specific depth slopes, so that the between-survey slope variance is inferred
properly with only 10 surveys.  Structure: Student-t likelihood; unit effects; covariates; common spline in log depth; survey and district intercepts;
survey-specific linear slope on centred log depth; Matern-3/2 spatial Gaussian process (HSGP approximation).
Outputs rq1_v2/work/round3/bayes_*.csv and bayes_report.txt
"""
import sys, warnings, json
from pathlib import Path
import numpy as np, pandas as pd, patsy
import pymc as pm, pytensor.tensor as pt, arviz as az
sys.stdout.reconfigure(encoding="utf-8"); warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]; R3 = ROOT / "rq1_v2/work/round3"; a = pd.read_csv(ROOT / "rq1_v2/work/analytic_v2.csv"); lines = []
def P(*x):
    s = " ".join(str(v) for v in x); lines.append(s); print(s, flush=True)
units = a.unit.astype("category").cat.categories.tolist(); ui = a.unit.astype("category").cat.codes.values
surveys = a.survey.astype("category").cat.categories.tolist(); si = a.survey.astype("category").cat.codes.values
dists = a.district.astype("category").cat.categories.tolist(); di_ = a.district.astype("category").cat.codes.values
ldm = a.ld.mean(); ld_c = (a.ld.values - ldm)
Bs = patsy.dmatrix("bs(ld, df=5, include_intercept=False) - 1", {"ld": a.ld.values}, return_type="dataframe"); design_info = Bs.design_info; B = Bs.values - Bs.values.mean(0)
newB = np.asarray(patsy.build_design_matrices([design_info], {"ld": np.log([105.0, 206.0])})[0]) - Bs.values.mean(0); dB = (newB[1] - newB[0]); dld = np.log(206.0) - np.log(105.0)
cov = a[["z_elev", "z_rain", "z_coast", "z_river"]].values; xy = a[["x_km", "y_km"]].values; xy_s = (xy - xy.mean(0)) / xy.std(0).mean(); y = a.logec.values
P(f"n={len(a)}, units={len(units)}, surveys={len(surveys)}, districts={len(dists)}, spline columns={B.shape[1]}")
with pm.Model() as model:
    a0 = pm.Normal("a0", 7.5, 2.0); unit = pm.ZeroSumNormal("unit", sigma=1.0, shape=len(units)); b = pm.Normal("b", 0, 0.5, shape=4); w = pm.Normal("w", 0, 1.0, shape=B.shape[1])
    sig_s = pm.HalfNormal("sigma_survey", 1.0); u_s = pm.Normal("u_survey", 0, 1, shape=len(surveys)) * sig_s
    sig_d = pm.HalfNormal("sigma_district", 0.7); u_d = pm.Normal("u_district", 0, 1, shape=len(dists)) * sig_d
    TAUS = float(sys.argv[4]); tau = pm.HalfNormal("tau_slope", TAUS); z_sl = pm.Normal("z_slope", 0, 1, shape=len(surveys)); slope = pm.Deterministic("slope_survey", z_sl * tau)
    ell = pm.Gamma("gp_range", 4, 4); eta = pm.HalfNormal("gp_sd", 0.7); cov_fn = eta ** 2 * pm.gp.cov.Matern32(2, ls=ell); gp = pm.gp.HSGP(m=[12, 12], c=1.5, cov_func=cov_fn); f_sp = gp.prior("f_sp", X=xy_s)
    mu = a0 + unit[ui] + pt.dot(cov, b) + pt.dot(B, w) + u_s[si] + u_d[di_] + slope[si] * ld_c + f_sp
    sigma = pm.HalfNormal("sigma", 1.0); nu = pm.Gamma("nu", 2, 0.1) + 1.0; pm.StudentT("y", nu=nu, mu=mu, sigma=sigma, observed=y)
    pm.Deterministic("log_ratio_pop", pt.dot(dB, w)); pm.Deterministic("ratio_pop", pt.exp(pt.dot(dB, w)))
    pm.Deterministic("ratio_survey", pt.exp(pt.dot(dB, w) + slope * dld))
    import time; CH = int(sys.argv[1]); DRAWS = int(sys.argv[2]); TUNE = int(sys.argv[3]); t0 = time.time()
    idata = pm.sample(draws=DRAWS, tune=TUNE, chains=1, cores=1, target_accept=0.97, random_seed=20261024 + CH, progressbar=False)     # one chain per process (Windows-safe)
    idata.to_netcdf(R3 / f"bayes_prior{TAUS:g}_chain{CH}.nc"); P(f"chain {CH}: {time.time() - t0:.0f} s, divergences {int(idata.sample_stats['diverging'].sum())}")
sys.exit(0)
