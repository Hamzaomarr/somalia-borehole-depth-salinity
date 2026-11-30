"""Combine the four single-chain PyMC runs (bayes_chain0..3.nc) and summarise the survey-specific depth slopes and the ratio of median EC at 206 m versus 105 m."""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr, arviz as az
sys.stdout.reconfigure(encoding="utf-8"); warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]; R3 = ROOT / "rq1_v2/work/round3"; a = pd.read_csv(ROOT / "rq1_v2/work/analytic_v2.csv"); lines = []
def P(*x):
    s = " ".join(str(v) for v in x); lines.append(s); print(s)
chains = [az.from_netcdf(R3 / f"bayes_chain{c}.nc") for c in range(4) if (R3 / f"bayes_chain{c}.nc").exists()]
idata = az.concat(chains, dim="chain"); idata.posterior = idata.posterior.assign_coords(chain=np.arange(idata.posterior.sizes["chain"])); P("chains combined:", idata.posterior.sizes["chain"], "draws per chain:", idata.posterior.sizes["draw"])
dsum = float(idata.sample_stats["diverging"].sum()); P("divergent transitions:", int(dsum))
summ = az.summary(idata, var_names=["ratio_pop", "tau_slope", "sigma_survey", "sigma_district", "gp_sd", "gp_range", "sigma", "nu"], hdi_prob=0.95); P(summ.round(3).to_string())
rh = float(summ.r_hat.max()); P(f"max r_hat {rh:.3f}; min bulk ESS {summ.ess_bulk.min():.0f}")
surveys = a.survey.astype("category").cat.categories.tolist(); si = a.survey.astype("category").cat.codes.values
rs = idata.posterior["ratio_survey"].stack(s=("chain", "draw")).values
tab = pd.DataFrame({"survey": [s[:55] for s in surveys], "n": [int((si == i).sum()) for i in range(len(surveys))], "ratio": np.median(rs, axis=1), "lo": np.percentile(rs, 2.5, axis=1), "hi": np.percentile(rs, 97.5, axis=1)})
P("\nsurvey-specific ratio (206 m vs 105 m), posterior median and 95% credible interval:\n" + tab.round(3).to_string(index=False))
pop = idata.posterior["log_ratio_pop"].stack(s=("chain", "draw")).values.ravel(); tau = idata.posterior["tau_slope"].stack(s=("chain", "draw")).values.ravel()
dld = np.log(206.0) - np.log(105.0); new = np.exp(pop + np.random.default_rng(1).normal(0, 1, len(pop)) * tau * dld)
P(f"\npopulation-average ratio {np.exp(np.median(pop)):.3f} [{np.exp(np.percentile(pop, 2.5)):.3f}, {np.exp(np.percentile(pop, 97.5)):.3f}]; P(ratio > 1) = {(pop > 0).mean():.3f}")
P(f"ratio for a NEW survey: median {np.median(new):.3f}, 95% interval [{np.percentile(new, 2.5):.3f}, {np.percentile(new, 97.5):.3f}]; P(new-survey ratio > 1) = {(new > 1).mean():.3f}")
P(f"between-survey SD of the depth slope (tau): median {np.median(tau):.3f}, 95% interval [{np.percentile(tau, 2.5):.3f}, {np.percentile(tau, 97.5):.3f}]")
summ.to_csv(R3 / "bayes_summary.csv"); tab.to_csv(R3 / "bayes_survey_ratios.csv", index=False)
pd.DataFrame({"population_ratio_median": [np.exp(np.median(pop))], "pop_lo": [np.exp(np.percentile(pop, 2.5))], "pop_hi": [np.exp(np.percentile(pop, 97.5))], "new_survey_median": [np.median(new)], "new_lo": [np.percentile(new, 2.5)], "new_hi": [np.percentile(new, 97.5)], "divergences": [int(dsum)], "max_rhat": [rh],
              "tau_median": [np.median(tau)], "tau_lo": [np.percentile(tau, 2.5)], "tau_hi": [np.percentile(tau, 97.5)]}).to_csv(R3 / "bayes_population.csv", index=False)
(R3 / "bayes_report.txt").write_text("\n".join(lines), encoding="utf-8")
