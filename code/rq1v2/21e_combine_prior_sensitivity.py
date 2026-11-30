"""Combine the prior-sensitivity chains (slope SD prior HalfNormal(1.0), target acceptance 0.97) and write bayes_prior1_summary.csv."""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd, arviz as az
sys.stdout.reconfigure(encoding="utf-8"); warnings.filterwarnings("ignore")
R3 = Path(__file__).resolve().parents[2] / "rq1_v2/work/round3"
chains = [az.from_netcdf(R3 / f"bayes_prior1_chain{c}.nc") for c in range(4) if (R3 / f"bayes_prior1_chain{c}.nc").exists()]
idata = az.concat(chains, dim="chain"); idata.posterior = idata.posterior.assign_coords(chain=np.arange(idata.posterior.sizes["chain"]))
div = [int(c.sample_stats["diverging"].sum()) for c in chains]; summ = az.summary(idata, var_names=["ratio_pop", "tau_slope", "sigma_survey", "nu"], hdi_prob=0.95)
pop = idata.posterior["log_ratio_pop"].stack(s=("chain", "draw")).values.ravel(); tau = idata.posterior["tau_slope"].stack(s=("chain", "draw")).values.ravel()
dld = np.log(206.0) - np.log(105.0); new = np.exp(pop + np.random.default_rng(1).normal(0, 1, len(pop)) * tau * dld); q = lambda x, p: float(np.percentile(x, p))
out = dict(chains=len(chains), divergences_total=sum(div), divergences_by_chain=str(div), max_rhat=float(summ.r_hat.max()), min_ess_bulk=float(summ.ess_bulk.min()),
           pop_ratio=float(np.exp(np.median(pop))), pop_lo=float(np.exp(q(pop, 2.5))), pop_hi=float(np.exp(q(pop, 97.5))), new_median=float(np.median(new)), new_lo=q(new, 2.5), new_hi=q(new, 97.5),
           tau_median=float(np.median(tau)), tau_lo=q(tau, 2.5), tau_hi=q(tau, 97.5))
pd.DataFrame([out]).to_csv(R3 / "bayes_prior1_summary.csv", index=False); print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in out.items()})
