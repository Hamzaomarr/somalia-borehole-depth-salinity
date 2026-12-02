"""Editor round: summarise the Bayesian rerun with the original prior (tau scale 0.3) and target acceptance 0.97 (21d_bayes_prior_sensitivity.py with TAUS = 0.3)."""
import sys, warnings, json
from pathlib import Path
import numpy as np, pandas as pd, arviz as az
sys.stdout.reconfigure(encoding="utf-8"); warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]; R3 = ROOT / "rq1_v2/work/round3"; ER = ROOT / "rq1_v2/work/editor_round"; ER.mkdir(exist_ok=True)
chains = [az.from_netcdf(R3 / f"bayes_prior0.3_chain{c}.nc") for c in range(4)]
div = [int(c.sample_stats["diverging"].sum()) for c in chains]
idata = az.concat(chains, dim="chain"); idata.posterior = idata.posterior.assign_coords(chain=np.arange(4))
summ = az.summary(idata, var_names=["ratio_pop", "tau_slope", "sigma_survey", "sigma_district", "gp_sd", "gp_range", "sigma", "nu"], hdi_prob=0.95)
full = az.summary(idata, hdi_prob=0.95)
pop = idata.posterior["log_ratio_pop"].stack(s=("chain", "draw")).values.ravel(); tau = idata.posterior["tau_slope"].stack(s=("chain", "draw")).values.ravel()
dld = np.log(206.0) - np.log(105.0); new = np.exp(pop + np.random.default_rng(1).normal(0, 1, len(pop)) * tau * dld)
out = dict(divergences_by_chain=div, divergences_total=sum(div), draws=int(len(pop)), max_rhat=float(full.r_hat.max()), min_ess_bulk=float(full.ess_bulk.min()), min_ess_tail=float(full.ess_tail.min()),
           pop_ratio=float(np.exp(np.median(pop))), pop_lo=float(np.exp(np.percentile(pop, 2.5))), pop_hi=float(np.exp(np.percentile(pop, 97.5))),
           new_median=float(np.median(new)), new_lo=float(np.percentile(new, 2.5)), new_hi=float(np.percentile(new, 97.5)),
           tau_median=float(np.median(tau)), tau_lo=float(np.percentile(tau, 2.5)), tau_hi=float(np.percentile(tau, 97.5)))
json.dump(out, open(ER / "bayes_rerun_original_prior.json", "w"), indent=1); summ.to_csv(ER / "bayes_rerun_original_prior_key_summary.csv"); full.to_csv(ER / "bayes_rerun_original_prior_full_summary.csv"); print(json.dumps(out, indent=1))
