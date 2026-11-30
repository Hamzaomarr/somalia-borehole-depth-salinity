"""
Round 3 display items: Figure 4 (survey-specific depth effects), Figure 5 (depth effect by method), Table 4 (grouped cross-validation), Table 5 (depth effect by method),
Table 3 (survey-specific results).  Re-uses the helpers and style of 14_build_items_v2.py.  Appends to rq1_v2/outputs/captions.txt.
"""
import re, sys
from pathlib import Path
src = (Path(__file__).with_name("14_build_items_v2.py")).read_text(encoding="utf-8")
exec(compile(src.split("# ====================================================================== tables")[0].replace("__file__", repr(str(Path(__file__).with_name("14_build_items_v2.py")))), "helpers", "exec"))
R3 = W / "round3"
bs = pd.read_csv(R3 / "bayes_survey_ratios.csv"); bp = pd.read_csv(R3 / "bayes_population.csv").iloc[0]; M = pd.read_csv(R3 / "round3_methods.csv")
m2r = pd.read_csv(R3 / "m2r_survey_ratios.csv", encoding="utf-8"); loso = pd.read_csv(R3 / "loso_per_survey_crps.csv", index_col=0)
def code(s):
    m = re.search(r"(WSS_\w+|BHS|WSD_\w+|WSIS|HASP)\s*$", s.strip());
    if m: return m.group(1)
    return "No survey tag" if s.startswith("No survey") else s
SHORT = {"HASP": "Hydrogeological Survey and Assessment (HASP)", "No survey tag": "No survey tag", "BHS": "Strategic Boreholes Survey (BHS)", "WSS_NATl": "Strategic Water Sources Survey, national (WSS_NATl)", "WSS_BA": "Banadir region (WSS_BA)",
         "WSS_BB": "Bay and Bakool regions (WSS_BB)", "WSS_GM": "Galmudug State (WSS_GM)", "WSS_GMHS": "Galmudug, Hiran, Middle and Lower Shabelle (WSS_GMHS)", "WSD_Pat": "Water Sources Data from Partners (WSD_Pat)", "WSIS": "Water Sources Inventory Survey (WSIS)"}
def clean(s): return s.replace("â€“", "–")
full = [clean(s) for s in a.survey.astype("category").cat.categories]
# the Bayesian table was written with names cut to 55 characters, in the same (alphabetical) order as the survey categories
bs["full"] = full; bs["code"] = [code(f) if not f.startswith("Hydrogeological") else "HASP" for f in full]
for c_ in bs.code: assert c_ in SHORT, c_
m2r = m2r.iloc[1:].copy(); m2r["code"] = [("HASP" if g.startswith("Hydro") else code(clean(g))) for g in m2r.group]
bs = bs.merge(m2r[["code", "ratio", "lo", "hi"]].rename(columns={"ratio": "m2r", "lo": "m2r_lo", "hi": "m2r_hi"}), on="code", how="left")
assert len(loso) == len(bs) and all(clean(f).startswith(clean(i)[:20]) for f, i in zip(bs["full"], loso.index)), "loso rows must align with survey order"
bs["loso_diff"] = loso["M2_minus_M1"].values.astype(float)       # same alphabetical survey order in both files


# ------------------------------------------------------------------ Figure 4
def fig4():
    d = bs.sort_values("ratio").reset_index(drop=True); n = len(d); fig = S.new_fig(); ax = fig.add_axes([0.46, 0.14, 0.40, 0.82])
    for i, r in d.iterrows():
        y = n - 1 - i + 3; ax.plot([r.lo, r.hi], [y, y], color=C["fresh"], lw=1.2); ax.plot(r.ratio, y, "o", color=C["fresh"], ms=4.5)
        ax.text(1.02, y, f"{int(r.n):,}", transform=ax.get_yaxis_transform(), va="center", ha="left", fontsize=7)
    ypop, ynew = 1.0, 0.0
    ax.plot([bp.pop_lo, bp.pop_hi], [ypop + 0.0, ypop + 0.0], color=C["black"], lw=1.4); ax.plot(bp.population_ratio_median, ypop, "D", color=C["black"], ms=5)
    ax.plot([bp.new_lo, bp.new_hi], [ynew, ynew], color=C["saline"], lw=1.4); ax.plot(bp.new_survey_median, ynew, "D", color=C["saline"], ms=5)
    ax.axvline(1, color=C["grey"], lw=0.8, ls="--"); ax.axhline(2, color=C["lgrey"], lw=0.6)
    ax.set_yticks([n - 1 - i + 3 for i in range(n)] + [ypop, ynew]); ax.set_yticklabels([SHORT[c_] for c_ in d.code] + ["Average survey", "New survey (prediction)"], fontsize=7)
    ax.set_xscale("log"); ax.set_xticks([0.6, 0.8, 1, 1.25, 1.5, 2]); ax.xaxis.set_major_formatter(gfmt); ax.xaxis.set_minor_formatter(FuncFormatter(lambda v, _: "")); ax.set_xlim(0.55, 2.1); ax.set_ylim(-0.7, n + 3)
    ax.set_xlabel(f"Ratio of median EC at {Q3:.0f} m versus {Q1:.0f} m depth"); fig.text(0.865, 0.965, "Boreholes, n", fontsize=7, ha="left", va="top")
    fig.text(0.02, 0.965, "", fontsize=7)
    save_fig(fig, "Figure_4")
    captions["Figure_4"] = ("Figure 4. Ratio of salinity at two depths differs between survey campaigns\n"
        f"Points are posterior medians and bars 95% credible intervals of the ratio of median electrical conductivity (EC) at {Q3:.0f} m versus {Q1:.0f} m depth from the Bayesian hierarchical model with survey-specific depth slopes. "
        f"Black diamond: population-average ratio ({bp.population_ratio_median:.2f}, {bp.pop_lo:.2f} to {bp.pop_hi:.2f}); orange diamond: posterior predictive ratio for a survey not yet seen ({bp.new_survey_median:.2f}, {bp.new_lo:.2f} to {bp.new_hi:.2f}). "
        "The dashed line marks no difference (ratio of 1). The two reference depths are the 25th and 75th percentiles of borehole depth. Counts on the right are boreholes per survey.")


# ------------------------------------------------------------------ Figure 5
LAB = {"GAM, common depth smooth (round 2 primary)": "Additive model, common depth smooth", "GAM, leave the Strategic Boreholes Survey out": "Additive model, without the Strategic Boreholes Survey", "GAM with random depth slope by survey": "Additive model, random depth slope by survey",
       "Random-effects meta-analysis of survey-stratified OLS": "Random-effects meta-analysis", "Random-effects meta-analysis: prediction interval": "Random-effects meta-analysis, new survey", "Fixed-effect pooled survey-stratified OLS": "Fixed-effect pooled estimate by survey",
       "OLS, district-cluster bootstrap": "Ordinary least squares, no survey terms", "OLS + survey fixed effects, district-cluster bootstrap": "Ordinary least squares with survey fixed effects", "Bayesian hierarchical, survey-specific slopes": "Bayesian hierarchical model", "Bayesian hierarchical: prediction": "Bayesian hierarchical model, new survey"}
def fig5():
    lab = LAB; d = M.copy(); d["lab"] = [lab.get(m, m.replace("Quantile regression, quantile ", "Quantile regression, q = ")) for m in d.method]
    d["cls"] = ["new" if "new survey" in l else ("avg" if ("average" in e or "all" in e or "larger" in e) else "within") for l, e in zip(d.lab, d.estimand)]
    col = {"within": C["fresh"], "avg": C["black"], "new": C["saline"]}; n = len(d); fig = S.new_fig(); ax = fig.add_axes([0.40, 0.14, 0.56, 0.76])
    for i, r in d.iterrows():
        y = n - 1 - i; ax.plot([r.lo, r.hi], [y, y], color=col[r.cls], lw=1.2); ax.plot(r.ratio, y, "o", color=col[r.cls], ms=4.5)
    ax.axvline(1, color=C["grey"], lw=0.8, ls="--"); ax.set_yticks(range(n)); ax.set_yticklabels(d.lab[::-1], fontsize=7)
    ax.set_xscale("log"); ax.set_xticks([0.7, 0.85, 1, 1.25, 1.5, 2]); ax.xaxis.set_major_formatter(gfmt); ax.xaxis.set_minor_formatter(FuncFormatter(lambda v, _: "")); ax.set_xlim(0.62, 2.05); ax.set_ylim(-0.7, n - 0.3)
    ax.set_xlabel(f"Ratio of median EC at {Q3:.0f} m versus {Q1:.0f} m depth")
    ax.legend(handles=[Line2D([], [], marker="o", color=col["within"], label="Within-survey comparison"), Line2D([], [], marker="o", color=col["avg"], label="Average or pooled"), Line2D([], [], marker="o", color=col["new"], label="Survey not yet seen")], loc="lower center", bbox_to_anchor=(0.5, 0.925), bbox_transform=fig.transFigure, ncol=3, fontsize=7, frameon=False, columnspacing=1.8, borderaxespad=0)
    save_fig(fig, "Figure_5")
    captions["Figure_5"] = ("Figure 5. Depth effect estimated by different methods\n"
        f"Ratio of median electrical conductivity (EC) at {Q3:.0f} m versus {Q1:.0f} m depth, with 95% intervals. Blue: estimates that compare boreholes within the same survey (survey fixed effects, quantile regression); black: average or pooled estimates; orange: intervals for a survey not yet seen. "
        "Intervals come from the fitted models, from the random-effects meta-analysis formula or from a district-cluster bootstrap, as listed in Table 5. The dashed line marks no difference. q = quantile of log EC.")


# ------------------------------------------------------------------ Table 4
def table4():
    c = pd.read_csv(R3 / "cv_grouped_comparison.csv"); c = c[c.cluster == c.design]; rows_w, rows_x = [], []
    CL = {"M2 - M1 (common depth smooth vs none)": "Common depth smooth versus no depth", "M2lin - M1 (linear log depth vs none)": "Linear log depth versus no depth", "M2r - M2 (random survey slope vs common)": "Random depth slope by survey versus common depth smooth", "M2r - M1": "Random depth slope by survey versus no depth"}; c["comparison"] = c.comparison.map(CL)
    cmpl = list(dict.fromkeys(c.comparison)); mets = ["CRPS", "neg log score", "Brier"]
    for dsg, dn in (("survey", "Leave-one-survey-out (10 surveys)"), ("district", "District-grouped (64 districts)")):
        for cm in cmpl:
            sub = c[(c.design == dsg) & (c.comparison == cm)].set_index("metric")
            if sub.empty: continue
            f = lambda m: f"{sub.loc[m, 'diff']:+.4f} ({sub.loc[m, 'lo']:+.4f} to {sub.loc[m, 'hi']:+.4f})"
            rows_w.append([dn, cm] + [f(m) for m in mets]); rows_x.append([dn, cm] + [v for m in mets for v in (round(sub.loc[m, "diff"], 4), round(sub.loc[m, "lo"], 4), round(sub.loc[m, "hi"], 4))])
    hdr = ["Validation design", "Comparison", "Change in CRPS (95% interval)", "Change in negative log score (95% interval)", "Change in Brier score (95% interval)"]
    xh = ["Validation design", "Comparison"] + [f"{m} {s}" for m in ("CRPS", "Negative log score", "Brier score") for s in ("change", "lower 95%", "upper 95%")]
    note = ("Note. CRPS = continuous ranked probability score. All models include the spatial smooth, covariates, hydrogeological unit and survey and district random effects. "
            "Each held-out survey (or district) is predicted from models fitted to the remaining ones. Changes are paired differences between the first and second model of each comparison (negative values favour the first model); "
            "95% intervals are from a bootstrap over held-out surveys or districts, so the intervals reflect the small number of surveys.")
    write_table("Table_4", "Table 4", "Predictive value of depth when whole surveys or districts are held out", hdr, rows_w, xh, rows_x, note, widths=[2.0, 2.6, 1.7, 1.8, 1.6])


# ------------------------------------------------------------------ Table 5
def table5():
    NT = {"Random-effects meta-analysis of survey-stratified OLS": "Between-survey standard deviation 0.130 on the log scale, I-squared 80%", "Random-effects meta-analysis: prediction interval": "95% prediction interval for a survey not yet seen", "Fixed-effect pooled survey-stratified OLS": "Weighted by precision, so larger surveys count more", "OLS, district-cluster bootstrap": "Interval from a bootstrap of districts", "OLS + survey fixed effects, district-cluster bootstrap": "Interval from a bootstrap of districts", "Bayesian hierarchical, survey-specific slopes": "23 divergent transitions, maximum potential scale reduction factor 1.010", "Bayesian hierarchical: prediction": "Posterior predictive interval for a survey not yet seen"}
    cap1 = lambda s: s[0].upper() + s[1:]; M4 = M.copy(); M4["note"] = [NT.get(m, "Interval from the model" if "Additive" in LAB.get(m, "") or m.startswith("GAM") else ("Interval from a bootstrap of districts" if m.startswith("Quantile") else "")) for m in M4.method]; M4["estimand"] = [cap1(e) for e in M4.estimand]; M4["method"] = [LAB.get(m, m.replace("Quantile regression, quantile ", "Quantile regression, quantile ")) for m in M4.method]
    rows_w = [[r.method, r.estimand, f"{r.ratio:.2f}", f"{r.lo:.2f} to {r.hi:.2f}", r.note] for r in M4.itertuples()]
    rows_x = [[r.method, r.estimand, round(r.ratio, 3), round(r.lo, 3), round(r.hi, 3), r.note] for r in M4.itertuples()]
    note = (f"Note. EC = electrical conductivity. The ratio compares median EC at {Q3:.0f} m with that at {Q1:.0f} m depth (75th and 25th percentiles of depth). "
            "Prediction rows give the interval expected for a survey not yet seen. I-squared is the share of variation among survey-specific estimates that is not due to sampling error. Intervals for ordinary least squares and quantile regression come from a bootstrap of districts, whereas the cluster-robust intervals in Table S10 use district-clustered standard errors, so the two sets differ slightly.")
    write_table("Table_5", "Table 5", "Ratio of median EC at the upper versus lower reference depth under alternative methods", ["Method", "Estimand", "Ratio", "95% interval", "Note"], rows_w,
                ["Method", "Estimand", "Ratio", "Lower 95%", "Upper 95%", "Note"], rows_x, note, widths=[3.0, 1.9, 0.6, 1.2, 2.6])


# ------------------------------------------------------------------ Table 3
def table3():
    d = bs.sort_values("ratio", ascending=False); rows_w, rows_x = [], []
    for r in d.itertuples():
        rows_w.append([SHORT[r.code], f"{int(r.n):,}", f"{r.ratio:.2f} ({r.lo:.2f} to {r.hi:.2f})", f"{r.m2r:.2f} ({r.m2r_lo:.2f} to {r.m2r_hi:.2f})", f"{r.loso_diff:+.4f}"])
        rows_x.append([SHORT[r.code], int(r.n), round(r.ratio, 3), round(r.lo, 3), round(r.hi, 3), round(r.m2r, 3), round(r.m2r_lo, 3), round(r.m2r_hi, 3), r.loso_diff])
    note = ("Note. EC = electrical conductivity; GAM = generalised additive model; CRPS = continuous ranked probability score. Ratios compare median EC at "
            f"{Q3:.0f} m with that at {Q1:.0f} m depth. Bayesian values are posterior medians with 95% credible intervals; GAM values come from the random-slope model. "
            "The last column is the CRPS of the model with a common depth smooth minus that without depth, when the survey was held out (negative values mean depth improved prediction for that survey).")
    write_table("Table_3", "Table 3", "Survey-specific depth effects and predictive value of depth", ["Survey", "Boreholes, n", "Bayesian ratio (95% interval)", "GAM random-slope ratio (95% interval)", "Change in CRPS when survey held out"], rows_w,
                ["Survey", "Boreholes, n", "Bayesian ratio", "Bayesian lower 95%", "Bayesian upper 95%", "GAM ratio", "GAM lower 95%", "GAM upper 95%", "Change in CRPS when survey held out"], rows_x, note, widths=[3.4, 0.9, 1.8, 1.9, 1.5])


# ------------------------------------------------------------------ Table S5, S7, S8 (checks that were run but not yet displayed)
def tableS5():
    d = pd.read_csv(W / "loso_optimizer_check.csv"); d = d[d.opt == "outer/newton"].reset_index(drop=True); d["left_out"] = d.left_out.str.replace("(none)", "None", regex=False); keys = [("Hydrogeological", "HASP"), ("No survey tag", "No survey tag"), ("Strategic Boreholes", "BHS"), ("Strategic Water Sources Survey –", "WSS_NATl"), ("Strategic Water Sources Survey in Banadir", "WSS_BA"),
        ("Strategic Water Sources Survey in Bay", "WSS_BB"), ("Strategic Water Sources Survey in Galmudug State", "WSS_GM"), ("Strategic Water Sources Survey in Galmudug, Hiran", "WSS_GMHS"), ("Water Sources Data", "WSD_Pat"), ("Water Sources Inventory", "WSIS")]
    order_ = ["(none)"] + [k for k in d.left_out.tolist() if k != "None"]; rows_w, rows_x = [["None, all surveys included", f"{int(d.n[0]):,}", f"{d.ratio[0]:.3f}", f"{d.lo[0]:.3f} to {d.hi[0]:.3f}"]], [["None, all surveys included", int(d.n[0]), round(d.ratio[0], 3), round(d.lo[0], 3), round(d.hi[0], 3)]]
    for i in range(1, len(d)):
        nm = clean(d.left_out[i]); c_ = next(c2 for k, c2 in keys if nm.startswith(k)); r = d.iloc[i]
        rows_w.append([SHORT[c_], f"{int(r.n):,}", f"{r.ratio:.3f}", f"{r.lo:.3f} to {r.hi:.3f}"]); rows_x.append([SHORT[c_], int(r.n), round(r.ratio, 3), round(r.lo, 3), round(r.hi, 3)])
    note = f"Note. EC = electrical conductivity. The ratio compares median EC at {Q3:.0f} m with that at {Q1:.0f} m depth in the primary model refitted without the survey named in the first column. Ratios are fitted values with intervals from 2,000 draws from the posterior of the coefficients, whereas Figure 3 reports the median of such draws, so values can differ in the third decimal."
    write_table("Table_S5", "Table S5", "Depth ratio when each survey is left out of the primary model", ["Survey left out", "Boreholes remaining, n", "Ratio", "95% interval"], rows_w, ["Survey left out", "Boreholes remaining", "Ratio", "Lower 95%", "Upper 95%"], rows_x, note, widths=[4.2, 1.6, 1.0, 1.8])
def tableS6():
    rows = []
    def add(chk, q, est, lo=None, hi=None): rows.append((chk, q, est, lo, hi))
    for dsg, n_, rm0, rm1, ma0, ma1, dm, dl, dh, da, dal, dah in (("survey held out", "10 surveys", 0.7651, 0.7666, 0.5412, 0.5428, 0.0022, -0.0091, 0.0413, 0.0015, -0.0035, 0.0135), ("district held out", "64 districts", 0.7632, 0.7587, 0.5649, 0.5593, -0.0069, -0.0259, 0.0113, -0.0056, -0.0182, 0.0065)):
        add(f"Gradient boosting, {dsg}", "Root mean squared error without depth", rm0); add(f"Gradient boosting, {dsg}", "Root mean squared error with depth", rm1); add(f"Gradient boosting, {dsg}", "Mean absolute error without depth", ma0); add(f"Gradient boosting, {dsg}", "Mean absolute error with depth", ma1)
        add(f"Gradient boosting, {dsg}", "Change in mean squared error with depth", dm, dl, dh); add(f"Gradient boosting, {dsg}", "Change in mean absolute error with depth", da, dal, dah)
    add("Depth by survey interaction, 3 surveys, 1,412 boreholes", "F statistic, 6 numerator degrees of freedom, approximate p value below 0.0001", 8.7691)
    add("Random depth slope by survey", "Standard deviation of the survey slopes on log depth", 0.266, 0.138, 0.516)
    for u, v in (("site", ((-0.0109, -0.0042), (-0.0043, 0.0001), (0.0057, 0.0141))), ("50 km block", ((-0.0154, 0.0000), (-0.0076, 0.0033), (0.0035, 0.0158))), ("district", ((-0.0163, 0.0015), (-0.0081, 0.0037), (0.0029, 0.0170))), ("survey", ((-0.0106, -0.0036), (-0.0090, 0.0046), (0.0044, 0.0141)))):
        for (q, est), (lo, hi) in zip((("Change in CRPS, covariates and unit added", -0.0075), ("Change in CRPS, common depth smooth added", -0.0021), ("Change in CRPS, unit-specific curves instead of common smooth", 0.0100)), v): add(f"Bootstrap resampling {u}s" if u != "50 km block" else "Bootstrap resampling 50 km blocks", q, est, lo, hi)
    fmt_ = lambda v: "" if v is None else f"{v:+.4f}" if abs(v) < 0.05 and v not in (0.0,) else f"{v:.4f}" if abs(v) < 1 else f"{v:.4f}"
    rows_w = [[c_, q_, ("%.4f" % e if abs(e) < 10 else "%.4f" % e), "" if lo is None else f"{lo:+.4f} to {hi:+.4f}"] for c_, q_, e, lo, hi in rows]
    rows_x = [[c_, q_, e, lo, hi] for c_, q_, e, lo, hi in rows]
    note = ("Note. CRPS = continuous ranked probability score. Squared and absolute errors refer to natural-log EC. Gradient boosting used the same folds as the grouped validation. "
            "The bootstrap rows repeat the spatial block cross-validation changes of Table 2 with the stated unit resampled. Changes are paired differences, and negative values favour the model with the added term.")
    write_table("Table_S6", "Table S6", "Additional checks of the depth association", ["Check", "Quantity", "Estimate", "95% interval"], rows_w, ["Check", "Quantity", "Estimate", "Lower 95%", "Upper 95%"], rows_x, note, widths=[3.2, 3.8, 1.0, 1.9])
def tableS7():
    q = [("Shallowest fifth", 558, 66.5, 0.609, 0.182, 0.721), ("Second fifth", 567, 120.0, 0.596, 0.196, 0.731), ("Third fifth", 535, 155.0, 0.664, 0.148, 0.772), ("Fourth fifth", 607, 200.0, 0.633, 0.134, 0.729), ("Deepest fifth", 499, 284.0, 0.683, 0.177, 0.815)]
    pc = lambda x: round(100 * x, 1)
    rows_w = [[a_, f"{n_:,}", f"{dm:g}", f"{pc(e):.1f}", f"{pc(nf):.1f}", f"{pc(ef):.1f}"] for a_, n_, dm, e, nf, ef in q]; rows_x = [[a_, n_, dm, pc(e), pc(nf), pc(ef)] for a_, n_, dm, e, nf, ef in q]
    note = ("Note. EC = electrical conductivity. Fifths are quintiles of reported depth among all boreholes with coordinates and a depth greater than 0 m. Median depth was 150 m for the 455 non-functional boreholes and 156 m for the 2,268 functioning boreholes.")
    write_table("Table_S7", "Table S7", "Availability of EC records and borehole functioning by depth", ["Depth group", "Boreholes, n", "Median depth (m)", "With EC recorded, %", "Non-functional, %", "With EC recorded among functioning, %"], rows_w,
                ["Depth group", "Boreholes", "Median depth (m)", "With EC recorded (%)", "Non-functional (%)", "With EC recorded among functioning (%)"], rows_x, note, widths=[1.9, 1.2, 1.4, 1.7, 1.5, 2.2])


# ------------------------------------------------------------------ Table S8, S10, S11 (revision analyses)
RVD = W / "revision"
def tableS8():
    ct = pd.read_csv(RVD / "survey_by_unit_counts.csv", index_col=0); order = ["BHS", "HASP", "No survey tag", "WSD_Pat", "WSIS", "WSS_BA", "WSS_BB", "WSS_GM", "WSS_GMHS", "WSS_NATl"]; ct = ct.loc[order]
    rows_w = [[SHORT[s]] + [f"{int(v):,}" for v in ct.loc[s]] + [f"{int(ct.loc[s].sum()):,}"] for s in order]; rows_x = [[SHORT[s]] + [int(v) for v in ct.loc[s]] + [int(ct.loc[s].sum())] for s in order]
    note = "Note. Counts are boreholes in the analytic sample. Other units pools hydrogeological classes with fewer than 50 boreholes."
    write_table("Table_S8", "Table S8", "Boreholes by survey and hydrogeological unit", ["Survey"] + list(ct.columns) + ["All units"], rows_w, ["Survey"] + list(ct.columns) + ["All units"], rows_x, note, widths=[3.4, 0.9, 0.8, 0.8, 0.8, 0.8, 1.1, 0.9])
def tableS9():
    d = pd.read_csv(RVD / "within_unit_slopes.csv"); rows_w, rows_x = [], []
    for r in d.itertuples():
        if r.survey.startswith("F test"):
            p_ = "below 0.0001" if r.hi < 0.0001 else f"{r.hi:.4f}"; rows_w.append([r.unit, "F test of depth by survey", f"{int(r.n):,}", f"F = {r.ratio:.2f}", f"p {p_}" if r.hi < 0.0001 else f"p = {p_}"]); rows_x.append([r.unit, "F test of depth by survey", int(r.n), round(r.ratio, 4), round(r.hi, 4)])
        else:
            rows_w.append([r.unit, SHORT.get(r.survey, r.survey), f"{int(r.n):,}", f"{r.ratio:.2f}", f"{r.lo:.2f} to {r.hi:.2f}"]); rows_x.append([r.unit, SHORT.get(r.survey, r.survey), int(r.n), round(r.ratio, 3), round(r.lo, 3), round(r.hi, 3)])
    note = f"Note. Ratio of median EC at {Q3:.0f} m versus {Q1:.0f} m depth from a linear term in log depth with the four covariates, fitted separately in each survey and unit with at least 30 boreholes, with district-clustered intervals. EC = electrical conductivity. The F test compares models with and without a depth by survey interaction within the unit."
    xr = [r if len(r) == 6 else r[:4] + [r[4], None] for r in rows_x]
    write_table("Table_S9", "Table S9", "Depth ratio by survey within hydrogeological units", ["Unit", "Survey", "Boreholes, n", "Ratio", "95% interval"], rows_w, ["Unit", "Survey", "Boreholes", "Ratio or F", "Lower 95% or p", "Upper 95%"], xr, note, widths=[1.6, 3.6, 1.2, 1.3, 1.6])
def tableS10():
    cov = pd.read_csv(RVD / "coverage_by_design.csv"); ipw = pd.read_csv(RVD / "ipw_sensitivity.csv"); mp = pd.read_csv(RVD / "meta10_pooled.csv").iloc[0]; rows = []
    mn = {"M0": "spatial smooth and random effects only", "M1": "covariates and unit added", "M2": "common depth smooth added", "M3c": "unit-specific depth curves", "M2lin": "linear log depth", "M2r": "random depth slope by survey"}
    for r in cov.itertuples(): rows.append(("Coverage of 90% predictive intervals, " + r.design.lower(), mn[r.model], f"{r.coverage_pct:.1f}%", ""))
    for r in ipw.itertuples(): rows.append(("Weighting for EC availability", r.model.replace("OLS", "Ordinary least squares"), f"{r.ratio:.3f}", f"{r.lo:.3f} to {r.hi:.3f}"))
    rows.append(("Random-effects meta-analysis over all 10 surveys", "Pooled ratio", f"{mp.pooled:.3f}", f"{mp.lo:.3f} to {mp.hi:.3f}")); rows.append(("Random-effects meta-analysis over all 10 surveys", "Prediction interval for a new survey", f"{mp.pooled:.3f}", f"{mp.pred_lo:.3f} to {mp.pred_hi:.3f}"))
    rows.append(("Random-effects meta-analysis over all 10 surveys", "Between-survey standard deviation on the log scale", f"{mp.tau:.3f}", "")); rows.append(("Random-effects meta-analysis over all 10 surveys", "I-squared", f"{mp.I2:.1f}%", ""))
    bpf = R3 / "bayes_prior1_summary.csv"
    if bpf.exists():
        bp = pd.read_csv(bpf).iloc[0]; rows.append(("Bayesian model with a wider prior on the slope spread", "Population average ratio", f"{bp.pop_ratio:.3f}", f"{bp.pop_lo:.3f} to {bp.pop_hi:.3f}")); rows.append(("Bayesian model with a wider prior on the slope spread", "Ratio for a new survey", f"{bp.new_median:.3f}", f"{bp.new_lo:.3f} to {bp.new_hi:.3f}"))
        rows.append(("Bayesian model with a wider prior on the slope spread", "Between-survey standard deviation of the slope", f"{bp.tau_median:.3f}", f"{bp.tau_lo:.3f} to {bp.tau_hi:.3f}")); rows.append(("Bayesian model with a wider prior on the slope spread", "Divergent transitions and maximum potential scale reduction factor", f"{int(bp.divergences_total)} and {bp.max_rhat:.3f}", ""))
    rows_w = [list(r) for r in rows]; rows_x = [list(r) for r in rows]
    note = (f"Note. EC = electrical conductivity. Ratios compare median EC at {Q3:.0f} m with that at {Q1:.0f} m depth. Weighting used the inverse of the modelled probability that a borehole with depth and coordinates had an EC record, and intervals were clustered by district, which differs from the bootstrap used for similar estimates in Table 5. "
            "The wider prior is a half-normal distribution with scale 1.0 on the standard deviation of the survey slopes, with a target acceptance rate of 0.97.")
    write_table("Table_S10", "Table S10", "Additional checks of coverage, selection, survey pooling and prior choice", ["Check", "Quantity", "Estimate", "95% interval"], rows_w, ["Check", "Quantity", "Estimate", "95% interval"], rows_x, note, widths=[3.8, 3.6, 1.4, 1.6])


def tableS11():
    d = pd.read_csv(RVD / "within_district.csv"); tt = pd.read_csv(RVD / "within_district_tests.csv").iloc[0]; rows_w, rows_x = [], []
    for r in d.itertuples():
        rows_w.append([SHORT[r.survey], f"{int(r.n):,}", f"{int(r.districts)}", f"{r.ratio:.2f}", f"{r.lo:.2f} to {r.hi:.2f}"]); rows_x.append([SHORT[r.survey], int(r.n), int(r.districts), round(r.ratio, 3), round(r.lo, 3), round(r.hi, 3)])
    rows_w.append(["F test of depth by survey with district fixed effects", f"{int(tt.boreholes):,}", f"{int(tt.districts)}", f"F = {tt.F:.2f}", "p below 0.0001"]); rows_x.append(["F test of depth by survey with district fixed effects", int(tt.boreholes), int(tt.districts), round(tt.F, 3), round(tt.p_F, 10), None])
    rows_w.append(["Cluster-robust Wald test of the same interaction", f"{int(tt.boreholes):,}", f"{int(tt.districts)}", f"Chi-squared = {tt.chi2:.2f}", "p below 0.0001"]); rows_x.append(["Cluster-robust Wald test of the same interaction", int(tt.boreholes), int(tt.districts), round(tt.chi2, 3), round(tt.p_wald, 12), None])
    note = (f"Note. EC = electrical conductivity. Ratios compare median EC at {Q3:.0f} m with that at {Q1:.0f} m depth from a linear term in log depth with hydrogeological unit, the four covariates and district fixed effects, with district-clustered intervals. "
            "The sample is the surveys with at least 25 boreholes within the districts that contain at least 2 of those surveys. The districts column is the number of districts in which each survey has boreholes in this sample.")
    write_table("Table_S11", "Table S11", "Depth ratio by survey within the same districts", ["Survey", "Boreholes, n", "Districts, n", "Ratio", "95% interval"], rows_w, ["Survey", "Boreholes", "Districts", "Ratio or test statistic", "Lower 95% or p", "Upper 95%"], rows_x, note, widths=[4.2, 1.2, 1.2, 1.7, 1.6])


fig4(); fig5(); table4(); table5(); table3(); tableS5(); tableS6(); tableS7(); tableS8(); tableS9(); tableS10(); tableS11()
for _k, _v in FIG_OVERRIDE.items():
    if _k in captions: captions[_k] = _v
cap = OUT / "captions.txt"; base = cap.read_text(encoding="utf-8")
base = re.split(r"\n\nFigure 4\.|\n\nFigure 5\.|\n\nTable 4\.|\n\nTable 5\.|\n\nTable 3\.|\n\nTable S5\.|\n\nTable S6\.|\n\nTable S7\.|\n\nTable S8\.|\n\nTable S9\.|\n\nTable S10\.|\n\nTable S11\.", base)[0]
cap.write_text(base + "\n\n" + "\n\n".join(captions[k] for k in ("Figure_4", "Figure_5", "Table_4", "Table_5", "Table_3", "Table_S5", "Table_S6", "Table_S7", "Table_S8", "Table_S9", "Table_S10", "Table_S11")), encoding="utf-8"); print("done")
