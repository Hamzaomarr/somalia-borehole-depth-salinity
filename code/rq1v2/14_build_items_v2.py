"""
RQ1 re-analysis (v2), step 4: build the display items from the v2 analysis outputs.
Main: Figure 1-3, Table 1-2.  Supplementary: Figure S1-S4, Table S1-S4.  Style is defined once in code/rq1/style.py.
Outputs: rq1_v2/outputs/{figures/pdf, figures/png, tables/excel, tables/word, captions.txt}
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd, geopandas as gpd
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import FuncFormatter
from docx import Document
from docx.shared import Pt, Inches
from docx.enum.section import WD_ORIENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
from openpyxl import Workbook
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "code/rq1"))
import style as S
from style import C

W = ROOT / "rq1_v2/work"; OLDW = ROOT / "rq1_work"; OUT = ROOT / "rq1_v2/outputs"
for p in ("figures/pdf", "figures/png", "tables/excel", "tables/word"): (OUT / p).mkdir(parents=True, exist_ok=True)
S.apply()
des = json.load(open(W / "design.json")); fam = json.load(open(W / "m2_family.json")); aoa_s = json.load(open(W / "aoa_summary_v2.json")); cal = json.load(open(W / "calibration_summary.json"))
fm = json.load(open(OLDW / "fold_method.json")); flow = json.load(open(OLDW / "flow.json")); a = pd.read_csv(W / "analytic_v2.csv"); units = des["units"]
NE = ROOT / "RQ1_data_package_v2/layers/boundaries_NaturalEarth_Somalia_and_neighbours.geojson"
som = gpd.read_file(NE); som = som[som["NAME"].isin(["Somalia", "Somaliland"])]; som_u = gpd.GeoSeries([som.geometry.union_all()], crs=4326)
hg = gpd.read_file(ROOT / "RQ1_data_package_v2/layers/hydrogeology_BGS_Africa_Groundwater_Atlas_Somalia/Somalia_HG.shp")
import importlib.util as _iu; _sp = _iu.spec_from_file_location("capov", str(Path(__file__).with_name("41_caption_overrides.py"))); _cm = _iu.module_from_spec(_sp); _sp.loader.exec_module(_cm); NOTE_OVERRIDE, FIG_OVERRIDE = _cm.NOTE_OVERRIDE, _cm.FIG_OVERRIDE
captions = {}; fmt0 = lambda v: f"{v:,.0f}"; thou = FuncFormatter(lambda v, _: f"{v:,.0f}"); gfmt = FuncFormatter(lambda v, _: f"{v:g}")
Q1, Q3 = des["ref_depth_q1"], des["ref_depth_q3"]


def save_fig(fig, name):
    fig.savefig(OUT / "figures/pdf" / f"{name}.pdf"); fig.savefig(OUT / "figures/png" / f"{name}.png", dpi=300); plt.close(fig)
def outline(ax, lw=S.LW_OUTLINE): som_u.boundary.plot(ax=ax, color=C["black"], linewidth=lw)
def map_axes(ax, lonlab=True, latlab=True):
    ax.set_xlim(40.8, 51.6); ax.set_ylim(-1.8, 12.2); ax.set_aspect(1 / np.cos(np.deg2rad(5))); ax.grid(False); ax.spines["left"].set_visible(True); ax.spines["bottom"].set_visible(True)
    ax.set_xticks([42, 44, 46, 48, 50]); ax.set_yticks([0, 3, 6, 9, 12]); ax.set_xlabel("Longitude (°E)" if lonlab else ""); ax.set_ylabel("Latitude (°N)" if latlab else "")
    if not latlab: ax.set_yticklabels([])


# ====================================================================== table helpers (three-rule Word table, single-header Excel)
def set_cell_border(cell, **kw):
    tcPr = cell._tc.get_or_add_tcPr(); b = tcPr.find(qn("w:tcBorders"))
    if b is None: b = OxmlElement("w:tcBorders"); tcPr.append(b)
    for edge, sz in kw.items():
        el = OxmlElement(f"w:{edge}"); el.set(qn("w:val"), "single"); el.set(qn("w:sz"), str(sz)); el.set(qn("w:space"), "0"); el.set(qn("w:color"), "000000"); b.append(el)
def run_fmt(run, bold=False):
    run.font.name = "Cambria"; run.font.size = Pt(12); run.font.bold = bold; run.font.italic = False
    rPr = run._element.get_or_add_rPr(); rf = rPr.find(qn("w:rFonts"))
    if rf is None: rf = OxmlElement("w:rFonts"); rPr.append(rf)
    for k in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"): rf.set(qn(k), "Cambria")
def write_table(name, label, title, header, rows, excel_header, excel_rows, note=None, widths=None):
    note = NOTE_OVERRIDE.get(name, note)
    doc = Document(); sec = doc.sections[0]; sec.orientation = WD_ORIENT.LANDSCAPE; sec.page_width, sec.page_height = Inches(11), Inches(8.5)
    for m in ("left_margin", "right_margin", "top_margin", "bottom_margin"): setattr(sec, m, Inches(0.8))
    st = doc.styles["Normal"]; st.font.name = "Cambria"; st.font.size = Pt(12); st.element.rPr.rFonts.set(qn("w:eastAsia"), "Cambria")
    cp = doc.add_paragraph(); cp.alignment = WD_ALIGN_PARAGRAPH.LEFT; cp.paragraph_format.space_after = Pt(8); run_fmt(cp.add_run(f"{label}."), bold=True); run_fmt(cp.add_run(f" {title}"))
    t = doc.add_table(rows=1 + len(rows), cols=len(header)); t.autofit = True
    for j, h in enumerate(header):
        c = t.rows[0].cells[j]; c.text = ""; p = c.paragraphs[0]; p.alignment = WD_ALIGN_PARAGRAPH.LEFT; run_fmt(p.add_run(str(h))); set_cell_border(c, top=12, bottom=8)
    for i, r in enumerate(rows, start=1):
        for j, v in enumerate(r):
            c = t.rows[i].cells[j]; c.text = ""; p = c.paragraphs[0]; p.alignment = WD_ALIGN_PARAGRAPH.LEFT; run_fmt(p.add_run("" if v is None else str(v)))
            if i == len(rows): set_cell_border(c, bottom=12)
    if widths:
        for row in t.rows:
            for j, w_ in enumerate(widths): row.cells[j].width = Inches(w_)
    if note: npar = doc.add_paragraph(); npar.paragraph_format.space_before = Pt(6); run_fmt(npar.add_run(note))
    doc.save(OUT / "tables/word" / f"{name}.docx")
    wb = Workbook(); ws = wb.active; ws.title = name; ws.append(list(excel_header))
    for r in excel_rows: ws.append(list(r))
    for j, h in enumerate(excel_header, start=1): ws.column_dimensions[ws.cell(1, j).column_letter].width = max(12, min(60, len(str(h)) + 2))
    wb.save(OUT / "tables/excel" / f"{name}.xlsx"); captions[name] = f"{label}. {title}" + (f"\n{note}" if note else "")
def iqr(s): return s.median(), s.quantile(.25), s.quantile(.75)
r3 = lambda v: round(float(v), 3) + 0.0
sg = lambda v, d=3: "" if pd.isna(v) else (f"{v:.{d}f}" if round(v, d) != 0 else f"{0:.{d}f}")


# ====================================================================== tables
def table1():
    rows_w, rows_x = [], []
    def add(group, cat, df):
        dm, d1, d3 = iqr(df.depth); em, e1, e3 = iqr(df.ec); n = len(df); n15, n30 = int((df.ec > 1500).sum()), int((df.ec > 3000).sum()); p15, p30 = 100 * n15 / n, 100 * n30 / n
        rows_w.append(["\u00A0\u00A0" + cat.replace(" – ", ", "), fmt0(n), fmt0(df.Site_ID.nunique()), f"{dm:.0f} ({d1:.0f}–{d3:.0f})", f"{em:,.0f} ({e1:,.0f}–{e3:,.0f})", f"{n15:,} ({p15:.1f})", f"{n30:,} ({p30:.1f})"])
        rows_x.append([group, cat.replace(" – ", ", "), n, df.Site_ID.nunique(), round(dm), round(d1), round(d3), round(em), round(e1), round(e3), n15, round(p15, 1), n30, round(p30, 1)])
    rows_w.append(["Hydrogeological unit", "", "", "", "", "", ""])
    for u in units: add("Hydrogeological unit", u, a[a.unit == u])
    rows_w.append(["Survey campaign", "", "", "", "", "", ""]); sv = a.survey.value_counts(); order = [s for s in sv.index if s != "No survey tag"] + (["No survey tag"] if "No survey tag" in sv.index else [])
    for s_ in order: add("Survey campaign", s_, a[a.survey == s_])
    add("All boreholes", "All boreholes", a); rows_w[-1][0] = "All boreholes"
    hdr = ["Characteristic", "Boreholes, n", "Sites, n", "Depth (m), median (IQR)", "EC (µS/cm), median (IQR)", "EC > 1,500 µS/cm, n (%)", "EC > 3,000 µS/cm, n (%)"]
    xh = ["Group", "Category", "Boreholes, n", "Sites, n", "Depth, median (m)", "Depth, first quartile (m)", "Depth, third quartile (m)", "EC, median (µS/cm)", "EC, first quartile (µS/cm)", "EC, third quartile (µS/cm)",
          "EC > 1,500 µS/cm, n", "EC > 1,500 µS/cm, %", "EC > 3,000 µS/cm, n", "EC > 3,000 µS/cm, %"]
    note = ("Note. EC = electrical conductivity; IQR = interquartile range (first to third quartile); n = number of boreholes. Sites are distinct sets of identical coordinates. "
            "Hydrogeological units are Africa Groundwater Atlas classes; classes with fewer than 50 boreholes are pooled as Other units (Table S2).")
    write_table("Table_1", "Table 1", "Characteristics of the analytic sample by hydrogeological unit and survey campaign", hdr, rows_w, xh, rows_x, note, widths=[3.2, 0.9, 0.7, 1.5, 1.6, 1.4, 1.4])

def table2():
    mc = pd.read_csv(W / "model_comparison.csv").set_index("model"); labs = {"M0": "Spatial smooth and random effects only", "M1": "Plus covariates and hydrogeological unit", "M2": "Plus common depth smooth (primary model)", "M3c": "Unit-specific depth curves instead of a common smooth"}
    rows_w, rows_x = [], []
    def dd(r, k): return "" if pd.isna(r[f"d_{k}"]) else f"{r[f'd_{k}']:+.4f} ({r[f'd_{k}_lo']:+.4f} to {r[f'd_{k}_hi']:+.4f})"
    for m in ["M0", "M1", "M2", "M3c"]:
        r = mc.loc[m]
        rows_w.append([labs[m], f"{r.crps:.3f} ({r.crps_sd:.3f})", dd(r, "crps"), f"{r.nls:.3f} ({r.nls_sd:.3f})", dd(r, "nls"), f"{r.rmse:.3f} ({r.rmse_sd:.3f})", f"{r.coverage:.1f} ({r.coverage_sd:.1f})", f"{r.brier:.3f} ({r.brier_sd:.3f})", dd(r, "brier")])
        row = [labs[m]]
        for k, mean_, sd_ in (("crps", r.crps, r.crps_sd), ("nls", r.nls, r.nls_sd)): row += [r3(mean_), r3(sd_)] + [None if pd.isna(r[f"d_{k}"]) else round(float(r[f"d_{k}{s}"]), 4) for s in ("", "_lo", "_hi")]
        row += [r3(r.rmse), r3(r.rmse_sd), round(float(r.coverage), 1), round(float(r.coverage_sd), 1), r3(r.brier), r3(r.brier_sd)] + [None if pd.isna(r["d_brier"]) else round(float(r[f"d_brier{s}"]), 4) for s in ("", "_lo", "_hi")]
        rows_x.append(row)
    hdr = ["Model", "CRPS, mean (SD)", "Change in CRPS (95% interval)", "Negative log score, mean (SD)", "Change in negative log score (95% interval)", "RMSE, mean (SD)", "Coverage of 90% intervals (%), mean (SD)", "Brier score, mean (SD)", "Change in Brier score (95% interval)"]
    xh = ["Model", "CRPS, mean", "CRPS, SD across partitions", "CRPS change", "CRPS change, lower 95%", "CRPS change, upper 95%", "Negative log score, mean", "Negative log score, SD across partitions", "Negative log score change", "Negative log score change, lower 95%", "Negative log score change, upper 95%",
          "RMSE, mean", "RMSE, SD across partitions", "Coverage of 90% intervals, mean (%)", "Coverage of 90% intervals, SD (%)", "Brier score, mean", "Brier score, SD across partitions", "Brier score change", "Brier score change, lower 95%", "Brier score change, upper 95%"]
    note = ("Note. CRPS = continuous ranked probability score; RMSE = root mean squared error; EC = electrical conductivity; SD = standard deviation. CRPS, negative log score and RMSE refer to natural-log EC; lower values are better. "
            "The Brier score refers to the probability that EC is at or below 1,500 µS/cm. Values are means over five random assignments of 50 km blocks to four cross-validation folds; SD is the standard deviation of the five partition-level means. "
            "Changes are paired differences from the model in the row above (negative values favour the lower model), with 95% intervals from a bootstrap over sites using each borehole's score averaged across the five partitions.")
    write_table("Table_2", "Table 2", "Predictive performance of nested models under repeated spatial block cross-validation", hdr, rows_w, xh, rows_x, note, widths=[2.4, 1.0, 1.5, 1.0, 1.5, 0.9, 1.1, 1.0, 1.4])

STROBE = [("1a", "Indicate the study's design with a commonly used term in the title or the abstract", "Title and abstract"), ("1b", "Provide in the abstract an informative and balanced summary of what was done and what was found", "Abstract"),
          ("2", "Explain the scientific background and rationale for the investigation being reported", "Introduction"), ("3", "State specific objectives, including any prespecified hypotheses", "Introduction"),
          ("4", "Present key elements of study design early in the paper", "Methods, study design and setting"), ("5", "Describe the setting, locations and relevant dates, including periods of recruitment, exposure, follow-up and data collection", "Methods, study design and setting"),
          ("6", "Give the eligibility criteria and the sources and methods of selection of participants", "Methods, study population and eligibility criteria; Figure S1"), ("7", "Clearly define all outcomes, exposures, predictors, potential confounders and effect modifiers; give diagnostic criteria, if applicable", "Methods, variables and operational definitions; Table S2"),
          ("8", "For each variable of interest, give sources of data and details of methods of assessment (measurement)", "Methods, variables and operational definitions; Table S2"), ("9", "Describe any efforts to address potential sources of bias", "Methods, bias and confounding; sensitivity analyses; Discussion"),
          ("10", "Explain how the study size was arrived at", "Methods, study population and eligibility criteria"), ("11", "Explain how quantitative variables were handled in the analyses and which groupings were chosen and why", "Methods, variables and operational definitions; Table S2"),
          ("12a", "Describe all statistical methods, including those used to control for confounding", "Methods, primary model and the statistical subsections that follow it"), ("12b", "Describe any methods used to examine subgroups and interactions", "Methods, estimand; heterogeneity among surveys"),
          ("12c", "Explain how missing data were addressed", "Methods, study population and eligibility criteria; Figure S1"), ("12d", "If applicable, describe analytical methods taking account of sampling strategy", "Methods, spatial block cross-validation; Figure S2"),
          ("12e", "Describe any sensitivity analyses", "Methods, sensitivity analyses"), ("13a", "Report numbers of individuals at each stage of the study", "Results; Figure S1"),
          ("13b", "Give reasons for non-participation at each stage", "Results; Figure S1"), ("13c", "Consider use of a flow diagram", "Figure S1"),
          ("14a", "Give characteristics of study participants and information on exposures and potential confounders", "Results; Table 1"), ("14b", "Indicate the number of participants with missing data for each variable of interest", "Results; Figure S1"),
          ("15", "Report numbers of outcome events or summary measures", "Results; Table 1"), ("16a", "Give unadjusted estimates and, if applicable, confounder-adjusted estimates and their precision", "Results; Figure 2; Table S3; Table S4"),
          ("16b", "Report category boundaries when continuous variables were categorised", "Methods, variables and operational definitions; Table S2"), ("16c", "If relevant, consider translating estimates of relative risk into absolute risk for a meaningful time period", "Not applicable"),
          ("17", "Report other analyses done, for example analyses of subgroups and interactions, and sensitivity analyses", "Results; Table 2; Figure 3; Figure S3; Figure S4"), ("18", "Summarise key results with reference to study objectives", "Discussion"),
          ("19", "Discuss limitations of the study, taking into account sources of potential bias or imprecision", "Discussion"), ("20", "Give a cautious overall interpretation of results considering objectives, limitations and other evidence", "Discussion"),
          ("21", "Discuss the generalisability (external validity) of the study results", "Discussion"), ("22", "Give the source of funding and the role of the funders", "To be completed by the authors")]
def table_s1():
    write_table("Table_S1", "Table S1", "STROBE checklist for cross-sectional studies", ["Item", "Recommendation", "Planned location"], [list(i) for i in STROBE], ["Item", "Recommendation", "Planned location"], [list(i) for i in STROBE],
                "Note. STROBE = Strengthening the Reporting of Observational Studies in Epidemiology. Item wording is abbreviated; locations refer to sections of the planned manuscript.", widths=[0.6, 6.0, 2.8])

def table_s2():
    sc = des["scaling"]; pooled = ", ".join(des["pooled_classes"])
    rows = [("Electrical Conductivity (µs/cm)", "Outcome", "Electrical conductivity of the water source, in µS/cm (SWIMS protocol: reported at 25 °C)", "Natural logarithm; exceedance of 1,500 µS/cm for probabilities", "SWIMS records"),
            ("What is the depth of this borehole (m)?", "Exposure", "Reported borehole depth from a local datum to the bottom of the well shaft, in metres; only values greater than 0 m are used. The SWIMS manual does not state whether this is total or current depth", "Natural logarithm; penalised smooth", "SWIMS records"),
            ("GWPIin_HG_Code", "Moderator", "Aquifer type and productivity class of the Africa Groundwater Atlas polygon containing the borehole (nearest polygon within 10 km for 39 boreholes outside every polygon)", f"Classes with fewer than {des['min_unit']} boreholes pooled as Other units ({pooled})", "Africa Groundwater Atlas Somalia hydrogeology map, scale 1:5,000,000"),
            ("Elevation_final_m", "Covariate", "Elevation above sea level in metres; field GPS value, filled from the DEM when missing or invalid", f"Standardised (mean {sc['elev'][0]:.1f} m, SD {sc['elev'][1]:.1f} m)", "SWIMS records; Somalia DEM at about 1.2 km"),
            ("CHIRPS_MeanAnnualPrecip_mm_1991_2020", "Covariate", "Mean annual rainfall for 1991 to 2020, in mm per year", f"Natural logarithm, then standardised (mean {sc['lograin'][0]:.3f}, SD {sc['lograin'][1]:.3f})", "CHIRPS version 2.0 daily data, 0.05 degrees"),
            ("GWPIin_Dist_Coast_km", "Covariate", "Distance to the coastline, in km", f"Standardised (mean {sc['coast'][0]:.1f} km, SD {sc['coast'][1]:.1f} km)", "Natural Earth country boundary; land borders excluded"),
            ("GWPIin_Dist_River_km", "Covariate", "Distance to the perennial Juba and Shabelle river system, in km", f"log(1 + distance), then standardised (mean {sc['logriver'][0]:.3f}, SD {sc['logriver'][1]:.3f})", "HydroRIVERS version 1.0"),
            ("Metadata Tag", "Design variable", "Survey campaign that produced the record; missing tags (all dated 2022) are coded as No survey tag", "Random intercept", "SWIMS records"),
            ("District", "Design variable", "District of the water source; underscores, spaces and letter case harmonised (district_harmonised in version 2 of the data package); spelling variants are not merged", "Random intercept (64 levels)", "SWIMS records"),
            ("Latitude_clean, Longitude_clean", "Design variable", "Cleaned coordinates in WGS 84 degrees", "Projected to UTM zone 38N (km) for the spatial smooth and for spatial blocks", "SWIMS records, cleaned"),
            ("Site_ID", "Design variable", "Identifier of a set of identical coordinates", "Used to count independent sites and to resample sites in bootstrap intervals", "Derived"),
            ("Spatial fold", "Design variable", f"Cross-validation fold (4 folds) assigned to square blocks of {fm['block_km']:.0f} km; five random assignments of the same blocks are used", "Blocks assigned to folds with balanced sizes and fixed seeds", "Derived"),
            ("Review flags", "Sensitivity variables", "Indicators for EC below 100 µS/cm, depth below 15 m, identical-entry pairs, location outside the national polygon, conflicting region, local EC outliers, EC far from the district median, TDS above EC, nearest-polygon class assignment, missing survey tag, reconstructed coordinates, and distance to a class boundary", "Used only to define sensitivity subsets, and the first seven flags listed define the subset that excludes all review flags", "Derived (data package version 2)"),
            ("Aquifer type code", "Coding", "U = unconsolidated sedimentary, intergranular flow; CSF = consolidated sedimentary, fracture flow; CSFK = consolidated sedimentary with karst features; CSIF = consolidated sedimentary, intergranular and fracture flow; B = crystalline basement; I = igneous", "Letters before the hyphen", "Africa Groundwater Atlas user guide, Table 2"),
            ("Productivity code", "Coding", "Approximate yield of an effectively sited borehole: H = 5–20 L/s; M = 2–5 L/s; LM = 0.5–2 L/s; L = 0.1–0.5 L/s. A slash gives a class that spans more than one range", "Letters after the hyphen", "Africa Groundwater Atlas user guide, Table 3")]
    hdr = ["Variable", "Role in the analysis", "Definition and unit", "Coding or transformation", "Source"]
    write_table("Table_S2", "Table S2", "Variable definitions, coding and sources", hdr, [list(r) for r in rows], hdr, [list(r) for r in rows],
                "Note. SWIMS = Somalia Water Sources Information Management System; DEM = digital elevation model; SD = standard deviation; TDS = total dissolved solids; UTM = Universal Transverse Mercator.", widths=[2.2, 1.0, 2.8, 2.4, 1.8])

def table_s3():
    par = pd.read_csv(W / "m2_parametric.csv"); sm = pd.read_csv(W / "m2_smooth_terms.csv"); vc = pd.read_csv(W / "m2_varcomp.csv")
    ren = {"(Intercept)": "Intercept (CSFK-M/H, depth smooth centred)", "z_elev": "Elevation (per SD)", "z_rain": "Log rainfall (per SD)", "z_coast": "Distance to coast (per SD)", "z_river": "Log distance to river (per SD)"}
    rows_w, rows_x = [], []
    for _, r in par.iterrows():
        t = ren.get(r.term, ("Unit: " + r.term[4:] + " (vs CSFK-M/H)") if r.term.startswith("unit") else r.term)
        rows_w.append(["Fixed effects", t, sg(r.estimate), sg(r.lower), sg(r.upper), "", ""]); rows_x.append(["Fixed effects", t, r3(r.estimate), r3(r.lower), r3(r.upper), None, None])
    names = {"s(ld)": "Depth smooth", "s(x_km,y_km)": "Spatial smooth", "s(survey)": "Survey random effect", "s(district)": "District random effect"}
    for _, r in sm.iterrows():
        p = r["p.value"]; pp = "<0.001" if p < 0.001 else f"{p:.3f}"; rows_w.append(["Smooth terms", names.get(r.term, r.term), "", "", "", f"{r.edf:.2f}", pp]); rows_x.append(["Smooth terms", names.get(r.term, r.term), None, None, None, round(r.edf, 2), round(p, 3)])
    for _, r in vc.iterrows():
        t = str(r.iloc[0])
        if t in ("s(x_km,y_km)", "s(survey)", "s(district)"):
            rows_w.append(["Standard deviations", names[t], sg(r["std.dev"]), sg(r["lower"]), sg(r["upper"]), "", ""]); rows_x.append(["Standard deviations", names[t], r3(r["std.dev"]), r3(r["lower"]), r3(r["upper"]), None, None])
    rows_w.append(["Likelihood", "Student-t scale", sg(fam["sigma"]), "", "", "", ""]); rows_x.append(["Likelihood", "Student-t scale", r3(fam["sigma"]), None, None, None, None])
    rows_w.append(["Likelihood", "Student-t degrees of freedom", f"{fam['nu']:.2f}", "", "", "", ""]); rows_x.append(["Likelihood", "Student-t degrees of freedom", round(fam["nu"], 2), None, None, None, None])
    hdr = ["Component", "Term", "Estimate", "95% interval, lower", "95% interval, upper", "Effective degrees of freedom", "Approximate p value"]
    note = ("Note. Primary model (common depth smooth). Estimates are on the natural-log EC scale. EC = electrical conductivity; SD = standard deviation of the standardised covariate. Intervals are 95% credible intervals from the posterior covariance of the coefficients (empirical Bayes). "
            "p values are the approximate Wald-type tests reported by the fitting software for the smooth terms. Student-t degrees of freedom are estimated; the software bounds them below at 3. Standard deviations are for the spatial smooth and the survey and district random effects.")
    write_table("Table_S3", "Table S3", "Estimates of the primary model", hdr, rows_w, hdr, rows_x, note, widths=[1.5, 3.2, 0.9, 1.1, 1.1, 1.3, 1.1])

def table_s4():
    c = pd.read_csv(W / "m3c_unit_contrasts.csv"); rows_w, rows_x = [], []
    f = lambda r, a_, b_, d=2: f"{r:.{d}f} ({a_:.{d}f} to {b_:.{d}f})"
    for _, r in c.iterrows():
        rows_w.append([r.unit, fmt0(r.n), f"{r.depth_q1:.0f} to {r.depth_q3:.0f}", f(r.ratio_unit_specific, r.lo95, r.hi95), f"{r.lo99:.2f} to {r.hi99:.2f}", f(r.ratio_common, r.lo95_common, r.hi95_common)])
        rows_x.append([r.unit, int(r.n), round(r.depth_q1), round(r.depth_q3), round(r.ratio_unit_specific, 3), round(r.lo95, 3), round(r.hi95, 3), round(r.lo99, 3), round(r.hi99, 3), round(r.ratio_common, 3), round(r.lo95_common, 3), round(r.hi95_common, 3)])
    hdr = ["Hydrogeological unit", "Boreholes, n", "Reference depths (m), 25th to 75th percentile", "Ratio of median EC, unit-specific curve (95% interval)", "Bonferroni-adjusted interval (99.2%)", "Ratio of median EC, common smooth (95% interval)"]
    xh = ["Hydrogeological unit", "Boreholes, n", "Lower reference depth (m)", "Upper reference depth (m)", "Ratio, unit-specific curve", "Ratio, unit-specific, lower 95%", "Ratio, unit-specific, upper 95%", "Ratio, unit-specific, lower 99.2%", "Ratio, unit-specific, upper 99.2%", "Ratio, common smooth", "Ratio, common, lower 95%", "Ratio, common, upper 95%"]
    note = ("Note. EC = electrical conductivity. Each ratio compares the median EC at the unit's 75th percentile depth with that at its 25th percentile depth, with covariates at their sample means and spatial and random effects set to zero. "
            "The unit-specific column uses depth curves (regression splines with 3 degrees of freedom each) fitted separately for each unit; the common column uses the single depth smooth of the primary model at the same depths. The Bonferroni-adjusted interval divides the 5% error rate across the six units. These contrasts are exploratory.")
    write_table("Table_S4", "Table S4", "Depth contrasts within hydrogeological units", hdr, rows_w, xh, rows_x, note, widths=[1.7, 0.9, 1.5, 2.0, 1.6, 2.0])


# ====================================================================== figures
def figure1():
    fig = S.new_fig(); ax = fig.add_axes([0.07, 0.11, 0.46, 0.86]); hg.boundary.plot(ax=ax, color=C["lgrey"], linewidth=0.25); outline(ax)
    hgp = hg.to_crs(32638); hgp["area"] = hgp.area; hgp["code"] = hg.SomHGComb.values
    for code, g in hgp.groupby("code"):
        if code not in units: continue
        big = g.loc[g.area.idxmax()]; pt = gpd.GeoSeries([big.geometry.representative_point()], crs=32638).to_crs(4326).iloc[0]
        tx = ax.text(pt.x, pt.y, code, fontsize=S.SZ_LABEL, ha="center", va="center", fontweight="normal", color=C["black"], zorder=5); tx.set_path_effects([pe.withStroke(linewidth=1.6, foreground="white")])
    for k, lab, mk in S.EC_CLASSES:
        m = a.ec.map(S.ec_class) == k; ax.scatter(a.lon[m], a.lat[m], s=5, marker=mk, color=C[k], linewidths=0.2, edgecolors="white", alpha=0.9, zorder=3)
    map_axes(ax)
    handles = [Line2D([], [], marker=mk, linestyle="", markersize=4, color=C[k], markeredgecolor="white", markeredgewidth=0.2, label=lab) for k, lab, mk in S.EC_CLASSES] + [Line2D([], [], color=C["lgrey"], linewidth=0.6, label="Hydrogeological unit boundary")]
    fig.legend(handles=handles, loc="center left", bbox_to_anchor=(0.58, 0.55), frameon=False, handletextpad=0.5, labelspacing=0.8); save_fig(fig, "Figure_1")
    captions["Figure_1"] = ("Figure 1. Boreholes with electrical conductivity and depth records across Somali hydrogeological units\n"
        f"The map shows the {len(a):,} boreholes of the analytic sample, classed by electrical conductivity (EC). Thin grey lines are boundaries of Africa Groundwater Atlas hydrogeological polygons; the five classes analysed separately are labelled with their codes, and the remaining classes are pooled as Other units (Table S2). "
        "The black line is the national boundary. Data sources: Somalia Water Sources Information Management System records; British Geological Survey, Africa Groundwater Atlas; Natural Earth.")

def figure2():
    cc = pd.read_csv(W / "m2_common_curve.csv"); cu = pd.read_csv(W / "m3c_unit_curves.csv"); fig = S.new_fig(); n = len(units)
    axA = fig.add_axes([0.085, 0.66, 0.40, 0.30]); axA.set_xscale("log"); axA.set_yscale("log"); axA.fill_between(cc.depth, cc.lo, cc.hi, color=C["lgrey"], alpha=0.8, linewidth=0, zorder=1)
    axA.plot(cc.depth, cc.ratio, color=C["black"], linewidth=0.9, zorder=3); axA.axhline(1, color=C["black"], linestyle=(0, (1, 2)), linewidth=0.4)
    for dref in (Q1, Q3): axA.axvline(dref, color=C["grey"], linestyle=(0, (3, 2)), linewidth=0.4)
    ylo, yhi = axA.get_ylim(); axA.plot(a.depth, np.full(len(a), ylo), "|", color=C["grey"], markersize=3, alpha=0.25, zorder=2); axA.set_ylim(ylo, yhi)
    axA.set_xlim(cc.depth.min() * 0.95, cc.depth.max() * 1.05); axA.set_xticks([25, 50, 100, 200, 400]); axA.xaxis.set_major_formatter(thou); axA.minorticks_off(); axA.set_yticks([0.5, 1, 2]); axA.yaxis.set_major_formatter(gfmt)
    axA.set_xlabel("Borehole depth (m)"); axA.set_ylabel(f"EC ratio (vs {Q1:.0f} m)")
    L, R, B, T = 0.085, 0.99, 0.13, 0.50; gap = 0.04; ww = (R - L - gap * (n - 1)) / n; allr = np.concatenate([cu.lo, cu.hi]); ylo, yhi = allr.min() * 0.9, allr.max() * 1.1
    for i, u in enumerate(units):
        ax = fig.add_axes([L + i * (ww + gap), B, ww, T - B]); ax.set_xscale("log"); ax.set_yscale("log"); c = cu[cu.unit == u]; med = c.ref_depth.iloc[0]
        ax.fill_between(c.depth, c.lo, c.hi, color=C["lgrey"], alpha=0.8, linewidth=0, zorder=1); ax.plot(c.depth, c.ratio, color=C["black"], linewidth=0.9, zorder=3)
        com = np.interp(np.log(c.depth), np.log(cc.depth), np.log(cc.ratio)) - np.interp(np.log(med), np.log(cc.depth), np.log(cc.ratio)); ax.plot(c.depth, np.exp(com), color=C["black"], linestyle=(0, (4, 2)), linewidth=0.8, zorder=4)
        ax.axhline(1, color=C["black"], linestyle=(0, (1, 2)), linewidth=0.4); ax.set_ylim(ylo, yhi); ax.set_xlim(c.depth.min() * 0.92, c.depth.max() * 1.08)
        ax.set_xticks([x for x in (25, 50, 100, 200, 400) if c.depth.min() * 0.9 <= x <= c.depth.max() * 1.1]); ax.xaxis.set_major_formatter(thou); ax.minorticks_off(); ax.set_yticks([0.25, 0.5, 1, 2, 4]); ax.yaxis.set_major_formatter(gfmt)
        ax.text(0.04, 0.96, u, transform=ax.transAxes, fontsize=S.SZ_LABEL, va="top", ha="left", fontweight="normal")
        if i > 0: ax.set_yticklabels([])
    fig.text(0.5, 0.045, "Borehole depth (m)", ha="center", va="center", fontsize=S.SZ_AXIS); fig.text(0.012, (B + T) / 2, "EC ratio (vs median depth)", rotation=90, ha="center", va="center", fontsize=S.SZ_AXIS)
    S.panel_letter(fig, "A", 0.0, 0.995); S.panel_letter(fig, "B", 0.0, T + 0.07)
    h = [Line2D([], [], color=C["black"], linewidth=0.9, label="Posterior median"), Patch(facecolor=C["lgrey"], label="95% credible band"), Line2D([], [], color=C["black"], linestyle=(0, (4, 2)), linewidth=0.8, label="Common smooth, re-referenced (panel B)"),
         Line2D([], [], color=C["grey"], linestyle=(0, (3, 2)), linewidth=0.4, label=f"Reference depths {Q1:.0f} m and {Q3:.0f} m (panel A)")]
    fig.legend(handles=h, loc="upper right", bbox_to_anchor=(0.99, 0.96), frameon=False, labelspacing=0.5); save_fig(fig, "Figure_2")
    captions["Figure_2"] = ("Figure 2. Relationship between depth and salinity, common and unit-specific curves\n"
        f"A. Estimated ratio of median electrical conductivity (EC) to its value at {Q1:.0f} m (the 25th percentile of observed depth) by borehole depth, from the common depth smooth of the primary model (solid line), with its 95% credible band; short vertical marks at the bottom show observed depths, and dotted grey lines mark {Q1:.0f} m and {Q3:.0f} m. "
        "B. The same ratio relative to each unit's median depth from depth curves fitted separately by unit (regression splines with 3 degrees of freedom each; solid line, 95% credible band), with the common smooth from panel A re-referenced to the same depth (dashed line), within each unit's 5th to 95th percentile of observed depth. "
        "Curves are population-level predictions with covariates at their sample means and with spatial and random effects set to zero; credible bands are empirical-Bayes posterior intervals. Both axes are logarithmic; the dotted horizontal line marks a ratio of 1. Units are Africa Groundwater Atlas classes (Other units pools classes with fewer than 50 boreholes).")

def figure3():
    sc = pd.read_csv(W / "sensitivity_common_effect.csv"); fig = S.new_fig(); ax = fig.add_axes([0.45, 0.14, 0.53, 0.82]); ax.set_xscale("log"); ax.grid(False)
    ys = np.arange(len(sc))[::-1]; prim = sc.ratio.iloc[0]
    ax.axvline(1, color=C["black"], linestyle=(0, (3, 2)), linewidth=0.4); ax.axvspan(sc.lo95.iloc[0], sc.hi95.iloc[0], color=C["lgrey"], alpha=0.5, linewidth=0, zorder=0)
    for y, (_, r) in zip(ys, sc.iterrows()):
        ax.plot([r.lo95, r.hi95], [y, y], color=C["black"], linewidth=0.8); ax.plot(r.ratio, y, marker="o", markersize=4, color=C["black"], markerfacecolor=C["black"] if y == ys[0] else "white", markeredgewidth=0.8, linestyle="")
    ax.set_yticks(ys); ax.set_yticklabels([f"{s} (n = {int(n_):,})" for s, n_ in zip(sc.scenario, sc.n)], fontsize=S.SZ_TICK); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
    xs = np.concatenate([sc.lo95, sc.hi95, [1]]); ax.set_xlim(0.995, xs.max() * 1.01); ax.set_xticks([1.0, 1.05, 1.1, 1.15, 1.2, 1.25]); ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.2f}")); ax.minorticks_off()
    ax.set_xlabel(f"Ratio of median EC at {Q3:.0f} m versus {Q1:.0f} m depth"); save_fig(fig, "Figure_3")
    captions["Figure_3"] = ("Figure 3. Sensitivity of the common depth effect to data and model choices\n"
        f"Ratio of the median electrical conductivity (EC) at the 75th percentile of observed depth ({Q3:.0f} m) to that at the 25th percentile ({Q1:.0f} m), from the primary model (filled circle) and 12 alternative analyses (open circles), with 95% credible intervals; n is the number of boreholes in each analysis. "
        "The shaded band is the interval of the primary model and the dashed line marks a ratio of 1. Values are population-level contrasts with covariates at their sample means and spatial and random effects set to zero. "
        "Analyses exclude records flagged during data inspection, change the likelihood or the spatial smooth, or revert to the first-pass district coding.")

def figure_s1():
    fig = S.new_fig(); ax = fig.add_axes([0, 0, 1, 1]); ax.axis("off"); ax.set_xlim(0, 1); ax.set_ylim(0, 1); head, steps = flow["head"], flow["steps"]
    boxes = [(f"Raw records in the survey export\nn = {head[0][1]:,}", None), (f"Records after de-duplication\nn = {head[2][1]:,}", f"Exact duplicate records removed\nn = {-head[1][1]:,}"),
             (f"Groundwater sources\nn = {head[3][1]:,}", f"Dams, berkads and other non-groundwater sources\nn = {head[2][1] - head[3][1]:,}"), (f"Boreholes\nn = {head[4][1]:,}", f"Dug wells and springs\nn = {head[3][1] - head[4][1]:,}")]
    reasons = ["No valid coordinates", "No electrical conductivity value", "Depth missing or not greater than 0 m", "No hydrogeology class", "Incomplete covariates"]
    for (lab, n, ex), why in zip(steps, reasons): boxes.append((f"{lab}\nn = {n:,}", f"{why}\nn = {ex:,}"))
    boxes[-1] = (boxes[-1][0].replace(steps[-1][0], "Analytic sample, with complete covariates"), boxes[-1][1])
    n = len(boxes); top, bot = 0.965, 0.035; bh = 0.062; ys = np.linspace(top - bh / 2, bot + bh / 2, n); bx, bw = 0.12, 0.40
    for i, (txt, ex) in enumerate(boxes):
        ax.add_patch(Rectangle((bx, ys[i] - bh / 2), bw, bh, fill=False, edgecolor="black", linewidth=0.5)); ax.text(bx + bw / 2, ys[i], txt, ha="center", va="center", fontsize=S.SZ_LABEL + 0.5, fontweight="normal", linespacing=1.15)
        if i > 0:
            ax.annotate("", xy=(bx + bw / 2, ys[i] + bh / 2), xytext=(bx + bw / 2, ys[i - 1] - bh / 2), arrowprops=dict(arrowstyle="-|>", linewidth=0.5, color="black", mutation_scale=6))
            if ex:
                ym = (ys[i - 1] - bh / 2 + ys[i] + bh / 2) / 2; ax.plot([bx + bw / 2, bx + bw + 0.04], [ym, ym], color="black", linewidth=0.5); ax.text(bx + bw + 0.05, ym, ex, ha="left", va="center", fontsize=S.SZ_LABEL + 0.5, fontweight="normal", linespacing=1.15)
    save_fig(fig, "Figure_S1"); captions["Figure_S1"] = ("Figure S1. Derivation of the analytic sample\nBoxes give the number of records remaining after each step; text to the right gives the number removed and the reason. Boreholes are groundwater sources of type borehole. "
        "Each exclusion is applied in the order shown, so a record is counted once, at the first step it fails.")

def figure_s2():
    vg = pd.read_csv(OLDW / "variogram_nonspatial.csv"); fig = S.new_fig(); ax = fig.add_axes([0.07, 0.12, 0.40, 0.73]); fc = {1: (C["black"], "o"), 2: (C["purple"], "s"), 3: (C["sky"], "^"), 4: (C["mgrey"], "D")}; outline(ax)
    for f, (col, mk) in fc.items():
        d = a[a.fold_rep1 == f]; ax.scatter(d.lon, d.lat, s=5, marker=mk, color=col, linewidths=0, alpha=0.85, label=f"Fold {f}")
    map_axes(ax); ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=4, frameon=False, handletextpad=0.2, columnspacing=1.2, markerscale=1.3, borderaxespad=0)
    bx = fig.add_axes([0.58, 0.12, 0.40, 0.73]); bx.scatter(vg.h_km, vg.gamma, s=7, color=C["black"], linewidths=0, zorder=3); plateau = float(vg[(vg.h_km >= 100) & (vg.h_km <= 700)].gamma.mean())
    bx.axhline(plateau, color=C["grey"], linestyle=(0, (4, 2)), linewidth=0.5); bx.axvline(fm["block_km"], color=C["black"], linestyle=(0, (1, 2)), linewidth=0.7)
    bx.set_xlabel("Distance between boreholes (km)"); bx.set_ylabel("Semivariance of residual log EC"); bx.set_xlim(0, 820); bx.set_ylim(0, max(vg.gamma.max() * 1.1, plateau * 1.2)); S.panel_letter(fig, "A", 0.0, 0.995); S.panel_letter(fig, "B", 0.53, 0.995)
    bx.legend(handles=[Line2D([], [], color=C["grey"], linestyle=(0, (4, 2)), linewidth=0.5, label="Mean of the 100 to 700 km bins"), Line2D([], [], color=C["black"], linestyle=(0, (1, 2)), linewidth=0.7, label=f"Block side ({fm['block_km']:.0f} km)")], loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=1, frameon=False, borderaxespad=0)
    save_fig(fig, "Figure_S2"); sizes = a.fold_rep1.value_counts().sort_index()
    captions["Figure_S2"] = ("Figure S2. Spatial block cross-validation design\n"
        f"A. Boreholes by cross-validation fold in the first of five partitions; each fold holds whole {fm['block_km']:.0f} km square blocks ({fm['n_blocks']} blocks in total) assigned to {fm['K']} folds of {', '.join(str(int(v)) for v in sizes.values)} boreholes. The other four partitions assign the same blocks to folds at random with fixed seeds, requiring at least two boreholes of every unit in every fold. "
        "B. Empirical semivariogram (20 km lag bins) of the residuals of a non-spatial model of log electrical conductivity (EC) on the covariates and hydrogeological unit. An exponential model could not identify a range within the observed lags "
        f"(fitted partial sill {100 * fm['partial_sill_share']:.1f}% of total semivariance), so the block side was set to the first lag bin at which semivariance reaches its plateau, rounded up to 10 km.")

def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z ** 2 / n; c = p + z ** 2 / (2 * n); h = z * np.sqrt(p * (1 - p) / n + z ** 2 / (4 * n ** 2)); return (c - h) / d, (c + h) / d

def figure_s3():
    cv = pd.read_csv(W / "cv_predictions_v2.csv"); m2 = cv[cv.model == "M2"]; res = pd.read_csv(W / "resid_m2.csv"); rel = pd.read_csv(W / "reliability_before_after.csv"); rel2 = pd.read_csv(W / "reliability_after_deciles.csv"); fig = S.new_fig()
    ax1 = fig.add_axes([0.065, 0.14, 0.235, 0.74]); h, e = np.histogram(m2.pit, bins=10, range=(0, 1), density=True); ax1.bar((e[:-1] + e[1:]) / 2, h, width=0.1, color=C["lgrey"], edgecolor=C["grey"], linewidth=0.4); ax1.axhline(1, color=C["black"], linestyle=(0, (3, 2)), linewidth=0.5)
    ax1.set_xlabel("Probability integral transform value"); ax1.set_ylabel("Density"); ax1.set_xlim(0, 1)
    ax2 = fig.add_axes([0.405, 0.14, 0.235, 0.74]); ax2.plot([0, 1], [0, 1], color=C["grey"], linestyle=(0, (3, 2)), linewidth=0.5)
    n_ = rel.n.values; y_ = rel.obs.values; lh = np.array([wilson(y * n, n) for y, n in zip(y_, n_)])
    ax2.errorbar(rel.pred_before, y_, yerr=[y_ - lh[:, 0], lh[:, 1] - y_], fmt="o", color=C["fresh"], markerfacecolor="white", markersize=3.5, elinewidth=0.5, capsize=1.5)
    n2 = rel2.n.values; y2 = rel2.obs.values; lh2 = np.array([wilson(y * n, n) for y, n in zip(y2, n2)]); ax2.errorbar(rel2.pred, y2, yerr=[y2 - lh2[:, 0], lh2[:, 1] - y2], fmt="o", color=C["fresh"], markersize=3.5, elinewidth=0.5, capsize=1.5)
    ax2.set_xlim(0, 1); ax2.set_ylim(0, 1); ax2.set_xlabel("Predicted probability that EC ≤ 1,500 µS/cm"); ax2.set_ylabel("Observed proportion")
    ax2.legend(handles=[Line2D([], [], marker="o", linestyle="", color=C["fresh"], markerfacecolor="white", markersize=3.5, label="Before recalibration"), Line2D([], [], marker="o", linestyle="", color=C["fresh"], markersize=3.5, label="After recalibration")], loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=1, frameon=False, borderaxespad=0)
    ax3 = fig.add_axes([0.745, 0.14, 0.235, 0.74]); P_ = res[["x_km", "y_km"]].values; iu = np.triu_indices(len(res), 1); dist = np.sqrt(((P_[:, None, :] - P_[None, :, :]) ** 2).sum(2))[iu]; sv = (0.5 * (res.resid.values[:, None] - res.resid.values[None, :]) ** 2)[iu]
    edges = np.arange(0, 820, 20); idx = np.digitize(dist, edges) - 1; mid = (edges[1:] + edges[:-1]) / 2; gam = np.array([sv[idx == i].mean() for i in range(len(mid))])
    ax3.scatter(mid, gam, s=7, color=C["black"], linewidths=0, zorder=3); ax3.axhline(res.resid.var(), color=C["grey"], linestyle=(0, (4, 2)), linewidth=0.5)
    ax3.set_xlabel("Distance between boreholes (km)"); ax3.set_ylabel("Semivariance of model residuals"); ax3.set_xlim(0, 820); ax3.set_ylim(0, max(np.nanmax(gam) * 1.1, res.resid.var() * 1.2))
    for L_, x in (("A", 0.0), ("B", 0.34), ("C", 0.68)): S.panel_letter(fig, L_, x, 0.995)
    save_fig(fig, "Figure_S3")
    captions["Figure_S3"] = ("Figure S3. Model adequacy diagnostics for the primary model\n"
        "A. Histogram of probability integral transform values for out-of-fold predictions of log electrical conductivity (EC) pooled over five partitions; the dashed line is the density expected under perfect calibration. "
        f"B. Reliability of the predicted probability that EC is at or below 1,500 µS/cm: predictions are grouped into deciles and points show the mean prediction against the observed proportion with 95% Wilson intervals, before (open circles) and after (filled circles) logistic recalibration fitted on other folds (Brier score {cal['brier_before']:.3f} before, {cal['brier_after_crossfitted']:.3f} after); the dashed line is perfect agreement. "
        "C. Empirical semivariogram (20 km lag bins) of the in-sample residuals; the dashed line is the residual variance, the level expected without spatial autocorrelation.")

def figure_s4():
    g = pd.read_csv(W / "calibrated_grid_v2.csv").merge(pd.read_csv(OLDW / "grid_aoa.csv")[["Latitude", "Longitude"]], on=["Latitude", "Longitude"], how="left")
    lat = np.round(np.arange(g.Latitude.min(), g.Latitude.max() + 1e-6, 0.05), 3); lon = np.round(np.arange(g.Longitude.min(), g.Longitude.max() + 1e-6, 0.05), 3)
    ii = np.round((g.Latitude - lat[0]) / 0.05).astype(int); jj = np.round((g.Longitude - lon[0]) / 0.05).astype(int)
    def arr(col):
        A_ = np.full((len(lat), len(lon)), np.nan); A_[ii, jj] = g[col].values; return A_
    ext = [lon[0] - .025, lon[-1] + .025, lat[0] - .025, lat[-1] + .025]; LON, LAT = np.meshgrid(lon, lat); fig = S.new_fig()
    Zs = [arr("p_q1_cal"), arr("p_q3_cal"), arr("hi_q3_cal") - arr("lo_q3_cal")]; outs = [np.where(arr("inside_final_q1") == 0, 1.0, np.nan), np.where(arr("inside_final_q3") == 0, 1.0, np.nan), np.where(arr("inside_final_q3") == 0, 1.0, np.nan)]
    pos = [[0.075, 0.30, 0.285, 0.574], [0.385, 0.30, 0.285, 0.574], [0.695, 0.30, 0.285, 0.574]]; cm = ["Blues", "Blues", "Greys"]; vmax_c = float(np.nanmax(Zs[2])); ims = []
    for k, (p_, Z, o) in enumerate(zip(pos, Zs, outs)):
        ax = fig.add_axes(p_); im = ax.imshow(Z, extent=ext, origin="lower", cmap=cm[k], vmin=0, vmax=1 if k < 2 else vmax_c, interpolation="nearest", zorder=1); ims.append(im)
        ax.contourf(LON, LAT, o, levels=[0.5, 1.5], colors="none", hatches=["////////"], zorder=2); outline(ax); map_axes(ax, latlab=(k == 0)); ax.set_xticks([42, 46, 50])
    cax1 = fig.add_axes([0.17, 0.185, 0.40, 0.018]); cb1 = fig.colorbar(ims[0], cax=cax1, orientation="horizontal"); cb1.set_label("Recalibrated probability that EC ≤ 1,500 µS/cm", fontsize=S.SZ_AXIS); cb1.outline.set_linewidth(S.LW_AXIS)
    cax2 = fig.add_axes([0.745, 0.185, 0.19, 0.018]); cb2 = fig.colorbar(ims[2], cax=cax2, orientation="horizontal"); cb2.set_label("Width of 90% interval", fontsize=S.SZ_AXIS); cb2.outline.set_linewidth(S.LW_AXIS)
    for cb in (cb1, cb2): cb.ax.tick_params(labelsize=S.SZ_TICK, width=S.LW_AXIS)
    for L_, x in (("A", 0.0), ("B", 0.365), ("C", 0.675)): S.panel_letter(fig, L_, x, 0.93)
    fig.legend(handles=[Patch(facecolor="white", edgecolor="black", hatch="////////", linewidth=0.3, label="Outside the area of applicability")], loc="lower center", bbox_to_anchor=(0.5, -0.005), frameon=False); save_fig(fig, "Figure_S4")
    n_un = len(pd.read_csv(ROOT / "gwpi_v1/gwpi_national_grid_0p05deg.csv")) - len(g)
    captions["Figure_S4"] = ("Figure S4. Exploratory national predictions of fresh groundwater at two reference depths\n"
        f"A. Recalibrated posterior mean probability that electrical conductivity (EC) is at or below 1,500 µS/cm for a borehole of {Q1:.0f} m, the 25th percentile of observed depth. B. The same probability for {Q3:.0f} m, the 75th percentile. Panels A and B share one colour scale. "
        "C. Width of the 90% interval of the recalibrated probability for the borehole in panel B. Predictions are for 0.05° cells from the primary model, with survey and district effects set to zero, and logistic recalibration fitted to out-of-fold predictions. "
        f"Hatching marks cells outside the area of applicability, which requires both a covariate dissimilarity index below the threshold of Meyer and Pebesma ({aoa_s['threshold']:.2f}) and a reference depth inside the 5th to 95th percentile of observed depth for the cell's hydrogeological unit; "
        f"{100 * aoa_s['share_inside_final_q1']:.1f}% (panel A) and {100 * aoa_s['share_inside_final_q3']:.1f}% (panels B and C) of cells qualify. {n_un:,} coastal cells without a rainfall value are not mapped. These maps are exploratory and should not be used for siting decisions.")

if __name__ == "__main__":
    for fn in (table1, table2, table_s1, table_s2, table_s3, table_s4, figure1, figure2, figure3, figure_s1, figure_s2, figure_s3, figure_s4): fn(); print("built", fn.__name__)
    order = ["Table_S1", "Figure_1", "Table_S2", "Figure_S1", "Figure_S2", "Table_1", "Figure_2", "Table_S3", "Table_S4", "Table_2", "Figure_S3", "Figure_3", "Figure_S4"]
    for _k, _v in FIG_OVERRIDE.items():
        if _k in captions: captions[_k] = _v
    (OUT / "captions.txt").write_text("\n\n".join(captions[k] for k in order), encoding="utf-8")
