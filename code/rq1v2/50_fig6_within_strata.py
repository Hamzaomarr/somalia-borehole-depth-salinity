"""Figure 6: survey-specific depth ratios inside hydrogeological units (panel A) and inside districts (panel B).

Reads the values behind Tables S9 and S11 (rq1_v2/outputs/tables/excel) and writes rq1_v2/outputs/figures/{pdf,png}/Figure_6.*
Style is the shared one in code/rq1/style.py (same size, fonts and colours as Figures 1-5).
"""
import sys
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/rq1"))
import style as S
S.apply()
C = S.C
OUT = ROOT / "rq1_v2/outputs"
XL = OUT / "tables/excel"
Q1, Q3 = 105, 206

CODES = [("No survey", "No survey tag"), ("Strategic Boreholes", "BHS"), ("Hydrogeological", "HASP"),
         ("Strategic Water Sources Survey, nati", "WSS_NATl"), ("Galmudug, Hiran", "WSS_GMHS"),
         ("Banadir", "WSS_BA"), ("Bay and Bakool", "WSS_BB"), ("Galmudug State", "WSS_GM"),
         ("Water Sources Data", "WSD_Pat"), ("Water Sources Inventory", "WSIS")]


def code(name):
    for k, v in CODES:
        if name.startswith(k):
            return v
    raise ValueError(name)


def ptxt(p, f):
    if p < 0.0001:
        return f"F = {f:.2f}, p < 0.0001"
    return f"F = {f:.2f}, p = {p:.2f}" if p > 0.1 else f"F = {f:.2f}, p = {p:.4f}"


# ---- panel A data: unit -> rows sorted by ratio (highest first)
s9 = pd.read_excel(XL / "Table_S9.xlsx")
s9.columns = ["unit", "survey", "n", "est", "lo", "hi"]
units = []
for u in ["CSFK-M/H", "U-L/M", "CSF-M"]:
    d = s9[s9.unit == u]
    t = d[d.survey.str.startswith("F test")].iloc[0]
    r = d[~d.survey.str.startswith("F test")].copy()
    r["code"] = [code(s) for s in r.survey]
    r = r.sort_values("est", ascending=False)
    units.append((u, ptxt(t.lo, t.est), r))

# ---- panel B data
s11 = pd.read_excel(XL / "Table_S11.xlsx")
s11.columns = ["survey", "n", "districts", "est", "lo", "hi"]
tb = s11[s11.survey.str.startswith("F test")].iloc[0]
b = s11[~s11.survey.str.contains("test")].copy()
b["code"] = [code(s) for s in b.survey]
b = b.sort_values("est", ascending=False)
b_test = ptxt(tb.lo, tb.est)

gfmt = FuncFormatter(lambda v, _: f"{v:g}")
fig = S.new_fig()
XLIM, TICKS = (0.42, 2.8), [0.5, 0.75, 1, 1.5, 2.5]


def style_axis(ax):
    ax.set_xscale("log")
    ax.set_xticks(TICKS)
    ax.xaxis.set_major_formatter(gfmt)
    ax.xaxis.set_minor_formatter(FuncFormatter(lambda v, _: ""))
    ax.set_xlim(*XLIM)
    ax.axvline(1, color=C["grey"], lw=0.8, ls="--")
    ax.grid(False)
    ax.set_xlabel(f"Ratio of median EC at {Q3} m versus {Q1} m depth")
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)


# ---- panel A: rows from the top; each unit has a header row followed by its surveys
rows = []  # (y_label, kind, est, lo, hi, n)
for u, tt, r in units:
    rows.append((u, "head", tt, None, None, None))
    for _, x in r.iterrows():
        rows.append((x.code, "pt", x.est, x.lo, x.hi, int(x.n)))
nA = len(rows)
axA = fig.add_axes([0.13, 0.13, 0.33, 0.80])
for i, (lab, kind, est, lo, hi, n) in enumerate(rows):
    y = nA - 1 - i
    if kind == "head":
        axA.axhline(y + 0.5, color=C["lgrey"], lw=0.5) if i else None
        axA.text(XLIM[1] * 0.97, y, est, ha="right", va="center", fontsize=7, color=C["grey"])
    else:
        axA.plot([lo, hi], [y, y], color=C["fresh"], lw=1.2)
        axA.plot(est, y, "o", color=C["fresh"], ms=4.5)
        axA.text(1.02, y, f"{n:,}", transform=axA.get_yaxis_transform(), va="center", ha="left", fontsize=7)
axA.set_yticks([nA - 1 - i for i in range(nA)])
axA.set_yticklabels([r[0] for r in rows], fontsize=7)
axA.set_ylim(-0.7, nA - 0.3)
style_axis(axA)
fig.text(0.47, 0.965, "Boreholes, n", fontsize=7, ha="left", va="top")
S.panel_letter(fig, "A", 0.01, 0.985)

# ---- panel B
nB = len(b)
axB = fig.add_axes([0.66, 0.13, 0.20, 0.80 * nB / nA * 1.0])
axB.set_position([0.66, 0.13 + 0.80 * (1 - nB / nA), 0.20, 0.80 * nB / nA])
for i, (_, x) in enumerate(b.iterrows()):
    y = nB - 1 - i
    axB.plot([x.lo, x.hi], [y, y], color=C["fresh"], lw=1.2)
    axB.plot(x.est, y, "o", color=C["fresh"], ms=4.5)
    axB.text(1.02, y, f"{int(x.n):,} / {int(x.districts)}", transform=axB.get_yaxis_transform(), va="center", ha="left", fontsize=7)
axB.set_yticks([nB - 1 - i for i in range(nB)])
axB.set_yticklabels(list(b.code), fontsize=7)
axB.set_ylim(-0.7, nB - 0.3)
style_axis(axB)
fig.text(0.66, 0.965, b_test, fontsize=7, ha="left", va="top", color=C["grey"])
fig.text(0.87, 0.99, "Boreholes /\ndistricts, n", fontsize=7, ha="left", va="top")
S.panel_letter(fig, "B", 0.53, 0.985)

for ext, kw in (("pdf", {}), ("png", {"dpi": 300})):
    d = OUT / "figures" / ext
    d.mkdir(parents=True, exist_ok=True)
    fig.savefig(d / f"Figure_6.{ext}", **kw)
plt.close(fig)
print("wrote Figure_6")
