"""Single style definition for every figure and table of the RQ1 manuscript (font, sizes, palette, line widths, margins)."""
import matplotlib as mpl
import matplotlib.pyplot as plt

FONT_FAMILY = ["Inter", "Helvetica Neue", "Arial"]      # first available is used; all at regular weight
FIG_W, FIG_H = 7.0, 4.6                                  # inches; identical for every figure (no journal width is known)
SZ_AXIS, SZ_TICK, SZ_LEGEND, SZ_PANEL, SZ_LABEL = 8, 7, 7, 9, 6.5
LW_DATA, LW_AXIS, LW_GRID, LW_OUTLINE = 0.8, 0.4, 0.3, 0.4
# colour-blind-safe palette (Okabe-Ito subset); meaning is fixed across figures
C = dict(fresh="#0072B2", brackish="#E69F00", saline="#D55E00", black="#000000", grey="#6E6E6E", lgrey="#BDBDBD", sky="#56B4E9", purple="#CC79A7", mgrey="#999999")
EC_CLASSES = [("fresh", "EC ≤ 1,500 µS/cm", "o"), ("brackish", "EC > 1,500 to 3,000 µS/cm", "^"), ("saline", "EC > 3,000 µS/cm", "s")]


def apply():
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": FONT_FAMILY, "font.weight": "normal", "axes.labelweight": "normal", "axes.titleweight": "normal",
        "font.size": SZ_TICK, "axes.labelsize": SZ_AXIS, "xtick.labelsize": SZ_TICK, "ytick.labelsize": SZ_TICK, "legend.fontsize": SZ_LEGEND,
        "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": LW_AXIS, "xtick.major.width": LW_AXIS, "ytick.major.width": LW_AXIS,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.grid": True, "axes.grid.axis": "y", "grid.linewidth": LW_GRID, "grid.color": "#D9D9D9",
        "axes.axisbelow": True, "axes.facecolor": "white", "figure.facecolor": "white", "savefig.facecolor": "white",
        "legend.frameon": False, "lines.linewidth": LW_DATA, "pdf.fonttype": 42, "ps.fonttype": 42, "hatch.linewidth": 0.3, "hatch.color": "#000000",
        "figure.dpi": 150, "savefig.dpi": 300, "mathtext.default": "regular"})


def new_fig():
    return plt.figure(figsize=(FIG_W, FIG_H))


def panel_letter(fig, letter, x, y):
    fig.text(x, y, letter, fontsize=SZ_PANEL, fontweight="normal", ha="left", va="top")


def ec_class(ec):
    return "fresh" if ec <= 1500 else ("brackish" if ec <= 3000 else "saline")
