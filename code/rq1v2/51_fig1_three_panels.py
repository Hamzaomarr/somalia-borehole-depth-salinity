"""Figure 1 with three maps of the 1,754 boreholes: A electrical conductivity class (the former Figure 1), B survey campaign, C borehole depth.

Re-uses the data and map helpers of 14_build_items_v2.py (same approach as 23_round3_items.py). The previous single-panel figure is kept as
Figure_1_v1.{png,pdf} in the same folders.
"""
import shutil
from pathlib import Path
src = (Path(__file__).with_name("14_build_items_v2.py")).read_text(encoding="utf-8")
exec(compile(src.split("# ====================================================================== tables")[0].replace("__file__", repr(str(Path(__file__).with_name("14_build_items_v2.py")))), "helpers", "exec"))

for ext in ("png", "pdf"):
    f = OUT / "figures" / ext / f"Figure_1.{ext}"; b = OUT / "figures" / ext / f"Figure_1_v1.{ext}"
    if f.exists() and not b.exists():
        shutil.copy2(f, b)

# ---------------------------------------------------------------- groups
# survey groups: the three largest are shown on their own, the other 7 campaigns are pooled
def sgroup(s):
    if s.startswith("No survey tag"): return "none"
    if s.endswith("BHS"): return "BHS"
    if s.endswith("WSS_NATl"): return "NAT"
    return "other"
a["sg"] = a.survey.map(sgroup)
SURV = [("none", "No survey tag", "#6E6E6E", "s"), ("NAT", "WSS_NATl", "#CC79A7", "^"), ("other", "Other 7 surveys", "#56B4E9", "D"), ("BHS", "BHS", "#009E73", "o")]   # drawn in this order, largest group first so the smaller groups stay visible on top
n_s = a.sg.value_counts()
q1, q3 = 105, 206                                                          # reference depths used throughout (25th and 75th percentiles)
a["dg"] = np.where(a.depth <= q1, 0, np.where(a.depth <= q3, 1, 2))
DEP = [(0, f"≤ {q1} m", "#BCA9DB"), (1, f"{q1} to {q3} m", "#8856A7"), (2, f"> {q3} m", "#3F007D")]
n_d = a.dg.value_counts()

# ---------------------------------------------------------------- layout (inches on a 7.0 x 4.2 canvas)
FW, FH = 7.0, 4.2
fig = plt.figure(figsize=(FW, FH))
PW, PH, PB = 2.0, 2.6, 1.25
lefts = [0.52, 2.70, 4.88]
axes = [fig.add_axes([l / FW, PB / FH, PW / FW, PH / FH]) for l in lefts]
mk = dict(s=5, linewidths=0.2, edgecolors="white", alpha=0.9, zorder=3)
LEG = dict(loc="upper center", bbox_to_anchor=(0.5, -0.17), frameon=False, handletextpad=0.4, labelspacing=0.5, fontsize=S.SZ_LEGEND, borderaxespad=0)


def handle(color, marker, label):
    return Line2D([], [], marker=marker, linestyle="", markersize=4, color=color, markeredgecolor="white", markeredgewidth=0.2, label=label)


# A: EC class, hydrogeological units (as in the previous Figure 1)
ax = axes[0]
hg.boundary.plot(ax=ax, color=C["lgrey"], linewidth=0.25); outline(ax)
hgp = hg.to_crs(32638); hgp["area"] = hgp.area; hgp["code"] = hg.SomHGComb.values
for code, g in hgp.groupby("code"):
    if code not in units: continue
    big = g.loc[g.area.idxmax()]; pt = gpd.GeoSeries([big.geometry.representative_point()], crs=32638).to_crs(4326).iloc[0]
    tx = ax.text(pt.x, pt.y, code, fontsize=S.SZ_LABEL, ha="center", va="center", color=C["black"], zorder=5); tx.set_path_effects([pe.withStroke(linewidth=1.6, foreground="white")])
for k, lab, m in S.EC_CLASSES:
    sel = a.ec.map(S.ec_class) == k; ax.scatter(a.lon[sel], a.lat[sel], marker=m, color=C[k], **mk)
map_axes(ax)
ax.legend(handles=[handle(C[k], m, lab) for k, lab, m in S.EC_CLASSES] + [Line2D([], [], color=C["lgrey"], linewidth=0.6, label="Hydrogeological unit boundary")], **LEG)

# B: survey campaign
ax = axes[1]; outline(ax)
for g, lab, col, m in SURV:
    sel = a.sg == g; ax.scatter(a.lon[sel], a.lat[sel], marker=m, color=col, **mk)
map_axes(ax, latlab=False)
ax.legend(handles=[handle(col, m, f"{lab} (n = {n_s[g]:,})") for g, lab, col, m in SURV], **LEG)

# C: borehole depth
ax = axes[2]; outline(ax)
for g, lab, col in DEP:
    sel = a.dg == g; ax.scatter(a.lon[sel], a.lat[sel], marker="o", color=col, **mk)
map_axes(ax, latlab=False)
ax.legend(handles=[handle(col, "o", f"{lab} (n = {n_d[g]:,})") for g, lab, col in DEP], **LEG)

for letter, l in zip("ABC", lefts):
    S.panel_letter(fig, letter, (l - 0.02) / FW if letter == "A" else (l - 0.05) / FW, 0.995)
for ext, kw in (("pdf", {}), ("png", {"dpi": 300})):
    fig.savefig(OUT / "figures" / ext / f"Figure_1.{ext}", **kw)
plt.close(fig)
print("groups B:", dict(n_s), "| groups C:", dict(n_d))
