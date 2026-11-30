"""
Reviewer round: revised Figure 1 (larger panels, scale bar, north arrow, place names, neighbouring countries; Reviewer 2 minor comment 4)
and Figure 2 (boreholes per unit panel; common curve refitted without U-M boreholes in panel A; Reviewer 2 minor comment 5).
Reuses the helpers of 14_build_items_v2.py. Writes rq1_v2/outputs/figures_revision/{png,pdf}/Figure_1 and Figure_2; earlier figures are untouched.
"""
import shutil
from pathlib import Path
src = (Path(__file__).with_name("14_build_items_v2.py")).read_text(encoding="utf-8")
exec(compile(src.split("# ====================================================================== tables")[0].replace("__file__", repr(str(Path(__file__).with_name("14_build_items_v2.py")))), "helpers", "exec"))
FR = OUT / "figures_revision"
for e in ("png", "pdf"): (FR / e).mkdir(parents=True, exist_ok=True)
def save(fig, name):
    fig.savefig(FR / "pdf" / f"{name}.pdf"); fig.savefig(FR / "png" / f"{name}.png", dpi=300); plt.close(fig)

# ======================================================================== Figure 1
nb = gpd.read_file(NE); nb = nb[nb["NAME"].isin(["Ethiopia", "Kenya", "Djibouti"])]
CITIES = [("Hargeisa", 44.065, 9.560, "left"), ("Bosaso", 49.182, 11.284, "left"), ("Garowe", 48.484, 8.406, "left"), ("Galkayo", 47.430, 6.769, "left"),
          ("Beledweyne", 45.203, 4.736, "right"), ("Baidoa", 43.650, 3.114, "right"), ("Mogadishu", 45.318, 2.046, "left"), ("Kismayo", 42.545, -0.358, "left")]
def sgroup(s):
    if s.startswith("No survey tag"): return "none"
    if s.endswith("BHS"): return "BHS"
    if s.endswith("WSS_NATl"): return "NAT"
    return "other"
a["sg"] = a.survey.map(sgroup); n_s = a.sg.value_counts()
SURV = [("none", "No survey tag", "#6E6E6E", "s"), ("NAT", "WSS_NATl", "#CC79A7", "^"), ("other", "Other 7 surveys", "#56B4E9", "D"), ("BHS", "BHS", "#009E73", "o")]
q1, q3 = 105, 206; a["dg"] = np.where(a.depth <= q1, 0, np.where(a.depth <= q3, 1, 2)); n_d = a.dg.value_counts()
DEP = [(0, f"≤ {q1} m", "#BCA9DB"), (1, f"{q1} to {q3} m", "#8856A7"), (2, f"> {q3} m", "#3F007D")]

def base_map(ax, letter_ax=False):
    nb.plot(ax=ax, color="#F2F2F2", edgecolor=C["mgrey"], linewidth=0.3, zorder=0); outline(ax)
    ax.text(43.0, 7.6, "ETHIOPIA", fontsize=5.5, color=C["mgrey"], ha="center", va="center", zorder=1)
    ax.text(41.15, 0.6, "KENYA", fontsize=5.5, color=C["mgrey"], ha="center", va="center", rotation=90, zorder=1)
    ax.text(48.3, 12.0, "Gulf of Aden", fontsize=5.5, color=C["grey"], style="italic", ha="center", va="center")
    ax.text(49.6, 3.4, "Indian\nOcean", fontsize=5.5, color=C["grey"], style="italic", ha="center", va="center")
    for nm, x, y, side in CITIES:
        ax.plot(x, y, marker="s", markersize=2.2, color=C["black"], zorder=6)
        t = ax.text(x + (0.18 if side == "left" else -0.18), y, nm, fontsize=5.3, ha="left" if side == "left" else "right", va="center", zorder=6)
        t.set_path_effects([pe.withStroke(linewidth=1.4, foreground="white")])
    # scale bar, 200 km at the latitude of the bar
    lat0 = -1.1; x0 = 46.6; dl = 200 / (111.32 * np.cos(np.deg2rad(lat0)))
    ax.plot([x0, x0 + dl / 2], [lat0, lat0], color=C["black"], linewidth=2.2, solid_capstyle="butt", zorder=6); ax.plot([x0 + dl / 2, x0 + dl], [lat0, lat0], color="white", linewidth=2.2, solid_capstyle="butt", zorder=6)
    ax.plot([x0, x0 + dl], [lat0, lat0], color=C["black"], linewidth=0.3, zorder=7)
    for xx, lab in ((x0, "0"), (x0 + dl, "200 km")): ax.text(xx, lat0 + 0.35, lab, fontsize=5.3, ha="center", va="bottom")
    # north arrow
    ax.annotate("", xy=(41.6, 11.9), xytext=(41.6, 10.6), arrowprops=dict(arrowstyle="-|>", color=C["black"], linewidth=0.8, mutation_scale=7))
    ax.text(41.6, 11.95, "N", fontsize=7, ha="center", va="bottom")

FW, FH = 7.2, 4.55; fig = plt.figure(figsize=(FW, FH)); PW, PH, PB = 2.28, 3.10, 1.25; lefts = [0.48, 2.79, 4.86]
axes = [fig.add_axes([l / FW, PB / FH, PW / FW, PH / FH]) for l in lefts]
mk = dict(s=6, linewidths=0.2, edgecolors="white", alpha=0.9, zorder=3)
LEG = dict(loc="upper center", bbox_to_anchor=(0.5, -0.15), frameon=False, handletextpad=0.4, labelspacing=0.5, fontsize=S.SZ_LEGEND, borderaxespad=0)
def handle(color, marker, label): return Line2D([], [], marker=marker, linestyle="", markersize=4, color=color, markeredgecolor="white", markeredgewidth=0.2, label=label)
ax = axes[0]; base_map(ax); hg.boundary.plot(ax=ax, color=C["lgrey"], linewidth=0.25)
hgp = hg.to_crs(32638); hgp["area"] = hgp.area; hgp["code"] = hg.SomHGComb.values
for code, g in hgp.groupby("code"):
    if code not in units: continue
    big = g.loc[g.area.idxmax()]; pt = gpd.GeoSeries([big.geometry.representative_point()], crs=32638).to_crs(4326).iloc[0]
    tx = ax.text(pt.x, pt.y, code, fontsize=S.SZ_LABEL, ha="center", va="center", color=C["purple"], zorder=5); tx.set_path_effects([pe.withStroke(linewidth=1.6, foreground="white")])
for k, lab, m in S.EC_CLASSES:
    sel = a.ec.map(S.ec_class) == k; ax.scatter(a.lon[sel], a.lat[sel], marker=m, color=C[k], **mk)
map_axes(ax); ax.legend(handles=[handle(C[k], m, lab) for k, lab, m in S.EC_CLASSES] + [Line2D([], [], color=C["lgrey"], linewidth=0.6, label="Hydrogeological unit boundary"), Line2D([], [], marker="s", linestyle="", markersize=2.5, color=C["black"], label="Town")], **LEG)
ax = axes[1]; base_map(ax)
for g, lab, col, m in SURV:
    sel = a.sg == g; ax.scatter(a.lon[sel], a.lat[sel], marker=m, color=col, **mk)
map_axes(ax, latlab=False); ax.legend(handles=[handle(col, m, f"{lab} (n = {n_s[g]:,})") for g, lab, col, m in SURV], **LEG)
ax = axes[2]; base_map(ax)
for g, lab, col in DEP:
    sel = a.dg == g; ax.scatter(a.lon[sel], a.lat[sel], marker="o", color=col, **mk)
map_axes(ax, latlab=False); ax.legend(handles=[handle(col, "o", f"{lab} (n = {n_d[g]:,})") for g, lab, col in DEP], **LEG)
for ax in axes: ax.set_xlim(40.8, 51.6); ax.set_ylim(-1.8, 12.4)
for letter, l in zip("ABC", lefts): S.panel_letter(fig, letter, (l - 0.02) / FW if letter == "A" else (l - 0.05) / FW, 0.995)
save(fig, "Figure_1")

# ======================================================================== Figure 2
cc = pd.read_csv(W / "m2_common_curve.csv"); cu = pd.read_csv(W / "m3c_unit_curves.csv"); um = pd.read_csv(W / "reviewer_round/common_curve_with_without_UM.csv"); um = um[um.scenario == "Excluding U-M boreholes"]
nu = a.unit.value_counts(); fig = S.new_fig(); n = len(units)
axA = fig.add_axes([0.085, 0.66, 0.40, 0.30]); axA.set_xscale("log"); axA.set_yscale("log"); axA.fill_between(cc.depth, cc.lo, cc.hi, color=C["lgrey"], alpha=0.8, linewidth=0, zorder=1)
axA.plot(cc.depth, cc.ratio, color=C["black"], linewidth=0.9, zorder=3); axA.plot(um.depth, um.ratio, color=C["fresh"], linestyle=(0, (2, 1.2)), linewidth=0.9, zorder=4)
axA.axhline(1, color=C["black"], linestyle=(0, (1, 2)), linewidth=0.4)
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
    ax.text(0.04, 0.96, f"{u}\nn = {nu[u]:,}", transform=ax.transAxes, fontsize=S.SZ_LABEL, va="top", ha="left", linespacing=1.3)
    if i > 0: ax.set_yticklabels([])
fig.text(0.5, 0.045, "Borehole depth (m)", ha="center", va="center", fontsize=S.SZ_AXIS); fig.text(0.012, (B + T) / 2, "EC ratio (vs median depth)", rotation=90, ha="center", va="center", fontsize=S.SZ_AXIS)
S.panel_letter(fig, "A", 0.0, 0.995); S.panel_letter(fig, "B", 0.0, T + 0.07)
h = [Line2D([], [], color=C["black"], linewidth=0.9, label="Posterior median"), Patch(facecolor=C["lgrey"], label="95% credible band"),
     Line2D([], [], color=C["fresh"], linestyle=(0, (2, 1.2)), linewidth=0.9, label=f"Refitted without U-M boreholes, n = {len(a) - nu['U-M']:,} (panel A)"),
     Line2D([], [], color=C["black"], linestyle=(0, (4, 2)), linewidth=0.8, label="Common smooth, re-referenced (panel B)"),
     Line2D([], [], color=C["grey"], linestyle=(0, (3, 2)), linewidth=0.4, label=f"Reference depths {Q1:.0f} m and {Q3:.0f} m (panel A)")]
fig.legend(handles=h, loc="upper right", bbox_to_anchor=(0.99, 0.96), frameon=False, labelspacing=0.5); save(fig, "Figure_2")
print("figures written to", FR, "| unit n:", nu.to_dict())
