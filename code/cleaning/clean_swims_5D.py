"""
Stage 5D: fill elevation gaps from the local DEM, compute DEM slope, and add CHIRPS mean annual rainfall.
Input : cleaned_v4/swims_water_sources_cleaned_v4.csv    (never modified)
Output: cleaned_v5/                                     (new folder)

External rasters (found on this PC, read-only; edit the paths below if they move):
  DEM    D:\\Downloads\\hemed\\somalia_dem_3857.tif   ~1.2 km, EPSG:3857, includes sea-floor values.
         Validated against 6,663 field elevations: r=0.999, MAE 10 m, median |error| 3 m (see report).
  CHIRPS D:\\Downloads\\Somalia_Precipitation_Data_1981_2022\\chirps_somalia\\chirps_somalia_YYYY.nc (daily, 0.05 deg)

Rules
  E1  Elevation_final_m = Elevation_valid_m (field GPS) where present; else bilinear DEM value when the record has valid
      coordinates (Elevation_Source = 'dem_1km'); else blank.
  E2  DEM_Elevation_1km_m is added for every record with valid coordinates; ELEV_DEM_DISAGREE flags |field - DEM| > 200 m
      (field value is KEPT; flag only).
  E3  Slope_pct_dem1km: slope of the DEM (sea-floor values set to 0), ground spacing corrected for the Mercator scale factor.
      NOTE: ~1 km resolution -> regional slope, not site-scale slope.
  E4  CHIRPS_MeanAnnualPrecip_mm_1991_2020: mean over 1991-2020 of the annual sum of daily rainfall; cell nearest the point
      (3x3 nan-mean if that cell is masked).
Run:  python -I code/clean_swims_5D.py
"""
import hashlib, sys
from pathlib import Path
import numpy as np, pandas as pd, rasterio, xarray as xr
from pyproj import Transformer

ROOT = Path(__file__).resolve().parents[1]
V4 = ROOT / "cleaned_v4" / "swims_water_sources_cleaned_v4.csv"
OUT = ROOT / "cleaned_v5"; OUT.mkdir(exist_ok=True)
DEM = Path("NOT_INCLUDED_see_README")
CHIRPS_DIR = Path("NOT_INCLUDED_see_README")
YEARS = range(1991, 2021)
DISAGREE_M = 200


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


h_v4 = sha(V4)
df = pd.read_csv(V4, dtype=str, keep_default_na=False).replace("", np.nan)
v4_cols = list(df.columns)
la, lo = pd.to_numeric(df["Latitude_clean"], errors="coerce"), pd.to_numeric(df["Longitude_clean"], errors="coerce")
has = la.notna() & lo.notna()

# ---------------- DEM sampling + slope
with rasterio.open(DEM) as r:
    a = r.read(1).astype("float64"); res = r.res[0]; left, top = r.bounds.left, r.bounds.top; W, H = r.width, r.height
    tr = Transformer.from_crs(4326, r.crs, always_xy=True)
x, y = tr.transform(lo[has].values, la[has].values)
col, row = (np.asarray(x) - left) / res - .5, (top - np.asarray(y)) / res - .5
c0, r0 = np.floor(col).astype(int), np.floor(row).astype(int)
fc, fr = col - c0, row - r0
inside = (c0 >= 0) & (r0 >= 0) & (c0 < W - 1) & (r0 < H - 1)


def bilin(arr):
    out = np.full(len(c0), np.nan)
    c, rr, f1, f2 = c0[inside], r0[inside], fc[inside], fr[inside]
    out[inside] = (arr[rr, c] * (1 - f1) * (1 - f2) + arr[rr, c + 1] * f1 * (1 - f2) +
                   arr[rr + 1, c] * (1 - f1) * f2 + arr[rr + 1, c + 1] * f1 * f2)
    return out


dem_pt = bilin(a)
# slope on land-only surface; Mercator ground spacing = res * cos(lat)
land = np.where(a < 0, 0.0, a)
ys = top - (np.arange(H) + .5) * res
lat_rows = np.degrees(2 * np.arctan(np.exp(ys / 6378137.0)) - np.pi / 2)
sp = res * np.cos(np.radians(lat_rows))[:, None]
dzdy = np.gradient(land, axis=0) / sp
dzdx = np.gradient(land, axis=1) / sp
slope_pct = 100 * np.hypot(dzdx, dzdy)
slope_pt = bilin(slope_pct)

df["DEM_Elevation_1km_m"] = np.nan; df["Slope_pct_dem1km"] = np.nan
df.loc[has, "DEM_Elevation_1km_m"] = np.round(dem_pt, 1)
df.loc[has, "Slope_pct_dem1km"] = np.round(slope_pt, 2)

# ---------------- elevation merge
fe = pd.to_numeric(df["Elevation_valid_m"], errors="coerce")
dm = pd.to_numeric(df["DEM_Elevation_1km_m"], errors="coerce")
dm_use = dm.where(dm >= 0, 0.0)                 # coastal cells with tiny negative interpolation -> sea level
final = fe.copy(); src = pd.Series(np.where(fe.notna(), "field_gps", "none"), index=df.index)
fill = fe.isna() & dm.notna()
final[fill] = dm_use[fill]; src[fill] = "dem_1km"
df["Elevation_final_m"] = final; df["Elevation_final_Source"] = src
dis = fe.notna() & dm.notna() & ((fe - dm).abs() > DISAGREE_M)
flags = df["QC_Flags_v4"].fillna("")
flags = flags.where(~dis, flags + np.where(flags == "", "", ";") + "ELEV_DEM_DISAGREE")

# ---------------- CHIRPS
ann = []
files = [CHIRPS_DIR / f"chirps_somalia_{y}.nc" for y in YEARS]
for f in files:
    p = xr.open_dataset(f)["precip"]
    p = p.where(p >= 0)
    ann.append(p.sum("time", min_count=int(0.9 * p.sizes["time"])).values)
clim = np.nanmean(np.stack(ann), axis=0)
ref = xr.open_dataset(files[0]); lats, lons = ref.latitude.values, ref.longitude.values
ii = np.abs(lats[None, :] - la[has].values[:, None]).argmin(1); jj = np.abs(lons[None, :] - lo[has].values[:, None]).argmin(1)
vals = clim[ii, jj].copy()
for k in np.where(np.isnan(vals))[0]:
    win = clim[max(ii[k] - 1, 0):ii[k] + 2, max(jj[k] - 1, 0):jj[k] + 2]
    vals[k] = np.nanmean(win) if np.isfinite(win).any() else np.nan
df["CHIRPS_MeanAnnualPrecip_mm_1991_2020"] = np.nan
df.loc[has, "CHIRPS_MeanAnnualPrecip_mm_1991_2020"] = np.round(vals, 1)

df["QC_Flags_v5"] = flags.replace("", np.nan)
new = ["DEM_Elevation_1km_m", "Slope_pct_dem1km", "Elevation_final_m", "Elevation_final_Source", "CHIRPS_MeanAnnualPrecip_mm_1991_2020", "QC_Flags_v5"]
res_df = df[v4_cols + new]
res_df.to_csv(OUT / "swims_water_sources_cleaned_v5.csv", index=False, encoding="utf-8")
res_df[res_df["In_Groundwater_Scope"] == "1"].to_csv(OUT / "swims_groundwater_analysis_subset_v5.csv", index=False, encoding="utf-8")

# ---------------- provenance + verification
v = [f"INPUT v4 sha256 {h_v4[:16]}...", f"DEM {DEM} sha256 {sha(DEM)[:16]}... ({DEM.stat().st_size} bytes)",
     f"CHIRPS files {len(files)} ({YEARS[0]}-{YEARS[-1]}), total {sum(f.stat().st_size for f in files)} bytes", ""]
chk = lambda ok, msg: (v.append(("PASS  " if ok else "FAIL  ") + msg), ok)[1]
chk(sha(V4) == h_v4, "cleaned_v4 input unchanged")
rd = pd.read_csv(OUT / "swims_water_sources_cleaned_v5.csv", dtype=str, keep_default_na=False).replace("", np.nan)
base = pd.read_csv(V4, dtype=str, keep_default_na=False).replace("", np.nan)
chk(len(rd) == len(base) and rd["Id"].is_unique, f"{len(rd)} rows retained; Id unique")
chk(rd[[c for c in v4_cols if c != 'QC_Flags_v4']].equals(base[[c for c in v4_cols if c != 'QC_Flags_v4']]), "all v4 data columns identical")
ef = pd.to_numeric(rd["Elevation_final_m"], errors="coerce")
chk(bool(ef.dropna().between(0, 2500).all()), "Elevation_final_m within 0-2500 m")
chk(bool((pd.to_numeric(rd.loc[rd.Elevation_final_Source == 'field_gps', 'Elevation_final_m']) == pd.to_numeric(rd.loc[rd.Elevation_final_Source == 'field_gps', 'Elevation_valid_m'])).all()), "field-derived values identical to Elevation_valid_m")
chk(int((rd.Elevation_final_Source == 'dem_1km').sum()) == int(fill.sum()), "DEM-filled count matches logic")
chk(bool(has.sum() == rd.DEM_Elevation_1km_m.notna().sum()), "DEM value for every record with valid coordinates")
pr = pd.to_numeric(rd.CHIRPS_MeanAnnualPrecip_mm_1991_2020, errors="coerce")
chk(bool(pr.dropna().between(0, 3000).all()), "CHIRPS annual rainfall in 0-3000 mm")
sc = rd[rd.In_Groundwater_Scope == "1"]
v.append("\nElevation_final_Source (all records): " + str(rd.Elevation_final_Source.value_counts().to_dict()))
v.append("Elevation_final_Source (in scope):    " + str(sc.Elevation_final_Source.value_counts().to_dict()))
v.append(f"Usable final elevation in scope: {int(pd.to_numeric(sc.Elevation_final_m).notna().sum())} / {len(sc)}")
v.append(f"ELEV_DEM_DISAGREE flagged (field kept): {int(dis.sum())}")
v.append("Slope_pct_dem1km quantiles (p50/p90/p99/max): " + str(pd.to_numeric(rd.Slope_pct_dem1km).quantile([.5, .9, .99, 1]).round(2).tolist()))
v.append("CHIRPS annual mm quantiles (min/p10/p50/p90/max): " + str(pr.quantile([0, .1, .5, .9, 1]).round(0).tolist()) + f"; missing among coords: {int(pr.isna().sum() - (~has).sum())}")
# old grid precipitation vs CHIRPS (for the register)
mm = pd.read_csv(ROOT / "cleaned_data_used" / "somalia_groundwater_master_analytic_dataset.csv")
j = mm[["Source_ID", "Annual_Precipitation_mm"]].merge(rd[["Id", "CHIRPS_MeanAnnualPrecip_mm_1991_2020"]].assign(Id=lambda t: pd.to_numeric(t.Id)), left_on="Source_ID", right_on="Id")
j["c"] = pd.to_numeric(j.CHIRPS_MeanAnnualPrecip_mm_1991_2020)
v.append(f"Old grid Annual_Precipitation_mm vs CHIRPS: r={j.Annual_Precipitation_mm.corr(j.c):.3f}, median diff={np.nanmedian(j.Annual_Precipitation_mm - j.c):.0f} mm")
# landmark sanity
L = {"Hargeisa": (9.56, 44.06), "Berbera": (10.44, 45.01), "Bosaso": (11.28, 49.18), "Mogadishu": (2.05, 45.34), "Baidoa": (3.12, 43.65), "Galkayo": (6.77, 47.43)}
for k, (a_, b_) in L.items():
    w = rd[(np.hypot(pd.to_numeric(rd.Latitude_clean) - a_, pd.to_numeric(rd.Longitude_clean) - b_) < 0.1)]
    v.append(f"   {k:10s} CHIRPS median {pd.to_numeric(w.CHIRPS_MeanAnnualPrecip_mm_1991_2020).median():5.0f} mm   (n={len(w)})")
(OUT / "verification_report_5D.txt").write_text("\n".join(v), encoding="utf-8")
print("\n".join(v))
if any(x.startswith("FAIL") for x in v):
    sys.exit("verification failed")
