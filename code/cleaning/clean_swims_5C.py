"""
Stage 5C: validated site elevation from field measurements (no external data, nothing overwritten).
Input : cleaned_v3/swims_water_sources_cleaned_v3.csv   (never modified)
Output: cleaned_v4/                                    (new folder)

Why: the master dataset's DEM_Elevation_m is the nearest 0.2-degree grid-node value and fails validation
(see cleaned_v3/elevation_validation_report.txt). Field elevations pass (smooth, match landmarks).

Rules for Elevation_valid_m (field elevation, metres a.s.l.):
  V1  missing                          -> blank,                   Elevation_QC = 'missing'
  V2  < 0  or  > 2500 (Somalia max ~2,416 m) -> blank,            'invalid_range'
  V3  == 0 : kept only if >=3 neighbours (<=0.05 deg ~ 5.5 km, own record excluded) have median <= 50 m
             (consistent with a coastal/sea-level site); otherwise treated as an unrecorded placeholder -> blank, 'zero_unverified'
  V4  otherwise kept; if >=3 neighbours exist and |value - neighbour median| > 200 m -> kept but flagged 'neighbour_outlier'
Run:  python -I code/clean_swims_5C.py
"""
import hashlib, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
V3 = ROOT / "cleaned_v3" / "swims_water_sources_cleaned_v3.csv"
OUT = ROOT / "cleaned_v4"
OUT.mkdir(exist_ok=True)
NEIGH_DEG, MIN_NEIGH, ZERO_MAX, OUTLIER_M, ELEV_MAX = 0.05, 3, 50, 200, 2500


def sha(p):
    h = hashlib.sha256(); h.update(Path(p).read_bytes()); return h.hexdigest()


h0 = sha(V3)
df = pd.read_csv(V3, dtype=str, keep_default_na=False).replace("", np.nan)
v3_cols = list(df.columns)
ecol = [c for c in df.columns if c.startswith("Enter Elevation")][0]
fe = pd.to_numeric(df[ecol], errors="coerce")
la, lo = pd.to_numeric(df["Latitude_clean"], errors="coerce"), pd.to_numeric(df["Longitude_clean"], errors="coerce")

# neighbour medians use only plausible, non-zero field elevations (reference set)
ref = fe.between(1, ELEV_MAX) & la.notna() & lo.notna()
ref_idx = df.index[ref]
tree = cKDTree(np.c_[la[ref_idx], lo[ref_idx]])
neigh_med = pd.Series(np.nan, index=df.index); neigh_n = pd.Series(0, index=df.index)
has_xy = la.notna() & lo.notna()
for i in df.index[has_xy]:
    nb = [ref_idx[k] for k in tree.query_ball_point([la[i], lo[i]], NEIGH_DEG) if ref_idx[k] != i]
    neigh_n[i] = len(nb)
    if len(nb) >= MIN_NEIGH:
        neigh_med[i] = np.median(fe[nb])

val = fe.copy()
qc = pd.Series("ok", index=df.index)
qc[fe.isna()] = "missing"
bad = fe.notna() & ((fe < 0) | (fe > ELEV_MAX)); qc[bad] = "invalid_range"; val[bad] = np.nan
z = fe == 0
z_ok = z & (neigh_med <= ZERO_MAX)
qc[z & ~z_ok] = "zero_unverified"; val[z & ~z_ok] = np.nan
qc[z_ok] = "zero_verified_sea_level"
out_ = fe.between(1, ELEV_MAX) & ((fe - neigh_med).abs() > OUTLIER_M)
qc[out_] = "neighbour_outlier"            # kept, flagged
df["Elevation_valid_m"] = val
df["Elevation_QC"] = qc
df["Elevation_Source"] = np.where(val.notna(), "field_gps", "none")

flags = df["QC_Flags_v3"].fillna("")
for name, m in [("ELEV_INVALID_RANGE", qc == "invalid_range"), ("ELEV_ZERO_UNVERIFIED", qc == "zero_unverified"),
                ("ELEV_NEIGHBOUR_OUTLIER", qc == "neighbour_outlier")]:
    flags = flags.where(~m, flags + np.where(flags == "", "", ";") + name)
df["QC_Flags_v4"] = flags.replace("", np.nan)

new_cols = ["Elevation_valid_m", "Elevation_QC", "Elevation_Source", "QC_Flags_v4"]
res = df[v3_cols + new_cols]
res.to_csv(OUT / "swims_water_sources_cleaned_v4.csv", index=False, encoding="utf-8")
res[res["In_Groundwater_Scope"] == "1"].to_csv(OUT / "swims_groundwater_analysis_subset_v4.csv", index=False, encoding="utf-8")

# register of derived columns that must not be used as-is
reg = pd.DataFrame([
    ("DEM_Elevation_m", "master dataset", "DO NOT USE", "Equals nearest 0.2-degree grid node; r=0.50 vs field elevation; 1,063 m at Bosaso. Use Elevation_valid_m."),
    ("Topographic_Slope_pct", "master dataset", "DO NOT USE", "Same grid node; max 8%, implausibly smooth; probably derived from the invalid elevation surface. Recompute from a real DEM."),
    ("GWPI_Score / GWPI_Potential_Category", "master dataset", "DO NOT USE until recomputed", "Correlates with grid elevation (-0.46) and slope (-0.63); formula/weights undocumented."),
    ("Annual_Precipitation_mm", "master dataset", "UNVERIFIED", "Same 22 km grid node; needs source documentation and validation."),
    ("Dist_to_River_km, Dist_to_Coast_km", "master dataset", "UNVERIFIED (plausible)", "Site-specific; passed spot checks only."),
    ("Decadal_* / Peak_* / Drought_Response_Lag_Months", "master dataset", "ZONE-LEVEL ONLY", "Four distinct values (one per macro-zone); not independent per well."),
], columns=["column", "dataset", "status", "reason"])
reg.to_csv(OUT / "derived_column_validity_register.csv", index=False)

# verification
v = []
chk = lambda ok, msg: (v.append(("PASS  " if ok else "FAIL  ") + msg), ok)[1]
chk(sha(V3) == h0, "cleaned_v3 input unchanged")
rd = pd.read_csv(OUT / "swims_water_sources_cleaned_v4.csv", dtype=str, keep_default_na=False).replace("", np.nan)
base = pd.read_csv(V3, dtype=str, keep_default_na=False).replace("", np.nan)
chk(len(rd) == len(base) and rd["Id"].is_unique, f"{len(rd)} rows retained; Id unique")
chk(rd[v3_cols].equals(base[v3_cols]), "all v3 columns identical (original elevation column untouched)")
ev = pd.to_numeric(rd["Elevation_valid_m"], errors="coerce")
chk(bool(ev.dropna().between(0, ELEV_MAX).all()), f"all Elevation_valid_m values within 0-{ELEV_MAX} m")
chk(bool((rd["Elevation_valid_m"].notna() == (rd["Elevation_Source"] == "field_gps")).all()), "Elevation_Source consistent with value presence")
chk(int(qc.isin(["ok", "missing", "invalid_range", "zero_unverified", "zero_verified_sea_level", "neighbour_outlier"]).sum()) == len(df), "every record has an Elevation_QC")
chk(bool((ev.dropna() == pd.to_numeric(rd.loc[ev.notna(), ecol])).all()), "kept values identical to the original field elevation")
v.append("\nElevation_QC counts (all 8,257 records): " + str(rd["Elevation_QC"].value_counts().to_dict()))
sc = rd[rd.In_Groundwater_Scope == "1"]
v.append("In groundwater scope (7,124): " + str(sc["Elevation_QC"].value_counts().to_dict()))
v.append(f"Usable elevation in scope: {int(sc.Elevation_valid_m.notna().sum())} / {len(sc)}  ({sc.Elevation_valid_m.notna().mean()*100:.1f}%)")
v.append(f"Records still needing an external DEM (in scope, missing/invalid/zero_unverified, with valid coordinates): "
         f"{int((sc.Elevation_valid_m.isna() & sc.Latitude_clean.notna()).sum())}")
(OUT / "verification_report_5C.txt").write_text("\n".join(v), encoding="utf-8")
print("\n".join(v))
if any(x.startswith("FAIL") for x in v):
    sys.exit("verification failed")
