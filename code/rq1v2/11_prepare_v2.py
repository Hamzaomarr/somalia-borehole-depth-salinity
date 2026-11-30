"""
RQ1 re-analysis (v2), step 1: analysis table from RQ1_data_package_v2.
  * district in the model = district_harmonised (v1 district kept as district_v1 for a sensitivity scenario)
  * same 1,754 boreholes, same covariates, same standardisation, same reference depths as the first pass
  * repeated spatial block cross-validation: 5 partitions (rep 1 = the original folds; reps 2-5 = new seeded random assignments of the same 50 km blocks)
  * distance to the nearest hydrogeological CLASS boundary (polygons dissolved by class code) for a boundary-exclusion scenario
Outputs: rq1_v2/work/analytic_v2.csv, design.json (copied), prep_summary.json
"""
import json, shutil
from pathlib import Path
import numpy as np, pandas as pd, geopandas as gpd
from shapely.ops import unary_union

ROOT = Path(__file__).resolve().parents[2]; PK = ROOT / "RQ1_data_package_v2"; W = ROOT / "rq1_v2/work"; W.mkdir(parents=True, exist_ok=True)
v = pd.read_csv(PK / "rq1_analytic_dataset.csv")
old = pd.read_csv(ROOT / "rq1_work/analytic.csv")                       # first-pass table, used only to confirm identical sample/ordering of variables
des = json.load(open(ROOT / "rq1_work/design.json")); shutil.copy2(ROOT / "rq1_work/design.json", W / "design.json")
a = pd.DataFrame({"Id": v.swims_id, "Site_ID": v.site_id, "lat": v.latitude, "lon": v.longitude, "x_km": v.utm38n_easting_km, "y_km": v.utm38n_northing_km,
                  "ec": v.ec_uS_cm, "logec": v.log_ec, "depth": v.borehole_depth_m, "ld": v.log_depth, "unit": v.hydrogeology_unit_pooled, "GWPIin_HG_Code": v.hydrogeology_class_code,
                  "survey": v.survey_campaign, "district": v.district_harmonised, "district_v1": v.district, "Region": v.region, "elev": v.elevation_m, "rain": v.chirps_mean_annual_rain_mm_1991_2020,
                  "coast": v.dist_to_coast_km, "river": v.dist_to_river_km, "z_elev": v.z_elevation, "z_rain": v.z_log_rain, "z_coast": v.z_dist_coast, "z_river": v.z_log_dist_river,
                  "block": v.spatial_block, "fold": v.cv_fold, "Inspection_Date_ISO": v.inspection_date})
for c in [c for c in v.columns if c.startswith("flag_") or c in ("hg_assignment_method",)]: a[c] = v[c]
# the sample and covariates must equal the first pass
m = a.merge(old, on="Id", suffixes=("", "_old")); assert len(m) == 1754
for c in ["ec", "depth", "z_elev", "z_rain", "z_coast", "z_river", "lat", "lon"]: assert np.allclose(m[c], m[c + "_old"]), c
assert (m.unit.astype(str) == m.unit_old.astype(str)).all() and (m.fold == m.fold_old).all()
print("sample, covariates, units and folds identical to the first pass; districts:", a.district_v1.nunique(), "->", a.district.nunique())

# repeated spatial block partitions (same 50 km blocks, different random assignment to 4 folds)
K, blocks = 4, a.block.value_counts()
a["fold_rep1"] = a.fold
def partition(seed):
    rng = np.random.default_rng(seed); names = list(blocks.index); rng.shuffle(names); names.sort(key=lambda b: -blocks[b]); load = np.zeros(K); fo = {}
    for b in names:
        k = int(load.argmin()); fo[b] = k; load[k] += blocks[b]
    return a.block.map(fo) + 1
for rep in range(2, 6):
    seed = 100 * rep
    while True:                       # accept a partition only if every unit has >= 2 boreholes in every fold and it differs from rep 1
        f = partition(seed)
        if pd.crosstab(a.unit, f).values.min() >= 2 and (f != a.fold_rep1).mean() > 0.2: break
        seed += 1
    a[f"fold_rep{rep}"] = f; print(f"rep {rep}: accepted seed {seed}")
for rep in range(1, 6):
    cnt = pd.crosstab(a.unit, a[f"fold_rep{rep}"]); print(f"rep {rep}: fold sizes {a[f'fold_rep{rep}'].value_counts().sort_index().tolist()}, every unit present in every fold: {bool((cnt > 0).all().all())}, min unit-fold count {int(cnt.values.min())}")
print("repetitions differ from rep 1:", [float((a[f"fold_rep{r}"] != a.fold_rep1).mean().round(2)) for r in range(2, 6)])

# distance to the nearest class boundary
hg = gpd.read_file(PK / "layers/hydrogeology_BGS_Africa_Groundwater_Atlas_Somalia/Somalia_HG.shp").to_crs(32638)
hg["geometry"] = hg.geometry.make_valid()
diss = hg.dissolve(by="SomHGComb"); bd = unary_union(diss.boundary.values)
pts = gpd.GeoSeries(gpd.points_from_xy(a.lon, a.lat), crs=4326).to_crs(32638)
a["dist_to_class_boundary_km"] = (pts.distance(bd) / 1000).round(3)
print("share within 5 / 10 km of a CLASS boundary (polygons dissolved by class): %.0f%% / %.0f%%" % ((a.dist_to_class_boundary_km < 5).mean() * 100, (a.dist_to_class_boundary_km < 10).mean() * 100))
a.to_csv(W / "analytic_v2.csv", index=False)
json.dump({"n": len(a), "districts_v1": int(a.district_v1.nunique()), "districts_harmonised": int(a.district.nunique())}, open(W / "prep_summary.json", "w"))
print("saved", W / "analytic_v2.csv", a.shape)
