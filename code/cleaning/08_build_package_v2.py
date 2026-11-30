"""
Build RQ1_data_package_v2/ from RQ1_data_package/ (v1 is never modified).
Safe rules only (authorised):
  R1  district_harmonised  (underscores/spaces/case only; transliteration variants and look-alike districts are NOT merged)
  R2  hg_assignment_method + distance to polygon (documents the nearest-polygon fallback)
  R3  review flags (flag only; no record is deleted or edited)
  R4  documentation: dictionary, README, change log, inspection report
All original columns are left exactly as in v1; new columns are appended.
"""
import difflib, hashlib, re, shutil
from pathlib import Path
import numpy as np, pandas as pd, geopandas as gpd
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[2]; V1 = ROOT / "RQ1_data_package"; V2 = ROOT / "RQ1_data_package_v2"
assert not V2.exists(), "v2 already exists; refusing to overwrite"
shutil.copytree(V1, V2)
d = pd.read_csv(V1 / "rq1_analytic_dataset.csv"); orig_cols = list(d.columns)
raw = pd.read_csv(ROOT / "original_raw_data/swims_somalia_water_sources_raw.csv", dtype=str, keep_default_na=False)
changelog = []
def log(rule, cols, n, desc): changelog.append(dict(rule=rule, new_columns=cols, records_affected=int(n), description=desc, original_columns_changed="none"))

# ---------------------------------------------------------------- R1 district harmonisation
d["district_raw"] = raw.iloc[d.raw_row_index.values - 1].District.str.strip().values
key = d.district_raw.map(lambda s: re.sub(r"\s+", " ", re.sub(r"[_\s]+", " ", s)).strip().lower())
canon = key.map(lambda k: k.title())
d["district_harmonised"] = canon
groups = d.groupby(key).district_raw.agg(lambda s: sorted(set(s))); merged = groups[groups.map(len) > 1]
changed = int((d.district_raw != d.district_harmonised).sum())
print(f"district levels: raw {d.district_raw.nunique()} -> package(v1) {d.district.nunique()} -> harmonised {d.district_harmonised.nunique()}")
print("groups of raw spellings merged by the rule:", merged.to_dict())
odd = sorted({n for n in d.district_harmonised if not re.fullmatch(r"[A-Za-z ]+", n)}); print("harmonised names with characters other than letters/spaces:", odd)
log("R1", "district_raw, district_harmonised", changed, "Replace underscores by spaces, collapse spaces, Title Case. Merges only spellings identical after this normalisation; original strings kept in district_raw; v1 column district untouched.")
# alias candidates needing a human/gazetteer decision
names = sorted(d.district_harmonised.unique()); reg = d.groupby("district_harmonised").region.agg(lambda s: "; ".join(f"{k}:{v}" for k, v in s.value_counts().items()))
cand = []
for i, a in enumerate(names):
    for b in names[i + 1:]:
        r = difflib.SequenceMatcher(None, re.sub(r"[^a-z]", "", a.lower()), re.sub(r"[^a-z]", "", b.lower())).ratio()
        if r >= 0.8: cand.append(dict(name_a=a, name_b=b, similarity=round(r, 2), regions_a=reg[a], regions_b=reg[b], n_a=int((d.district_harmonised == a).sum()), n_b=int((d.district_harmonised == b).sum())))
cand = pd.DataFrame(cand)
cand["recommendation"] = np.where(cand.regions_a.str.split(":").str[0] != cand.regions_b.str.split(":").str[0], "DO NOT MERGE: different regions in the data; confirm with a gazetteer", "possible transliteration variant: confirm with a gazetteer before merging")
cand.to_csv(V2 / "documentation/district_alias_candidates_NOT_merged.csv", index=False); print("alias candidates (not merged):\n", cand.to_string(index=False))

# ---------------------------------------------------------------- R2 hydrogeology assignment method
hg = gpd.read_file(V1 / "layers/hydrogeology_BGS_Africa_Groundwater_Atlas_Somalia/Somalia_HG.shp")
pts = gpd.GeoDataFrame({"i": np.arange(len(d))}, geometry=gpd.points_from_xy(d.longitude, d.latitude), crs=4326)
w = gpd.sjoin(pts, hg[["SomHGComb", "geometry"]], how="left", predicate="within").drop_duplicates("i").set_index("i")
method = np.where(w.SomHGComb.notna(), "within_polygon", "nearest_polygon_within_10km"); dist = np.zeros(len(d))
um = w.SomHGComb.isna().values
if um.any():
    hp = hg.to_crs(32638); pp = pts[um].to_crs(32638)
    nn = gpd.sjoin_nearest(pp, hp[["SomHGComb", "geometry"]], how="left", distance_col="dkm").drop_duplicates("i").set_index("i")
    dist[um] = nn.dkm.reindex(np.where(um)[0]).values / 1000
    assert (nn.SomHGComb.reindex(np.where(um)[0]).values == d.hydrogeology_class_code.values[um]).all(), "nearest-polygon class differs from the v1 class"
    assert dist[um].max() <= 10.0
assert (np.where(w.SomHGComb.notna(), w.SomHGComb, d.hydrogeology_class_code) == d.hydrogeology_class_code.values).all()
d["hg_assignment_method"] = method; d["dist_to_hg_polygon_km"] = np.round(dist, 3)
print("hg_assignment_method:", pd.Series(method).value_counts().to_dict(), "| max distance of fallback assignments %.2f km" % dist.max())
log("R2", "hg_assignment_method, dist_to_hg_polygon_km", um.sum(), "Documents how hydrogeology_class_code was obtained: point-in-polygon, or nearest polygon within 10 km when the borehole lies outside every polygon. Class codes unchanged (verified identical).")

# ---------------------------------------------------------------- R3 review flags (flag only)
ne = gpd.read_file(V1 / "layers/boundaries_NaturalEarth_Somalia_and_neighbours.geojson"); som = ne[ne.NAME.isin(["Somalia", "Somaliland"])].geometry.union_all()
pj = pts.to_crs(32638); somp = gpd.GeoSeries([som], crs=4326).to_crs(32638).iloc[0]; outside = ~pts.within(som).values
d["dist_outside_national_polygon_km"] = np.round(np.where(outside, pj.distance(somp).values / 1000, 0.0), 3)
flags = {}
flags["flag_ec_lt_100"] = d.ec_uS_cm < 100
flags["flag_depth_lt_15m"] = d.borehole_depth_m < 15
flags["flag_identical_entry_pair"] = d.duplicated(["district_harmonised", "borehole_depth_m", "ec_uS_cm", "inspection_date"], keep=False)
flags["flag_outside_national_polygon"] = pd.Series(outside, index=d.index)
modal = d.groupby("district_harmonised").region.agg(lambda s: s.value_counts().index[0]); multi = d.groupby("district_harmonised").region.nunique() > 1
flags["flag_region_conflict"] = d.district_harmonised.map(multi) & (d.region != d.district_harmonised.map(modal))
tree = cKDTree(np.c_[d.utm38n_easting_km, d.utm38n_northing_km]); dif = np.full(len(d), np.nan)
for i in range(len(d)):
    nb = [j for j in tree.query_ball_point([d.utm38n_easting_km[i], d.utm38n_northing_km[i]], 10) if j != i]
    if len(nb) >= 3: dif[i] = d.log_ec[i] - np.median(d.log_ec.values[nb])
ok = ~np.isnan(dif); sd = 1.4826 * np.nanmedian(np.abs(dif[ok] - np.nanmedian(dif[ok]))); flags["flag_local_ec_outlier"] = pd.Series(np.abs(np.nan_to_num(dif)) > 4 * sd, index=d.index)
far = np.zeros(len(d), bool)
for nm, g in d.groupby("district_harmonised"):
    if len(g) >= 5:
        r = np.hypot(g.utm38n_easting_km - g.utm38n_easting_km.median(), g.utm38n_northing_km - g.utm38n_northing_km.median()); far[g.index[r > 120]] = True
flags["flag_far_from_district_median"] = pd.Series(far, index=d.index)
q = d.qc_flags.fillna("")
flags["flag_reconstructed_coordinates"] = q.str.contains("COORD_RECONSTRUCTED"); flags["flag_tds_gt_ec"] = q.str.contains("TDS_GT_EC"); flags["flag_no_survey_tag"] = d.survey_campaign == "No survey tag"
for k, v in flags.items(): d[k] = v.astype(int)
fsum = {k: int(v.sum()) for k, v in flags.items()}; print("flag counts:", fsum)
review = ["flag_ec_lt_100", "flag_depth_lt_15m", "flag_identical_entry_pair", "flag_outside_national_polygon", "flag_region_conflict", "flag_local_ec_outlier", "flag_far_from_district_median"]
n_any_review = int(pd.concat([flags[k] for k in review], axis=1).any(axis=1).sum()); print("records with at least one review flag:", n_any_review)
log("R3", ", ".join(flags) + ", dist_outside_national_polygon_km", n_any_review, "Boolean review flags (1 = flagged). No record is deleted, edited or imputed. Local EC outlier = |ln EC - median of >=3 neighbours within 10 km| > 4 robust SD; far-from-district = >120 km from the district median (districts with >=5 boreholes); identical-entry pair = same district_harmonised, depth, EC and date.")

# ---------------------------------------------------------------- write dataset and verify against v1
newc = [c for c in d.columns if c not in orig_cols]
out = pd.read_csv(V1 / "rq1_analytic_dataset.csv", dtype=str, keep_default_na=False)      # original columns kept as the exact v1 text
for c in newc:
    out[c] = d[c].map(lambda x: f"{x:.3f}") if c.startswith("dist_") else d[c].astype(str)
out.to_csv(V2 / "rq1_analytic_dataset.csv", index=False, encoding="utf-8")
v1s = pd.read_csv(V1 / "rq1_analytic_dataset.csv", dtype=str, keep_default_na=False); v2s = pd.read_csv(V2 / "rq1_analytic_dataset.csv", dtype=str, keep_default_na=False)
assert v2s[orig_cols].equals(v1s), "an original column changed"
assert len(v2s) == 1754 and v2s.swims_id.is_unique and (v2s[newc] != "").all().all()
v2 = pd.read_csv(V2 / "rq1_analytic_dataset.csv")
print(f"VERIFIED: all {len(orig_cols)} original columns are text-identical to v1; {len(newc)} new columns, no missing values; rows {len(v2)}")

# ---------------------------------------------------------------- R4 documentation
dic = pd.read_csv(V2 / "rq1_data_dictionary.csv")
dic.loc[dic.column == "hydrogeology_class_code", "description"] += " Obtained by point-in-polygon; boreholes outside every polygon (see hg_assignment_method) were assigned to the nearest polygon within 10 km. Code letter I = igneous (in Somalia the polygons coded I are labelled Quaternary volcanic)."
new_rows = [("district_raw", "District string exactly as in the raw SWIMS export (trimmed)", "", "District", "SWIMS export"),
            ("district_harmonised", "District after harmonising underscores, spaces and letter case only. Spelling variants (e.g. Buhoodle/Buuhoodle) are NOT merged; look-alike districts such as Xudun and Xudur are different districts", "", "", "derived (v2 rule R1)"),
            ("hg_assignment_method", "within_polygon or nearest_polygon_within_10km", "", "", "derived (v2 rule R2)"),
            ("dist_to_hg_polygon_km", "Distance from the borehole to the assigned polygon (0 when inside)", "km", "", "derived (v2 rule R2)"),
            ("dist_outside_national_polygon_km", "Distance outside the national boundary polygon (0 when inside)", "km", "", "derived (v2 rule R3)")]
flag_desc = {"flag_ec_lt_100": "EC below 100 uS/cm (implausibly low for groundwater; includes one value of 10)", "flag_depth_lt_15m": "Borehole depth below 15 m (atypical for a borehole)",
             "flag_identical_entry_pair": "Another record has the same district, depth, EC and inspection date (possible copied entry or a well field)", "flag_outside_national_polygon": "Coordinates fall outside the national boundary polygon",
             "flag_region_conflict": "Record's region differs from the modal region of its district", "flag_local_ec_outlier": "EC differs strongly from boreholes within 10 km (may be real spatial heterogeneity)",
             "flag_far_from_district_median": "More than 120 km from the district's median location", "flag_reconstructed_coordinates": "Coordinates reconstructed from a malformed raw value (documented rule)",
             "flag_tds_gt_ec": "Reported TDS exceeds EC (TDS is not in this package; the SWIMS manual does not describe TDS)", "flag_no_survey_tag": "No Metadata Tag (all such records are dated 2022)"}
new_rows += [(k, v + ". 1 = flagged; review flag only", "0/1", "", "derived (v2 rule R3)") for k, v in flag_desc.items()]
dic = pd.concat([dic, pd.DataFrame(new_rows, columns=dic.columns)], ignore_index=True); dic.to_csv(V2 / "rq1_data_dictionary.csv", index=False, encoding="utf-8")
chg = pd.DataFrame(changelog); chg.to_csv(V2 / "CHANGELOG_v2.csv", index=False)
shutil.copy2(ROOT / "rq1_work/package_inspection/inspection_report.txt", V2 / "documentation/inspection_report_of_v1.txt")
readme = (V2 / "README.md").read_text(encoding="utf-8")
head = f"""# RQ1 data package, version 2

**What changed from v1 (see `CHANGELOG_v2.csv`):** no original column or record was changed; {len(newc)} columns were appended (district harmonisation, hydrogeology assignment method, review flags) and the documentation was extended.
Review flags mark records for sensitivity analyses; **no record has been deleted, edited or imputed.** `documentation/district_alias_candidates_NOT_merged.csv` lists district name pairs that need a gazetteer before merging (Xudun and Xudur are different districts and must not be merged).
`documentation/inspection_report_of_v1.txt` is the read-only inspection that motivated these changes. Flag counts: {fsum}.

---
"""
(V2 / "README.md").write_text(head + readme.replace("(`RQ1_data_package.zip`)", "").replace("- A zip of this folder (`RQ1_data_package.zip`) sits next to it in the project root.\n", ""), encoding="utf-8")
man = []
for f in sorted(V2.rglob("*")):
    if f.is_file() and f.name != "MANIFEST.csv": man.append((str(f.relative_to(V2)), f.stat().st_size, hashlib.sha256(f.read_bytes()).hexdigest()))
pd.DataFrame(man, columns=["file", "bytes", "sha256"]).to_csv(V2 / "MANIFEST.csv", index=False)
print("v2 files:", len(man), "| total MB %.1f" % (sum(m[1] for m in man) / 1e6))
