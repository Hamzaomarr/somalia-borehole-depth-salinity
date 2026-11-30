"""
Stage 5B of the SWIMS cleaning: decisions on coordinates, zeros, analysis scope and shared sites.
Input : cleaned_v2/swims_water_sources_cleaned_v2.csv   (output of clean_swims_5A.py; never modified)
Output: cleaned_v3/                                     (new folder)

Nothing is overwritten: all corrections go into NEW *_clean columns, and every change is logged.
Run:  python -I code/clean_swims_5B.py
"""
import hashlib, sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "original_raw_data" / "swims_somalia_water_sources_raw.csv"
V2 = ROOT / "cleaned_v2" / "swims_water_sources_cleaned_v2.csv"
OUT = ROOT / "cleaned_v3"
OUT.mkdir(exist_ok=True)

LAT_RANGE, LON_RANGE = (-1.7, 12.2), (40.9, 51.6)     # Somalia bounding box (generous)
DISTRICT_MARGIN_DEG = 0.3                            # tolerance around other points in the same district
GROUNDWATER_TYPES = {"Borehole", "Dug Well", "Spring"}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def col(df, sub):
    hits = [c for c in df.columns if sub.lower() in c.lower()]
    assert len(hits) == 1, (sub, hits)
    return hits[0]


raw_hash0, v2_hash0 = sha(RAW), sha(V2)
df = pd.read_csv(V2, dtype=str, keep_default_na=False).replace("", np.nan)
v2_cols = list(df.columns)
log, changes = [], []
add = lambda rule, desc, n, action: log.append(dict(rule=rule, description=desc, n_affected=int(n), action=action))

latc, lonc = col(df, "Latitude"), col(df, "Longitude")
lat, lon = pd.to_numeric(df[latc], errors="coerce"), pd.to_numeric(df[lonc], errors="coerce")
in_box = lat.between(*LAT_RANGE) & lon.between(*LON_RANGE)

# ------------------------------------------------------------------ B1 coordinates -> Latitude_clean / Longitude_clean
df["Latitude_clean"] = df[latc]
df["Longitude_clean"] = df[lonc]
df["Coord_Method"] = np.where(in_box, "original", "")

dist_key = df["District"].str.casefold()
ref = pd.DataFrame({"d": dist_key[in_box], "lat": lat[in_box], "lon": lon[in_box]}).groupby("d").agg(
    lat_min=("lat", "min"), lat_max=("lat", "max"), lon_min=("lon", "min"), lon_max=("lon", "max"), n=("lat", "size"))


def dms_to_deg(v):
    """DDMMSS.s written without separators -> decimal degrees, or None if not a valid DMS."""
    if v < 10000:
        return None
    d = int(v // 10000); m = int((v % 10000) // 100); s = v - d * 10000 - m * 100
    return d + m / 60 + s / 3600 if (m < 60 and s < 60) else None


def shift_into(v, rng):
    """Smallest power-of-ten division that lands in range (lost decimal point)."""
    for k in range(1, 8):
        if rng[0] <= v / 10 ** k <= rng[1]:
            return v / 10 ** k
    return None


evidence = []
for i in df.index[~in_box]:
    la, lo, d = lat[i], lon[i], dist_key[i]
    rec = dict(Id=df.at[i, "Id"], Raw_Row_Index=df.at[i, "Raw_Row_Index"], District=df.at[i, "District"],
               raw_lat=df.at[i, latc], raw_lon=df.at[i, lonc], rule="", new_lat=np.nan, new_lon=np.nan, district_check="")
    method, new = "blanked_unrecoverable", (None, None)
    if la == 0 and lo == 0:
        method = "blanked_zero_zero"
    else:
        if la >= 10000 and lo >= 10000 and dms_to_deg(la) is not None and dms_to_deg(lo) is not None:
            method, new = "reconstructed_dms", (dms_to_deg(la), dms_to_deg(lo))
        else:
            nla = la if LAT_RANGE[0] <= la <= LAT_RANGE[1] else shift_into(la, LAT_RANGE)
            nlo = lo if LON_RANGE[0] <= lo <= LON_RANGE[1] else shift_into(lo, LON_RANGE)
            if nla is not None and nlo is not None:
                method, new = "reconstructed_decimal_shift", (nla, nlo)
        if new[0] is not None:                      # independent evidence: must fall near other valid points of the same district
            rec.update(rule=method, new_lat=new[0], new_lon=new[1])
            if d in ref.index and ref.at[d, "n"] >= 3:
                r = ref.loc[d]; m = DISTRICT_MARGIN_DEG
                ok = (r.lat_min - m <= new[0] <= r.lat_max + m) and (r.lon_min - m <= new[1] <= r.lon_max + m)
                rec["district_check"] = "pass" if ok else "FAIL"
            else:
                rec["district_check"] = "no district reference"
            if rec["district_check"] != "pass":
                method, new = "blanked_unrecoverable", (None, None)
    rec["final_method"] = method
    evidence.append(rec)
    if new[0] is not None:
        df.at[i, "Latitude_clean"], df.at[i, "Longitude_clean"] = f"{new[0]:.6f}", f"{new[1]:.6f}"
    else:
        df.at[i, "Latitude_clean"] = df.at[i, "Longitude_clean"] = np.nan
    df.at[i, "Coord_Method"] = method
    changes.append((df.at[i, "Id"], df.at[i, "Raw_Row_Index"], "Latitude/Longitude -> *_clean",
                    f"{df.at[i, latc]} , {df.at[i, lonc]}",
                    "blank" if new[0] is None else f"{new[0]:.6f} , {new[1]:.6f}", method))
pd.DataFrame(evidence).to_csv(OUT / "coordinate_reconstruction_evidence.csv", index=False)
for m_, n_ in df["Coord_Method"].value_counts().items():
    add("B1", f"Coordinates: Coord_Method = {m_}", n_, "unchanged" if m_ == "original" else "new *_clean column")

# ------------------------------------------------------------------ B2 zeros
bh_swl_c, dw_swl_c = col(df, "static water level of this borehole"), col(df, "static water level of this dug well")
df["Static_Water_Level_Borehole_m_clean"] = df[bh_swl_c]
df["Static_Water_Level_DugWell_m_clean"] = df[dw_swl_c]
for src, new in [(bh_swl_c, "Static_Water_Level_Borehole_m_clean"), (dw_swl_c, "Static_Water_Level_DugWell_m_clean")]:
    z = pd.to_numeric(df[src], errors="coerce") == 0
    for i in df.index[z]:
        changes.append((df.at[i, "Id"], df.at[i, "Raw_Row_Index"], new, df.at[i, src], "blank", "B2_swl_zero"))
    df.loc[z, new] = np.nan
    add("B2", f"{src}: value 0 m treated as not-recorded in {new} (original column unchanged)", z.sum(), "new *_clean column")
yz = (pd.to_numeric(df[col(df, "yield of this borehole")], errors="coerce") == 0) & (df[col(df, "type of water source")] == "Borehole")
add("B2", "Borehole yield = 0 retained as a real (dry/failed) measurement; flagged BH_YIELD_ZERO", yz.sum(), "unchanged (flag only)")

# ------------------------------------------------------------------ B3 analysis scope (flags only)
tcol, tagcol = col(df, "type of water source"), "Metadata Tag"
df["In_Groundwater_Scope"] = df[tcol].isin(GROUNDWATER_TYPES).astype(int)
add("B3", "In_Groundwater_Scope = 1 for Borehole / Dug Well / Spring; 0 for Dam, Berkad, Others_Togga, Other", (df["In_Groundwater_Scope"] == 0).sum(), "flag column; rows retained")

# ------------------------------------------------------------------ B4 sites
have = df["Latitude_clean"].notna() & df["Longitude_clean"].notna()
key = (pd.to_numeric(df.loc[have, "Latitude_clean"]).round(6).astype(str) + "|" + pd.to_numeric(df.loc[have, "Longitude_clean"]).round(6).astype(str))
codes, _ = pd.factorize(key)
df["Site_ID"] = np.nan
df.loc[have, "Site_ID"] = ["S" + str(c + 1).zfill(5) for c in codes]
df["Site_N_Records"] = df.groupby("Site_ID")["Id"].transform("size")
df.loc[~have, "Site_N_Records"] = np.nan
n_shared = int((df["Site_N_Records"] > 1).sum())
add("B4", "Site_ID assigned to records with identical (rounded 1e-6 deg) cleaned coordinates; records retained", have.sum(), "new columns")
add("B4", "Records located at a site shared with at least one other record", n_shared, "flagged SITE_SHARED")

# ------------------------------------------------------------------ flags v3
def add_flag(mask, name, base):
    return base.where(~mask, base.fillna("").add(np.where(base.fillna("") == "", "", ";")).add(name))

q = df["QC_Flags"].copy()
q = add_flag(df[tagcol].isna(), "NO_SURVEY_TAG", q)
q = add_flag(df["Coord_Method"].str.startswith("reconstructed"), "COORD_RECONSTRUCTED", q)
q = add_flag(df["Coord_Method"].str.startswith("blanked"), "COORD_BLANKED", q)
q = add_flag(df["Site_N_Records"] > 1, "SITE_SHARED", q)
df["QC_Flags_v3"] = q
add("B5", "NO_SURVEY_TAG flag: Metadata Tag missing (records retained)", df[tagcol].isna().sum(), "flag only")

# ------------------------------------------------------------------ outputs
new_cols = ["Latitude_clean", "Longitude_clean", "Coord_Method", "Static_Water_Level_Borehole_m_clean",
            "Static_Water_Level_DugWell_m_clean", "In_Groundwater_Scope", "Site_ID", "Site_N_Records", "QC_Flags_v3"]
out = df[v2_cols + new_cols]
out.to_csv(OUT / "swims_water_sources_cleaned_v3.csv", index=False, encoding="utf-8")
out[out["In_Groundwater_Scope"] == 1].to_csv(OUT / "swims_groundwater_analysis_subset_v3.csv", index=False, encoding="utf-8")
pd.DataFrame(changes, columns=["Id", "Raw_Row_Index", "column", "old_value", "new_value", "rule"]).to_csv(OUT / "row_level_changes_5B.csv", index=False)
pd.DataFrame(log).to_csv(OUT / "cleaning_log_5B.csv", index=False)
df.groupby("Site_ID").agg(n_records=("Id", "size"), lat=("Latitude_clean", "first"), lon=("Longitude_clean", "first"),
                          types=(tcol, lambda s: "|".join(sorted(set(s.dropna()))))).to_csv(OUT / "site_summary.csv")

# ------------------------------------------------------------------ verification
v = []
def chk(ok, msg):
    v.append(("PASS  " if ok else "FAIL  ") + msg); return ok
chk(sha(RAW) == raw_hash0, "raw file unchanged")
chk(sha(V2) == v2_hash0, "cleaned_v2 input file unchanged")
rd = pd.read_csv(OUT / "swims_water_sources_cleaned_v3.csv", dtype=str, keep_default_na=False).replace("", np.nan)
base = pd.read_csv(V2, dtype=str, keep_default_na=False).replace("", np.nan)
chk(len(rd) == len(base) and rd["Id"].is_unique, f"row count {len(rd)} identical to v2; Id unique")
chk(rd[v2_cols].equals(base[v2_cols]), "all v2 columns (incl. original Latitude/Longitude/SWL) identical to v2")
cl, co = pd.to_numeric(rd["Latitude_clean"]), pd.to_numeric(rd["Longitude_clean"])
chk(bool((cl.dropna().between(*LAT_RANGE)).all() and (co.dropna().between(*LON_RANGE)).all()), "every non-missing cleaned coordinate lies inside the Somalia bounding box")
chk(bool((rd.loc[rd.Coord_Method == "original", "Latitude_clean"] == rd.loc[rd.Coord_Method == "original", latc]).all()), "unchanged coordinates identical (as text) to original")
chk(int(rd.Coord_Method.isna().sum()) == 0, "every record has a Coord_Method")
chk(bool((rd.Site_ID.isna() == rd.Latitude_clean.isna()).all()), "Site_ID present exactly when cleaned coordinates present")
chk(len(pd.read_csv(OUT / "swims_groundwater_analysis_subset_v3.csv")) == int(df.In_Groundwater_Scope.sum()), "analysis subset row count equals In_Groundwater_Scope == 1")
nz = int(sum(1 for c in changes if c[5] == "B2_swl_zero"))
chk(nz == int((pd.to_numeric(rd[bh_swl_c], errors="coerce") == 0).sum() + (pd.to_numeric(rd[dw_swl_c], errors="coerce") == 0).sum()), "SWL blanking count equals number of zeros in originals")
chk(all(e["district_check"] == "pass" for e in evidence if e["final_method"].startswith("reconstructed")), "every reconstructed coordinate passed the district-consistency check")
v.append("\nCOORDINATE OUTCOME:  " + str(rd.Coord_Method.value_counts().to_dict()))
v.append("SCOPE:  " + str(rd.In_Groundwater_Scope.value_counts().to_dict()) + "  by type: " + str(rd[tcol].value_counts().to_dict()))
sz = rd.groupby("Site_ID").size()
v.append(f"SITES: {sz.size} unique sites; {int((sz>1).sum())} sites hold >1 record ({int(sz[sz>1].sum())} records); largest site = {int(sz.max())} records")
v.append("NO_SURVEY_TAG records: " + str(int(rd[tagcol].isna().sum())))
(OUT / "verification_report_5B.txt").write_text("\n".join(v), encoding="utf-8")
print("\n".join(v))
if any(x.startswith("FAIL") for x in v):
    sys.exit("verification failed")
