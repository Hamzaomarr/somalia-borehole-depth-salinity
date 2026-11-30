"""
Safe, rule-based cleaning of the raw SWIMS Somalia water-source inventory (plan section 5A).

Principles
  * The raw file is read-only. Its SHA-256 is recorded before and after the run.
  * Every output goes to <project>/cleaned_v2/. Nothing is deleted without being written to a log.
  * Values are only changed by explicit, documented rules. Anything uncertain is FLAGGED, not changed.
  * All original columns/names are kept; new columns are appended (Raw_Row_Index, Inspection_Date_ISO, QC_Flags, ...).

Run:  python -I code/clean_swims_5A.py [--asof YYYY-MM-DD]
"""
import argparse, csv, hashlib, io, json, re, sys
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "original_raw_data" / "swims_somalia_water_sources_raw.csv"
OUT = ROOT / "cleaned_v2"
PLACEHOLDER = "—"          # em-dash used by the survey export for "no value"
SOMALIA_BBOX = dict(lat=(-1.7, 12.2), lon=(40.9, 51.6))   # generous bounding box, used for FLAGGING only

ap = argparse.ArgumentParser()
ap.add_argument("--asof", default=date.today().isoformat(), help="reference date for 'future date' flag")
ASOF = pd.Timestamp(ap.parse_args().asof)

OUT.mkdir(exist_ok=True)
log = []          # rule-level log
changes = []      # cell-level log of value changes


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def add_log(rule, description, column, n, action):
    log.append(dict(rule=rule, description=description, column=column, n_affected=int(n), action=action))


def col(df, sub):
    hits = [c for c in df.columns if sub.lower() in c.lower()]
    assert len(hits) == 1, (sub, hits)
    return hits[0]


raw_hash_before = sha256(RAW)
raw = pd.read_csv(RAW, dtype=str, keep_default_na=False, encoding="utf-8")
ORIG_COLS = list(raw.columns)
n_raw = len(raw)
add_log("R0", "Raw file loaded as text (no type coercion, no default NA parsing)", "ALL", n_raw, "read")

# ---------------------------------------------------------------- R1 exact duplicate rows
raw = raw.reset_index(drop=True)
raw.insert(0, "Raw_Row_Index", np.arange(1, n_raw + 1))        # 1-based position in raw file (traceability)
dup_mask = raw.duplicated(subset=ORIG_COLS, keep="first")
raw[dup_mask].to_csv(OUT / "removed_duplicate_rows.csv", index=False, encoding="utf-8")
df = raw[~dup_mask].copy()
add_log("R1", "Exact duplicate rows (all 100 original columns identical); first occurrence kept",
        "ALL", dup_mask.sum(), "rows removed (written to removed_duplicate_rows.csv)")

# ---------------------------------------------------------------- R2 whitespace + missing-value code
before = df[ORIG_COLS].copy()
ws_total = 0
for c in ORIG_COLS:
    s = df[c]
    stripped = s.str.replace(r"[ \t\r\n]+", " ", regex=True).str.strip(" ")
    n = int((stripped != s).sum())
    if n:
        add_log("R2a", "Trim leading/trailing spaces, collapse repeated whitespace", c, n, "modified")
        ws_total += n
    df[c] = stripped
for c in ORIG_COLS:
    n = int(df[c].isin([PLACEHOLDER, ""]).sum())
    if n:
        add_log("R2b", "Missing-value code '—' (and empty string) -> empty cell (NA)", c, n, "modified")
    df[c] = df[c].replace({PLACEHOLDER: np.nan, "": np.nan})
after_norm = df[ORIG_COLS].copy()          # snapshot used by the verification step

# ---------------------------------------------------------------- R3 categorical harmonisation (explicit maps only)
# Only case / separator variants and one unambiguous word-order variant are merged.
# Spelling or naming variants whose equivalence cannot be confirmed are NOT merged (see DEFERRED below).
EXPLICIT = {
    "type of water source": {"Dug well": "Dug Well", "other": "Other"},
    "Select the agency inspecting": {"Somaliland MoWRD": "Somaliland_MoWRD"},
    "Is this a permanent": {"yes": "Yes", "no": "No"},
    "Is the source protected": {"no": "No"},
    "Type of Casing": {"pvc": "PVC", "gi": "GI", "other": "Other"},
    "Condition of supply system": {"good": "Good", "fair": "Fair", "poor": "Poor"},
    "category of users": {"rural": "Rural", "urban": "Urban", "rural urban": "Rural Urban", "urban rural": "Rural Urban"},
    "Management type": {"community": "Community", "private": "Private", "public": "Public"},
}
DEFERRED = [  # documented, deliberately not applied
    "Inspecting agency: 'Somaliland_MoWR' vs 'Somaliland_MoWRD'; 'GSA/SWALIM' vs 'SWALIM_GSA'; 'FGS Ministry of Energy and Water Resources' vs 'FGS_MoEWR'",
    "Permanent status: 'Not_known' vs 'Dont know'",
    "Management type: 'Communal' vs 'Community'; 'Private/Individual' vs 'Private'; 'Public-Private' vs 'Private-Public-Partnership' vs 'PPP'",
    "Casing: 'uPVC' vs 'PVC'",
    "District spelling variants (e.g. Buhoodle/Budhodle/Buuhoodle, Dhusa Marreb/Dhusamareb, Balad/Balcad, Baidoa/Baydhaba)",
]
mapping_rows = []
for key, mp in EXPLICIT.items():
    c = col(df, key)
    for old, new in mp.items():
        m = df[c] == old
        for idx in df.index[m]:
            changes.append((int(df.at[idx, "Id"]), int(df.at[idx, "Raw_Row_Index"]), c, old, new, "R3"))
        mapping_rows.append(dict(column=c, old=old, new=new, n_affected=int(m.sum())))
        if m.sum():
            add_log("R3", f"Harmonise '{old}' -> '{new}'", c, m.sum(), "modified")
        df.loc[m, c] = new

# District: merge only variants that differ by letter case; canonical = most frequent form
dc = col(df, "District") if "District" in df.columns and len([c for c in df.columns if c == "District"]) == 1 else "District"
vc = df[dc].dropna().value_counts()
canon = {}
for val in vc.index:
    canon.setdefault(val.casefold(), val)          # vc is sorted by frequency -> first seen is most frequent
for idx in df.index[df[dc].notna()]:
    old = df.at[idx, dc]; new = canon[old.casefold()]
    if old != new:
        changes.append((int(df.at[idx, "Id"]), int(df.at[idx, "Raw_Row_Index"]), dc, old, new, "R3-district"))
        mapping_rows.append(dict(column=dc, old=old, new=new, n_affected=1))
        df.at[idx, dc] = new
add_log("R3", "District: merge case-only variants to most frequent spelling", dc,
        sum(1 for c_ in changes if c_[5] == "R3-district"), "modified")
pd.DataFrame(mapping_rows).groupby(["column", "old", "new"], as_index=False)["n_affected"].sum() \
  .to_csv(OUT / "category_mapping.csv", index=False)
after_map = df[ORIG_COLS].copy()

# ---------------------------------------------------------------- R4 inspection date -> ISO (new column; original kept)
dcol = col(df, "date of source inspection")


def parse_insp(s):
    if pd.isna(s):
        return pd.NaT
    t = s.replace(".", "").replace("Sept", "Sep")
    for fmt in ("%B %d, %Y", "%b %d, %Y"):
        try:
            return pd.to_datetime(t, format=fmt)
        except ValueError:
            pass
    return pd.NaT


parsed = df[dcol].map(parse_insp)
n_unparsed = int(parsed.isna().sum() - df[dcol].isna().sum())
add_log("R4", "Inspection date parsed (formats 'Mon. d, yyyy' / 'Month d, yyyy'); unparsable non-missing values",
        dcol, n_unparsed, "none expected (asserted 0)")
assert n_unparsed == 0, "unexpected date format present"
future = parsed > ASOF
df["Inspection_Date_ISO"] = parsed.dt.strftime("%Y-%m-%d")
df.loc[future, "Inspection_Date_ISO"] = np.nan
add_log("R4", f"Inspection dates after {ASOF.date()} (impossible): ISO value blanked, original text retained", dcol,
        future.sum(), "new column blanked; original unchanged")

# ---------------------------------------------------------------- R5/R6 QC flags (flag only, never modify values)
num = lambda key: pd.to_numeric(df[col(df, key)], errors="coerce")
lat = pd.to_numeric(df[col(df, "Latitude")], errors="coerce")
lon = pd.to_numeric(df[col(df, "Longitude")], errors="coerce")
tcol = col(df, "type of water source")
bh_depth, bh_swl = num("depth of this borehole"), num("static water level of this borehole")
dw_depth, dw_swl = num("depth of this dug well"), num("static water level of this dug well")
bh_yield, temp = num("yield of this borehole"), num("Temperature")
ec, tds, elev = num("Electrical Conductivity"), num("Total Dissolved Solids"), num("Elevation")
casing = df[col(df, "Type of Casing")]

flags = {
    "COORD_NONNUMERIC": lat.isna() | lon.isna(),
    "COORD_ZERO": (lat == 0) | (lon == 0),
    "COORD_OUT_OF_BOUNDS": ~(lat.between(*SOMALIA_BBOX["lat"]) & lon.between(*SOMALIA_BBOX["lon"])) & lat.notna() & lon.notna(),
    "ELEV_NEGATIVE": elev < 0,
    "ELEV_ABOVE_2500M": elev > 2500,
    "DATE_FUTURE": future,
    "DATE_BEFORE_1990": parsed < pd.Timestamp("1990-01-01"),
    "BH_YIELD_ZERO": (bh_yield == 0) & (df[tcol] == "Borehole"),
    "BH_SWL_ZERO": bh_swl == 0,
    "DW_SWL_ZERO": dw_swl == 0,
    "BH_SWL_EQ_DEPTH": (bh_swl == bh_depth) & bh_swl.notna(),
    "BH_SWL_GT_DEPTH": bh_swl > bh_depth,
    "DW_SWL_GT_DEPTH": dw_swl > dw_depth,
    "TYPE_FIELD_MISMATCH": (bh_depth.notna() & (df[tcol] != "Borehole")) | (dw_depth.notna() & (df[tcol] != "Dug Well")),
    "TEMP_ZERO": temp == 0,
    "TDS_GT_EC": (tds > ec) & ec.notna() & tds.notna(),
    "CASING_NONCATEGORY": casing == "8",
}
flag_summary = []
qc = pd.Series("", index=df.index)
for name, m in flags.items():
    m = m.fillna(False)
    qc[m] = qc[m] + np.where(qc[m] == "", "", ";") + name
    flag_summary.append(dict(flag=name, n_records=int(m.sum())))
    add_log("R5", f"QC flag {name} (value NOT modified)", "see flag", m.sum(), "flagged")
df["QC_Flags"] = qc.replace("", np.nan)
df["QC_Flag_Count"] = qc.str.count(";").add(1).where(qc != "", 0)
pd.DataFrame(flag_summary).to_csv(OUT / "qc_flag_summary.csv", index=False)

# ---------------------------------------------------------------- write outputs
out_cols = ["Raw_Row_Index"] + ORIG_COLS + ["Inspection_Date_ISO", "QC_Flags", "QC_Flag_Count"]
df[out_cols].to_csv(OUT / "swims_water_sources_cleaned_v2.csv", index=False, encoding="utf-8", quoting=csv.QUOTE_MINIMAL)
pd.DataFrame(changes, columns=["Id", "Raw_Row_Index", "column", "old_value", "new_value", "rule"]) \
  .to_csv(OUT / "row_level_changes.csv", index=False, encoding="utf-8")
pd.DataFrame(log).to_csv(OUT / "cleaning_log.csv", index=False, encoding="utf-8")
pd.Series(ORIG_COLS, name="column_name").to_csv(OUT / "column_names_unchanged.csv", index=False)

# ---------------------------------------------------------------- verification
v = []
chk = lambda ok, msg: (v.append(("PASS" if ok else "FAIL") + "  " + msg), ok)[1]
chk(sha256(RAW) == raw_hash_before, f"raw file unchanged (sha256 {raw_hash_before[:16]}...)")
chk(len(df) == n_raw - int(dup_mask.sum()), f"row count: {n_raw} raw - {int(dup_mask.sum())} exact duplicates = {len(df)}")
chk(df["Id"].is_unique, "Id is unique after duplicate removal")
chk(list(df[ORIG_COLS].columns) == ORIG_COLS, "all 100 original column names and order preserved")
reread = pd.read_csv(OUT / "swims_water_sources_cleaned_v2.csv", dtype=str, keep_default_na=False)
chk(len(reread) == len(df) and list(reread.columns) == out_cols, "output file re-reads with expected shape and columns")

# independent diff: raw -> normalised (whitespace + missing code)
raw_kept = raw.loc[~dup_mask, ORIG_COLS].reset_index(drop=True)
norm = after_norm.reset_index(drop=True)
expected_norm = raw_kept.apply(lambda s: s.str.replace(r"[ \t\r\n]+", " ", regex=True).str.strip(" ")) \
                        .replace({PLACEHOLDER: np.nan, "": np.nan})
chk(norm.equals(expected_norm), "R2 result equals an independent re-computation")
# the only differences between normalised and final data must be those in row_level_changes.csv
final = df[ORIG_COLS].reset_index(drop=True)
diff_cells = int(((final != norm) & ~(final.isna() & norm.isna())).sum().sum())
chk(diff_cells == len(changes), f"cells changed by R3 ({diff_cells}) == rows in row_level_changes.csv ({len(changes)})")
chk(int(df["Inspection_Date_ISO"].notna().sum()) == int(df[dcol].notna().sum()) - int(future.sum()),
    "ISO dates present for every non-missing, non-future inspection date")
for c in ["Latitude", "Longitude"]:
    cc = col(df, c)
    chk(df[cc].equals(after_norm[cc]), f"{cc}: values untouched (flag-only)")
numeric_cols = [c for c in ORIG_COLS if any(k in c.lower() for k in ["depth", "yield", "static water level", "elevation", "ph", "electrical", "total dissolved", "temperature"])]
chk(all(final[c].equals(norm[c]) for c in numeric_cols), "all numeric measurement columns identical to raw apart from missing-code normalisation")
v.append(f"\nREMAINING MISSINGNESS (cleaned, % of {len(df)} rows) for key fields:")
for key in ["Latitude", "Longitude", "Elevation", "depth of this borehole", "static water level of this borehole",
            "yield of this borehole", "depth of this dug well", "static water level of this dug well", "PH", "Electrical Conductivity", "Total Dissolved"]:
    c = col(df, key) if key != "PH" else "PH"
    v.append(f"   {c[:58]:58s} {df[c].isna().mean()*100:5.1f}%")
v.append("\nDEFERRED (not applied; need confirmation / codebook):")
v += ["   - " + d for d in DEFERRED]
(OUT / "verification_report.txt").write_text("\n".join(v), encoding="utf-8")
print("\n".join(v))
if any(x.startswith("FAIL") for x in v):
    sys.exit("verification failed")
