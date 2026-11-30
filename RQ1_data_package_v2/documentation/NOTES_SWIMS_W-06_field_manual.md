# SWIMS field data collection manual: extracted documentation notes

**Document:** Somalia Water Sources Information Management System (SWIMS), FAO-SWALIM Technical Report No. W-06, Vol. I, Field Data Collection (Cody J.), August 2006, revised July 2010. Vol. II (software guide) is bundled in the same upload.

**Provenance and limits (read before citing).**
- Read on 2026-10-20 through a third-party host: https://manualzilla.com/doc/5957837/pdf--3.5-mb---fao-swalim
- The PDF itself could NOT be downloaded (HTTP 403), so no local copy exists in this folder. The facts below were extracted from the page text by a web-fetch summariser and are paraphrases or short quotes; verify against the official FAO-SWALIM copy before citing in a manuscript.
- Annex IV (drop-down fields) and Annex V (forms) were not recovered, and the first ~100,000 characters were only queried for the topics below.
- The manual dates from 2006/2010. Records collected later (e.g. the 2022 records, which carry no Metadata Tag) may have used a different protocol (mobile data collection is reported for later SWIMS updates). Compliance with the manual in any given campaign is not verified.

## What the manual says (relevant to the RQ1 analysis)

| Topic | Manual content | Section |
|---|---|---|
| EC units and reference | Reported in uS/cm; "imperative that all EC measurements be reported at the 25 degrees Celsius reference temperature"; meters with automatic temperature correction | 2.1.1, Annex II |
| EC sampling point | "The sample should be taken directly from the source, not from delivery pipes or storage containers"; samples representative only "at the time and place of sampling" | 2.1 |
| EC measurement restrictions | No rule about non-functioning sources | 2.1 |
| TDS | Not mentioned anywhere in the manual; no EC-to-TDS conversion given | n/a |
| Borehole depth | "vertical distance ... from the chosen datum to the bottom of the well shaft"; does NOT say whether total drilled depth or current depth | 3.1.9 |
| Static water level | "from the chosen datum to the potentiometric surface of the aquifer"; datum is a local mark; no measuring method described | 2.3, 3.1.9 |
| Yield | "as determined by the pump test" (types in Annex IV: constant discharge, step-drawdown, slug/bailer); test duration not specified; operating yield in m3/hr | 3.1.9, Annex I |
| Functioning status | Options Yes / No / Abandoned; a blank field means "don't know" | 3.1.3, Annex V |
| Management / ownership | Options Private, Community, Other (Communal, Public are NOT in this manual's list) | 3.1.6 |
| Permanent source | Provides water at all times throughout the year in a normal year | 3.1.3 |
| Metadata Tag | Mandatory field; "the primary reference to the metadata and records associated with it" | Vol. II 4.1-4.2 |
| Validation | Software describes no range checks for EC, pH, depth, water level or yield | Vol. II 4.2 |
| Source types | berkads, boreholes, dug wells, springs, dams, other | Vol. II 1.2 |

## Implications for the audit
1. EC protocol: temperature compensation to 25 degrees C is specified, so that concern is resolved at protocol level (actual compliance unknown, especially for untagged 2022 records).
2. Depth is measured from a local datum (not necessarily ground level) and may be total or current depth: a source of measurement error and ambiguity for the exposure variable.
3. TDS is undocumented, so records with TDS > EC cannot be interpreted from the manual; keep them as a sensitivity exclusion.
4. Management categories in the data (Communal, Public, PPP) differ from this manual's list, so categories evolved across survey versions; do not harmonise without the later forms.
5. Metadata Tag is mandatory in the software, so the 1,868 records without one (all 2022 in the analytic sample) point to a different data-entry route than the manual describes.
