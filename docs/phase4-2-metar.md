# Coastal and historical METAR verification

Use `--verification-mask` when ingesting a deterministic case for
METAR verification. The hosted verification workflow requests it
automatically. The pipeline associates the NOAA native LAND value
only with the same model, cycle, lead, cell coordinates and native
GRIB grid identity. A missing or differently gridded mask leaves
the classification unknown. Configured Gulf Coast airports are land
observation sites. Other observer classifications remain unknown
unless established.

`pairs.csv` and the original scores retain all nearest-native land,
water and unknown-surface matches. The report records requested, sampled
and observed coordinates, distance, model grid identity, surface
classification and land/water mismatch. It does not relocate grid samples.
`common_land_pairs.csv` and `common_land_metrics` keep only cases shared
by every verified model for the same station, valid time, observation,
parameter and threshold and represented by land on all sides. If there
are multiple cycles, the newest sampled initialization per model/valid
time is chosen before screening land or forecast values. Inspect sample
counts and model leads before comparing scores.

The December 5 06Z KNEW replay uses the same HRRR and RRFS native location,
30.03414°N, 90.03492°W, about 1.79 km from the AWC sensor reference.
Original NOAA messages give LAND=1 in HRRR and LAND=0 in RRFS.
The 06Z nearest-native verification retains both and flags the RRFS case.
The common land-representative comparison excludes KNEW for both models.
The replay produced 80 nearest-native verification rows and 70 common land rows.
This measures representativeness. It does not attribute error to the mask.

## Retrospective compared with receipt-limited matching

Retrospective matching looks for the closest eligible observation time
using the recorded tolerance. It can include a report disseminated after
the historical cutoff. Receipt-limited matching requires both observation
and reported AWC receipt time at or before the cutoff. An absent or
invalid receipt is explicitly flagged and excluded in receipt-limited
mode. AWC receipt time represents availability to that archive and
does not establish when an individual forecast office received a report.

On December 5 at KGPT, the 18:57Z SPECI reports 3 SM and was received at
19:00:14.321Z. The 18:53Z METAR reports 10 SM and was received at
18:56:43.998Z. At a 19:00Z cutoff the retrospective replay uses the
SPECI. The receipt-limited replay uses the earlier METAR.

The archive records the policy version, mode, cutoff clock, tolerance,
station distance rules, tie-breaking, correction and unknown-receipt
rules. Replay inherits tolerance, mode and cutoff unless explicitly
overridden. Older files without policy require an explicit tolerance.
`matches.csv` records missing and late receipt counts among candidates
in the matching window. The phase 4 visibility scoring rules remain
threshold contingency comparisons on censored native visibility
reports.

```sh
wxanalysis --models hrrr,rrfs --exact hrrr=2026-12-05T04:00Z \
  --exact rrfs=2026-12-05T03:00Z --valid 2026-12-05T06:00Z \
  --vertical pressure --domain=-91.9,29.45,-88.7,31.5 \
  --parameters temperature_2m,dewpoint_2m,u_10m,v_10m,visibility \
  --verification-mask --output coast
wxanalysis-verify coast --as-of 2026-12-05T06:15Z

wxanalysis --models hrrr --exact hrrr=2026-12-05T16:00Z \
  --valid 2026-12-05T19:00Z --vertical pressure \
  --domain=-89.2,30.2,-88.8,30.6 --parameters visibility --output receipt
wxanalysis-verify receipt --as-of 2026-12-05T19:00Z
wxanalysis-verify receipt --observations receipt/verification/awc_metar.json \
  --matching-mode receipt_limited --output receipt-limited
```

The common-sample screening uses the already selected pairs. It adds
no observation network requests. Selecting LAND can add a GRIB message
to a product or an additional native product, depending on the model.
