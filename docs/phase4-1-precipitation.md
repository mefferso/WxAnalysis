# Phase 4.1 precipitation integrity

## What NOAA's RAP fields contained

The investigation read 254 unmodified GRIB messages from 75 NOAA files.
Four RAP CONUS awp130 pressure-product cycles were sampled at nine sites
from Texas through the Carolinas and north to Memphis. The 21Z December 5
cycle included F025–F036 as well as F001–F009. The other cycles were 09Z
December 4 and 00Z and 15Z December 5, at F001–F009.

In all four sampled cycles, later APCP fields encoded as three-hour windows
behaved like the separately encoded run total ending at the same valid
time. They agreed with it within **0.005 mm in all 108** station/window
comparisons. The biggest discrepancy against the three constituent
hours was 97.19 mm. The entire 151,987-cell F030 and F033 awp130 grids in the
21Z cycle also matched the corresponding run-total arrays to 0.005 mm.
Differences of successive labeled three-hour APCP fields agreed with exact
hourly sums within 0.125 mm where comparison was possible. The explicit
run totals also agreed with those sums when differenced, within 0.125 mm.

For 21Z December 5 RAP, F027–F030 is 00–03Z December 7 and
F030–F033 is 03–06Z December 7. Values below are mm liquid equivalent.

| Site | Window | Encoded three-hour APCP | Sum of hourly APCP | Explicit run-total difference | Encoded three-hour ACPCP | Sum of hourly ACPCP |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| KBTR | F027–F030 | 14.13 | 0.1875 | 0.2500 | 0.25 | 0.1875 |
| KBTR | F030–F033 | 14.13 | 0.0000 | 0.0000 | 0.00 | 0.0000 |
| KGPT | F027–F030 | 32.44 | 13.5000 | 13.5000 | 11.13 | 11.1250 |
| KGPT | F030–F033 | 40.94 | 8.5625 | 8.5000 | 5.50 | 5.5000 |

ACPCP agreed with the encoded three-hour intervals to within 0.0675 mm at
the sampled sites. The longer APCP and ACPCP messages both encoded GRIB2
PDT 4.8, statistical processing code 1 (accumulation), one time range,
and time-increment type 2. The encoded start and length identify the
hourly, three-hour, and run-total fields separately. The RAP JPEG 2000
messages used lossless compression. The hourly and run-total RAP messages
sampled here typically used 0.0625 mm packing, with 0.001 or 0.01 mm in
the labeled three-hour messages. A second decoder, GDAL, recovered the
KBTR and KGPT values directly from the F030 and F033 GRIB byte ranges.

The [NOAA GSL model diagnostics technical memorandum](https://rapidrefresh.noaa.gov/Diag-vars-NOAA-TechMemo.pdf#page=17)
describes hourly precipitation and run totals in model output and says
three-hour accumulations can be derived by differencing. The
[NCEP operational awp130 product inventory](https://www.nco.ncep.noaa.gov/pmb/products/rap/rap.t00z.awp130pgrbf06.grib2.shtml)
lists hourly, three-hour and run-total fields in the delivered GRIB.
[GRIB2 template 4.8](https://www.nco.ncep.noaa.gov/pmb/docs/grib2/grib2_doc/grib2_temp4-8.shtml)
describes the encoded time-range fields. The evidence establishes the
observed behavior of the sampled delivered APCP messages. The processing
step responsible and the first affected cycle were not established.

## QC and alternative paths

Decoded point samples and gridded variables retain their values, native
start/end times, product and grid identity, numeric packing information,
NOAA URL and byte offset. The audit compares nonnegative finite amounts
only within the same model, forecast cycle, source product/grid,
precipitation component, units and sampled location. A partition must
join exactly at each UTC endpoint and cover the entire target window.
An hour with no data does not supply a zero. Overlapping candidate
windows are allowed as inputs to the audit, but a path never sums them
together. Duplicate native windows are preserved and flagged. The
algorithm propagates the tightest lower and upper feasible route
bounds without enumerating every overlapping combination.

The test uses one full GRIB quantization increment per message
(`2^E × 10^-D`) plus 0.01 mm per message for decimal and upstream numerical
rounding. Path uncertainties add conservatively. This matches the
[numeric scales in NCEP's GRIB representation templates](https://www.nco.ncep.noaa.gov/pmb/docs/grib2/grib2_doc/grib2_temp5-0.shtml).
The check targets internal additivity. It cannot determine which path
represents physical truth when alternatives disagree.

- `consistent` means a complete alternative agrees within the combined tolerance.
- `non_additive` means complete alternatives disagree beyond that tolerance.
- `insufficient_evidence` means there was no usable complete alternative. An ordinary native field stays available with its source label.
- `rap_window_unverified` identifies a later RAP awp130 three-hour total APCP field whose additivity could not be checked. The known source behavior warrants withholding it by default.
- `duplicate_interval`, `no_value`, `invalid_amount`, `incompatible_provenance` `ensemble_definition_unverified`, and `nonlinear_ensemble_statistic` mark separate conditions.

The manifest contains per-field grid counts. NetCDF embeds a per-field CF
flag coordinate, point CSV and Parquet include `precipitation_qc`, and
`precipitation_integrity.json` records competing paths at stations, with
their source and tolerances. Use `--raw-precip` on `wxanalysis-query` to see
an original field with QC. Default queries, accumulation threshold scans,
convective fractions, gridded means/rates/differences, and extrema withhold
confirmed conflicts or source-risk fields. In `extrema.parquet` the
`raw_*` columns preserve the original extrema and coordinates. Coverage
and transport status can be complete while precipitation integrity
flags are present.

`accumulation_total` takes one provenanced station, model run and
precipitation component. It returns the native and exact partition paths
with an empty canonical total when they disagree. Choosing an hourly
path from `paths` is an explicit calculation, not a replacement of any
native window. For a separately justified cumulative-difference check,
use the unambiguous `0–F` encoded run-total records and compare the result
with a complete hourly partition. The software never reinterprets a
labeled RAP window as cumulative.

## Independent controls and cost

The HRRR and RRFS 00Z December 5 F001–F009 controls agreed with complete
hourly partitions at the nine sites. The largest differences were 0.010
mm (HRRR) and 0.0625 mm (RRFS). The regional exports detected no
non-additive cells. The REFS 00Z CONUS `avrg` control includes one- and three-hour APCP.
Its windows retain `nonlinear_ensemble_statistic` and are excluded
from deterministic additivity. An independent NOAA 18Z December 5
F027 read from the separate `avrg`, `mean`, and `pmmn` products
reproduced the midpoint of the last two at all five tested sites to
0.00001 mm. At KBTR the 3-h blend was 6.24532 mm, the separate mean
5.99064 mm and PMM 6.50000 mm. The sum of the three corresponding
hourly blends was 5.93505 mm. The difference is consistent with the
native nonlinear postprocessing and does not identify an encoding defect.

The [NCEP REFS inventory](https://www.nco.ncep.noaa.gov/pmb/products/refs/)
identifies `avrg` as combining mean and PMM. Both `avrg` and `pmmn`
carry GRIB2 PDT 12, derived type 1 and process 193. The standalone
`mean` message for this case carries process 4, even though it also
carries derived type 1. The decoded export retains the requested
`avrg` file family, NOAA label, raw GRIB type and process, contributor
count and the exact window. These are separate from the deterministic
APCP checks. The test fixture records the original NOAA URLs and
station values. `accumulation_total` declines additive substitution.

Regional product checks covered roughly 1.8 million raw grid values each
for the HRRR and RRFS controls. The initial measured full-grid and point
audit added approximately 0.33 s for HRRR, 0.37 s for RRFS, 0.37 s for RAP and 0.30 s for REFS
in this environment. Per-run manifests separate grid and point audit
wall time from overall ingestion time. The latest size check includes
the compressed integrity coordinates.

## Reproduction

```sh
pip install '.[test]'
python -m pytest -q
python examples/phase41_precipitation_sources.py source-audit
wxanalysis --models rap --exact rap=2026-12-05T21:00Z \
  --leads 27,28,29,30,31,32,33 --vertical pressure \
  --parameters qpf,convective_qpf --domain=-96,28,-87,37 --output rap-audit
wxanalysis-query rap-audit --station KGPT --parameter qpf --valid 2026-12-07T06:00Z
wxanalysis-query rap-audit --station KGPT --parameter qpf --valid 2026-12-07T06:00Z --raw-precip
```

The source script writes original GRIB files and a `decoded.json` index
with the nearest native-cell coordinates and message SHA-256. Recheck a
file with `gdallocationinfo -wgs84 -valonly FILE LONGITUDE LATITUDE`
using the stored native-cell longitude converted to −180–180 degrees.
For the F033 three-hour APCP, the GRIB range starts at byte 18484349 in
the [original NOAA inventory](https://noaa-rap-pds.s3.amazonaws.com/rap.20261205/rap.t21z.awp130pgrbf33.grib2.idx).
For the model controls, use `--leads 1,2,3,4,5,6,7,8,9` and 00Z December 5.
Use `--parameters qpf` for HRRR/RRFS and `--package refs` for REFS.
For a short REFS blend-only replay use the 18Z cycle with
`--leads 27 --parameters refs_qpf_mean_1h,refs_qpf_mean_3h --package refs`. Versions outside NOAA's live
archive may require previously saved messages.

```python
import pandas as pd
from wxanalysis.precipitation import accumulation_total

points = pd.read_parquet("rap-audit/points.parquet")
series = points[(points.station == "KGPT") & (points.parameter == "qpf")]
print(accumulation_total(series, 30, 33))
```
