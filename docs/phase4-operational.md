# Phase 4 operational integration

## Common UTC valid times

Use `--valid` without `--exact` to find the newest eligible cycle per model with
indexed fields at every requested valid time. An explicit `--exact MODEL=TIME`
pins that model and can be combined with discovery for the other models.
`--init` fixes the latest allowable discovery cycle and `--lookback-hours`
controls the search from that anchor (default 30 hours). Specify whole UTC
hours with a time-zone offset. Use `--cycles N` to require more than one complete
cycle per model. Two forecast hours from different cycles are never spliced into
a single candidate cycle.

```sh
wxanalysis --models hrrr,rap,rrfs --init 2026-12-05T17:00Z \
  --valid 2026-12-05T18:00Z,2026-12-05T19:00Z --vertical pressure \
  --parameters temperature_2m,dewpoint_2m,u_10m,v_10m,visibility \
  --domain=-91.5,29.5,-89.5,31 --output dec05-weather
```

Read `discovery.json` for attempted cycles, horizon, checked products,
normalized index SHA-256, field/level expectations and the first reason a
candidate was skipped. Rejections stop at the first definitive failure.
Packaged fields can have configured exclusions by model and forecast hour.
Explicit field overrides require those fields at every discovered time.
An index is only preflight evidence. Decoded GRIB identity and QC still determine
coverage in `manifest.json`. A changed index between discovery and ingestion
vetoes publication. A missing requested cycle or valid time remains visible in
`exact_coverage` and prevents the latest pointer from advancing.

On Dec. 5 the run above selected 17Z HRRR and RAP and 15Z RRFS. The latter
fell back because the 17Z and 16Z requested surface inventories were unavailable.
The two valid times and all six products completed with 240 forecast point rows.
A separate GDAL extraction from the official NOAA GRIB byte range at the stored
KBTR HRRR F001 sample location yielded 298.863312 K, matching the published
precision of the WxAnalysis value.

## METAR verification

```sh
wxanalysis-verify dec05-weather
wxanalysis-verify dec05-weather --observations dec05-weather/verification/awc_metar.json \
  --output verification-replay
```

The [Aviation Weather Center API](https://aviationweather.gov/data/api/) provides
time-stamped NOAA reports for requested stations, with approximately 30 days of
online history. The verifier archives the parsed source reports, original METAR
strings, request URL, response digest and original analysis cutoff. It uses
the observation timestamp, with a nearest report within ±15 minutes by default.
Select the earlier report on a tie. At a single timestamp an unambiguous
correction supersedes other reports. The match records gaps, ambiguities and
future valid times. Initialization-hour analyses are excluded from forecast scores.

Temperature and dewpoint are compared in °C, and collocated 10-m wind-component
magnitudes are compared with sustained METAR wind converted from knots. Wind
direction and gusts are outside this verification. The nearest modeled cell
must be within 1.5 nominal model grid lengths of the observing station, and the
configured location must be within 5 km of the AWC location. Pairs include grid
coordinates, model terrain, observing location and time offsets. No elevation
or land-use corrections are applied. This is a native grid-to-station comparison.

Visibility uses 1/4 and 1 statute mile contingency counts with `<=` as the event,
preserving censored report values such as `M1/4SM` and `10+`. An observation
that does not resolve the event contributes to the unresolved count. A METAR
visibility threshold alone does not attribute the restriction to fog. The
per-model and lead scores are descriptive and may cover different stations
or dates. Filter `pairs.csv` to a common station/time sample before comparing skill.
The first comparison matched 42 of 48 model–station–time combinations.
At KMSY, the 1753Z report's `T02610222` independently gives 26.1 °C, against
24.900812 °C in HRRR at 18Z, an error of −1.199188 °C.

## Catalog and cache

```sh
wxanalysis-catalog published dec05-weather --model hrrr --parameter temperature_2m \
  --valid 2026-12-05T18:00Z --bounds -92 29 -89 32
WXANALYSIS_CACHE_DIR="$HOME/.cache/wxanalysis" wxanalysis --inventory-only
```

Search exported directories or the hosted catalog by event substring, model,
initialization, exact valid time, available parameter, overlapping bounds or run
status. Each successful hosted publication adds a run record with an Actions
artifact link and expected expiration. Expiration comes from configured
retention. Artifact retrieval still depends on GitHub access and availability.
Existing `published/latest/manifest.json` is searchable before the first catalog
entry is created.

The optional disk cache stores only parseable positive NOAA indexes keyed by
object URL, with a ten-minute freshness limit. Repeated queries can work from
existing exported data without downloading GRIB again. Binary GRIB ranges still
follow the same bounded I/O and identity checks. Delete the optional index
directory to reclaim cache space or force fresh inventories.

## Operational REFS

```sh
wxanalysis --models refs --package refs --init 2026-12-05T12:00Z \
  --valid 2026-12-05T18:00Z,2026-12-05T19:00Z --vertical pressure \
  --domain=-91.5,29.5,-89.5,31 --output dec05-refs
```

The [NOAA operational RRFS/REFS archive](https://registry.opendata.aws/noaa-rrfs-ops/)
provides the 00/06/12/18Z CONUS REFS ensemble products. The supported subset is
NOAA's 1-h and 3-h weighted APCP mean, 2-m temperature spread, point probability
of visibility below 400 m, and point probability of temperature below 273.15 K.
The 3-h weighted mean is available only at leads divisible by three.
The supported forecast horizon is F001–F060. GRIB product definition, generating
process, derived type, threshold identity, native window, exact valid time
and value ranges are checked during decode. Native percent probabilities retain
their underlying threshold units. Means and spreads carry the encoded contributor
count. No equally weighted member fraction is inferred from the percent fields.
Individual members, neighborhood probabilities, and derived calibration are
outside the validated scope.

The real REFS run completed six products, yielding 72 station rows. Independent
NOAA byte-range extraction using GDAL reproduced the F006 KASD 1-h mean
(0.002230 kg m⁻²), the KHUM 3-h mean (0.009450 kg m⁻²), the KNEW temperature
spread (1.581616 K), and the KNEW below-400-m point probability (14.5%).
The F007 export correctly lacked a 3-h mean. The selected F006 freezing
probability was 0% at KBTR in both decoders.

## Timing and hosted runs

Product timings separate time spent getting the inventory, planning byte ranges,
waiting on ranged downloads, decoding and sampling, and writing NetCDF.
Waiting is wall time exposed after download/decode overlap. It can include proxy,
server or network delays. Manifest totals track discovery and ingestion separately.
The storm example accepts `--timings FILE`, and METAR scores include retrieval
and matching time.

The REFS sample used 8.66 MiB of selected GRIB. Discovery took 17.2 s and
ingestion 26.7 s, including 19.0 s of range wait and 2.9 s of decode/sampling.
The nine December storm graphs and matched comparison took 35.2 s including
opening grids and writing the graph. Matched sampling took 0.19 s. AWC retrieval
took 2.86 s and matching/scoring 0.12 s for the deterministic sample.
These timings describe these requests and this execution environment.

The hosted dataset workflow accepts common UTC valid times as well as lead
hours. Enable `verify_metar` to include observation verification in the artifact.
Uncheck `publish` for ad hoc validation without advancing the latest dataset.
PRs touching the workflow run rolling real-data deterministic and REFS checks.
They upload artifacts and validate the publication payload in a temporary
directory using read-only repository access. A manual main-branch run with
publication enabled is the path that writes the catalog and latest pointer.

Phase 4 storm regression and real-data reproduction are documented in the
[storm audit](phase3-storms.md). [Issue #15](https://github.com/mefferso/WxAnalysis/issues/15)
tracks the separate RAP discrepancy between overlapping native precipitation
windows. Study those windows independently until their additivity is established.
