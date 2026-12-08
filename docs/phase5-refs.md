# Phase 5 NOAA REFS CONUS

See the [Phase 5.5 REFS remedies](phase55-refs.md) for current comparator and conditional-statistic definitions.

The native inventory audit queried all eight operational [NOAA REFS CONUS product families](https://www.nco.ncep.noaa.gov/pmb/products/refs/) for December 6, 2026 00 UTC f01/f06/f12/f24/f36/f48/f60 and 12 UTC f06/f24. The [inventory CSV](phase5-refs-inventory.csv) groups 404 distinct mnemonic, level, window and tag definitions from 72 NOAA inventories. Recover an original inventory at the URL below, substituting the cycle, forecast hour and family from the CSV.

```text
https://noaa-rrfs-ops-pds.s3.amazonaws.com/refs.20261206/00/ensprod/refs.t00z.prob.f06.conus.grib2.idx
```

## Selectable fields

All are native NOAA REFS CONUS grid and point samples. The [YAML registry](../config/parameters.yaml) lists each exact identifier and level. The [REFS definitions](../src/wxanalysis/refs.py) specify each threshold, template, family and underlying unit. Probabilities return percent. Their threshold retains the native physical unit separately.

| Field or identifier pattern | Native family | Level, units or probability rule |
|---|---|---|
| refs_reflectivity_pmm | pmmn | Entire-atmosphere composite reflectivity, dBZ |
| refs_reflectivity_nbhd_gt_{10,20,30,40,50}dbz | prob neighborhood | Composite reflectivity greater than the named dBZ |
| refs_uh_2_5km_pmm, refs_uh_2_5km_spread | pmmn, sprd | MXUPHL for 2–5 km AGL, m² s⁻² |
| refs_uh_2_5km_nbhd_gt_{25,75,150} | prob neighborhood | MXUPHL greater than the named m² s⁻². The ensemble file uses forecast lead and does not encode the member maximum window. |
| refs_cape_ml90_{mean,spread}, refs_cin_ml90_{mean,spread} | mean, sprd | 90–0 hPa pressure offset above ground, J kg⁻¹. Signed CIN means are retained. |
| refs_cape_ml90_gt_{500,1000,1500,2000,3000}, refs_cin_ml90_lt_{0,neg_50,neg_100,neg_400} | prob point | Encoded greater-than CAPE and less-than CIN thresholds. Read the separately reported inclusive producer-reference comparator. |
| refs_srh_0_3km_{mean,spread}, refs_srh_0_3km_gt_{100,200,400} | mean, sprd, prob point | 0–3 km AGL SRH, m² s⁻² |
| refs_visibility_{mean,spread}, refs_visibility_below_{400,800,1600,3200,4829,6400,8049}m | mean, sprd, prob point | Surface visibility, m. Moments are conditional per the tagged producer. |
| refs_ceiling_{mean,spread}, refs_ceiling_below_{152p4,305,610,915,1372,1830,3050}gpm | mean, sprd, prob point | NOAA cloud ceiling, gpm. Moments are conditional and referenced to AGL per the tagged producer. |
| refs_wind_10m_{mean,spread}, refs_wind_10m_nbhd_gt_{10p3,15p4,18p01,20p6,25p72,30p9}ms | mean, sprd, prob neighborhood | 10 m wind speed, m s⁻¹ |
| refs_temperature_2m_{mean,spread}, refs_temperature_below_freezing | mean, sprd, prob point | 2 m temperature, K, with probability for T < 273.15 K |
| refs_qpf_mean_{1,3}h | avrg | NOAA mean–PMM blend, kg m⁻² |
| refs_qpf_{simple_mean,spread,lpmm}_{1,3,6}h, refs_qpf_pmm_{1,3}h | mean, sprd, lpmm, pmmn | Distinct exact-duration products, kg m⁻² |
| refs_qpf_{1,3,6,12,24}h_nbhd_gt_*mm | prob neighborhood | Each published configured threshold from 12.7 to 203.2 mm water equivalent, where available for the named interval |
| refs_qpf_{1,3,6}h_eas_gt_12p7mm | eas | NOAA ensemble agreement scale for precipitation over 12.7 mm |
| refs_snow_{mean,spread}_{1,3,6}h, refs_snow_{1,3,6}h_nbhd_gt_*m | mean, sprd, prob neighborhood | Native snowfall depth, m, with exact threshold/window combinations in the registry |

NOAA product families are identified from the source object as well as the GRIB template and process. A product called a weighted ensemble mean in the index can be a simple mean, PMM, LPMM or avrg blend according to its family. The manifest records the ensemble family, statistic, original index tags, GRIB template/process, encoded threshold limits and counts, and start/end valid times. A derived mean/spread carries the encoded member count where confirmed. The probability inventory's denominator is retained in the raw tags and the GRIB forecast-probability count remains separate from a verified contributor count. The NOAA implementation describes current and lagged RRFS deterministic and ensemble membership with current and lagged HRRR contributions over CONUS. [NOAA implementation notice](https://www.weather.gov/media/notification/pdf_2026/scn26-48_RRFS_and_REFS_Implementation.pdf)

Point, neighborhood and EAS products remain distinct. The sampled GRIB and implementation notice provide no kernel or radius for the ingested neighborhood fields. The metadata marks it unresolved. The sample MXUPHL products encode a forecast lead and height layer. They lack the member time-window metadata necessary to compare them as exact deterministic one-hour maxima.

## Product limitations from live metadata

- REFS gust probabilities and 0–3 km UH were absent in the audited CONUS product inventories. Use the exact verified 10 m wind speed or 2–5 km UH fields when those physical quantities fit the investigation.
- Native categorical precipitation probability records carry the literal tag `prob >=1 <0` and encode probability type 2 with lower limit 1 and upper limit 0. That interval is inconsistent with an ordinary categorical threshold probability, so these values remain outside the supported registry.
- The flash-flood and recurrence family was inventoried and sampled. Decoded PPFFG and APCP records had apparent negative probability values in the Gulf Coast region. The f06 ranges included approximately −10% with intermediate negative half-point steps. Their interpretation requires NOAA documentation for scaling and missing support. The fields are withheld from scientific queries.
- Other EAS thresholds, fields outside the catalog, and ensemble-member retrieval are outside this ingest increment. The source inventory preserves their published distinctions.

## Usage and validation

```sh
wxanalysis --models refs --package refs_extended --exact refs=2026-12-06T00:00Z --leads 6 --output refs
wxanalysis-query refs --model refs --initialization 2026-12-06T00:00Z --valid 2026-12-06T06:00Z --parameter refs_reflectivity_nbhd_gt_40dbz
wxanalysis --models refs --package refs --parameters refs_qpf_24h_nbhd_gt_25p4mm --exact refs=2026-12-06T00:00Z --leads 24 --output refs24
```

Compare threshold probabilities across matching UTC valid times and accumulation windows. For heavy rainfall, compare a short-duration neighborhood exceedance with an exact same-duration deterministic precipitation window and examine EAS behavior independently. For aviation or fog, combine point ceiling and visibility probabilities with deterministic near-surface profiles. For winter precipitation, compare the native snow-depth probabilities with temperature profiles and deterministic precipitation type.

All 115 configured definitions matched the real f24 inventory at 00 UTC. Targeted live ranged tests exercised seven product families across f06 and f24, including a 24-hour threshold listed as a day in the wgrib2 inventory, and checked its actual GRIB start/end. The existing small refs package remains available to limit transfers. Synthetic tests enforce source family, threshold operator, neighborhood-vs-point separation, duration and native signed CIN.

The f06 extended example selected 3.24 MB of GRIB ranges. The nine-field f24 verification across six distinct native forecast statistics selected 11.77 MB. These are the selected byte counts, before reuse by the range cache.
