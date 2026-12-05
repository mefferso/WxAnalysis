# Data sources and scientific conventions

| Model | NOAA cloud product | Resolution | Vertical coverage |
| --- | --- | --- | --- |
| HRRR | `wrfprs` for grids, `wrfnat` for profiles | 3 km | Selected pressures and selected hybrid levels |
| RAP | `awp130pgrb` for grids, `awp130bgrb` for land mask and profiles | 13 km | Selected pressures and selected hybrid levels |
| RRFS | Operational `prslev.3km` and `2dfld.3km`, CONUS | 3 km | Selected pressures |

NOAA inventories and announcements include [HRRR products](https://www.nco.ncep.noaa.gov/pmb/products/hrrr/), [RAP products](https://www.nco.ncep.noaa.gov/pmb/products/rap/), [RRFS products](https://www.nco.ncep.noaa.gov/pmb/products/rrfs/), and [NWS Service Change Notice 26-47](https://www.weather.gov/media/notification/pdf_2026/SCN26-47_Retirement_of_NAM_SREF_HREF_HiresW_NAM_MOS_aad.pdf). The last confirms the November 3, 2026 retirement of NAM, SREF, HREF, HiResW and NAM MOS.

The source makes exact HTTP range requests using the offset in the NOAA index. GRIB submessages that share an offset are decoded together. ecCodes validates WMO parameter identity, level, initialization, valid time and accumulation windows before accepting data. The grid bounding box is cropped to the smallest covering rectangle with values outside the requested box masked. Points use nearest in-domain cell centers by WGS84 distance. Always inspect the exported sample distance, land mask and terrain for coastal interpretation. Configured elevations are approximate site metadata.

The package reports missing fields per product and level. A failed or missing requested GRIB product normally prevents publishing. Horizon exclusions and known optional omissions have separate statuses. Analysis-hour QPF is omitted because it has no forecast accumulation interval. The RAP pressure product provides relative humidity and omits specific humidity. RAP native specific humidity is available as a profile. The RRFS products used here have no native profiles. No parcel or storm-motion proxy is exported.

## Files and metadata

- `manifest.json`: event, model cycle discovery, product coverage, selected bytes, QC, source and retrieval date, and forecast hours beyond documented model horizons.
- `grids/MODEL-CYCLE-fLEAD.nc`: one grid for each primary forecast product. RRFS separates pressure and surface records, identified by `-surface.nc`. Coordinates include native grid row and column, 2-D geographic latitude/longitude, projection metadata, UTC reference time, UTC valid time and forecast period. QPF variable suffixes identify accumulation-start and end lead hours.
- `points.parquet` and `points.csv`: one row per parameter, station, vertical coordinate, model initialization, forecast lead and accumulation window. Model terrain and coastal context are joined only when sample coordinates match. A blank CSV value represents a masked sample.
- `extrema.parquet`: min, max and max coordinates on the native subset for each available gridded field and time.
- `temperature_comparison.csv`: same-valid-time 2-m temperatures with a separate column for each model/cycle.
- `published/latest/*.csv`: parameter-limited per-station text exports, sampled and capped at 1,400 rows. The latest pointer records exact paths and row counts.

Temperature and moisture are stored in source physical units, such as K and kg/kg. Wind components retain the GRIB coordinate orientation. Precipitation is an accumulation and retains interval metadata. The nearest-cell method performs no interpolation. Isobaric values are native product output and may include model extrapolation below terrain.

## Python analysis

```python
import pandas as pd
from wxanalysis.analysis import compare_points, open_grid, points_at

points = pd.read_parquet("output/dec06/points.parquet")
print(compare_points(points_at(points, "KBTR"), "temperature_2m"))
with open_grid("output/dec06", "hrrr", "2026-12-05T00:00Z", 30) as grid:
    print(grid.temperature.sel(pressure=850).max())
```

Select only the needed file, forecast lead and variable. The first-threshold utility returns the first *sampled* exceedance. It does not estimate the true onset between leads. The comparison utility aligns valid time, station, vertical coordinate, units and duration, rejects native-level comparisons across models, and rejects grid-relative wind components. General gradient, regridding and parcel diagnostics, observational ingestion, broader model support and dedicated APIs remain future work.

## Hosted validation

[GitHub Actions run 47477756443](https://github.com/mefferso/WxAnalysis/actions/runs/47477756443) ran the December 6 smoke test on the 06Z valid time. It published four NetCDF files and 966 point/profile rows from 52.9 MiB of selected GRIB. HRRR and RRFS initialized December 5 at 00Z (F030), and RAP initialized December 4 at 21Z (F033). The artifact contents were downloaded through the GitHub connector, checked against GitHub's ZIP SHA-256 and reopened in Python. The GitHub connector also read the public pointer and station CSV. This was a one-time verification on the initial merge. The trigger was removed after the run.

The [operational RRFS data registry](https://registry.opendata.aws/noaa-rrfs-ops/) documents hourly deterministic runs to F018 and the 00/06/12/18Z cycles to F084. The application checks the published index for each selected file because source coverage and archive lag can vary.
