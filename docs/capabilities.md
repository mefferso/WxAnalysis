# Current WxAnalysis capabilities

WxAnalysis extracts indexed NOAA HRRR, RAP and RRFS GRIB ranges to native grids and nearest-cell point records. The REFS package preserves NOAA point probabilities, spread and the native `avrg` mean–PMM blend. Exact-window coverage and precipitation integrity are in the run manifest. Compare valid times and physical coordinates before comparing cycles or models.

## Pressure-level data

The posterior terrain test is `pressure <= surface_pressure`, with pressures in Pa. Surface pressure must match the model, initialization, valid time and physical grid. For RRFS the companion `surface` product supplies it. An unknown surface pressure removes the level from scientific use. Values precisely at the surface are retained.

Decoded native NetCDF stores the raw isobaric values. Query statistics and selected NetCDF exports mask them by default. For inspection, pass `--raw-pressure`. The run's point and extrema tables keep raw values in `raw_value` and `raw_*` columns, and expose only the screened values in ordinary columns. Legacy point tables without terrain QC require explicit raw access. The manifest reports masked fractions using raw finite cells as the denominator.

`analysis.difference(left, right, variable, left_surface=..., right_surface=...)` intersects the two usable coverage masks and supports separately supplied RRFS companion datasets. `IsobaricMask` is the library entry point for screening locally opened raw grids. `NativeDiagnostics` and `matched_quiet_environment(..., surfaces=...)` use the same test.

The NOAA HRRR 2026-12-05 06Z F003 regional 1000 hPa terrain case retains 175,689 of 259,200 raw finite cells. It excludes 83,511 below ground (32.22% of the raw finite sample). The raw maximum and mean are 300.75 and 294.03 K. The usable maximum and mean are 298.62 and 295.25 K.

## Diagnostic interfaces

Use `wxanalysis-query ROOT --station SITE --model MODEL --initialization UTC --valid UTC --native-diagnostics` on a run with contiguous native pressure, temperature, humidity and height. The routine computes lowest-level, 100 hPa mixed and 300 hPa most unstable parcels. Reported LCL uses physical parcel temperature and dewpoint. CAPE, CIN, LFC and EL use the same virtual-temperature excess integrated in log-pressure, with the LCL and zero crossings included. CAPE sums positive lobes from the first LFC, CIN sums negative work before it, and the last observed downward crossing supplies the EL. An unresolved top reports an open top and sampled CAPE. A profile with no sampled LFC returns zero CAPE/CIN and null LFC/EL. A gap can truncate the parcel profile if at least 300 hPa of contiguous depth remains.

Native kinematics requires collocated terrain and earth-relative winds, or a verified matching projection that supplies their rotation. Bulk shear and helicity extend from the reported first-sample AGL height to the named AGL top. Conventional Bunkers motion uses 6 km of sampled depth and reports its actual bounds. The native column command exposes missing prerequisites per diagnostic. RRFS computed soundings are outside the supported native-column path. Model-native surface CAPE/CIN retains its model-defined parcel convention.

Use `wxanalysis-query ROOT --model MODEL --initialization UTC --valid UTC --moisture-transport 1000 700 --netcdf transport.nc`. The engine integrates earth-relative qV over pressure with piecewise linear interpolation and collocated terrain screening. `--allow-partial-layer` permits a shallower contiguous layer attached to the requested top, and outputs the effective bottom pressure and sampled fraction. The layer cannot extend into unsampled air. RAP isobaric RH is [defined relative to liquid water](https://rapidrefresh.noaa.gov/RAP_var_diagnosis.html). Derived q records that phase convention. Native q does not require an RH phase assumption. Moisture flux convergence is a single-pressure-level horizontal tendency. Advection uses the `-V·∇` sign convention.

Storm detections are connected native composite-reflectivity footprints. Growth above the object threshold over an existing echo above the quiet floor (20 dBZ by default) receives a sub-threshold growth candidate label. Boundary, coverage and sub-area predecessor rules continue to apply.

## Installation and run status

Install reproducible dependencies with `python -m pip install --require-hashes --only-binary=:all: -r requirements-lock.txt`, then install the wheel or running checkout with `python -m pip install --no-deps .`. The CLI can run outside the checkout using packaged YAML. Use `--config DIRECTORY` to override it.

`pipeline.run(..., coverage=...)` writes its manifest and applies the same coverage decision as the CLI. Pass forecast obligations, skipped leads and expected inventory digests if your caller performs discovery. Processing provenance includes build commit, resolved package versions, configuration fingerprints, dependency lock identity and the ecCodes/PROJ environment. Use a committed checkout to build wheels with the exact source identity.

If a run fails unexpectedly, its manifest retains completed product entries and the failure detail. Where available, salvaged point rows are identified as unvalidated. Only a complete dataset with compatible coverage and validated range identity is eligible to update the published pointer. The separate scheduled canary runs deterministic and REFS products and validates its publication payload in a temporary destination.

## Persistent GRIB range cache

Set `WXANALYSIS_RANGE_CACHE_DIR` to a local-disk directory to enable verified GRIB range reuse. Set `WXANALYSIS_RANGE_CACHE_MIB` to a limit from 1 to 65,536 MiB (default 1,024). The limit covers retained payload bytes. SQLite pages and transaction journals require some additional disk space. The cache evicts least-recently-used ranges and bypasses individual ranges over 64 MiB. Every hit verifies its checksum and belongs to one URL, object size, strong ETag or version and byte extent.

Ingestion always retrieves a fresh inventory and probes the current object revision. An ingestion that uses cached bytes rechecks the origin revision before accepting the product. A revision change invalidates the ingestion. An unavailable strong validator bypasses caching. The manifest separates fresh range bytes and requests, cached bytes, hits, misses, errors and rechecks. The planned-byte budget still applies to warm runs.

Use a persistent, POSIX-compatible volume mounted inside the executor to retain the cache across agent sessions. Temporary sandbox paths and hosted runners normally preserve it only for the life of the environment. Keep a separate local cache per executor when the shared storage does not provide SQLite file locks. The cache holds replaceable source ranges and can be rebuilt from NOAA. Persist scientific artifacts and manifests through their normal publication path.

## Phase 5 parameter and diagnostic matrix

The phase-specific matrices list the IDs, source definitions, units, grid or point support, input contracts, limits and tested commands. The REFS inventory snapshot covers all eight audited native product families, including records withheld from analysis.

- [Severe weather and effective-layer diagnostics](phase5-severe.md)
- [Mesoscale and synoptic forcing](phase5-forcing.md)
- [Fog, soil and winter weather](phase5-winter.md)
- [NOAA REFS ensemble guidance](phase5-refs.md)
