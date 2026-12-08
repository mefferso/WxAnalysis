# Analyzing an event with WxAnalysis

Start with the [current capability guide](docs/capabilities.md). Gridded NetCDF stores decoded pressure-level values, including NOAA's below-ground values. Use the terrain-screened query or mask before scientific calculations. The guide documents the native diagnostics and moisture transport entry points.

Inspect the current GitHub branch, active workflow and configuration before editing. The latest validated event is named in `published/latest.json`. For a dated event verify the event, initialization cycles, valid times and QC in its manifest before using the numbers. A partial event can be accessed from its own Actions artifact. It will not advance the validated pointer.

Read station CSVs directly through GitHub when binary access is unavailable. Where authenticated artifact download and Python execution are available, load the Parquet point table and select only the relevant compressed NetCDF files and variables. Verify the units, grid-relative wind flags, pressure/native-level definitions, accumulation starts and ends, sampled coordinates, elevation and land mask. Missing values are unknown. Compare forecast hours from different cycles by valid time. Keep model guidance, observations and official forecasts identified explicitly by source.

Frame the forecast problem and test competing scenarios with calculations. For convection, examine the pre-initiation environment and upstream evolution before describing convective changes. Distinguish evidence of moisture transport, instability and forcing from a causal explanation. Avoid comparing hybrid level numbers across models. Rotate vector components and account for native projection/grid spacing before spatial wind derivatives. Name unsupported diagnostics and the additional fields needed to calculate them. Use observations when available and identify independent official forecast sources.

Report expected evolution, timing and geography, model and cycle differences, physical evidence, uncertainty and plausible forecast failures. Give the input model, initialization, valid time, parameter, sampling location and units for numerical claims. Document the calculation well enough to reproduce it. Preserve the source width of accumulation windows and state the spacing of sampled forecast times when discussing threshold onset.

## Numerical work

- Read the latest full product manifest for field origins, observed per-product coverage and expected limitations. For example, RAP pressure-level specific humidity is absent. The diagnostic engine can derive humidity from RH and temperature over liquid water. RRFS provides geometric vertical velocity and HRRR/RAP provide pressure vertical velocity.
- For point time series, extract the artifact and run `wxanalysis-query output --station KBTR --parameter u --pressure 925`. Keep the wind orientation column with the values. For gridded statistics, add `--model`, `--initialization`, `--valid`, `--parameter`, `--pressure` and `--bounds W S E N`. Timestamps match ISO UTC strings in the manifest.
- Calculate native-grid diagnostics with `NativeDiagnostics(grid, surface)`. For RRFS, pressure and surface files are separate. Verify both are from the same initialization and forecast valid time. Retain each result's method, units, input fields and cycle.
- For convection questions, sample the time before echoes first appear, use quiet-environment masks in the same area, and inspect an upstream region at each time. Means can miss a narrow boundary. A threshold crossing between sampled times cannot distinguish local initiation from advection into the box.
- See [Phase 2 methods](docs/diagnostics.md) for package selection, scientific constraints, and how to reproduce the case comparison.
- Add `--netcdf /tmp/subset.nc` to a gridded query when the request resolves to one field. Select model, valid time, initialization, pressure and bounds to minimize the subset. Querying still starts from a downloaded artifact.

- Call `first_threshold(..., duration_hours=1)` for an hourly APCP or ACPCP threshold. Read `threshold_status` and `covered_samples`. Use `convective_partition` for a matched native APCP/ACPCP fraction. The residual is an arithmetic difference and does not establish the storm's dynamical origin.
- For exact UTC requests inspect `exact_coverage` for each model, cycle and valid time. Recover partial artifacts by run ID only after explicitly deciding that the documented coverage supports the comparison.
- Use `track_echoes` from `wxanalysis.storms` for threshold and physical-area object graphs. Keep ambiguous links, coverage gaps and possible upstream entry distinct from local initiation candidates. Use `matched_quiet_environment` before comparing preconvective environments and report any coverage veto. The [Phase 3 storm case](docs/phase3-storms.md) provides the reproducible event and thresholds.
- Read `precipitation_qc` and the manifest's precipitation integrity records before comparing or summing native precipitation. Use `accumulation_total` to compare exact same-lineage paths and retain a veto when they conflict. See [Phase 4.1 precipitation integrity](docs/phase4-1-precipitation.md) for source findings and validation.

- Use [Phase 5 severe diagnostics](docs/phase5-severe.md) for exact-layer UH, 0–3 km CAPE and opt-in native-point severe diagnostics.

- Use [Phase 5 native-grid forcing](docs/phase5-forcing.md) for frontogenesis, Q vectors, isentropic ascent, vapor flux and pressure-layer lapse rates.

- Use [Phase 5 fog and winter diagnostics](docs/phase5-winter.md) for native cloud, snow, precipitation type and soil fields plus sampled wet bulb and gridded freezing crossings.

- Use [Phase 5 REFS guidance](docs/phase5-refs.md) for native ensemble family, threshold and window checks. The compact package is refs; choose refs_extended or pass the exact REFS field identifiers for targeted requests.

## Phase 5.5 investigation default

Use the [supervised operating workflow](docs/phase55-operations.md) and [REFS audit guidance](docs/phase55-refs.md). Start with the meteorological question and four eligible cycles at common UTC valid times. Pull targeted native 2-D ingredients before requesting vertical profiles or forcing diagnostics. Verify exact field coverage, compare observed radar and station data where available, and explicitly distinguish unavailable or quarantined values from zeros. For profile-only work, use severe_point, thermodynamic_point or fog_point with their corresponding depth requirements. Check model land/water class before comparing coastal point diagnostics.
