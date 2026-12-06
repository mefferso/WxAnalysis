# Muse audit disposition and validation

Audited commit `365274acf782b0b80cb90f27a8edee63534f3098` matched GitHub main at the start. Hosted baseline [Python tests](https://github.com/mefferso/WxAnalysis/actions/runs/47582820033) passed. The audit evidence includes baseline output, reproduction scripts, point tables and manifests. The original HRRR grids were checked against fresh NOAA downloads.

| Finding | Disposition | Evidence and implementation |
| --- | --- | --- |
| WX-01 | Confirmed and fixed | HRRR F003 1000 hPa raw values included 83,511 below-ground finite cells. `isobaric.py` screens grids, new point tables, extrema, diagnostics, matched environments and differences. Physical grid and time provenance protect the RRFS surface join. Tests cover missing or mismatched surface pressure and intersecting comparison masks. |
| WX-02 | Confirmed and fixed | The baseline locked two direct packages while most transitive dependencies floated. `requirements-lock.txt`, workflow installs and `environment.py` now identify the dependency graph, Git commit, Python, effective configuration, ecCodes API and definitions, PROJ data and HDF5. |
| WX-03 | Partially substantiated | Two buoyancy paths were a structural error. The 1,784 J/kg alternative double-applies a correction in MetPy 1.7.1. The corrected synthetic result is 1,562.8 J/kg CAPE, −33.2 J/kg CIN, 929.95 hPa LCL, 864.03 hPa LFC and 243.89 hPa EL. Virtual-temperature crossings and signed work now share one path. Separate analytic and observed references are below. |
| WX-04 | Confirmed and fixed | A direct programmatic run now finalizes against its supplied coverage, revised inventory and cycle obligations and writes the manifest. The publisher checks the same policy. Direct library regression rejects a revised inventory even without CLI involvement. |
| WX-05 | Confirmed and fixed | Injecting an unexpected post-decode `KeyError` leaves a failed manifest and completed grid entry. Unvalidated point salvage receives a separate filename. Publication rejects the failed run. |
| WX-06 | Confirmed and fixed | The baseline used a CWD-relative configuration path. The installed wheel packages default YAML and carries its build revision. Tests run outside the checkout in a fresh wheel environment. The explicit configuration override remains available. |
| WX-07 | Partially substantiated | The native column and gridded moisture-transport functions now have documented CLI interfaces. Model surface CAPE/CIN is labeled model-defined. Observational and model native diagnostics report prerequisites for kinematics. RRFS computed sounding generation, effective inflow and broad additional products remain separate capability work. |
| WX-08 | Confirmed and fixed | A synthetic 30 dBZ echo under a new 35 dBZ object reproduces the old local-initiation label. The revised tracker records preceding footprint reflectivity and assigns a growth candidate above the quiet floor. |
| WX-09 | Confirmed and fixed | `NativeDiagnostics.calculate()` marks the moisture diagnostic single-pressure-level horizontal `−div(qV)`. Advection output records the `−V·∇` sign. Column convergence is new capability work. |
| WX-10 | Capability enhancement rather than defect | Existing fields and sampled inversion summaries support manual investigation. A fog/stratus decision product, weather attribution and marine methods remain outside this phase. |
| WX-11 | Auditor interpretation incorrect | [NOAA RAP documentation](https://rapidrefresh.noaa.gov/RAP_var_diagnosis.html) explicitly defines isobaric RH over water. Keep the liquid convention and record it in humidity-derived products. Native SPFH has a separate source label. |
| WX-12 | Partially substantiated | Analytic constant qV and terrain tests validate the sign, interpolation, and supported pressure depth. Partial integration can use a contiguous, shallower layer and reports its effective bottom and fraction. Without a valid sample at or bracketing the physical lower boundary, it abstains from extrapolating there. The reported fraction makes this difference visible. |
| WX-13 | Confirmed and fixed | The audit's repeated range transfer reproduced. The optional persistent store deduplicates verified strong revisions, validates hits with SHA-256, uses transactional LRU eviction and keeps fresh origin validation. Cold/warm results below. |
| WX-14 | Confirmed and fixed | A synthetic record matching two requested parameter identities now produces a descriptive ambiguity error instead of overwriting one request. |
| WX-15 | Confirmed and fixed | Unknown inventory levels and inconsistent instantaneous GRIB step semantics now fail validation. Known HRRR, RAP, RRFS and REFS workflows pass. |
| WX-16 | Partially substantiated | The original generic 9999 argument does not establish missingness. NOAA [template 5.2](https://www.nco.ncep.noaa.gov/pmb/docs/grib2/grib2_doc/grib2_temp5-2.shtml) explicitly encodes complex-packing missing management. Regression fixtures preserve a valid 9999 beside an encoded missing point. Bitmap handling remains explicit. No live configured field with this failure was identified in Muse's case. |
| WX-17 | Confirmed and fixed | The original fallback emitted unknown orientation as usable. The decoder now records a field error and keeps the product partial. Kinematics and comparisons require known compatible orientation. |
| WX-18 | Confirmed and fixed | Dry q=0 is valid, a gap below the accepted top truncates a parcel only if 300 hPa remains, and mixed-parcel lift retains the real environmental profile including the 100 hPa boundary. A gap without enough continuous depth still prevents the calculation. |
| WX-19 | Confirmed and fixed | Native pairs with a small component excess and two known packing bounds get `within_packing_uncertainty`. Fractions and residuals abstain for those pairs. Existing window-integrity vetoes still take precedence. |
| WX-20 | Partially substantiated | Shear and SRH now use actual AGL top endpoints and report the first sampled height. Kinematics requires declared earth-relative components or a verified rotation. Bunkers preserves its sampled six-kilometer depth and exposes its bounds. A full pressure–height consistency QC remains pending. |
| WX-21 | Capability enhancement rather than defect | Current scores describe the documented collocated sample. Terrain-relative adjustments need a separately validated lapse-rate strategy, and categorical metrics, reporting resolution and lead-zero metadata can be added independently. |
| WX-22 | Partially substantiated | The increment bound is appropriate for verified scaled lossless representations, including the lossless JPEG2000 RAP controls. Unsupported encodings or lossy JPEG are rejected instead of assigned the same numerical bound. NOAA documents the [JPEG2000 compression flag](https://www.nco.ncep.noaa.gov/pmb/docs/grib2/grib2_doc/grib2_temp5-40.shtml). |
| WX-23 | Not reproduced | Signed spacing follows the geographic gradient. Both axes reversed on a projected Lambert test grid produce identical divergence after remapping. Existing checks reject malformed or irregular grids. |
| WX-24 | Partially substantiated | Added cache logging, SHA-pinned Actions, hash-locked workflow installs, dependency update configuration and scheduled real NOAA checks. Unverified object revisions cannot publish. The [operational NOAA RRFS/REFS registry](https://registry.opendata.aws/noaa-rrfs-ops/) confirms the configured bucket. Additional projection support, sub-hourly ingestion, static supply-chain analysis and broad pipeline restructuring remain outside this pass. |
| WX-25 | Partially substantiated | Fixed dry-limit theta-e, added interval censoring for first instantaneous exceedances, recorded an explicitly unavailable REFS contributor count when absent, and normalized malformed rate interval errors. The published footprint metric and conservative distance approximation remain documented limitations. A future native REFS identity change triggers a field error requiring inspection of new GRIB metadata. |

## Scientific validation

The baseline reference script returned 1,563 J/kg from the normal MetPy path and 1,784 J/kg when passed temperatures that had already been converted to virtual temperature. [MetPy v1.7.1](https://github.com/Unidata/MetPy/blob/v1.7.1/src/metpy/calc/thermo.py) performs virtual correction internally. [MetPy #3857](https://github.com/Unidata/MetPy/issues/3857) describes the pressure-level ambiguity from handing virtual temperatures to routines that may recompute condensation. WxAnalysis uses physical parcel temperature and dewpoint for condensation, then virtual-temperature excess for buoyancy crossings and energy. Tests also check multiple buoyant lobes and an unresolved EL at the top of the available sounding.

The radiosonde reference uses a Bolton LCL, independently integrated pseudoadiabatic ascent, and adaptive quadrature of each positive and negative buoyancy lobe. The two 12Z 2026-12-05 observations came from the [Iowa Environmental Mesonet radiosonde archive](https://mesonet.agron.iastate.edu/archive/raob/). Run `python examples/audit_raob_reference.py tests/fixtures/{klix,koun}_raob_20261205.csv`.

| Site and method | CAPE J/kg | CIN J/kg | LCL hPa | LFC hPa | EL hPa |
| --- | ---: | ---: | ---: | ---: | ---: |
| KLIX, independent reference | 538.05 | −9.17 | 1010.52 | 946.22 | 280.15 |
| KLIX, WxAnalysis | 528.15 | −9.50 | 1010.23 | 945.43 | 280.25 |
| KOUN, independent reference | 0 | 0 | 933.50 | Unobserved | Unobserved |
| KOUN, WxAnalysis | 0 | 0 | 933.38 | Unobserved | Unobserved |

Fresh HRRR, RAP and RRFS from the NOAA 06Z 2026-12-05 cycle completed F003 for temperature, QPF and the pressure mask. The RRFS prslev and 2dfld joined at the same model, cycle, valid time and physical fingerprint. A separate NOAA REFS F003 run completed mean–PMM blend, spread and two point probabilities. The terrain case independent raw-array calculation reproduced the query counts and moments. The 83,511 masked cells are 32.22% of the 259,200 finite raw samples or 27.65% of the full rectangular grid, which includes cells outside the requested domain.

The native-diagnostics CLI also completed a real 44-level HRRR native profile at KLIX for the 06Z F003 forecast. At the collocated cell (30.34035°N, 89.81971°W), lowest-level CAPE/CIN were 541.55/−50.90 J/kg. The sampled wind layer began at 10.86 m AGL. Bulk shear from that sample to 6 km AGL was 11.80 m/s and right-mover SRH through 1 km AGL was 31.43 m²/s².

The moisture-transport CLI completed the same HRRR forecast over the local domain from 1000 to 700 hPa with partial layers enabled. It produced 36,207 finite vectors with 925 or 1000 hPa effective bottoms and domain means of 62.49 kg m⁻¹ s⁻¹ eastward and 157.80 kg m⁻¹ s⁻¹ northward.

## Cold and warm range-cache benchmark

Same NOAA 06Z 2026-12-05 initialization across HRRR, RAP and RRFS. Each pair used a fresh SQLite cache for the cold run and the same cache for the warm run. Same local domain, 925/1000 hPa temperature, 2-m temperature and QPF. Four products per run, because RRFS has separate pressure and surface objects. Foreground wall time includes Python startup, inventories, origin probes, I/O, decode, QC and file writing. Range wait includes the final revalidation of warm hits. Peak RSS is the peak child-process RSS. Network byte counts are actual successful GRIB range payloads and exclude index text, one-byte probes, request/response headers and retransmission.

| Lead | Wall cold → warm, s | Range wait cold → warm, s | Decode/sample cold → warm, s | Peak RSS cold → warm, MiB | GRIB payload cold → warm, bytes | Cache disk, bytes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| F002 | 41.40 → 39.14 | 12.97 → 10.46 | 3.07 → 3.00 | 309.0 → 309.8 | 11,280,234 → 0 | 11,333,632 |
| F003 | 41.84 → 41.11 | 13.22 → 12.38 | 3.35 → 3.07 | 311.9 → 308.9 | 11,532,625 → 0 | 11,595,776 |
| F004 | 43.31 → 40.25 | 14.08 → 12.55 | 2.98 → 3.18 | 306.4 → 310.6 | 11,709,746 → 0 | 11,767,808 |

Cold runs made 18 range requests and recorded 18 misses per run. Warm runs recorded 18 hits and four final origin rechecks per run. All cold/warm grid values, precipitation QC arrays and station values matched. Output artifacts occupied about 3.0 MiB per run. The median paired wall saving was 2.26 s, with no consistent change in decode or memory. Each worker now reuses an HTTP session across its ranges. The pair design isolates cache use after that change, so it provides no separate session-reuse speed estimate. Always-on inventory and origin revalidation continue to dominate short cached runs in this environment.

To reproduce, repeat each lead twice with the same cache directory and separate output directories. Start each lead with a new cache directory.

```bash
export WXANALYSIS_RANGE_CACHE_DIR=/path/to/persistent-disk/f003
export WXANALYSIS_RANGE_CACHE_MIB=100
wxanalysis --models hrrr,rap,rrfs \
  --exact hrrr=2026-12-05T06:00Z --exact rap=2026-12-05T06:00Z --exact rrfs=2026-12-05T06:00Z \
  --leads 3 --domain local --vertical pressure \
  --parameters temperature,temperature_2m,qpf --pressure-levels 925,1000 --output cold
# Repeat with --output warm and keep the cache directory.
```

The cache is reusable across processes and across agent tasks only when the same local-disk volume is mounted by the executor. Configure a persistent mount if cross-task reuse is required. The benchmark demonstrates process-to-process reuse in one executor. It makes no assertion about reuse across different hosted executors.
