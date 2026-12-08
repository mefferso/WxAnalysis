# Phase 5.5 supervised operational workflow

Start from the question and common valid UTC window. Discover the four most recent eligible cycles with field coverage. Use a narrow parameter selection first and record each missing model/lead/field from the manifest. Compare timing, coverage and geography before selecting a small number of vertical profiles to test mechanisms. Supplement WxAnalysis with collocated observations, radar history and independently sourced guidance where useful. Mark incomplete coverage and unsupported diagnostics explicitly.

| Question | Package and prerequisites | Use |
|---|---|---|
| Exact native severe ingredients | severe or rrfs_severe, optionally --parameters | Compare matched windows. HRRR/RRFS exact hourly max UH, with RRFS instantaneous UH separate. |
| Effective severe sounding | severe_point with HRRR/RAP, model terrain and collocated winds | --severe-profile. Retains all 50 native levels and avoids pressure-grid inputs. |
| Thermodynamics only | thermodynamic_point with HRRR/RAP | --native-diagnostics for parcels, or --wet-bulb-zero-profile for independent crossings. Full depth, no wind transfer. |
| Shallow fog layer | fog_point with HRRR/RAP | --boundary-layer-profile. Lowest 10 hybrid levels. Supplements native 2-D fog fields and observations. |
| Native forcing | forcing_front or forcing_qg, optionally --pressure-levels | Specify pressure and bounds on output. Leave margin around the region of interest for native derivatives and optional Gaussian smoothing. |
| REFS scenario comparison | refs or refs_extended with exact --parameters | Check probability semantics, product family, membership and accumulation start/end. |

```sh
wxanalysis --models rap --cycles 4 --package severe --parameters cape_0_3km,effective_srh_native --valid 2026-12-06T05:00Z,2026-12-06T06:00Z --init 2026-12-06T00:00Z --output ingredients
wxanalysis --models rap --package severe_point --exact rap=2026-12-06T00:00Z --leads 6 --point KPAH,37.060,-88.774,125 --domain=-89.15,36.83,-88.40,37.30 --output profile
wxanalysis-query profile --model rap --station KPAH --initialization 2026-12-06T00:00Z --valid 2026-12-06T06:00Z --severe-profile
wxanalysis-query forcing --model hrrr --initialization 2024-04-10T00:00Z --valid 2024-04-10T12:00Z --grid-diagnostic q_vectors --smooth-km 10 --pressure 700 --bounds -91 29 -89 31 --netcdf q700.nc
```

## Interpretation and remaining scientific limits

- Effective STP uses the surface-gated formulation. The first native parcel is a surface proxy only when its height is within 50 m AGL. If a first qualifying parcel follows a continuous run of failed sampled parcels with a failed sample above 50 m and gaps no larger than 300 m through the inflow base, classify the sampled inflow as elevated and set STP to zero. A bracket spanning the near-surface limit or a poorly resolved gap is ambiguous. A truncated or unresolved layer returns unavailable. The 50/300 m values are sampling limits for this implementation, not climatological tornado thresholds. SCP, effective SRH and effective shear retain their own prerequisites. Undefined Bunkers deviation leaves motion and dependent SRH unavailable while preserving mean wind and available bulk shear.
- Effective tops depend on the parcel method. WxAnalysis resolves sampled CAPE and CIN using its virtual-buoyancy integration in log pressure and stops at the last qualifying contiguous sample. SHARPpy uses its own fast parcel CAPE/CIN and layer termination. On the identical KASD column the baseline methods differ by about 95 hPa at the top. Agreement on the hodograph integral with imposed endpoints does not resolve that parcel-method discrepancy. DCAPE here uses MetPy's 700–500 hPa minimum-theta-e parcel and retains signed net work to the lowest level, while SHARPpy selects a layer-mean source. Signed descent work is not an estimate of negative kinetic energy.
- Native CANGLE retains NOAA's method and encoded 0–500 m layer. Public UPP CALHEL2 combines a layer-mean shear with ground-relative Bunkers motion, while textbook endpoint shear and alternate motions can yield a materially different angle. The archived producer build is not attested. [UPP source](https://noaa-emc.github.io/UPP/CALHEL2_8f_source.html)
- Full-domain projected derivatives run before geographic or pressure clipping. With --smooth-km, frontogenesis and Q vectors filter their inputs using a projected Gaussian standard deviation and full support through three sigma. Masked terrain and surrounding unsupported kernels remain masked. Compare raw and filtered fields and check geostrophic speed against actual wind. Q convergence is a dry balanced forcing proxy. Convectively amplified gradients and large local Rossby number limit that interpretation. An optional filter reveals scale sensitivity and does not remove convective feedback reliably.
- RAP native WBZ is quarantined for new and legacy query artifacts. Use --raw-wbz for forensic access. The archive uses fixed surface 245, and the contaminated messages are finite with no bitmap. Public UPP documentation identifies the native field, but the evidence does not resolve the exact deployed RAP producer defect or a reliable mask. A separately derived Normand crossing keeps actual level brackets, distinguishes no sampled crossing from ambiguous/underresolved/incomplete data, and compares the native crossing only on the same grid cell. A corroborated point does not release the native field into ordinary queries. [UPP field table](https://upp.readthedocs.io/en/upp-srw-v2.2.0-docs/UPP_GRIB2_Table_byID.html)
- Freezing-level output separately counts exact-zero contacts and physical transitions. The all-warm/all-cold flags apply only to supported isobars. Isentropic pressure and ascent can be computed without humidity while the vapor output records missing prerequisites. Read each field's AGL or MSL reference. Keep cloud base separate from ceiling, distinguish instantaneous from averaged cover, and treat soil depth nodes as nodes.
- Point results include model land/water classification and available sampled distance, terrain and requested coordinates. An unknown classification means no verified collocated LAND field. Compare model exposure to the requested point and never assume nearby grid cells represent the same shoreline regime.

## Measured benchmark and case replays

December 6 00Z HRRR f06, KASD domain, same runner and 650 MiB caches with separate cold starts. Decimal MB, manifest ingestion seconds. The hybrid profile remains 416.07 MB in both runs.

| Path | Selected | Fresh cold/warm | Cold / warm |
|---|---:|---:|---:|
| Audited full soundings | 531.88 MB | 531.88 / 0 MB | 59.72 / 36.82 s |
| Focused severe_point | 418.27 MB | 418.27 / 0 MB | 61.78 / 36.19 s |

The focused run saved 113.60 MB and pressure-grid decoding/screening. Network and native decode time dominated the measured run, so it established a payload reduction with comparable time, not a reliable speedup. Cache hits still probe and recheck original revisions. Smaller geographic bounds save output and local work, not bytes in source GRIB message ranges. Existing bounded range concurrency and revision checks were retained; there is no measured benefit from increasing NOAA request concurrency here. The audit's BUFKIT/BUFR evidence identifies a promising station-only route, but source-grid, vertical coordinate, timing, wind and parcel equivalence have not been established for arbitrary points. No substitution is enabled.

| Archived case | Reproduced Phase 5.5 result |
|---|---|
| Gulf Coast severe convection | Exact HRRR 11Z f03–05 native ingredients decoded. The nearest Amite cell at 14Z had 27.6 dBZ and zero hourly UH in both layers. Dom's 55 dBZ was the nearby spatial maximum, not the cell value. Keep the spatial distinction before judging forecast rotation. |
| Elevated KPAH | RAP 00Z f06 effective inflow still begins at 453 m AGL. STP 0.00712 to 0, SRH about 27.67 m²/s² and SCP about 0.29 retained. The synthetic elevated STP changed from 0.24552 to 0 with SRH 66.32 and SCP 6.06 retained. |
| Dense fog | HRRR and RRFS 00Z f06/08/12/14 replay. At Mandeville f06 both predicted around 100 m visibility while HRRR's cell was land and 294.91 K and RRFS's was water and 288.33 K. Replay preserves native fields and explicitly carries the surface classification to derived point outputs. |
| Synoptically forced heavy rain | April 10, 2024 HRRR 00Z/06Z, common 12/15/18Z. Raw 12Z metro 925-hPa frontogenesis medians remained 2.44/4.29 K per 100 km per 3 h. At 700 hPa the 00Z raw 99th-percentile geostrophic speed was 96.4 m/s; an illustrative 10-km sigma gave 57.5 m/s with fewer supported cells. Use upstream and echo-quiet comparisons before interpreting synoptic forcing. |

At the RAP WBZ cell 29.965456 N, 89.817079 W, the native 498.87 gpm was contradicted by independent crossings at 3913.16 gpm (isobaric T/RH) and 3930.52 gpm (hybrid T/q). Ordinary queries went from 939 reported finite cells in the baseline domain to zero usable native samples. The forensic view retains the complete input.

### Independent checks

On the KASD HRRR column, the first failed WxAnalysis parcel was at 860.50 hPa with 65.69 J/kg CAPE. SHARPpy's fast parcel calculation returned 126.71 J/kg there, crossing the shared 100 J/kg threshold. CIN was −48.03 versus −45.49 J/kg and passed either method. This reproduces the actual layer-break mechanism. Higher parcels can again qualify, so jumping the failed level would change the contiguous-layer definition. Matched-bound SRH agreed with SHARPpy to 0.00024 m²/s². The thermodynamic-method difference remains.

The Section 4 proof for RAP uses the same land cell and native field code. The pressure and hybrid WBZ estimates independently bracket 499 gpm as incompatible with each profile. Source retirement or repair would need new QC evidence before changing the default quarantine.

On the archived April HRRR grid, the audited CLI exported a Gulf field when given the out-of-domain box 0°–1° and 850 hPa. The corrected CLI rejected that box. The valid box −91°, 29° to −89°, 31° returned only 850 hPa with 4,861 finite frontogenesis samples.

IEM archived HRRR and RRFS KMCB BUFKIT files for December 5 18Z were 196,887 and 436,744 bytes for the entire station series, and RAP KPAH December 6 00Z was 89,162 bytes. The headers identify the station, sample location, model terrain, signed direction/speed convention and per-profile valid time. HRRR and RRFS listed KMCB sample locations of 31.18°N, 90.47°W and 31.19°N, 90.45°W. RAP listed 37.07°N, 88.77°W and 117 m at KPAH. Compare metadata and sample columns before using these as a station bridge. Arbitrary-location coverage and a BUFR decoding/validation route remain unimplemented. [IEM archive](https://mtarchive.geol.iastate.edu/)
