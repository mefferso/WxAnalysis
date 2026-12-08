# Phase 5 severe diagnostics

See the [Phase 5.5 audit and operating workflow](phase55-operations.md) for the current safeguards.

| Field identifier | Type | Verified NOAA products | Layer and interval | Units |
|---|---|---|---|---|
| `uh_2_5km_hourly_max` | Native point and grid | HRRR wrfprs, RRFS 2dfld | 2–5 km AGL, maximum over the preceding forecast hour | m² s⁻² |
| `uh_0_3km_hourly_max` | Native point and grid | HRRR wrfprs, RRFS 2dfld | 0–3 km AGL, maximum over the preceding forecast hour | m² s⁻² |
| `uh_2_5km_instant` | Native point and grid | RRFS 2dfld | 2–5 km AGL at valid time | m² s⁻² |
| `cape_0_3km` | Native point and grid | HRRR wrfprs, RAP awp130pgrb, RRFS 2dfld | NOAA model-defined 0–3 km AGL layer CAPE | J kg⁻¹ |
| `severe.inflow` | Derived point | HRRR and RAP where the hybrid column meets coverage checks | First contiguous run of sampled parcels with CAPE ≥ 100 J kg⁻¹ and CIN ≥ −250 J kg⁻¹, sourced in the lowest 400 hPa | m AGL, hPa |
| `severe.effective_bulk_shear_ms` | Derived point | Same, with known wind orientation | Vector difference from inflow base to halfway between base and MU equilibrium height | m s⁻¹ |
| `severe.right_effective_srh_m2s2` | Derived point | Same with resolved right-moving Bunkers motion | Signed SRH integrated across the sampled effective inflow layer | m² s⁻² |
| `severe.right_effective_stp_cin`, `severe.right_scp` | Derived point | Same with resolved parcel and wind ingredients | Northern Hemisphere right-moving versions, effective shear/SRH, ML100 CAPE/CIN/LCL or MU300 CAPE respectively | Dimensionless |
| `severe.dcape_to_lowest_level_j_kg` | Derived point | HRRR and RAP where valid dewpoints bracket 700–500 hPa | MetPy 1.7.1 descent from minimum θe in 700–500 hPa to lowest native sample | J kg⁻¹ |
| `severe.lapse_rates_k_km` | Derived point | HRRR and RAP where height bounds are sampled | AGL 0–1, 1–3, 3–6 km and pressure 850–700, 700–500 hPa with positive values for cooling upward | K km⁻¹ |

Native product support was checked with December 6, 2026 00 UTC NOAA inventories at f00, f01 and f06. Live f06 ranges were checked against GRIB identity before decoding. The hourly maxima require a complete one-hour forecast interval. RRFS currently lacks a configured hybrid sounding source. RAP publishes the CAPE field in its configured pressure product, while both required maximum UH layers are absent there.

Inflow uses the Phase 4 virtual buoyancy parcel calculation, the thresholds in Thompson et al. (2007, DOI 10.1175/WAF969.1), and WxAnalysis's explicit lower-400-hPa source search limit and 200-hPa minimum profile top. A parcel still buoyant at the profile top or an unresolved inflow top blocks that result. Shear and SRH use earth-relative winds with matching grid, terrain and forecast provenance. The motion uses the lowest sampled level as its Bunkers reference. Effective STP uses the Thompson et al. (2012, DOI 10.1175/WAF-D-11-00116.1) CAPE/1500, SRH/150, shear/20 (zero below 12.5, capped at 1.5), LCL taper from 1000 to 2000 m and CIN taper from −50 to −200 J kg⁻¹. It is floored at zero. SCP uses MU CAPE/1000, signed SRH/50 and shear/20 (zero below 10 m s⁻¹, capped at 1). Unlike fixed-layer STP, effective STP here uses the mixed parcel rooted at the lowest native level. Treat elevated-inflow values in context rather than as direct evidence of surface tornado potential.

AGL endpoints are interpolated linearly in height. Pressure endpoints are interpolated in log pressure, then sampled on the same height/temperature profile. Near-surface lapse rates beginning above the ground carry the explicit name `lowest_level_to_1000_m_agl`. Profile DCAPE is the MetPy definition and can differ from SHARPpy's layer-mean source. Native soil and pressure surfaces play no role in these severe profile calculations.

```sh
wxanalysis --models hrrr,rap,rrfs --package severe --init 2026-12-06T00:00Z --leads 6 --output severe
wxanalysis-query severe --model rrfs --parameter uh_2_5km_hourly_max --valid 2026-12-06T06:00Z
wxanalysis --models hrrr --package soundings --exact hrrr=2026-12-06T00:00Z --leads 6 --output sounding
wxanalysis-query sounding --model hrrr --station KASD --initialization 2026-12-06T00:00Z --valid 2026-12-06T06:00Z --severe-profile
```

Compare UH maxima on equal windows and exact valid times. For tornadic supercells, examine sampled inflow base, buoyancy, shear, SRH and convective mode together. Compare the location and evolution of UH footprints with reflectivity to distinguish discrete from line-embedded rotation. For elevated initiation, compare sampled inflow height against the inversion and use the moisture and forcing upstream of the initiation area.

## Native effective diagnostics and RRFS package

The fields below use native model postprocessing and validated GRIB codes. HRRR wrfprs and RAP awp130pgrb also provide EFHL, CANGLE and PLPL in the same labelled coordinates. The other entries are available from RRFS 2dfld. The same identifiers are available at stations and on the native grid, except the derived shear magnitude is a gridded query.

| Field | Native level | Units and interpretation |
|---|---|---|
| effective_srh_native | Surface-labelled EFHL | Effective storm-relative helicity, m² s⁻² |
| effective_bulk_shear_u_native, effective_bulk_shear_v_native | UESH and VESH at the level-of-free-convection code | Native effective shear vector components in knots, from inflow base to the model's 50% equilibrium-level reference |
| effective_bulk_shear_native_magnitude | Collocated UESH and VESH | Derived vector magnitude in knots. Requires a common source object, grid and orientation. |
| effective_right_motion_u_native, effective_right_motion_v_native | UEID and VEID at the level-of-free-convection code | Model-native effective Bunkers right motion in knots |
| critical_angle_native | CANGLE, 0–500 m AGL | Native critical angle in degrees |
| dcape_native_0_400hpa | DCAPE, 400–0 hPa offset above ground | Model-native DCAPE in J kg⁻¹. The separate sounding calculation uses MetPy's 700–500 hPa source search. |
| parcel_source_pressure_native_mu255 | PLPL, 255–0 hPa offset above ground | Native lifted parcel source pressure in Pa. Do not infer its AGL height from a standard atmosphere. |

The wind and stability nomenclature and units follow the [NCEP momentum table](https://www.nco.ncep.noaa.gov/pmb/docs/grib2/grib2_doc/grib2_table4-2-0-2.shtml) and [stability table](https://www.nco.ncep.noaa.gov/pmb/docs/grib2/grib2_doc/grib2_table4-2-0-7.shtml). Ingestion retains wind orientation. Native model diagnostics and WxAnalysis calculations should be compared after inspecting the respective parcel, motion and layer conventions.

```sh
wxanalysis --models rrfs --package rrfs_severe --exact rrfs=2026-12-06T00:00Z --leads 6 --output rrfs-severe
wxanalysis-query rrfs-severe --model rrfs --initialization 2026-12-06T00:00Z --valid 2026-12-06T06:00Z --grid-diagnostic native_effective_shear_magnitude --netcdf rrfs-ebs.nc
```

The sounding kinematics include right-mover SRH from the lowest sampled wind level to 500 m AGL. Read the reported layer bottom before comparing this to an exact 0–500 m product. An exact ground-rooted fixed-layer STP, storm-relative inflow winds, independent 0–1 km CAPE, and convective temperature are not exposed by these queries. The available native sounding starts above terrain and the point method does not extend through an unmeasured surface interval.

## Independent profile comparison

The December 6, 2026 00 UTC f06 HRRR KASD sounding gave 10.9–1126.1 m AGL for the sampled effective inflow layer, 133.13 m² s⁻² effective SRH, 18.33 m s⁻¹ effective bulk shear, right STP 0.422, and right SCP 2.283. From the same input profile SHARPpy at commit 357a14e87b65 found an effective layer of 1010.81–793.98 hPa. WxAnalysis found 1010.81–889.20 hPa. Independently comparing SRH with identical layer bounds and Bunkers motion reduced the KASD difference below 0.001 m² s⁻². Computing the two composites in SHARPpy with those same ingredients reproduced the STP and SCP results to within 0.000004. The KNEW output showed the same distinction between method-dependent inflow bounds and matching composite arithmetic.

DCAPE was 939.83 J kg⁻¹ for WxAnalysis at KASD and 805.36 J kg⁻¹ for SHARPpy. This comparison spans different downdraft-source definitions. The WxAnalysis result also matched its direct MetPy computation. HRRR KASD and KLIX mapped to the same cell and count as one independent spatial sample.

In the same live RRFS f06 case the targeted 12-field package selected 13.84 MB of NOAA GRIB messages. The EBS magnitude was finite on all 14,475 sampled domain cells and ranged from about 8.4 to 27.4 kt. The smaller three-field HRRR hourly-UH/CAPE case selected about 1.14 MB. In contrast, the 50-level HRRR sounding case selected about 420 MB, dominated by hybrid messages. Retrieve a native sounding for parcel and hodograph questions, and use the native 2-D diagnostic package when its model definitions answer the question.

The 00 UTC RAP f06 native sounding at KPAH provides an elevated contrast. The lowest model-level parcel had no computed CAPE, the 100-hPa mixed parcel had 74 J kg⁻¹, and the MU parcel had 674 J kg⁻¹. The sampled inflow began near 453 m AGL, above the surface-attached 2.8 K inversion over the lowest 283 m. This supports an elevated parcel interpretation in that model column. In a convective initiation inquiry, use the separate forcing and moisture diagnostics to test whether ascent could lift that elevated source and where it intersects upstream boundaries.

To reproduce that sample, use the soundings package with --models rap, --exact rap=2026-12-06T00:00Z, --leads 6 and --point KPAH,37.06,-88.77,125 on a domain that includes the station. Query the resulting artifact at 06 UTC with --severe-profile.
