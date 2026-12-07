# Phase 5 severe diagnostics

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
