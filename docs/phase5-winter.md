# Phase 5 fog, soil and winter diagnostics

See the [Phase 5.5 audit and operating workflow](phase55-operations.md) for the current safeguards.

| Identifier | Type and model support | Definition and units |
|---|---|---|
| soil_moisture_{0,1,4,10,30,60,100,160,300}cm | Native grid and point, HRRR wrfprs, RAP native bgrb, RRFS 2dfld | SOILW proportion at the specified encoded depth. A token like 0.01–0.01 m is a node. Retain model, depth, coastline and packing differences. |
| soil_temperature_{0,1,4,10,30,60,100,160,300}cm | Native grid and point, same models | Soil temperature at the encoded depth, K. |
| total_cloud_cover | Native grid and point, all three models | Instantaneous total atmospheric cloud cover, %. |
| cloud_base_height | Native grid and point, all three | HGT at the model cloud base, gpm. Use ceiling_height for the separate model ceiling definition. |
| freezing_level_native, highest_freezing_level_native | Native grid and point, all three | NOAA 0 °C isotherm and highest tropospheric freezing level respectively, gpm. |
| wet_bulb_zero_height_native | Native grid and point, RAP and RRFS | Lowest wet-bulb-zero surface, gpm. Absent in the configured HRRR pressure product. |
| precip_type_rain, precip_type_freezing_rain, precip_type_ice_pellets, precip_type_snow | Native grid and point, all three | Separate instantaneous binary categories. Multiple categories may be present. RAP uses validated NCEP local codes. |
| snow_accumulation | Native grid and point, all three | ASNOW snowfall depth, m, with start and end forecast hour. Snow depth on the ground and precipitation water equivalent are separate quantities. |
| friction_velocity, upward_shortwave_flux, upward_longwave_flux | Native grid and point, HRRR and RRFS | Instantaneous surface mixing proxy (m s⁻¹) and upward fluxes (W m⁻²). Use matching intervals for radiative balance. |
| wet_bulb_temperature_2m | Derived point, all three models | MetPy Normand wet bulb, K, with surface pressure approximating 2-m pressure. Requires collocated native 2-m T/Td and surface pressure. |
| freezing_crossing_count, freezing_crossing_lowest_msl, freezing_crossing_highest_msl | Derived grid, all three where T, height and compatible surface pressure are present | Count, minimum and maximum heights (m MSL) of discrete 0 °C crossings within the sampled above-ground isobars. No crossing gives count 0 and missing heights. Plateaus, missing layers and inverted geopotential coordinates withhold values. |

Use the winter package for precipitation type and the soil package for exact soil layers. A parameter override can target one or two depths. Native values are preserved as delivered. Some HRRR and RAP cells carry SOILW values near 1 and some RRFS water cells are missing. Match the native land mask before interpreting land-surface evaporation.

For radiation fog, compare wet-bulb depression, cloud cover, radiative fluxes, shallow inversion and near-surface winds. For marine or advection fog, sample skin temperatures and incoming air temperature and humidity on both sides of the shore and compare with observed SST and METARs. For dissipation, test for coincident changes in heating, friction velocity, inversion strength and visibility along the flow. For winter precipitation, combine the crossings, wet bulb and native categorical fields with the exact snowfall window. A count of zero applies only to the sampled layer.

```sh
wxanalysis --models rrfs --package winter --parameters temperature_2m,dewpoint_2m,surface_pressure,cloud_base_height,total_cloud_cover --exact rrfs=2026-12-06T00:00Z --leads 6 --output boundary
wxanalysis-query boundary --model rrfs --station KNEW --initialization 2026-12-06T00:00Z --valid 2026-12-06T06:00Z --wet-bulb-2m
wxanalysis-query winter --model hrrr --initialization 2026-12-06T00:00Z --valid 2026-12-06T06:00Z --grid-diagnostic freezing_levels --netcdf freezing.nc
```

December 6 00 UTC f06 live NOAA ranges decoded over the Gulf Coast. The RRFS KNEW native sample yielded a 2-m wet bulb of 294.17 K. HRRR pressure-level freezing crossings resolved over 50,316 cells in the forcing domain. RAP Great Lakes ranges decoded all four local categorical codes and yielded up to 0.00272 m of 0–6 h snowfall. Synthetic tests cover multiple and absent crossings, exact soil-depth validation, snowfall window selection, gaps and incompatible wet-bulb samples.

For RRFS, the opt-in field **water_temperature_surface** retains WTMP in K. Retrieve it with skin_temperature and land_mask from the same cycle and valid time to test the land–water gradient. Interpret WTMP on water cells and use observed SST for absolute-temperature verification.

A December 6, 2026 00 UTC HRRR fog sequence illustrated different persistence across the coast. Sampled KASD visibility was 200, 900 and 12,700 m at 06, 08 and 12 UTC. KGPT was 100, 100 and 300 m at those times and KNEW exceeded 12,000 m throughout. At 06 UTC the 2-m dewpoint depression was about 0.33 K at KASD and 0.08 K at KGPT. These are model grid samples. The evolution motivates checking station observations and along-flow moisture, skin temperature, cloud base and mixing before assigning a dissipation mechanism.
