# December 6, 2026 Gulf Coast validation

The [Phase 2 hourly revisit](december-06-phase2.md) distinguishes first echoes from the later period of persistence.
The [hosted verification](https://github.com/mefferso/WxAnalysis/actions/runs/47477756443) used the 00Z December 5 HRRR and RRFS and 21Z December 4 RAP, all valid at 06Z December 6. At Baton Rouge, the sampled 2-m temperatures were 72.9°F HRRR, 72.2°F RAP, and 72.5°F RRFS. Values in the hosted NetCDF and Parquet agreed with each other and with direct nearest-point sampling of the source GRIBs within 0.00003 K. HRRR and RRFS sampled roughly 1.0 km from the aerodrome and RAP sampled 6.9 km away. The RAP result is a 13-km model-grid sample.

A separate regional download sampled the same runs over 91.55–89.95°W and 30.30–31.50°N. The table gives maximum composite simulated reflectivity and mean 925-hPa wind speed across native grid cells in that box. Convert the wind vector magnitude to knots by multiplying by 1.94384.

| December 6 UTC | HRRR max dBZ / mean wind kt | RAP max dBZ / mean wind kt | RRFS max dBZ / mean wind kt |
| --- | --- | --- | --- |
| 06Z | 45.8 / 32.9 | 36.7 / 29.6 | 30.8 / 31.0 |
| 12Z | 42.4 / 41.6 | 37.2 / 37.7 | 33.5 / 36.0 |
| 18Z | 62.1 / 38.9 | 38.2 / 38.9 | 61.9 / 34.9 |

At 06Z and 12Z, HRRR and RAP had samples above 35 dBZ in the box. RRFS exceeded 35 dBZ by the 18Z sample. At 12Z, the HRRR mean 925-hPa wind speed was 5.6 kt higher than RRFS. RAP and RRFS differed by only 1.7 kt. Mean PW across the three models ranged from 1.80 to 1.89 inches at 12Z. The timing signal is consistent with the reported guidance difference. It is sensitive to the threshold, the native resolution, and which location is counted. The wind and moisture snapshots alone cannot establish the mechanism, and the earliest sampled time already contains model echoes.

To reproduce the comparison, run the CLI with the same exact cycles, `--domain regional --package general --valid 2026-12-06T06:00Z,2026-12-06T12:00Z,2026-12-06T18:00Z`. Mask each grid by its 2-D latitude and longitude using the box above. Compute the maximum of `reflectivity` and the mean of `hypot(u,v)` at 925 hPa. For RRFS, load reflectivity from the surface product and winds from the pressure product. The hosted artifact preserves the 06Z local subset. Earlier valid times, the evolution of pre-initiation convergence and parcel buoyancy, and tracking echoes entering the box are needed to attribute a cause.
