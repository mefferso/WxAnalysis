# December 6 Gulf Coast convection timing revisit

**The guidance difference was persistence during the later episode.** RRFS crossed 35 dBZ in the Baton Rouge–southwest Mississippi box at 21Z December 5, followed by HRRR at 22Z and RAP at 00Z December 6. After a lull, RAP crossed again at 04Z. HRRR and RRFS both crossed at 05Z. HRRR and RAP then stayed above 35 dBZ at every sampled hour through 12Z. RRFS fell below the threshold from 06Z through 10Z, briefly crossed at 11Z, and fell below it again at 12Z. This hourly result revises the first-onset interpretation one might draw from the [coarser Phase 1 samples](december-06-validation.md).

| UTC | Corridor peak HRRR / RAP / RRFS (dBZ) | Interpretation |
| --- | --- | --- |
| Dec 5 21Z | 24.4 / 12.0 / 51.8 | RRFS crosses first in hourly window |
| Dec 6 02Z | 22.9 / 23.3 / 22.5 | All below threshold |
| Dec 6 04Z | 21.4 / 35.8 / 28.9 | RAP crosses again |
| Dec 6 05Z | 48.9 / 36.0 / 40.8 | HRRR and RRFS both cross |
| Dec 6 07Z | 58.7 / 39.3 / 29.2 | Stronger HRRR echoes and persistent RAP echoes |
| Dec 6 11Z | 56.9 / 38.0 / 36.4 | Brief return above threshold in RRFS |
| Dec 6 18Z | 62.1 / 38.2 / 61.9 | Strong HRRR and RRFS echoes |

## Mechanism tests

Diagnostics use native-cell means of the part of the corridor below 20 dBZ at each forecast time. The mask screens out sampled higher reflectivity but does not remove prior convective modification. The 03Z quiet fraction can differ among models, and 06Z includes the start of the later episode.

- **Buoyancy and inhibition.** At 03Z, model surface CAPE averaged about 780, 778 and 541 J/kg in HRRR, RAP and RRFS. CIN averaged −4.4, −5.1 and −14.6 J/kg, respectively. This supports buoyancy/inhibition as a plausible contributor to the overnight persistence difference. Native CAPE parcel methods can differ. One full RAP profile near KBTR at 03Z gave 1,159 J/kg for the lowest model parcel and 719 J/kg for the 100-hPa mixed parcel. That sensitivity limits inference from a single native CAPE field or sounding.
- **Moisture and low-level forcing.** At 03Z, all three quiet-region means showed 925-hPa divergence and divergence of horizontal specific-humidity flux. Mean wind speeds were within 1.2 kt. The stronger negative RRFS moisture-flux convergence at that time is consistent with less favorable local moisture tendency from horizontal fluxes, while the area-mean signal offers no direct evidence for a common HRRR/RAP convergence trigger. At 06Z, 925-hPa theta-e advection was positive in all three, at about 1.12, 1.02 and 0.94 K/h. RRFS wind speed was intermediate. RAP humidity here was derived from native RH and temperature over liquid water.
- **Synoptic forcing.** From 03Z to 06Z, the quiet-box 500-hPa heights fell by roughly 4.4–4.8 gpm/h in all three. The 06Z mean 250-hPa divergence was about 1.56, 1.61 and 0.24 × 10⁻⁵ s⁻¹ in HRRR, RAP and RRFS. This is consistent with weaker upper divergence in RRFS by 06Z, but the 03Z differences are much smaller and the 06Z samples are already within the echo episode. The sign of the 250-minus-500-hPa absolute-vorticity-advection diagnostic at 03Z differs between HRRR and RAP. The diagnostics therefore do not isolate common stronger pre-initiation upper forcing. HRRR/RAP pressure vertical velocity and RRFS geometric vertical velocity remain separate fields with different units.
- **Upstream echoes and local initiation.** All runs had echoes west or south of the corridor during the lull. RRFS even had a western maximum of 55.1 dBZ at 03Z and 58.0 dBZ at 04Z. This argues against a lack of upstream modeled convection as the explanation. Regional maxima alone cannot identify continuous storm objects, shallow outflow, parcel source regions, or distinguish imported echoes from new local echoes. Observational verification and finer object/parcel tracking are still needed.

## Reproducing the comparison

The three cycles are HRRR and RRFS at 00Z December 5 and RAP at 21Z December 4. The native domain is `-94,28,-88,33` and the corridor is `-91.55,30.30,-89.95,31.50`, in west, south, east, north order. Hourly reflectivity spans 18Z December 5 through 12Z December 6. The coupled environment snapshots are every three hours from 00Z through 21Z December 6. Diagnostics use the native projected grids at 925, 850, 700, 500 and 250 hPa. Choose `convection`, the exact cycles and valid times, `--vertical pressure`, and the following overrides for the compact environment run:

```sh
--pressure-levels 925,850,700,500,250 \
--parameters surface_pressure,mean_sea_level_pressure,reflectivity,temperature,relative_humidity,specific_humidity,height,u,v,surface_cape,surface_cin,omega,vertical_velocity
```

For memory and network bounds, run the hourly portion for each model with `--parameters reflectivity --vertical pressure`. Run `python examples/echo_timing.py hourly.csv <output directories>` and `python examples/december06.py environment-directory environment.csv`. The scripts preserve the model, initialization, valid time and lead on every row. The [hourly metrics](december-06-hourly.csv) and [environment metrics](december-06-environment.csv) are provided as compact evidence. The operational [hosted validation run](https://github.com/mefferso/WxAnalysis/actions/runs/47480044005) is a separate earlier-date general-package exercise to verify the collection and publication pipeline.
