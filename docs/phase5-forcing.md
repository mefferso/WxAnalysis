# Phase 5 native-grid forcing

See the [Phase 5.5 audit and operating workflow](phase55-operations.md) for the current safeguards.

The inputs are the same model, initialization, valid time and physical grid. All pressure-level values require validated matching surface pressure. Native projected x/y axes and PROJ parallel/meridional scale factors feed the MetPy derivative operators. The calculation rotates earth-relative winds to grid components when needed, handles either scanning direction, and applies no spatial smoothing. Finite differences use neighboring native points and leave derivative margins or missing neighbors masked.

| Identifier | Input fields | Supported configurations | Units and interpretation |
|---|---|---|---|
| `frontogenesis` | Temperature, U and V, surface pressure | HRRR, RAP, RRFS isobars | K m⁻¹ s⁻¹. MetPy Petterssen kinematic frontogenesis. Positive strengthens the horizontal potential temperature gradient. |
| `q_vector_grid_x`, `q_vector_grid_y`, `q_vector_convergence` | Geopotential height, temperature, surface pressure | HRRR, RAP, RRFS isobars away from the equator | Unnormalized dry QG Q vector, m² kg⁻¹ s⁻¹. Positive minus divergence, m kg⁻¹ s⁻¹, supports QG ascent forcing. No static-stability weighting or omega inversion is applied. |
| `isentropic_pressure`, `isentropic_ascent`, `isentropic_specific_humidity`, `isentropic_vapor_transport_grid_x/y` | Temperature, U and V, native q or RH, surface pressure | HRRR, RAP, RRFS where the requested θ surface has a unique stable crossing | Pa, Pa s⁻¹, kg kg⁻¹ and m s⁻¹ (qV) respectively. Positive ascent means motion toward lower pressure along the isentrope. This steady adiabatic estimate omits local pressure tendency and diabatic θ change. qV is transport per unit air mass, with no integration or layer-mass weighting. |
| `vertical_moisture_flux_pressure` | Pressure vertical velocity (ω), q or RH, surface pressure | HRRR, RAP isobars | kg m⁻² s⁻¹. Hydrostatic pressure-coordinate −qω/g, upward positive. |
| `vertical_moisture_flux_geometric` | Geometric vertical velocity (w), temperature, q or RH, surface pressure | RRFS isobars | kg m⁻² s⁻¹. ρqw with ρ from pressure and virtual temperature, upward positive. Pressure-coordinate and geometric products describe different vertical coordinates. |
| `pressure_lapse_rate` | Temperature and geopotential height on both exact isobars, surface pressure | HRRR, RAP, RRFS | K km⁻¹. Positive means cooling with height. |

Q vectors use geostrophic wind calculated from geopotential height and local Coriolis parameter. Starting from MetPy's projection-correct gradient, components use −(Rd/p) times the corresponding column of the wind-gradient tensor dotted with ∇T. Diagnostics retain two interior guard points for Q and three for convergence. They describe balanced, synoptic-scale forcing; interpret raw native-resolution structures with that scale assumption.

Isentropic interpolation uses log pressure and linear interpolation in θ within one adjacent, above-ground pair. Missing temperatures above ground and ambiguous or neutral crossings withhold values. The top sampled θ endpoint is excluded. Vapor quantities also require both bracketing wind or humidity samples as applicable. RAP's RH-derived humidity uses saturation with respect to liquid water in the existing engine. Use dense pressure sampling in the boundary layer and report the spacing.

```sh
wxanalysis --models hrrr --package synoptic --parameters surface_pressure,temperature,height,u,v,omega,relative_humidity,specific_humidity --leads 6 --output forcing
wxanalysis-query forcing --model hrrr --initialization 2026-12-06T00:00Z --valid 2026-12-06T06:00Z --grid-diagnostic isentropic_ascent --theta 300 --netcdf theta300.nc
```

Set `--exact hrrr=2026-12-06T00:00Z` when reproducing that sample. For elevated convection and overrunning, compare moist inflow on several bracketing isentropes with pressure-level moisture and parcel source levels. For banding, overlay frontogenesis, saturation and vertical vapor flux and compare with Q-vector convergence upstream. Diagnose shortwave evolution from vorticity advection at multiple sampled pressure levels and successive valid times, then inspect whether Q convergence and ascent overlap the moisture corridor.

Validation used analytic Lambert deformation, constant geostrophic height, known pressure-coordinate flux, thermodynamic interpolation, missing levels, terrain and incompatible timestamp tests. In the December 6, 2026 00 UTC f06 HRRR and RRFS case, the targeted fields decoded from NOAA and all six grid-query modes produced finite outputs. HRRR 300 K pressure ranged from 865 to 937 hPa over the tested domain. The pressure lapse-rate query returned 4.85–6.54 K km⁻¹ across 700–500 hPa. The combined manifest flagged missing model/coordinate combinations because it deliberately requested both kinds of vertical velocity from both models.
