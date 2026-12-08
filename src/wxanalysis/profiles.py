"""Same-column parcel and fog diagnostics from sampled model soundings."""

import metpy.calc as mp
import numpy as np
from metpy.units import units


def profile(pressure_pa, temperature_k, specific_humidity, height_m=None):
    """Validate a continuous native profile in bottom-to-top order."""
    p, t, q = (np.asarray(v, dtype=float) for v in (pressure_pa, temperature_k, specific_humidity))
    if (p.ndim != 1 or p.size < 4 or p.shape != t.shape or p.shape != q.shape
            or not np.isfinite([p, t, q]).all() or np.any(np.diff(p) >= 0)
            or np.any(p <= 0) or np.any(t <= 0) or np.any((q < 0) | (q >= 1))):
        raise ValueError("Expected a finite, continuous pressure-descending profile in Pa, K, kg/kg")
    # Zero vapor pressure has no finite dewpoint. Keep that limit for depression
    # while using specific humidity directly for buoyancy.
    vapor = mp.vapor_pressure(p * units.Pa, mp.mixing_ratio_from_specific_humidity(q)).to("Pa").m
    td = np.full(p.shape, -np.inf)
    wet = vapor > 0
    td[wet] = mp.dewpoint(vapor[wet] * units.Pa).to("K").m
    z = None if height_m is None else np.asarray(height_m, dtype=float)
    if z is not None and (z.shape != p.shape or not np.isfinite(z).all() or np.any(np.diff(z) <= 0)):
        raise ValueError("Height must be finite and strictly increasing on the same levels")
    return p * units.Pa, t * units.K, td * units.K, z


def buoyancy_integrals(p_pa, virtual_excess_k, lcl_pa):
    """Integrate signed virtual buoyancy lobes in log-pressure coordinates."""
    p = np.asarray(p_pa)
    x = np.log(p[0] / p)
    b = np.asarray(virtual_excess_k)
    result = {"cape_j_kg": 0.0, "cin_j_kg": 0.0, "lfc_hpa": None, "el_hpa": None, "open_top": False}
    if lcl_pa is None or lcl_pa <= p[-1]:
        return result
    lcl_x = max(0.0, float(np.log(p[0] / lcl_pa)))
    # Split all crossing intervals before integrating so each segment has one sign.
    cross = np.flatnonzero(b[:-1] * b[1:] < 0)
    crossing_x = x[cross] - b[cross] * np.diff(x)[cross] / np.diff(b)[cross]
    nodes = np.unique(np.r_[x, lcl_x, crossing_x])
    excess = np.interp(nodes, x, b)
    excess[np.searchsorted(nodes, crossing_x)] = 0
    work = 287.04749 * 0.5 * (excess[:-1] + excess[1:]) * np.diff(nodes)
    free = np.flatnonzero((nodes[:-1] >= lcl_x) & (work > 0))
    if not free.size:
        return result
    start, last = free[[0, -1]]
    result.update(cape_j_kg=float(work[free].sum()),
                  cin_j_kg=float(np.minimum(work[:start], 0).sum()),
                  lfc_hpa=float(p[0] * np.exp(-nodes[start]) / 100))
    if last == len(work) - 1 and excess[-1] > 0:
        result["open_top"] = True
    else:
        result["el_hpa"] = float(p[0] * np.exp(-nodes[last + 1]) / 100)
    return result


def _lift(p, t, q, start_t, start_q):
    if start_q == 0:
        return {"lcl_hpa": None, **buoyancy_integrals(p.m, np.zeros(p.shape), None)}
    initial_ratio = mp.mixing_ratio_from_specific_humidity(start_q)
    start_td = mp.dewpoint(mp.vapor_pressure(p[0], initial_ratio)).to("K")
    lcl, _ = mp.lcl(p[0], start_t, start_td)
    lcl = min(lcl, p[0])
    # Add the condensation level to both paths before finding buoyancy crossings.
    use_p = p
    if p[-1] < lcl < p[0]:
        use_p = np.unique(np.r_[p.m, lcl.m])[::-1] * units.Pa
    log_p = np.log(p.m[::-1])
    env_t = np.interp(np.log(use_p.m), log_p, t.m[::-1]) * units.K
    env_q = np.interp(np.log(use_p.m), log_p, q[::-1])
    ascent = mp.parcel_profile(use_p, start_t, start_td)
    parcel_ratio = np.where(use_p >= lcl, initial_ratio.m,
                            mp.saturation_mixing_ratio(use_p, ascent).m) * units.dimensionless
    parcel_tv = mp.virtual_temperature(ascent, parcel_ratio)
    env_tv = mp.virtual_temperature(env_t, mp.mixing_ratio_from_specific_humidity(env_q))
    return {"lcl_hpa": float(lcl.m / 100),
            **buoyancy_integrals(use_p.m, (parcel_tv - env_tv).to("K").m, lcl.m)}


def parcel_diagnostics(pressure_pa, temperature_k, specific_humidity):
    """Compute three parcels using one virtual-buoyancy path per parcel."""
    raw = [np.asarray(v, dtype=float) for v in (pressure_pa, temperature_k, specific_humidity)]
    if raw[0].ndim != 1 or any(v.shape != raw[0].shape for v in raw):
        raise ValueError("Expected pressure, temperature and humidity on the same profile")
    gaps = np.flatnonzero(~np.isfinite(raw).all(axis=0))
    stop = int(gaps[0]) if gaps.size else len(raw[0])
    p, t, td, _ = profile(*(v[:stop] for v in raw))
    q = raw[2][:stop]
    if p[0] - p[-1] < 300 * units.hPa:
        raise ValueError("Parcel selection requires at least 300 hPa of continuous profile depth")
    theta = mp.potential_temperature(p, t)
    mixing = mp.mixing_ratio_from_specific_humidity(q)
    mixed_theta, mixed_ratio = mp.mixed_layer(p, theta, mixing, depth=100 * units.hPa)
    mixed_t = mp.temperature_from_potential_temperature(p[0], mixed_theta)
    mixed_q = mp.specific_humidity_from_mixing_ratio(mixed_ratio).m
    theta_e = theta.m.copy()
    wet = q > 0
    theta_e[wet] = mp.equivalent_potential_temperature(p[wet], t[wet], td[wet]).m
    mu = int(np.argmax(np.where(p >= p[0] - 300 * units.hPa, theta_e, -np.inf)))
    selections = {"lowest_model_level": (0, t[0], q[0]), "mixed_100hpa": (0, mixed_t, mixed_q),
                  "most_unstable_300hpa": (mu, t[mu], q[mu])}
    return {
        name: {"source_pressure_hpa": float(p[i].m / 100), "profile_truncated": bool(gaps.size),
               "profile_top_hpa": float(p[-1].m / 100), **_lift(p[i:], t[i:], q[i:], start_t, start_q)}
        for name, (i, start_t, start_q) in selections.items()
    }


def boundary_layer(pressure_pa, temperature_k, specific_humidity, height_m, *, depression_k=0.5):
    """Follow the contiguous saturated/inverted layers attached to the lowest sample."""
    _, t, td, z = profile(pressure_pa, temperature_k, specific_humidity, height_m)
    if z is None or not np.isfinite(depression_k) or depression_k < 0:
        raise ValueError("A height coordinate and nonnegative dewpoint-depression threshold are required")
    d = (t - td).to("K").m
    saturation_top = int(np.count_nonzero(np.cumprod(d <= depression_k))) - 1
    inversion_top = int(np.count_nonzero(np.cumprod(np.diff(t.m) > 0)))
    return {
        "lowest_dewpoint_depression_k": float(d[0]) if np.isfinite(d[0]) else None,
        "saturation_depth_sampled_m": z[saturation_top] - z[0] if saturation_top >= 0 else 0.0,
        "saturation_open_top": saturation_top == len(z) - 1,
        "inversion_depth_sampled_m": z[inversion_top] - z[0],
        "inversion_strength_k": t.m[inversion_top] - t.m[0],
        "inversion_open_top": inversion_top == len(z) - 1,
    }


def storm_kinematics(pressure_pa, height_agl_m, u_east_ms, v_north_ms, *, wind_orientation="earth_relative"):
    """Bunkers right/left motion, bulk shear and right-mover SRH over sampled AGL layers."""
    if wind_orientation != "earth_relative":
        raise ValueError("Kinematic diagnostics require earth-relative vector components")
    p, z, u, v = (np.asarray(a, dtype=float) for a in (pressure_pa, height_agl_m, u_east_ms, v_north_ms))
    if (p.ndim != 1 or p.size < 4 or not p.shape == z.shape == u.shape == v.shape
            or not np.isfinite([p, z, u, v]).all() or np.any(np.diff(p) >= 0)
            or np.any(p <= 0) or np.any(np.diff(z) <= 0) or z[0] < 0 or z[0] > 50):
        raise ValueError("Require a continuous native sounding starting within 50 m AGL")
    height = (z - z[0]) * units.m
    u, v = u * units("m/s"), v * units("m/s")
    # Bunkers and SRH use height relative to the first observation. Clip their
    # endpoints to actual AGL heights and identify the unresolved surface portion.
    right = left = mean = None
    reason = "Insufficient profile depth for the 6 km Bunkers layer"
    if height[-1].m >= 6000:
        average = mp.weighted_continuous_average
        pressure = p * units.Pa
        mean = units.Quantity.from_list(average(pressure, u, v, height=height, depth=6000 * units.m))
        low = units.Quantity.from_list(average(pressure, u, v, height=height, depth=500 * units.m))
        high = units.Quantity.from_list(average(
            pressure, u, v, height=height, bottom=5500 * units.m, depth=500 * units.m))
        shear = (high - low).to("m/s").m
        magnitude = np.hypot(*shear)
        tolerance = 16 * np.finfo(float).eps * max(1., np.max(np.abs([u.m, v.m])))
        if magnitude <= tolerance:
            reason = "Zero Bunkers layer shear leaves storm-motion deviation undefined"
        else:
            deviation = 7.5 / magnitude * np.array([shear[1], -shear[0]]) * units("m/s")
            right, left = mean + deviation, mean - deviation
            reason = None
    result = {"right_motion_ms": None if right is None else right.m.tolist(),
              "left_motion_ms": None if left is None else left.m.tolist(),
              "mean_motion_ms": None if mean is None else mean.m.tolist(),
              "layer_bottom_agl_m": float(z[0]), "wind_orientation": wind_orientation,
              "bunkers_layer_agl_m": None if mean is None else [float(z[0]), float(z[0] + 6000)]}
    result["bunkers_unavailable"] = reason
    for top in (500, 1000, 3000, 6000):
        if top > z[-1]:
            continue
        depth = (top - z[0]) * units.m
        du = (np.interp(top, z, u.m) - u.m[0]) * u.units
        dv = (np.interp(top, z, v.m) - v.m[0]) * v.units
        result[f"bulk_shear_{top}m_ms"] = np.hypot(du, dv).m
        if top <= 3000 and right is not None:
            _, _, srh = mp.storm_relative_helicity(height, u, v, depth,
                                                   storm_u=right[0], storm_v=right[1])
            result[f"right_srh_{top}m_m2s2"] = srh.m
    return result


def point_representativeness(rows):
    """Report sampled surface class and geometry when collocated metadata exist."""
    sample = {}
    for key in ("sample_distance_m", "requested_lat", "requested_lon", "model_terrain_m", "station_elevation_m"):
        if key in rows:
            values = rows[key].dropna().unique()
            if len(values) == 1 and np.isfinite(values[0]):
                sample[key] = float(values[0])
    classes = rows.sample_land_mask.dropna().unique() if "sample_land_mask" in rows else []
    sample["model_surface_class"] = {0: "water", 1: "land"}.get(classes[0], "unknown") if len(classes) == 1 else "unknown"
    return sample


def diagnose_native_column(points, *, station, model, initialization, valid_time, grid=None, severe=False, boundary_only=False):
    """Calculate parcel and fog metrics with model/cycle/site provenance."""
    rows = points.loc[
        points.station.eq(station) & points.model.eq(model) &
        points.initialization.eq(initialization) & points.valid_time.eq(valid_time) &
        points.vertical_type.eq("hybrid") & points.qc.eq("pass")
    ]
    fields = ["native_pressure", "native_temperature", "native_specific_humidity", "native_height"]
    selected = rows[rows.parameter.isin(fields)]
    expected_units = {"native_pressure": "Pa", "native_temperature": "K",
                      "native_specific_humidity": "kg kg**-1", "native_height": "gpm"}
    for name, unit in expected_units.items():
        if set(selected.loc[selected.parameter.eq(name), "units"]) != {unit}:
            raise ValueError(f"Missing or unexpected units for {name}")
    locations = selected[["sample_lat", "sample_lon", "source"]].drop_duplicates()
    if len(locations) != 1:
        raise ValueError("Native column spans multiple cells or source products")
    column = selected.pivot(index="vertical_level", columns="parameter", values="value").sort_index()
    if not np.array_equal(column.index, np.arange(1, len(column) + 1)):
        raise ValueError("A consecutive native profile starting at level 1 is required")
    p, t, q, z = (column[name].to_numpy() for name in fields)
    result = {"station": station, "model": model, "initialization": initialization, "valid_time": valid_time,
              **locations.iloc[0].to_dict(), "native_levels": len(column), "derived": True,
              "source_parameters": fields, "method": "See docs/capabilities.md for parcel and column methods",
              "representativeness": point_representativeness(selected)}
    if not boundary_only:
        result["parcel"] = parcel_diagnostics(p, t, q)
    try:
        result["boundary_layer"] = boundary_layer(p, t, q, z)
    except ValueError as exc:
        result["boundary_layer_unavailable"] = str(exc)
    if boundary_only:
        return result
    try:
        result["kinematics"] = _native_kinematics(rows, selected, column.index, p, z, grid)
    except ValueError as exc:
        result["kinematics_unavailable"] = str(exc)
    if severe:
        result["severe"] = {}
        try:
            from .severe import severe_thermodynamics, effective_kinematics

            terrain, = selected.model_terrain_m.unique()
            if not np.isfinite(terrain) or selected.native_grid_id.nunique(dropna=False) != 1:
                raise ValueError("Severe diagnostics require same-grid native fields and finite model terrain")
            if selected.native_grid_id.isna().any():
                raise ValueError("Missing native-grid provenance")
            agl = z - terrain
            result["severe"] = severe_thermodynamics(p, t, q, agl, result["parcel"])
        except (ValueError, AttributeError) as exc:
            result["severe"]["unavailable"] = str(exc)
        if "inflow" in result["severe"]:
            try:
                uz, u, v = _native_winds(rows, selected, column.index, z, grid, strict=True)
                result["severe"].update(effective_kinematics(p, uz, u, v, result["severe"], result["parcel"]))
            except ValueError as exc:
                result["severe"]["effective_winds_unavailable"] = str(exc)
    return result


def _native_kinematics(rows, selected, levels, p, z, grid):
    agl, u, v = _native_winds(rows, selected, levels, z, grid)
    return storm_kinematics(p, agl, u, v)


def _native_winds(rows, selected, levels, z, grid, *, strict=False):
    fields = ["native_u", "native_v"]
    winds = rows[rows.parameter.isin(fields)]
    location = ["sample_lat", "sample_lon", "source"]
    if (winds.empty or len(winds[location].drop_duplicates()) != 1
            or not winds[location].iloc[0].equals(selected[location].iloc[0])
            or set(winds.units) != {"m s**-1"}):
        raise ValueError("Need collocated native winds in m/s")
    if strict and (set(winds.native_grid_id) != set(selected.native_grid_id)
                   or set(winds.model_terrain_m) != set(selected.model_terrain_m)):
        raise ValueError("Severe diagnostics require winds on the same grid and terrain as thermodynamics")
    vectors = winds.pivot(index="vertical_level", columns="parameter", values="value").reindex(
        index=levels, columns=fields)
    u, v = vectors.to_numpy().T
    if "model_terrain_m" not in winds or winds.model_terrain_m.nunique(dropna=False) != 1:
        raise ValueError("Need collocated model terrain for AGL heights")
    terrain = winds.model_terrain_m.iloc[0]
    orientations = set(winds.wind_orientation)
    if orientations == {"grid_relative"} and grid is not None:
        from pyproj import CRS, Proj

        for key in ("model", "initialization", "valid_time"):
            if grid.attrs.get(key) != winds.iloc[0][key]:
                raise ValueError("Wind rotation grid has incompatible forecast lineage")
        lon, lat = winds.sample_lon.iloc[0], winds.sample_lat.iloc[0]
        if not np.any((grid.latitude.values == lat) & (grid.longitude.values == lon)):
            raise ValueError("Wind rotation grid lacks the native sample location")
        if "native_grid_id" not in winds or not any(
            "native_grid_id" in field.attrs and set(winds.native_grid_id) == {field.attrs["native_grid_id"]}
            for field in grid.data_vars.values()
        ):
            raise ValueError("Wind rotation requires the same documented GRIB grid")
        gamma = -np.deg2rad(Proj(CRS.from_cf(grid.crs.attrs)).get_factors(lon, lat).meridian_convergence)
        u, v = u * np.cos(gamma) - v * np.sin(gamma), u * np.sin(gamma) + v * np.cos(gamma)
    elif orientations != {"earth_relative"}:
        raise ValueError("Need confirmed earth-relative winds or the native grid to rotate the components")
    return z - terrain, u, v
