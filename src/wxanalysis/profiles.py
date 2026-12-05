"""Same-column parcel and fog diagnostics from sampled model soundings."""

import metpy.calc as mp
import numpy as np
from metpy.units import units


def profile(pressure_pa, temperature_k, specific_humidity, height_m=None):
    """Validate a continuous native profile in bottom-to-top order."""
    p, t, q = (np.asarray(v, dtype=float) for v in (pressure_pa, temperature_k, specific_humidity))
    if (p.ndim != 1 or p.size < 4 or p.shape != t.shape or p.shape != q.shape
            or not np.isfinite([p, t, q]).all() or np.any(np.diff(p) >= 0)
            or np.any(p <= 0) or np.any(t <= 0) or np.any((q <= 0) | (q >= 1))):
        raise ValueError("Expected a finite, continuous pressure-descending profile in Pa, K, kg/kg")
    td = mp.dewpoint(mp.vapor_pressure(p * units.Pa, mp.mixing_ratio_from_specific_humidity(q)))
    z = None if height_m is None else np.asarray(height_m, dtype=float)
    if z is not None and (z.shape != p.shape or not np.isfinite(z).all() or np.any(np.diff(z) <= 0)):
        raise ValueError("Height must be finite and strictly increasing on the same levels")
    return p * units.Pa, t * units.K, td.to("K"), z


def parcel_diagnostics(pressure_pa, temperature_k, specific_humidity):
    """CAPE/CIN and bracketing levels for lowest, 100-hPa mixed and 300-hPa MU parcels."""
    p, t, td, _ = profile(pressure_pa, temperature_k, specific_humidity)
    if p[0] - p[-1] < 300 * units.hPa:
        raise ValueError("Parcel selection requires at least 300 hPa of continuous profile depth")
    result = {}
    for label in ("lowest_model_level", "mixed_100hpa", "most_unstable_300hpa"):
        if label == "lowest_model_level":
            use_p, use_t, use_td = p, t, td
            start_t, start_td = t[0], td[0]
        elif label == "mixed_100hpa":
            source_p, start_t, start_td = mp.mixed_parcel(p, t, td, depth=100 * units.hPa)
            above = p < p[0] - 100 * units.hPa
            use_p = units.Quantity(np.r_[source_p.to("Pa").m, p[above].m], "Pa")
            use_t = units.Quantity(np.r_[start_t.to("K").m, t[above].m], "K")
            use_td = units.Quantity(np.r_[start_td.to("K").m, td[above].m], "K")
        else:
            _, start_t, start_td, idx = mp.most_unstable_parcel(p, t, td, depth=300 * units.hPa)
            use_p, use_t, use_td = p[idx:], t[idx:], td[idx:]
        ascent = mp.parcel_profile(use_p, start_t, start_td)
        cape, cin = mp.cape_cin(use_p, use_t, use_td, ascent, which_lfc="bottom", which_el="top")
        lcl, _ = mp.lcl(use_p[0], start_t, start_td)
        parcel_mixing = np.where(
            use_p > lcl, mp.saturation_mixing_ratio(use_p[0], start_td).m,
            mp.saturation_mixing_ratio(use_p, ascent).m,
        ) * units.dimensionless
        env_virtual = mp.virtual_temperature_from_dewpoint(use_p, use_t, use_td)
        parcel_virtual = mp.virtual_temperature(ascent, parcel_mixing)
        lfc, _ = mp.lfc(use_p, env_virtual, use_td, parcel_virtual, dewpoint_start=start_td, which="bottom")
        el, _ = mp.el(use_p, env_virtual, use_td, parcel_virtual, which="top")
        result[label] = {
            "source_pressure_hpa": use_p[0].to("hPa").m,
            "cape_j_kg": cape.to("J/kg").m, "cin_j_kg": cin.to("J/kg").m,
            "lcl_hpa": lcl.to("hPa").m, "lfc_hpa": lfc.to("hPa").m, "el_hpa": el.to("hPa").m,
            "open_top": bool(np.isfinite(lfc.m) and not np.isfinite(el.m)),
        }
    return result


def boundary_layer(pressure_pa, temperature_k, specific_humidity, height_m, *, depression_k=0.5):
    """Follow the contiguous saturated/inverted layers attached to the lowest sample."""
    _, t, td, z = profile(pressure_pa, temperature_k, specific_humidity, height_m)
    if z is None or not np.isfinite(depression_k) or depression_k < 0:
        raise ValueError("A height coordinate and nonnegative dewpoint-depression threshold are required")
    d = (t - td).to("K").m
    saturation_top = int(np.count_nonzero(np.cumprod(d <= depression_k))) - 1
    inversion_top = int(np.count_nonzero(np.cumprod(np.diff(t.m) > 0)))
    return {
        "lowest_dewpoint_depression_k": d[0],
        "saturation_depth_sampled_m": z[saturation_top] - z[0] if saturation_top >= 0 else 0.0,
        "saturation_open_top": saturation_top == len(z) - 1,
        "inversion_depth_sampled_m": z[inversion_top] - z[0],
        "inversion_strength_k": t.m[inversion_top] - t.m[0],
        "inversion_open_top": inversion_top == len(z) - 1,
    }


def storm_kinematics(pressure_pa, height_agl_m, u_east_ms, v_north_ms):
    """Bunkers right/left motion, bulk shear and right-mover SRH over sampled AGL layers."""
    p, z, u, v = (np.asarray(a, dtype=float) for a in (pressure_pa, height_agl_m, u_east_ms, v_north_ms))
    if (p.ndim != 1 or p.size < 4 or not p.shape == z.shape == u.shape == v.shape
            or not np.isfinite([p, z, u, v]).all() or np.any(np.diff(p) >= 0)
            or np.any(np.diff(z) <= 0) or z[0] < 0 or z[0] > 50 or z[-1] - z[0] < 6000):
        raise ValueError("Require a continuous native sounding from within 50 m AGL through 6 km above its first level")
    height = (z - z[0]) * units.m
    u, v = u * units("m/s"), v * units("m/s")
    right, left, mean = mp.bunkers_storm_motion(p * units.Pa, u, v, height)
    result = {"right_motion_ms": right.m.tolist(), "left_motion_ms": left.m.tolist(),
              "mean_motion_ms": mean.m.tolist(), "layer_bottom_agl_m": float(z[0])}
    for top in (1000, 3000, 6000):
        du, dv = mp.bulk_shear(p * units.Pa, u, v, height=height, depth=top * units.m)
        result[f"bulk_shear_{top}m_ms"] = np.hypot(du, dv).m
        if top <= 3000:
            _, _, srh = mp.storm_relative_helicity(height, u, v, top * units.m,
                                                   storm_u=right[0], storm_v=right[1])
            result[f"right_srh_{top}m_m2s2"] = srh.m
    return result


def diagnose_native_column(points, *, station, model, initialization, valid_time):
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
    return {"station": station, "model": model, "initialization": initialization, "valid_time": valid_time,
            **locations.iloc[0].to_dict(), "native_levels": len(column), "derived": True,
            "source_parameters": fields, "method": "See docs/diagnostics.md for parcel and inversion methods",
            "parcel": parcel_diagnostics(p, t, q), "boundary_layer": boundary_layer(p, t, q, z)}
