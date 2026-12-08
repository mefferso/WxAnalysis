"""Severe diagnostics for continuous, collocated native point soundings."""

import metpy.calc as mp
import numpy as np
from metpy.units import units

from .profiles import _lift, profile, storm_kinematics


def height_for_pressure(pressure, p, z):
    if pressure is None or not p[-1] <= pressure <= p[0]:
        return None
    return float(np.interp(np.log(pressure), np.log(p[::-1]), z[::-1]))


def severe_thermodynamics(pressure_pa, temperature_k, specific_humidity, height_agl_m, parcels):
    """Sample Thompson inflow bounds and MetPy DCAPE from the lowest native level."""
    p, t, td, z = profile(pressure_pa, temperature_k, specific_humidity, height_agl_m)
    if not 0 <= z[0] <= 50:
        raise ValueError("Severe profile requires a lowest level within 50 m AGL")
    q = np.asarray(specific_humidity)
    lapse = {}
    for bottom, top in ((0, 1000), (1000, 3000), (3000, 6000)):
        if z[0] <= bottom < top <= z[-1]:
            tb, tt = np.interp([bottom, top], z, t.m)
            lapse[f"{bottom}_{top}_m_agl"] = float(1000 * (tb - tt) / (top - bottom))
    for bottom, top in ((850, 700), (700, 500)):
        zb, zt = (height_for_pressure(bound, p.m / 100, z) for bound in (bottom, top))
        if zb is not None and zt is not None:
            tb, tt = np.interp([zb, zt], z, t.m)
            lapse[f"{bottom}_{top}_hpa"] = float(1000 * (tb - tt) / (zt - zb))
    if 0 < z[0] < 1000 <= z[-1]:
        lapse["lowest_level_to_1000_m_agl"] = float(
            1000 * (t.m[0] - np.interp(1000, z, t.m)) / (1000 - z[0]))
    result = {"lowest_level_agl_m": float(z[0]), "lapse_rates_k_km": lapse,
              "right_effective_stp_cin": None, "right_effective_stp_status": "inflow_unresolved"}
    for key, parcel in parcels.items():
        result[f"{key}_lcl_agl_m"] = height_for_pressure(parcel["lcl_hpa"], p.m / 100, z)
        result[f"{key}_source_agl_m"] = height_for_pressure(parcel["source_pressure_hpa"], p.m / 100, z)
    if p[0] >= 700 * units.hPa and p[-1] <= 500 * units.hPa:
        # Match MetPy's hard-coded hPa layer bounds before it builds interpolation nodes.
        pressure = p.to("hPa")
        last = np.searchsorted(-pressure.m, -500, side="left") + 1
        pressure, temperature, dewpoint = pressure[:last], t[:last], td[:last]
        if np.isfinite(dewpoint.m).all():
            energy, descent, _ = mp.downdraft_cape(pressure, temperature, dewpoint)
            if np.ndim(energy.m) == 0 and np.isfinite(energy.m):
                result["dcape_to_lowest_level_j_kg"] = float(energy.to("J/kg").m)
                result["dcape_highest_integrated_level_hpa"] = float(descent[-1].to("hPa").m)
    if "dcape_to_lowest_level_j_kg" not in result:
        result["dcape_unavailable"] = "Need continuous finite dewpoint and 700–500 hPa source layer"

    # A profile that ends in the mid troposphere can hide a qualifying buoyancy lobe.
    if p[-1] > 200 * units.hPa:
        result["inflow_unavailable"] = "Require continuous thermodynamics through at least 200 hPa"
        return result
    base = None
    # Limit source search to the lower troposphere. Report this boundary even if no layer qualifies.
    search = np.flatnonzero(p >= p[0] - 400 * units.hPa)
    for i in search:
        parcel = _lift(p[i:], t[i:], q[i:], t[i], q[i])
        if parcel["open_top"]:
            result["inflow_unavailable"] = "Source parcel is still buoyant at the profile top"
            return result
        qualifies = parcel["cape_j_kg"] >= 100 and parcel["cin_j_kg"] >= -250
        if qualifies and base is None:
            base = i
        elif not qualifies and base is not None:
            top = i - 1
            result["inflow"] = {"base_agl_m": float(z[base]), "top_agl_m": float(z[top]),
                                "depth_m": float(z[top] - z[base]), "base_hpa": float(p[base].m / 100),
                                "top_hpa": float(p[top].m / 100)}
            # The nearest adequately sampled model parcel represents the surface.
            # Where that parcel fails, require a resolved near-surface exclusion
            # before labeling the qualifying inflow elevated.
            if base == 0:
                attachment = "surface_rooted"
            elif z[base - 1] > 50 and np.max(np.diff(z[:base + 1])) <= 300:
                attachment = "elevated"
            else:
                attachment = "ambiguous"
            result["inflow"]["surface_attachment"] = attachment
            result["right_effective_stp_status"] = {
                "surface_rooted": "ingredients_unavailable",
                "elevated": "zero_elevated_inflow",
                "ambiguous": "surface_attachment_unresolved",
            }[attachment]
            if attachment == "elevated":
                result["right_effective_stp_cin"] = 0.0
            return result
    result["inflow_unavailable"] = (
        "Layer remains open at source search limit" if base is not None
        else "No qualifying sampled source in the lowest 400 hPa"
    )
    return result


def _shear(z, u, v, bottom, top):
    ua, ub = np.interp([bottom, top], z, u)
    va, vb = np.interp([bottom, top], z, v)
    return float(np.hypot(ub - ua, vb - va))


def effective_kinematics(p, z, u, v, severe, parcels):
    """Use right-moving Bunkers motion, sampled inflow and MU equilibrium height."""
    motion = storm_kinematics(p, z, u, v)["right_motion_ms"]

    base, top = (severe["inflow"][key] for key in ("base_agl_m", "top_agl_m"))
    if top <= base:
        raise ValueError("Only one native level qualifies; effective inflow depth is unresolved")
    esrh = None
    if motion is not None:
        _, _, esrh = mp.storm_relative_helicity(
            (z - z[0]) * units.m, u * units("m/s"), v * units("m/s"),
            (top - base) * units.m, bottom=(base - z[0]) * units.m,
            storm_u=motion[0] * units("m/s"), storm_v=motion[1] * units("m/s"),
        )
        esrh = float(esrh.to("m**2/s**2").m)
    result = {"right_effective_srh_m2s2": esrh, "right_motion_ms": motion,
              **{k: severe[k] for k in ("right_effective_stp_cin", "right_effective_stp_status") if k in severe}}
    mu, ml = (parcels[k] for k in ("most_unstable_300hpa", "mixed_100hpa"))
    el = height_for_pressure(mu["el_hpa"], p / 100, z)
    if el is None or mu["open_top"] or el <= top:
        result["effective_shear_unavailable"] = "MU equilibrium level must be resolved above the inflow top"
        return result
    midpoint = base + 0.5 * (el - base)
    shear = _shear(z, u, v, base, midpoint)
    result.update(effective_bulk_shear_ms=shear, effective_bulk_shear_top_agl_m=midpoint,
                  most_unstable_el_agl_m=el)
    if esrh is None:
        result["effective_srh_unavailable"] = "Right-moving Bunkers motion is undefined"
        return result
    result["right_scp"] = mu["cape_j_kg"] / 1000 * esrh / 50 * (min(shear, 20) / 20 if shear >= 10 else 0)
    lcl = severe["mixed_100hpa_lcl_agl_m"]
    if (severe["inflow"].get("surface_attachment") == "surface_rooted"
            and lcl is not None and not ml["open_top"] and ml["el_hpa"] is not None):
        result["right_effective_stp_status"] = "calculated_surface_rooted"
        shear_term = min(shear, 30) / 20 if shear >= 12.5 else 0
        lcl_term = np.clip((2000 - lcl) / 1000, 0, 1)
        cin_term = np.clip((200 + ml["cin_j_kg"]) / 150, 0, 1)
        result["right_effective_stp_cin"] = float(max(
            0, ml["cape_j_kg"] / 1500 * esrh / 150 * shear_term * lcl_term * cin_term))
    return result
