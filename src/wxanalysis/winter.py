"""Point wet-bulb diagnostics from same-cell near-surface model fields."""

import metpy.calc as mp
import numpy as np
from metpy.units import units

from .profiles import point_representativeness


def wet_bulb_2m(points, *, station, model, initialization, valid_time):
    fields = ("temperature_2m", "dewpoint_2m", "surface_pressure")
    selected = points.loc[
        points.station.eq(station) & points.model.eq(model) &
        points.initialization.eq(initialization) & points.valid_time.eq(valid_time) &
        points.qc.eq("pass") & points.parameter.isin(fields)
    ]
    columns = ["sample_lat", "sample_lon", "source", "native_grid_id"]
    if not set(columns) <= set(selected) or len(selected) != len(fields) or set(selected.parameter) != set(fields):
        raise ValueError("Need unique 2-m temperature, 2-m dewpoint and surface pressure with native provenance")
    lineage = selected[columns].drop_duplicates()
    if len(lineage) != 1 or lineage.isna().any(axis=None):
        raise ValueError("Wet bulb requires all inputs from a single documented native sample")
    table = selected.set_index("parameter")
    p = units.Quantity(table.value.surface_pressure, table.units.surface_pressure).to("hPa")
    t = units.Quantity(table.value.temperature_2m, table.units.temperature_2m).to("K")
    td = units.Quantity(table.value.dewpoint_2m, table.units.dewpoint_2m).to("K")
    if not np.isfinite([p.m, t.m, td.m]).all() or p.m <= 0 or t.m <= 0 or td.m <= 0 or td > t:
        raise ValueError("Require finite physical near-surface pressure, temperature and dewpoint at or below temperature")
    wet = mp.wet_bulb_temperature(p, t, td).to("K")
    return {"parameter": "wet_bulb_temperature_2m", "units": "K", "value": float(wet.m),
            "model": model, "station": station, "initialization": initialization, "valid_time": valid_time,
            "derived": True, "source_parameters": fields, **lineage.iloc[0].to_dict(),
            "representativeness": point_representativeness(selected),
            "method": "MetPy Normand method using native surface pressure as a 2-m pressure approximation"}


def quarantined_wbz(model, parameter):
    return model == "rap" and parameter == "wet_bulb_zero_height_native"


def wet_bulb_zero_profile(points, *, station, model, initialization, valid_time):
    """Independent sampled crossing, with native WBZ comparison if collocated."""
    from .profiles import profile

    fields = ["native_pressure", "native_temperature", "native_specific_humidity", "native_height"]
    at_time = points.loc[points.station.eq(station) & points.model.eq(model)
                         & points.initialization.eq(initialization) & points.valid_time.eq(valid_time)]
    rows = at_time.loc[at_time.parameter.isin(fields) & at_time.qc.eq("pass")]
    output = {"station": station, "model": model, "initialization": initialization, "valid_time": valid_time,
              "derived": True, "height_reference": "geopotential height above mean sea level",
              "native_status": "unavailable", "profile_status": "unavailable", "crossings": []}
    keys = ["sample_lat", "sample_lon", "native_grid_id"]
    matching = rows[[*keys, "source"]].drop_duplicates()
    if len(matching) != 1 or matching.isna().any(axis=None):
        output["profile_reason"] = "Need all four prerequisites on a single documented native cell"
        return output
    location = matching.iloc[0].to_dict()
    output.update(location, representativeness=point_representativeness(rows))
    native = at_time.loc[at_time.parameter.eq("wet_bulb_zero_height_native")]
    for key in keys:
        native = native.loc[native[key].eq(location[key])]
    if len(native) == 1:
        original = native.iloc[0]
        raw = original.get("raw_value", np.nan)
        raw = original.value if not np.isfinite(raw) else raw
        if np.isfinite(raw):
            output.update(native_raw_gpm=float(raw), native_status="unverified", native_source=original.source)
    column = rows.pivot(index="vertical_level", columns="parameter", values="value").sort_index()
    expected = dict(zip(fields, ("Pa", "K", "kg kg**-1", "gpm"), strict=True))
    if (any(set(rows.loc[rows.parameter.eq(name), "units"]) != {unit} for name, unit in expected.items())
            or not np.array_equal(column.index, np.arange(1, len(column) + 1))):
        output["profile_reason"] = "Need consecutive native levels with physically matched units"
        return output
    terrain = rows.model_terrain_m.dropna().unique() if "model_terrain_m" in rows else []
    try:
        p, t, td, z = profile(*(column[name] for name in fields))
    except ValueError as exc:
        output["profile_reason"] = str(exc)
        return output
    if len(terrain) != 1 or not 0 <= z[0] - terrain[0] <= 50 or not np.isfinite(td.m).all():
        output["profile_reason"] = "Need a finite, terrain-referenced wet profile starting within 50 m AGL"
        return output
    output.update(lowest_level_agl_m=float(z[0] - terrain[0]), profile_top_gpm=float(z[-1]),
                  method="MetPy Normand wet bulb; linear height interpolation across adjacent levels")
    # Limit to uncertainty in the sampled column. Keep shallow unresolved
    # freezing layers and plateaus separate from a resolved no-crossing outcome.
    tw = mp.wet_bulb_temperature(p.to("hPa"), t, td).to("degC").m
    if not np.isfinite(tw).all():
        output["profile_reason"] = "Wet-bulb solution is nonfinite"
        return output
    zero = np.flatnonzero(tw == 0)
    crossings = []
    for i in np.flatnonzero(tw[:-1] * tw[1:] < 0):
        low, high = map(float, z[i:i + 2])
        crossings.append({"height_gpm": low - float(tw[i] * (high - low) / (tw[i + 1] - tw[i])),
                          "bracket_gpm": [low, high], "resolved": high - low <= 1000})
    for i in zero:
        if 0 < i < len(tw) - 1 and tw[i - 1] * tw[i + 1] < 0:
            low, high = float(z[i - 1]), float(z[i + 1])
            crossings.append({"height_gpm": float(z[i]), "bracket_gpm": [low, high],
                              "resolved": high - low <= 1000})
    crossings.sort(key=lambda crossing: crossing["height_gpm"])
    if zero.size and (zero[0] == 0 or zero[-1] == len(z) - 1 or np.any(np.diff(zero) == 1)):
        status = "ambiguous_zero_plateau_or_boundary"
    elif crossings:
        status = "resolved_crossings" if all(c["resolved"] for c in crossings) else "underresolved_crossings"
    elif tw[0] > 0 and p[-1].m > 50000:
        status = "incomplete_warm_profile"
    else:
        status = "no_sampled_crossing_warm" if tw[0] > 0 else "no_sampled_crossing_cold"
    output.update(profile_status=status, crossings=crossings)
    if output["native_status"] == "unverified" and status == "resolved_crossings":
        low, high = crossings[0]["bracket_gpm"]
        if low <= output["native_raw_gpm"] <= high:
            output["native_status"] = "corroborated"
        elif z[0] <= output["native_raw_gpm"] <= z[-1] or output["native_raw_gpm"] < terrain[0]:
            output["native_status"] = "contradictory"
    return output


def screen_wbz_points(points, *, raw=False):
    """Screen newly ingested and legacy RAP WBZ point artifacts."""
    if not {"model", "parameter"} <= set(points):
        return points
    blocked = points.model.eq("rap") & points.parameter.eq("wet_bulb_zero_height_native")
    if not blocked.any():
        return points
    points = points.copy()
    points.loc[blocked, "qc"] = "quarantined_native_wbz"
    if "raw_value" not in points:
        points["raw_value"] = np.nan
    values = points.loc[blocked, "raw_value"].fillna(points.loc[blocked, "value"])
    points.loc[blocked, "value"] = values if raw else np.nan
    points.loc[blocked, "raw_value"] = values if raw else np.nan
    return points
