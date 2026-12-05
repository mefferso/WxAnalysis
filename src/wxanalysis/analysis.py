"""Utilities for querying points and making like-for-like comparisons."""

from pathlib import Path
import json

import pandas as pd
import xarray as xr


def open_grid(root, model, initialization, lead, *, product="grid"):
    """Open one native-grid forecast with xarray's lazy file backend."""
    cycle = pd.Timestamp(initialization)
    if cycle.tzinfo is None:
        raise ValueError("Initialization must include a UTC offset")
    stamp = cycle.tz_convert("UTC").strftime("%Y%m%dT%HZ")
    if product not in {"grid", "surface"}:
        raise ValueError("Only grid and surface products have gridded exports")
    suffix = "" if product == "grid" else "-surface"
    return xr.open_dataset(Path(root) / "grids" / f"{model}-{stamp}-f{lead:03d}{suffix}.nc")


def points_at(table, station, *, parameter=None, native_profile=False):
    subset = table[table.station.eq(station)]
    if native_profile:
        subset = subset[subset.vertical_type.eq("hybrid")]
    if parameter is not None:
        subset = subset[subset.parameter.eq(parameter)]
    return subset.sort_values(["valid_time", "initialization", "vertical_level"])


def compare_points(table, parameter):
    """Align by station, valid time, level, units, and accumulation interval."""
    rows = table[table.parameter.eq(parameter) & table.value.notna()]
    keys = ["station", "valid_time", "vertical_type", "vertical_level", "units"]
    rows = rows.assign(
        window_hours=rows.lead_hour - rows.interval_start_hour,
        guidance=rows.model + "/" + rows.initialization,
    )
    if rows.wind_orientation.isin(["grid_relative", "unknown"]).any():
        raise ValueError("Confirm and rotate wind orientations before comparing model components")
    if rows.vertical_type.eq("hybrid").any():
        raise ValueError("Interpolate independent native profiles to common pressure or height first")
    if rows.empty:
        return pd.DataFrame()
    return rows.pivot(index=keys + ["window_hours"], columns="guidance", values="value").reset_index()


def first_threshold(table, parameter, threshold):
    """First sampled exceedance per model, cycle, station, and vertical coordinate."""
    rows = table[table.parameter.eq(parameter) & table.value.ge(threshold)]
    keys = ["model", "initialization", "station", "vertical_type", "vertical_level", "units"]
    return rows.sort_values("valid_time").drop_duplicates(keys)


def dewpoint_depression(table):
    """Calculate 2-m T minus Td from collocated point samples in kelvins."""
    fields = table[table.parameter.isin(["temperature_2m", "dewpoint_2m"]) & table.units.eq("K")]
    keys = ["model", "initialization", "valid_time", "station", "sample_lat", "sample_lon"]
    aligned = fields.pivot(index=keys, columns="parameter", values="value")
    aligned = aligned.reindex(columns=["temperature_2m", "dewpoint_2m"])
    return (aligned.temperature_2m - aligned.dewpoint_2m).rename("dewpoint_depression_k").reset_index()


def difference(left, right, variable):
    """Subtract fields on an identical native grid and valid time."""
    if not left.time.variable.equals(right.time.variable):
        raise ValueError("Valid times differ")
    for coordinate in ("latitude", "longitude"):
        if not left[coordinate].variable.equals(right[coordinate].variable):
            raise ValueError("Grid locations differ; regrid before subtracting")
    a, b = xr.align(left[variable], right[variable], join="exact")
    for key in ("units", "vertical_type", "vertical_level", "wind_orientation"):
        if a.attrs.get(key) != b.attrs.get(key):
            raise ValueError(f"Incompatible {key}")
    if str(a.attrs.get("parameter", "")).startswith("native_"):
        raise ValueError("Native levels require a common physical vertical coordinate")
    if a.attrs.get("wind_orientation", "") in {"grid_relative", "unknown"}:
        if a.attrs.get("wind_orientation") == "unknown" or not left.crs.identical(right.crs):
            raise ValueError("Wind orientations must agree")
    if a.attrs.get("interval_start") != b.attrs.get("interval_start"):
        if a.attrs.get("parameter") == "qpf":
            raise ValueError("Accumulation intervals differ")
    return (a - b).assign_attrs(units=a.attrs["units"], derived=1)


def read_manifest(root):
    return json.loads((Path(root) / "manifest.json").read_text())
