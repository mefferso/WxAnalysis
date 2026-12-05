"""Utilities for querying points and making like-for-like comparisons."""

from pathlib import Path
import json

import pandas as pd
import xarray as xr


def open_grid(root, model, initialization, lead):
    """Open one native-grid forecast with xarray's lazy file backend."""
    cycle = pd.Timestamp(initialization)
    if cycle.tzinfo is None:
        raise ValueError("Initialization must include a UTC offset")
    stamp = cycle.tz_convert("UTC").strftime("%Y%m%dT%HZ")
    return xr.open_dataset(Path(root) / "grids" / f"{model}-{stamp}-f{lead:03d}.nc")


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
    if rows.wind_orientation.eq("grid_relative").any():
        raise ValueError("Rotate grid-relative winds before comparing model components")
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


def read_manifest(root):
    return json.loads((Path(root) / "manifest.json").read_text())
