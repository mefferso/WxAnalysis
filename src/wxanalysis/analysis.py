"""Utilities for querying points and making like-for-like comparisons."""

from pathlib import Path
import json

import numpy as np
import pandas as pd
import xarray as xr

from .isobaric import IsobaricMask, usable_points
from .precip_qc import ALL_ACCUMULATIONS, BLOCKED, usable_grid
from .precipitation import point_integrity, point_intervals
from .winter import quarantined_wbz, screen_wbz_points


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


def points_at(table, station, *, parameter=None, native_profile=False, raw_precip=False, raw_pressure=False):
    subset = screen_wbz_points(table[table.station.eq(station)])
    if native_profile:
        subset = subset[subset.vertical_type.eq("hybrid")]
    if parameter is not None:
        subset = subset[subset.parameter.eq(parameter)]
    if not raw_precip and subset.parameter.isin(ALL_ACCUMULATIONS).any():
        subset, _ = point_integrity(subset)
        subset.loc[subset.precipitation_qc.isin(BLOCKED), "value"] = np.nan
    return usable_points(subset, raw=raw_pressure).sort_values(["valid_time", "initialization", "vertical_level"])


def compare_points(table, parameter):
    """Align by station, valid time, level, units, and accumulation interval."""
    rows = usable_points(screen_wbz_points(table[table.parameter.eq(parameter)]))
    rows = rows[rows.value.notna()]
    if parameter in ALL_ACCUMULATIONS:
        rows, _ = point_integrity(rows)
        rows = rows[~rows.precipitation_qc.isin(BLOCKED)]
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
    result = rows.pivot(index=keys + ["window_hours"], columns="guidance", values="value").reset_index()
    if "ensemble_planned_member_count" in rows:
        columns = ["guidance", "valid_time", "ensemble_member_count", "ensemble_planned_member_count"]
        available = [key for key in columns if key in rows]
        result.attrs["ensemble_membership"] = rows.loc[rows.model.eq("refs"), available].drop_duplicates().to_json(orient="records")
    return result


def first_threshold(table, parameter, threshold, *, duration_hours=None):
    """First sampled exceedance. For accumulation, specify window hours and inspect status."""
    rows = usable_points(screen_wbz_points(table[table.parameter.eq(parameter)]))
    keys = ["model", "initialization", "station", "vertical_type", "vertical_level", "units"]
    if parameter not in ALL_ACCUMULATIONS:
        if duration_hours is not None:
            raise ValueError("Window duration applies only to accumulations")
        rows = rows.sort_values("valid_time").copy()
        rows["previous_sample_time"] = rows.valid_time.where(np.isfinite(rows.value)).groupby(
            [rows[key] for key in keys], dropna=False).transform(lambda times: times.ffill().shift())
        result = rows[rows.value.ge(threshold)].drop_duplicates(keys).copy()
        result["threshold_status"] = np.where(result.previous_sample_time.notna(),
                                              "interval_censored", "first_usable_sample")
        return result
    if duration_hours is None or not np.isfinite(duration_hours) or duration_hours <= 0:
        raise ValueError("An explicit positive accumulation duration_hours is required")
    if not np.isfinite(threshold):
        raise ValueError("Accumulation threshold must be finite")
    if "product" in rows:
        keys.append("product")
    rows, _ = point_integrity(rows)
    rows = point_intervals(rows)
    series = rows[keys].drop_duplicates()
    selected = rows[rows.window_hours.eq(duration_hours) & np.isfinite(rows.value) & rows.value.ge(0)]
    if selected.duplicated(keys + ["interval_end"]).any():
        raise ValueError("Duplicate samples for one accumulation window")
    blocked = (selected[selected.precipitation_qc.isin(BLOCKED)].groupby(keys, dropna=False).size()
               .rename("ambiguous_samples").reset_index())
    selected = selected[~selected.precipitation_qc.isin(BLOCKED)]
    coverage = selected.groupby(keys, dropna=False).size().rename("covered_samples").reset_index()
    first = selected[selected.value.ge(threshold)].sort_values("interval_end").drop_duplicates(keys)
    result = series.merge(coverage, on=keys, how="left").merge(first, on=keys, how="left")
    result = result.merge(blocked, on=keys, how="left")
    result["ambiguous_samples"] = result.ambiguous_samples.fillna(0).astype(int)
    result["covered_samples"] = result.covered_samples.fillna(0).astype(int)
    result["window_hours"] = duration_hours
    result["threshold_status"] = np.select(
        [result.value.notna() & result.ambiguous_samples.gt(0), result.value.notna(),
         result.ambiguous_samples.gt(0), result.covered_samples.gt(0)],
        ["exceeded_with_ambiguous_coverage", "exceeded", "ambiguous_coverage", "no_sampled_exceedance"], default="no_coverage",
    )
    return result


def dewpoint_depression(table):
    """Calculate 2-m T minus Td from collocated point samples in kelvins."""
    fields = table[table.parameter.isin(["temperature_2m", "dewpoint_2m"]) & table.units.eq("K")]
    keys = ["model", "initialization", "valid_time", "station", "sample_lat", "sample_lon"]
    aligned = fields.pivot(index=keys, columns="parameter", values="value")
    aligned = aligned.reindex(columns=["temperature_2m", "dewpoint_2m"])
    return (aligned.temperature_2m - aligned.dewpoint_2m).rename("dewpoint_depression_k").reset_index()


def difference(left, right, variable, *, left_surface=None, right_surface=None):
    """Subtract fields on an identical native grid and valid time."""
    if not left.time.variable.equals(right.time.variable):
        raise ValueError("Valid times differ")
    for coordinate in ("latitude", "longitude"):
        if not left[coordinate].variable.equals(right[coordinate].variable):
            raise ValueError("Grid locations differ; regrid before subtracting")
    a, b = xr.align(left[variable], right[variable], join="exact")
    if any(quarantined_wbz(ds.attrs.get("model"), field.attrs.get("parameter", variable))
           for ds, field in ((left, a), (right, b))):
        raise ValueError("RAP native wet-bulb-zero heights are quarantined")
    ensemble = a.attrs.get("ensemble_statistic") or b.attrs.get("ensemble_statistic")
    metadata = {}
    if ensemble:
        for key in ("ensemble_product_family", "ensemble_statistic", "threshold_operator_encoded",
                    "threshold_operator", "threshold", "threshold_units"):
            if a.attrs.get(key) != b.attrs.get(key):
                raise ValueError(f"Incompatible REFS {key}")
        if any(field.attrs.get("step_type") == "accum" for field in (a, b)):
            for key in ("interval_start", "interval_end"):
                if not a.attrs.get(key) or a.attrs.get(key) != b.attrs.get(key):
                    raise ValueError("Ensemble accumulation windows differ")
        metadata = {f"{side}_{key}": field.attrs[key] for side, field in (("left", a), ("right", b))
                    for key in ("ensemble_member_count", "ensemble_planned_member_count") if key in field.attrs}

    for key in ("units", "vertical_type", "vertical_level", "wind_orientation"):
        if a.attrs.get(key) != b.attrs.get(key):
            raise ValueError(f"Incompatible {key}")
    if str(a.attrs.get("parameter", "")).startswith("native_"):
        raise ValueError("Native levels require a common physical vertical coordinate")
    if a.attrs.get("wind_orientation", "") in {"grid_relative", "unknown"}:
        if a.attrs.get("wind_orientation") == "unknown" or not left.crs.identical(right.crs):
            raise ValueError("Wind orientations must agree")
    if a.attrs.get("parameter") in ALL_ACCUMULATIONS or b.attrs.get("parameter") in ALL_ACCUMULATIONS:
        if any(not a.attrs.get(key) or a.attrs[key] != b.attrs.get(key)
               for key in ("parameter", "interval_start", "interval_end")):
            raise ValueError("Accumulation products or intervals differ")
        if a.attrs.get("ensemble_statistic") or b.attrs.get("ensemble_statistic"):
            raise ValueError("Ensemble accumulation difference requires verified compatible definitions")
        a, b = a.where(usable_grid(a)), b.where(usable_grid(b))
    if "pressure" in a.dims or a.attrs.get("vertical_type") in {"isobaricInhPa", "isobaricInPa"}:
        a = IsobaricMask(left, left_surface).apply(a)
        b = IsobaricMask(right, right_surface).apply(b)
    return (a - b).assign_attrs(units=a.attrs["units"], derived=1, **metadata)


def read_manifest(root):
    return json.loads((Path(root) / "manifest.json").read_text())
