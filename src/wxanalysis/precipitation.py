"""Shared precipitation product and interval semantics."""

import pandas as pd

ACCUMULATIONS = frozenset({"qpf", "convective_qpf"})
WATER_UNITS = frozenset({"kg m**-2", "kg/m^2", "mm"})


def point_intervals(rows):
    """Canonicalize native point windows, including the legacy published CSV format."""
    rows = rows.copy()
    if not rows.units.isin(WATER_UNITS).all() or not rows.vertical_type.eq("surface").all():
        raise ValueError("Expected surface water-equivalent accumulation units")
    init = pd.to_datetime(rows.initialization, utc=True)
    lead, start = (pd.to_numeric(rows[key]) for key in ("lead_hour", "interval_start_hour"))
    duration = lead - start
    if (not duration.gt(0).all() or not start.ge(0).all()
            or not (lead.mod(1).eq(0) & start.mod(1).eq(0)).all()):
        raise ValueError("Accumulation offsets must be whole hours with 0 <= start < end")
    begin = init + pd.to_timedelta(start, unit="h")
    end = init + pd.to_timedelta(lead, unit="h")
    for key, expected in (("valid_time", end), ("interval_start", begin), ("interval_end", end)):
        if key in rows and not pd.to_datetime(rows[key], utc=True).eq(expected).all():
            raise ValueError(f"Inconsistent accumulation {key}")
    if "step_type" in rows and not rows.step_type.eq("accum").all():
        raise ValueError("Expected GRIB accumulation type")
    rows["interval_start"] = begin
    rows["interval_end"] = end
    rows["window_hours"] = duration
    return rows


def convective_partition(table):
    """Pair native scheme-generated and total precipitation without temporal interpolation."""
    rows = point_intervals(table[table.parameter.isin(ACCUMULATIONS)])
    keys = ["model", "product", "source", "initialization", "station", "sample_lat", "sample_lon",
            "interval_start", "interval_end", "units"]
    if rows[keys].isna().any().any() or rows[["model", "product", "source", "station"]].eq("").any().any():
        raise ValueError("Native source, product and point provenance are required")
    if rows.duplicated(keys + ["parameter"]).any():
        raise ValueError("Duplicate native precipitation records for the same interval")
    amounts = rows.pivot(index=keys, columns="parameter", values="value").reindex(columns=sorted(ACCUMULATIONS))
    amounts = amounts.rename(columns={"qpf": "total", "convective_qpf": "parameterized"})
    valid = amounts.total.gt(0) & amounts.parameterized.ge(0) & amounts.parameterized.le(amounts.total)
    amounts["status"] = "invalid_amounts"
    amounts.loc[amounts.total.eq(0) & amounts.parameterized.eq(0), "status"] = "zero_total"
    amounts.loc[amounts.total.isna(), "status"] = "missing_total"
    amounts.loc[amounts.parameterized.isna(), "status"] = "missing_parameterized"
    amounts.loc[valid, "status"] = "matched"
    amounts["fraction"] = amounts.parameterized.where(valid) / amounts.total.where(valid)
    amounts["residual"] = (amounts.total - amounts.parameterized).where(valid)
    amounts["derived"] = True
    return amounts.reset_index().rename_axis(columns=None)
