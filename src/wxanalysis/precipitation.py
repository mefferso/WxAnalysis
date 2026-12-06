"""Shared precipitation product and interval semantics."""

import numpy as np
import pandas as pd

from .precip_qc import (
    ACCUMULATIONS, ALL_ACCUMULATIONS, BLOCKED, ENSEMBLE_ACCUMULATIONS, ROUNDING_MM, STATUS, WATER_UNITS,
    Window, assess, ensemble_integrity_status, total_paths, unverified_rap_window,
)

POINT_PROVENANCE = ["model", "product", "initialization", "station", "sample_lat", "sample_lon", "units",
                    "precipitation_component", "grib_grid_id", "accumulation_source"]
STATUS_NAMES = {value: name for name, value in STATUS.items()}


def _component_matches(rows):
    expected = np.where(rows.parameter.eq("convective_qpf"), "parameterized_convection", "total")
    return rows.reindex(columns=["precipitation_component"]).precipitation_component.eq(expected)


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


def _window_from_row(row):
    identity = getattr(row, "source", "")
    identity += f"#{row.grib_offset:.0f}" if hasattr(row, "grib_offset") else (
        f"#{row.interval_start_hour}-{row.lead_hour}"
    )
    amount = row.value if getattr(row, "qc", "pass") == "pass" else float("nan")
    return Window(int(row.interval_start_hour), int(row.lead_hour), float(amount), identity,
                  float(getattr(row, "packing_error_mm", 0.0)),
                  unverified_rap_window(row.model, getattr(row, "source", ""),
                                        "total" if row.parameter == "qpf" else "parameterized_convection",
                                        row.interval_start_hour, row.lead_hour))


def point_integrity(table, *, detail=False):
    """Flag native rows and optionally return exact source paths for checked point windows."""
    output = table.copy()
    original = output.get("precipitation_qc", pd.Series("", index=output.index))
    output["precipitation_qc"] = original.fillna("")
    rows = output[output.parameter.isin(ALL_ACCUMULATIONS)]
    if rows.empty:
        return output, []
    # Positional row IDs let callers concatenate products with repeated DataFrame indices.
    good_positions = np.flatnonzero(output.parameter.isin(ALL_ACCUMULATIONS).to_numpy())
    rows = point_intervals(rows.reset_index(drop=True))
    rows["_row_position"] = good_positions
    rows["initialization"] = pd.to_datetime(rows.initialization, utc=True).dt.strftime("%Y-%m-%dT%H:%M:%SZ")
    statuses = output.precipitation_qc.to_numpy(dtype=object, copy=True)
    detail_rows = []
    supported = rows.reindex(columns=POINT_PROVENANCE + ["source", "grib_offset"]).notna().all(axis=1)
    strings = ["model", "product", "station", "grib_grid_id", "accumulation_source", "source"]
    supported &= rows.reindex(columns=strings).astype("string").fillna("").ne("").all(axis=1)
    supported &= _component_matches(rows)
    for _, row in rows[~supported].iterrows():
        position = row["_row_position"]
        if not statuses[position]:
            statuses[position] = ("rap_window_unverified" if unverified_rap_window(
                row["model"], row.get("source", ""), "total" if row.parameter == "qpf" else row.parameter,
                row.interval_start_hour, row.lead_hour,
            ) else "incompatible_provenance")
    groups = rows[supported].groupby(POINT_PROVENANCE, sort=True) if supported.any() else ()
    for keys, matching in groups:
        windows = [_window_from_row(row) for row in matching.itertuples(index=False)]
        ensemble = matching.parameter.isin(ENSEMBLE_ACCUMULATIONS).any()
        definition = ensemble_integrity_status(matching.to_dict("records")) if ensemble else None
        checked = assess(windows, unchecked=definition)
        for position, window, (flag, alternatives) in zip(matching["_row_position"], windows, checked, strict=True):
            name = STATUS_NAMES[int(flag)]
            if statuses[position] not in BLOCKED and (
                name not in {"insufficient_evidence", "rap_window_unverified"}
                or statuses[position] != "consistent"
            ):
                statuses[position] = name
            if detail and name in BLOCKED:
                detail_rows.append({
                    **dict(zip(POINT_PROVENANCE, keys, strict=True)),
                    "start_hour": window.start, "end_hour": window.end, "status": name,
                    "native": {"source": window.source,
                               "amount_mm": float(window.amount) if np.isfinite(window.amount) else None,
                               "packing_mm": window.packing_mm},
                    "alternative_partitions": alternatives,
                })
    output["precipitation_qc"] = statuses
    detail_rows.sort(key=lambda row: (*[row[key] for key in POINT_PROVENANCE],
                                       row["start_hour"], row["end_hour"], row["native"]["source"]))
    return output, detail_rows


def accumulation_total(table, start_hour, end_hour):
    """Resolve a requested window from exactly one provenanced station/component series."""
    rows = point_intervals(table)
    if rows.empty or not rows.parameter.isin(ALL_ACCUMULATIONS).all():
        raise ValueError("Expected one precipitation series")
    if not set(POINT_PROVENANCE + ["source", "grib_offset"]) <= set(rows):
        raise ValueError("Complete native precipitation provenance is required")
    if rows[POINT_PROVENANCE + ["source", "grib_offset"]].isna().any().any():
        raise ValueError("Complete native precipitation provenance is required")
    rows["initialization"] = pd.to_datetime(rows.initialization, utc=True)
    if (len(rows[POINT_PROVENANCE].drop_duplicates()) != 1
            or not _component_matches(rows).all()):
        raise ValueError("Incompatible precipitation provenance")
    if rows.parameter.isin(ENSEMBLE_ACCUMULATIONS).any():
        return {"status": ensemble_integrity_status(rows.to_dict("records")), "canonical_mm": None, "paths": []}
    windows = [_window_from_row(row) for row in rows.itertuples(index=False)]
    result = total_paths(windows, start_hour, end_hour)
    # Respect a veto computed from a fuller archive even when the caller has filtered it.
    flagged = rows.get("precipitation_qc", pd.Series("", index=rows.index))
    if flagged.isin(BLOCKED).any() and result["canonical_mm"] is not None:
        selected = rows[rows.interval_start_hour.ge(start_hour) & rows.lead_hour.le(end_hour)]
        if selected.get("precipitation_qc", pd.Series("", index=selected.index)).isin(BLOCKED).any():
            result.update(status="prior_integrity_veto", canonical_mm=None)
    return result


def convective_partition(table):
    """Pair native scheme-generated and total precipitation without temporal interpolation."""
    rows, _ = point_integrity(table[table.parameter.isin(ACCUMULATIONS)])
    rows = point_intervals(rows)
    keys = ["model", "product", "source", "initialization", "station", "sample_lat", "sample_lon",
            "interval_start", "interval_end", "units"]
    if rows[keys].isna().any().any() or rows[["model", "product", "source", "station"]].eq("").any().any():
        raise ValueError("Native source, product and point provenance are required")
    if rows.duplicated(keys + ["parameter"]).any():
        raise ValueError("Duplicate native precipitation records for the same interval")
    amounts = rows.pivot(index=keys, columns="parameter", values="value").reindex(columns=sorted(ACCUMULATIONS))
    amounts = amounts.rename(columns={"qpf": "total", "convective_qpf": "parameterized"})
    blocked = rows[rows.precipitation_qc.isin(BLOCKED)].set_index(keys).index
    veto = amounts.index.isin(blocked)
    valid = amounts.total.gt(0) & amounts.parameterized.ge(0) & amounts.parameterized.le(amounts.total) & ~veto
    packing = rows.get("packing_error_mm", pd.Series(np.nan, index=rows.index))
    tolerances = rows.assign(packing=packing).pivot(index=keys, columns="parameter", values="packing")
    tolerances = tolerances.reindex(columns=sorted(ACCUMULATIONS)).sum(axis=1, min_count=2) + 2 * ROUNDING_MM
    above = amounts.parameterized - amounts.total
    within = (amounts.total.ge(0) & above.gt(0) & above.le(tolerances) & ~veto)
    amounts["status"] = "invalid_amounts"
    amounts.loc[amounts.total.eq(0) & amounts.parameterized.eq(0), "status"] = "zero_total"
    amounts.loc[amounts.total.isna(), "status"] = "missing_total"
    amounts.loc[amounts.parameterized.isna(), "status"] = "missing_parameterized"
    amounts.loc[valid, "status"] = "matched"
    amounts.loc[within, "status"] = "within_packing_uncertainty"
    amounts["packing_tolerance_mm"] = tolerances
    amounts.loc[veto, "status"] = "accumulation_integrity_veto"
    amounts["fraction"] = amounts.parameterized.where(valid) / amounts.total.where(valid)
    amounts["residual"] = (amounts.total - amounts.parameterized).where(valid)
    amounts["derived"] = True
    return amounts.reset_index().rename_axis(columns=None)
