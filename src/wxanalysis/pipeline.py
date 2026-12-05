"""Build atomic per-product regional grids and point tables with provenance."""

from datetime import UTC, datetime, timedelta
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import re

import eccodes as ec
import numpy as np
import pandas as pd
import requests
import xarray as xr

from . import __version__
from .analysis import compare_points
from .grib import Grid, fields, get, identity
from .source import download, index, object_size, product_url, ranges, select

MAX_OUTPUT = 3 * 1024**3


class BudgetExceeded(ValueError):
    """Selected data exceed the event's bounded capacity."""


def dump(path, entry):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(entry, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def grid_signature(handle):
    fingerprint = get(handle, "md5Section3")
    if not fingerprint:
        raise ValueError("Missing GRIB grid fingerprint")
    return fingerprint


def process_product(root, model, product, spec, cycle, lead, bounds, stations,
                    parameters, levels, remaining, inventory_only):
    url = product_url(spec, product, cycle, lead)
    valid = cycle + timedelta(hours=lead)
    context = {
        "model": model, "product": product, "initialization": cycle.isoformat(),
        "lead_hour": lead, "valid_time": valid.isoformat(), "source": url,
        "resolution_km": spec["resolution_km"],
    }
    report = {**context, "requested": sorted(parameters), "available": [], "missing": [],
              "selected_bytes": 0, "status": "missing"}
    records = index(url)
    selected = select(records, parameters, levels, cycle, lead)
    if not selected:
        report["missing"] = sorted(parameters)
        report["error"] = "No requested indexed fields" if records else "Index absent or inaccessible"
        return report, []
    tasks = ranges(records, selected, object_size(url) if records[-1] in selected
                   or records[-1].offset in {item.offset for item in selected} else 0)
    report["selected_bytes"] = sum(stop - start for start, stop, _ in tasks)
    report["inventory_fields"] = len(selected)
    if inventory_only:
        report["available"] = sorted(set(selected.values()))
        report["missing"] = sorted(set(parameters) - set(selected.values()))
        report["status"] = "inventory"
        return report, []
    if report["selected_bytes"] > remaining[0]:
        raise BudgetExceeded(
            f"Selected ranges require {report['selected_bytes']:,} bytes with {remaining[0]:,} remaining"
        )
    remaining[0] -= report["selected_bytes"]
    table = []
    grid = None
    extrema = []
    errors = []
    seen_fields = set()
    grid_fields = {}
    station_points = []
    collected = {}
    with TemporaryDirectory(prefix="ranges-", dir=root) as folder:
        for (_, _, messages), path in download(tasks, url, folder):
            for record, handle in fields(path, messages):
                if record not in selected:
                    continue
                name = selected[record]
                try:
                    kind, level, start = identity(handle, record, parameters[name][2], cycle, lead)
                    true_name = f"qpf_{start:03d}_{lead:03d}" if name == "qpf" else name
                    key = (true_name, kind, level)
                    if key in seen_fields:
                        raise ValueError(f"Duplicate GRIB field and interval {key}")
                    current_signature = grid_signature(handle)
                    if grid is None:
                        grid = Grid.from_grib(handle, bounds)
                        station_points = list(grid.stations(stations, bounds))
                        signature = current_signature
                    elif current_signature != signature:
                        raise ValueError("Product contains different GRIB grids")
                    values = grid.extract(handle)
                    if not np.isfinite(values).any():
                        raise ValueError("No finite values in domain")
                    units = get(handle, "units", "unknown")
                    if name == "reflectivity" and units == "unknown":
                        units = "dBZ"  # Explicitly validated GRIB parameter codes.
                    if units == "unknown":
                        raise ValueError("Unknown units for configured parameter")
                    if name == "reflectivity" and units == "dB":
                        units = "dBZ"
                    wind = ""
                    if name in {"u", "v", "u_10m", "v_10m", "native_u", "native_v"}:
                        wind = {0: "earth_relative", 1: "grid_relative"}.get(
                            get(handle, "uvRelativeToGrid"), "unknown"
                        )
                    metadata = {
                        "parameter": name, "units": units, "vertical_type": kind,
                        "vertical_level": level, "interval_start_hour": start,
                        "interval_start": (cycle + timedelta(hours=start)).isoformat(),
                        "interval_end": valid.isoformat(), "wind_orientation": wind,
                        "derived": 0, "qc": "pass",
                        "grib_parameter": ".".join(str(get(handle, k)) for k in
                                                   ("discipline", "parameterCategory", "parameterNumber")),
                    }
                    points = [{**context, **metadata, **station,
                               "value": float(values[row, col]),
                               "qc": "pass" if np.isfinite(values[row, col]) else "masked"}
                              for (row, col), station in station_points]
                    table.extend(points)
                    if product != "native":
                        grid_fields.setdefault(true_name, []).append((level, values, metadata))
                        row, col = np.unravel_index(np.nanargmax(values), values.shape)
                        extrema.append({**context, **metadata, "minimum": float(np.nanmin(values)),
                                        "maximum": float(values[row, col]),
                                        "max_lat": float(grid.latitude[row, col]),
                                        "max_lon": float(grid.longitude[row, col])})
                    seen_fields.add(key)
                    collected.setdefault(name, set()).add(record.level)
                except (ValueError, ec.CodesInternalError) as exc:
                    errors.append(f"{name} / {record.level}: {exc}")
            path.unlink()
    for name, (_, level_type, _) in parameters.items():
        expected = levels[level_type] if level_type in levels else [level_type]
        for pattern in expected:
            if not any(re.fullmatch(pattern, actual) for actual in collected.get(name, [])):
                report["missing"].append({"parameter": name, "level": pattern})
    report["available"] = {name: sorted(found) for name, found in collected.items()}
    report["errors"] = errors
    report["status"] = "partial" if report["missing"] or errors else "complete"
    report["retrieved_at"] = datetime.now(UTC).isoformat()
    for row in table:
        row.update(retrieved_at=report["retrieved_at"], processing_version=__version__)
    if grid_fields:
        ds = grid.dataset()
        ds.attrs.update(context, processing_version=__version__, retrieved_at=report["retrieved_at"],
                        bbox_wsen=list(bounds), Conventions="CF-1.10")
        ds = ds.assign_coords(
            time=np.datetime64(valid.replace(tzinfo=None)),
            forecast_reference_time=np.datetime64(cycle.replace(tzinfo=None)),
            forecast_period=xr.DataArray(lead, attrs={"units": "h", "standard_name": "forecast_period"}),
        )
        ds.time.attrs["standard_name"] = "time"
        ds.forecast_reference_time.attrs["standard_name"] = "forecast_reference_time"
        pressures = sorted({level for entries in grid_fields.values()
                            for level, _, meta in entries if meta["vertical_type"] == "isobaricInhPa"},
                           reverse=True)
        if pressures:
            ds = ds.assign_coords(pressure=pressures)
            ds.pressure.attrs.update(units="hPa", positive="down", standard_name="air_pressure")
        for name, entries in grid_fields.items():
            variable_attrs = dict(entries[0][2], grid_mapping="crs")
            if variable_attrs["vertical_type"] == "isobaricInhPa":
                entries.sort(key=lambda item: item[0], reverse=True)
                variable_attrs.pop("vertical_level")
                arr = xr.DataArray(np.stack([entry[1] for entry in entries]), dims=("pressure", "y", "x"),
                                   coords={"pressure": [entry[0] for entry in entries]}, attrs=variable_attrs)
                ds[name] = arr
            else:
                ds[name] = (("y", "x"), entries[0][1], variable_attrs)
        stamp = cycle.strftime("%Y%m%dT%HZ")
        suffix = "" if product == "grid" else f"-{product}"
        path = root / "grids" / f"{model}-{stamp}-f{lead:03d}{suffix}.nc"
        temporary = path.with_suffix(".tmp")
        encoding = {name: {"zlib": True, "complevel": 4, "shuffle": True} for name in grid_fields}
        ds.to_netcdf(temporary, engine="h5netcdf", encoding=encoding)
        temporary.replace(path)
        report["grid_file"] = path.relative_to(root).as_posix()
        report["grid_bytes"] = path.stat().st_size
    report["extrema"] = extrema
    return report, table


def run(root, plan, bounds, stations, package, registry, budget, inventory_only, event):
    root.mkdir(parents=True, exist_ok=False)
    (root / "grids").mkdir()
    reports, rows, extrema, limitations = [], [], [], []
    remaining = [budget]
    output_bytes = 0
    interrupted = False
    for model, spec, cycle, lead in plan:
        for product in ("grid", "surface", "native"):
            if product == "surface" and product not in spec:
                continue
            names = list(package["parameters"])
            unsupported = set(spec.get("unavailable_parameters", []))
            if lead == 0:
                unsupported.add("qpf")
            if product == "grid":
                for name in sorted(unsupported.intersection(names)):
                    limitations.append({
                        "model": model, "initialization": cycle.isoformat(), "lead_hour": lead,
                        "parameter": name, "reason": ("no analysis-hour accumulation" if name == "qpf"
                                                        else "field absent from configured model product"),
                    })
            names = [name for name in names if name not in unsupported]
            native_land = spec.get("land_mask_in_native") and "land_mask" in names
            if native_land:
                names.remove("land_mask")
            if product == "native":
                names = [name for name in registry if name.startswith("native_") and package["native_levels"]]
                if native_land:
                    names.append("land_mask")
            elif "surface" in spec:
                names = [name for name in names if (registry[name][1] == "pressure") == (product == "grid")]
            if not names:
                continue
            context = {"model": model, "product": product, "initialization": cycle.isoformat(),
                       "lead_hour": lead, "valid_time": (cycle + timedelta(hours=lead)).isoformat()}
            if product == "native" and product not in spec:
                reports.append({**context, "status": "unavailable", "expected_limitation": True, "missing": names,
                                "error": "No native-level GRIB product configured for this model"})
                continue
            levels = {"pressure": [f"{p} mb" for p in package["pressure_hpa"]],
                      "native": [f"{p} hybrid level" for p in package["native_levels"]]}
            try:
                report, points = process_product(
                    root, model, product, spec, cycle, lead, bounds, stations,
                    {name: registry[name] for name in names}, levels, remaining, inventory_only,
                )
                output_bytes += report.get("grid_bytes", 0)
                extrema.extend(report.pop("extrema", []))
                rows.extend(points)
            except BudgetExceeded as exc:
                report = {**context, "status": "failed", "missing": names, "error": str(exc)}
                interrupted = True
            except (ValueError, requests.RequestException, OSError, ec.CodesInternalError) as exc:
                report = {**context, "status": "failed", "missing": names, "error": str(exc)}
            reports.append(report)
            print(f"{model} {cycle:%Y%m%d/%HZ} f{lead:03d} {product}: {report['status']}", flush=True)
            if interrupted or output_bytes > MAX_OUTPUT:
                interrupted = True
                break
        if interrupted:
            break
    if rows:
        table = pd.DataFrame(rows)
        point_keys = ["model", "initialization", "lead_hour", "station", "sample_lat", "sample_lon"]
        terrain = table[table.parameter.eq("terrain")].set_index(point_keys).value
        land = table[table.parameter.eq("land_mask")].set_index(point_keys).value
        assert terrain.index.is_unique and land.index.is_unique
        target_index = pd.MultiIndex.from_frame(table[point_keys])
        table["model_terrain_m"] = terrain.reindex(target_index).to_numpy()
        table["sample_land_mask"] = land.reindex(target_index).to_numpy()
        table.to_csv(root / "points.csv", index=False)
        table.to_parquet(root / "points.parquet", index=False)
        comparison = compare_points(table, "temperature_2m").dropna(axis=1, how="all")
        comparison.to_csv(root / "temperature_comparison.csv", index=False)
    if extrema:
        pd.DataFrame(extrema).to_parquet(root / "extrema.parquet", index=False)
    core = [entry for entry in reports if entry["product"] in {"grid", "surface"}]
    has_grids = any(entry.get("grid_file") for entry in core)
    if inventory_only:
        status = "inventory"
    elif not has_grids or not rows:
        status = "failed"
    elif interrupted or any(entry["status"] != "complete" and not entry.get("expected_limitation")
                            for entry in reports):
        status = "partial"
    else:
        status = "complete"
    manifest = {
        "schema_version": 1, "processing_version": __version__, "event": event,
        "created_at": datetime.now(UTC).isoformat(), "status": status,
        "bounds_west_south_east_north": bounds, "package": package,
        "selected_bytes": (sum(entry.get("selected_bytes", 0) for entry in reports)
                           if inventory_only else budget - remaining[0]),
        "interrupted": interrupted, "point_rows": len(rows),
        "planned_samples": len(plan), "products": reports, "parameter_limitations": limitations,
    }
    return manifest
