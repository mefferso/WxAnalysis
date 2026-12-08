"""Build atomic per-product regional grids and point tables with provenance."""

from collections import Counter
from datetime import UTC, datetime, timedelta
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
import json
import re
import traceback

import eccodes as ec
import numpy as np
import pandas as pd
import requests
import xarray as xr

from . import __version__
from .analysis import compare_points
from .completeness import finalize
from .environment import processing_environment
from .precip_qc import ALL_ACCUMULATIONS, grid_integrity, packing_uncertainty
from .precipitation import ACCUMULATIONS, WATER_UNITS, point_integrity
from .provenance import physical_grid_id
from .isobaric import audit_pressure
from .winter import quarantined_wbz
from .refs import FIELDS as ENSEMBLE_FIELDS, ensemble_metadata
from .grib import HOURLY_MAXIMA, SNOW_ACCUMULATIONS, Grid, fields, get, identity
from .source import download, index, inventory_digest, object_revision, product_url, ranges, select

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


# NCEP local parameter tables supply units where ecCodes lacks a mapping.
NATIVE_LOCAL_UNITS = {
    "effective_srh_native": "m**2 s**-2",
    "effective_bulk_shear_u_native": "kt",
    "effective_bulk_shear_v_native": "kt",
    "effective_right_motion_u_native": "kt",
    "effective_right_motion_v_native": "kt",
    "critical_angle_native": "degree",
    "dcape_native_0_400hpa": "J kg**-1",
}
NATIVE_EFFECTIVE_VECTORS = {
    "effective_bulk_shear_u_native", "effective_bulk_shear_v_native",
    "effective_right_motion_u_native", "effective_right_motion_v_native",
}


def product_selections(spec, parameters, levels):
    """Use the same field and vertical-level rules for discovery and decode."""
    levels = dict(levels)
    selections = {}
    for name, (mnemonic, coordinate, codes) in parameters.items():
        if coordinate == "pressure" and name in spec.get("pressure_availability", {}):
            coordinate = name
            supported = spec["pressure_availability"][name]
            levels[name] = [f"{level} mb" for level in supported if f"{level} mb" in levels["pressure"]]
        selections[name] = (mnemonic, coordinate, codes)
    return selections, levels


def package_levels(package):
    return {"pressure": [f"{p} mb" for p in package["pressure_hpa"]],
            "native": [f"{p} hybrid level" for p in package["native_levels"]]}


def process_product(root, model, product, spec, cycle, lead, bounds, stations,
                    parameters, levels, remaining, inventory_only):
    started = perf_counter()
    url = product_url(spec, product, cycle, lead)
    valid = cycle + timedelta(hours=lead)
    context = {
        "model": model, "product": product, "initialization": cycle.isoformat(),
        "lead_hour": lead, "valid_time": valid.isoformat(), "source": url,
        "resolution_km": spec["resolution_km"],
    }
    report = {**context, "requested": sorted(parameters), "available": [], "missing": [],
              "selected_bytes": 0, "status": "missing"}
    records = index(url, revalidate=True)
    report["inventory_revalidated"] = True
    if records:
        report["inventory_sha256"] = inventory_digest(records)
    timing = {"inventory": perf_counter() - started}
    report["timing_seconds"] = timing
    started = perf_counter()
    selections, levels = product_selections(spec, parameters, levels)
    selected = select(records, selections, levels, cycle, lead)
    if not selected:
        timing["range_plan"] = perf_counter() - started
        report["missing"] = sorted(parameters)
        report["error"] = "No requested indexed fields" if records else "Index absent or inaccessible"
        return report, []
    needs_size = records[-1].offset in {item.offset for item in selected}
    revision = object_revision(url) if not inventory_only or needs_size else None
    if revision:
        report["grib_object"] = {"size_bytes": revision.size, "etag": revision.etag, "version": revision.version,
                                 "identity": revision.status if not inventory_only else "inventory_only_probe"}
    tasks = ranges(records, selected, revision.size if revision else 0)
    report["selected_bytes"] = sum(stop - start for start, stop, _ in tasks)
    report["inventory_fields"] = len(selected)
    timing["range_plan"] = perf_counter() - started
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
    accumulation_fields = []
    ensemble_fields = []
    quarantined_fields = []
    timing.update(range_wait=0.0, decode_and_sample=0.0, netcdf=0.0)
    transfers = {}
    report["grib_range_transfer"] = transfers
    with TemporaryDirectory(prefix="ranges-", dir=root) as folder:
        started = perf_counter()
        for (_, _, messages), path in download(tasks, url, folder, revision, metrics=transfers):
            timing["range_wait"] += perf_counter() - started
            started = perf_counter()
            for record, handle in fields(path, messages):
                if record not in selected:
                    continue
                name = selected[record]
                try:
                    kind, level, start = identity(handle, record, parameters[name][2], cycle, lead)
                    true_name = f"{name}_{start:03d}_{lead:03d}" if name in (ACCUMULATIONS | SNOW_ACCUMULATIONS) else name
                    key = (true_name, kind, level)
                    if key in seen_fields:
                        if name not in ALL_ACCUMULATIONS:
                            raise ValueError(f"Duplicate GRIB field and interval {key}")
                        true_name += f"_offset_{record.offset}"
                        if true_name in grid_fields:
                            raise ValueError(f"Duplicate GRIB location and interval {key}")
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
                    ensemble = {}
                    if name in ENSEMBLE_FIELDS:
                        units, ensemble = ensemble_metadata(handle, name, values, source=url, record=record)
                        if "probability_normalized_endpoint" in ensemble:
                            values = np.where(np.isfinite(values), ensemble["probability_normalized_endpoint"], np.nan)
                    if name == "pbl_height" and units == "unknown" and model == "rap":
                        units = "m"  # NCEP local HPBL code 0.3.196.
                    if (name in HOURLY_MAXIMA or name == "uh_2_5km_instant") and units == "unknown":
                        units = "m**2 s**-2"  # NCEP UH codes 0.7.15 and 0.7.199.
                    if name == "reflectivity" and units == "unknown":
                        units = "dBZ"  # Explicitly validated GRIB parameter codes.
                    if name in SNOW_ACCUMULATIONS:
                        if units not in {"m", "unknown"} or np.nanmin(values) < 0:
                            raise ValueError("Expected nonnegative accumulated snowfall depth in meters")
                        units = "m"  # NCEP ASNOW (0.1.29), total snowfall depth.
                    if name.startswith("precip_type_"):
                        if not np.isin(values[np.isfinite(values)], [0, 1]).all():
                            raise ValueError("Expected native categorical precipitation flags 0 or 1")
                        units = "(Code table 4.222)"

                    if name in ACCUMULATIONS and units not in WATER_UNITS:
                        raise ValueError(f"Invalid accumulation units {units}")
                    if units == "unknown":
                        units = NATIVE_LOCAL_UNITS.get(name, units)
                    if units == "unknown":
                        raise ValueError("Unknown units for configured parameter")
                    if name == "reflectivity" and units == "dB":
                        units = "dBZ"
                    wind = ""
                    if name in ({"u", "v", "u_10m", "v_10m", "native_u", "native_v"} | NATIVE_EFFECTIVE_VECTORS):
                        wind = {0: "earth_relative", 1: "grid_relative"}.get(
                            get(handle, "uvRelativeToGrid"), "unknown"
                        )
                        if wind == "unknown":
                            raise ValueError("Wind component orientation is unknown")
                    accumulation = {}
                    if name in ALL_ACCUMULATIONS:
                        encoding_keys = ("binaryScaleFactor", "decimalScaleFactor", "bitsPerValue",
                                         "productDefinitionTemplateNumber", "typeOfStatisticalProcessing",
                                         "typeOfTimeIncrement", "indicatorOfUnitForTimeRange", "lengthOfTimeRange",
                                         "numberOfTimeRange", "typeOfGeneratingProcess", "generatingProcessIdentifier",
                                         "packingType", "typeOfCompressionUsed", "indicatorOfUnitOfTimeRange")
                        accumulation = {f"grib_{key}": get(handle, key) for key in encoding_keys
                                        if get(handle, key) is not None}
                        if accumulation.get("grib_typeOfStatisticalProcessing") != 1:
                            raise ValueError("Expected statistical processing type 1 (accumulation)")
                        packing = packing_uncertainty(*(accumulation[f"grib_{key}"] for key in encoding_keys[:3]),
                                                      packing_type=accumulation["grib_packingType"],
                                                      compression=accumulation.get("grib_typeOfCompressionUsed"))
                        accumulation.update(precipitation_component="parameterized_convection"
                                            if name == "convective_qpf" else "total",
                                            packing_error_mm=packing, grib_offset=record.offset,
                                            grib_grid_id=current_signature, accumulation_source=spec[product])
                        accumulation_fields.append({**accumulation, **ensemble, "source": url,
                                                    "parameter": name, "variable": true_name, "units": units,
                                                    "interval_start_hour": start, "interval_end_hour": lead,
                                                    "interval_start": (cycle + timedelta(hours=start)).isoformat(),
                                                    "interval_end": valid.isoformat()})
                    metadata = {
                        "parameter": name, "units": units, "vertical_type": kind,
                        "native_grid_id": current_signature, **ensemble, **accumulation,
                        "grib_mnemonic": record.mnemonic, "grib_level": record.level,
                        "step_type": get(handle, "stepType"),
                        **({"soil_depth_m": level} if kind == "depthBelowLandLayer" else {}),
                        **({"height_reference": "geopotential height above mean sea level"}
                           if name in {"cloud_base_height", "freezing_level_native",
                                       "highest_freezing_level_native", "wet_bulb_zero_height_native"} else {}),
                        "vertical_level": level, "interval_start_hour": start,
                        **({"parcel_definition": "NOAA model-defined surface product"}
                           if name in {"surface_cape", "surface_cin"} else {}),
                        **({"parcel_definition": "NOAA native layer CAPE; model-defined parcel"}
                           if name == "cape_0_3km" else {}),
                        "interval_start": (cycle + timedelta(hours=start)).isoformat(),
                        "interval_end": valid.isoformat(), "wind_orientation": wind,
                        "derived": 0, "qc": "pass",
                        "grib_parameter": ".".join(str(get(handle, k)) for k in
                                                   ("discipline", "parameterCategory", "parameterNumber")),
                    }
                    quarantine = quarantined_wbz(model, name)
                    if quarantine:
                        metadata["qc"] = "quarantined_native_wbz"
                        quarantined_fields.append({"parameter": name, "source": url, "offset": record.offset,
                                                   "raw_finite_cells": int(np.isfinite(values).sum()),
                                                   "usable_cells": 0, "reason": "native RAP WBZ contradicts collocated profiles"})
                    points = [{**context, **metadata, **station,
                               "value": float(values[row, col]),
                               **({"sample_grid_index": (row, col)} if kind == "isobaricInhPa" else {}),
                               "qc": metadata["qc"] if np.isfinite(values[row, col]) else "masked",
                               **({"raw_value": float(values[row, col]), "value": np.nan} if quarantine else {})}
                              for (row, col), station in station_points]
                    table.extend(points)
                    if ensemble:
                        ensemble_fields.append({**metadata, "source": url, "variable": true_name})
                    if kind != "hybrid":
                        grid_fields.setdefault(true_name, []).append((level, values, metadata))
                    if kind != "hybrid" and not quarantine:
                        row, col = np.unravel_index(np.nanargmax(values), values.shape)
                        extrema.append({**context, **metadata, "variable": true_name, "minimum": float(np.nanmin(values)),
                                        "maximum": float(values[row, col]),
                                        "max_lat": float(grid.latitude[row, col]),
                                        "max_lon": float(grid.longitude[row, col])})
                    seen_fields.add(key)
                    if not quarantine:
                        collected.setdefault(name, set()).add(record.level)
                except (ValueError, ec.CodesInternalError) as exc:
                    errors.append(f"{name} / {record.level}: {exc}")
            path.unlink()
            timing["decode_and_sample"] += perf_counter() - started
            started = perf_counter()
        timing["range_wait"] += perf_counter() - started
    for name, (_, level_type, _) in selections.items():
        expected = levels[level_type] if level_type in levels else [level_type]
        for pattern in expected:
            if not any(re.fullmatch(pattern, actual) for actual in collected.get(name, [])):
                report["missing"].append({"parameter": name, "level": pattern})
    report["available"] = {name: sorted(found) for name, found in collected.items()}
    if quarantined_fields:
        report["quarantined_fields"] = quarantined_fields
    report["errors"] = errors
    degraded = [row["parameter"] for row in ensemble_fields
                if row.get("ensemble_membership_status") == "fewer_than_scheduled"]
    if degraded:
        report["reduced_below_scheduled_membership"] = degraded
    report["status"] = "partial" if report["missing"] or errors or degraded else "complete"
    report["retrieved_at"] = datetime.now(UTC).isoformat()
    for row in table:
        row.update(retrieved_at=report["retrieved_at"], processing_version=__version__)
    if grid_fields:
        started = perf_counter()
        ds = grid.dataset()
        fingerprint = physical_grid_id(ds) if "grid_mapping_name" in ds.crs.attrs else None
        if fingerprint:
            ds.attrs["physical_grid_id"] = fingerprint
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
        for name, entries in grid_fields.items():
            variable_attrs = dict(entries[0][2], grid_mapping="crs", **context)
            if fingerprint:
                variable_attrs["physical_grid_id"] = fingerprint
            if variable_attrs["vertical_type"] == "isobaricInhPa":
                entries.sort(key=lambda item: item[0], reverse=True)
                variable_attrs.pop("vertical_level")
                variable_attrs.pop("grib_level")
                arr = xr.DataArray(np.stack([entry[1] for entry in entries]), dims=("pressure", "y", "x"),
                                   coords={"pressure": [entry[0] for entry in entries]}, attrs=variable_attrs)
                ds[name] = arr
            else:
                ds[name] = (("y", "x"), entries[0][1], variable_attrs)
        if pressures:
            ds.pressure.attrs.update(units="hPa", positive="down", standard_name="air_pressure")
        stamp = cycle.strftime("%Y%m%dT%HZ")
        suffix = "" if product == "grid" else f"-{product}"
        path = root / "grids" / f"{model}-{stamp}-f{lead:03d}{suffix}.nc"
        temporary = path.with_suffix(".tmp")
        encoding = {name: {"zlib": True, "complevel": 4, "shuffle": True} for name in grid_fields}
        ds.to_netcdf(temporary, engine="h5netcdf", encoding=encoding)
        temporary.replace(path)
        report["grid_file"] = path.relative_to(root).as_posix()
        report["grid_bytes"] = path.stat().st_size
        timing["netcdf"] = perf_counter() - started
    if ensemble_fields and report.get("grid_file"):
        report["ensemble_fields"] = ensemble_fields
    if accumulation_fields and report.get("grid_file"):
        report["accumulation_fields"] = accumulation_fields
    report["extrema"] = extrema
    return report, table


def routes(spec, package, registry, lead):
    """Route native GRIB fields and identify known per-product exclusions."""
    routed = {"grid": [], "surface": [], "native": []}
    omitted = {}
    for name in package["parameters"]:
        if name in ENSEMBLE_FIELDS:
            field = ENSEMBLE_FIELDS[name]
            if field.accumulation_hours and (lead < field.accumulation_hours or (field.accumulation_hours > 1 and lead % 3)):
                omitted[name] = "no published REFS accumulation at this lead and window"
            else:
                routed.setdefault(field.product, []).append(name)
        elif name in spec.get("pressure_availability", {}) and not set(package["pressure_hpa"]).intersection(
            spec["pressure_availability"][name]
        ):
            omitted[name] = "no requested levels present in configured model product"
        elif name in spec.get("unavailable_parameters", []):
            omitted[name] = "field absent from configured model product"
        elif lead == 0 and name in HOURLY_MAXIMA:
            omitted[name] = "no analysis-hour maximum"
        elif lead == 0 and name in (ACCUMULATIONS | SNOW_ACCUMULATIONS):
            omitted[name] = "no analysis-hour accumulation"
        elif spec.get("soil_in_native") and name.startswith(("soil_moisture_", "soil_temperature_")):
            routed["native"].append(name)
        elif name == "land_mask" and spec.get("land_mask_in_native"):
            routed["native"].append(name)
        elif "surface" in spec and registry[name][1] != "pressure":
            routed["surface"].append(name)
        else:
            routed["grid"].append(name)
    if (package["pressure_hpa"] and "surface_pressure" in registry
            and any(registry[name][1] == "pressure" for name in routed["grid"])):
        source = routed["surface" if "surface" in spec else "grid"]
        if "surface_pressure" not in source:
            source.append("surface_pressure")
    if package["native_levels"]:
        routed["native"].extend(
            package.get("native_parameters", [name for name in registry if name.startswith("native_")])
        )
    return {product: names for product, names in routed.items() if names}, omitted


def excluded_pressure_levels(spec, package):
    return {name: sorted(set(package["pressure_hpa"]) - set(supported))
            for name, supported in spec.get("pressure_availability", {}).items()
            if name in package["parameters"] and set(package["pressure_hpa"]) - set(supported)}


def run(root, plan, bounds, stations, package, registry, budget, inventory_only, event, *, coverage=None, context=None):
    """Run an immutable forecast plan and write a manifest even if processing fails."""
    root.mkdir(parents=True, exist_ok=False)
    reports, rows, extrema, limitations = [], [], [], []
    manifest_context = {**(context or {}), "event": event, "processing_version": __version__,
                        "schema_version": 1, "created_at": datetime.now(UTC).isoformat(),
                        "package": package, "bounds_west_south_east_north": bounds,
                        "planned_samples": 0, "products": reports, "parameter_limitations": limitations}
    try:
        plan = list(plan)
        manifest_context["planned_samples"] = len(plan)
        manifest_context["processing_environment"] = processing_environment(plan, bounds, stations, package, registry)
        (root / "grids").mkdir()
        manifest = _run(root, plan, bounds, stations, package, registry, budget, inventory_only, event,
                        reports, rows, extrema, limitations)
        manifest = finalize({**manifest_context, **manifest}, plan, inventory_only=inventory_only, **(coverage or {}))
        dump(root / "manifest.json", manifest)
        return manifest
    except Exception as exc:
        error = {"type": type(exc).__name__, "message": str(exc), "traceback": traceback.format_exc()}
        salvage = {}
        if rows and not (root / "points.parquet").exists():
            try:
                path = root / "salvaged_rows.parquet"
                pd.DataFrame(rows).to_parquet(path, index=False)
                salvage["unvalidated_point_rows"] = path.name
            except Exception as salvage_error:
                error["point_salvage_error"] = str(salvage_error)
        manifest = {**manifest_context, "status": "failed", "point_rows": len(rows),
                    "selected_bytes": sum(row.get("selected_bytes", 0) for row in reports),
                    "interrupted": True, "failure": error, "salvage": salvage}
        dump(root / "manifest.json", manifest)
        raise


def _run(root, plan, bounds, stations, package, registry, budget, inventory_only, event,
         reports, rows, extrema, limitations):
    started = perf_counter()
    remaining = [budget]
    w, s, e, n = bounds
    stations = {name: station for name, station in stations.items()
                if s <= station[0] <= n and w <= station[1] <= e}
    if not stations:
        # Native columns are point-only. Static fields routed there still apply.
        package = {**package, "native_levels": []}
    output_bytes = 0
    interrupted = False
    for model, spec, cycle, lead in plan:
        routed, omitted = routes(spec, package, registry, lead)
        for name, reason in omitted.items():
            limitations.append({"model": model, "initialization": cycle.isoformat(), "lead_hour": lead,
                                "parameter": name, "reason": reason})
        for product, names in routed.items():
            for name in names:
                if name in spec.get("pressure_availability", {}):
                    excluded = sorted(set(package["pressure_hpa"]) - set(spec["pressure_availability"][name]))
                    if excluded:
                        limitations.append({"model": model, "initialization": cycle.isoformat(), "lead_hour": lead,
                                            "parameter": name, "levels_hpa": excluded,
                                            "reason": "levels absent from configured model product"})
            context = {"model": model, "product": product, "initialization": cycle.isoformat(),
                       "lead_hour": lead, "valid_time": (cycle + timedelta(hours=lead)).isoformat()}
            if product == "native" and product not in spec:
                reports.append({**context, "status": "unavailable", "expected_limitation": True, "missing": names,
                                "error": "No native-level GRIB product configured for this model"})
                continue
            levels = package_levels(package)
            product_started = perf_counter()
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
            phases = report.setdefault("timing_seconds", {})
            phases["total"] = perf_counter() - product_started
            report["timing_seconds"] = {phase: round(seconds, 6) for phase, seconds in phases.items()}
            reports.append(report)
            print(f"{model} {cycle:%Y%m%d/%HZ} f{lead:03d} {product}: {report['status']}", flush=True)
            if interrupted or output_bytes > MAX_OUTPUT:
                interrupted = True
                break
        if interrupted:
            break
    screening_started = perf_counter()
    audit_pressure(root, reports, rows, extrema)
    precip_started = perf_counter()
    grid_integrity(root, reports)
    totals = Counter()
    audited_fields = {}
    for report in reports:
        if report.get("grid_file"):
            report["grid_bytes"] = (root / report["grid_file"]).stat().st_size
        for field in report.get("accumulation_fields", ()):
            totals.update(field["integrity_cells"])
            audited_fields[report["source"], field["variable"]] = field
    for row in extrema:
        field = audited_fields.get((row["source"], row["variable"]))
        if field:
            row.update({f"raw_{key}": row[key] for key in field["usable_extrema"]})
            row.update(field["usable_extrema"], precipitation_qc_counts=json.dumps(field["integrity_cells"]))
    grid_integrity_seconds = perf_counter() - precip_started
    tables_started = perf_counter()
    point_integrity_seconds = 0.0
    if rows:
        table = pd.DataFrame(rows)
        point_keys = ["model", "initialization", "lead_hour", "station", "sample_lat", "sample_lon"]
        terrain = table[table.parameter.eq("terrain")].set_index(point_keys).value
        land_keys = [*point_keys, "native_grid_id"]
        land = table[table.parameter.eq("land_mask")].set_index(land_keys).value
        assert terrain.index.is_unique and land.index.is_unique
        target_index = pd.MultiIndex.from_frame(table[point_keys])
        table["model_terrain_m"] = terrain.reindex(target_index).to_numpy()
        table["sample_land_mask"] = land.reindex(pd.MultiIndex.from_frame(table[land_keys])).to_numpy()
        table["sample_land_mask_grid_id"] = table.native_grid_id.where(table.sample_land_mask.notna())
        point_started = perf_counter()
        if table.parameter.isin(ALL_ACCUMULATIONS).any():
            table, audit = point_integrity(table, detail=True)
            dump(root / "precipitation_integrity.json", audit)
        point_integrity_seconds = perf_counter() - point_started
        table.to_csv(root / "points.csv", index=False)
        table.to_parquet(root / "points.parquet", index=False)
        comparison = compare_points(table, "temperature_2m").dropna(axis=1, how="all")
        comparison.to_csv(root / "temperature_comparison.csv", index=False)
    if extrema:
        pd.DataFrame(extrema).to_parquet(root / "extrema.parquet", index=False)
    has_grids = any(entry.get("grid_file") for entry in reports)
    if inventory_only:
        status = "inventory"
    elif not has_grids and not rows:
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
        "precipitation_integrity": {"grid_cell_flags": dict(sorted(totals.items())),
                                    "point_paths": "precipitation_integrity.json"
                                    if (root / "precipitation_integrity.json").exists() else None},
        "timing_seconds": {"pressure_screening": round(precip_started - screening_started, 6),
                           "precipitation_grid_integrity": round(grid_integrity_seconds, 6),
                           "precipitation_point_integrity": round(point_integrity_seconds, 6),
                           "ingestion_total": round(perf_counter() - started, 6),
                           "point_and_extrema_tables": round(perf_counter() - tables_started, 6)},
    }
    return manifest
