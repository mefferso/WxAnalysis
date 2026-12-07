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
                        raise ValueError("Unknown units for configured parameter")
                    if name == "reflectivity" and units == "dB":
                        units = "dBZ"
                    wind = ""
                    if name in {"u", "v", "u_10m", "v_10m", "native_u", "native_v"}:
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
                    points = [{**context, **metadata, **station,
                               "value": float(values[row, col]),
                               **({"sample_grid_index": (row, col)} if kind == "isobaricInhPa" else {}),
                               "qc": "pass" if np.isfinite(values[row, col]) else "masked"}
                              for (row, col), station in station_points]
                    table.extend(points)
                    if ensemble:
                        ensemble_fields.append({**metadata, "source": url, "variable": true_name})
                    if kind != "hybrid":
                        grid_fields.setdefault(true_name, []).append((level, values, metadata))
                        row, col = np.unravel_index(np.nanargmax(values), values.shape)
                        extrema.append({**context, **metadata, "variable": true_name, "minimum": float(np.nanmin(values)),
                                        "maximum": float(values[row, col]),
                                        "max_lat": float(grid.latitude[row, col]),
                                        "max_lon": float(grid.longitude[row, col])})
                    seen_fields.add(key)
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
    report["errors"] = errors
    report["status"] = "partial" if report["missing"] or errors else "complete"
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
            if finge