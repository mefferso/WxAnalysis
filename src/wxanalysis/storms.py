"""Conservative native-grid echo associations and matched quiet-environment sampling."""

from dataclasses import asdict, dataclass
from datetime import UTC, datetime, timedelta
from hashlib import sha256
import json
import math

import numpy as np
from pyproj import Transformer
from scipy import ndimage
from scipy.spatial import cKDTree

from .diagnostics import NativeDiagnostics
from .isobaric import IsobaricMask
from .precip_qc import WATER_UNITS, usable_grid
from .provenance import physical_grid_id


@dataclass(frozen=True)
class StormConfig:
    threshold_dbz: float = 35
    minimum_area_km2: float = 100
    maximum_speed_ms: float = 30
    cadence_hours: float = 1
    maximum_gap_hours: float = 1
    quiet_echo_floor_dbz: float = 20

    def __post_init__(self):
        if not math.isfinite(self.quiet_echo_floor_dbz) or not math.isfinite(self.threshold_dbz) or any(
            not math.isfinite(value) or value <= 0 for value in (
                self.minimum_area_km2, self.maximum_speed_ms, self.cadence_hours, self.maximum_gap_hours
            )
        ):
            raise ValueError("Storm thresholds and time limits must be finite with positive area and spacing")


def stamp(ds):
    """Use the data coordinate and ensure its provenance agrees."""
    valid = datetime.fromisoformat(str(ds.time.values.astype("datetime64[s]"))).replace(tzinfo=UTC)
    if datetime.fromisoformat(ds.attrs["valid_time"]) != valid:
        raise ValueError("Storm dataset valid time and coordinate differ")
    return valid


def _bbox(ds, bounds):
    w, s, e, n = bounds
    return ((ds.longitude.values >= w) & (ds.longitude.values <= e) &
            (ds.latitude.values >= s) & (ds.latitude.values <= n))


def _geometry(ds):
    geometry, _ = NativeDiagnostics(ds).geometry
    dx, dy = (abs(geometry[k].to("m").magnitude) for k in ("dx", "dy"))
    xscale, yscale = (geometry[k].magnitude for k in ("parallel_scale", "meridional_scale"))
    # A lower bound on true spacing makes ambiguous links and edge flags conservative.
    spacing = (dy / np.nanmax(yscale), dx / np.nanmax(xscale))
    return dx * dy / (xscale * yscale) / 1e6, spacing


def _neighbors(valid, spacing):
    return ndimage.distance_transform_edt(np.pad(valid, 1), sampling=spacing)[1:-1, 1:-1]


def track_echoes(datasets, config=StormConfig(), *, corridor=None):
    """Return candidate links and events; a distance match does not establish identity."""
    ordered = sorted(datasets, key=stamp)
    if not ordered:
        return []
    first = ordered[0]
    first_grid = physical_grid_id(first)
    lineage = tuple(first.attrs[key] for key in ("model", "product", "initialization"))
    settings = {name: float(value) for name, value in asdict(config).items()}
    corridor = None if corridor is None else tuple(map(float, corridor))
    lineage_id = sha256(json.dumps(
        [*lineage, first_grid, settings, corridor], sort_keys=True, separators=(",", ":")
    ).encode()).hexdigest()
    area, spacing = _geometry(first)
    region = np.ones(area.shape, bool) if corridor is None else _bbox(first, corridor)
    tracks, previous, penultimate = [], None, None
    for ds in ordered:
        if (physical_grid_id(ds) != first_grid or
                tuple(ds.attrs[k] for k in ("model", "product", "initialization")) != lineage):
            raise ValueError("Storm frames must use the same source model, product, cycle and native grid")
        time = stamp(ds)
        if ds.reflectivity.dims != ("y", "x") or ds.reflectivity.attrs.get("units") != "dBZ":
            raise ValueError("Expected native 2-D reflectivity in dBZ")
        reflectivity = ds.reflectivity.values
        valid = np.isfinite(reflectivity)
        raw_labels, _ = ndimage.label(valid & (reflectivity >= config.threshold_dbz), np.ones((3, 3)))
        totals = np.bincount(raw_labels.ravel(), weights=area.ravel())
        ids = np.flatnonzero(totals[1:] >= config.minimum_area_km2) + 1
        qualifying = np.isin(raw_labels, ids)
        sub_area = (raw_labels > 0) & ~qualifying
        sub_area_distance = ndimage.distance_transform_edt(~sub_area, sampling=spacing) if sub_area.any() else None
        labels = np.where(qualifying, raw_labels, 0)
        edge_distance = _neighbors(valid, spacing)
        delta = (time - previous["time"]).total_seconds() / 3600 if previous else None
        if delta is not None and delta <= 0:
            raise ValueError("Duplicate storm valid times")
        adjacent = delta is not None and delta <= min(config.maximum_gap_hours, config.cadence_hours)
        radius = config.maximum_speed_ms * config.cadence_hours * 3600
        motion = config.maximum_speed_ms * delta * 3600 if adjacent else None
        current = {}
        latitude, longitude = ds.latitude.values, ds.longitude.values
        for i in ids:
            cells = labels == i
            weights = area[cells]
            current[i] = {"id": f"{lineage_id}/{time.isoformat()}/{i}", "valid_time": time.isoformat(),
                          "lineage_id": lineage_id, "physical_grid_id": first_grid,
                          "track_config": settings.copy(), "corridor_bounds": corridor,
                          "model": lineage[0], "product": lineage[1], "initialization": lineage[2],
                          "grid_resolution_km": float(ds.attrs["resolution_km"]) if "resolution_km" in ds.attrs else None,
                          "threshold_dbz": config.threshold_dbz, "area_km2": float(totals[i]),
                          "corridor_area_km2": float(area[cells & region].sum()),
                          "centroid_lat": float(np.average(latitude[cells], weights=weights)),
                          "centroid_lon": float(np.average(longitude[cells], weights=weights)),
                          "near_boundary": bool(np.min(edge_distance[cells]) <= radius),
                          "parents": [], "children": []}
        if adjacent:
            current_ids = list(current)
            for j, parent in previous["objects"].items():
                footprint = previous["labels"] == j
                distances = ndimage.distance_transform_edt(~footprint, sampling=spacing)
                nearest = ndimage.minimum(distances, labels, current_ids) if current_ids else []
                for i, distance in zip(current_ids, nearest, strict=True):
                    if distance > motion:
                        continue
                    overlap = float(area[footprint & (labels == i)].sum())
                    child = current[i]
                    child["parents"].append({"id": parent["id"], "distance_m": float(distance),
                                             "overlap_km2": overlap})
                    parent["children"].append(child["id"])
                if not parent["children"] and np.min(edge_distance[footprint]) > motion and not parent["near_boundary"]:
                    labels_in_range = np.unique(raw_labels[sub_area & (distances <= motion)])
                    if labels_in_range.size:
                        evidence = []
                        for label in labels_in_range:
                            cells = raw_labels == label
                            evidence.append({"native_label": int(label), "area_km2": float(totals[label]),
                                             "distance_m": float(np.min(distances[cells])),
                                             "overlap_km2": float(area[footprint & cells].sum()),
                                             "max_dbz": float(np.max(reflectivity[cells]))})
                        parent["sub_area_successors"] = evidence
                        parent["end_association_uncertain"] = True
            for j, parent in previous["objects"].items():
                if not parent["children"]:
                    # Unknown coverage within the plausible displacement envelope prevents a dissipation inference.
                    observable = np.min(edge_distance[previous["labels"] == j]) > motion
                    if not observable or parent["near_boundary"]:
                        parent["end_event"] = "boundary_exit_or_coverage_loss_candidate"
                    elif parent.get("sub_area_successors"):
                        parent["end_event"] = "sub_area_successor_candidate"
                    else:
                        parent["end_event"] = "dissipation_candidate"
                elif len(parent["children"]) > 1:
                    overlapping_children = sum(
                        any(link["id"] == parent["id"] and link["overlap_km2"] > 0 for link in child["parents"])
                        for child in current.values()
                    )
                    parent["end_event"] = ("split_candidate" if overlapping_children > 1
                                           else "ambiguous_association")
                else:
                    parent["end_event"] = "linked"
        elif previous:
            for parent in previous["objects"].values():
                parent["end_event"] = "coverage_gap"
        for i, child in current.items():
            parents = [p for p in (previous["objects"].values() if adjacent else [])
                       if any(link["id"] == p["id"] for link in child["parents"])]
            cells = labels == i
            if not adjacent:
                event = "initial_frame" if previous is None else "coverage_gap"
            elif not parents:
                child["previous_footprint_max_dbz"] = float(np.nanmax(previous["reflectivity"][cells])) if (
                    np.isfinite(previous["reflectivity"][cells]).any()) else None
                observable = np.min(previous["edge"][cells]) > motion
                if child["near_boundary"] or not observable:
                    event = "boundary_entry_or_coverage_gain_candidate"
                elif previous["sub_area_distance"] is not None and (
                    np.min(previous["sub_area_distance"][cells]) <= motion
                ):
                    event = "sub_area_precursor_candidate"
                elif (penultimate is not None
                      and previous["time"] - penultimate["time"] == time - previous["time"]
                      and np.all(previous["quiet"][cells])
                      and np.any((penultimate["labels"] > 0) & cells)):
                    event = "redevelopment_candidate"
                elif np.all(previous["quiet"][cells]):
                    event = "local_initiation_candidate"
                elif (child["previous_footprint_max_dbz"] is not None
                      and child["previous_footprint_max_dbz"] < config.threshold_dbz):
                    event = "sub_threshold_growth_candidate"
                else:
                    event = "unassociated_growth_candidate"
            elif len(parents) > 1:
                event = "merge_candidate" if sum(l["overlap_km2"] > 0 for l in child["parents"]) > 1 else "ambiguous_association"
            elif len(parents[0]["children"]) > 1:
                event = ("split_candidate" if parents[0]["end_event"] == "split_candidate"
                         and child["parents"][0]["overlap_km2"] > 0 else "ambiguous_association")
            else:
                event = "persistence_candidate"
            child["start_event"] = event
            child["corridor_entry_candidate"] = (
                child["corridor_area_km2"] > 0 and len(parents) == 1 and
                len(parents[0]["children"]) == 1 and parents[0]["corridor_area_km2"] == 0
            )
            child["association_uncertain"] = (
                not adjacent or len(parents) != 1 or len(parents[0]["children"]) != 1 or
                child["parents"][0]["overlap_km2"] == 0
            )
            child["end_event"] = "end_of_record"
            tracks.append(child)
        penultimate = previous
        previous = {"time": time, "labels": labels, "objects": current, "edge": edge_distance,
                    "sub_area_distance": sub_area_distance,
                    "reflectivity": reflectivity,
                    "quiet": valid & (reflectivity < min(config.threshold_dbz, config.quiet_echo_floor_dbz))}
    return tracks


def _hourly_qpf(ds, time):
    candidates = {}
    for name, field in ds.data_vars.items():
        a = field.attrs
        if (a.get("parameter") != "qpf" or a.get("units") not in WATER_UNITS
                or a.get("step_type", "accum") != "accum" or field.dims != ("y", "x")):
            continue
        try:
            start, end = (datetime.fromisoformat(a[k]) for k in ("interval_start", "interval_end"))
        except (KeyError, ValueError):
            continue
        if end == time and end - start == timedelta(hours=1):
            candidates[name] = field
    return candidates


def _vertical_identity(field):
    """Resolve a single physical surface without inferring it from a variable name."""
    attrs = field.attrs
    kind = attrs.get("vertical_type")
    declared_level = attrs.get("vertical_level")
    height_refs = {
        "heightAboveGround": "ground",
        "heightAboveSea": "mean_sea_level",
        "heightAboveSeaLevel": "mean_sea_level",
    }
    fixed_surfaces = {
        "surface": "ground_surface", "meanSea": "mean_sea_level",
        "atmosphere": "entire_atmosphere", "atmosphereSingleLayer": "entire_atmosphere",
        "entireAtmosphere": "entire_atmosphere",
    }
    if kind in fixed_surfaces:
        identity = {"coordinate": "surface", "reference": fixed_surfaces[kind], "level": None, "units": None}
    else:
        pressure = kind in {"isobaricInhPa", "isobaricInPa"}
        if not pressure and kind not in height_refs:
            raise ValueError(f"Unknown or unsupported physical vertical surface for {field.name}")
        coord_name = "pressure" if pressure else "height"
        expected_units = ("Pa" if kind == "isobaricInPa" else "hPa") if pressure else "m"
        coordinate = field.coords.get(coord_name)
        # A pressure coordinate can coexist with an unrelated field after Dataset.sel.
        # Its numeric value is meaningful only for a declared pressure field.
        scales = {"Pa": 0.01, "hPa": 1, "mb": 1} if pressure else {"m": 1, "km": 1000}
        units = attrs.get("vertical_units", expected_units)
        if declared_level is not None and units not in scales:
            raise ValueError(f"Unknown vertical units for {field.name}")
        level = float(declared_level) * scales[units] if declared_level is not None else None
        if coordinate is not None:
            coordinate_units = coordinate.attrs.get("units", expected_units)
            if coordinate.ndim != 0 or coordinate_units not in scales:
                raise ValueError(f"Expected one scalar physical vertical coordinate for {field.name}")
            observed_level = float(coordinate.item()) * scales[coordinate_units]
            if level is not None and not math.isclose(level, observed_level, rel_tol=0, abs_tol=1e-7):
                raise ValueError(f"Conflicting vertical levels for {field.name}")
            level = observed_level
        if level is None or not math.isfinite(level) or (pressure and level <= 0):
            raise ValueError(f"Missing physical vertical level for {field.name}")
        identity = {"coordinate": coord_name, "reference": "isobaric" if pressure else height_refs[kind],
                    "level": round(level, 7), "units": "hPa" if pressure else "m"}
    method = {key: attrs[key] for key in ("vertical_type", "vertical_interpolation", "vertical_method", "method")
              if key in attrs}
    return identity, method


def matched_quiet_environment(histories, environments, *, anchor, bounds, variables,
                              history_hours=2, buffer_km=20, sample_km=15, echo_dbz=20,
                              rain_mm=0.254, minimum_fraction=0.5, minimum_samples=10, surfaces=None):
    """Sample one equal-area lattice after intersecting every model's buffered quiet history."""
    if (not histories or set(histories) != set(environments) or history_hours < 1
            or not 0 <= minimum_fraction <= 1 or minimum_samples < 1
            or not all(math.isfinite(v) for v in (buffer_km, sample_km, echo_dbz, rain_mm))
            or buffer_km < 0 or sample_km <= 0 or rain_mm <= 0):
        raise ValueError("Invalid matched sample configuration")
    projection = Transformer.from_crs(4326, 6933, always_xy=True)
    inv = Transformer.from_crs(6933, 4326, always_xy=True)
    w, s, e, n = bounds
    if not (-180 <= w < e <= 180 and -85 <= s < n <= 85):
        raise ValueError("Invalid equal-area sample bounds")
    low_x, low_y = projection.transform(w, s)
    high_x, high_y = projection.transform(e, n)
    step = sample_km * 1000
    nx = math.ceil(max(0.0, (high_x - low_x) / step - 0.5))
    ny = math.ceil(max(0.0, (high_y - low_y) / step - 0.5))
    if nx * ny > 400_000:
        raise ValueError("Request a smaller matched domain or a coarser lattice")
    x, y = np.meshgrid(low_x + (np.arange(nx) + 0.5) * step,
                       low_y + (np.arange(ny) + 0.5) * step)
    targets = np.column_stack((x.ravel(), y.ravel()))
    required = [anchor - timedelta(hours=i) for i in range(history_hours - 1, -1, -1)]
    common = np.ones(len(targets), bool)
    per_model, values, metadata = {}, {}, {}
    verticals = {}
    for model, env in environments.items():
        verticals[model] = {name: _vertical_identity(env[name]) for name in variables}
    for name in variables:
        identities = [verticals[model][name][0] for model in verticals]
        if any(item != identities[0] for item in identities[1:]):
            raise ValueError(f"Incompatible physical vertical surfaces for {name}")
    for model, frames in histories.items():
        env = environments[model]
        lookup = {stamp(ds): ds for ds in frames}
        if len(lookup) != len(frames):
            raise ValueError("Duplicate quiet history times")
        if stamp(env) != anchor or env.attrs["model"] != model:
            raise ValueError("Environment model or valid time differs")
        if any(t not in lookup for t in required):
            return {"status": "missing_echo_history", "model": model, "common_area_km2": 0}
        first = lookup[required[0]]
        fingerprint = physical_grid_id(first)
        if fingerprint != physical_grid_id(env):
            raise ValueError("Environmental and history grids differ")
        _, spacing = _geometry(first)
        gx, gy = projection.transform(first.longitude.values, first.latitude.values)
        distance, ix = cKDTree(np.column_stack((gx.ravel(), gy.ravel()))).query(targets)
        # Reject points beyond a native cell half diagonal in the matching projection.
        max_distance = 0.5 * np.hypot(np.max(np.abs(np.diff(gx, axis=1))),
                                      np.max(np.abs(np.diff(gy, axis=0)))) * 1.10
        local = distance <= max_distance
        for time in required:
            ds = lookup[time]
            if (ds.attrs["model"] != model or ds.attrs["initialization"] != env.attrs["initialization"]
                    or physical_grid_id(ds) != fingerprint or ds.attrs["product"] != first.attrs["product"]):
                raise ValueError("Quiet history model, product, cycle or grid differs")
            if ds.reflectivity.attrs.get("units") != "dBZ":
                raise ValueError("Expected reflectivity in dBZ")
            candidates = _hourly_qpf(ds, time)
            if len(candidates) > 1:
                return {"status": "ambiguous_hourly_qpf", "model": model, "valid_time": time.isoformat(),
                        "fields": sorted(candidates), "common_area_km2": 0, "means": {}}
            if not candidates:
                return {"status": "missing_hourly_qpf", "model": model, "valid_time": time.isoformat(),
                        "common_area_km2": 0}
            rain = next(iter(candidates.values()))
            qpf = rain.where(usable_grid(rain)).values
            echoes = ds.reflectivity.values
            valid = np.isfinite(echoes) & np.isfinite(qpf) & (qpf >= 0)
            active = valid & ((echoes >= echo_dbz) | (qpf >= rain_mm))
            # Distance to actual activity and to missing/outside data must both exceed the buffer.
            quiet = valid & ~active & (_neighbors(valid, spacing) > buffer_km * 1000)
            if active.any():
                quiet &= ndimage.distance_transform_edt(~active, sampling=spacing) > buffer_km * 1000
            local &= quiet.ravel()[ix]
        selected = {}
        mask = None
        metadata[model] = {}
        for name in variables:
            field = env[name]
            if field.dims != ("y", "x"):
                raise ValueError("Environmental variables must be selected to a single horizontal level")
            identity, method = verticals[model][name]
            if identity["reference"] == "isobaric":
                if mask is None:
                    mask = IsobaricMask(env, (surfaces or {}).get(model))
                field = mask.apply(field.assign_coords(pressure=identity["level"]))
                method = {**method, "pressure_mask": field.attrs["pressure_mask"], **mask.lineage}
            sampled = field.values.ravel()[ix]
            metadata[model][name] = {"units": field.attrs.get("units"),
                                     "wind_orientation": field.attrs.get("wind_orientation"),
                                     "vertical_identity": identity, "vertical_provenance": method}
            selected[name] = sampled
            local &= np.isfinite(sampled)
        common &= local
        per_model[model] = int(local.sum())
        values[model] = selected
    count = int(common.sum())
    fraction = count / len(targets) if len(targets) else 0.0
    status = "matched" if count >= minimum_samples and fraction >= minimum_fraction else "insufficient_common_coverage"
    if any(len({metadata[model][name]["units"] for model in metadata}) != 1 for name in variables):
        raise ValueError("Environmental units must match")
    if any(x["wind_orientation"] in {"grid_relative", "unknown"} for m in metadata.values() for x in m.values()):
        raise ValueError("Rotate winds to earth-relative components before matched comparison")
    lon, lat = inv.transform(targets[common, 0], targets[common, 1])
    return {"status": status, "valid_time": anchor.isoformat(), "history_hours": history_hours,
            "common_samples": count, "total_samples": len(targets), "common_fraction": fraction,
            "common_area_km2": count * sample_km**2, "per_model_quiet_samples": per_model,
            "points_lon_lat": np.column_stack((lon, lat)).round(6).tolist(),
            "means": {m: {k: float(v[common].mean()) for k, v in f.items()} for m, f in values.items()}
            if status == "matched" else {}, "metadata": metadata}
