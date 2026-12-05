"""Verify station-sampled forecasts against time-matched NOAA/AWC METARs."""

import argparse
import json
from datetime import UTC, datetime, timedelta
from fractions import Fraction
from hashlib import sha256
import math
from pathlib import Path
import re
from time import perf_counter

import numpy as np
import pandas as pd
from pyproj import Geod

from .pipeline import dump
from .source import http

METAR_URL = "https://aviationweather.gov/api/data/metar"
GEOD = Geod(ellps="WGS84")
TEMPERATURES = {"temperature_2m": "temp", "dewpoint_2m": "dewp"}
WIND = ("u_10m", "v_10m")
PARAMETERS = {*TEMPERATURES, *WIND, "visibility"}
VISIBILITY_THRESHOLDS_SM = (0.25, 1.0)
METERS_PER_SM = 1609.344
METERS_PER_SECOND_PER_KNOT = 1852 / 3600
MATCH_MODES = ("retrospective", "receipt_limited")
# These locally configured ICAO observing sites are on land. Other sites retain unknown.
LAND_METAR_SITES = frozenset({"KBTR", "KMSY", "KMCB", "KHDC", "KASD", "KHUM", "KGPT", "KPQL",
                             "KNEW", "KNBG", "KLIX", "KLCH", "KLFT", "KAEX", "KJAN"})
DEFAULT_TOLERANCE_MINUTES = 15
MAX_OBSERVATION_TO_STATION_M = 5000
MAX_OBSERVATION_TO_GRID_LENGTHS = 1.5
POLICY_VERSION = 1


def parse_time(raw):
    if not isinstance(raw, str):
        return None
    try:
        stamp = datetime.fromisoformat(raw)
    except ValueError:
        return None
    return stamp.astimezone(UTC) if stamp.tzinfo is not None else None


def matching_policy(mode, cutoff, tolerance_minutes):
    return {
        "version": POLICY_VERSION, "mode": mode, "cutoff_utc": cutoff.isoformat(),
        "cutoff_clock": "observation_and_awc_receipt_time" if mode == "receipt_limited" else "observation_time",
        "tolerance_minutes": tolerance_minutes, "distance_clock": "observation_time",
        "equal_distance_tie": "earlier_observation", "same_time_rule": "unique_COR_then_unique_raw_report",
        "unknown_receipt": "exclude_in_receipt_limited_mode",
        "maximum_observation_to_station_m": MAX_OBSERVATION_TO_STATION_M,
        "maximum_observation_to_grid_lengths": MAX_OBSERVATION_TO_GRID_LENGTHS,
    }


def numeric(value):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def visibility(report):
    """Return a statute-mile value and censoring direction from the actual report."""
    raw = report.get("rawOb") or ""
    token = re.search(r"\b([MP]?)(\d+ \d+/\d+|\d+/\d+|\d+)SM\b", raw)
    if token and token[1]:
        try:
            value = sum(map(Fraction, token[2].split()))
        except (ValueError, ZeroDivisionError):
            return None, None
        return float(value), {"M": "less", "P": "greater"}[token[1]]
    value = report.get("visib")
    if isinstance(value, str) and value.endswith("+"):
        return numeric(value[:-1]), "greater"
    number = numeric(value)
    return (number, "exact") if number is not None and number >= 0 else (None, None)


def low_visibility(value, censor, threshold):
    """Evaluate the <= threshold event only if the report resolves it."""
    if value is None:
        return None
    if censor == "exact" or (censor == "less" and value <= threshold):
        return value <= threshold
    if censor == "greater" and value >= threshold:
        return False
    return None


def retrieve(station_times, tolerance, now):
    """Query bounded six-hour windows and retain the raw JSON and request identity."""
    windows = {}
    for station, valid in station_times:
        if valid > now:
            continue
        block = valid.replace(hour=(valid.hour // 6) * 6, minute=0, second=0, microsecond=0)
        windows.setdefault(block, set()).add(station)
    batches = []
    with http() as session:
        for block, stations in sorted(windows.items()):
            end = min(now, block + timedelta(hours=6) + tolerance)
            hours = max(1, math.ceil((end - (block - tolerance)).total_seconds() / 3600))
            ids = sorted(stations)
            for start in range(0, len(ids), 8):
                response = session.get(
                    METAR_URL, params={"ids": ",".join(ids[start:start + 8]), "format": "json",
                                       "hours": hours, "date": end.strftime("%Y-%m-%dT%H:%M:%SZ")},
                    timeout=(8, 25),
                )
                response.raise_for_status()
                reports = [] if response.status_code == 204 else response.json()
                if not isinstance(reports, list) or len(reports) >= 400:
                    raise ValueError("Invalid or potentially truncated AWC METAR response")
                batches.append({"url": response.url, "retrieved_at": datetime.now(UTC).isoformat(),
                                "http_status": response.status_code,
                                "sha256": sha256(response.content).hexdigest(), "reports": reports})
    return batches


def station_reports(batches):
    stations = {}
    for batch in batches:
        for report in batch["reports"]:
            station, obs = report.get("icaoId"), report.get("obsTime")
            if not station or not isinstance(obs, int) or not report.get("rawOb"):
                continue
            reports = stations.setdefault(station, {}).setdefault(datetime.fromtimestamp(obs, UTC), {})
            raw = report["rawOb"]
            previous = reports.get(raw)
            received = parse_time(report.get("receiptTime"))
            old_receipt = parse_time(previous.get("receiptTime")) if previous else None
            if not previous or (received and (not old_receipt or received < old_receipt)):
                reports[raw] = report
    return stations


def nearest_report(stations, station, valid, tolerance, now, *, mode="retrospective", evidence=None):
    if mode not in MATCH_MODES:
        raise ValueError(f"Unsupported METAR matching mode {mode}")
    eligible = {}
    unknown_receipt = late_receipt = 0
    for time, records in stations.get(station, {}).items():
        if time > now or abs(time - valid) > tolerance:
            continue
        for raw, report in records.items():
            receipt = parse_time(report.get("receiptTime"))
            if mode == "receipt_limited":
                if not receipt or receipt < time:
                    unknown_receipt += 1
                    continue
                if receipt > now:
                    late_receipt += 1
                    continue
            eligible.setdefault(time, {})[raw] = report
    if evidence is not None:
        evidence.update(candidates_missing_receipt=unknown_receipt, candidates_received_after_cutoff=late_receipt)
    if not eligible:
        status = "no_observation_in_window"
        if unknown_receipt:
            status = "receipt_timestamp_unavailable"
        elif late_receipt:
            status = "not_received_by_cutoff"
        return None, None, status
    time = min(eligible, key=lambda item: (abs(item - valid), item))
    reports = eligible[time]
    corrections = [report for raw, report in reports.items() if re.search(r"\bCOR\b", raw)]
    if len(corrections) == 1:
        return time, corrections[0], "matched"
    if len(reports) == 1:
        return time, next(iter(reports.values())), "matched"
    return time, None, "ambiguous_reports"


def forecast_values(group):
    """Extract scalar values and a rotation-invariant, collocated 10-m wind speed."""
    rows = {}
    for parameter, part in group.groupby("parameter"):
        if len(part) != 1:
            continue
        row = part.iloc[0]
        if row.qc == "pass" and numeric(row.value) is not None:
            rows[parameter] = row
    for name in TEMPERATURES:
        if name in rows and rows[name].units == "K":
            yield name, float(rows[name].value) - 273.15, "degC", rows[name]
    row = rows.get("visibility")
    if row is not None and row.units == "m" and row.value >= 0:
        yield "visibility", float(row.value) / METERS_PER_SM, "SM", row
    u, v = (rows.get(name) for name in WIND)
    if u is not None and v is not None and u.units == v.units == "m s**-1" and (
        u.wind_orientation == v.wind_orientation and u.wind_orientation in {"earth_relative", "grid_relative"}
        and (u["sample_lat"], u["sample_lon"], u["product"], u.get("native_grid_id")) ==
            (v["sample_lat"], v["sample_lon"], v["product"], v.get("native_grid_id"))
    ):
        yield "wind_speed_10m", math.hypot(u.value, v.value), "m/s", u


def _surface_fields(row, station):
    raw_mask = numeric(row.get("sample_land_mask"))
    grid_id = row.get("native_grid_id")
    mask_grid_id = row.get("sample_land_mask_grid_id")
    native = {0.0: "water", 1.0: "land"}.get(raw_mask, "unknown")
    observed = "land" if station in LAND_METAR_SITES else "unknown"
    if isinstance(grid_id, str) and grid_id and (not isinstance(mask_grid_id, str) or mask_grid_id != grid_id):
        native = "unknown"
    comparison = "unknown_surface"
    if observed != "unknown" and native != "unknown":
        comparison = "representative_land" if observed == native else "land_water_mismatch"
    return {"sample_land_mask": raw_mask, "sample_surface": native, "observation_surface": observed,
            "surface_representativeness": comparison, "native_grid_id": grid_id,
            "sample_land_mask_grid_id": mask_grid_id}


def verify(points, batches, *, tolerance, now, mode="retrospective"):
    stations = station_reports(batches)
    rows, matches = [], []
    eligible = points[points.parameter.isin(PARAMETERS) & (points.lead_hour > 0)]
    keys = ["model", "initialization", "valid_time", "lead_hour", "station"]
    for key, group in eligible.groupby(keys):
        context = dict(zip(keys, key, strict=True))
        valid = datetime.fromisoformat(context["valid_time"])
        if valid > now:
            matches.append({**context, "status": "forecast_valid_in_future"})
            continue
        expected = datetime.fromisoformat(context["initialization"]) + timedelta(hours=context["lead_hour"])
        if valid != expected:
            matches.append({**context, "status": "invalid_forecast_time_provenance"})
            continue
        evidence = {}
        time, report, status = nearest_report(stations, context["station"], valid, tolerance, now,
                                              mode=mode, evidence=evidence)
        if report is None:
            matches.append({**context, **evidence, "status": status})
            continue
        lat, lon = numeric(report.get("lat")), numeric(report.get("lon"))
        emitted = 0
        for parameter, value, units, row in forecast_values(group):
            if lat is None or lon is None:
                continue
            _, _, station_distance = GEOD.inv(lon, lat, row.requested_lon, row.requested_lat)
            _, _, grid_distance = GEOD.inv(lon, lat, row.sample_lon, row.sample_lat)
            if (not math.isfinite(station_distance) or station_distance > MAX_OBSERVATION_TO_STATION_M
                    or not math.isfinite(grid_distance) or grid_distance > 1000 * MAX_OBSERVATION_TO_GRID_LENGTHS * row.resolution_km):
                continue
            if parameter == "visibility":
                observed, censor = visibility(report)
            elif parameter == "wind_speed_10m":
                speed = numeric(report.get("wspd"))
                observed, censor = (speed * METERS_PER_SECOND_PER_KNOT if speed is not None and speed >= 0 else None,
                                    "exact")
            else:
                observed, censor = numeric(report.get(TEMPERATURES[parameter])), "exact"
            if observed is None:
                continue
            pair = {
                **context, "parameter": parameter, "units": units, "forecast": value,
                "observed": observed, "observation_censoring": censor,
                "observation_time": time.isoformat(), "offset_minutes": (time - valid).total_seconds() / 60,
                "metar_type": report.get("metarType"), "metar_raw": report["rawOb"],
                "observation_receipt_time": report.get("receiptTime"), "matching_mode": mode,
                "requested_lat": row.requested_lat, "requested_lon": row.requested_lon,
                **_surface_fields(row, context["station"]),
                "observation_lat": lat, "observation_lon": lon, "observation_elevation_m": report.get("elev"),
                "sample_lat": row.sample_lat, "sample_lon": row.sample_lon, "sample_distance_m": grid_distance,
                "model_terrain_m": row.get("model_terrain_m"), "forecast_product": row["product"],
                "forecast_source": row["source"],
            }
            if parameter == "visibility":
                for threshold in VISIBILITY_THRESHOLDS_SM:
                    outcome = low_visibility(observed, censor, threshold)
                    rows.append({**pair, "threshold_sm": threshold, "observed_event": outcome,
                                 "forecast_event": value <= threshold, "error": None})
            else:
                rows.append({**pair, "threshold_sm": None, "observed_event": None,
                             "forecast_event": None, "error": value - observed})
            emitted += 1
        matches.append({**context, **evidence,
                        "status": "matched" if emitted else "no_usable_parameter_or_station_match",
                        "observation_time": time.isoformat(), "receipt_time": report.get("receiptTime")})
    return pd.DataFrame(rows), pd.DataFrame(matches)


def common_land_sample(pairs, models):
    """Compare common station/time/parameter pairs without relocating a native sample."""
    models = set(models)
    if pairs.empty or len(models) < 2:
        return pairs.iloc[:0].copy()
    keys = ["station", "valid_time", "parameter", "threshold_sm"]
    chosen = pairs.sort_values("initialization", ascending=False).drop_duplicates(keys + ["model"])
    keep = []
    for _, group in chosen.groupby(keys, dropna=False):
        if (set(group.model) == models
                and group.surface_representativeness.eq("representative_land").all()
                and len(group[["observation_time", "metar_raw"]].drop_duplicates()) == 1
                and (group.parameter.iloc[0] != "visibility" or group.observed_event.notna().all())):
            keep.extend(group.index)
    return chosen.loc[keep].sort_index()


def scores(pairs):
    results = []
    if pairs.empty:
        return results
    for (model, lead, parameter, threshold), group in pairs.groupby(
        ["model", "lead_hour", "parameter", "threshold_sm"], dropna=False
    ):
        context = {"model": model, "lead_hour": int(lead), "parameter": parameter, "units": group.units.iloc[0]}
        if pd.isna(threshold):
            errors = group.error.to_numpy(dtype=float)
            results.append({**context, "n": len(errors), "bias": float(errors.mean()),
                            "mae": float(np.abs(errors).mean()), "rmse": float(np.sqrt(np.mean(errors**2)))})
        else:
            resolved = group.dropna(subset=["observed_event"])
            observed = resolved.observed_event.to_numpy(dtype=bool)
            forecast = resolved.forecast_event.to_numpy(dtype=bool)
            results.append({**context, "threshold_sm": float(threshold), "n": len(resolved),
                            "unresolved": len(group) - len(resolved), "hits": int((observed & forecast).sum()),
                            "misses": int((observed & ~forecast).sum()), "false_alarms": int((~observed & forecast).sum()),
                            "correct_negatives": int((~observed & ~forecast).sum())})
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", type=Path, help="WxAnalysis export with points.parquet")
    parser.add_argument("--tolerance-minutes", type=int)
    parser.add_argument("--matching-mode", choices=MATCH_MODES)
    parser.add_argument("--as-of", help="UTC cutoff for valid times and reports; defaults to now or archived cutoff")
    parser.add_argument("--observations", type=Path, help="Reuse saved awc_metar.json for reproducibility")
    parser.add_argument("--output", type=Path, help="Defaults to the dataset's verification subdirectory")
    args = parser.parse_args()
    existing = json.loads(args.observations.read_text()) if args.observations else None
    archived = existing.get("matching_policy") if existing else None
    if archived and archived["version"] != POLICY_VERSION:
        parser.error("Unsupported archived METAR matching policy version")
    if existing and not archived and args.tolerance_minutes is None:
        parser.error("Legacy archive has no matching tolerance; supply --tolerance-minutes explicitly")
    tolerance_minutes = (args.tolerance_minutes if args.tolerance_minutes is not None else
                         archived["tolerance_minutes"] if archived else DEFAULT_TOLERANCE_MINUTES)
    if not 1 <= tolerance_minutes <= 30:
        parser.error("Match tolerance must be 1–30 minutes")
    mode = args.matching_mode or (archived["mode"] if archived else "retrospective")
    if mode not in MATCH_MODES:
        parser.error("Unsupported archived METAR matching mode")
    tolerance = timedelta(minutes=tolerance_minutes)
    wall_clock = datetime.now(UTC)
    cutoff = args.as_of or (archived["cutoff_utc"] if archived else existing["as_of"] if existing else None)
    now = parse_time(cutoff) if cutoff is not None else wall_clock
    if now is None or now > wall_clock:
        parser.error("Use a historical ISO timestamp with a time-zone offset for --as-of")
    policy = matching_policy(mode, now, tolerance_minutes)
    points = pd.read_parquet(args.dataset / "points.parquet")
    eligible = points[points.parameter.isin(PARAMETERS) & (points.lead_hour > 0)]
    station_times = {(station, datetime.fromisoformat(valid)) for station, valid in
                     eligible[["station", "valid_time"]].itertuples(index=False, name=None)
                     if re.fullmatch(r"[A-Z][A-Z0-9]{3}", station)}
    started = perf_counter()
    if existing:
        batches = existing["batches"]
    else:
        batches = retrieve(station_times, tolerance, now)
    retrieval = perf_counter() - started
    started = perf_counter()
    pairs, matches = verify(points, batches, tolerance=tolerance, now=now, mode=mode)
    representative = common_land_sample(pairs, eligible.model.unique())
    metrics = scores(pairs)
    representative_metrics = scores(representative)
    analysis = perf_counter() - started
    output = args.output or args.dataset / "verification"
    output.mkdir(parents=True, exist_ok=False)
    pairs.to_csv(output / "pairs.csv", index=False)
    matches.to_csv(output / "matches.csv", index=False)
    representative.to_csv(output / "common_land_pairs.csv", index=False)
    dump(output / "awc_metar.json", {"as_of": now.isoformat(), "batches": batches, "matching_policy": policy})
    dump(output / "scores.json", {
        "status": "verified_samples" if metrics and any(item["n"] for item in metrics) else "no_verifiable_samples",
        "source": METAR_URL, "tolerance_minutes": tolerance_minutes, "matching_policy": policy,
        "pair_rows": len(pairs), "common_land_pair_rows": len(representative),
        "surface_pair_counts": pairs.surface_representativeness.value_counts().to_dict() if not pairs.empty else {},
        "matches": matches.status.value_counts().to_dict() if not matches.empty else {},
        "timing_seconds": {"observation_retrieval": round(retrieval, 6), "verification": round(analysis, 6)},
        "metrics": metrics, "common_land_metrics": representative_metrics,
    })


if __name__ == "__main__":
    main()
