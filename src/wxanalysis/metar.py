"""Verify station-sampled forecasts against time-matched NOAA/AWC METARs."""

import argparse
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
            reports[report["rawOb"]] = report
    return stations


def nearest_report(stations, station, valid, tolerance, now):
    candidates = stations.get(station, {})
    eligible = [time for time in candidates if time <= now and abs(time - valid) <= tolerance]
    if not eligible:
        return None, None, "no_observation_in_window"
    time = min(eligible, key=lambda item: (abs(item - valid), item))
    reports = candidates[time]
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
        and (u["sample_lat"], u["sample_lon"], u["product"]) == (v["sample_lat"], v["sample_lon"], v["product"])
    ):
        yield "wind_speed_10m", math.hypot(u.value, v.value), "m/s", u


def verify(points, batches, *, tolerance, now):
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
        time, report, status = nearest_report(stations, context["station"], valid, tolerance, now)
        if report is None:
            matches.append({**context, "status": status})
            continue
        lat, lon = numeric(report.get("lat")), numeric(report.get("lon"))
        emitted = 0
        for parameter, value, units, row in forecast_values(group):
            if lat is None or lon is None:
                continue
            _, _, station_distance = GEOD.inv(lon, lat, row.requested_lon, row.requested_lat)
            _, _, grid_distance = GEOD.inv(lon, lat, row.sample_lon, row.sample_lat)
            if (not math.isfinite(station_distance) or station_distance > 5000
                    or not math.isfinite(grid_distance) or grid_distance > 1500 * row.resolution_km):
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
        matches.append({**context, "status": "matched" if emitted else "no_usable_parameter_or_station_match",
                        "observation_time": time.isoformat()})
    return pd.DataFrame(rows), pd.DataFrame(matches)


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
    parser.add_argument("--tolerance-minutes", type=int, default=15)
    parser.add_argument("--observations", type=Path, help="Reuse saved awc_metar.json for reproducibility")
    parser.add_argument("--output", type=Path, help="Defaults to the dataset's verification subdirectory")
    args = parser.parse_args()
    if not 1 <= args.tolerance_minutes <= 30:
        parser.error("Match tolerance must be 1–30 minutes")
    tolerance = timedelta(minutes=args.tolerance_minutes)
    now = datetime.now(UTC)
    points = pd.read_parquet(args.dataset / "points.parquet")
    eligible = points[points.parameter.isin(PARAMETERS) & (points.lead_hour > 0)]
    station_times = {(station, datetime.fromisoformat(valid)) for station, valid in
                     eligible[["station", "valid_time"]].itertuples(index=False, name=None)
                     if re.fullmatch(r"[A-Z][A-Z0-9]{3}", station)}
    started = perf_counter()
    if args.observations:
        import json

        inputs = json.loads(args.observations.read_text())
        batches = inputs["batches"]
        now = datetime.fromisoformat(inputs["as_of"])
    else:
        batches = retrieve(station_times, tolerance, now)
    retrieval = perf_counter() - started
    started = perf_counter()
    pairs, matches = verify(points, batches, tolerance=tolerance, now=now)
    metrics = scores(pairs)
    analysis = perf_counter() - started
    output = args.output or args.dataset / "verification"
    output.mkdir(parents=True, exist_ok=False)
    pairs.to_csv(output / "pairs.csv", index=False)
    matches.to_csv(output / "matches.csv", index=False)
    dump(output / "awc_metar.json", {"as_of": now.isoformat(), "batches": batches})
    dump(output / "scores.json", {
        "status": "verified_samples" if metrics and any(item["n"] for item in metrics) else "no_verifiable_samples",
        "source": METAR_URL, "tolerance_minutes": args.tolerance_minutes, "pair_rows": len(pairs),
        "matches": matches.status.value_counts().to_dict() if not matches.empty else {},
        "timing_seconds": {"observation_retrieval": round(retrieval, 6), "verification": round(analysis, 6)},
        "metrics": metrics,
    })


if __name__ == "__main__":
    main()
