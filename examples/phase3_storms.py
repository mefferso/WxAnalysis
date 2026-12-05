"""Run Phase 3 object tracks and matched comparison from exact-cycle exports."""

import argparse
from collections import Counter
from contextlib import ExitStack
from datetime import datetime
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr

from wxanalysis.diagnostics import NativeDiagnostics
from wxanalysis.storms import StormConfig, matched_quiet_environment, stamp, track_echoes

CORRIDOR = (-91.55, 30.30, -89.95, 31.50)
MODELS = ("hrrr", "rap", "rrfs")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Directory containing objects-MODEL and env-MODEL runs")
    parser.add_argument("output", type=Path)
    parser.add_argument("--tracks", type=Path, help="Optional candidate graph JSON")
    parser.add_argument("--thresholds", type=float, nargs="+", default=(25, 35, 40))
    parser.add_argument("--minimum-area-km2", type=float, default=100)
    parser.add_argument("--maximum-speed-ms", type=float, default=30)
    parser.add_argument("--timings", type=Path, help="Optional JSON analysis wall times")
    args = parser.parse_args()
    started = perf_counter()
    timings = {"tracks": []}
    records, summary = [], []
    anchor = datetime.fromisoformat("2026-12-06T04:00:00Z")
    with ExitStack() as stack:
        histories, environments = {}, {}
        for model in MODELS:
            paths = sorted((args.root / f"objects-{model}" / "grids").glob("*.nc"))
            grids = [stack.enter_context(xr.open_dataset(path)) for path in paths]
            frames = [ds for ds in grids if "reflectivity" in ds]
            if len(frames) != 28:
                raise ValueError(f"{model}: expected 28 hourly reflectivity frames")
            for threshold in args.thresholds:
                config = StormConfig(threshold_dbz=threshold, minimum_area_km2=args.minimum_area_km2,
                                     maximum_speed_ms=args.maximum_speed_ms)
                track_started = perf_counter()
                tracked = track_echoes(frames, config, corridor=CORRIDOR)
                timings["tracks"].append({"model": model, "threshold_dbz": threshold,
                                          "seconds": round(perf_counter() - track_started, 6)})
                records.extend(tracked)
                region = [r for r in tracked if r["corridor_area_km2"] > 0]
                summary.append({
                    "model": model, "initialization": frames[0].attrs["initialization"],
                    "resolution_km": float(frames[0].attrs["resolution_km"]), "threshold_dbz": threshold,
                    "minimum_area_km2": config.minimum_area_km2,
                    "maximum_speed_ms": config.maximum_speed_ms, "frames": len(frames),
                    "objects": len(tracked), "corridor_objects": len(region),
                    "corridor_first_sample": region[0]["valid_time"] if region else None,
                    "corridor_last_sample": region[-1]["valid_time"] if region else None,
                    "corridor_entry_candidates": sum(r["corridor_entry_candidate"] for r in region),
                    "corridor_uncertain_associations": sum(r["association_uncertain"] for r in region),
                    "corridor_events": dict(Counter(r["start_event"] for r in region)),
                    "corridor_end_events": dict(Counter(r["end_event"] for r in region)),
                })
            histories[model] = [ds for ds in frames if stamp(ds) <= anchor]
            env_path = next((args.root / f"env-{model}" / "grids").glob("*.nc"))
            env = stack.enter_context(xr.open_dataset(env_path))
            u, v = NativeDiagnostics(env).winds("u_10m", "v_10m", orientation="earth_relative")
            env["wind_speed_10m"] = (("y", "x"), np.hypot(u.magnitude, v.magnitude),
                                      {"units": "m/s", "vertical_type": "heightAboveGround", "vertical_level": 10})
            environments[model] = env
        match_started = perf_counter()
        quiet = matched_quiet_environment(
            histories, environments, anchor=anchor, bounds=CORRIDOR,
            variables=("temperature_2m", "dewpoint_2m", "wind_speed_10m"),
        )
        timings["matched_environment_seconds"] = round(perf_counter() - match_started, 6)
    args.output.write_text(json.dumps({"tracking": summary, "matched_environment": quiet}, indent=2, allow_nan=False) + "\n")
    if args.tracks:
        args.tracks.write_text(json.dumps(records, indent=2, allow_nan=False) + "\n")
    if args.timings:
        timings["total_seconds"] = round(perf_counter() - started, 6)
        args.timings.write_text(json.dumps(timings, indent=2) + "\n")


if __name__ == "__main__":
    main()
