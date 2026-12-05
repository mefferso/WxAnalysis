"""Prepare the bounded GitHub-readable payload for an artifact-backed run."""

import argparse
from datetime import datetime, timedelta
from pathlib import Path
import json
import os
import re

import pandas as pd

from .catalog import summarize
from .pipeline import dump


def publish(output, destination, artifact, run_id, run_attempt, repository, server, retention):
    manifest = json.loads((output / "manifest.json").read_text())
    if manifest["status"] != "complete" or (manifest.get("requested_valid_times") and not (
        manifest.get("exact_coverage") and all(r["status"] == "complete" for r in manifest["exact_coverage"])
    )):
        raise ValueError("Publication requires a complete dataset")
    artifact_name = f"wxanalysis-{run_id}-{run_attempt}"
    point_path = output / "points.csv"
    points = pd.read_csv(point_path, keep_default_na=False) if point_path.exists() else pd.DataFrame(columns=["station"])
    columns = ["model", "initialization", "lead_hour", "valid_time", "parameter", "units",
               "vertical_type", "vertical_level", "interval_start_hour", "wind_orientation",
               "sample_lat", "sample_lon", "sample_distance_m", "sample_land_mask",
               "model_terrain_m", "value", "qc"]
    columns += [key for key in ("station", "product", "source", "interval_start", "interval_end",
                                 "grib_mnemonic", "step_type", "precipitation_component",
                                 "native_grid_id", "sample_land_mask_grid_id",
                                 "ensemble_statistic", "ensemble_product_family", "ensemble_label", "ensemble_member_count",
                                 "grib_productDefinitionTemplateNumber", "grib_typeOfGeneratingProcess",
                                 "grib_generatingProcessIdentifier", "grib_derivedForecast", "threshold",
                                 "threshold_operator", "threshold_units", "grib_grid_id", "accumulation_source",
                                 "grib_offset", "packing_error_mm", "precipitation_qc") if key in points]
    folder = destination / "latest"
    folder.mkdir(parents=True, exist_ok=True)
    for old in folder.glob("*.csv"):
        old.unlink()
    files = {}
    dataset_url = f"{server}/{repository}/actions/runs/{run_id}/artifacts/{artifact}"
    for station, rows in points.groupby("station"):
        if not re.fullmatch(r"[A-Za-z0-9_-]{1,40}", station):
            raise ValueError(f"Invalid station identifier in exported data: {station}")
        selected = rows
        selected = selected.sort_values(["valid_time", "model", "initialization", "parameter"])
        path = folder / f"{station}.csv"
        if len(selected) > 1400:
            # Keep complete groups at sampled valid times and expose the reduced time coverage.
            for stride in (2, 4, 8, 16, 32, 64):
                dates = sorted(selected.valid_time.unique())
                sample = selected[selected.valid_time.isin(dates[::stride])]
                if len(sample) <= 1400:
                    selected = sample
                    break
        if len(selected) > 1400:
            # Keep complete valid-time groups; very large profiles remain in Parquet.
            counts = selected.groupby("valid_time").valid_time.transform("size")
            selected = selected[counts <= 1400]
            keep = selected.groupby("valid_time").size().cumsum()
            selected = selected[selected.valid_time.isin(keep.index[keep <= 1400])]
        selected[columns].to_csv(path, index=False)
        files[station] = {"path": path.relative_to(destination.parent).as_posix(),
                          "rows": len(selected), "available_rows": len(rows),
                          "truncated": len(selected) < len(rows)}
    manifest["artifact"] = {
        "name": artifact_name, "id": int(artifact), "run_id": int(run_id), "url": dataset_url,
        "retention_days": retention,
        "expected_expiration": (datetime.fromisoformat(manifest["created_at"]) + timedelta(days=retention)).isoformat(), "download": f"gh run download {run_id} -R {repository} -n {artifact_name}",
        "uncompressed_size_bytes": sum(path.stat().st_size for path in output.rglob("*") if path.is_file()),
    }
    manifest["point_csvs"] = files
    manifest["point_csv_limit"] = "Temporally sampled and capped at 1,400 rows per station"
    catalog = destination / "catalog"
    catalog.mkdir(exist_ok=True)
    dump(catalog / f"{int(run_id)}-{int(run_attempt)}.json", summarize(manifest))
    dump(folder / "manifest.json", manifest)
    products = manifest["products"]
    dump(destination / "latest.json", {
        "schema_version": manifest["schema_version"], "event": manifest["event"],
        "created_at": manifest["created_at"], "status": manifest["status"],
        "bounds_west_south_east_north": manifest["bounds_west_south_east_north"],
        "package": manifest["package_name"], "models": manifest["discovery"],
        "requested_leads": manifest["requested_leads"],
        "requested_valid_times": manifest["requested_valid_times"],
        "exact_coverage": manifest.get("exact_coverage", []),
        "processed_leads": {
            model: sorted({p["lead_hour"] for p in products if p["model"] == model and p.get("grid_file")})
            for model in manifest["discovery"]
        },
        "valid_time_range": [min(p["valid_time"] for p in products), max(p["valid_time"] for p in products)],
        "unavailable_leads": manifest["unavailable_leads"],
        "precipitation_integrity": manifest.get("precipitation_integrity"),
        "manifest": "published/latest/manifest.json", "artifact": manifest["artifact"],
        "point_csvs": files,
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("artifact")
    parser.add_argument("retention", type=int)
    args = parser.parse_args()
    publish(args.output, args.destination, args.artifact, os.environ["GITHUB_RUN_ID"],
            os.environ["GITHUB_RUN_ATTEMPT"], os.environ["GITHUB_REPOSITORY"],
            os.environ["GITHUB_SERVER_URL"], args.retention)


if __name__ == "__main__":
    main()
