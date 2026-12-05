"""Read a selected gridded field or point series from an extracted artifact."""

import argparse
import json
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
import xarray as xr

from .precip_qc import ALL_ACCUMULATIONS, BLOCKED, usable_grid
from .precipitation import point_integrity


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--model")
    parser.add_argument("--valid")
    parser.add_argument("--initialization")
    parser.add_argument("--parameter")
    parser.add_argument("--station")
    parser.add_argument("--netcdf", type=Path, help="Write one selected gridded variable instead of JSON statistics")
    parser.add_argument("--pressure", type=int)
    parser.add_argument("--raw-precip", action="store_true", help="Expose original accumulation values with their QC")
    parser.add_argument("--bounds", nargs=4, type=float, metavar=("W", "S", "E", "N"))
    args = parser.parse_args()
    for field in ("initialization", "valid"):
        raw = getattr(args, field)
        if raw:
            try:
                stamp = datetime.fromisoformat(raw)
                if stamp.tzinfo is None:
                    raise ValueError("timezone is missing")
            except ValueError as exc:
                parser.error(f"Expected an ISO timestamp with UTC offset for {field}: {exc}")
            setattr(args, field, stamp.astimezone(UTC).isoformat())
    if args.netcdf and (args.station or not args.parameter or args.netcdf.exists()):
        parser.error("--netcdf requires a gridded parameter and a new destination")
    manifest = json.loads((args.root / "manifest.json").read_text())
    if args.station:
        filters = [("station", "=", args.station)]
        for field, value in (("model", args.model), ("valid_time", args.valid),
                             ("initialization", args.initialization), ("parameter", args.parameter)):
            if value is not None:
                filters.append((field, "=", value))
        if args.pressure is not None:
            filters.extend([("vertical_type", "=", "isobaricInhPa"), ("vertical_level", "=", args.pressure)])
        path = args.root / "points.parquet"
        if not path.exists():
            print("[]")
            return
        points = pq.read_table(path, filters=filters).to_pandas()
        if not args.raw_precip and points.parameter.isin(ALL_ACCUMULATIONS).any():
            points, _ = point_integrity(points)
            points.loc[points.precipitation_qc.isin(BLOCKED), "value"] = np.nan
        print(points.to_json(orient="records"))
        return
    matches = [p for p in manifest["products"] if
               (not args.model or p["model"] == args.model) and
               (not args.valid or p["valid_time"] == args.valid) and
               (not args.initialization or p["initialization"] == args.initialization)]
    if args.parameter is None:
        print(json.dumps(matches))
        return
    result = []
    subset = None
    for product in matches:
        if not product.get("grid_file"):
            continue
        with xr.open_dataset(args.root / product["grid_file"]) as ds:
            candidates = [name for name in ds.data_vars if
                          name == args.parameter or ds[name].attrs.get("parameter") == args.parameter]
            for name in candidates:
                field = ds[name]
                if not args.raw_precip and field.attrs.get("parameter") in ALL_ACCUMULATIONS:
                    field = field.where(usable_grid(field))
                if args.bounds:
                    w, s, e, n = args.bounds
                    box = (ds.latitude >= s) & (ds.latitude <= n) & (ds.longitude >= w) & (ds.longitude <= e)
                    yi, xi = np.where(box.values)
                    if not len(yi):
                        continue
                    selection = dict(y=slice(yi.min(), yi.max() + 1), x=slice(xi.min(), xi.max() + 1))
                    field = field.isel(**selection).where(box.isel(**selection))
                if args.pressure is not None:
                    if "pressure" not in field.dims or args.pressure not in field.pressure:
                        continue
                    field = field.sel(pressure=args.pressure)
                if args.netcdf:
                    if subset is not None:
                        parser.error("--netcdf matches multiple fields; select one cycle, valid time and accumulation")
                    subset = field.to_dataset().assign(crs=ds.crs).load()
                    subset.attrs.update(ds.attrs)
                    continue
                data = field.values
                finite = data[np.isfinite(data)]
                result.append({**{k: product[k] for k in ("model", "initialization", "valid_time", "grid_file")},
                               "variable": name, "metadata": field.attrs, "grid_cells": int(finite.size),
                               "minimum": float(finite.min()) if finite.size else None,
                               "maximum": float(finite.max()) if finite.size else None,
                               "mean": float(finite.mean()) if finite.size else None})
    if args.netcdf:
        if subset is None:
            parser.error("No matching gridded field")
        subset.to_netcdf(args.netcdf, engine="h5netcdf")
        return
    print(json.dumps(result, default=str))


if __name__ == "__main__":
    main()
