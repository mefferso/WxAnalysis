"""Read a selected gridded field or point series from an extracted artifact."""

from contextlib import ExitStack
import argparse
import json
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
import xarray as xr

from .diagnostics import NativeDiagnostics
from .profiles import diagnose_native_column
from .isobaric import IsobaricMask, match_surface, usable_points
from .precip_qc import ALL_ACCUMULATIONS, BLOCKED, usable_grid
from .precipitation import point_integrity
from .winter import wet_bulb_2m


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
    parser.add_argument("--raw-pressure", action="store_true", help="Expose decoded isobaric values before terrain screening")
    parser.add_argument("--raw-precip", action="store_true", help="Expose original accumulation values with their QC")
    parser.add_argument("--bounds", nargs=4, type=float, metavar=("W", "S", "E", "N"))
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--native-diagnostics", action="store_true", help="Return parcel and available wind diagnostics")
    mode.add_argument("--severe-profile", action="store_true", help="Add severe diagnostics to a native profile")
    mode.add_argument("--moisture-transport", nargs=2, type=float, metavar=("BOTTOM_HPA", "TOP_HPA"))
    mode.add_argument("--wet-bulb-2m", action="store_true", help="Derive 2-m wet bulb at a sampled station")
    mode.add_argument("--grid-diagnostic", choices=[
        "frontogenesis", "q_vectors", "isentropic_ascent", "vertical_moisture_flux_pressure",
        "vertical_moisture_flux_geometric", "pressure_lapse_rate", "freezing_levels",
        "native_effective_shear_magnitude",
    ])
    parser.add_argument("--theta", type=float, help="Target isentropic surface in K")
    parser.add_argument("--lapse-layer", nargs=2, type=int, metavar=("BOTTOM_HPA", "TOP_HPA"))
    parser.add_argument("--allow-partial-layer", action="store_true")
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
    if args.netcdf and (args.station or not (args.parameter or args.moisture_transport or args.grid_diagnostic) or args.netcdf.exists()):
        parser.error("--netcdf requires a gridded parameter and a new destination")
    manifest = json.loads((args.root / "manifest.json").read_text())
    if args.native_diagnostics or args.severe_profile or args.moisture_transport or args.grid_diagnostic or args.wet_bulb_2m:
        if not (args.model and args.initialization and args.valid):
            parser.error("Diagnostics require --model, --initialization and --valid")
        try:
            _diagnostic(args, manifest)
        except (KeyError, OSError, ValueError) as exc:
            parser.error(str(exc))
        return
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
        points = usable_points(points, raw=args.raw_pressure)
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
        with ExitStack() as stack:
            ds = stack.enter_context(xr.open_dataset(args.root / product["grid_file"]))
            mask = None
            candidates = [name for name in ds.data_vars if
                          name == args.parameter or ds[name].attrs.get("parameter") == args.parameter]
            for name in candidates:
                field = ds[name]
                if not args.raw_precip and field.attrs.get("parameter") in ALL_ACCUMULATIONS:
                    field = field.where(usable_grid(field))
                if args.pressure is not None:
                    if "pressure" not in field.dims or args.pressure not in field.pressure:
                        continue
                    field = field.sel(pressure=args.pressure)
                if "pressure" in field.coords:
                    if not args.raw_pressure:
                        if mask is None:
                            mask = IsobaricMask(ds, match_surface(stack, args.root, manifest["products"], product, ds))
                        field = mask.apply(field)
                    else:
                        field = field.assign_attrs(pressure_mask="raw")
                if args.bounds:
                    w, s, e, n = args.bounds
                    box = (ds.latitude >= s) & (ds.latitude <= n) & (ds.longitude >= w) & (ds.longitude <= e)
                    yi, xi = np.where(box.values)
                    if not len(yi):
                        continue
                    selection = dict(y=slice(yi.min(), yi.max() + 1), x=slice(xi.min(), xi.max() + 1))
                    field = field.isel(**selection).where(box.isel(**selection))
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


def _diagnostic(args, manifest):
    products = manifest["products"]
    family = "surface" if args.grid_diagnostic == "native_effective_shear_magnitude" else "grid"
    product = next((r for r in products if r.get("grid_file") and r["product"] == family
                    and (r["model"], r["initialization"], r["valid_time"]) ==
                    (args.model, args.initialization, args.valid)), None)
    if args.wet_bulb_2m:
        if not args.station or args.netcdf:
            raise ValueError("2-m wet bulb requires --station and produces JSON")
        table = pq.read_table(args.root / "points.parquet", filters=[("station", "=", args.station)]).to_pandas()
        result = wet_bulb_2m(table, station=args.station, model=args.model,
                             initialization=args.initialization, valid_time=args.valid)
        print(json.dumps(result, allow_nan=False))
        return
    with ExitStack() as stack:
        grid = stack.enter_context(xr.open_dataset(args.root / product["grid_file"])) if product else None
        if args.native_diagnostics or args.severe_profile:
            if not args.station or args.netcdf:
                raise ValueError("Native diagnostics require --station and produce JSON")
            table = pq.read_table(args.root / "points.parquet", filters=[("station", "=", args.station)]).to_pandas()
            result = diagnose_native_column(table, station=args.station, model=args.model,
                                            initialization=args.initialization, valid_time=args.valid, grid=grid,
                                            severe=args.severe_profile)
            # Dry-layer depression has no finite value.
            print(json.dumps(result, default=lambda value: value.item(), allow_nan=False))
            return
        if grid is None or args.netcdf is None or args.station:
            raise ValueError("A gridded diagnostic requires a matching grid and a new --netcdf output")
        surface = match_surface(stack, args.root, products, product, grid)
        engine = NativeDiagnostics(grid, surface)
        name = args.grid_diagnostic
        if name == "q_vectors":
            result = engine.q_vectors()
        elif name == "isentropic_ascent" and args.theta is not None:
            result = engine.isentropic_ascent(args.theta)
        elif name == "pressure_lapse_rate" and args.lapse_layer is not None:
            result = engine.pressure_lapse_rate(*args.lapse_layer).to_dataset()
        elif name == "native_effective_shear_magnitude":
            result = engine.native_effective_shear_magnitude().to_dataset()
        elif name == "freezing_levels":
            result = engine.freezing_levels()
        elif name == "frontogenesis":
            result = engine.calculate(name).to_dataset()
        elif name and name.startswith("vertical_moisture_flux_"):
            result = engine.vertical_moisture_flux(name.rsplit("_", 1)[1]).to_dataset()
        elif name:
            raise ValueError("Specify --theta for isentropic ascent or --lapse-layer for lapse rate")
        else:
            result = engine.layer_moisture_transport(
                *args.moisture_transport, allow_partial=args.allow_partial_layer)
        result = result.assign(crs=grid.crs).assign_attrs(grid.attrs)
        result.to_netcdf(args.netcdf, engine="h5netcdf")


if __name__ == "__main__":
    main()
