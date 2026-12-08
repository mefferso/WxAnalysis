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
from .winter import quarantined_wbz, screen_wbz_points, wet_bulb_2m, wet_bulb_zero_profile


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
    parser.add_argument("--raw-wbz", action="store_true", help="Expose quarantined RAP WBZ for forensic inspection")
    parser.add_argument("--raw-precip", action="store_true", help="Expose original accumulation values with their QC")
    parser.add_argument("--bounds", nargs=4, type=float, metavar=("W", "S", "E", "N"))
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--boundary-layer-profile", action="store_true")
    mode.add_argument("--native-diagnostics", action="store_true", help="Return parcel and available wind diagnostics")
    mode.add_argument("--severe-profile", action="store_true", help="Add severe diagnostics to a native profile")
    mode.add_argument("--moisture-transport", nargs=2, type=float, metavar=("BOTTOM_HPA", "TOP_HPA"))
    mode.add_argument("--wet-bulb-zero-profile", action="store_true")
    mode.add_argument("--wet-bulb-2m", action="store_true", help="Derive 2-m wet bulb at a sampled station")
    mode.add_argument("--grid-diagnostic", choices=[
        "frontogenesis", "q_vectors", "isentropic_ascent", "vertical_moisture_flux_pressure",
        "vertical_moisture_flux_geometric", "pressure_lapse_rate", "freezing_levels",
        "native_effective_shear_magnitude",
    ])
    parser.add_argument("--smooth-km", type=float, help="Projected Gaussian sigma for Q vectors or frontogenesis")
    parser.add_argument("--theta", type=float, help="Target isentropic surface in K")
    parser.add_argument("--lapse-layer", nargs=2, type=int, metavar=("BOTTOM_HPA", "TOP_HPA"))
    parser.add_argument("--allow-partial-layer", action="store_true")
    args = parser.parse_args()
    if args.bounds:
        w, s, e, n = args.bounds
        if not (-180 <= w < e <= 180 and -90 <= s < n <= 90):
            parser.error("--bounds requires ordered W S E N coordinates")
    if args.station and args.bounds:
        parser.error("--bounds applies to gridded output")
    if args.pressure is not None and not 1 <= args.pressure <= 1100:
        parser.error("--pressure must be in hPa between 1 and 1100")
    if args.smooth_km is not None and args.grid_diagnostic not in {"q_vectors", "frontogenesis"}:
        parser.error("--smooth-km applies to q_vectors or frontogenesis")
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
    if args.native_diagnostics or args.boundary_layer_profile or args.severe_profile or args.moisture_transport or args.grid_diagnostic or args.wet_bulb_2m or args.wet_bulb_zero_profile:
        if not (args.model and args.initialization and args.valid):
            parser.error("Diagnostics require --model, --initialization and --valid")
        if args.station and args.pressure is not None:
            parser.error("--pressure applies to gridded isobaric diagnostics")
        if args.parameter or args.raw_pressure or args.raw_precip or args.raw_wbz:
            parser.error("Use --parameter and raw selectors in native field mode")
        if args.theta is not None and args.grid_diagnostic != "isentropic_ascent":
            parser.error("--theta applies to isentropic_ascent")
        if args.lapse_layer is not None and args.grid_diagnostic != "pressure_lapse_rate":
            parser.error("--lapse-layer applies to pressure_lapse_rate")
        if args.allow_partial_layer and args.moisture_transport is None:
            parser.error("--allow-partial-layer applies to --moisture-transport")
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
        points = screen_wbz_points(points, raw=args.raw_wbz)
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
                if quarantined_wbz(product["model"], name):
                    field = field.assign_attrs(qc="quarantined_native_wbz")
                    if not args.raw_wbz:
                        field = field.where(False)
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
                result.append({**{k: product[k] for k in ("model", "initialization", "valid_time", "grid_file")},
                               **_grid_summary(field)})
    if args.netcdf:
        if subset is None:
            parser.error("No matching gridded field")
        subset.to_netcdf(args.netcdf, engine="h5netcdf")
        return
    print(json.dumps(result, default=str))


def _grid_summary(field):
    data = field.values
    finite = data[np.isfinite(data)]
    return {"variable": field.name, "metadata": field.attrs, "grid_cells": int(finite.size),
            "minimum": float(finite.min()) if finite.size else None,
            "maximum": float(finite.max()) if finite.size else None,
            "mean": float(finite.mean()) if finite.size else None}


def _diagnostic(args, manifest):
    products = manifest["products"]
    family = "surface" if args.grid_diagnostic == "native_effective_shear_magnitude" else "grid"
    product = next((r for r in products if r.get("grid_file") and r["product"] == family
                    and (r["model"], r["initialization"], r["valid_time"]) ==
                    (args.model, args.initialization, args.valid)), None)
    if args.wet_bulb_2m or args.wet_bulb_zero_profile:
        if not args.station or args.netcdf:
            raise ValueError("2-m wet bulb requires --station and produces JSON")
        table = pq.read_table(args.root / "points.parquet", filters=[("station", "=", args.station)]).to_pandas()
        diagnostic = wet_bulb_zero_profile if args.wet_bulb_zero_profile else wet_bulb_2m
        result = diagnostic(table, station=args.station, model=args.model,
                             initialization=args.initialization, valid_time=args.valid)
        print(json.dumps(result, allow_nan=False))
        return
    with ExitStack() as stack:
        grid = stack.enter_context(xr.open_dataset(args.root / product["grid_file"])) if product else None
        if args.native_diagnostics or args.boundary_layer_profile or args.severe_profile:
            if not args.station or args.netcdf:
                raise ValueError("Native diagnostics require --station and produce JSON")
            table = pq.read_table(args.root / "points.parquet", filters=[("station", "=", args.station)]).to_pandas()
            result = diagnose_native_column(table, station=args.station, model=args.model,
                                            initialization=args.initialization, valid_time=args.valid, grid=grid,
                                            severe=args.severe_profile, boundary_only=args.boundary_layer_profile)
            # Dry-layer depression has no finite value.
            print(json.dumps(result, default=lambda value: value.item(), allow_nan=False))
            return
        if grid is None or args.station:
            raise ValueError("A gridded diagnostic requires a matching grid and no --station selector")
        surface = match_surface(stack, args.root, products, product, grid)
        engine = NativeDiagnostics(grid, surface)
        name = args.grid_diagnostic
        if name == "q_vectors":
            result = engine.q_vectors(smooth_km=args.smooth_km, include_geostrophic_wind=True)
        elif name == "isentropic_ascent" and args.theta is not None:
            result = engine.isentropic_ascent(args.theta)
        elif name == "pressure_lapse_rate" and args.lapse_layer is not None:
            result = engine.pressure_lapse_rate(*args.lapse_layer).to_dataset()
        elif name == "native_effective_shear_magnitude":
            result = engine.native_effective_shear_magnitude().to_dataset()
        elif name == "freezing_levels":
            result = engine.freezing_levels()
        elif name == "frontogenesis":
            result = engine.calculate(name, smooth_km=args.smooth_km).to_dataset()
        elif name and name.startswith("vertical_moisture_flux_"):
            result = engine.vertical_moisture_flux(name.rsplit("_", 1)[1]).to_dataset()
        elif name:
            raise ValueError("Specify --theta for isentropic ascent or --lapse-layer for lapse rate")
        else:
            result = engine.layer_moisture_transport(
                *args.moisture_transport, allow_partial=args.allow_partial_layer)
        if args.pressure is not None:
            if "pressure" not in result.dims:
                raise ValueError("This diagnostic has no isobaric output; use its own layer or surface arguments")
            if args.pressure not in result.pressure:
                raise ValueError(f"Requested pressure {args.pressure} hPa is absent from the diagnostic grid")
            result = result.sel(pressure=args.pressure)
        if args.bounds:
            w, s, e, n = args.bounds
            box = ((grid.latitude >= s) & (grid.latitude <= n)
                   & (grid.longitude >= w) & (grid.longitude <= e))
            if not box.any().item():
                raise ValueError("Requested bounds contain no native grid cells")
            result = result.where(box, drop=True)
        result = result.assign(crs=grid.crs).assign_attrs(grid.attrs)
        if args.netcdf:
            result.to_netcdf(args.netcdf, engine="h5netcdf")
        else:
            print(json.dumps({"model": args.model, "initialization": args.initialization, "valid_time": args.valid,
                              "pressure_hpa": np.atleast_1d(result.pressure.values).tolist() if "pressure" in result.coords else [],
                              "bounds": args.bounds, "diagnostics": [_grid_summary(field) for name, field in
                                                                     result.data_vars.items() if name != "crs"]},
                             default=str, allow_nan=False))


if __name__ == "__main__":
    main()
