"""Terrain screening for decoded isobaric values, with explicit surface lineage."""

from contextlib import ExitStack

import numpy as np
import xarray as xr
from metpy.units import units

from .provenance import physical_grid_id


KEYS = ("model", "initialization", "valid_time")


def surface_binding(dataset, surface):
    """Verify a surface field against the physical grid and forecast lineage."""
    if isinstance(surface, xr.Dataset):
        field = surface["surface_pressure"]
        lineage = surface.attrs
        fingerprint = physical_grid_id(surface)
    else:
        field = surface
        lineage = field.attrs
        fingerprint = lineage.get("physical_grid_id")
    if field.name != "surface_pressure" or field.dims != ("y", "x"):
        raise ValueError("Expected native 2-D surface pressure")
    for name in ("latitude", "longitude", "time", "forecast_reference_time", "y", "x"):
        if name in dataset.coords or name in field.coords or name not in {"y", "x"}:
            if name not in dataset.coords or name not in field.coords or not field[name].variable.equals(dataset[name].variable):
                raise ValueError(f"Surface pressure and native grid differ in {name}")
    for name in KEYS:
        if not dataset.attrs.get(name) or lineage.get(name) != dataset.attrs[name]:
            raise ValueError(f"Surface pressure provenance differs or lacks {name}")
    if not fingerprint or fingerprint != physical_grid_id(dataset):
        raise ValueError("Surface pressure physical grid fingerprint differs or is missing")
    metadata = {"surface_pressure_" + name: lineage[name] for name in
                (*KEYS, "product", "source") if name in lineage}
    metadata["surface_pressure_physical_grid_id"] = fingerprint
    return field, metadata


def match_surface(stack, root, reports, product, dataset):
    if "surface_pressure" in dataset:
        return dataset
    matches = [row for row in reports if row.get("product") == "surface" and row.get("grid_file")
               and all(row[key] == product[key] for key in KEYS)]
    if len(matches) == 1:
        candidate = stack.enter_context(xr.open_dataset(root / matches[0]["grid_file"]))
        if "surface_pressure" in candidate:
            return candidate
    return None


def in_atmosphere(level_pa, surface_pa):
    return np.isfinite(surface_pa) & (surface_pa > 0) & (level_pa <= surface_pa)


class IsobaricMask:
    def __init__(self, dataset, surface=None):
        self.pressure = None
        self.lineage = {}
        if surface is None and "surface_pressure" in dataset:
            surface = dataset
        if surface is not None:
            field, self.lineage = surface_binding(dataset, surface)
            self.pressure = field.copy(data=units.Quantity(field.values, field.attrs["units"]).to("Pa").m)

    def apply(self, field):
        if "pressure" not in field.coords:
            kind = field.attrs.get("vertical_type")
            if kind not in {"isobaricInPa", "isobaricInhPa"}:
                return field
            level = field.attrs.get("vertical_level")
            if level is None:
                return field.where(False).assign_attrs(pressure_mask="pressure_level_unavailable")
            field = field.assign_coords(pressure=xr.DataArray(level, attrs={
                "units": "Pa" if kind == "isobaricInPa" else "hPa",
            }))
        pressure = field.pressure
        level_pa = units.Quantity(pressure.values, pressure.attrs.get("units", "hPa")).to("Pa").m
        if self.pressure is None:
            return field.where(False).assign_attrs(pressure_mask="surface_pressure_unavailable")
        level = pressure.copy(data=level_pa)
        # Preserve the original pressure labels for xarray alignment.
        level = xr.DataArray(level.data, dims=pressure.dims, coords={d: pressure[d] for d in pressure.dims})
        return field.where(in_atmosphere(level, self.pressure)).transpose(*field.dims).assign_attrs(
            pressure_mask="above_ground", **self.lineage)


def usable_points(table, *, raw=False):
    """Return the explicit raw view or abstain on legacy rows without terrain QC."""
    if "vertical_type" not in table or not table.vertical_type.eq("isobaricInhPa").any():
        return table
    table = table.copy()
    isobaric = table.vertical_type.eq("isobaricInhPa")
    if "pressure_mask" not in table:
        table.loc[isobaric, "pressure_mask"] = "surface_pressure_unavailable"
    if raw:
        if "raw_value" in table:
            table.loc[isobaric, "value"] = table.loc[isobaric, "raw_value"]
    else:
        table.loc[isobaric & ~table.pressure_mask.eq("above_ground"), "value"] = np.nan
    return table


def audit_pressure(root, reports, rows, extrema):
    """Screen point and extrema outputs while retaining the decoded NetCDF fields."""
    points_by_source = {}
    for row in rows:
        if row.get("vertical_type") == "isobaricInhPa":
            points_by_source.setdefault(row["source"], []).append(row)
    extrema_by_source = {}
    for row in extrema:
        if row.get("vertical_type") == "isobaricInhPa":
            extrema_by_source.setdefault(row["source"], []).append(row)
    for report in reports:
        samples = points_by_source.get(report.get("source"), ())
        peaks = extrema_by_source.get(report.get("source"), ())
        if not samples and not peaks:
            continue
        with ExitStack() as stack:
            ds = stack.enter_context(xr.open_dataset(root / report["grid_file"]))
            surface = match_surface(stack, root, reports, report, ds)
            try:
                mask = IsobaricMask(ds, surface)
            except ValueError as exc:
                report["pressure_mask_error"] = str(exc)
                mask = IsobaricMask(ds.drop_vars("surface_pressure", errors="ignore"))
            if mask.pressure is None:
                report["status"] = "partial"
                report.setdefault("pressure_mask_error", "Compatible surface pressure unavailable")
            report["pressure_mask"] = {"netcdf_values": "raw", "surface": mask.lineage, "levels": {}}
            sp = None if mask.pressure is None else mask.pressure.values
            for row in samples:
                y, x = row.pop("sample_grid_index")
                value = np.nan if sp is None else sp[y, x]
                state = ("surface_pressure_unavailable" if not np.isfinite(value) or value <= 0 else
                         "above_ground" if in_atmosphere(row["vertical_level"] * 100, value) else "below_ground")
                row.update(raw_value=row["value"], pressure_mask=state, surface_pressure_pa=value, **mask.lineage)
                if state != "above_ground":
                    row.update(value=np.nan, qc=state)
            for row in peaks:
                level = row["vertical_level"]
                field = ds[row["variable"]].sel(pressure=level)
                raw = np.isfinite(field.values)
                known = np.zeros(raw.shape, dtype=bool) if sp is None else np.isfinite(sp) & (sp > 0)
                values = mask.apply(field).values
                available = np.isfinite(values)
                total = int(raw.sum())
                dropped = int((raw & ~available).sum())
                report["pressure_mask"]["levels"].setdefault(row["variable"], {})[level] = {
                    "raw_finite": total, "usable": int(available.sum()), "masked_fraction": dropped / total if total else None,
                    "unknown_surface": int((raw & ~known).sum()),
                    "below_ground": int((raw & known & ~available).sum()),
                }
                for name in ("minimum", "maximum", "max_lat", "max_lon"):
                    row["raw_" + name] = row[name]
                    row[name] = np.nan
                if available.any():
                    y, x = np.unravel_index(np.nanargmax(values), values.shape)
                    row.update(minimum=float(np.nanmin(values)), maximum=float(values[y, x]),
                               max_lat=float(ds.latitude.values[y, x]), max_lon=float(ds.longitude.values[y, x]))
