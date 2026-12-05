"""Summarize the December 6 comparison from an extracted WxAnalysis artifact."""

import argparse
from pathlib import Path
import re

import numpy as np
import pandas as pd
import xarray as xr

from wxanalysis.diagnostics import NativeDiagnostics


def subset(ds, bounds):
    w, s, e, n = bounds
    return (ds.longitude >= w) & (ds.longitude <= e) & (ds.latitude >= s) & (ds.latitude <= n)


def stat(field, mask, operation="mean"):
    values = field.where(mask).values
    values = values[np.isfinite(values)]
    if not len(values):
        return None
    return float(getattr(np, operation)(values))


def diagnose(grid, surface, previous=None):
    box = subset(grid, (-91.55, 30.30, -89.95, 31.50))
    upstream = subset(surface, (-94, 28, -91.55, 31.50))
    echoes = surface.reflectivity
    # Report coverage on each model's native grid, preserving resolution differences.
    quiet = box & (echoes < 20)
    engine = NativeDiagnostics(grid, surface.surface_pressure)
    convergence = engine.calculate("convergence")
    moisture = engine.calculate("moisture_flux_convergence")
    theta_e = engine.calculate("theta_e_advection")
    vorticity_advection = engine.calculate("vorticity_advection")
    u, v = engine.winds()
    speed = grid.u.copy(data=np.hypot(u.magnitude, v.magnitude)) * 1.94384
    box_pixels = echoes.where(box)
    peak = stat(echoes, box, "max")
    rate = (box_pixels >= 35).where(box_pixels.notnull())
    row = {
        "model": grid.attrs["model"], "initialization": grid.attrs["initialization"],
        "valid_time": grid.attrs["valid_time"], "lead_hour": grid.attrs["lead_hour"],
        "corridor_max_dbz": peak, "corridor_fraction_ge_35dbz": float(rate.mean()),
        "upstream_max_dbz": stat(echoes, upstream, "max"),
        "corridor_fraction_below_20dbz": float(quiet.sum() / box.sum()),
        "quiet_cape_jkg": stat(surface.surface_cape, quiet),
        "quiet_cin_jkg": stat(surface.surface_cin, quiet),
        "quiet_925_wind_kt": stat(speed.sel(pressure=925), quiet),
        "quiet_925_convergence_per_1e5s": stat(convergence.sel(pressure=925) * 1e5, quiet),
        "quiet_925_qflux_convergence_per_1e6s": stat(moisture.sel(pressure=925) * 1e6, quiet),
        "quiet_925_theta_e_advection_k_hour": stat(theta_e.sel(pressure=925) * 3600, quiet),
        "quiet_250_divergence_per_1e5s": stat(-convergence.sel(pressure=250) * 1e5, quiet),
        "quiet_250_minus_500_vort_adv_per_1e9s2": stat(
            (vorticity_advection.sel(pressure=250) - vorticity_advection.sel(pressure=500)) * 1e9, quiet,
        ),
    }
    for key, unit in (("omega", "pa_per_s"), ("vertical_velocity", "m_per_s")):
        if key in grid:
            row[f"quiet_700_{key}_{unit}"] = stat(
                grid[key].sel(pressure=700).where(surface.surface_pressure >= 70000), quiet,
            )
    if previous is not None:
        hrs = (grid.time.values - previous.time.values) / np.timedelta64(1, "h")
        if hrs <= 0 or grid.forecast_reference_time != previous.forecast_reference_time:
            raise ValueError("Height tendency needs the same cycle and a later valid time")
        for coord in ("latitude", "longitude"):
            if not grid[coord].variable.equals(previous[coord].variable):
                raise ValueError("Height tendency grids do not align")
        tendency = (grid.height.sel(pressure=500) - previous.height.sel(pressure=500)) / float(hrs)
        row["quiet_500_height_tendency_gpm_hour"] = stat(tendency, quiet)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("artifact", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = []
    previous = {}
    for path in sorted((args.artifact / "grids").glob("*.nc")):
        if not re.search(r"-f\d{3}\.nc$", path.name):
            continue
        with xr.open_dataset(path) as grid:
            sidecar = path.with_name(path.stem + "-surface.nc")
            if sidecar.exists():
                with xr.open_dataset(sidecar) as surface:
                    row = diagnose(grid, surface, previous.get(grid.attrs["model"]))
            else:
                row = diagnose(grid, grid, previous.get(grid.attrs["model"]))
            rows.append(row)
            previous[row["model"]] = grid[["height"]].sel(pressure=[500]).load()
    pd.DataFrame(rows).to_csv(args.output, index=False, float_format="%.5g")


if __name__ == "__main__":
    main()
