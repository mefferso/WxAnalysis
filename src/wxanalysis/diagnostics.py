"""Projection-aware calculations on one native Lambert grid and valid time."""

from functools import cached_property

import metpy.calc as mp
import numpy as np
import xarray as xr
from metpy.units import units
from pyproj import CRS, Proj, Transformer

from .precip_qc import ALL_ACCUMULATIONS, WATER_UNITS, usable_grid
from .isobaric import IsobaricMask


def quantity(field, target):
    # Earlier WxAnalysis NetCDF serialization lost the pressure coordinate attrs.
    unit = field.attrs.get("units", "hPa" if field.name == "pressure" else None)
    if unit is None:
        raise ValueError(f"No units for {field.name}")
    return units.Quantity(field.values, unit).to(target)


class NativeDiagnostics:
    """Use the grid's directional axes and map scale, with no horizontal regridding."""

    def __init__(self, dataset, surface_pressure=None):
        self.ds = dataset
        self.mask = IsobaricMask(dataset, surface_pressure)
        self.surface_pressure = self.mask.pressure
        self.surface_lineage = self.mask.lineage

    @cached_property
    def geometry(self):
        crs = CRS.from_cf(self.ds.crs.attrs)
        if self.ds.crs.attrs.get("grid_mapping_name") != "lambert_conformal_conic":
            raise ValueError("Diagnostics require a supported Lambert conformal native grid")
        lon, lat = self.ds.longitude.values, self.ds.latitude.values
        if min(lon.shape) < 3:
            raise ValueError("At least three grid cells along each axis are required")
        project = Transformer.from_crs(crs.geodetic_crs, crs, always_xy=True)
        x, y = project.transform(lon, lat)
        dx, dy = np.diff(x, axis=-1), np.diff(y, axis=-2)
        # ecCodes lat/lon location precision can introduce small projection residuals.
        sx, sy = float(np.median(dx)), float(np.median(dy))
        if (sx == 0 or sy == 0 or not np.allclose(dx, sx, atol=2, rtol=1e-3)
                or not np.allclose(dy, sy, atol=2, rtol=1e-3)
                or np.max(np.abs(np.diff(x, axis=-2))) > 2
                or np.max(np.abs(np.diff(y, axis=-1))) > 2):
            raise ValueError("Coordinates are not a regular projected Lambert grid")
        factors = Proj(crs).get_factors(lon, lat)
        return {
            "dx": sx * units.m, "dy": sy * units.m,
            "parallel_scale": factors.parallel_scale * units.dimensionless,
            "meridional_scale": factors.meridional_scale * units.dimensionless,
        }, np.deg2rad(factors.meridian_convergence)

    def field(self, name, unit):
        field = self.ds[name]
        if "pressure" in field.dims and self.surface_pressure is None:
            raise ValueError("Surface pressure is required to mask subterranean isobars")
        return quantity(self.mask.apply(field), unit)

    def winds(self, u_name="u", v_name="v", *, orientation="grid_relative"):
        if self.ds[u_name].dims != self.ds[v_name].dims:
            raise ValueError("Wind components must share dimensions")
        u, v = self.field(u_name, "m/s"), self.field(v_name, "m/s")
        native = self.ds[u_name].attrs.get("wind_orientation")
        if native not in {"grid_relative", "earth_relative"} or native != self.ds[v_name].attrs.get("wind_orientation"):
            raise ValueError("Wind components must share a known orientation")
        if orientation not in {"grid_relative", "earth_relative"}:
            raise ValueError("Unknown requested wind orientation")
        if native == orientation:
            return u, v
        _, gamma = self.geometry
        if orientation == "earth_relative":
            gamma = -gamma
        return u * np.cos(gamma) - v * np.sin(gamma), u * np.sin(gamma) + v * np.cos(gamma)

    def result(self, values, template, name, inputs, method, *, edge_width=0):
        field = self.ds[template]
        magnitude = np.array(values.magnitude, dtype=float, copy=True)
        if edge_width:
            magnitude[..., :edge_width, :] = np.nan
            magnitude[..., -edge_width:, :] = np.nan
            magnitude[..., :, :edge_width] = np.nan
            magnitude[..., :, -edge_width:] = np.nan
        humidity_meta = {}
        if "specific_humidity" in inputs or "relative_humidity" in inputs:
            humidity_meta = ({"humidity_source": "NOAA native SPFH", "humidity_phase": "not_applicable"}
                             if "specific_humidity" in inputs else
                             {"humidity_source": "derived from NOAA RH and temperature", "humidity_phase": "liquid"})
        return xr.DataArray(
            magnitude, coords=field.coords, dims=field.dims, name=name,
            attrs={"units": str(values.units), "method": method, "derived": 1, "grid_mapping": "crs",
                   "source_parameters": ",".join(inputs), **self.surface_lineage, **humidity_meta,
                   **{key: self.ds.attrs[key] for key in
                      ("model", "initialization", "valid_time", "source") if key in self.ds.attrs}},
        )

    @cached_property
    def pressure(self):
        return quantity(self.ds.pressure, "hPa")[:, None, None]

    @cached_property
    def humidity(self):
        """Native q where present, otherwise derive it from RH and T over liquid water."""
        if "specific_humidity" in self.ds:
            return self.field("specific_humidity", "dimensionless"), ("specific_humidity",)
        mixing = mp.mixing_ratio_from_relative_humidity(
            self.pressure, self.field("temperature", "K"), self.field("relative_humidity", "dimensionless"),
            phase="liquid",
        )
        return mp.specific_humidity_from_mixing_ratio(mixing), ("temperature", "relative_humidity")

    @cached_property
    def theta_e(self):
        q, moisture_sources = self.humidity
        t = self.field("temperature", "K")
        e = mp.vapor_pressure(self.pressure, mp.mixing_ratio_from_specific_humidity(q))
        e = units.Quantity(np.where(e.magnitude > 0, e.magnitude, np.nan), e.units)
        dew = mp.dewpoint(e)
        theta_e = mp.equivalent_potential_temperature(self.pressure, t, dew)
        theta = mp.potential_temperature(self.pressure, t)
        theta_e = np.where(q.m == 0, theta.m, theta_e.m) * units.K
        return theta_e, tuple(
            dict.fromkeys(("temperature", *moisture_sources))
        )

    def thermodynamics(self):
        """Return canonical isobaric thermodynamic fields with input provenance."""
        temperature = self.field("temperature", "K")
        q, moisture_sources = self.humidity
        ratio = mp.mixing_ratio_from_specific_humidity(q)
        vapor = mp.vapor_pressure(self.pressure, ratio)
        vapor = units.Quantity(np.where(vapor.magnitude > 0, vapor.magnitude, np.nan), vapor.units)
        theta_e, _ = self.theta_e
        values = {
            "potential_temperature": mp.potential_temperature(self.pressure, temperature),
            "equivalent_potential_temperature": theta_e,
            "virtual_temperature": mp.virtual_temperature(temperature, ratio),
            "specific_humidity": q,
            "mixing_ratio": ratio,
            "dewpoint": mp.dewpoint(vapor).to("K"),
        }
        return xr.Dataset({name: self.result(value, "temperature", name,
                                             ("temperature", "pressure", "surface_pressure", *moisture_sources),
                                             "MetPy isobaric thermodynamics with below-ground masking")
                           for name, value in values.items()})

    def calculate(self, name):
        geometry, _ = self.geometry
        u, v = self.winds()
        inputs = ("u", "v", "surface_pressure")
        method = "MetPy projection-correct finite differences with pyproj native Lambert map scales"
        if name in {"divergence", "convergence"}:
            value = mp.divergence(u, v, **geometry)
            if name == "convergence":
                value = -value
        elif name in {"vorticity", "absolute_vorticity", "vorticity_advection"}:
            relative = mp.vorticity(u, v, **geometry)
            if name == "vorticity":
                value = relative
            else:
                absolute = relative + mp.coriolis_parameter(self.ds.latitude.values * units.degree)
                if name == "absolute_vorticity":
                    value = absolute
                else:
                    value = mp.advection(absolute, u=u, v=v, **geometry)
        elif name == "temperature_advection":
            inputs += ("temperature",)
            value = mp.advection(self.field("temperature", "K"), u=u, v=v, **geometry)
        elif name == "theta_e_advection":
            theta, sources = self.theta_e
            inputs += sources
            value = mp.advection(theta, u=u, v=v, **geometry)
        elif name == "moisture_flux_convergence":
            q, sources = self.humidity
            inputs += sources
            # Horizontal tendency of specific humidity from convergence of q times wind.
            value = -mp.divergence(q * u, q * v, **geometry)
        else:
            raise ValueError(f"Unsupported diagnostic {name}")
        if name.endswith("_advection"):
            method += "; tendency -V dot gradient, positive adds the advected quantity at this pressure level"
        if name == "moisture_flux_convergence":
            method += "; single-pressure-level horizontal specific humidity flux convergence, -div(q V)"
        margin = 2 if name == "vorticity_advection" else 1
        return self.result(value, "u", name, inputs, method, edge_width=margin)

    def layer_moisture_transport(self, bottom_hpa, top_hpa, *, allow_partial=False):
        """Integrate qV dp/g over supported intervals, without terrain extrapolation."""
        levels = quantity(self.ds.pressure, "hPa").magnitude
        if (not np.isfinite([bottom_hpa, top_hpa]).all() or bottom_hpa <= top_hpa
                or np.any(np.diff(levels) >= 0) or not levels[-1] <= top_hpa < levels[0]):
            raise ValueError("Expected a descending pressure grid bracketing the layer top")
        if not allow_partial and bottom_hpa > levels[0]:
            raise ValueError("The pressure grid does not bracket the requested layer bottom")
        q, sources = self.humidity
        winds = self.winds(orientation="earth_relative")
        # The intervals are clipped in pressure and the enclosing samples must both be usable.
        high, low = levels[:-1], levels[1:]
        lower = np.minimum(high, bottom_hpa)
        upper = np.maximum(low, top_hpa)
        use = lower > upper
        lower, upper, high, low = (arr[use, None, None] for arr in (lower, upper, high, low))
        i = np.flatnonzero(use)
        u, v = ((q * wind).to("m/s").m for wind in winds)
        supported = np.isfinite([u[i], u[i + 1], v[i], v[i + 1]]).all(axis=0)
        depth = np.sum(np.where(supported, lower - upper, 0), axis=0)
        at_top = np.any(supported & (upper == top_hpa), axis=0)
        bottom = np.max(np.where(supported, lower, -np.inf), axis=0)
        coherent = at_top & (depth > 0) & np.isclose(depth, bottom - top_hpa)
        if not allow_partial:
            coherent &= np.isclose(bottom, bottom_hpa)
        template = self.ds.isel(pressure=0, drop=True).drop_vars("surface_pressure", errors="ignore")
        transport = NativeDiagnostics(template)
        transport.surface_lineage = self.surface_lineage
        output = {}
        for name, flux in zip(("eastward", "northward"), (u, v), strict=True):
            gradient = (flux[i] - flux[i + 1]) / (high - low)
            mean = flux[i + 1] + gradient * (0.5 * (lower + upper) - low)
            value = np.sum(np.where(supported, mean * (lower - upper), 0), axis=0) * 100 / 9.80665
            output[name] = transport.result(
                np.where(coherent, value, np.nan) * units("kg/m/s"), "u", f"{name}_moisture_transport",
                ("u", "v", "surface_pressure", *sources),
                f"Piecewise linear qV dp/g, requested {bottom_hpa}–{top_hpa} hPa, no extrapolation",
            )
        output["effective_bottom_pressure"] = template.u.copy(data=np.where(coherent, bottom, np.nan))
        output["effective_bottom_pressure"].attrs = {"units": "hPa"}
        output["sampled_layer_fraction"] = template.u.copy(
            data=np.where(coherent, depth / (bottom_hpa - top_hpa), np.nan))
        output["sampled_layer_fraction"].attrs = {"units": "1"}
        return xr.Dataset(output)


def precipitation_window_mean_rate(accumulation):
    """Water-equivalent average mm/h over the field's explicit GRIB window."""
    from datetime import datetime

    if (accumulation.attrs.get("parameter") not in ALL_ACCUMULATIONS
            or accumulation.attrs.get("units") not in WATER_UNITS):
        raise ValueError("Expected a QPF accumulation in water-equivalent units")
    if accumulation.attrs.get("ensemble_statistic"):
        raise ValueError("A derived rate requires verified compatible accumulation definitions")
    try:
        start = datetime.fromisoformat(accumulation.attrs["interval_start"])
        end = datetime.fromisoformat(accumulation.attrs["interval_end"])
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError("Expected explicit ISO precipitation interval bounds") from exc
    hours = (end - start).total_seconds() / 3600
    if hours <= 0:
        raise ValueError("Expected a positive accumulation interval")
    water = accumulation.where(usable_grid(accumulation))
    value = accumulation.copy(data=np.where(water >= 0, water / hours, np.nan))
    value.attrs.update(parameter="precipitation_window_mean_rate", units="mm/h", derived=1,
                       source_parameters=accumulation.attrs["parameter"], method="Water-equivalent accumulated mass divided by hours")
    return value.rename("precipitation_window_mean_rate")
