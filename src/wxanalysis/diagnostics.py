"""Projection-aware calculations on one native Lambert grid and valid time."""

from functools import cached_property

import metpy.calc as mp
import numpy as np
import xarray as xr
from metpy.units import units
from pyproj import CRS, Proj, Transformer

from .precip_qc import ALL_ACCUMULATIONS, WATER_UNITS, usable_grid
from .provenance import physical_grid_id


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
        self.surface_pressure = None
        self.surface_lineage = {}
        if surface_pressure is not None:
            self._bind_surface(surface_pressure)

    def _bind_surface(self, surface):
        if isinstance(surface, xr.Dataset):
            field = surface["surface_pressure"]
            lineage = surface.attrs
            fingerprint = physical_grid_id(surface)
        else:
            field = surface
            lineage = field.attrs
            fingerprint = lineage.get("physical_grid_id")
        for name in ("latitude", "longitude", "time", "forecast_reference_time"):
            if name not in field.coords or not field[name].variable.equals(self.ds[name].variable):
                raise ValueError(f"Surface pressure and native grid differ in {name}")
        if field.name != "surface_pressure" or field.dims != ("y", "x"):
            raise ValueError("Expected native 2-D surface pressure")
        for name in ("model", "initialization", "valid_time"):
            if not self.ds.attrs.get(name) or lineage.get(name) != self.ds.attrs[name]:
                raise ValueError(f"Surface pressure provenance differs or lacks {name}")
        if not fingerprint or fingerprint != physical_grid_id(self.ds):
            raise ValueError("Surface pressure physical grid fingerprint differs or is missing")
        self.surface_pressure = field
        self.surface_lineage = {"surface_pressure_" + name: lineage[name] for name in
                                ("model", "initialization", "valid_time", "product", "source") if name in lineage}
        self.surface_lineage["surface_pressure_physical_grid_id"] = fingerprint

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
        if "pressure" in field.dims:
            if self.surface_pressure is None:
                raise ValueError("Surface pressure is required to mask subterranean isobars")
            pressure = quantity(self.surface_pressure, "Pa").magnitude
            hpa = quantity(field.pressure, "hPa").magnitude
            field = field.where(xr.DataArray(hpa, dims="pressure") * 100 <=
                                xr.DataArray(pressure, dims=("y", "x")))
        return quantity(field, unit)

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
        return xr.DataArray(
            magnitude, coords=field.coords, dims=field.dims, name=name,
            attrs={"units": str(values.units), "method": method, "derived": 1, "grid_mapping": "crs",
                   "source_parameters": ",".join(inputs), **self.surface_lineage,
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
        return mp.equivalent_potential_temperature(self.pressure, t, dew), tuple(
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
        margin = 2 if name == "vorticity_advection" else 1
        return self.result(value, "u", name, inputs, method, edge_width=margin)

    def layer_moisture_transport(self, bottom_hpa, top_hpa):
        """Integrate q times earth-relative wind over a sampled pressure layer."""
        if bottom_hpa <= top_hpa:
            raise ValueError("Pressure layer must be specified bottom to top")
        levels = quantity(self.ds.pressure, "hPa").magnitude
        if bottom_hpa not in levels or top_hpa not in levels or np.any(np.diff(levels) >= 0):
            raise ValueError("Exact layer boundaries and descending pressure coordinates are required")
        use = (levels <= bottom_hpa) & (levels >= top_hpa)
        q, sources = self.humidity
        winds = self.winds(orientation="earth_relative")
        template = self.ds.isel(pressure=np.flatnonzero(use)[0], drop=True)
        transport = NativeDiagnostics(template)
        transport.surface_lineage = self.surface_lineage
        output = {}
        for name, wind in zip(("eastward", "northward"), winds, strict=True):
            plume = (q * wind).to("m/s").magnitude[use]
            transport_value = -np.trapezoid(plume, x=levels[use] * 100, axis=0) / 9.80665
            output[name] = transport.result(
                transport_value * units("kg/m/s"), "u", f"{name}_moisture_transport",
                ("u", "v", "surface_pressure", *sources),
                f"Trapezoidal integral of q times {name} wind dp/g, {bottom_hpa}–{top_hpa} hPa",
            )
        return xr.Dataset(output)


def precipitation_window_mean_rate(accumulation):
    """Water-equivalent average mm/h over the field's explicit GRIB window."""
    from datetime import datetime

    if (accumulation.attrs.get("parameter") not in ALL_ACCUMULATIONS
            or accumulation.attrs.get("units") not in WATER_UNITS):
        raise ValueError("Expected a QPF accumulation in water-equivalent units")
    if accumulation.attrs.get("ensemble_statistic"):
        raise ValueError("A derived rate requires verified compatible accumulation definitions")
    start = datetime.fromisoformat(accumulation.attrs["interval_start"])
    end = datetime.fromisoformat(accumulation.attrs["interval_end"])
    hours = (end - start).total_seconds() / 3600
    if hours <= 0:
        raise ValueError("Expected a positive accumulation interval")
    water = accumulation.where(usable_grid(accumulation))
    value = accumulation.copy(data=np.where(water >= 0, water / hours, np.nan))
    value.attrs.update(parameter="precipitation_window_mean_rate", units="mm/h", derived=1,
                       source_parameters=accumulation.attrs["parameter"], method="Water-equivalent accumulated mass divided by hours")
    return value.rename("precipitation_window_mean_rate")
