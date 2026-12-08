"""Projection-aware calculations on one native Lambert grid and valid time."""

from functools import cached_property

import metpy.calc as mp
import numpy as np
import xarray as xr
from metpy.constants import Rd, g
from metpy.units import units
from pyproj import CRS, Proj, Transformer

from .precip_qc import ALL_ACCUMULATIONS, WATER_UNITS, usable_grid
from .isobaric import IsobaricMask, KEYS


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
        for key in (*KEYS, "physical_grid_id"):
            if key in field.attrs and field.attrs[key] != self.ds.attrs.get(key):
                raise ValueError(f"{name} has incompatible {key} provenance")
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

    def _smooth(self, field, sigma_km):
        if sigma_km is None:
            return field
        from scipy.ndimage import gaussian_filter

        if not np.isfinite(sigma_km) or sigma_km <= 0:
            raise ValueError("Smoothing sigma must be positive km")
        geometry, _ = self.geometry
        sigma = [1000 * sigma_km / abs(geometry[key].to("m").m) for key in ("dy", "dx")]
        radius = tuple(int(np.ceil(3 * scale)) for scale in sigma)
        if any(2 * r + 1 > n for r, n in zip(radius, field.shape[-2:], strict=True)):
            raise ValueError("Projected domain is too small for the requested Gaussian support")
        values = field.m
        finite = np.isfinite(values)
        weights = gaussian_filter(finite.astype(float), sigma, axes=(-2, -1), radius=radius, mode="constant")
        smooth = gaussian_filter(np.where(finite, values, 0.), sigma, axes=(-2, -1), radius=radius, mode="constant")
        return np.where(weights >= 1 - 8 * np.finfo(float).eps, smooth, np.nan) * field.units

    def calculate(self, name, *, smooth_km=None):
        if smooth_km is not None and name != "frontogenesis":
            raise ValueError("Smoothing is implemented for frontogenesis and Q vectors")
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
        elif name == "frontogenesis":
            inputs += ("temperature",)
            theta = mp.potential_temperature(self.pressure, self.field("temperature", "K"))
            theta, u, v = (self._smooth(field, smooth_km) for field in (theta, u, v))
            value = mp.frontogenesis(theta, u, v, **geometry).to("K/m/s")
            method += "; Petterssen 2-D kinematic frontogenesis, positive strengthens the theta gradient"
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
        return self.result(value, "u", name, inputs, method, edge_width=margin).assign_attrs(
            smoothing_sigma_projected_km=smooth_km or 0, smoothing="Gaussian inputs, 3 sigma, complete support" if smooth_km else "none")

    def q_vectors(self, *, smooth_km=None, include_geostrophic_wind=False):
        """Unnormalized Q-vector forcing from geopotential-height geostrophic wind."""
        geometry, _ = self.geometry
        lat = self.ds.latitude.values * units.degree
        if np.any(np.abs(lat.m) < 10):
            raise ValueError("Geostrophic forcing requires latitudes at least 10 degrees from the equator")
        z = self._smooth(self.field("height", "m"), smooth_km)
        u, v = mp.geostrophic_wind(z, latitude=lat, **geometry)
        temp = self._smooth(self.field("temperature", "K"), smooth_km)
        qx, qy = mp.q_vector(u, v, temp, self.pressure.to("Pa"), **geometry)
        convergence = -mp.divergence(qx, qy, **geometry)
        inputs = ("height", "temperature", "surface_pressure")
        method = "MetPy Lambert finite differences; geostrophic wind; Q = -(Rd/p) grad(Vg) dot grad(T)"
        fields = [
            ("q_vector_grid_x", qx, 2, "positive along projected x"),
            ("q_vector_grid_y", qy, 2, "positive along projected y"),
            ("q_vector_convergence", convergence, 3, "positive is -div(Q), consistent with QG ascent forcing"),
        ]
        if include_geostrophic_wind:
            fields.append(("qg_geostrophic_wind_speed", np.hypot(u, v), 1,
                           "check Rossby scale and speed against actual wind before interpreting QG forcing"))
        return xr.Dataset({
            name: self.result(value, "temperature", name, inputs, method + "; " + definition,
                              edge_width=edge).assign_attrs(
                                  smoothing_sigma_projected_km=smooth_km or 0,
                                  smoothing="Gaussian inputs, 3 sigma, complete support" if smooth_km else "none")
            for name, value, edge, definition in fields
        })

    def vertical_moisture_flux(self, coordinate):
        """Upward vapor mass flux per unit horizontal area at native pressure samples."""
        q, sources = self.humidity
        if coordinate == "pressure":
            field = self.field("omega", "Pa/s")
            flux = -q * field / g
            method = "Hydrostatic pressure-coordinate vertical vapor flux -q omega/g; positive upward"
            inputs = ("omega",)
        elif coordinate == "geometric":
            w = self.field("vertical_velocity", "m/s")
            tv = mp.virtual_temperature(self.field("temperature", "K"),
                                        mp.mixing_ratio_from_specific_humidity(q))
            flux = self.pressure / (Rd * tv) * q * w
            method = "Geometric Eulerian vertical vapor mass flux rho q w; positive upward"
            inputs = ("vertical_velocity", "temperature")
        else:
            raise ValueError("Expected pressure or geometric vertical-motion coordinate")
        name = f"vertical_moisture_flux_{coordinate}"
        return self.result(flux.to("kg/m**2/s"), "temperature", name,
                           (*dict.fromkeys((*inputs, *sources)), "surface_pressure"), method)

    def isentropic_ascent(self, theta_k):
        """Interpolate unique stable crossings and diagnose steady adiabatic ascent."""
        if not np.isfinite(theta_k) or theta_k <= 0:
            raise ValueError("Isentropic target must be a positive finite temperature in K")
        geometry, _ = self.geometry
        pressure = self.pressure.to("Pa")
        if pressure.shape[0] < 2 or np.any(np.diff(pressure.m, axis=0) >= 0):
            raise ValueError("Isentropic interpolation requires descending pressure levels")
        t = self.field("temperature", "K")
        theta = mp.potential_temperature(pressure, t).m
        finite = np.isfinite(theta)
        # A missing above-ground level could hide another crossing.
        expected = pressure.m <= self.surface_pressure.values
        gap = np.any(expected & ~finite, axis=0)
        low, high = theta[:-1], theta[1:]
        up = (low <= theta_k) & (theta_k < high)
        down = (high <= theta_k) & (theta_k < low)
        plateau = ((low == theta_k) & (high == theta_k)).any(axis=0)
        use = (up.sum(axis=0) == 1) & (down.sum(axis=0) == 0) & ~gap & ~plateau
        index = np.argmax(up, axis=0)[None, ...]
        take = lambda values, levels=0: np.take_along_axis(values, index + levels, axis=0)[0]
        lower, upper = take(theta), take(theta, 1)
        fraction = (theta_k - lower) / np.where(use, upper - lower, np.nan)
        p = np.exp(np.log(pressure.m[index[0], 0, 0]) + fraction *
                   np.log(pressure.m[index[0] + 1, 0, 0] / pressure.m[index[0], 0, 0])) * units.Pa

        def project(values):
            lower, upper = take(values.m), take(values.m, 1)
            return (lower + fraction * (upper - lower)) * values.units

        u, v = map(project, self.winds())
        dx, dy = mp.geospatial_gradient(p, **geometry)
        ascent = -(u * dx + v * dy)
        template = NativeDiagnostics(self.ds.isel(pressure=0, drop=True))
        template.surface_lineage = self.surface_lineage
        method = ("Unique stable theta crossing; linear interpolation in theta, pressure in log(p); "
                  "steady adiabatic estimate -V dot grad(p) on theta, positive toward lower pressure")
        inputs = ("temperature", "u", "v", "surface_pressure")
        output = {
            "isentropic_pressure": (p, 0),
            "isentropic_ascent": (ascent.to("Pa/s"), 1),

        }
        result = {name: template.result(value, "temperature", name, inputs, method, edge_width=edge)
                  .assign_attrs(isentropic_level_k=theta_k) for name, (value, edge) in output.items()}
        if not {"relative_humidity", "specific_humidity"} & set(self.ds):
            return xr.Dataset(result, attrs={"isentropic_moisture_status": "humidity_input_unavailable"})
        q, sources = self.humidity
        q = project(q)
        for name, value in {"isentropic_specific_humidity": q,
                            "isentropic_vapor_transport_grid_x": (q * u).to("m/s"),
                            "isentropic_vapor_transport_grid_y": (q * v).to("m/s")}.items():
            result[name] = template.result(value, "temperature", name, tuple(dict.fromkeys((*inputs, *sources))),
                                           method).assign_attrs(isentropic_level_k=theta_k)
        return xr.Dataset(result)

    def pressure_lapse_rate(self, bottom_hpa, top_hpa):
        """Compute a two-surface environmental lapse rate with terrain screening."""
        if bottom_hpa <= top_hpa:
            raise ValueError("Lapse rate requires bottom pressure greater than top pressure")
        levels = self.pressure.to("hPa").m[:, 0, 0]
        if not {bottom_hpa, top_hpa} <= set(levels):
            raise ValueError("Both lapse-rate pressure surfaces must be sampled")
        lower, upper = [int(np.flatnonzero(levels == level)[0]) for level in (bottom_hpa, top_hpa)]
        t, z = self.field("temperature", "K"), self.field("height", "km")
        depth = z[upper] - z[lower]
        safe_depth = np.where(depth.m > 0, depth.m, np.nan) * units.km
        rate = (t[lower] - t[upper]) / safe_depth
        template = NativeDiagnostics(self.ds.isel(pressure=lower, drop=True))
        template.surface_lineage = self.surface_lineage
        return template.result(rate, "temperature", "pressure_lapse_rate",
                               ("temperature", "height", "surface_pressure"),
                               "Two-surface environmental lapse rate (Tbottom–Ttop)/(ztop–zbottom)").assign_attrs(
                                   layer_bottom_hpa=bottom_hpa, layer_top_hpa=top_hpa)

    def native_effective_shear_magnitude(self):
        """Magnitude of the verified RRFS native effective bulk shear components."""
        names = ("effective_bulk_shear_u_native", "effective_bulk_shear_v_native")
        a, b = (self.ds[name] for name in names)
        if (self.ds.attrs.get("model") != "rrfs" or a.dims != ("y", "x") or b.dims != a.dims
                or not a.attrs.get("native_grid_id") or a.attrs["native_grid_id"] != b.attrs.get("native_grid_id")
                or a.attrs.get("wind_orientation") not in {"earth_relative", "grid_relative"}
                or a.attrs["wind_orientation"] != b.attrs.get("wind_orientation")
                or not a.attrs.get("source") or a.attrs["source"] != b.attrs.get("source")):
            raise ValueError("Effective shear magnitude requires a collocated, consistently oriented RRFS vector")
        u, v = (self.field(name, "kt") for name in names)
        value = np.hypot(u, v)
        return self.result(value, names[0], "effective_bulk_shear_native_magnitude", names,
                           "Vector magnitude of native RRFS NCEP UESH and VESH effective bulk shear, knots")

    def freezing_levels(self):
        """Return freezing crossings within the sampled above-ground pressure profile."""
        p = self.pressure.to("Pa").m
        if p.shape[0] < 2 or np.any(np.diff(p, axis=0) >= 0):
            raise ValueError("Freezing levels require descending pressure samples")
        t = self.field("temperature", "degC").m
        z = self.field("height", "m").m
        sp = self.surface_pressure.values
        expected = np.isfinite(sp) & (sp > 0) & (p <= sp)
        finite = np.isfinite(t) & np.isfinite(z)
        pair = finite[:-1] & finite[1:]
        depth = z[1:] - z[:-1]
        complete = (np.sum(expected, axis=0) >= 2) & ~np.any(expected & ~finite, axis=0)
        complete &= ~np.any(pair & (depth <= 0), axis=0)
        plateau = pair & (t[:-1] == 0) & (t[1:] == 0)
        complete &= ~plateau.any(axis=0)
        crossing = pair & ((t[:-1] < 0) & (t[1:] > 0) | (t[:-1] > 0) & (t[1:] < 0))
        fraction = -t[:-1] / np.where(crossing, t[1:] - t[:-1], np.nan)
        crossings = np.where(crossing, z[:-1] + fraction * depth, np.nan)
        contacts = finite & (t == 0)
        exact_crossing = np.zeros_like(contacts)
        exact_crossing[1:-1] = contacts[1:-1] & (t[:-2] * t[2:] < 0)
        exact = np.where(exact_crossing, z, np.nan)
        warm = ((t > 0) | ~expected).all(axis=0)
        cold = ((t < 0) | ~expected).all(axis=0)
        samples = np.concatenate((crossings, exact), axis=0)
        count = np.isfinite(samples).sum(axis=0)
        lowest = np.where(np.isfinite(samples), samples, np.inf).min(axis=0)
        highest = np.where(np.isfinite(samples), samples, -np.inf).max(axis=0)
        method = ("Adjacent-sample 0 C crossings, linear in geopotential height; "
                  "isolated zero transitions counted once; tangencies reported separately")
        template = NativeDiagnostics(self.ds.isel(pressure=0, drop=True))
        template.surface_lineage = self.surface_lineage
        values = {
            "freezing_zero_contact_count": np.where(complete, contacts.sum(axis=0), np.nan) * units.dimensionless,
            "freezing_column_phase": np.where(complete, warm.astype(int) - cold.astype(int), np.nan) * units.dimensionless,
            "freezing_crossing_count": np.where(complete, count, np.nan) * units.dimensionless,
            "freezing_crossing_lowest_msl": np.where(complete & (count > 0), lowest, np.nan) * units.m,
            "freezing_crossing_highest_msl": np.where(complete & (count > 0), highest, np.nan) * units.m,
        }
        result = xr.Dataset({
            name: template.result(value, "temperature", name, ("temperature", "height", "surface_pressure"), method)
            for name, value in values.items()
        })
        result.freezing_column_phase.attrs["definition"] = "1 all warm; -1 all cold; 0 mixed or exactly freezing"
        return result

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
