import metpy.calc as mp
import numpy as np
import pytest
import xarray as xr
from metpy.units import units

from test_phase2 import lambert
from wxanalysis.diagnostics import NativeDiagnostics


def test_projection_frontogenesis_and_q_vector_stencils():
    ds, scale = lambert()
    diag = NativeDiagnostics(ds)
    value = diag.calculate("frontogenesis").values[0, 4, 4]
    theta_gradient = (1000 / 925) ** (2 / 7) * 1e-4 * scale[4, 4]
    assert value == pytest.approx(-theta_gradient * scale[4, 4] ** 2 * 1e-4, rel=1e-4)
    ds["height"] = xr.full_like(ds.u, 760).assign_attrs(units="gpm")
    outputs = NativeDiagnostics(ds).q_vectors()
    for name in outputs:
        assert outputs[name].values[0, 4, 4] == pytest.approx(0, abs=1e-15)
        assert np.isnan(outputs[name].values[0, 1, :]).all()


def layered():
    ds, _ = lambert()
    ds = xr.concat([ds] * 3, dim="pressure", data_vars=["u", "v", "temperature"],
                   coords="minimal", compat="override").assign_coords(pressure=[1000, 850, 700])
    ds.pressure.attrs["units"] = "hPa"
    ds.u.values[:] = 10
    ds["omega"] = xr.full_like(ds.u, -.5).assign_attrs(units="Pa/s")
    ds["specific_humidity"] = xr.full_like(ds.u, .012).assign_attrs(units="1")
    ds["height"] = xr.full_like(ds.u, 0).assign_attrs(units="gpm")
    ds.height.values[:] = np.array([120, 1500, 3000])[:, None, None]
    return ds


def test_isentropic_transport_and_vertical_flux_respect_terrain_and_gaps():
    ds = layered()
    theta = np.array([290, 300, 310])[:, None, None]
    ds.temperature.values[:] = mp.temperature_from_potential_temperature(
        ds.pressure.values[:, None, None] * units.hPa, theta * units.K).m
    ds.surface_pressure.values[5, 5] = 94000
    ds.temperature.values[1, 6, 6] = np.nan
    ds.temperature.values[0, 6, 7] = np.nan
    out = NativeDiagnostics(ds).isentropic_ascent(295)
    assert out.isentropic_pressure.values[4, 4] == pytest.approx(np.sqrt(100000 * 85000))
    assert out.isentropic_ascent.values[3, 3] == pytest.approx(0)
    assert out.isentropic_vapor_transport_grid_x.values[4, 4] == pytest.approx(.12)
    assert np.isnan(out.isentropic_pressure.values[5, 5])
    assert np.isnan(out.isentropic_pressure.values[6, 6])
    assert np.isnan(NativeDiagnostics(ds).isentropic_ascent(305).isentropic_pressure.values[6, 7])
    flux = NativeDiagnostics(ds).vertical_moisture_flux("pressure")
    assert flux.values[1, 3, 3] == pytest.approx(.012 * .5 / 9.80665)
    assert np.isnan(flux.values[0, 5, 5])
    assert np.isnan(NativeDiagnostics(ds).pressure_lapse_rate(1000, 850).values[5, 5])
    ds.temperature.attrs["valid_time"] = "other cycle"
    with pytest.raises(ValueError, match="valid_time"):
        NativeDiagnostics(ds).isentropic_ascent(295)


def test_q_vector_with_analytic_quadratic_height():
    ds, scale = lambert()
    axis = np.linspace(-10000., 10000., 9)
    x, y = np.meshgrid(axis, axis)
    curvature = 2.5e-7
    ds["height"] = (ds.u.dims, (750 + curvature * x * y)[None, ...], {"units": "gpm"})
    q = NativeDiagnostics(ds).q_vectors()
    f0 = 2 * 7.292115e-5 * np.sin(np.deg2rad(ds.latitude.values[4, 4]))
    expected = 287.04749 / 92500 * 9.80665 / f0 * curvature * scale[4, 4] ** 3 * 1e-4
    assert q.q_vector_grid_x.values[0, 4, 4] == pytest.approx(expected, rel=0.001)
    assert q.q_vector_grid_y.values[0, 4, 4] == pytest.approx(0, abs=3e-14)
