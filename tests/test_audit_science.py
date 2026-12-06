import numpy as np
import pytest
from scipy.integrate import quad
import xarray as xr

from test_phase2 import lambert
from wxanalysis.analysis import difference
from wxanalysis.diagnostics import NativeDiagnostics
from wxanalysis.isobaric import IsobaricMask
from wxanalysis.profiles import buoyancy_integrals, parcel_diagnostics, storm_kinematics
from wxanalysis.source import Record, select
from datetime import UTC, datetime


def test_pressure_mask_intersects_comparison_coverage_and_preserves_raw():
    left, _ = lambert()
    right = left.copy(deep=True)
    left.surface_pressure.values[4, :4] = 90000
    right.surface_pressure.values[4, 4:7] = np.nan
    right.temperature.values[:] -= 4
    result = difference(left, right, "temperature")
    assert np.isfinite(left.temperature).all()
    assert np.isnan(result.values[0, 4, :7]).all()
    assert result.values[0, 4, 7] == 4
    assert np.isnan(IsobaricMask(left.drop_vars("surface_pressure")).apply(left.temperature)).all()
    with pytest.raises(ValueError, match="model"):
        IsobaricMask(left, right.assign_attrs(model="rrfs"))


def test_positive_and_negative_work_with_two_lobes_and_observed_el():
    x = np.arange(7) * .1
    p = 100000 * np.exp(-x)
    b = [0, -2, 2, 0, -2, 2, -2]
    result = buoyancy_integrals(p, b, p[1])
    interpolated = lambda h: np.interp(h, x, b)
    expected = quad(lambda h: max(0, interpolated(h)), .15, .55, points=[.2, .3, .45, .5])[0] * 287.04749
    inhibition = quad(lambda h: min(0, interpolated(h)), 0, .15, points=[.1])[0] * 287.04749
    assert result["cape_j_kg"] == pytest.approx(expected)
    assert result["cin_j_kg"] == pytest.approx(inhibition)
    assert result["lfc_hpa"] == pytest.approx(p[0] * np.exp(-.15) / 100)
    assert result["el_hpa"] == pytest.approx(p[0] * np.exp(-.55) / 100)
    assert buoyancy_integrals(p, b[:-1] + [2], p[1])["open_top"]
    assert buoyancy_integrals(p, -np.ones(7), p[1])["lfc_hpa"] is None


def test_parcel_contiguous_prefix_and_dry_level():
    p = np.linspace(100000, 10000, 91)
    z = 44330 * (1 - (p / 100000)**.1903)
    t = 300 - .0065 * z
    q = .016 * np.exp(-z / 2500) + .0005
    q[-5] = 0
    assert parcel_diagnostics(p, t, q)["lowest_model_level"]["cape_j_kg"] > 1000
    q[-3] = np.nan
    result = parcel_diagnostics(p, t, q)["mixed_100hpa"]
    assert result["profile_truncated"]
    assert result["profile_top_hpa"] == p[-4] / 100


def test_layer_transport_with_terrain_and_missing_boundary():
    ds, _ = lambert()
    ds = xr.concat([ds, ds, ds, ds], dim="pressure", data_vars=["u", "v", "temperature"],
                   coords="minimal", compat="override").assign_coords(pressure=[1000, 925, 850, 700])
    ds.pressure.attrs["units"] = "hPa"
    ds.u.values[:] = 10
    ds.v.values[:] = 0
    ds.u.attrs["wind_orientation"] = ds.v.attrs["wind_orientation"] = "earth_relative"
    ds["specific_humidity"] = xr.full_like(ds.u, .01).assign_attrs(units="1")
    ds.surface_pressure.values[4, 4] = 97000
    engine = NativeDiagnostics(ds)
    strict = engine.layer_moisture_transport(1000, 705)
    partial = engine.layer_moisture_transport(1000, 705, allow_partial=True)
    assert strict.eastward.values[0, 0] == pytest.approx(.1 * 29500 / 9.80665)
    assert np.isnan(strict.eastward.values[4, 4])
    assert partial.effective_bottom_pressure.values[4, 4] == 925
    assert partial.eastward.values[4, 4] == pytest.approx(.1 * 22000 / 9.80665)


def test_duplicate_inventory_match_and_geometric_wind_layers():
    cycle = datetime(2026, 12, 5, tzinfo=UTC)
    record = Record(0, cycle.strftime("%Y%m%d%H"), "TMP", "surface", "anl")
    with pytest.raises(ValueError, match="Ambiguous"):
        select([record], {name: ["TMP", "surface", [0, 0, 0]] for name in ("a", "b")}, {}, cycle, 0)
    z = np.arange(50, 7051, 500)
    p = 100000 * np.exp(-z / 8000)
    result = storm_kinematics(p, z, z * .003, z * .001)
    assert result["bulk_shear_1000m_ms"] == pytest.approx(950 * np.hypot(.003, .001))
    with pytest.raises(ValueError, match="earth-relative"):
        storm_kinematics(p, z, z * .003, z * .001, wind_orientation="grid_relative")


@pytest.mark.parametrize("site,lcl,lfc,el,cape,cin", [
    ("klix", 1010.52, 946.22, 280.15, 538.05, -9.17),
    ("koun", 933.50, None, None, 0.0, 0.0),
])
def test_observed_december_5_2026_sounding(site, lcl, lfc, el, cape, cin):
    from pathlib import Path
    import pandas as pd
    from metpy.calc import saturation_mixing_ratio, specific_humidity_from_mixing_ratio
    from metpy.units import units

    fixture = Path(__file__).parent / "fixtures" / f"{site}_raob_20261205.csv"
    sounding = pd.read_csv(fixture, na_values="M").dropna()
    sounding = sounding.drop_duplicates("pressure_mb").sort_values("pressure_mb", ascending=False)
    p = sounding.pressure_mb.to_numpy() * 100
    t = sounding.tmpc.to_numpy() + 273.15
    ratio = saturation_mixing_ratio(p * units.Pa, sounding.dwpc.to_numpy() * units.degC)
    q = specific_humidity_from_mixing_ratio(ratio).m
    result = parcel_diagnostics(p, t, q)["lowest_model_level"]
    # References use Bolton LCL, an independent ODE for the moist adiabat, and
    # adaptive quadrature of each sign lobe. Tolerances include discretization
    # and the difference between Bolton's approximation and MetPy's exact LCL.
    assert result["lcl_hpa"] == pytest.approx(lcl, abs=0.5)
    assert result["lfc_hpa"] == (None if lfc is None else pytest.approx(lfc, abs=1.0))
    assert result["el_hpa"] == (None if el is None else pytest.approx(el, abs=1.0))
    assert result["cape_j_kg"] == pytest.approx(cape, abs=12 if cape else 1e-9)
    assert result["cin_j_kg"] == pytest.approx(cin, abs=.5 if cin else 1e-9)


def test_native_derivative_is_invariant_to_reversed_grid_axes():
    ds, _ = lambert()
    expected = NativeDiagnostics(ds).calculate("divergence").values
    reversed_grid = ds.isel(x=slice(None, None, -1), y=slice(None, None, -1))
    actual = NativeDiagnostics(reversed_grid).calculate("divergence").values
    np.testing.assert_allclose(actual[:, ::-1, ::-1], expected, atol=1e-12, equal_nan=True)
