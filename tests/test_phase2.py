from datetime import UTC, datetime
import json

import numpy as np
import pytest
import xarray as xr
from pyproj import CRS, Proj, Transformer

from wxanalysis.diagnostics import NativeDiagnostics
from wxanalysis.grib import Grid
from wxanalysis.pipeline import run
from wxanalysis.profiles import boundary_layer, parcel_diagnostics
from wxanalysis.publish import publish
from wxanalysis.source import discover


def test_discovery_skips_incomplete_cycles(monkeypatch):
    urls = []
    model = {"grid": "grid/{cycle}/{lead}", "surface": "surface/{cycle}/{lead}",
             "interval": 1, "short_horizon": 18, "extended_cycles": []}

    def index(url):
        urls.append(url)
        return [] if url == "surface/04/6" else [True]

    monkeypatch.setattr("wxanalysis.source.index", index)
    found, errors = discover(model, datetime(2026, 12, 5, 4, 30, tzinfo=UTC), 2, [0, 3, 6],
                             lambda lead: ["grid", "surface"])
    assert [d.hour for d in found] == [3, 2]
    assert not errors
    assert {"grid/03/3", "surface/03/0", "surface/02/6"} <= set(urls)


def test_grid_only_manifest_can_publish(tmp_path, monkeypatch):
    def product(root, model, which, spec, cycle, lead, *args):
        (root / "grids" / "test.nc").write_bytes(b"test")
        return {"model": model, "product": which, "valid_time": cycle.isoformat(), "lead_hour": lead,
                "grid_file": "grids/test.nc", "status": "complete"}, []

    monkeypatch.setattr("wxanalysis.pipeline.process_product", product)
    root = tmp_path / "result"
    stamp = datetime(2026, 12, 5, tzinfo=UTC)
    manifest = run(root, [("hrrr", {}, stamp, 0)], [-94, 28, -93, 29], {},
                   {"parameters": ["temperature_2m"], "native_levels": [], "pressure_hpa": []},
                   {"temperature_2m": ["TMP", "2 m above ground", [0, 0, 0]]},
                   1000, False, "grid only")
    assert manifest["status"] == "complete" and manifest["point_rows"] == 0
    manifest.update(package_name="smoke", discovery={"hrrr": {}}, requested_leads=[0],
                    requested_valid_times=[], unavailable_leads=[])
    (root / "manifest.json").write_text(json.dumps(manifest))
    publish(root, tmp_path / "published", 7, 8, 1, "example/repo", "https://github.com", 30)
    assert json.loads((tmp_path / "published/latest.json").read_text())["point_csvs"] == {}


def lambert():
    crs = CRS.from_proj4("+proj=lcc +lat_1=30 +lat_2=60 +lat_0=35 +lon_0=-95 +a=6371229 +b=6371229")
    index = np.linspace(-10000., 10000., 9)
    x, y = np.meshgrid(index, index)
    lon, lat = Transformer.from_crs(crs, crs.geodetic_crs, always_xy=True).transform(x, y)
    scale = Proj(crs).get_factors(lon, lat).parallel_scale
    dims = ("pressure", "y", "x")
    wind = {"units": "m/s", "wind_orientation": "grid_relative"}
    ds = xr.Dataset(
        {
            "crs": xr.DataArray(0, attrs=crs.to_cf()),
            "u": (dims, (scale * x * 1e-4)[None], wind),
            "v": (dims, np.zeros((1, *x.shape)), wind),
            "temperature": (dims, (300 + x * 1e-4)[None], {"units": "K"}),
            "surface_pressure": (("y", "x"), np.full(x.shape, 100000.), {"units": "Pa"}),
        },
        coords={"latitude": (("y", "x"), lat), "longitude": (("y", "x"), lon),
                "pressure": ("pressure", [925], {"units": "hPa"}),
                "time": np.datetime64("2026-12-05"), "forecast_reference_time": np.datetime64("2026-12-04")},
    )
    ds.attrs.update(model="hrrr", initialization="2026-12-04T00:00:00+00:00",
                    valid_time="2026-12-05T00:00:00+00:00")
    return ds, scale


def test_lambert_divergence_and_scalar_advection():
    ds, scale = lambert()
    engine = NativeDiagnostics(ds, ds)
    divergence = engine.calculate("divergence")
    assert np.isnan(divergence.values[:, 0]).all()
    np.testing.assert_allclose(divergence.values[0, 1:-1, 1:-1], scale[1:-1, 1:-1] ** 2 * 1e-4, rtol=1e-4)
    advection = engine.calculate("temperature_advection").values[0, 1:-1, 1:-1]
    np.testing.assert_allclose(advection, -ds.u.values[0, 1:-1, 1:-1] * scale[1:-1, 1:-1] * 1e-4,
                               atol=1e-11)
    assert divergence.attrs["derived"] == 1
    assert divergence.time == ds.time


def test_rotation_recovers_projected_east_and_masks_below_ground():
    ds, _ = lambert()
    ds.u.values[:] = 1
    ds.surface_pressure.values[4, 4] = 90000
    engine = NativeDiagnostics(ds, ds)
    u, v = engine.winds(orientation="earth_relative")
    assert np.isnan(u.magnitude[0, 4, 4])
    np.testing.assert_allclose(np.hypot(u.magnitude, v.magnitude)[0, :4], 1)
    assert v.magnitude[0, 4, 7] < 0  # east of central meridian, grid east points south of true east
    with pytest.raises(ValueError, match="longitude"):
        NativeDiagnostics(ds, ds.surface_pressure.assign_coords(longitude=ds.longitude + 1))


def test_coastal_nearest_preserves_cell_and_distance():
    grid = Grid(np.array([[30., 30.]]), np.array([[-90., -89.99]]),
                np.ones((1, 2), dtype=bool), slice(0, 1), slice(0, 2), (1, 2), {})
    (y, x), sample = next(grid.stations({"COAST": [30, -89.991, 0]}, [-91, 29, -89, 31]))
    assert (y, x) == (0, 1)
    assert sample["sample_lon"] == pytest.approx(-89.99)
    assert 90 < sample["sample_distance_m"] < 110


def test_parcel_and_inversion_sanity():
    p = [100000, 95000, 90000, 85000, 80000, 70000, 60000, 50000, 40000, 30000, 20000, 15000, 10000]
    t = [303, 298, 295, 290, 284, 276, 265, 253, 239, 225, 213, 208, 205]
    q = [.016, .014, .011, .009, .007, .005, .003, .001, .0008, .0005, .0003, .00015, .00008]
    results = parcel_diagnostics(p, t, q)
    assert results["lowest_model_level"]["cape_j_kg"] > 1000
    assert results["lowest_model_level"]["lcl_hpa"] == pytest.approx(884, abs=2)
    assert results["mixed_100hpa"]["cape_j_kg"] < results["lowest_model_level"]["cape_j_kg"]
    fog = boundary_layer(p[:4], [293, 295, 296, 290], q[:4], [10, 50, 100, 200])
    assert fog["inversion_strength_k"] == 3 and fog["inversion_depth_sampled_m"] == 90
    with pytest.raises(ValueError, match="profile"):
        parcel_diagnostics(p[::-1], t, q)


def test_moisture_flux_divergence_matches_constant_q():
    ds, _ = lambert()
    ds["specific_humidity"] = xr.full_like(ds.u, 0.01)
    ds.specific_humidity.attrs = {"units": "kg/kg"}
    engine = NativeDiagnostics(ds, ds)
    xr.testing.assert_allclose(engine.calculate("moisture_flux_convergence"),
                               -0.01 * engine.calculate("divergence"))


def test_discovery_prefers_extended_cycle_for_long_window(monkeypatch):
    checked = []
    monkeypatch.setattr("wxanalysis.source.index", lambda url: checked.append(url) or [True])
    model = {"grid": "{cycle}/{lead}", "interval": 1, "short_horizon": 18,
             "extended_cycles": [0, 6, 12, 18], "extended_horizon": 48}
    found, _ = discover(model, datetime(2026, 12, 5, 5, tzinfo=UTC), 1, [0, 24, 48, 84],
                        lambda lead: ["grid"])
    assert [d.hour for d in found] == [0]
    assert checked == ["00/48", "00/24", "00/0"]


def test_linear_hodograph_bulk_shear():
    from wxanalysis.profiles import storm_kinematics

    z = np.arange(0, 7001, 500)
    p = 100000 * np.exp(-z / 8000)
    result = storm_kinematics(p, z, 5 + z * .003, z * .001)
    assert result["bulk_shear_6000m_ms"] == pytest.approx(np.hypot(18, 6))
    assert result["right_srh_1000m_m2s2"] > 0


def test_precipitation_rate_keeps_window():
    from wxanalysis.diagnostics import precipitation_window_mean_rate

    accumulation = xr.DataArray([6., np.nan], dims="x", attrs={
        "parameter": "qpf", "units": "kg m**-2", "interval_start": "2026-12-05T00:00:00+00:00",
        "interval_end": "2026-12-05T03:00:00+00:00",
    })
    rate = precipitation_window_mean_rate(accumulation)
    np.testing.assert_allclose(rate.values, [2., np.nan], equal_nan=True)
    assert rate.attrs["interval_end"] == accumulation.attrs["interval_end"]
    with pytest.raises(ValueError, match="positive"):
        precipitation_window_mean_rate(accumulation.assign_attrs(interval_end=accumulation.attrs["interval_start"]))
