import json
import sys

import numpy as np
import pytest
import xarray as xr

from test_phase52_forcing import layered
from wxanalysis import query
from wxanalysis.diagnostics import NativeDiagnostics
from wxanalysis.profiles import parcel_diagnostics, storm_kinematics
from wxanalysis.severe import effective_kinematics, severe_thermodynamics


def test_elevated_tornado_composite_and_missing_closure():
    z = np.r_[15., 100, 200, np.arange(250, 20001, 250.)]
    p = 100000 * np.exp(-z / 8200)
    t = np.maximum(216, 302 - .0069 * (z - 250))
    t[:3] = [298, 301, 300]
    q = .018 * np.exp(-(z - 250) / 2300)
    q[:3] = [.010, .010, .012]
    parcels = parcel_diagnostics(p, t, q)
    out = severe_thermodynamics(p, t, q, z, parcels)
    assert out["inflow"]["surface_attachment"] == "elevated"
    result = effective_kinematics(p, z, .005 * z, 12 * np.exp(-z / 3000), out, parcels)
    assert result["right_effective_stp_cin"] == 0
    assert result["right_effective_srh_m2s2"] == pytest.approx(66.32022)
    assert result["right_scp"] == pytest.approx(6.05578)
    shallow = z < 9000
    partial = severe_thermodynamics(p[shallow], t[shallow], q[shallow], z[shallow], parcels)
    assert partial["right_effective_stp_cin"] is None

    # First qualifying sample above a failed lowest level without an
    # adequately sampled intervening exclusion is ambiguous.
    drop = (z != 100) & (z != 200)
    ambiguous = severe_thermodynamics(p[drop], t[drop], q[drop], z[drop], parcels)
    assert ambiguous["inflow"]["surface_attachment"] == "ambiguous"
    assert ambiguous["right_effective_stp_cin"] is None
    z, p, t, q = (x[3:] for x in (z, p, t, q))
    z = z - 235
    parcels = parcel_diagnostics(p, t, q)
    surfaced = severe_thermodynamics(p, t, q, z, parcels)
    assert surfaced["inflow"]["surface_attachment"] == "surface_rooted"
    assert effective_kinematics(p, z, .005 * z, 12 * np.exp(-z / 3000), surfaced, parcels)[
        "right_effective_stp_cin"] > 0


def test_bunkers_undefined_preserves_finite_diagnostics():
    z = np.r_[15., np.arange(250., 8001., 250.)]
    p = 100000 * np.exp(-z / 8000)
    u, v = np.full(z.shape, 2.), np.full(z.shape, 4.)
    r = storm_kinematics(p, z, u, v)
    assert r["right_motion_ms"] is None and r["left_motion_ms"] is None
    assert r["mean_motion_ms"] == [2., 4.]
    assert r["bulk_shear_6000m_ms"] == 0
    assert "right_srh_1000m_m2s2" not in r
    json.dumps(r, allow_nan=False)
    assert storm_kinematics(p, z, u + 1e-8 * z, v)["right_motion_ms"] is not None
    assert storm_kinematics(p[:15], z[:15], u[:15], v[:15])["bulk_shear_1000m_ms"] == 0


def test_grid_query_selectors_after_stencil(tmp_path, monkeypatch):
    ds = layered()
    ds.to_netcdf(tmp_path / "grid.nc", engine="h5netcdf")
    (tmp_path / "manifest.json").write_text(json.dumps({"products": [
        {**ds.attrs, "product": "grid", "grid_file": "grid.nc"}]}))
    init, valid = ds.attrs["initialization"], ds.attrs["valid_time"]
    base = ["wxanalysis-query", str(tmp_path), "--model", "hrrr", "--initialization", init,
            "--valid", valid, "--grid-diagnostic", "frontogenesis"]
    x, y = ds.longitude.values[4, 4], ds.latitude.values[4, 4]
    output = tmp_path / "out.nc"
    bounds = ["--bounds", str(x - .005), str(y - .005), str(x + .005), str(y + .005)]
    monkeypatch.setattr(sys, "argv", [*base, "--pressure", "850", *bounds, "--netcdf", str(output)])
    query.main()
    with xr.open_dataset(output) as result:
        assert result.pressure.item() == 850
        assert result.sizes == {"y": 1, "x": 1}
        assert result.frontogenesis.item() == pytest.approx(
            NativeDiagnostics(ds).calculate("frontogenesis").sel(pressure=850).values[4, 4])
    for bad in (["--pressure", "775"], ["--bounds", "0", "0", "1", "1"]):
        target = tmp_path / "bad.nc"
        monkeypatch.setattr(sys, "argv", [*base, *bad, "--netcdf", str(target)])
        with pytest.raises(SystemExit, match="2"):
            query.main()
        assert not target.exists()


def test_wbz_quarantine_masks_even_plausible_values():
    import pandas as pd
    from wxanalysis.winter import screen_wbz_points

    table = pd.DataFrame({"model": ["rap", "rap", "rrfs"],
                          "parameter": ["wet_bulb_zero_height_native"] * 3,
                          "qc": ["pass"] * 3, "value": [499., -42023., 4100.]})
    screened = screen_wbz_points(table)
    assert screened.value.iloc[:2].isna().all()
    assert screened.qc.iloc[:2].eq("quarantined_native_wbz").all()
    assert screened.value.iloc[2] == 4100
    np.testing.assert_array_equal(screen_wbz_points(table, raw=True).value, table.value)


def test_freezing_contacts_and_isentropic_ascent_without_humidity():
    import metpy.calc as mp
    from metpy.units import units

    ds = layered().drop_vars("specific_humidity")
    ds.temperature.values[:] = np.array([275.15, 273.15, 274.15])[:, None, None]
    ds.temperature.values[:, 5, 5] = [275.15, 273.15, 272.15]
    ds.temperature.values[:, 6, 6] = [275.15, 276.15, 274.15]
    ds.temperature.values[:, 7, 7] = [272.15, 271.15, 270.15]
    result = NativeDiagnostics(ds).freezing_levels()
    assert result.freezing_zero_contact_count.values[4, 4] == 1
    assert result.freezing_crossing_count.values[4, 4] == 0
    assert result.freezing_crossing_count.values[5, 5] == 1
    assert result.freezing_column_phase.values[6, 6] == 1
    assert result.freezing_column_phase.values[7, 7] == -1
    theta = np.array([290, 300, 310])[:, None, None] * units.K
    ds.temperature.values[:] = mp.temperature_from_potential_temperature(ds.pressure.values[:, None, None] * units.hPa, theta).m
    result = NativeDiagnostics(ds).isentropic_ascent(295)
    assert np.isfinite(result.isentropic_ascent.values[4, 4])
    assert result.attrs["isentropic_moisture_status"] == "humidity_input_unavailable"


def test_gaussian_support_does_not_fill_subterranean_cells():
    ds = layered()
    ds.surface_pressure.values[4, 4] = 90000
    a = NativeDiagnostics(ds)
    q = a._smooth(a.field("temperature", "K"), 1)
    assert np.isnan(q.m[0, 4, 5])
    assert np.isfinite(q.m[1, 4, 5])


def test_profile_wbz_collocated_low_crossing_and_underresolved():
    import metpy.calc as mp
    import pandas as pd
    from metpy.units import units
    from wxanalysis.winter import wet_bulb_zero_profile

    z = np.array([15., 100., 250., 500., 2500.])
    p = 100000 * np.exp(-z / 8000)
    t = np.array([275., 274., 272., 271., 260.])
    q = mp.specific_humidity_from_mixing_ratio(mp.saturation_mixing_ratio(p * units.Pa, t * units.K)).m
    ctx = dict(station="A", model="rap", initialization="i", valid_time="v")
    field_values = [("native_pressure", "Pa", p), ("native_temperature", "K", t),
                    ("native_specific_humidity", "kg kg**-1", q), ("native_height", "gpm", z)]
    sample = {**ctx, "sample_lat": 30., "sample_lon": -90., "native_grid_id": "same", "model_terrain_m": 0.}
    table = pd.DataFrame([{**sample, "source": "profile", "parameter": name, "units": unit,
                           "qc": "pass", "vertical_level": level, "value": value}
                          for name, unit, values in field_values
                          for level, value in enumerate(values, 1)] +
                         [{**sample, "source": "WBZ", "parameter": "wet_bulb_zero_height_native",
                           "qc": "quarantined_native_wbz", "raw_value": 150.}])
    output = wet_bulb_zero_profile(table, **ctx)
    assert output["profile_status"] == "resolved_crossings"
    assert output["native_status"] == "corroborated"
    assert output["crossings"][0]["bracket_gpm"] == [100., 250.]
    table.loc[table.parameter.eq("native_height") & table.vertical_level.ge(3), "value"] += 1800
    output = wet_bulb_zero_profile(table, **ctx)
    assert output["profile_status"] == "underresolved_crossings"
    assert output["native_status"] == "unverified"
