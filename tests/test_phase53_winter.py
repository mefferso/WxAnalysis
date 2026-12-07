from datetime import UTC, datetime

import numpy as np
import pandas as pd
import pytest

from test_phase52_forcing import layered
from wxanalysis.diagnostics import NativeDiagnostics
from wxanalysis.grib import identity
from wxanalysis.source import Record, select
from wxanalysis.winter import wet_bulb_2m


def test_exact_decimal_soil_depth_and_snow_interval(monkeypatch):
    cycle = datetime(2026, 12, 6, tzinfo=UTC)
    soil = Record(0, "2026120600", "SOILW", "0.01-0.01 m below ground", "6 hour fcst")
    header = dict(discipline=2, parameterCategory=0, parameterNumber=192, dataDate=20261206,
                  dataTime=0, validityDate=20261206, validityTime=600, typeOfLevel="depthBelowLandLayer",
                  scaleFactorOfFirstFixedSurface=2, scaleFactorOfSecondFixedSurface=2,
                  scaledValueOfFirstFixedSurface=1, scaledValueOfSecondFixedSurface=1,
                  level=0, stepType="instant")
    monkeypatch.setattr("wxanalysis.grib.get", lambda h, key: h.get(key))
    assert identity(header, soil, [2, 0, 192], cycle, 6)[1] == 0.01
    with pytest.raises(ValueError, match="soil depth"):
        identity({**header, "scaledValueOfSecondFixedSurface": 4}, soil, [2, 0, 192], cycle, 6)
    full = Record(0, soil.cycle, "ASNOW", "surface", "0-6 hour acc fcst")
    short = Record(10, soil.cycle, "ASNOW", "surface", "5-6 hour acc fcst")
    instantaneous = Record(20, soil.cycle, "ASNOW", "surface", "6 hour fcst")
    params = {"snow_accumulation": ["ASNOW", "surface", [0, 1, 29]]}
    assert list(select([full, short, instantaneous], params, {}, cycle, 6)) == [full, short]


def test_wet_bulb_requires_same_grid_and_cell():
    context = dict(station="KASD", model="hrrr", initialization="cycle", valid_time="valid")
    common = {**context, "qc": "pass", "sample_lat": 30.2, "sample_lon": -89.8,
              "native_grid_id": "same", "source": "same"}
    points = pd.DataFrame([{**common, "parameter": p, "value": v, "units": u} for p, v, u in (
        ("temperature_2m", 18, "degC"), ("dewpoint_2m", 18, "degC"), ("surface_pressure", 1000, "hPa"),
    )])
    assert wet_bulb_2m(points, **context)["value"] == pytest.approx(291.15, abs=0.01)
    points.loc[0, "sample_lon"] = -89.7
    with pytest.raises(ValueError, match="single"):
        wet_bulb_2m(points, **context)


def test_freezing_levels_keep_multiple_crossings_and_mask_gaps():
    ds = layered()
    ds.temperature.values[:] = np.array([275.15, 271.15, 277.15])[:, None, None]
    ds.temperature.values[:, 0, 0] = 275
    ds.temperature.values[:, 0, 1] = [275.15, np.nan, 277.15]
    ds.temperature.values[:, 0, 2] = [273.15, 273.15, 277.15]
    ds.surface_pressure.values[0, 3] = 95000
    out = NativeDiagnostics(ds).freezing_levels()
    assert out.freezing_crossing_count.values[4, 4] == 2
    assert out.freezing_crossing_lowest_msl.values[4, 4] == pytest.approx(810)
    assert out.freezing_crossing_highest_msl.values[4, 4] == pytest.approx(2000)
    assert out.freezing_crossing_count.values[0, 0] == 0
    assert np.isnan(out.freezing_crossing_lowest_msl.values[0, 0])
    assert np.isnan(out.freezing_crossing_count.values[0, 1:3]).all()
    assert out.freezing_crossing_count.values[0, 3] == 1
