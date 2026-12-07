from datetime import UTC, datetime

import metpy.calc as mp
import numpy as np
import pytest
from metpy.units import units

from wxanalysis.grib import identity
from wxanalysis.profiles import parcel_diagnostics, profile
from wxanalysis.severe import severe_thermodynamics
from wxanalysis.source import Record, select


CYCLE = datetime(2026, 12, 6, tzinfo=UTC)


def test_hourly_uh_requires_exact_index_and_grib_window(monkeypatch):
    name = "uh_0_3km_hourly_max"
    params = {name: ["MXUPHL", "3000-0 m above ground", [0, 7, 199]]}
    exact = Record(0, "2026120600", "MXUPHL", "3000-0 m above ground", "5-6 hour max fcst")
    wrong_layer = Record(10, exact.cycle, exact.mnemonic, "2000-0 m above ground", exact.period)
    wrong_window = Record(20, exact.cycle, exact.mnemonic, exact.level, "0-6 hour max fcst")
    assert select([exact, wrong_layer, wrong_window], params, {}, CYCLE, 6) == {exact: name}
    assert not select([exact], params, {}, CYCLE, 0)
    header = dict(discipline=0, parameterCategory=7, parameterNumber=199, dataDate=20261206,
                  dataTime=0, validityDate=20261206, validityTime=600, typeOfLevel="heightAboveGroundLayer",
                  level=3000, bottomLevel=0, topLevel=3000, stepType="max", startStep=5, endStep=6,
                  typeOfStatisticalProcessing=2)
    monkeypatch.setattr("wxanalysis.grib.get", lambda h, key: h.get(key))
    assert identity(header, exact, params[name][2], CYCLE, 6)[2] == 5
    with pytest.raises(ValueError, match="statistical period"):
        identity({**header, "startStep": 0}, exact, params[name][2], CYCLE, 6)
    with pytest.raises(ValueError, match="height layer"):
        identity({**header, "topLevel": 2000}, exact, params[name][2], CYCLE, 6)


def test_severe_lapse_dcape_and_truncated_profile():
    z = np.array([25, 250, 500, 1000, 2000, 3000, 4000, 5000, 6000, 9000])
    p = 100000 * np.exp(-z / 8000)
    t = 300 - 0.006 * z
    q = 0.012 * np.exp(-z / 2200)
    parcels = parcel_diagnostics(p, t, q)
    result = severe_thermodynamics(p, t, q, z, parcels)
    assert result["lapse_rates_k_km"]["1000_3000_m_agl"] == pytest.approx(6)
    assert "0_1000_m_agl" not in result["lapse_rates_k_km"]
    assert "inflow_unavailable" in result
    pp, tk, td, _ = profile(p, t, q, z)
    reference, _, _ = mp.downdraft_cape(pp.to("hPa"), tk, td)
    assert result["dcape_to_lowest_level_j_kg"] == pytest.approx(reference.to(units("J/kg")).m)
    with pytest.raises(ValueError, match="continuous"):
        severe_thermodynamics(p, t, np.where(z == 500, np.nan, q), z, parcels)
