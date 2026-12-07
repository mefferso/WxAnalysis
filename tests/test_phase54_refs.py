from datetime import UTC, datetime

import numpy as np
import pytest

from wxanalysis.cli import load
from wxanalysis import refs
from wxanalysis.grib import identity
from wxanalysis.pipeline import routes
from wxanalysis.source import Record, select


CYCLE = datetime(2026, 12, 6, tzinfo=UTC)


def test_extended_catalog_is_coherent():
    params = load(None, "parameters")
    models = load(None, "models")
    assert set(refs.FIELDS) == {name for name in params if name.startswith("refs_")}
    packages = load(None, "packages")
    planned, _ = routes(models["refs"], packages["refs_extended"], params, 6)
    assert all(product in models["refs"] for product in planned)
    assert {name for fields in planned.values() for name in fields} == set(packages["refs_extended"]["parameters"])


def test_day_label_probability_requires_declared_window_and_family(monkeypatch):
    name = "refs_qpf_24h_nbhd_gt_25p4mm"
    params = {name: load(None, "parameters")[name]}
    exact = Record(0, "2026120600", "APCP", "surface", "0-1 day acc fcst",
                   ("prob >25.4", "prob fcst 0/14", "Neighborhood Probability"))
    point = Record(10, exact.cycle, exact.mnemonic, exact.level, exact.period, ("prob >25.4",))
    short = Record(20, exact.cycle, exact.mnemonic, exact.level, "18-24 hour acc fcst", exact.tags)
    assert select([exact, point, short], params, {}, CYCLE, 24) == {exact: name}
    header = dict(discipline=0, parameterCategory=1, parameterNumber=8, dataDate=20261206,
                  dataTime=0, validityDate=20261207, validityTime=0, typeOfLevel="surface", level=0,
                  stepType="accum", stepUnits=2, startStep=0, endStep=1, typeOfStatisticalProcessing=1,
                  productDefinitionTemplateNumber=9, typeOfGeneratingProcess=194, generatingProcessIdentifier=136,
                  probabilityType=1, upperLimit=25.4, units="kg m**-2")
    monkeypatch.setattr("wxanalysis.grib.get", lambda h, key: h.get(key))
    monkeypatch.setattr(refs, "get", lambda h, key: h.get(key))
    assert identity(header, exact, [0, 1, 8], CYCLE, 24)[2] == 0
    origin = "https://example.org/refs.t00z.prob.f24.conus.grib2"
    unit, meta = refs.ensemble_metadata(header, name, np.array([0, 100]), source=origin, record=exact)
    assert unit == "%" and meta["threshold_operator"] == ">"
    assert meta["ensemble_statistic"] == "neighborhood_probability"
    assert meta["ensemble_member_count_status"] == "not_encoded"
    assert "Neighborhood Probability" in meta["ensemble_inventory_tags"]
    with pytest.raises(ValueError, match="neighborhood probability"):
        refs.ensemble_metadata({**header, "typeOfGeneratingProcess": 4}, name, np.array([1]), source=origin)
    with pytest.raises(ValueError, match="family"):
        refs.ensemble_metadata(header, name, np.array([1]), source=origin.replace(".prob.", ".eas."))
    with pytest.raises(ValueError, match="statistical period"):
        identity({**header, "stepUnits": 1}, exact, [0, 1, 8], CYCLE, 24)


def test_signed_cin_simple_mean_preserves_native_values(monkeypatch):
    monkeypatch.setattr(refs, "get", lambda h, key: h.get(key))
    header = dict(productDefinitionTemplateNumber=2, typeOfGeneratingProcess=4,
                  generatingProcessIdentifier=136, derivedForecast=1,
                  numberOfForecastsInEnsemble=14, units="J kg**-1")
    unit, meta = refs.ensemble_metadata(header, "refs_cin_ml90_mean", np.array([-70, -15]),
                                       source="https://example.org/refs.t00z.mean.f06.conus.grib2")
    assert unit == "J kg**-1" and meta["ensemble_statistic"] == "simple_mean"
