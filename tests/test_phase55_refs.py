from pathlib import Path

import eccodes as ec
import numpy as np
import pytest

from wxanalysis import refs


@pytest.mark.parametrize(("fixture", "name", "expected"), [
    ("refs_cin_zero_2026120600_f024.grib2", "refs_cin_ml90_lt_0", "<="),
    ("refs_wind_18p01_2026120600_f024.grib2", "refs_wind_10m_nbhd_gt_18p01ms", ">="),
])
def test_refs_original_noaa_byte_fixtures(fixture, name, expected):
    with (Path(__file__).parent / "fixtures" / fixture).open("rb") as raw:
        h = ec.codes_grib_new_from_file(raw)
        try:
            source = "https://example.org/refs.t00z.prob.f24.conus.grib2"
            _, meta = refs.ensemble_metadata(h, name, ec.codes_get_values(h), source=source)
            assert meta["threshold_operator_reference"] == expected
            assert meta["threshold_operator_encoded"] == expected[0]
            if expected == "<=":
                assert meta["probability_raw_constant"] > 100
                assert meta["probability_normalized_endpoint"] == 100
            else:
                assert meta["grib_scaledValueOfUpperLimit"] == 18010
            with pytest.raises(ValueError, match="probability range"):
                refs.ensemble_metadata(h, name, np.array([100.5]), source=source)
        finally:
            ec.codes_release(h)


@pytest.mark.parametrize(("lead", "count"), [(42, 14), (43, 13), (49, 12), (53, 12), (54, 6), (60, 6)])
def test_refs_membership_and_conditional_statistics(lead, count, monkeypatch):
    monkeypatch.setattr(refs, "get", lambda h, key: h.get(key))
    for field, cap, unit in (("ceiling", 20000, "gpm"), ("visibility", 24056, "m")):
        h = dict(productDefinitionTemplateNumber=2, generatingProcessIdentifier=136,
                 typeOfGeneratingProcess=4, derivedForecast=1, units=unit, numberOfForecastsInEnsemble=count)
        for value in (300, cap):
            _, result = refs.ensemble_metadata(h, f"refs_{field}_mean", np.array([value]),
                                               source=f"https://example.org/refs.t00z.mean.f{lead}.conus.grib2")
            assert result["ensemble_member_count"] == result["ensemble_planned_member_count"] == count
            assert result["ensemble_statistic"] == "conditional_simple_mean"
            assert result["conditional_upper_cap"] == cap
            assert result["ensemble_cell_contributors"] == "not_encoded"
        _, spread = refs.ensemble_metadata({**h, "derivedForecast": 4}, f"refs_{field}_spread", np.array([0]),
                                           source=f"https://example.org/refs.t00z.sprd.f{lead}.conus.grib2")
        assert spread["ensemble_statistic"] == "conditional_spread"
        with pytest.raises(ValueError, match="contributor count"):
            refs.ensemble_metadata({**h, "numberOfForecastsInEnsemble": count + 1},
                                   f"refs_{field}_mean", np.array([300]),
                                   source=f"https://example.org/refs.t00z.mean.f{lead}.conus.grib2")


def test_refs_accumulation_cadence_is_independent_of_duration():
    from wxanalysis.cli import load
    from wxanalysis.pipeline import routes

    params = load(None, "parameters")
    spec = load(None, "models")["refs"]
    names = ["refs_qpf_6h_nbhd_gt_25p4mm", "refs_qpf_12h_nbhd_gt_25p4mm"]
    package = {"parameters": names, "pressure_hpa": [], "native_levels": []}
    assert routes(spec, package, params, 9)[0]["ensemble_probability"] == names[:1]
    assert routes(spec, package, params, 15)[0]["ensemble_probability"] == names
    assert routes(spec, package, params, 13)[0] == {}
