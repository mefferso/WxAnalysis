from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from wxanalysis.analysis import compare_points, difference, first_threshold
from wxanalysis.diagnostics import precipitation_window_mean_rate
from wxanalysis.precip_qc import STATUS, Window, assess, grid_integrity, packing_uncertainty, total_paths
from wxanalysis.precipitation import accumulation_total, convective_partition, point_integrity

CYCLE = datetime.fromisoformat("2026-12-05T21:00:00+00:00")
RAP_URL = "https://noaa-rap-pds.s3.amazonaws.com/rap.20261205/rap.t21z.awp130pgrbf{}.grib2"


def point(start, end, value, **adjustments):
    return {"model": "rap", "product": "grid", "source": RAP_URL.format(end),
            "accumulation_source": RAP_URL, "grib_grid_id": "test-grid", "station": "KBTR",
            "sample_lat": 30.5, "sample_lon": -91.1, "parameter": "qpf",
            "precipitation_component": "total", "interval_start_hour": start, "lead_hour": end,
            "initialization": CYCLE.isoformat(), "valid_time": (CYCLE + timedelta(hours=end)).isoformat(),
            "step_type": "accum", "vertical_type": "surface", "vertical_level": 0, "units": "kg m**-2",
            "packing_error_mm": 0.0625 if end - start == 1 else 0.01, "grib_offset": start,
            "qc": "pass", "wind_orientation": "", "value": value, **adjustments}


def test_dec06_rap_fixture_and_diagnostics_abstain():
    fixture = pd.read_csv(Path(__file__).parent / "fixtures/rap_dec06_accumulations.csv")
    table = pd.DataFrame([
        point(row.start_hour, row.end_hour, value, station=row.station, parameter=parameter,
              precipitation_component="total" if parameter == "qpf" else "parameterized_convection")
        for row in fixture.itertuples()
        for parameter, value in (("qpf", row.apcp_mm), ("convective_qpf", row.acpcp_mm))
    ])
    checked, detail = point_integrity(table, detail=True)
    shuffled, second = point_integrity(table.sample(frac=1, random_state=12), detail=True)
    assert checked.sort_index().equals(shuffled.sort_index())
    assert detail == second
    assert checked.value.tolist() == table.value.tolist()
    longer = checked[checked.lead_hour - checked.interval_start_hour == 3]
    assert set(longer[longer.parameter == "qpf"].precipitation_qc) == {"non_additive"}
    assert set(longer[longer.parameter == "convective_qpf"].precipitation_qc) == {"consistent"}
    by_station = {"KBTR": (14.13, 0), "KGPT": (40.94, 8.5625)}
    for station, (native, hourly) in by_station.items():
        series = checked[(checked.station == station) & (checked.parameter == "qpf")]
        result = accumulation_total(series, 30, 33)
        assert result["status"] == "non_additive" and result["canonical_mm"] is None
        assert {p["method"]: p["amount_mm"] for p in result["paths"]} == {
            "encoded_native": native, "exact_partition": hourly,
        }
    partitioned = convective_partition(table)
    assert set(partitioned[partitioned.interval_end - partitioned.interval_start == timedelta(hours=3)].status) == {
        "accumulation_integrity_veto"
    }
    assert set(first_threshold(table, "qpf", 1, duration_hours=3).threshold_status) == {"ambiguous_coverage"}
    assert set(compare_points(table, "qpf").window_hours) == {1}


def test_exact_nonhourly_partition_overlap_packing_and_missing():
    native = Window(0, 4, 4.12, "native", 0.10)
    segments = [Window(0, 2, 2, "first", 0.01), Window(2, 4, 2, "second", 0.01)]
    assert packing_uncertainty(-4, 0, 8) == 0.0625
    assert packing_uncertainty(0, 2, 12) == 0.01
    assert packing_uncertainty(0, 0, 0) == 0
    assert list(assess([native, *segments]))[0][0] == STATUS["consistent"]
    assert total_paths([native, *segments], 0, 4)["canonical_mm"] == 4.12
    for alternative in ([Window(0, 3, 4, "overlap"), segments[1]], segments[:1],
                        [segments[0], Window(2, 4, np.nan, "masked")]):
        assert list(assess([native, *alternative]))[0][0] == STATUS["insufficient_evidence"]
    bad = Window(0, 4, 4.20, "native", 0.10)
    assert list(assess([bad, *segments]))[0][0] == STATUS["non_additive"]


def test_competing_complete_partitions_with_no_native_total():
    windows = [Window(0, 1, 1, "h1"), Window(1, 2, 1, "h2"), Window(2, 3, 1, "h3"),
               Window(0, 2, 9, "2h")]
    result = total_paths(windows, 0, 3)
    assert result == total_paths(windows[::-1], 0, 3)
    assert result["status"] == "non_additive"
    assert result["canonical_mm"] is None
    assert {path["amount_mm"] for path in result["paths"]} == {3, 10}


def test_duplicate_intervals_retain_raw_and_abstain():
    a, b = Window(0, 1, 1, "a"), Window(0, 1, 2, "b")
    assert all(flag == STATUS["duplicate_interval"] for flag, _ in assess([a, b]))
    assert total_paths([a, b], 0, 1)["canonical_mm"] is None
    table = pd.DataFrame([point(0, 1, 1), point(0, 1, 2, grib_offset=11)])
    output, details = point_integrity(table, detail=True)
    assert output.precipitation_qc.tolist() == ["duplicate_interval", "duplicate_interval"]
    assert sorted(row["native"]["amount_mm"] for row in details) == [1, 2]


@pytest.mark.parametrize("different", [
    {"initialization": (CYCLE - timedelta(hours=3)).isoformat(),
     "valid_time": (CYCLE + timedelta(hours=1)).isoformat()},
    {"grib_grid_id": "another-grid"}, {"product": "surface"}, {"units": "mm"},
    {"precipitation_component": "parameterized_convection", "parameter": "convective_qpf"},
    {"accumulation_source": "other-location"},
])
def test_provenance_separates_alternative_partitions(different):
    rows = pd.DataFrame([point(0, 2, 10), point(0, 1, 1), point(1, 2, 1, **{
        **different, **({"valid_time": (CYCLE - timedelta(hours=1)).isoformat()}
                        if "initialization" in different else {}),
    })])
    audited, _ = point_integrity(rows)
    assert set(audited.precipitation_qc) == {"insufficient_evidence"}
    with pytest.raises(ValueError, match="provenance"):
        accumulation_total(rows, 0, 2)


def test_known_rap_source_without_evidence_and_refs_statistic():
    risky = pd.DataFrame([point(30, 33, 14.13)])
    checked, _ = point_integrity(risky)
    assert checked.precipitation_qc.tolist() == ["rap_window_unverified"]
    assert accumulation_total(risky, 30, 33)["canonical_mm"] is None
    candidates = pd.DataFrame([point(i, i+1, 1, model="refs", ensemble_statistic="weighted_mean",
                                     parameter="refs_qpf_mean_1h") for i in range(3)] + [
        point(0, 3, 8, model="refs", ensemble_statistic="weighted_mean", parameter="refs_qpf_mean_3h")
    ])
    checked, _ = point_integrity(candidates)
    assert set(checked.precipitation_qc) == {"ensemble_definition_unverified"}
    assert accumulation_total(candidates, 0, 3)["canonical_mm"] is None


def test_netcdf_qc_masks_only_ambiguous_cells_and_preserves_raw(tmp_path):
    reports = []
    coords = {
        "time": np.datetime64("2026-12-05T23:00:00"),
        "latitude": (("y", "x"), [[30, 30]]),
        "longitude": (("y", "x"), [[-91, -90]]),
    }
    for start, end, values in [(0, 1, [1, 1]), (1, 2, [1, 1]), (0, 2, [12, 2])]:
        name = f"qpf_{start}_{end}"
        path = name + ".nc"
        metadata = {
            "parameter": "qpf", "units": "mm", "vertical_type": "surface", "vertical_level": 0,
            "interval_start": (CYCLE + timedelta(hours=start)).isoformat(),
            "interval_end": (CYCLE + timedelta(hours=end)).isoformat(),
        }
        ds = xr.Dataset({name: (("y", "x"), [values], metadata)}, coords=coords)
        ds.to_netcdf(tmp_path / path, engine="h5netcdf")
        reports.append({"model": "hrrr", "product": "grid", "initialization": CYCLE.isoformat(),
                        "grid_file": path, "accumulation_fields": [{
                            "variable": name, "packing_error_mm": 0, "grib_offset": 0, "units": "mm",
                            "source": path, "accumulation_source": "same", "grib_grid_id": "same",
                            "precipitation_component": "total", "interval_start_hour": start,
                            "interval_end_hour": end,
                        }]})
    grid_integrity(tmp_path, reports)
    assert reports[-1]["accumulation_fields"][0]["integrity_cells"] == {"consistent": 1, "non_additive": 1}
    with xr.open_dataset(tmp_path / "qpf_0_2.nc") as ds:
        field = ds.qpf_0_2
        np.testing.assert_array_equal(field.values, [[12, 2]])
        np.testing.assert_array_equal(field.qpf_0_2_integrity.values, [[STATUS["non_additive"], STATUS["consistent"]]])
        np.testing.assert_allclose(precipitation_window_mean_rate(field).values, [[np.nan, 1]])
        np.testing.assert_allclose(difference(ds, ds, "qpf_0_2").values, [[np.nan, 0]])


def test_refs_original_grib_codes_distinguish_blend_from_same_code_pmm(monkeypatch):
    import json

    from wxanalysis import refs

    records = json.loads((Path(__file__).parent / "fixtures/refs_avrg_dec06.json").read_text())
    blend, mean, pmm, *hours = records
    assert blend["typeOfGeneratingProcess"] == pmm["typeOfGeneratingProcess"] == 193
    monkeypatch.setattr(refs, "get", lambda handle, key: handle.get(key))
    for message in (blend, *hours):
        duration = message["endStep"] - message["startStep"]
        field = f"refs_qpf_mean_{duration}h"
        units, meta = refs.ensemble_metadata({**message, "units": "kg m**-2"}, field,
                                             np.array([message["KBTR"]]), source=message["url"])
        assert units == "kg m**-2"
        assert meta["ensemble_product_family"] == "avrg"
        assert meta["ensemble_statistic"] == "mean_pmm_blend"
        assert meta["grib_productDefinitionTemplateNumber"] == 12
        assert meta["grib_typeOfGeneratingProcess"] == 193
        assert meta["grib_derivedForecast"] == 1
        assert meta["ensemble_member_count"] == 14
    for message in (mean, pmm):
        with pytest.raises(ValueError, match="product family"):
            refs.ensemble_metadata({**message, "units": "kg m**-2"}, "refs_qpf_mean_3h",
                                   np.array([message["KBTR"]]), source=message["url"])
    for station in ("KBTR", "KMCB", "KGPT", "KMSY", "KHDC"):
        assert blend[station] == pytest.approx((mean[station] + pmm[station]) / 2, abs=0.00001)
    assert sum(message["KBTR"] for message in hours) == pytest.approx(5.93505)
    assert blend["KBTR"] == pytest.approx(6.24532)
    table = pd.DataFrame([point(message["startStep"], message["endStep"], message["KBTR"],
                                model="refs", source=message["url"], ensemble_product_family="avrg",
                                ensemble_statistic="mean_pmm_blend",
                                parameter=f"refs_qpf_mean_{message['endStep']-message['startStep']}h")
                          for message in (blend, *hours)])
    checked, _ = point_integrity(table)
    assert set(checked.precipitation_qc) == {"nonlinear_ensemble_statistic"}
    assert accumulation_total(table, 24, 27) == {
        "status": "nonlinear_ensemble_statistic", "canonical_mm": None, "paths": [],
    }
