from datetime import UTC, datetime, timedelta

import numpy as np
import pytest
import xarray as xr

from wxanalysis.storms import StormConfig, matched_quiet_environment, track_echoes
from test_phase2 import lambert


def frame(hour, echoes=(), model="hrrr", *, qpf=True):
    ds, _ = lambert()
    time = datetime(2026, 12, 5, hour, tzinfo=UTC)
    ds = ds.assign_coords(time=np.datetime64(time.replace(tzinfo=None)))
    ds.attrs.update(model=model, valid_time=time.isoformat(), product="grid")
    data = np.zeros((9, 9))
    for row, col in echoes:
        data[row, col] = 45
    ds["reflectivity"] = (("y", "x"), data, {"units": "dBZ"})
    ds["temperature_2m"] = (("y", "x"), np.full((9, 9), 295. if model == "hrrr" else 296.),
                           {"units": "K"})
    if qpf:
        ds["qpf"] = (("y", "x"), np.zeros((9, 9)),
                     {"parameter": "qpf", "units": "kg m**-2", "interval_end": time.isoformat(),
                      "interval_start": (time-timedelta(hours=1)).isoformat()})
    return ds


def test_translation_split_merge_and_gap():
    cfg = StormConfig(minimum_area_km2=3, maximum_speed_ms=1)
    a = frame(1, [(4, 3), (4, 4), (4, 5)])
    b = frame(2, [(4, 3), (4, 5)])
    c = frame(3, [(4, 3), (4, 4), (4, 5)])
    d = frame(4, [(4, 4), (4, 5), (4, 6)])
    e = frame(6, [(4, 4), (4, 5)])
    r = track_echoes([a, b, c, d, e], cfg)
    assert [x["start_event"] for x in r] == [
        "initial_frame", "split_candidate", "split_candidate", "merge_candidate",
        "persistence_candidate", "coverage_gap",
    ]
    assert r[0]["end_event"] == "split_candidate"
    assert r[4]["end_event"] == "coverage_gap"
    assert r[4]["parents"][0]["overlap_km2"] > 0


def test_birth_redevelopment_exit_and_physical_filter():
    cfg = StormConfig(minimum_area_km2=3, maximum_speed_ms=1)
    a, b, c, d, e = (frame(1), frame(2, [(4, 4)]), frame(3),
                     frame(4, [(4, 4), (0, 0)]), frame(5))
    r = track_echoes([a, b, c, d, e], cfg)
    assert r[0]["start_event"] == "local_initiation_candidate"
    assert r[0]["end_event"] == "dissipation_candidate"
    assert r[1]["start_event"] == "boundary_entry_or_coverage_gain_candidate"
    assert r[1]["end_event"] == "boundary_exit_or_coverage_loss_candidate"
    assert r[2]["start_event"] == "redevelopment_candidate"
    assert not track_echoes([a, b], StormConfig(minimum_area_km2=20))


def test_upstream_link_and_proximity_uncertainty():
    cfg = StormConfig(minimum_area_km2=3, maximum_speed_ms=1)
    a, b = frame(1, [(4, 3)]), frame(2, [(4, 4)])
    bounds = (float(b.longitude.values[4, 4]) - 0.001, 34, -94, 36)
    r = track_echoes([a, b], cfg, corridor=bounds)
    assert r[-1]["corridor_entry_candidate"]
    assert r[-1]["association_uncertain"]
    assert r[-1]["parents"][0]["overlap_km2"] == 0
    with pytest.raises(ValueError, match="same source"):
        track_echoes([a, b.assign_attrs(model="rap")], cfg)


def test_matched_sample_and_missing_history():
    a = [frame(1), frame(2)]
    b = [frame(1, [(4, 4)], "rap"), frame(2, model="rap")]
    env = {"hrrr": a[1], "rap": b[1]}
    def match(histories):
        return matched_quiet_environment(histories, env, anchor=datetime(2026, 12, 5, 2, tzinfo=UTC),
                                         bounds=(-95.09, 34.93, -94.91, 35.07),
                                         variables=["temperature_2m"], sample_km=2,
                                         buffer_km=1, minimum_fraction=0.1)
    result = match({"hrrr": a, "rap": b})
    assert result["status"] == "matched"
    assert result["per_model_quiet_samples"]["hrrr"] > result["common_samples"]
    assert result["means"]["rap"]["temperature_2m"] - result["means"]["hrrr"]["temperature_2m"] == 1
    assert match({"hrrr": a, "rap": b[1:]})["status"] == "missing_echo_history"
    assert match({"hrrr": a, "rap": [b[0].drop_vars("qpf"), b[1]]})["status"] == "missing_hourly_qpf"


def test_qpf_buffer_and_coverage_veto():
    time = datetime(2026, 12, 5, 2, tzinfo=UTC)
    a, b = frame(1), frame(2)
    b.qpf.values[:, :] = 0.5
    r = matched_quiet_environment({"hrrr": [a, b]}, {"hrrr": b}, anchor=time,
                                  bounds=(-95.09, 34.93, -94.91, 35.07),
                                  variables=["temperature_2m"], sample_km=2, buffer_km=1)
    assert r["status"] == "insufficient_common_coverage"
    assert r["common_samples"] == 0 and r["means"] == {}


def test_area_filter_respects_native_resolution():
    from pyproj import CRS, Transformer

    fine = frame(1, [(4, 4)])
    crs = CRS.from_cf(fine.crs.attrs)
    x, y = np.meshgrid(np.arange(-4, 5) * 13000, np.arange(-4, 5) * 13000)
    lon, lat = Transformer.from_crs(crs, crs.geodetic_crs, always_xy=True).transform(x, y)
    coarse = fine.assign_coords(latitude=(("y", "x"), lat), longitude=(("y", "x"), lon))
    assert not track_echoes([fine], StormConfig())
    assert track_echoes([coarse], StormConfig())[0]["area_km2"] > 100
