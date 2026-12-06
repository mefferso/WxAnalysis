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
                           {"units": "K", "vertical_type": "heightAboveGround", "vertical_level": 2})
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


def test_sub_area_precursor_vetoes_local_initiation():
    a, b = frame(1, [(4, 3)]), frame(2, [(4, 4), (4, 5)])
    assert track_echoes([a, b], StormConfig(minimum_area_km2=1, maximum_speed_ms=1))[-1][
        "start_event"
    ] == "persistence_candidate"
    cfg = StormConfig(minimum_area_km2=9, maximum_speed_ms=1)
    nodes = track_echoes([a, b], cfg)
    assert len(nodes) == 1
    assert nodes[0]["start_event"] == "sub_area_precursor_candidate"
    assert nodes[0]["association_uncertain"]
    assert track_echoes([frame(1, [(1, 1)]), b], cfg)[0]["start_event"] == "local_initiation_candidate"


def _quiet_match(first, second):
    return matched_quiet_environment(
        {"hrrr": [first, second]}, {"hrrr": second}, anchor=datetime(2026, 12, 5, 2, tzinfo=UTC),
        bounds=(-95.09, 34.93, -94.91, 35.07), variables=["temperature_2m"],
        sample_km=2, buffer_km=1,
    )


def test_conflicting_hourly_qpf_abstains_in_any_order():
    a, b = frame(1), frame(2)
    wet = b.qpf.copy(deep=True)
    wet.values[:] = 1
    dry_first = b.assign(wet=wet)
    wet_first = b.drop_vars("qpf").assign(wet=wet, qpf=b.qpf)
    result = _quiet_match(a, dry_first)
    assert result == _quiet_match(a, wet_first)
    assert result["status"] == "ambiguous_hourly_qpf"
    assert result["fields"] == ["qpf", "wet"]
    assert result["means"] == {}
    assert _quiet_match(a, b.assign(duplicate=b.qpf))["status"] == "ambiguous_hourly_qpf"


def test_quiet_history_requires_one_hour_and_valid_cells():
    a, b = frame(1), frame(2)
    result = _quiet_match(a, b)
    assert result["common_samples"] == 63
    assert result["means"]["hrrr"]["temperature_2m"] == 295
    b.qpf.attrs["interval_start"] = "2026-12-05T00:00:00+00:00"
    assert _quiet_match(a, b)["status"] == "missing_hourly_qpf"
    b.qpf.attrs["interval_start"] = "2026-12-05T01:00:00+00:00"
    b.qpf.values[:] = np.nan
    result = _quiet_match(a, b)
    assert result["status"] == "insufficient_common_coverage"
    assert result["common_samples"] == 0
    assert result["means"] == {}


def _assert_graph(nodes):
    by_id = {node["id"]: node for node in nodes}
    assert len(by_id) == len(nodes)
    for node in nodes:
        for parent in node["parents"]:
            predecessor = by_id[parent["id"]]
            assert predecessor["lineage_id"] == node["lineage_id"]
            assert node["id"] in predecessor["children"]
        for child in node["children"]:
            successor = by_id[child]
            assert successor["lineage_id"] == node["lineage_id"]
            assert node["id"] in [link["id"] for link in successor["parents"]]


def test_graph_identifiers_for_two_models_and_three_thresholds():
    nodes = []
    for model in ("hrrr", "rrfs"):
        frames = [frame(h, [(4, 4)], model) for h in (1, 2)]
        for threshold in (25, 35, 40):
            cfg = StormConfig(threshold, 3, 1)
            part = track_echoes(frames, cfg)
            assert part == track_echoes(frames[::-1], cfg)
            nodes.extend(part)
    assert len(nodes) == 12
    _assert_graph(nodes)


def test_graph_identifiers_for_two_cycles_and_tracking_settings():
    frames = [frame(h, [(4, 4)]) for h in (1, 2)]
    other_cycle = [ds.assign_attrs(initialization="2026-12-04T23:00:00+00:00") for ds in frames]
    alternate_product = [ds.assign_attrs(product="surface") for ds in frames]
    other_grid = [ds.assign_coords(longitude=ds.longitude + 0.001) for ds in frames]
    configs = [StormConfig(35, 3, 1), StormConfig(35, 4, 1), StormConfig(35, 3, 2),
               StormConfig(35, 3, 1, cadence_hours=2), StormConfig(35, 3, 1, maximum_gap_hours=2)]
    nodes = [node for group in (frames, other_cycle, alternate_product, other_grid)
             for cfg in configs for node in track_echoes(group, cfg)]
    assert len(nodes) == 40
    _assert_graph(nodes)


@pytest.mark.parametrize("cells,overlap", [([(4, 4)], True), ([(4, 6)], False)])
def test_sub_area_successor_abstains_with_overlap_or_distance(cells, overlap):
    cfg = StormConfig(minimum_area_km2=9, maximum_speed_ms=1)
    a = frame(1, [(4, 4), (4, 5)])
    b = frame(2, cells)
    nodes = track_echoes([a, b], cfg)
    assert len(nodes) == 1 and nodes[0]["end_event"] == "sub_area_successor_candidate"
    assert nodes[0]["end_association_uncertain"]
    assert nodes[0]["children"] == []
    evidence, = nodes[0]["sub_area_successors"]
    assert (evidence["overlap_km2"] > 0) == overlap
    assert (evidence["distance_m"] == 0) == overlap
    assert evidence["max_dbz"] == 45
    assert 0 < evidence["area_km2"] < cfg.minimum_area_km2


def test_sub_area_successor_requires_observable_motion_envelope():
    cfg = StormConfig(minimum_area_km2=9, maximum_speed_ms=1)
    a = frame(1, [(4, 4), (4, 5)])
    unavailable = frame(2, [(4, 4)])
    unavailable.reflectivity.values[3, 4] = np.nan
    node, = track_echoes([a, unavailable], cfg)
    assert node["end_event"] == "boundary_exit_or_coverage_loss_candidate"
    assert "sub_area_successors" not in node
    clear = frame(2, [(1, 1)])
    node, = track_echoes([a, clear], cfg)
    assert node["end_event"] == "dissipation_candidate"
    assert "sub_area_successors" not in node


def test_preexisting_30_dbz_echo_is_growth_candidate():
    a, b = frame(1), frame(2, [(4, 4)])
    a.reflectivity.values[4, 4] = 30
    result = track_echoes([a, b], StormConfig(minimum_area_km2=3, maximum_speed_ms=1))[0]
    assert result["start_event"] == "sub_threshold_growth_candidate"
    assert result["previous_footprint_max_dbz"] == 30
