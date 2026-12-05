from datetime import UTC, datetime
import json

import eccodes as ec
import numpy as np
import pandas as pd
import pytest

from wxanalysis.analysis import compare_points, first_threshold, points_at
from wxanalysis.cli import parse_utc
from wxanalysis.grib import Grid, identity
from wxanalysis.publish import publish
from wxanalysis.source import Record, ranges, select


def test_inventory_preserves_co_packed_winds_and_distinct_accumulations():
    cycle = parse_utc("2026-12-05T00:00Z")
    rows = [
        Record(0, "2026120500", "TMP", "850 mb", "3 hour fcst"),
        Record(200, "2026120500", "UGRD", "850 mb", "3 hour fcst"),
        Record(200, "2026120500", "VGRD", "850 mb", "3 hour fcst"),
        Record(300, "2026120500", "APCP", "surface", "2-3 hour acc fcst"),
        Record(400, "2026120500", "APCP", "surface", "0-3 hour acc fcst"),
    ]
    registry = {"v": ("VGRD", "pressure", [0, 2, 3]), "qpf": ("APCP", "surface", [0, 1, 8])}
    selected = select(rows, registry, {"pressure": ["850 mb"]}, cycle, 3)
    assert selected == {rows[2]: "v", rows[3]: "qpf", rows[4]: "qpf"}
    assert ranges(rows, selected, 500) == [
        (200, 300, rows[1:3]), (300, 400, rows[3:4]), (400, 500, rows[4:5]),
    ]
    with pytest.raises(ValueError, match="initialization"):
        select(rows, registry, {}, parse_utc("2026-12-04T21:00Z"), 3)


def test_grib_identity_uses_level_and_valid_time():
    handle = ec.codes_grib_new_from_samples("regular_ll_sfc_grib2")
    try:
        for key, value in {
            "dataDate": 20261205, "dataTime": 0, "forecastTime": 3, "parameterCategory": 0,
            "parameterNumber": 0, "typeOfLevel": "heightAboveGround", "level": 2,
        }.items():
            ec.codes_set(handle, key, value)
        row = Record(0, "2026120500", "TMP", "2 m above ground", "3 hour fcst")
        cycle = datetime(2026, 12, 5, tzinfo=UTC)
        assert identity(handle, row, [0, 0, 0], cycle, 3) == ("heightAboveGround", 2, 3)
        with pytest.raises(ValueError, match="valid time"):
            identity(handle, row, [0, 0, 0], cycle, 6)
        with pytest.raises(ValueError, match="encoded as"):
            identity(handle, row, [0, 0, 6], cycle, 3)
    finally:
        ec.codes_release(handle)


def test_native_subset_and_nearest_sample():
    handle = ec.codes_grib_new_from_samples("regular_ll_sfc_grib2")
    try:
        count = ec.codes_get(handle, "numberOfPoints")
        ec.codes_set_values(handle, np.arange(count))
        bounds = (0, 40, 10, 50)
        grid = Grid.from_grib(handle, bounds)
        values = grid.extract(handle)
        (row, col), station = next(grid.stations({"here": [46, 4, 100], "outside": [10, 20, 0]}, bounds))
        assert station["sample_lat"] == 46
        assert station["sample_lon"] == 4
        assert station["sample_distance_m"] == 0
        assert np.isfinite(values[row, col])
    finally:
        ec.codes_release(handle)


def test_compare_at_valid_time_without_mixing_accumulations():
    common = {"station": "KBTR", "valid_time": "2026-12-05T06:00Z", "parameter": "qpf",
              "vertical_type": "surface", "vertical_level": 0, "units": "kg m**-2",
              "wind_orientation": ""}
    table = pd.DataFrame([
        dict(common, model="hrrr", initialization="2026-12-05T00:00Z", lead_hour=6, interval_start_hour=5, value=4),
        dict(common, model="rap", initialization="2026-12-05T03:00Z", lead_hour=3, interval_start_hour=2, value=5),
        dict(common, model="rrfs", initialization="2026-12-05T00:00Z", lead_hour=6, interval_start_hour=0, value=9),
    ])
    result = compare_points(table, "qpf").set_index("window_hours")
    assert result.loc[1, "hrrr/2026-12-05T00:00Z"] == 4 and result.loc[1, "rap/2026-12-05T03:00Z"] == 5
    assert pd.isna(result.loc[1, "rrfs/2026-12-05T00:00Z"]) and result.loc[6, "rrfs/2026-12-05T00:00Z"] == 9
    assert len(points_at(table, "KBTR")) == 3
    assert set(first_threshold(table, "qpf", 5, duration_hours=1).threshold_status) == {
        "exceeded", "no_sampled_exceedance", "no_coverage"}


def test_partial_publication_leaves_existing_latest_untouched(tmp_path):
    output = tmp_path / "output"
    output.mkdir()
    (output / "manifest.json").write_text(json.dumps({"status": "partial"}))
    published = tmp_path / "published"
    published.mkdir()
    pointer = published / "latest.json"
    pointer.write_text('{"event": "previous"}')
    with pytest.raises(ValueError, match="complete"):
        publish(output, published, "123", "456", "1", "owner/repo", "https://github.com", 14)
    assert json.loads(pointer.read_text()) == {"event": "previous"}


def test_init_requires_hour_and_explicit_timezone():
    with pytest.raises(ValueError, match="offset"):
        parse_utc("2026-12-05T00:00")
    with pytest.raises(ValueError, match="whole UTC hour"):
        parse_utc("2026-12-05T00:01Z")


def test_dewpoint_depression_uses_same_grid_point_and_preserves_missing():
    from wxanalysis.analysis import dewpoint_depression

    context = {"model": "rap", "initialization": "00Z", "valid_time": "06Z", "station": "KBTR",
               "sample_lat": 30.5, "sample_lon": -91.2, "units": "K"}
    records = pd.DataFrame([
        dict(context, parameter="temperature_2m", value=295),
        dict(context, parameter="dewpoint_2m", value=291),
        dict(context, station="KMSY", parameter="temperature_2m", value=295),
    ])
    result = dewpoint_depression(records).set_index("station")
    assert result.loc["KBTR", "dewpoint_depression_k"] == 4
    assert pd.isna(result.loc["KMSY", "dewpoint_depression_k"])


def test_object_size_validates_ranged_response(monkeypatch):
    from contextlib import nullcontext
    from types import SimpleNamespace
    from wxanalysis.source import object_size

    def session(status, content_range):
        def get_response(url, *, params, headers, timeout, stream):
            assert headers["Range"] == "bytes=0-0" and stream
            assert headers["Cache-Control"] == "no-cache" and "wxanalysis_object_probe" in params
            return nullcontext(SimpleNamespace(
                status_code=status, headers={"Content-Range": content_range}, raise_for_status=lambda: None,
            ))
        return nullcontext(SimpleNamespace(get=get_response))

    monkeypatch.setattr("wxanalysis.source.http", lambda: session(206, "bytes 0-0/4517"))
    assert object_size("https://example.test/a.grib2") == 4517
    monkeypatch.setattr("wxanalysis.source.http", lambda: session(200, ""))
    with pytest.raises(ValueError, match="total GRIB size"):
        object_size("https://example.test/a.grib2")
