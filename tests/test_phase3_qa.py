from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest

from wxanalysis import cli
from wxanalysis.analysis import first_threshold
from wxanalysis.diagnostics import NativeDiagnostics
from wxanalysis.precipitation import convective_partition
from wxanalysis.provenance import physical_grid_id
from wxanalysis.publish import publish
from test_phase2 import lambert


def test_kaex_concurrent_windows():
    rows = pd.read_csv(Path(__file__).parents[1] / "tests/fixtures/kaex_precip.csv")
    rows = rows.sample(frac=1, random_state=21)
    with pytest.raises(ValueError, match="duration"):
        first_threshold(rows, "qpf", 2.54)
    hourly = first_threshold(rows, "qpf", 2.54, duration_hours=1)
    assert hourly.iloc[0].threshold_status == "no_sampled_exceedance"
    assert hourly.iloc[0].covered_samples >= 1
    total = first_threshold(rows, "qpf", 2.54, duration_hours=6)
    assert total.iloc[0].value == pytest.approx(4.97)
    assert total.iloc[0].interval_start == pd.Timestamp("2026-12-05T03:00Z")
    missing = first_threshold(rows[rows.interval_start_hour.eq(0)], "qpf", 2.54, duration_hours=1)
    assert missing.iloc[0].threshold_status == "no_coverage"
    assert first_threshold(rows.assign(parameter="temperature_2m"), "temperature_2m", 2.54).iloc[0].value == 4.97


@pytest.mark.parametrize("change", [{"units": "K"}, {"interval_start_hour": 10},
                                   {"interval_end": "2026-12-06T09:00Z"}, {"step_type": "avg"}])
def test_threshold_rejects_invalid_metadata(change):
    rows = pd.read_csv(Path(__file__).parents[1] / "tests/fixtures/kaex_precip.csv").assign(**change)
    with pytest.raises(ValueError):
        first_threshold(rows, "qpf", 2.54, duration_hours=1)


def test_pressure_provenance_even_on_identical_coordinates():
    grid, _ = lambert()
    grid.attrs.update(product="grid", source="grid-url")
    foreign = grid.copy(deep=True)
    foreign.attrs.update(model="rrfs")
    foreign.surface_pressure.values[4, 4] = 90000
    with pytest.raises(ValueError, match="model"):
        NativeDiagnostics(grid, foreign)
    with pytest.raises(ValueError, match="initialization"):
        NativeDiagnostics(grid, grid.assign_attrs(initialization="2026-12-03"))
    with pytest.raises(ValueError, match="fingerprint"):
        NativeDiagnostics(grid, grid.assign(crs=grid.crs.assign_attrs(crs_wkt=grid.crs.attrs["crs_wkt"].replace("6371229", "6372000"))))
    with pytest.raises(ValueError, match="model"):
        NativeDiagnostics(grid, grid.surface_pressure)
    pressure = grid.surface_pressure.assign_attrs(
        **grid.attrs, physical_grid_id=physical_grid_id(grid),
    )
    engine = NativeDiagnostics(grid, pressure)
    assert np.isfinite(engine.field("u", "m/s")[0, 4, 4])
    assert engine.calculate("divergence").attrs["surface_pressure_source"] == "grid-url"


@pytest.mark.parametrize("leads,complete,expected", [
    ((45, 51), True, "partial"), ((51,), False, "failed"), ((45,), True, "complete"),
])
def test_exact_coverage(tmp_path, monkeypatch, leads, complete, expected):
    valid = {45: "2026-12-06T21:00:00+00:00", 51: "2026-12-07T03:00:00+00:00"}
    monkeypatch.setattr(sys, "argv", ["wxanalysis", "--models", "hrrr", "--output", str(tmp_path / "run"),
        "--exact", "hrrr=2026-12-05T00:00Z", "--valid", ",".join(valid[lead] for lead in leads)])
    report = dict(model="hrrr", initialization="2026-12-05T00:00:00+00:00", valid_time=valid[45])
    def mock(*args):
        return {"status": "complete" if complete else "failed", "point_rows": int(complete),
                "products": [{**report, "status": "complete", "product": "grid", "available": {"u": []}},
                             {**report, "status": "unavailable", "product": "native", "expected_limitation": True}]
                if complete else []}
    results = {}
    monkeypatch.setattr(cli, "run", mock)
    monkeypatch.setattr(cli, "dump", lambda _, manifest: results.update(manifest))
    assert cli.main() == {"complete": 0, "partial": 2, "failed": 1}[expected]
    assert results["status"] == expected
    assert [x["status"] for x in results["exact_coverage"]] == [
        "outside_model_horizon" if lead == 51 else "complete" for lead in leads]


def test_partition_checks_window_source_and_zero():
    base = pd.read_csv(Path(__file__).parents[1] / "tests/fixtures/kaex_precip.csv")
    hour = base[(base.lead_hour == 6) & (base.interval_start_hour == 5)].assign(product="grid", source="url")
    conv = hour.assign(parameter="convective_qpf", value=0.002)
    assert convective_partition(pd.concat([hour, conv])).iloc[0].fraction == pytest.approx(2 / 3)
    assert set(convective_partition(pd.concat([hour, conv.assign(interval_start_hour=0)])).status) == {
        "missing_total", "missing_parameterized"}
    assert set(convective_partition(pd.concat([hour, conv.assign(source="foreign")])).status) == {
        "missing_total", "missing_parameterized"}
    zero = convective_partition(pd.concat([hour, conv]).assign(value=0)).iloc[0]
    assert zero.status == "zero_total" and np.isnan(zero.fraction)
    with pytest.raises(ValueError):
        convective_partition(pd.concat([hour, conv]).assign(lead_hour=0))


def test_publisher_refuses_exact_gap(tmp_path):
    import json

    manifest = {"status": "complete", "requested_valid_times": ["2026-12-06T00:00Z"],
                "exact_coverage": [{"status": "outside_model_horizon"}]}
    (tmp_path / "manifest.json").write_text(json.dumps(manifest))
    dest = tmp_path / "published"
    dest.mkdir()
    pointer = dest / "latest.json"
    pointer.write_text("previous pointer")
    with pytest.raises(ValueError, match="complete"):
        publish(tmp_path, dest, 1, 1, 1, "owner/repo", "https://github.com", 30)
    assert pointer.read_text() == "previous pointer"
