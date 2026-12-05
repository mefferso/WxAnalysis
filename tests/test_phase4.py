from datetime import UTC, datetime, timedelta
import json

import numpy as np
import pandas as pd
import pytest

from wxanalysis import cli, refs, source
from wxanalysis.catalog import search
from wxanalysis.discovery import discover_valid
from wxanalysis.metar import low_visibility, nearest_report, scores, station_reports, verify, visibility
from wxanalysis.source import Record, select

CYCLE = datetime(2026, 12, 5, 12, tzinfo=UTC)
VALID = CYCLE + timedelta(hours=3)


def test_valid_discovery_checks_every_field_and_time_with_fallback(monkeypatch):
    from wxanalysis import discovery

    spec = {"short_horizon": 2, "extended_cycles": [9, 10, 11], "extended_horizon": 8,
            "interval": 1, "grid": "https://example.org/{date}/{cycle}/{lead}"}
    registry = {"temperature": ["TMP", "pressure", [0, 0, 0]],
                "temperature_2m": ["TMP", "2 m above ground", [0, 0, 0]]}
    package = {"parameters": list(registry), "pressure_hpa": [850, 925], "native_levels": []}

    def inventory(url):
        hour, lead = map(int, url.split("/")[-2:])
        levels = ["850 mb", "925 mb", "2 m above ground"]
        if (hour, lead) == (11, 3):
            levels.remove("925 mb")
        if (hour, lead) == (10, 5):
            levels.append("850 mb")
        return [Record(n * 100, f"20261205{hour:02}", "TMP", lev, f"{lead} hour fcst")
                for n, lev in enumerate(levels)]

    monkeypatch.setattr(discovery, "index", inventory)
    cycles, report = discover_valid(spec, CYCLE, 1, [VALID, VALID - timedelta(hours=1)], package, registry)
    assert cycles == [CYCLE - timedelta(hours=3)]
    outside, field, duplicate, selected = report["attempts"]
    assert outside["status"] == "outside_model_horizon"
    assert field["checks"][1]["products"][0]["missing"] == {"temperature": ["925 mb"]}
    assert duplicate["checks"][0]["products"][0]["duplicates"] == [["temperature", "850 mb", "5 hour fcst"]]
    assert selected["status"] == "selected"
    assert [item["lead_hour"] for item in selected["checks"]] == [6, 5]
    assert len(selected["checks"][0]["products"][0]["inventory_sha256"]) == 64


def test_valid_discovery_does_not_publish_missing_model(tmp_path, monkeypatch):
    import sys

    monkeypatch.setattr(sys, "argv", ["wxanalysis", "--models", "hrrr,rap",
                        "--init", "2026-12-05T12:00Z", "--valid", "2026-12-05T15:00Z",
                        "--output", str(tmp_path / "run")])
    monkeypatch.setattr(cli, "discover_valid", lambda spec, *_args, **_kw:
                        ([CYCLE] if spec["resolution_km"] == 3 else [], {"attempts": []}))

    def mock(root, plan, *_):
        root.mkdir()
        return {"status": "complete", "point_rows": 1, "products": [
            {"model": "hrrr", "initialization": CYCLE.isoformat(), "valid_time": VALID.isoformat(),
             "product": "grid", "status": "complete", "available": ["temperature_2m"]}
        ]}

    monkeypatch.setattr(cli, "run", mock)
    assert cli.main() == 2
    manifest = json.loads((tmp_path / "run/manifest.json").read_text())
    assert [row["status"] for row in manifest["exact_coverage"]] == ["complete", "no_complete_cycle"]
    assert (tmp_path / "run/discovery.json").exists()


def metar(raw, **values):
    return {"icaoId": "KMSY", "obsTime": int((VALID - timedelta(minutes=7)).timestamp()),
            "rawOb": raw, "lat": 30, "lon": -90, "temp": 20, "dewp": 15, "wspd": 10,
            "visib": "10+", **values}


def test_metar_censoring_and_corrections():
    raw = "METAR KMSY 051453Z 14010KT M1/4SM FG VV002 20/15"
    assert visibility(metar(raw, visib=0.25)) == (0.25, "less")
    assert low_visibility(*visibility(metar(raw)), 0.25)
    assert low_visibility(0.25, "less", 0.125) is None
    assert low_visibility(*visibility(metar("METAR KMSY 051453Z 14010KT 10SM")), 1.0) is False
    reports = station_reports([{"reports": [metar(raw), metar(raw + " ALT")] }])
    assert nearest_report(reports, "KMSY", VALID, timedelta(minutes=15), VALID)[-1] == "ambiguous_reports"
    reports = station_reports([{"reports": [metar(raw), metar(raw + " COR")] }])
    assert nearest_report(reports, "KMSY", VALID, timedelta(minutes=15), VALID)[1]["rawOb"].endswith("COR")
    assert nearest_report(reports, "KMSY", VALID, timedelta(minutes=5), VALID)[-1] == "no_observation_in_window"


def test_metar_verification_units_and_contingency():
    point = {"model": "hrrr", "initialization": CYCLE.isoformat(), "valid_time": VALID.isoformat(),
             "lead_hour": 3, "station": "KMSY", "requested_lat": 30, "requested_lon": -90,
             "sample_lat": 30, "sample_lon": -90, "resolution_km": 3, "qc": "pass",
             "wind_orientation": "grid_relative", "product": "grid", "source": "NOAA"}
    points = pd.DataFrame([{**point, "parameter": key, "value": val, "units": unit}
                           for key, val, unit in (("temperature_2m", 295.15, "K"),
                                                  ("u_10m", 3, "m s**-1"), ("v_10m", 4, "m s**-1"),
                                                  ("visibility", 200, "m"))])
    reports = [{"reports": [metar("METAR KMSY 051453Z 14010KT 10SM")]}]
    pairs, matches = verify(points, reports, tolerance=timedelta(minutes=15), now=VALID)
    assert matches.status.tolist() == ["matched"]
    assert set(pairs.offset_minutes) == {-7}
    metrics = scores(pairs)
    assert metrics[0]["bias"] == pytest.approx(2)
    assert all(item["false_alarms"] == 1 for item in metrics if item["parameter"] == "visibility")
    assert metrics[-1]["bias"] == pytest.approx(5 - 10 * 1852 / 3600)
    _, matches = verify(points, reports, tolerance=timedelta(minutes=15), now=CYCLE)
    assert matches.status.tolist() == ["forecast_valid_in_future"]
    points.loc[points.parameter == "v_10m", "sample_lon"] = -91
    pairs, _ = verify(points, reports, tolerance=timedelta(minutes=15), now=VALID)
    assert "wind_speed_10m" not in set(pairs.parameter)


def test_catalog_filters_same_product_and_exposes_expiry(tmp_path):
    run = tmp_path / "storm"
    run.mkdir()
    product = {"model": "hrrr", "available": {"temperature_2m": ["2 m above ground"]},
               "valid_time": VALID.isoformat(), "initialization": CYCLE.isoformat()}
    data = {"event": "Baton Rouge Storm", "status": "complete", "created_at": CYCLE.isoformat(),
            "package_name": "general", "bounds_west_south_east_north": [-93, 29, -89, 32],
            "artifact": {"id": 33, "expected_expiration": VALID.isoformat()},
            "products": [product, {**product, "model": "rap", "available": {"visibility": ["surface"]}}]}
    (run / "manifest.json").write_text(json.dumps(data))
    selected = search([tmp_path], text="baton", model="hrrr", parameter="temperature_2m",
                      valid=VALID, bounds=[-92, 30, -90, 31], now=VALID)
    assert selected[0]["artifact_past_expected_expiry"]
    assert len(selected[0]["products"]) == 1
    assert not search([tmp_path], model="hrrr", parameter="visibility")
    assert not search([tmp_path], bounds=[-100, 35, -95, 40])


def test_persistent_cache_only_uses_fresh_validated_index(tmp_path, monkeypatch):
    import os
    from contextlib import nullcontext
    from types import SimpleNamespace

    body = "1:0:d=2026120512:TMP:2 m above ground:3 hour fcst:\n"
    responses = iter([
        SimpleNamespace(status_code=200, content=body.encode(), text=body, raise_for_status=lambda: None),
        SimpleNamespace(status_code=404),
        SimpleNamespace(status_code=200, content=body.encode(), text=body, raise_for_status=lambda: None),
    ])
    monkeypatch.setenv("WXANALYSIS_CACHE_DIR", str(tmp_path))
    monkeypatch.setattr(source, "http", lambda: nullcontext(SimpleNamespace(get=lambda *_a, **_kw: next(responses))))
    url = "https://example.org/file"
    assert len(source.index(url)) == 1
    cache = next((tmp_path / "indexes").glob("*.idx"))
    source._index.cache_clear()
    assert len(source.index(url)) == 1
    os.utime(cache, (0, 0))
    source._index.cache_clear()
    assert not source.index(url)
    assert cache.stat().st_mtime == 0
    source._index.cache_clear()
    assert len(source.index(url)) == 1


def test_refs_keeps_accumulations_and_probability_semantics_distinct(monkeypatch):
    qpf = ("APCP", "surface", [0, 1, 8])
    vis = ("VIS", "surface", [0, 19, 0])
    parameters = {"refs_qpf_mean_1h": qpf, "refs_qpf_mean_3h": qpf, "refs_visibility_below_400m": vis}
    records = [
        Record(0, "2026120512", "APCP", "surface", "2-3 hour acc fcst", ("wt ens mean",)),
        Record(10, "2026120512", "APCP", "surface", "0-3 hour acc fcst", ("wt ens mean",)),
        Record(20, "2026120512", "VIS", "surface", "3 hour fcst", ("prob <400",)),
        Record(30, "2026120512", "VIS", "surface", "3 hour fcst", ("prob <400", "Neighborhood Probability")),
        Record(40, "2026120512", "VIS", "surface", "3 hour fcst", ("prob <800",)),
    ]
    assert list(select(records, parameters, {}, CYCLE, 3).values()) == list(parameters)
    monkeypatch.setattr(refs, "get", lambda handle, key: handle.get(key))
    handle = {"productDefinitionTemplateNumber": 5, "generatingProcessIdentifier": 136, "units": "m",
              "probabilityType": 0, "lowerLimit": 400, "typeOfGeneratingProcess": 4}
    origin = "https://example.org/refs.t12z.prob.f03.conus.grib2"
    units, meta = refs.ensemble_metadata(handle, "refs_visibility_below_400m", np.array([0, 100]), source=origin)
    assert units == "%" and meta["threshold_units"] == "m"
    with pytest.raises(ValueError, match="point probability"):
        refs.ensemble_metadata({**handle, "typeOfGeneratingProcess": 194}, "refs_visibility_below_400m", np.array([25]), source=origin)
    with pytest.raises(ValueError, match="point probability"):
        refs.ensemble_metadata(handle, "refs_visibility_below_400m", np.array([101]), source=origin)


def test_valid_discovery_enforces_explicit_pressure_levels(monkeypatch):
    from wxanalysis import discovery

    spec = {"short_horizon": 12, "extended_cycles": [], "interval": 1,
            "grid": "https://example.org/{date}/{cycle}/{lead}",
            "pressure_availability": {"height": [500]}}
    registry = {"height": ["HGT", "pressure", [0, 3, 5]]}
    package = {"parameters": ["height"], "pressure_hpa": [500, 700], "native_levels": []}
    monkeypatch.setattr(discovery, "index", lambda _: [
        Record(0, "2026120512", "HGT", "500 mb", "3 hour fcst"),
    ])
    cycles, report = discover_valid(spec, CYCLE, 1, [VALID], package, registry, lookback_hours=1)
    assert cycles == [CYCLE]
    assert report["attempts"][0]["checks"][0]["omitted_pressure_levels_hpa"] == {"height": [700]}
    cycles, report = discover_valid(spec, CYCLE, 1, [VALID], package, registry,
                                    strict_levels=True, lookback_hours=1)
    assert not cycles
    assert report["attempts"][0]["status"] == "unavailable_requested_fields"


def test_changed_discovery_inventory_vetoes_publication(tmp_path, monkeypatch):
    import sys

    monkeypatch.setattr(sys, "argv", ["wxanalysis", "--models", "hrrr",
                        "--init", "2026-12-05T12:00Z", "--valid", "2026-12-05T15:00Z",
                        "--output", str(tmp_path / "run")])
    attempt = {"initialization": CYCLE.isoformat(), "status": "selected", "checks": [
        {"valid_time": VALID.isoformat(), "products": [{"product": "grid", "inventory_sha256": "first"}]}
    ]}
    monkeypatch.setattr(cli, "discover_valid", lambda *_a, **_k: ([CYCLE], {"attempts": [attempt]}))

    def mock(root, plan, *_):
        root.mkdir()
        return {"status": "complete", "point_rows": 1, "products": [
            {"model": "hrrr", "initialization": CYCLE.isoformat(), "valid_time": VALID.isoformat(),
             "product": "grid", "status": "complete", "available": ["temperature_2m"],
             "inventory_sha256": "second"}
        ]}

    monkeypatch.setattr(cli, "run", mock)
    assert cli.main() == 2
    manifest = json.loads((tmp_path / "run/manifest.json").read_text())
    assert manifest["products"][0]["status"] == "changed_inventory"
    assert manifest["exact_coverage"][0]["status"] == "incomplete"
