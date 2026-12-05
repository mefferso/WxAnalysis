from datetime import UTC, datetime, timedelta
import json
import sys

import pandas as pd

from wxanalysis import metar

VALID = datetime(2026, 12, 5, 19, tzinfo=UTC)


def point(model, station, mask, *, valid=VALID, lead=2, grid="native", mask_grid="native"):
    return {"model": model, "initialization": (valid - timedelta(hours=lead)).isoformat(),
            "valid_time": valid.isoformat(), "lead_hour": lead, "station": station,
            "requested_lat": 30.05, "requested_lon": -90.03, "sample_lat": 30.034, "sample_lon": -90.035,
            "native_grid_id": grid, "sample_land_mask_grid_id": mask_grid, "sample_land_mask": mask,
            "resolution_km": 3, "parameter": "visibility", "value": 2000.0,
            "units": "m", "product": "grid", "source": "NOAA", "qc": "pass", "wind_orientation": ""}


def report(station, obs, receipt, raw, visibility="10+"):
    return {"icaoId": station, "obsTime": int(obs.timestamp()), "receiptTime": receipt, "visib": visibility,
            "lat": 30.0494, "lon": -90.029, "rawOb": raw}


def test_native_coastal_pair_retained_and_stratified_without_relocation():
    rows = pd.DataFrame([point("hrrr", "KNEW", 1), point("rrfs", "KNEW", 0),
                         point("hrrr", "KHDC", 1), point("rrfs", "KHDC", 1),
                         point("hrrr", "KASD", 1, grid="native", mask_grid="different"),
                         point("rrfs", "KASD", None)])
    reports = [{"reports": [report(station, VALID - timedelta(minutes=5), None, f"METAR {station} 051855Z 10SM")
                           for station in ("KNEW", "KHDC", "KASD")]}]
    pairs, _ = metar.verify(rows, reports, tolerance=timedelta(minutes=15), now=VALID)
    assert set(pairs.sample_lat) == {30.034} and set(pairs.sample_lon) == {-90.035}
    new = pairs[(pairs.station == "KNEW") & (pairs.threshold_sm == 1)].set_index("model")
    assert new.loc["hrrr", "surface_representativeness"] == "representative_land"
    assert new.loc["rrfs", "surface_representativeness"] == "land_water_mismatch"
    assert new.loc["rrfs", "sample_surface"] == "water"
    assert set(pairs[pairs.station == "KASD"].sample_surface) == {"unknown"}
    assert set(metar.common_land_sample(pairs, ["hrrr", "rrfs"]).station) == {"KHDC"}
    assert len(pairs) == 12


def test_common_surface_selection_chooses_cycle_before_surface_filters():
    rows = pd.DataFrame([point("hrrr", "KNEW", 1), point("rrfs", "KNEW", 1, lead=4), point("rrfs", "KNEW", 0)])
    observations = [{"reports": [report("KNEW", VALID, VALID.isoformat(), "METAR KNEW 051900Z 10SM")]}]
    pairs, _ = metar.verify(rows, observations, tolerance=timedelta(minutes=15), now=VALID)
    assert len(pairs) == 6 and metar.common_land_sample(pairs, ["hrrr", "rrfs"]).empty


def _kgpt_reports():
    return [report("KGPT", VALID - timedelta(minutes=7), "2026-12-05T18:56:43.998Z",
                   "METAR KGPT 051853Z 10SM"),
            report("KGPT", VALID - timedelta(minutes=3), "2026-12-05T19:00:14.321Z",
                   "SPECI KGPT 051857Z 3SM", 3)]


def test_metar_receipt_cutoff_defers_late_speci_and_unknown_receipt():
    station = metar.station_reports([{"reports": _kgpt_reports()}])
    tol = timedelta(minutes=15)
    assert metar.nearest_report(station, "KGPT", VALID, tol, VALID)[1]["visib"] == 3
    evidence = {}
    time, observation, status = metar.nearest_report(station, "KGPT", VALID, tol, VALID,
                                                     mode="receipt_limited", evidence=evidence)
    assert status == "matched" and time.minute == 53 and observation["visib"] == "10+"
    assert evidence["candidates_received_after_cutoff"] == 1
    assert metar.nearest_report(station, "KGPT", VALID, timedelta(minutes=5), VALID,
                               mode="receipt_limited")[2] == "not_received_by_cutoff"
    reports = [{"reports": [report("KGPT", VALID, None, "METAR KGPT 051900Z 10SM")]}]
    assert metar.nearest_report(metar.station_reports(reports), "KGPT", VALID, tol, VALID,
                               mode="receipt_limited")[2] == "receipt_timestamp_unavailable"


def test_replay_inherits_nondefault_policy_and_allows_override(tmp_path, monkeypatch):
    path = tmp_path / "weather"
    path.mkdir()
    pd.DataFrame([point("hrrr", "KGPT", 1)]).to_parquet(path / "points.parquet")
    archive = path / "observations.json"
    archive.write_text(json.dumps({"as_of": VALID.isoformat(),
                                   "matching_policy": metar.matching_policy("receipt_limited", VALID, 5),
                                   "batches": [{"reports": _kgpt_reports()}]}))
    dest = path / "verified"
    monkeypatch.setattr(sys, "argv", ["wxanalysis-verify", str(path), "--observations", str(archive), "--output", str(dest)])
    metar.main()
    scores = json.loads((dest / "scores.json").read_text())
    assert scores["pair_rows"] == 0
    assert scores["matches"] == {"not_received_by_cutoff": 1}
    assert scores["matching_policy"]["tolerance_minutes"] == 5
    dest = path / "override"
    monkeypatch.setattr(sys, "argv", ["wxanalysis-verify", str(path), "--observations", str(archive), "--output", str(dest),
                                    "--matching-mode", "retrospective"])
    metar.main()
    obs = json.loads((dest / "awc_metar.json").read_text())
    assert obs["matching_policy"]["mode"] == "retrospective"
    assert pd.read_csv(dest / "pairs.csv").observed.tolist() == [3, 3]
