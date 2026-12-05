from contextlib import nullcontext
from datetime import timedelta
import json
import sys

import numpy as np
import pytest

from test_storms import frame
from wxanalysis import cli, source
from wxanalysis.storms import matched_quiet_environment, stamp


@pytest.mark.parametrize("model,fields,levels,missing", [
    ("hrrr", "temperature_2m,vertical_velocity", (), "vertical_velocity"),
    ("rap", "absolute_vorticity_native", ("--pressure-levels", "500,700"), "absolute_vorticity_native"),
])
def test_exact_cycle_requires_explicit_fields_and_levels(tmp_path, monkeypatch, model, fields, levels, missing):
    init = "2026-12-05T18:00Z"
    valid = "2026-12-05T20:00Z"

    def mock(root, plan, *_args):
        root.mkdir()
        return {"status": "complete", "point_rows": 1, "products": [
            {"model": name, "initialization": cycle.isoformat(), "valid_time": (cycle + timedelta(hours=lead)).isoformat(),
             "product": "grid", "status": "complete", "available": ["valid_field"]}
            for name, _, cycle, lead in plan
        ]}

    monkeypatch.setattr(cli, "run", mock)
    monkeypatch.setattr(sys, "argv", ["wxanalysis", "--models", model, "--exact", f"{model}={init}",
                        "--valid", valid, "--parameters", fields, *levels, "--output", str(tmp_path / "run")])
    assert cli.main() == 2
    row = json.loads((tmp_path / "run/manifest.json").read_text())["exact_coverage"][0]
    assert row["status"] == "incomplete_requested_fields"
    assert row["unsatisfied_fields"][0]["parameter"] == missing
    if levels:
        assert row["unsatisfied_fields"][0]["levels_hpa"] == [700]


def test_pinned_default_refs_accepts_expected_three_hour_omission(tmp_path, monkeypatch):
    def mock(root, plan, *_):
        root.mkdir()
        return {"status": "complete", "point_rows": 1, "products": [
            {"model": name, "initialization": cycle.isoformat(), "valid_time": (cycle + timedelta(hours=lead)).isoformat(),
             "product": "ensemble_mean", "status": "complete", "available": ["refs_qpf_mean_1h"]}
            for name, _, cycle, lead in plan
        ]}

    monkeypatch.setattr(cli, "run", mock)
    monkeypatch.setattr(sys, "argv", ["wxanalysis", "--models", "refs", "--exact", "refs=2026-12-05T18:00Z",
                        "--valid", "2026-12-05T19:00Z", "--package", "refs", "--output", str(tmp_path / "run")])
    assert cli.main() == 0


class Response:
    def __init__(self, code=200, body=b"", headers=None):
        self.status_code, self.content, self.headers = code, body, headers or {}
        self.text = body.decode()

    def raise_for_status(self):
        if self.status_code >= 400:
            raise source.requests.HTTPError(str(self.status_code))

    def iter_content(self, **_options):
        yield self.content

    def __enter__(self):
        return self

    def __exit__(self, *_):
        return False


def use_responses(monkeypatch, responses):
    calls = []
    queue = iter(responses)

    class Session:
        def get(self, url, **options):
            calls.append((url, options))
            return next(queue)

    monkeypatch.setattr(source, "http", lambda: nullcontext(Session()))
    source._index.cache_clear()
    return calls


def test_inventory_revision_is_seen_in_single_cli_run(tmp_path, monkeypatch):
    original = b"1:0:d=2026120518:TMP:2 m above ground:1 hour fcst:\n"
    revised = original + b"2:50:d=2026120518:DPT:2 m above ground:1 hour fcst:\n"
    calls = use_responses(monkeypatch, [Response(body=original), Response(body=revised)])
    monkeypatch.setenv("WXANALYSIS_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setattr(sys, "argv", ["wxanalysis", "--models", "hrrr", "--init", "2026-12-05T18:00Z",
                        "--valid", "2026-12-05T19:00Z", "--parameters", "temperature_2m",
                        "--inventory-only", "--vertical", "pressure", "--output", str(tmp_path / "run")])
    assert cli.main() == 2
    manifest = json.loads((tmp_path / "run/manifest.json").read_text())
    assert len(calls) == 2 and calls[1][1]["headers"]["Cache-Control"] == "no-cache"
    row = manifest["products"][0]
    assert row["status"] == "changed_inventory" and row["inventory_revalidated"]


def test_missing_inventory_is_never_negative_cached(monkeypatch):
    original = b"1:0:d=2026120518:TMP:2 m above ground:1 hour fcst:\n"
    calls = use_responses(monkeypatch, [Response(404), Response(body=original)])
    url = "https://example.org/new-product"
    assert source.index(url) == []
    assert len(source.index(url)) == len(source.index(url)) == 1
    assert len(calls) == 2


@pytest.mark.parametrize("response,status", [
    (Response(206, b"GRIB", {"Content-Range": "bytes 0-3/12", "ETag": '"v1"',
                               "x-amz-version-id": "first"}), "ok"),
    (Response(206, b"GRIB", {"Content-Range": "bytes 0-3/12", "ETag": '"v2"',
                               "x-amz-version-id": "first"}), "revision changed"),
    (Response(206, b"GRIB", {"Content-Range": "bytes 0-3/12", "ETag": '"v1"',
                               "x-amz-version-id": "second"}), "revision changed"),
    (Response(206, b"GRIB", {"Content-Range": "bytes 0-3/13", "ETag": '"v1"',
                               "x-amz-version-id": "first"}), "object size"),
    (Response(412), "revision changed"),
])
def test_range_reads_pin_etag_and_version(monkeypatch, tmp_path, response, status):
    probe = Response(206, headers={"Content-Range": "bytes 0-0/12",
                                  "ETag": '"v1"', "x-amz-version-id": "first"})
    calls = use_responses(monkeypatch, [probe, response])
    url = "https://example.org/grib"
    revision = source.object_revision(url)
    assert revision.status == "validated_ranges"
    if status == "ok":
        assert source.fetch_range((0, 4, []), url, tmp_path, revision).read_bytes() == b"GRIB"
    else:
        with pytest.raises(ValueError, match=status):
            source.fetch_range((0, 4, []), url, tmp_path, revision)
        assert not list(tmp_path.iterdir())
    assert calls[1][1]["headers"]["If-Match"] == '"v1"'
    assert calls[1][1]["params"]["versionId"] == "first"


def test_unvalidated_range_status_and_content_length(monkeypatch, tmp_path):
    probe = Response(206, headers={"Content-Range": "bytes 0-0/12", "ETag": 'W/"weak"'})
    data = Response(206, b"GRIB", {"Content-Range": "bytes 0-3/12"})
    calls = use_responses(monkeypatch, [probe, data])
    url = "https://example.org/weak-grib"
    revision = source.object_revision(url)
    assert revision.status == "unverified_no_strong_validator"
    assert source.fetch_range((0, 4, []), url, tmp_path, revision).read_bytes() == b"GRIB"
    assert "If-Match" not in calls[1][1]["headers"]


def _match(a, b, parameter):
    histories = {"hrrr": [frame(1), frame(2)], "rap": [frame(1, model="rap"), frame(2, model="rap")]}
    return matched_quiet_environment(histories, {"hrrr": a, "rap": b}, anchor=stamp(a),
                                     bounds=(-95.09, 34.93, -94.91, 35.07), variables=[parameter],
                                     sample_km=2, buffer_km=1)


def _pressure(model):
    ds = frame(2, model=model).drop_dims("pressure")
    ds = ds.assign_coords(pressure=("pressure", [925, 850], {"units": "hPa"}))
    ds["temperature"] = (("pressure", "y", "x"), np.broadcast_to(np.array([293., 285.])[:, None, None], (2, 9, 9)),
                         {"vertical_type": "isobaricInhPa", "units": "K"})
    return ds


def test_matched_atmosphere_requires_same_explicit_pressure_and_records_interpolation():
    a, b = _pressure("hrrr"), _pressure("rap")
    target = b.sel(pressure=925)
    target.temperature.attrs["vertical_interpolation"] = "log pressure"
    result = _match(a.sel(pressure=925), target, "temperature")
    assert result["status"] == "matched" and result["common_samples"] == 63
    metadata = result["metadata"]["rap"]["temperature"]
    assert metadata["vertical_identity"]["level"] == 925
    assert metadata["vertical_provenance"]["vertical_interpolation"] == "log pressure"
    with pytest.raises(ValueError, match="Incompatible physical vertical"):
        _match(a.sel(pressure=925), b.sel(pressure=850), "temperature")
    with pytest.raises(ValueError, match="Missing physical vertical"):
        _match(a.sel(pressure=925), b.sel(pressure=925, drop=True), "temperature")


def test_matched_height_reference_and_true_surface():
    a, b = frame(2), frame(2, model="rap")
    b.temperature_2m.attrs["vertical_type"] = "heightAboveSea"
    with pytest.raises(ValueError, match="Incompatible physical vertical"):
        _match(a, b, "temperature_2m")
    for ds in (a, b):
        ds.temperature_2m.attrs.update(vertical_type="surface", vertical_level=0)
    result = _match(a, b, "temperature_2m")
    assert result["metadata"]["rap"]["temperature_2m"]["vertical_identity"]["reference"] == "ground_surface"
