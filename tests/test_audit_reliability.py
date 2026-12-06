from datetime import UTC, datetime
import json

import pytest

from wxanalysis.pipeline import run
from wxanalysis.completeness import publishable


def arguments(tmp_path):
    t = datetime(2026, 12, 5, tzinfo=UTC)
    return (tmp_path / "run", [("hrrr", {"grid": "example"}, t, 0)], [-95, 30, -94, 31], {},
            {"parameters": ["temperature_2m"], "pressure_hpa": [], "native_levels": []},
            {"temperature_2m": ["TMP", "2 m above ground", [0, 0, 0]]}, 1000, False, "test case")


def product(root, model, which, spec, cycle, lead, *_):
    file = root / "grids/test.nc"
    file.write_bytes(b"mock")
    return ({"model": model, "product": which, "status": "complete",
             "initialization": cycle.isoformat(), "valid_time": cycle.isoformat(),
             "grid_file": "grids/test.nc", "inventory_sha256": "new", "available": ["temperature_2m"]}, [])


def test_library_rejects_revised_inventory(tmp_path, monkeypatch):
    monkeypatch.setattr("wxanalysis.pipeline.process_product", product)
    args = arguments(tmp_path)
    t = args[1][0][2].isoformat()
    manifest = run(*args, coverage={"expected_inventories": {("hrrr", t, t, "grid"): "old"}})
    assert manifest["status"] == "partial"
    assert manifest["products"][0]["status"] == "changed_inventory"
    assert not publishable(manifest)
    assert json.loads((args[0] / "manifest.json").read_text())["status"] == "partial"


def test_unexpected_post_decode_failure_leaves_completed_grid(tmp_path, monkeypatch):
    monkeypatch.setattr("wxanalysis.pipeline.process_product", product)

    def fail(*_):
        raise KeyError("injected failure")

    monkeypatch.setattr("wxanalysis.pipeline.grid_integrity", fail)
    args = arguments(tmp_path)
    with pytest.raises(KeyError, match="injected"):
        run(*args)
    data = json.loads((args[0] / "manifest.json").read_text())
    assert data["status"] == "failed"
    assert data["failure"]["type"] == "KeyError"
    assert (args[0] / data["products"][0]["grid_file"]).read_bytes() == b"mock"
    assert not publishable(data)
