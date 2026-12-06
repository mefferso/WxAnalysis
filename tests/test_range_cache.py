from concurrent.futures import ThreadPoolExecutor
import sqlite3

import pytest

from wxanalysis import source
from wxanalysis.range_cache import RangeCache


def test_atomic_cache_eviction_integrity_and_revision_key(tmp_path):
    cache = RangeCache(tmp_path, 24)
    revision = source.ObjectRevision(44, '"etag"')
    file = tmp_path / 'from-origin'
    file.write_bytes(b'GRIBmore')
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(lambda i: cache.write(cache.key("url", revision, i, i+8), file), range(8)))
    with sqlite3.connect(cache.path) as db:
        keys = db.execute("SELECT key FROM ranges").fetchall()
        assert len(keys) == 3
        key = keys[-1][0]
        db.execute("UPDATE ranges SET body=? WHERE key=?", (b"GRIBoops", key))
    assert cache.read(key, 8, tmp_path / "out") == "corrupt"
    assert cache.read(key, 8, tmp_path / "out") == "miss"
    assert cache.key("url", source.ObjectRevision(44), 0, 8) is None
    assert cache.key("url", revision, 0, 8) != cache.key("url", source.ObjectRevision(44, '"next"'), 0, 8)


def test_cache_hit_requires_revalidation_and_mismatches_abort(tmp_path, monkeypatch):
    monkeypatch.setenv("WXANALYSIS_RANGE_CACHE_DIR", str(tmp_path / "cache"))
    first = source.ObjectRevision(40, '"first"')
    newer = source.ObjectRevision(40, '"second"')
    tasks = [(0, 8, [])]
    calls = []

    def fetched(task, url, folder, revision, **kwargs):
        calls.append(revision)
        file = folder / "0.grib2"
        file.write_bytes(b"GRIBmore")
        return file

    monkeypatch.setattr(source, "fetch_range", fetched)
    metrics = {}
    item = list(source.download(tasks, "https://origin.example/grib", tmp_path, first, metrics=metrics))
    item[0][1].unlink()
    assert (metrics["cache_misses"], metrics["origin_range_bytes"]) == (1, 8)
    monkeypatch.setattr(source, "object_revision", lambda _: first)
    item = list(source.download(tasks, "https://origin.example/grib", tmp_path, first, metrics=metrics))
    item[0][1].unlink()
    assert calls == [first]
    assert (metrics["cache_hits"], metrics["origin_range_bytes"], metrics["cache_revision_rechecks"]) == (1, 0, 1)
    monkeypatch.setattr(source, "object_revision", lambda _: newer)
    with pytest.raises(ValueError, match="revision changed"):
        list(source.download(tasks, "https://origin.example/grib", tmp_path, first, metrics=metrics))


def test_leads_discovery_requires_selected_fields(monkeypatch):
    from datetime import UTC, datetime
    from wxanalysis import discovery

    def index(url):
        stamp = "20261205" + url.split("/")[1]
        wrong = "03" in stamp[-2:]
        return [source.Record(0, stamp, "DPT" if wrong else "TMP", "2 m above ground", "1 hour fcst")]

    monkeypatch.setattr(discovery, "index", index)
    spec = {"grid": "grid/{cycle}/{lead}", "interval": 1, "short_horizon": 18, "extended_cycles": []}
    package = {"parameters": ["temperature_2m"], "pressure_hpa": [], "native_levels": []}
    registry = {"temperature_2m": ["TMP", "2 m above ground", [0, 0, 0]]}
    cycles, detail = discovery.discover_leads(spec, datetime(2026, 12, 5, 3, tzinfo=UTC), 1, [1], package, registry)
    assert [cycle.hour for cycle in cycles] == [2]
    assert [row["status"] for row in detail["attempts"]] == ["incomplete_fields", "selected"]
