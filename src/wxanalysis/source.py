"""NOAA index discovery, exact byte selection, and bounded I/O."""

from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from queue import SimpleQueue
from threading import local
from dataclasses import astuple, dataclass
from datetime import timedelta
from functools import lru_cache
from hashlib import sha256
from itertools import groupby
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import time, time_ns
import json
import logging
import sqlite3
import os
import re

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from .grib import HOURLY_MAXIMA, SNOW_ACCUMULATIONS
from .precipitation import ACCUMULATIONS
from .range_cache import configured_cache
from .refs import FIELDS as ENSEMBLE_FIELDS


LOG = logging.getLogger(__name__)


@dataclass(frozen=True)
class Record:
    offset: int
    cycle: str
    mnemonic: str
    level: str
    period: str
    tags: tuple[str, ...] = ()


def http():
    session = requests.Session()
    retry = Retry(total=2, backoff_factor=0.7, status_forcelist=[429, 500, 502, 503, 504])
    session.mount("https://", HTTPAdapter(max_retries=retry))
    return session


def _parse_index(url, body):
    records = []
    for line in body.splitlines():
        fields = line.split(":")
        if len(fields) < 6 or not re.fullmatch(r"d=\d{10}", fields[2]):
            raise ValueError(f"Unrecognized index record for {url}: {line[:100]}")
        records.append(Record(int(fields[1]), fields[2][2:], *fields[3:6], tuple(fields[6:])))
    if records and (records[0].offset != 0 or records != sorted(records, key=lambda row: row.offset)):
        raise ValueError(f"Invalid offsets for {url}")
    return records


CACHE_TTL = 600
MAX_INDEX_BYTES = 2 * 1024**2


class InventoryUnavailable(Exception):
    """Transient missing inventory; never retained by a positive cache."""


def index(url, *, revalidate=False):
    """Reuse positive discovery results, or fetch an independent origin inventory."""
    directory = os.environ.get("WXANALYSIS_CACHE_DIR")
    try:
        if revalidate:
            return _origin_index(url, _cache_path(url, directory), fresh=True)
        return _index(url, directory, int(time() // CACHE_TTL))
    except InventoryUnavailable:
        return []


def _cache_path(url, directory):
    return Path(directory) / "indexes" / (sha256(url.encode()).hexdigest() + ".idx") if directory else None


@lru_cache(maxsize=128)
def _index(url, cache_directory, _time_bucket):
    cache_path = _cache_path(url, cache_directory)
    if cache_path:
        try:
            age = time() - cache_path.stat().st_mtime
            if 0 <= age < CACHE_TTL and cache_path.stat().st_size <= MAX_INDEX_BYTES:
                records = _parse_index(url, cache_path.read_text())
                if records:
                    return records
        except FileNotFoundError:
            pass
        except (OSError, ValueError):
            LOG.warning("Ignoring unreadable discovery index %s", cache_path, exc_info=True)
    return _origin_index(url, cache_path)


def _origin_index(url, cache_path, *, fresh=False):
    request = {"params": {"wxanalysis_revalidate": time_ns()}, "headers": {"Cache-Control": "no-cache"}} if fresh else {}
    with http() as session:
        response = session.get(url + ".idx", timeout=(8, 25), **request)
        if response.status_code in (403, 404):
            raise InventoryUnavailable
        response.raise_for_status()
        if len(response.content) > MAX_INDEX_BYTES:
            raise ValueError(f"Index exceeds the configured size limit for {url}")
    body = response.text
    records = _parse_index(url, body)
    if not records:
        raise InventoryUnavailable
    if cache_path:
        temporary = None
        try:
            cache_path.parent.mkdir(parents=True, exist_ok=True)
            with NamedTemporaryFile(mode="w", dir=cache_path.parent, delete=False) as stream:
                temporary = Path(stream.name)
                stream.write(body)
            temporary.replace(cache_path)
        except OSError:
            LOG.warning("Cannot write discovery index %s", cache_path, exc_info=True)
        finally:
            if temporary is not None:
                temporary.unlink(missing_ok=True)
    return records


def inventory_digest(records):
    payload = json.dumps([astuple(record) for record in records], separators=(",", ":"))
    return sha256(payload.encode()).hexdigest()


def product_url(model, product, cycle, lead):
    return model[product].format(date=cycle.strftime("%Y%m%d"), cycle=f"{cycle.hour:02d}", lead=lead)


def horizon(model, cycle):
    if cycle.hour in model["extended_cycles"]:
        return model["extended_horizon"]
    return model["short_horizon"]


def discover(model, anchor, count, leads, products):
    """Find cycles with an inventory for every requested lead within their horizon."""
    candidate = anchor.replace(minute=0, second=0, microsecond=0)
    found, errors = [], []
    maximum = max(model["short_horizon"], model.get("extended_horizon", 0))
    eligible = [lead for lead in leads if model.get("minimum_lead", 0) <= lead <= maximum]
    while candidate >= anchor - timedelta(hours=30) and len(found) < count and eligible:
        if candidate.hour % model["interval"] == 0 and max(eligible) <= horizon(model, candidate):
            # Test the slowest lead first so an in-progress cycle can be skipped quickly.
            urls = [product_url(model, product, candidate, lead)
                    for lead in reversed(eligible) for product in products(lead)]
            try:
                if urls and all(index(url) for url in urls):
                    found.append(candidate)
            except (requests.RequestException, ValueError) as exc:
                errors.append(str(exc))
        candidate -= timedelta(hours=1)
    return found, errors


def select(records, parameters, levels, cycle, lead):
    """Return configured names for exact index identities and intervals."""
    selected = {}
    for record in records:
        if record.cycle != cycle.strftime("%Y%m%d%H"):
            raise ValueError("Inventory initialization differs from the requested cycle")
        for name, (mnemonic, level_type, _) in parameters.items():
            if not re.fullmatch(mnemonic, record.mnemonic):
                continue
            patterns = levels[level_type] if level_type in levels else [level_type]
            if not any(re.fullmatch(pattern, record.level) for pattern in patterns):
                continue
            ensemble = ENSEMBLE_FIELDS.get(name)
            if ensemble and (ensemble.index_tag not in record.tags or (
                ensemble.threshold is not None and "Neighborhood Probability" in record.tags
            )):
                continue
            if name in (ACCUMULATIONS | SNOW_ACCUMULATIONS) or (ensemble and ensemble.accumulation_hours):
                interval = re.fullmatch(rf"(\d+)-{lead} hour acc fcst", record.period)
                if (not interval or int(interval[1]) >= lead
                        or (ensemble and lead - int(interval[1]) != ensemble.accumulation_hours)):
                    continue
            elif name in HOURLY_MAXIMA:
                if lead <= 0 or record.period != f"{lead - 1}-{lead} hour max fcst":
                    continue
            elif record.period != (f"{lead} hour fcst") and not (lead == 0 and record.period == "anl"):
                continue
            if record in selected:
                raise ValueError(f"Ambiguous GRIB index match at {record.offset}: {selected[record]} and {name}")
            selected[record] = name
    return selected


def ranges(records, selected, total):
    groups = [list(group) for _, group in groupby(records, key=lambda row: row.offset)]
    result = []
    for i, group in enumerate(groups):
        if not any(row in selected for row in group):
            continue
        start = group[0].offset
        stop = groups[i + 1][0].offset if i + 1 < len(groups) else total
        if stop <= start:
            raise ValueError("Invalid GRIB message length")
        result.append((start, stop, group))
    return result


@dataclass(frozen=True)
class ObjectRevision:
    size: int
    etag: str | None = None
    version: str | None = None

    @property
    def status(self):
        return "validated_ranges" if self.etag or self.version else "unverified_no_strong_validator"


def object_revision(url):
    """Probe the original GRIB object before reading any selected message."""
    with http() as session:
        with session.get(url, params={"wxanalysis_object_probe": time_ns()},
                         headers={"Range": "bytes=0-0", "Cache-Control": "no-cache", "Accept-Encoding": "identity"},
                         timeout=(8, 25), stream=True) as response:
            response.raise_for_status()
            match = re.fullmatch(r"bytes 0-0/(\d+)", response.headers.get("Content-Range", ""))
            if response.status_code != 206 or match is None:
                raise ValueError(f"Server did not report total GRIB size for {url}")
            etag = response.headers.get("ETag", "")
            version = response.headers.get("x-amz-version-id")
            return ObjectRevision(int(match[1]), etag if re.fullmatch(r'"[^"]+"', etag) else None,
                                  version if version and version != "null" else None)


def object_size(url):
    return object_revision(url).size


def fetch_range(task, url, folder, revision=None, *, session=None):
    start, stop, _ = task
    revision = revision or object_revision(url)
    header = f"bytes={start}-{stop - 1}"
    headers = {"Range": header, "Accept-Encoding": "identity"}
    if revision.etag:
        headers["If-Match"] = revision.etag
    params = {"wxanalysis_range": f"{start}-{stop - 1}"}
    if revision.version:
        params["versionId"] = revision.version
    with (http() if session is None else nullcontext(session)) as session:
        with session.get(url, params=params, headers=headers, timeout=(8, 45), stream=True) as response:
            if response.status_code == 412:
                raise ValueError(f"GRIB object revision changed for {url}")
            response.raise_for_status()
            if response.status_code != 206 or response.headers.get("Content-Range") != (
                f"bytes {start}-{stop - 1}/{revision.size}"
            ):
                raise ValueError(f"Server did not return the expected exact range and object size for {url} {header}")
            if ((revision.etag and response.headers.get("ETag") != revision.etag)
                    or (revision.version and response.headers.get("x-amz-version-id") != revision.version)):
                raise ValueError(f"GRIB object revision changed or was not confirmed for {url} {header}")
            path = folder / f"{start}.grib2"
            remaining = stop - start
            with path.open("wb") as output:
                for chunk in response.iter_content(chunk_size=128 * 1024):
                    remaining -= len(chunk)
                    if remaining < 0:
                        raise ValueError(f"Oversized ranged response for {url}")
                    output.write(chunk)
            with path.open("rb") as stream:
                magic = stream.read(4)
            if remaining or magic != b"GRIB":
                raise ValueError(f"Truncated or invalid GRIB message for {url} {header}")
            return path


def download(tasks, url, folder, revision, *, metrics=None):
    """Reuse one HTTP session per worker and cache only strongly pinned ranges."""
    cache = configured_cache()
    clients = SimpleQueue()
    worker = local()
    folder = Path(folder)
    if metrics is None:
        metrics = {}
    metrics.update(cache_enabled=cache is not None, cache_hits=0, cache_misses=0, cache_bypassed=0,
                   cache_errors=0, cached_bytes=0, origin_range_bytes=0, origin_range_requests=0,
                   cache_revision_rechecks=0)

    def fetch(task):
        start, stop, _ = task
        path = folder / f"{start}.grib2"
        key = cache.key(url, revision, start, stop) if cache else None
        eligible = cache is not None and cache.supports(key, stop - start)
        outcome = "miss" if eligible else "bypass"
        if eligible:
            try:
                outcome = cache.read(key, stop - start, path)
            except (OSError, sqlite3.Error):
                outcome = "corrupt"
                LOG.warning("Cannot read cached GRIB range for %s at %d", url, start, exc_info=True)
            if outcome == "hit":
                return path, outcome, False
            if outcome == "corrupt":
                LOG.warning("Refetching corrupt GRIB cache entry for %s at %d", url, start)
        if not hasattr(worker, "session"):
            worker.session = http()
            clients.put(worker.session)
        path = fetch_range(task, url, folder, revision, session=worker.session)
        write_error = False
        if eligible:
            try:
                cache.write(key, path)
            except (OSError, sqlite3.Error):
                LOG.warning("Cannot cache GRIB range for %s at %d", url, start, exc_info=True)
                write_error = True
        return path, outcome, write_error

    try:
        with ThreadPoolExecutor(max_workers=6) as pool:
            for start in range(0, len(tasks), 12):
                batch = tasks[start:start + 12]
                for task, (path, outcome, write_error) in zip(batch, pool.map(fetch, batch), strict=True):
                    length = task[1] - task[0]
                    if outcome == "hit":
                        metrics["cache_hits"] += 1
                        metrics["cached_bytes"] += length
                    else:
                        metrics["origin_range_requests"] += 1
                        metrics["origin_range_bytes"] += length
                        metrics["cache_bypassed" if outcome == "bypass" else "cache_misses"] += 1
                        metrics["cache_errors"] += int(outcome == "corrupt" or write_error)
                    yield task, path
        if metrics["cache_hits"]:
            # Revalidate again after reading cached bytes to detect mid-product revisions.
            metrics["cache_revision_rechecks"] += 1
            if object_revision(url) != revision:
                raise ValueError(f"GRIB object revision changed during cached reads for {url}")
    finally:
        while not clients.empty():
            clients.get().close()
