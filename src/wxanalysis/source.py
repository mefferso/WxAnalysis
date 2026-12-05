"""NOAA index discovery, exact byte selection, and bounded I/O."""

from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from datetime import timedelta
from functools import lru_cache
from itertools import groupby
from pathlib import Path
import re

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from .precipitation import ACCUMULATIONS


@dataclass(frozen=True)
class Record:
    offset: int
    cycle: str
    mnemonic: str
    level: str
    period: str


def http():
    session = requests.Session()
    retry = Retry(total=2, backoff_factor=0.7, status_forcelist=[429, 500, 502, 503, 504])
    session.mount("https://", HTTPAdapter(max_retries=retry))
    return session


@lru_cache(maxsize=128)
def index(url):
    with http() as session:
        response = session.get(url + ".idx", timeout=(8, 25))
        if response.status_code in (403, 404):
            return []
        response.raise_for_status()
    records = []
    for line in response.text.splitlines():
        fields = line.split(":")
        if len(fields) < 6 or not re.fullmatch(r"d=\d{10}", fields[2]):
            raise ValueError(f"Unrecognized index record for {url}: {line[:100]}")
        records.append(Record(int(fields[1]), fields[2][2:], *fields[3:6]))
    if records and (records[0].offset != 0 or records != sorted(records, key=lambda row: row.offset)):
        raise ValueError(f"Invalid offsets for {url}")
    return records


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
    eligible = [lead for lead in leads if lead <= maximum]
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
            if name in ACCUMULATIONS:
                interval = re.fullmatch(rf"(\d+)-{lead} hour acc fcst", record.period)
                if not interval or int(interval[1]) >= lead:
                    continue
            elif record.period not in {f"{lead} hour fcst", "anl" if lead == 0 else ""}:
                continue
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


def object_size(url):
    with http() as session:
        with session.get(f"{url}?wxanalysis_size=1", headers={"Range": "bytes=0-0"},
                         timeout=(8, 25), stream=True) as response:
            response.raise_for_status()
            match = re.fullmatch(r"bytes 0-0/(\d+)", response.headers.get("Content-Range", ""))
            if response.status_code != 206 or match is None:
                raise ValueError(f"Server did not report total GRIB size for {url}")
            return int(match[1])


def fetch_range(task, url, folder):
    start, stop, _ = task
    header = f"bytes={start}-{stop - 1}"
    with http() as session:
        for target in (url, f"{url}?wxanalysis_range={start}-{stop - 1}"):
            with session.get(target, headers={"Range": header, "Accept-Encoding": "identity"},
                             timeout=(8, 45), stream=True) as response:
                response.raise_for_status()
                expected = rf"bytes {start}-{stop - 1}/\d+"
                if response.status_code != 206 or not re.fullmatch(
                    expected, response.headers.get("Content-Range", "")
                ):
                    continue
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
    raise ValueError(f"Server did not return exact range for {url} {header}")


def download(tasks, url, folder):
    with ThreadPoolExecutor(max_workers=6) as pool:
        for start in range(0, len(tasks), 12):
            batch = tasks[start:start + 12]
            files = pool.map(lambda task: fetch_range(task, url, Path(folder)), batch)
            yield from zip(batch, files, strict=True)
