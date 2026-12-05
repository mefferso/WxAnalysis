"""Reproduce the Phase 4.1 source audit from NOAA byte ranges, outside WxAnalysis."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import re
from time import perf_counter

import eccodes as ec
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

CASES = {
    ("rap", "2026120521"): [*range(1, 10), *range(25, 37)],
    ("rap", "2026120500"): range(1, 10),
    ("rap", "2026120515"): range(1, 10),
    ("rap", "2026120409"): range(1, 10),
    ("hrrr", "2026120500"): range(1, 10),
    ("rrfs", "2026120500"): range(1, 10),
    ("refs", "2026120500"): range(1, 10),
}
LOCATIONS = {
    "KBTR": (30.5332, -91.1496), "KGPT": (30.4073, -89.0701),
    "KHDC": (30.5211, -90.4184), "KMSY": (29.9934, -90.258),
    "KMEM": (35.042, -89.977), "KATL": (33.6407, -84.4277),
    "KTLH": (30.3965, -84.3503), "KIAH": (29.99, -95.34), "KCLT": (35.214, -80.943),
}
KEYS = (
    "productDefinitionTemplateNumber", "typeOfStatisticalProcessing", "typeOfTimeIncrement",
    "indicatorOfUnitOfTimeRange", "indicatorOfUnitForTimeRange", "indicatorOfUnitForTimeIncrement",
    "numberOfTimeRange", "lengthOfTimeRange", "timeIncrement", "startStep", "endStep", "forecastTime",
    "validityDate", "validityTime", "generatingProcessIdentifier", "typeOfGeneratingProcess",
    "packingType", "bitsPerValue", "binaryScaleFactor", "decimalScaleFactor", "typeOfCompressionUsed",
    "numberOfForecastsInEnsemble", "derivedForecast", "units", "md5Section3",
)


def url_for(model, cycle, lead):
    date, hour = cycle[:8], cycle[8:]
    operations = "https://noaa-rrfs-ops-pds.s3.amazonaws.com"
    return {
        "rap": f"https://noaa-rap-pds.s3.amazonaws.com/rap.{date}/rap.t{hour}z.awp130pgrbf{lead:02d}.grib2",
        "hrrr": (f"https://noaa-hrrr-bdp-pds.s3.amazonaws.com/hrrr.{date}/conus/"
                 f"hrrr.t{hour}z.wrfprsf{lead:02d}.grib2"),
        "rrfs": f"{operations}/rrfs.{date}/{hour}/rrfs.t{hour}z.2dfld.3km.f{lead:03d}.conus.grib2",
        "refs": f"{operations}/refs.{date}/{hour}/ensprod/refs.t{hour}z.avrg.f{lead:02d}.conus.grib2",
    }[model]


def original_messages(model, cycle, lead, output):
    url = url_for(model, cycle, lead)
    results = []
    with requests.Session() as session:
        retry = Retry(total=2, backoff_factor=0.5, status_forcelist=[429, 500, 502, 503, 504])
        session.mount("https://", HTTPAdapter(max_retries=retry))
        inventory = session.get(url + ".idx", timeout=25)
        inventory.raise_for_status()
        lines = inventory.text.splitlines()
        for index, line in enumerate(lines):
            if not re.search(r":(?:APCP|ACPCP):surface:\d+-\d+ hour acc fcst", line):
                continue
            record = line.split(":")
            start = int(record[1])
            stop = next((int(item.split(":")[1]) for item in lines[index + 1:]
                         if int(item.split(":")[1]) > start), None)
            byte_range = f"{start}-{stop - 1 if stop is not None else ''}"
            path = output / f"{model}-{cycle}-{lead:03d}-{start}.grib2"
            if not path.exists():
                response = session.get(
                    url + "?wx41_raw=" + byte_range, headers={"Range": f"bytes={byte_range}"}, timeout=45,
                )
                response.raise_for_status()
                if (response.status_code != 206 or not response.headers.get("Content-Range", "").startswith(
                    f"bytes {start}-"
                ) or (stop is not None and len(response.content) != stop - start)):
                    raise ValueError(f"NOAA did not return exactly the requested byte range: {url} {byte_range}")
                path.write_bytes(response.content)
            raw = path.read_bytes()
            if not raw.startswith(b"GRIB") or not raw.endswith(b"7777"):
                raise ValueError(f"Invalid original GRIB range: {path}")
            handle = ec.codes_new_from_message(raw)
            try:
                if ec.codes_get(handle, "totalLength") != len(raw):
                    raise ValueError(f"Unexpected length of GRIB message: {path}")
                keys = {key: ec.codes_get(handle, key) for key in KEYS if ec.codes_is_defined(handle, key)}
                points = {}
                for station, (lat, lon) in LOCATIONS.items():
                    point = ec.codes_grib_find_nearest(handle, lat, lon + 360)[0]
                    points[station] = {key: point[key] for key in ("lat", "lon", "value", "index")}
                results.append({"model": model, "cycle": cycle, "lead": lead, "component": record[3],
                                "source": url, "index": line, "sha256": sha256(raw).hexdigest(),
                                "keys": keys, "points": points, "filename": path.name})
            finally:
                ec.codes_release(handle)
    return results


def comparisons(records):
    groups = defaultdict(dict)
    for item in records:
        keys = item["keys"]
        identity = (item["model"], item["cycle"], item["component"], keys["md5Section3"])
        window = keys["startStep"], keys["endStep"]
        if window in groups[identity]:
            raise ValueError(f"Duplicate original accumulation {identity} {window}")
        groups[identity][window] = item
    rows = []
    for (model, cycle, component, _), fields in groups.items():
        for (start, end), native in sorted(fields.items()):
            if end - start < 2:
                continue
            segments = [fields.get((hour - 1, hour)) for hour in range(start + 1, end + 1)]
            if not all(segments):
                continue
            for station, point in native["points"].items():
                def point_value(window):
                    prior = fields.get(window)
                    return prior["points"][station]["value"] if prior else None

                cumulative = point_value((0, end))
                previous_cumulative = point_value((0, start))
                previous_labeled = point_value((start - (end - start), start))
                rows.append({
                    "model": model, "cycle": cycle, "component": component, "station": station,
                    "start": start, "end": end, "native_mm": point["value"],
                    "hourly_sum_mm": sum(segment["points"][station]["value"] for segment in segments),
                    "same_end_run_total_mm": cumulative,
                    "successive_labeled_difference_mm": point["value"] - previous_labeled
                    if previous_labeled is not None else None,
                    "successive_run_total_difference_mm": cumulative - previous_cumulative
                    if cumulative is not None and previous_cumulative is not None else None,
                })
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="Directory for original GRIB ranges and JSON reports")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    jobs = [(model, cycle, lead, args.output) for (model, cycle), leads in CASES.items() for lead in leads]
    start = perf_counter()
    with ThreadPoolExecutor(max_workers=8) as pool:
        records = [item for job in pool.map(lambda params: original_messages(*params), jobs) for item in job]
    (args.output / "decoded.json").write_text(json.dumps(records, indent=2) + "\n")
    matched = comparisons(records)
    (args.output / "comparisons.json").write_text(json.dumps(matched, indent=2) + "\n")
    print(f"Decoded {len(records)} original messages from {len(jobs)} files in {perf_counter()-start:.1f} s")
    print(f"Wrote {len(matched)} matched station and interval comparisons")


if __name__ == "__main__":
    main()
