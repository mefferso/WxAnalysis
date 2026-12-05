"""Command-line entry point for local and GitHub Actions runs."""

import argparse
from datetime import UTC, datetime
from pathlib import Path

import yaml

from .pipeline import dump, run
from .source import discover, horizon


def load(directory, name):
    return yaml.safe_load((directory / f"{name}.yaml").read_text())


def parse_utc(value):
    timestamp = datetime.fromisoformat(value)
    if timestamp.tzinfo is None:
        raise ValueError(f"Expected UTC offset in {value}")
    timestamp = timestamp.astimezone(UTC)
    if (timestamp.minute, timestamp.second, timestamp.microsecond) != (0, 0, 0):
        raise ValueError(f"Expected an initialization on a whole UTC hour: {value}")
    return timestamp


def args_parser():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path("config"))
    parser.add_argument("--output", type=Path, default=Path("output"))
    parser.add_argument("--event", default="Gulf Coast forecast")
    parser.add_argument("--domain", default="regional", help="configured domain or W,S,E,N")
    parser.add_argument("--package", default="general")
    parser.add_argument("--models", default="hrrr,rap,rrfs")
    parser.add_argument("--cycles", type=int, default=1)
    parser.add_argument("--init", default="", help="ISO UTC anchor for discovery")
    parser.add_argument("--exact", action="append", default=[], metavar="MODEL=ISO_TIME")
    parser.add_argument("--leads", help="Comma-separated lead hours. Overrides horizon and interval.")
    parser.add_argument("--valid", help="Comma-separated exact UTC valid times for explicitly supplied cycles")
    parser.add_argument("--horizon", type=int, default=6)
    parser.add_argument("--interval", type=int, default=3)
    parser.add_argument("--vertical", choices=["pressure", "selected"], default="selected")
    parser.add_argument("--point", action="append", default=[], metavar="NAME,LAT,LON,ELEV_M")
    parser.add_argument("--download-mib", type=int, default=2500)
    parser.add_argument("--inventory-only", action="store_true")
    return parser


def main():
    parser = args_parser()
    args = parser.parse_args()
    try:
        models = load(args.config, "models")
        names = list(dict.fromkeys(item.strip().lower() for item in args.models.split(",")))
        if not set(names) <= models.keys():
            raise ValueError(f"Unknown model(s): {set(names) - models.keys()}")
        if not 0 < args.cycles <= 6 or not 0 < args.interval <= 60 or not 0 <= args.horizon <= 84:
            raise ValueError("Expected 1–6 cycles, a 1–60 hour interval, and a 0–84 hour horizon")
        if not 0 < args.download_mib <= 4096:
            raise ValueError("Expected a download budget between 1 and 4096 MiB")
        domains = load(args.config, "domains")
        bounds = domains.get(args.domain)
        if bounds is None:
            bounds = list(map(float, args.domain.split(",")))
        west, south, east, north = bounds
        if not (-180 <= west < east <= 180 and -90 <= south < north <= 90):
            raise ValueError("Invalid west,south,east,north bounds")
        package = load(args.config, "packages")[args.package]
        registry = load(args.config, "parameters")
        stations = load(args.config, "stations")
        for point in args.point:
            name, lat, lon, elevation = point.split(",")
            stations[name] = [float(lat), float(lon), float(elevation)]
        if args.vertical == "pressure":
            package["native_levels"] = []
        exact = {}
        for value in args.exact:
            model, stamp = value.split("=", 1)
            if model not in names:
                raise ValueError(f"Exact initialization is for an unselected model: {model}")
            exact.setdefault(model, []).append(parse_utc(stamp))
        anchor = parse_utc(args.init) if args.init else datetime.now(UTC)
        valids = [parse_utc(item) for item in args.valid.split(",")] if args.valid else []
        if valids and set(exact) != set(names):
            raise ValueError("--valid requires an exact initialization for every requested model")
        leads = sorted(set(map(int, args.leads.split(",")))) if args.leads else list(
            range(0, args.horizon + 1, args.interval)
        )
        if not leads or leads[0] < 0 or leads[-1] > 84:
            raise ValueError("Forecast leads must be between 0 and 84 hours")
        if args.output.exists():
            raise ValueError(f"Output path already exists: {args.output}")
    except (ValueError, KeyError, OSError, yaml.YAMLError) as exc:
        parser.error(str(exc))

    plan, unavailable, discovery = [], [], {}
    for model in names:
        spec = models[model]
        if model in exact:
            found, errors = sorted(set(exact[model]), reverse=True), []
            count = len(found)
        else:
            found, errors = discover(spec, anchor, args.cycles, leads[0])
            count = args.cycles
        discovery[model] = {
            "requested_cycle_count": count, "cycles": [point.isoformat() for point in found],
            "errors": errors,
        }
        for cycle in found:
            cycle_leads = sorted({int((valid - cycle).total_seconds() / 3600) for valid in valids}) if valids else leads
            for lead in cycle_leads:
                if lead < 0 or lead > horizon(spec, cycle) or cycle.hour % spec["interval"]:
                    unavailable.append({"model": model, "initialization": cycle.isoformat(), "lead_hour": lead,
                                        "reason": "outside configured model cycle or horizon"})
                    continue
                plan.append((model, spec, cycle, lead))
    manifest = run(args.output, plan, bounds, stations, package, registry, args.download_mib * 1024**2,
                   args.inventory_only, args.event)
    manifest.update(discovery=discovery, unavailable_leads=unavailable, requested_leads=[] if valids else leads,
                    package_name=args.package, requested_valid_times=[item.isoformat() for item in valids])
    coverage = {(model, cycle.isoformat()) for model, _, cycle, _ in plan}
    if manifest["status"] == "complete" and any(
        len(entry["cycles"]) < entry["requested_cycle_count"]
        or any((model, cycle) not in coverage for cycle in entry["cycles"])
        for model, entry in discovery.items()
    ):
        manifest["status"] = "partial"
    if args.inventory_only and not any(entry.get("inventory_fields") for entry in manifest["products"]):
        manifest["status"] = "failed"
    dump(args.output / "manifest.json", manifest)
    print(f"{manifest['status']}: {manifest['point_rows']:,} point rows")
    return 1 if manifest["status"] == "failed" else 0


if __name__ == "__main__":
    raise SystemExit(main())
