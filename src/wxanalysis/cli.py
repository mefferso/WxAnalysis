"""Command-line entry point for local and GitHub Actions runs."""

import argparse
from datetime import UTC, datetime, timedelta
from pathlib import Path
from time import perf_counter

import yaml

from .discovery import discover_valid
from .pipeline import dump, excluded_pressure_levels, routes, run
from .refs import FIELDS as ENSEMBLE_FIELDS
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
    parser.add_argument("--parameters", help="Override gridded field names with a comma-separated list")
    parser.add_argument("--pressure-levels", help="Override pressure levels in hPa")
    parser.add_argument("--models", default="hrrr,rap,rrfs")
    parser.add_argument("--cycles", type=int, default=1)
    parser.add_argument("--init", default="", help="ISO UTC anchor for discovery")
    parser.add_argument("--exact", action="append", default=[], metavar="MODEL=ISO_TIME")
    window = parser.add_mutually_exclusive_group()
    window.add_argument("--leads", help="Comma-separated lead hours. Overrides horizon and interval.")
    window.add_argument("--valid", help="Comma-separated UTC valid times. Discover cycles unless --exact is supplied.")
    parser.add_argument("--lookback-hours", type=int, default=30, help="Maximum valid-time discovery lookback from --init")
    parser.add_argument("--horizon", type=int, default=6)
    parser.add_argument("--interval", type=int, default=3)
    parser.add_argument("--vertical", choices=["pressure", "selected"], default="selected")
    parser.add_argument("--point", action="append", default=[], metavar="NAME,LAT,LON,ELEV_M")
    parser.add_argument("--download-mib", type=int, default=2500)
    parser.add_argument("--inventory-only", action="store_true")
    parser.add_argument("--verification-mask", action="store_true",
                        help="Include the native LAND field for METAR representativeness")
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
        if not 1 <= args.lookback_hours <= 168:
            raise ValueError("Expected a discovery lookback between 1 and 168 hours")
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
        if args.parameters:
            package["parameters"] = list(dict.fromkeys(name.strip() for name in args.parameters.split(",")))
        if args.verification_mask and "refs" not in names and "land_mask" not in package["parameters"]:
            package["parameters"].append("land_mask")
        if args.pressure_levels:
            package["pressure_hpa"] = sorted(set(map(int, args.pressure_levels.split(","))))
        if not set(package["parameters"]) <= registry.keys() or any(
            registry[name][1] == "native" for name in package["parameters"]
        ):
            raise ValueError("Unknown or non-gridded parameter")
        ensemble_names = set(package["parameters"]) & ENSEMBLE_FIELDS.keys()
        if ("refs" in names or ensemble_names) and (names != ["refs"] or not ensemble_names
                                                     or ensemble_names != set(package["parameters"])):
            raise ValueError("Request REFS separately with --models refs --package refs and REFS fields")
        if not all(1 <= level <= 1100 for level in package["pressure_hpa"]):
            raise ValueError("Pressure levels must be between 1 and 1100 hPa")
        stations = load(args.config, "stations")
        for point in args.point:
            name, lat, lon, elevation = point.split(",")
            stations[name] = [float(lat), float(lon), float(elevation)]
        if args.vertical == "pressure" or not any(
            south <= lat <= north and west <= lon <= east for lat, lon, _ in stations.values()
        ):
            package["native_levels"] = []
        exact = {}
        for value in args.exact:
            model, stamp = value.split("=", 1)
            if model not in names:
                raise ValueError(f"Exact initialization is for an unselected model: {model}")
            exact.setdefault(model, []).append(parse_utc(stamp))
        anchor = parse_utc(args.init) if args.init else datetime.now(UTC)
        valids = sorted({parse_utc(item) for item in args.valid.split(",")}) if args.valid else []
        leads = sorted(set(map(int, args.leads.split(",")))) if args.leads else list(
            range(0, args.horizon + 1, args.interval)
        )
        if not leads or leads[0] < 0 or leads[-1] > 84:
            raise ValueError("Forecast leads must be between 0 and 84 hours")
        if args.output.exists():
            raise ValueError(f"Output path already exists: {args.output}")
    except (ValueError, KeyError, OSError, yaml.YAMLError) as exc:
        parser.error(str(exc))

    plan, unavailable, discovery, required = [], [], {}, []
    explicit_gaps = {}
    discovery_started = perf_counter()
    for model in names:
        spec = models[model]
        details = {}
        if model in exact:
            found, errors = sorted(set(exact[model]), reverse=True), []
            count = len(found)
        elif valids:
            found, details = discover_valid(
                spec, anchor, args.cycles, valids, package, registry,
                strict_fields=bool(args.parameters), strict_levels=bool(args.pressure_levels),
                lookback_hours=args.lookback_hours,
            )
            count, errors = args.cycles, []
        else:
            def products(lead):
                routed, _ = routes(spec, package, registry, lead)
                return [product for product in routed if product in spec]

            found, errors = discover(spec, anchor, args.cycles, leads, products)
            count = args.cycles
        discovery[model] = {
            "requested_cycle_count": count, "cycles": [point.isoformat() for point in found],
            "errors": errors, **details,
        }
        for cycle in found:
            cycle_leads = sorted({int((valid - cycle).total_seconds() / 3600) for valid in valids}) if valids else leads
            for lead in cycle_leads:
                if valids:
                    required.append((model, cycle.isoformat(), (cycle + timedelta(hours=lead)).isoformat()))
                if lead < spec.get("minimum_lead", 0) or lead > horizon(spec, cycle) or cycle.hour % spec["interval"]:
                    unavailable.append({"model": model, "initialization": cycle.isoformat(), "lead_hour": lead,
                                        "reason": "outside configured model cycle or horizon"})
                    continue
                if model in exact:
                    _, omitted_fields = routes(spec, package, registry, lead)
                    missing = [{"parameter": name, "reason": reason} for name, reason in sorted(omitted_fields.items())
                               if args.parameters]
                    if args.pressure_levels:
                        missing.extend({"parameter": name, "levels_hpa": levels,
                                        "reason": "requested pressure levels not supported"}
                                       for name, levels in sorted(excluded_pressure_levels(spec, package).items()))
                    if missing:
                        explicit_gaps[model, cycle.isoformat(), (cycle + timedelta(hours=lead)).isoformat()] = missing
                plan.append((model, spec, cycle, lead))
    discovery_seconds = perf_counter() - discovery_started
    manifest = run(args.output, plan, bounds, stations, package, registry, args.download_mib * 1024**2,
                   args.inventory_only, args.event)
    manifest.update(discovery=discovery, unavailable_leads=unavailable, requested_leads=[] if valids else leads,
                    package_name=args.package, requested_valid_times=[item.isoformat() for item in valids])
    manifest.setdefault("timing_seconds", {})["cycle_discovery"] = round(discovery_seconds, 6)
    if any(entry.get("attempts") is not None for entry in discovery.values()):
        dump(args.output / "discovery.json", {
            "schema_version": 1, "package": package, "models": discovery,
        })
    if explicit_gaps:
        manifest["explicit_coverage_gaps"] = [
            {"model": model, "initialization": cycle, "valid_time": valid, "unsatisfied_fields": fields}
            for (model, cycle, valid), fields in explicit_gaps.items()
        ]
        if manifest["status"] in {"complete", "inventory"}:
            manifest["status"] = "partial"
    if valids:
        expected_inventories = {
            (model, trial["initialization"], check["valid_time"], product["product"]): product["inventory_sha256"]
            for model, details in discovery.items()
            for trial in details.get("attempts", ()) if trial["status"] == "selected"
            for check in trial["checks"] for product in check["products"]
        }
        by_time = {}
        for report in manifest["products"]:
            identity = (report["model"], report["initialization"], report["valid_time"])
            expected_digest = expected_inventories.get((*identity, report["product"]))
            if expected_digest and report.get("inventory_sha256") != expected_digest and report["status"] in {
                "complete", "inventory"
            }:
                report["status"] = "changed_inventory"
                report["error"] = "NOAA inventory changed between cycle discovery and ingestion; rerun discovery"
            by_time.setdefault(identity, []).append(report)
        omitted = {(item["model"], item["initialization"], item["lead_hour"]) for item in unavailable}
        exact_coverage = []
        for model, cycle, valid in required:
            reports = by_time.get((model, cycle, valid), [])
            lead = int((parse_utc(valid) - parse_utc(cycle)).total_seconds() / 3600)
            successful = [r for r in reports if r["status"] == "complete" and r.get("available")]
            gaps = explicit_gaps.get((model, cycle, valid), [])
            if (model, cycle, lead) in omitted:
                status = "outside_model_horizon"
            elif gaps:
                status = "incomplete_requested_fields"
            elif args.inventory_only:
                status = "inventory" if any(r.get("inventory_fields") for r in reports) else "missing"
                if any(r["status"] == "changed_inventory" for r in reports):
                    status = "incomplete"
            elif successful and all(r["status"] == "complete" or r.get("expected_limitation") for r in reports):
                status = "complete"
            else:
                status = "incomplete"
            exact_coverage.append({"model": model, "initialization": cycle, "valid_time": valid,
                                   "lead_hour": lead, "status": status,
                                   "products": {r["product"]: r["status"] for r in reports},
                                   **({"unsatisfied_fields": gaps} if gaps else {})})
        for model, entry in discovery.items():
            for _ in range(entry["requested_cycle_count"] - len(entry["cycles"])):
                exact_coverage.extend({"model": model, "initialization": None, "valid_time": valid.isoformat(),
                                       "lead_hour": None, "status": "no_complete_cycle", "products": {}}
                                      for valid in valids)
        manifest["exact_coverage"] = exact_coverage
        if manifest["status"] == "complete" and any(r["status"] != "complete" for r in exact_coverage):
            manifest["status"] = "partial"
    coverage = {(model, cycle.isoformat()) for model, _, cycle, _ in plan}
    if manifest["status"] == "complete" and any(
        len(entry["cycles"]) < entry["requested_cycle_count"]
        or any((model, cycle) not in coverage for cycle in entry["cycles"])
        for model, entry in discovery.items()
    ):
        manifest["status"] = "partial"
    if args.inventory_only and any(report["status"] == "changed_inventory" for report in manifest["products"]):
        manifest["status"] = "partial"
    if args.inventory_only and not any(entry.get("inventory_fields") for entry in manifest["products"]):
        manifest["status"] = "failed"
    dump(args.output / "manifest.json", manifest)
    print(f"{manifest['status']}: {manifest['point_rows']:,} point rows")
    return {"failed": 1, "partial": 2}.get(manifest["status"], 0)


if __name__ == "__main__":
    raise SystemExit(main())
