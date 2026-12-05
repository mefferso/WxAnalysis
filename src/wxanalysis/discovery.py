"""Find a single complete cycle per model for common UTC valid times."""

from collections import Counter
from datetime import timedelta
import re

import requests

from .pipeline import package_levels, product_selections, routes
from .source import horizon, index, inventory_digest, product_url, select


def _check_product(spec, product, cycle, lead, names, package, registry):
    url = product_url(spec, product, cycle, lead)
    selections, levels = product_selections(spec, {name: registry[name] for name in names}, package_levels(package))
    expected = {name: levels.get(level, [level]) for name, (_, level, _) in selections.items()}
    report = {"product": product, "inventory_url": url + ".idx", "expected": expected}
    try:
        records = index(url)
        selected = select(records, selections, levels, cycle, lead)
    except (requests.RequestException, ValueError, OSError) as exc:
        return {**report, "status": "inventory_error", "error": str(exc)}
    if not records:
        return {**report, "status": "inventory_unavailable"}
    fields = Counter((name, record.level, record.period) for record, name in selected.items())
    available = {}
    for name, level, _ in fields:
        available.setdefault(name, set()).add(level)
    missing = {name: [pattern for pattern in patterns
                      if not any(re.fullmatch(pattern, actual) for actual in available.get(name, ()))]
               for name, patterns in expected.items()}
    missing = {name: patterns for name, patterns in missing.items() if patterns}
    duplicates = [list(key) for key, count in sorted(fields.items()) if count > 1]
    return {**report, "status": "incomplete_fields" if missing or duplicates else "complete",
            "inventory_sha256": inventory_digest(records), "missing": missing, "duplicates": duplicates,
            "available": {name: sorted(actual) for name, actual in sorted(available.items())}}


def discover_valid(spec, anchor, count, valids, package, registry, *, strict_fields=False,
                   strict_levels=False, lookback_hours=30):
    """Search newest first from the UTC anchor, without mixing leads across cycles."""
    valids = sorted(set(valids))
    start = anchor.replace(minute=0, second=0, microsecond=0)
    candidate = min(start, valids[0])
    found, attempts = [], []
    last = start - timedelta(hours=lookback_hours)
    while candidate >= last and len(found) < count:
        cycle = candidate
        candidate -= timedelta(hours=1)
        if cycle.hour % spec["interval"]:
            continue
        leads = [int((valid - cycle).total_seconds() / 3600) for valid in valids]
        limit = horizon(spec, cycle)
        trial = {"initialization": cycle.isoformat(), "horizon_hours": limit,
                 "lead_hours": leads, "checks": []}
        attempts.append(trial)
        if max(leads) > limit or min(leads) < spec.get("minimum_lead", 0):
            trial["status"] = "outside_model_horizon"
            continue
        for valid, lead in reversed(list(zip(valids, leads, strict=True))):
            routed, omitted = routes(spec, package, registry, lead)
            absent = {product: names for product, names in routed.items() if product not in spec}
            routed = {product: names for product, names in routed.items() if product in spec}
            excluded_levels = {
                name: sorted(set(package["pressure_hpa"]) - set(supported))
                for name, supported in spec.get("pressure_availability", {}).items()
                if name in package["parameters"] and set(package["pressure_hpa"]) - set(supported)
            }
            check = {"valid_time": valid.isoformat(), "lead_hour": lead, "omitted_parameters": omitted,
                     "unconfigured_products": absent, "omitted_pressure_levels_hpa": excluded_levels, "products": []}
            trial["checks"].append(check)
            if (strict_fields and omitted) or (strict_levels and excluded_levels) or not routed:
                trial["status"] = "unavailable_requested_fields"
                break
            for product, names in routed.items():
                report = _check_product(spec, product, cycle, lead, names, package, registry)
                check["products"].append(report)
                if report["status"] != "complete":
                    trial["status"] = report["status"]
                    break
            if "status" in trial:
                break
        else:
            trial["status"] = "selected"
            found.append(cycle)
    return found, {
        "policy": "newest cycle with complete indexed fields at all requested UTC valid times",
        "anchor": anchor.isoformat(), "search_earliest": last.isoformat(),
        "lookback_hours": lookback_hours, "strict_explicit_fields": strict_fields,
        "strict_explicit_pressure_levels": strict_levels,
        "requested_valid_times": [valid.isoformat() for valid in valids], "attempts": attempts,
    }
