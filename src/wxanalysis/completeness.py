"""One dataset completeness policy for programmatic runs and publication."""

from datetime import datetime


def finalize(manifest, plan, *, inventory_only=False, discovery=None, unavailable=(), valids=(),
             required=(), explicit_gaps=None, expected_inventories=None, strict_leads=False):
    discovery = discovery or {}
    explicit_gaps = explicit_gaps or {}
    expected_inventories = expected_inventories or {}
    for report in manifest["products"]:
        identity = tuple(report[key] for key in ("model", "initialization", "valid_time", "product")) if expected_inventories else ()
        digest = expected_inventories.get(identity)
        if digest and report.get("inventory_sha256") != digest and report["status"] in {"complete", "inventory"}:
            report.update(status="changed_inventory",
                          error="NOAA inventory changed between cycle discovery and ingestion; rerun discovery")
    if manifest["status"] in {"complete", "inventory"} and any(
        report["status"] == "changed_inventory" for report in manifest["products"]
    ):
        manifest["status"] = "partial"
    if explicit_gaps:
        manifest["explicit_coverage_gaps"] = [
            {"model": model, "initialization": cycle, "valid_time": valid, "unsatisfied_fields": fields}
            for (model, cycle, valid), fields in explicit_gaps.items()
        ]
        if manifest["status"] in {"complete", "inventory"}:
            manifest["status"] = "partial"
    if valids:
        by_time = {}
        for report in manifest["products"]:
            identity = (report["model"], report["initialization"], report["valid_time"])
            by_time.setdefault(identity, []).append(report)
        omitted = {(item["model"], item["initialization"], item["lead_hour"]) for item in unavailable}
        exact_coverage = []
        for model, cycle, valid in required:
            reports = by_time.get((model, cycle, valid), [])
            lead = int((datetime.fromisoformat(valid) - datetime.fromisoformat(cycle)).total_seconds() / 3600)
            successful = [r for r in reports if r["status"] == "complete" and r.get("available")]
            gaps = explicit_gaps.get((model, cycle, valid), [])
            if (model, cycle, lead) in omitted:
                status = "outside_model_horizon"
            elif gaps:
                status = "incomplete_requested_fields"
            elif inventory_only:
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
    if strict_leads and unavailable and manifest["status"] in {"complete", "inventory"}:
        manifest["status"] = "partial"
    coverage = {(model, cycle.isoformat()) for model, _, cycle, _ in plan}
    if manifest["status"] == "complete" and any(
        len(entry["cycles"]) < entry["requested_cycle_count"]
        or any((model, cycle) not in coverage for cycle in entry["cycles"])
        for model, entry in discovery.items()
    ):
        manifest["status"] = "partial"
    if inventory_only and any(report["status"] == "changed_inventory" for report in manifest["products"]):
        manifest["status"] = "partial"
    if inventory_only and not any(entry.get("inventory_fields") for entry in manifest["products"]):
        manifest["status"] = "failed"

    return manifest


def publishable(manifest):
    if manifest.get("status") != "complete" or manifest.get("explicit_coverage_gaps"):
        return False
    if any(product.get("status") != "complete" and not product.get("expected_limitation")
           for product in manifest.get("products", ())):
        return False
    if any(product.get("grib_object", {}).get("identity") == "unverified_no_strong_validator"
           for product in manifest.get("products", ())):
        return False
    coverage = manifest.get("exact_coverage", ())
    return (not manifest.get("requested_valid_times") or bool(coverage)) and all(
        row["status"] == "complete" for row in coverage)
