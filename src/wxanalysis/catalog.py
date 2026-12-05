"""Search local WxAnalysis manifests and compact hosted artifact records."""

import argparse
from datetime import UTC, datetime
import json
from pathlib import Path

from .pipeline import dump


def summarize(manifest):
    products = []
    for row in manifest["products"]:
        products.append({key: row.get(key) for key in
                         ("model", "product", "initialization", "valid_time", "status", "available", "grid_file")})
    return {
        "schema_version": 1, "event": manifest["event"], "status": manifest["status"],
        "created_at": manifest["created_at"], "package": manifest["package_name"],
        "bounds_west_south_east_north": manifest["bounds_west_south_east_north"],
        "artifact": manifest.get("artifact"), "products": products,
    }


def search(roots, *, text="", model=None, parameter=None, valid=None, initialization=None,
           bounds=None, status=None, now=None):
    now = now or datetime.now(UTC)
    candidates = {}
    for root in roots:
        if root.is_file():
            paths = [root]
        else:
            paths = sorted(set(root.rglob("manifest.json")) | set(root.glob("**/catalog/*.json")))
        for path in paths:
            data = json.loads(path.read_text())
            if "products" not in data:
                continue
            entry = summarize(data) if "package_name" in data else data
            artifact = entry.get("artifact")
            key = (entry["event"], entry["created_at"], artifact["id"] if artifact else str(path))
            candidates[key] = {**entry, "catalog_source": str(path)}
    results = []
    for entry in candidates.values():
        if (text.casefold() not in entry["event"].casefold()
                or (status and entry["status"] != status)):
            continue
        if bounds:
            west, south, east, north = entry["bounds_west_south_east_north"]
            w, s, e, n = bounds
            if west > e or east < w or south > n or north < s:
                continue
        matched = []
        for product in entry["products"]:
            if ((model and product["model"] != model)
                    or (parameter and parameter not in (product.get("available") or ()))
                    or (valid and datetime.fromisoformat(product["valid_time"]) != valid)
                    or (initialization and datetime.fromisoformat(product["initialization"]) != initialization)):
                continue
            matched.append(product)
        if not matched and any((model, parameter, valid, initialization)):
            continue
        artifact = entry.get("artifact")
        expiry = artifact.get("expected_expiration") if artifact else None
        results.append({**entry, "products": matched, "artifact_past_expected_expiry":
                        datetime.fromisoformat(expiry) <= now if expiry else None})
    return sorted(results, key=lambda row: (row["created_at"], row["event"]), reverse=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="+", help="Export root, published directory, or manifest path")
    parser.add_argument("--text", default="")
    parser.add_argument("--model")
    parser.add_argument("--parameter")
    parser.add_argument("--valid")
    parser.add_argument("--initialization")
    parser.add_argument("--bounds", nargs=4, type=float, metavar=("W", "S", "E", "N"))
    parser.add_argument("--status", choices=["complete", "partial", "inventory", "failed"])
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    from .cli import parse_utc

    if args.bounds:
        w, s, e, n = args.bounds
        if not (-180 <= w < e <= 180 and -90 <= s < n <= 90):
            parser.error("Expected west south east north bounds")
    result = search(args.root, text=args.text, model=args.model, parameter=args.parameter,
                    valid=parse_utc(args.valid) if args.valid else None,
                    initialization=parse_utc(args.initialization) if args.initialization else None,
                    bounds=args.bounds, status=args.status)
    if args.output:
        dump(args.output, result)
    else:
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
