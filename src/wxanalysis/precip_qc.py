"""Additivity checks on explicitly encoded precipitation accumulation intervals."""

from collections import Counter, defaultdict
from contextlib import ExitStack
from dataclasses import dataclass
from numbers import Integral
import math

import h5netcdf
import numpy as np

ACCUMULATIONS = frozenset({"qpf", "convective_qpf"})
ENSEMBLE_ACCUMULATIONS = frozenset({"refs_qpf_mean_1h", "refs_qpf_mean_3h"})
ALL_ACCUMULATIONS = ACCUMULATIONS | ENSEMBLE_ACCUMULATIONS
WATER_UNITS = frozenset({"kg m**-2", "kg/m^2", "mm"})

STATUS = {
    "no_value": 0,
    "insufficient_evidence": 1,
    "consistent": 2,
    "non_additive": 3,
    "duplicate_interval": 4,
    "incompatible_provenance": 5,
    "ensemble_definition_unverified": 6,
    "invalid_amount": 7,
    "rap_window_unverified": 8,
    "nonlinear_ensemble_statistic": 9,
}
BLOCKED = frozenset({"non_additive", "duplicate_interval", "invalid_amount", "rap_window_unverified"})
BLOCKED_FLAGS = frozenset(STATUS[name] for name in BLOCKED)
# Allows upstream float arithmetic and decimal rounding beyond GRIB quantization.
# 0.01 mm per message is less than 0.0004 in of liquid equivalent.
ROUNDING_MM = 0.01


def packing_uncertainty(binary_scale, decimal_scale, bits_per_value, packing_type="grid_simple", *, compression=None):
    """Use a full GRIB quantization increment unless the field is encoded as constant."""
    if packing_type not in {"grid_simple", "grid_complex", "grid_complex_spatial_differencing", "grid_ccsds"} and not (
        packing_type == "grid_jpeg" and compression == 0
    ):
        raise ValueError(f"No verified source quantization bound for {packing_type} compression {compression}")
    if bits_per_value == 0 and packing_type in {"grid_simple", "grid_jpeg", "grid_ccsds"}:
        return 0.0
    return math.ldexp(1.0, binary_scale) * 10.0 ** -decimal_scale


def unverified_rap_window(model, source, component, start, end):
    return (model == "rap" and isinstance(source, str) and "awp130pgrbf" in source and component == "total"
            and start > 0 and end - start == 3)


@dataclass(frozen=True)
class Window:
    start: int
    end: int
    amount: object
    source: str
    packing_mm: float = 0.0
    known_risk: bool = False

    @property
    def error(self):
        return self.packing_mm + ROUNDING_MM

    def __post_init__(self):
        if self.end <= self.start or not math.isfinite(self.packing_mm) or self.packing_mm < 0:
            raise ValueError("Invalid accumulation window or packing uncertainty")


def _bounds(value):
    amount = np.asarray(value.amount, dtype=np.float64)
    valid = np.isfinite(amount) & (amount >= 0)
    return (np.where(valid, amount - value.error, -np.inf),
            np.where(valid, amount + value.error, np.inf))


def _partition_bounds(windows, start, end, shape, excluded=None):
    """Follow the interval DAG, keeping the tightest packing-aware bounds and witnesses.

    An edge is a whole source window. Joining edges at exactly equal endpoints
    rules out gaps, overlapping inputs and differencing by construction.
    """
    stops = defaultdict(list)
    for window in windows:
        if start <= window.start < window.end <= end and window is not excluded:
            stops[window.end].append(window)
    lowers, uppers = {start: np.zeros(shape)}, {start: np.zeros(shape)}
    paths_lower, paths_upper = {start: ()}, {start: ()}
    for stop in sorted(stops):
        for segment in sorted(stops[stop], key=lambda item: (item.start, item.source)):
            if segment.start not in lowers:
                continue
            low, high = _bounds(segment)
            low = low + lowers[segment.start]
            high = high + uppers[segment.start]
            if stop not in lowers:
                lowers[stop], uppers[stop] = np.full(shape, -np.inf), np.full(shape, np.inf)
            if not shape and low > lowers[stop]:
                paths_lower[stop] = (*paths_lower[segment.start], segment)
            if not shape and high < uppers[stop]:
                paths_upper[stop] = (*paths_upper[segment.start], segment)
            lowers[stop] = np.maximum(lowers[stop], low)
            uppers[stop] = np.minimum(uppers[stop], high)
    return (lowers.get(end, np.full(shape, -np.inf)), uppers.get(end, np.full(shape, np.inf)),
            paths_lower.get(end, ()), paths_upper.get(end, ()))


def _describe(path):
    return {
        "amount_mm": math.fsum(float(window.amount) for window in path),
        "tolerance_mm": math.fsum(window.error for window in path),
        "windows": [{"start_hour": window.start, "end_hour": window.end, "source": window.source,
                     "amount_mm": float(window.amount), "packing_mm": window.packing_mm} for window in path],
    }


def assess(windows, *, unchecked=None):
    """Audit each native window against the strongest complete alternative partition."""
    counts = Counter((window.start, window.end) for window in windows)
    unique = [window for window in windows if counts[window.start, window.end] == 1]
    for window in windows:
        amount = np.asarray(window.amount)
        valid = np.isfinite(amount) & (amount >= 0)
        status = np.where(np.isfinite(amount), STATUS["invalid_amount"], STATUS["no_value"]).astype("u1")
        alternatives = []
        if counts[window.start, window.end] > 1:
            status = np.where(valid, STATUS["duplicate_interval"], status).astype("u1")
        elif unchecked:
            status = np.where(valid, STATUS[unchecked], status).astype("u1")
        else:
            initial = "rap_window_unverified" if window.known_risk else "insufficient_evidence"
            status = np.where(valid, STATUS[initial], status).astype("u1")
            if window.end - window.start > 1:
                lower, upper, low_path, high_path = _partition_bounds(
                    unique, window.start, window.end, amount.shape, excluded=window,
                )
                checked = valid & np.isfinite(lower) & np.isfinite(upper)
                native_low, native_high = _bounds(window)
                mismatch = np.maximum(lower, native_low) > np.minimum(upper, native_high)
                status = np.where(checked, np.where(mismatch, STATUS["non_additive"], STATUS["consistent"]),
                                  status).astype("u1")
                if low_path:
                    alternatives.append(_describe(low_path))
                    if tuple(x.source for x in high_path) != tuple(x.source for x in low_path):
                        alternatives.append(_describe(high_path))
        yield status, alternatives


def total_paths(windows, start, end):
    """Explain complete scalar routes for a requested window, including one with no native field."""
    if not isinstance(start, Integral) or not isinstance(end, Integral) or start < 0 or end <= start:
        raise ValueError("Expected whole forecast hours with 0 <= start < end")
    contained = [window for window in windows if start <= window.start < window.end <= end]
    counts = Counter((window.start, window.end) for window in contained)
    duplicates = sorted([list(span) for span, count in counts.items() if count > 1])
    lower, upper, low_path, high_path = _partition_bounds(contained, start, end, ())
    native = [window for window in contained if (window.start, window.end) == (start, end)]
    witnesses = [path for path in (low_path, high_path) if path]
    witnesses.extend((window,) for window in native if np.isfinite(window.amount) and window.amount >= 0)
    _, _, alternate_low, alternate_high = _partition_bounds(
        [window for window in contained if (window.start, window.end) != (start, end)], start, end, (),
    )
    witnesses.extend(path for path in (alternate_low, alternate_high) if path)
    paths = {tuple(window.source for window in path): _describe(path) for path in witnesses}
    trusted = [window for window, (flag, _) in zip(contained, assess(contained), strict=True)
               if int(flag) not in BLOCKED_FLAGS]
    trusted_native = [window for window in trusted if (window.start, window.end) == (start, end)
                      and np.isfinite(window.amount) and window.amount >= 0]
    _, _, trusted_path, _ = _partition_bounds(trusted, start, end, ())
    chosen = (trusted_native[0],) if trusted_native else trusted_path
    if duplicates:
        status = "duplicate_interval"
    elif not low_path:
        status = "insufficient_evidence"
    elif lower > upper:
        status = "non_additive"
    elif not chosen:
        status = "rap_window_unverified"
    else:
        status = "consistent" if len(paths) > 1 else "single_path"
    return {"status": status, "canonical_mm": _describe(chosen)["amount_mm"] if chosen and status in {
        "single_path", "consistent"
    } else None, "paths": [{**paths[key], "method": "encoded_native" if len(key) == 1 else "exact_partition"}
                           for key in sorted(paths)], "duplicate_windows": duplicates}


def usable_grid(field):
    """Mask confirmed or structurally ambiguous data, retaining unchecked native data."""
    coordinate = field.attrs.get("precipitation_qc_coordinate")
    if not coordinate:
        attrs = field.attrs
        return not unverified_rap_window(attrs.get("model"), attrs.get("source"),
                                         "total" if attrs.get("parameter") == "qpf" else "",
                                         attrs.get("interval_start_hour", 0), attrs.get("lead_hour", 0))
    if coordinate not in field.coords:
        raise ValueError("Missing precipitation QC coordinate referenced by the field")
    return ~field.coords[coordinate].isin(list(BLOCKED_FLAGS))


def ensemble_integrity_status(fields):
    if all(field.get("ensemble_product_family") == "avrg" and field.get("ensemble_statistic") == "mean_pmm_blend"
           for field in fields):
        return "nonlinear_ensemble_statistic"
    return "ensemble_definition_unverified"


def grid_integrity(root, reports):
    """Attach compressed per-cell flags without rewriting the native fields."""
    groups = defaultdict(list)
    for report in reports:
        for field in report.get("accumulation_fields", []):
            family = (report["model"], report["product"], report["initialization"], field["precipitation_component"],
                      field["units"], field["grib_grid_id"], field["accumulation_source"])
            groups[family].append((report, field))
    for family, items in groups.items():
        with ExitStack() as stack:
            datasets = {}
            fields = []
            for report, field in items:
                if report["grid_file"] not in datasets:
                    datasets[report["grid_file"]] = stack.enter_context(
                        h5netcdf.File(root / report["grid_file"], "a")
                    )
                dataset = datasets[report["grid_file"]]
                name = field["variable"]
                source = dataset.variables[name]
                qc_name = name + "_integrity"
                flag = dataset.create_variable(qc_name, ("y", "x"), dtype="u1", compression="gzip", compression_opts=1)
                flag.attrs.update(long_name="Precipitation accumulation additivity QC",
                                  flag_values=np.array(list(STATUS.values()), dtype="u1"),
                                  flag_meanings=" ".join(STATUS))
                previous = source.attrs.get("coordinates", "")
                source.attrs["coordinates"] = f"{previous} {qc_name}".strip()
                source.attrs["precipitation_qc_coordinate"] = qc_name
                fields.append((source, flag, field, Counter(), dataset,
                               {"minimum": None, "maximum": None, "max_lat": None, "max_lon": None}))
            ny, nx = fields[0][0].shape
            tile_rows = max(1, 1_000_000 // (nx * len(fields)))
            unchecked = ensemble_integrity_status([field for _, field in items]) if family[0] == "refs" else None
            for first in range(0, ny, tile_rows):
                region = slice(first, first + tile_rows), slice(None)
                windows = [
                    Window(field["interval_start_hour"], field["interval_end_hour"], source[region],
                           field["source"] + f"#{field['grib_offset']}", field["packing_error_mm"],
                           unverified_rap_window(family[0], family[-1], family[3],
                                                 field["interval_start_hour"], field["interval_end_hour"]))
                    for source, _, field, _, _, _ in fields
                ]
                audited = assess(windows, unchecked=unchecked)
                for (_, flag, _, counts, dataset, extrema), window, (status, _) in zip(fields, windows, audited, strict=True):
                    flag[region] = status
                    counts.update(dict(enumerate(np.bincount(status.ravel(), minlength=len(STATUS)).tolist())))
                    values = np.asarray(window.amount, dtype=np.float64)
                    usable = np.isfinite(values) & ~np.isin(status, list(BLOCKED_FLAGS))
                    if usable.any():
                        minimum = float(np.min(values, where=usable, initial=np.inf))
                        maximum = float(np.max(values, where=usable, initial=-np.inf))
                        if extrema["minimum"] is None or minimum < extrema["minimum"]:
                            extrema["minimum"] = minimum
                        if extrema["maximum"] is None or maximum > extrema["maximum"]:
                            y, x = np.unravel_index(np.argmax(np.where(usable, values, -np.inf)), usable.shape)
                            extrema.update(maximum=maximum, max_lat=float(dataset.variables["latitude"][first + y, x]),
                                           max_lon=float(dataset.variables["longitude"][first + y, x]))
            for source, _, field, counts, _, extrema in fields:
                field["usable_extrema"] = extrema
                field["integrity_cells"] = {name: counts[code] for name, code in STATUS.items() if counts[code]}
                source.attrs["precipitation_integrity"] = (
                    "conflict_present" if any(counts[STATUS[key]] for key in BLOCKED)
                    else unchecked or "see_qc_coordinate"
                )
