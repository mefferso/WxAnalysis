"""Definitions and GRIB validation for native NOAA REFS fields."""

from dataclasses import dataclass
import re
from urllib.parse import urlsplit

import numpy as np

from .grib import get


FAMILIES = {
    "ensemble_mean": "avrg",
    "ensemble_simple_mean": "mean",
    "ensemble_spread": "sprd",
    "ensemble_pmm": "pmmn",
    "ensemble_lpmm": "lpmm",
    "ensemble_probability": "prob",
    "ensemble_agreement": "eas",
}


@dataclass(frozen=True)
class EnsembleField:
    product: str
    statistic: str
    template: int
    underlying_units: str
    index_tag: str
    derived_forecast: int | None = None
    threshold: float | None = None
    accumulation_hours: int | None = None
    operator: str = "<"
    process: int = 4
    encoded_units: str | None = None
    neighborhood: bool = False
    nonnegative: bool = False

    def matches_tags(self, tags):
        if self.index_tag not in tags or ("Neighborhood Probability" in tags) != self.neighborhood:
            return False
        process_tags = [tag for tag in tags if tag.startswith("process=")]
        return not process_tags or process_tags == [f"process={self.process}"]


def _derived(product, statistic, units, *, window=None, process=4, spread=False,
             encoded_units=None, nonnegative=False):
    return EnsembleField(product, statistic, 12 if window else 2, units,
                         "ens spread" if spread else "wt ens mean",
                         derived_forecast=4 if spread else 1, accumulation_hours=window,
                         process=process, encoded_units=encoded_units, nonnegative=spread or nonnegative)


def _probability(units, threshold, *, operator=">", window=None, neighborhood=False, encoded_units=None,
                 product="ensemble_probability", statistic=None, process=None):
    if statistic is None:
        statistic = "neighborhood_probability" if neighborhood else "point_probability"
    if process is None:
        process = 194 if neighborhood else 4
    return EnsembleField(product, statistic, 9 if window else 5, units, f"prob {operator}{threshold:g}",
                         threshold=threshold, accumulation_hours=window, operator=operator,
                         process=process, encoded_units=encoded_units, neighborhood=neighborhood)


FIELDS = {
    **{f"refs_qpf_mean_{window}h": _derived("ensemble_mean", "mean_pmm_blend", "kg m**-2",
                                           window=window, process=193, nonnegative=True)
       for window in (1, 3)},
    "refs_temperature_2m_spread": _derived("ensemble_spread", "spread", "K", spread=True),
    "refs_visibility_below_400m": _probability("m", 400, operator="<"),
    "refs_temperature_below_freezing": _probability("K", 273.15, operator="<"),
}


def _register():
    # The array registry carries exact index mnemonics, vertical coordinates and GRIB codes.
    for field, unit in (
        ("cape_ml90", "J kg**-1"), ("cin_ml90", "J kg**-1"), ("srh_0_3km", "m**2 s**-2"),
        ("visibility", "m"), ("ceiling", "gpm"), ("wind_10m", "m s**-1"),
        ("temperature_2m", "K"),
    ):
        FIELDS[f"refs_{field}_mean"] = _derived("ensemble_simple_mean", "simple_mean", unit)
        FIELDS.setdefault(f"refs_{field}_spread", _derived("ensemble_spread", "spread", unit, spread=True))
    FIELDS["refs_reflectivity_pmm"] = _derived(
        "ensemble_pmm", "probability_matched_mean", "dBZ", process=193, encoded_units="unknown")
    FIELDS["refs_uh_2_5km_pmm"] = _derived(
        "ensemble_pmm", "probability_matched_mean", "m**2 s**-2", process=193, encoded_units="unknown")
    FIELDS["refs_uh_2_5km_spread"] = _derived(
        "ensemble_spread", "spread", "m**2 s**-2", spread=True, process=193, encoded_units="unknown")
    for window in (1, 3, 6):
        for suffix, product, statistic, process, spread in (
            ("simple_mean", "ensemble_simple_mean", "simple_mean", 4, False),
            ("spread", "ensemble_spread", "spread", 4, True),
            ("lpmm", "ensemble_lpmm", "localized_probability_matched_mean", 200, False),
            ("pmm", "ensemble_pmm", "probability_matched_mean", 193, False),
        ):
            if window == 6 and suffix == "pmm":
                continue
            FIELDS[f"refs_qpf_{suffix}_{window}h"] = _derived(
                product, statistic, "kg m**-2", window=window, spread=spread, process=process, nonnegative=True)
        for suffix, product, statistic, spread in (
            ("mean", "ensemble_simple_mean", "simple_mean", False),
            ("spread", "ensemble_spread", "spread", True),
        ):
            FIELDS[f"refs_snow_{suffix}_{window}h"] = _derived(
                product, statistic, "m", window=window, encoded_units="unknown", spread=spread, nonnegative=True)
    for threshold in (10, 20, 30, 40, 50):
        FIELDS[f"refs_reflectivity_nbhd_gt_{threshold}dbz"] = _probability(
            "dBZ", threshold, neighborhood=True, encoded_units="unknown")
    for threshold in (25, 75, 150):
        FIELDS[f"refs_uh_2_5km_nbhd_gt_{threshold}"] = _probability(
            "m**2 s**-2", threshold, neighborhood=True, encoded_units="unknown")
    for threshold in (500, 1000, 1500, 2000, 3000):
        FIELDS[f"refs_cape_ml90_gt_{threshold}"] = _probability("J kg**-1", threshold)
    for threshold in (0, 50, 100, 400):
        FIELDS[f"refs_cin_ml90_lt_{'neg_' if threshold else ''}{threshold}"] = _probability(
            "J kg**-1", -threshold, operator="<")
    for threshold in (100, 200, 400):
        FIELDS[f"refs_srh_0_3km_gt_{threshold}"] = _probability("m**2 s**-2", threshold)
    for threshold in (800, 1600, 3200, 4829, 6400, 8049):
        FIELDS[f"refs_visibility_below_{threshold}m"] = _probability("m", threshold, operator="<")
    for threshold in (152.4, 305, 610, 915, 1372, 1830, 3050):
        label = str(threshold).replace(".", "p")
        FIELDS[f"refs_ceiling_below_{label}gpm"] = _probability("gpm", threshold, operator="<")
    for threshold in (10.3, 15.4, 18.01, 20.6, 25.72, 30.9):
        label = str(threshold).replace(".", "p")
        FIELDS[f"refs_wind_10m_nbhd_gt_{label}ms"] = _probability("m s**-1", threshold, neighborhood=True)
    for window, thresholds in (
        (1, (12.7, 25.4, 50.8, 76.2)),
        (3, (12.7, 25.4, 50.8, 76.2, 127)),
        (6, (12.7, 25.4, 50.8, 76.2, 127)),
        (12, (12.7, 25.4, 50.8, 76.2, 127, 203.2)),
        (24, (12.7, 25.4, 50.8, 76.2, 127, 203.2)),
    ):
        for threshold in thresholds:
            label = str(threshold).replace(".", "p")
            FIELDS[f"refs_qpf_{window}h_nbhd_gt_{label}mm"] = _probability(
                "kg m**-2", threshold, window=window, neighborhood=True)
    for window, thresholds in ((1, (0.025, 0.076)), (3, (0.025, 0.076, 0.152)),
                               (6, (0.025, 0.076, 0.152, 0.304))):
        for threshold in thresholds:
            label = str(threshold).replace(".", "p")
            FIELDS[f"refs_snow_{window}h_nbhd_gt_{label}m"] = _probability(
                "m", threshold, window=window, neighborhood=True, encoded_units="unknown")
    for window in (1, 3, 6):
        FIELDS[f"refs_qpf_{window}h_eas_gt_12p7mm"] = _probability(
            "kg m**-2", 12.7, window=window, product="ensemble_agreement",
            statistic="ensemble_agreement_scale_probability", process=197)


_register()


def ensemble_metadata(handle, name, values, *, source, record=None):
    field = FIELDS[name]
    family = FAMILIES[field.product]
    identity = re.search(r"/refs\.t\d{2}z\.([a-z]+)\.f\d+\.[^.]+\.grib2$", urlsplit(source).path)
    if not identity or identity[1] != family:
        raise ValueError(f"Unexpected NOAA REFS product family for {name}")
    metadata = {"ensemble_product_family": family, "ensemble_statistic": field.statistic}
    if record is not None:
        metadata["ensemble_inventory_tags"] = " | ".join(tag for tag in record.tags if tag)
    for key in ("productDefinitionTemplateNumber", "typeOfGeneratingProcess", "generatingProcessIdentifier",
                "derivedForecast", "probabilityType", "lowerLimit", "upperLimit",
                "totalNumberOfForecastProbabilities", "typeOfStatisticalProcessing"):
        value = get(handle, key)
        if value is not None:
            metadata[f"grib_{key}"] = value
    allowed_units = {field.underlying_units, field.encoded_units or field.underlying_units}
    if (get(handle, "productDefinitionTemplateNumber") != field.template
            or get(handle, "generatingProcessIdentifier") != 136
            or get(handle, "units") not in allowed_units):
        raise ValueError("REFS product template, generating process or underlying units differ")
    actual_process = get(handle, "typeOfGeneratingProcess")
    valid_values = values[np.isfinite(values)]
    if not valid_values.size:
        raise ValueError("No finite REFS fields to validate")
    if field.derived_forecast is not None:
        members = get(handle, "numberOfForecastsInEnsemble")
        if (get(handle, "derivedForecast") != field.derived_forecast or members != 14
                or actual_process != field.process or (field.nonnegative and valid_values.min() < 0)):
            raise ValueError("Unexpected REFS ensemble statistic or contributor count")
        metadata["ensemble_member_count"] = members
        if family == "avrg":
            metadata["ensemble_label"] = "NOAA REFS avrg (mean–PMM blend)"
        if name.startswith("refs_uh_"):
            metadata["source_temporal_definition"] = "NOAA MXUPHL at forecast lead; member-maximum window not encoded"
        return field.underlying_units, metadata

    ptype, limit = (0, "lowerLimit") if field.operator == "<" else (1, "upperLimit")
    if (get(handle, "probabilityType") != ptype or get(handle, limit) != field.threshold
            or actual_process != field.process or valid_values.min() < 0 or valid_values.max() > 100):
        raise ValueError(f"Unexpected REFS {field.statistic.replace('_', ' ')} threshold, process or values")
    members = get(handle, "numberOfForecastsInEnsemble")
    if isinstance(members, int) and 0 < members < 255:
        metadata["ensemble_member_count"] = members
    else:
        metadata["ensemble_member_count_status"] = "not_encoded"
    if field.neighborhood:
        metadata["neighborhood_definition"] = "NOAA neighborhood probability; radius and kernel not encoded"
    if family == "eas":
        metadata["neighborhood_definition"] = "NOAA ensemble agreement scale; radius and kernel not encoded"
    if name.startswith("refs_uh_"):
        metadata["source_temporal_definition"] = "NOAA MXUPHL at forecast lead; member-maximum window not encoded"
    return "%", {**metadata, "threshold": field.threshold, "threshold_operator": field.operator,
                 "threshold_units": field.underlying_units}
