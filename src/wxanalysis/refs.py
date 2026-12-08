"""Definitions and GRIB validation for native NOAA REFS fields."""

from dataclasses import dataclass
from decimal import Decimal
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


PRODUCER_REVISION = "f20489b6c08754f44aedcc06c08d4d91f6c8538c"


def planned_count(lead):
    return next(count for end, count in ((42, 14), (48, 13), (53, 12), (60, 6)) if lead <= end)


def _limit_matches(handle, side, threshold):
    encoded = get(handle, "scaledValueOf" + side + "Limit")
    scale = get(handle, "scaleFactorOf" + side + "Limit")
    if encoded is None and scale is None:
        return get(handle, side.lower() + "Limit") == threshold
    return (isinstance(encoded, int) and isinstance(scale, int) and -127 <= scale <= 127
            and Decimal(encoded).scaleb(-scale) == Decimal(str(threshold)))


def _constant_endpoint(handle, values):
    """Correct only a verified constant whose scaled reference differs by at most two float32 ULPs."""
    bits = get(handle, "bitsPerValue")
    reference = get(handle, "referenceValue")
    scale = get(handle, "decimalScaleFactor")
    if bits != 0 or reference is None or not isinstance(scale, int) or not -40 <= scale <= 40:
        return None
    factor = 10.0 ** -scale
    raw = float(values[0])
    endpoint = 0.0 if raw < 0 else 100.0
    if (np.all(values == raw) and raw == reference * factor
            and abs(raw - endpoint) <= 2 * abs(float(np.spacing(np.float32(endpoint / factor)))) * factor):
        return endpoint
    return None


def ensemble_metadata(handle, name, values, *, source, record=None):
    field = FIELDS[name]
    family = FAMILIES[field.product]
    identity = re.search(r"/refs\.t\d{2}z\.([a-z]+)\.f(\d+)\.([^.]+)\.grib2$", urlsplit(source).path)
    if not identity or identity[1] != family:
        raise ValueError(f"Unexpected NOAA REFS product family for {name}")
    metadata = {"ensemble_product_family": family, "ensemble_statistic": field.statistic}
    lead = int(identity[2])
    conus = identity[3] == "conus" and 1 <= lead <= 60
    if conus:
        planned = planned_count(lead)
        metadata.update(ensemble_planned_member_count=planned,
                        ensemble_cell_contributors="not_encoded",
                        producer_reference_revision=PRODUCER_REVISION,
                        producer_reference_status="tagged algorithm; archive object does not attest deployed build")
    else:
        planned = 14
    if record is not None:
        metadata["ensemble_inventory_tags"] = " | ".join(tag for tag in record.tags if tag)
    for key in ("productDefinitionTemplateNumber", "typeOfGeneratingProcess", "generatingProcessIdentifier",
                "derivedForecast", "probabilityType", "lowerLimit", "upperLimit",
                "totalNumberOfForecastProbabilities", "typeOfStatisticalProcessing",
                "scaleFactorOfLowerLimit", "scaledValueOfLowerLimit",
                "scaleFactorOfUpperLimit", "scaledValueOfUpperLimit"):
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
        if (get(handle, "derivedForecast") != field.derived_forecast or not isinstance(members, int) or not 1 <= members <= planned
                or actual_process != field.process or (field.nonnegative and valid_values.min() < 0)):
            raise ValueError("Unexpected REFS ensemble statistic or contributor count")
        metadata["ensemble_member_count"] = members
        metadata["ensemble_membership_status"] = "scheduled_count" if members == planned else "fewer_than_scheduled"
        for kind, cap in (("visibility", 24056), ("ceiling", 20000)):
            if conus and name in {f"refs_{kind}_mean", f"refs_{kind}_spread"}:
                metadata["ensemble_statistic"] = "conditional_" + field.statistic
                metadata["conditional_upper_cap"] = cap
                metadata["conditional_lower_bound"] = 1 if kind == "visibility" else 0
                metadata["conditional_empty_convention"] = "cap for mean; zero for spread"
                if kind == "ceiling":
                    metadata["height_reference"] = "above ground per tagged producer"
        if family == "avrg":
            metadata["ensemble_label"] = "NOAA REFS avrg (mean–PMM blend)"
        if name.startswith("refs_uh_"):
            metadata["source_temporal_definition"] = "NOAA MXUPHL at forecast lead; member-maximum window not encoded"
        return field.underlying_units, metadata

    ptype, side = (0, "Lower") if field.operator == "<" else (1, "Upper")
    if (get(handle, "probabilityType") != ptype or not _limit_matches(handle, side, field.threshold)
            or actual_process != field.process):
        raise ValueError(f"Unexpected REFS {field.statistic.replace('_', ' ')} threshold, process or values")
    if valid_values.min() < 0 or valid_values.max() > 100:
        normalized = _constant_endpoint(handle, valid_values)
        if normalized is None:
            raise ValueError(f"Unexpected REFS {field.statistic.replace('_', ' ')} probability range")
        metadata.update(probability_raw_constant=float(valid_values[0]),
                        probability_normalized_endpoint=normalized)
    metadata["threshold_operator_encoded"] = field.operator
    if conus:
        metadata["threshold_operator_reference"] = field.operator + "="
        metadata["threshold_operator_reference_method"] = "EAS threshold mask" if family == "eas" else "getprob"
        metadata["threshold_semantics_status"] = "inclusive_in_tagged_producer; exact deployment unverified"
    else:
        metadata["threshold_semantics_status"] = "producer_unverified"
    members = get(handle, "numberOfForecastsInEnsemble")
    if isinstance(members, int) and 0 < members < 255:
        metadata["ensemble_member_count"] = members
    else:
        metadata["ensemble_member_count_status"] = "not_encoded"
    if field.neighborhood:
        metadata["neighborhood_definition"] = "NOAA neighborhood probability; radius and kernel not encoded"
    if conus and field.neighborhood:
        radius, half_width, sigma = ((6, 3, 3) if name.startswith("refs_snow_")
                                     else (2, 2, 2) if name.startswith("refs_wind_")
                                     else (13, 8, 5))
        metadata.update(reference_neighborhood_radius_cells=radius, reference_gaussian_sigma_cells=sigma,
                        reference_gaussian_half_width_cells=half_width)
    if conus and family == "eas":
        metadata["reference_adaptive_scales_km"] = "10,25,40,55,70,85,100"
    if family == "eas":
        metadata["neighborhood_definition"] = "NOAA ensemble agreement scale; radius and kernel not encoded"
    if name.startswith("refs_uh_"):
        metadata["source_temporal_definition"] = "NOAA MXUPHL at forecast lead; member-maximum window not encoded"
    return "%", {**metadata, "threshold": field.threshold, "threshold_operator": field.operator,
                 "threshold_units": field.underlying_units}
