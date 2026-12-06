"""Validate a selected subset of native operational NOAA REFS products."""

from dataclasses import dataclass
import re
from urllib.parse import urlsplit

import numpy as np

from .grib import get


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


FIELDS = {
    "refs_qpf_mean_1h": EnsembleField("ensemble_mean", "mean_pmm_blend", 12, "kg m**-2", "wt ens mean",
                                     derived_forecast=1, accumulation_hours=1),
    "refs_qpf_mean_3h": EnsembleField("ensemble_mean", "mean_pmm_blend", 12, "kg m**-2", "wt ens mean",
                                     derived_forecast=1, accumulation_hours=3),
    "refs_temperature_2m_spread": EnsembleField("ensemble_spread", "spread", 2, "K", "ens spread",
                                                 derived_forecast=4),
    "refs_visibility_below_400m": EnsembleField("ensemble_probability", "point_probability", 5, "m",
                                               "prob <400", threshold=400),
    "refs_temperature_below_freezing": EnsembleField("ensemble_probability", "point_probability", 5, "K",
                                                     "prob <273.15", threshold=273.15),
}


def ensemble_metadata(handle, name, values, *, source):
    field = FIELDS[name]
    families = {"ensemble_mean": "avrg", "ensemble_probability": "prob", "ensemble_spread": "sprd"}
    identity = re.search(r"/refs\.t\d{2}z\.([a-z]+)\.f\d+\.[^.]+\.grib2$", urlsplit(source).path)
    if not identity or identity[1] != families[field.product]:
        raise ValueError(f"Unexpected NOAA REFS product family for {name}")
    family = identity[1]
    metadata = {"ensemble_product_family": family, "ensemble_statistic": field.statistic}
    for key in ("productDefinitionTemplateNumber", "typeOfGeneratingProcess", "generatingProcessIdentifier", "derivedForecast"):
        value = get(handle, key)
        if value is not None:
            metadata[f"grib_{key}"] = value
    if (get(handle, "productDefinitionTemplateNumber") != field.template
            or get(handle, "generatingProcessIdentifier") != 136
            or get(handle, "units") != field.underlying_units):
        raise ValueError("REFS product template, generating process or underlying units differ")
    if field.derived_forecast is not None:
        members = get(handle, "numberOfForecastsInEnsemble")
        if (get(handle, "derivedForecast") != field.derived_forecast or members != 14
                or np.nanmin(values) < 0
                or (field.accumulation_hours and get(handle, "typeOfGeneratingProcess") != 193)):
            raise ValueError("Unexpected REFS ensemble statistic or contributor count")
        metadata["ensemble_member_count"] = members
        if family == "avrg":
            metadata["ensemble_label"] = "NOAA REFS avrg (mean–PMM blend)"
        return field.underlying_units, metadata

    if (get(handle, "probabilityType") != 0 or get(handle, "lowerLimit") != field.threshold
            or get(handle, "typeOfGeneratingProcess") != 4
            or np.nanmin(values) < 0 or np.nanmax(values) > 100):
        raise ValueError("Unexpected REFS point probability threshold, process or values")
    members = get(handle, "numberOfForecastsInEnsemble")
    if isinstance(members, int) and 0 < members < 255:
        metadata["ensemble_member_count"] = members
    else:
        metadata["ensemble_member_count_status"] = "not_encoded"
    return "%", {**metadata, "threshold": field.threshold,
                 "threshold_operator": "<", "threshold_units": field.underlying_units}
