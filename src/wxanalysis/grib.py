"""Decode indexed messages and subset native grids without regridding."""

from dataclasses import dataclass
from datetime import datetime
from decimal import Decimal
import re

import eccodes as ec
import numpy as np
import xarray as xr
from pyproj import CRS, Geod


SNOW_ACCUMULATIONS = {"snow_accumulation"}
HOURLY_MAXIMA = {"uh_2_5km_hourly_max", "uh_0_3km_hourly_max"}


def get(handle, key, default=None):
    try:
        return ec.codes_get(handle, key)
    except ec.KeyValueNotFoundError:
        return default


@dataclass
class Grid:
    latitude: np.ndarray
    longitude: np.ndarray
    inside: np.ndarray
    ys: slice
    xs: slice
    shape: tuple
    projection: dict

    @classmethod
    def from_grib(cls, handle, bounds):
        if get(handle, "jPointsAreConsecutive", 0) or get(handle, "alternativeRowScanning", 0):
            raise ValueError("Unsupported GRIB scanning layout")
        shape = get(handle, "Ny"), get(handle, "Nx")
        latitude = ec.codes_get_array(handle, "latitudes").reshape(shape)
        longitude = (ec.codes_get_array(handle, "longitudes").reshape(shape) + 180) % 360 - 180
        west, south, east, north = bounds
        mask = (latitude >= south) & (latitude <= north) & (longitude >= west) & (longitude <= east)
        rows, columns = np.where(mask)
        if not rows.size:
            raise ValueError("No model grid cells found inside the requested bounds")
        ys, xs = slice(rows.min(), rows.max() + 1), slice(columns.min(), columns.max() + 1)
        projection = {"grib_grid_type": get(handle, "gridType", "unknown")}
        proj = get(handle, "projTargetString")
        if proj:
            projection.update(CRS.from_user_input(proj).to_cf())
        for key in ("LaDInDegrees", "LoVInDegrees", "Latin1InDegrees", "Latin2InDegrees",
                    "DxInMetres", "DyInMetres", "shapeOfTheEarth", "radius"):
            value = get(handle, key)
            if value is not None:
                projection["grib_" + key] = value
        if projection["grib_grid_type"] == "lambert" and "grid_mapping_name" not in projection:
            latitude_origin = projection.get("grib_LaDInDegrees")
            longitude_origin = projection.get("grib_LoVInDegrees")
            radius = projection.get("grib_radius")
            if None not in (latitude_origin, longitude_origin, radius):
                projection.update(
                    grid_mapping_name="lambert_conformal_conic",
                    latitude_of_projection_origin=latitude_origin,
                    longitude_of_central_meridian=(longitude_origin + 180) % 360 - 180,
                    standard_parallel=[projection["grib_Latin1InDegrees"], projection["grib_Latin2InDegrees"]],
                    earth_radius=radius,
                    false_easting=0.0, false_northing=0.0,
                )
        return cls(latitude[ys, xs], longitude[ys, xs], mask[ys, xs], ys, xs, shape, projection)

    def extract(self, handle):
        array = ec.codes_get_values(handle).reshape(self.shape)
        if get(handle, "missingValueManagementUsed", 0) in (1, 2):
            fill = get(handle, "missingValue")
            replacement = 1e100
            if fill == replacement:
                replacement = -replacement
            # Decoded cells that follow a change to the ecCodes fill setting
            # are encoded missing. A genuine numeric value stays the same.
            try:
                ec.codes_set(handle, "missingValue", float(replacement))
                marked = ec.codes_get_values(handle).reshape(self.shape)
                count = get(handle, "numberOfMissing")
            finally:
                ec.codes_set(handle, "missingValue", fill)
            missing = (marked == replacement) & (array != replacement)
            if int(missing.sum()) != count:
                raise ValueError("Cannot resolve declared GRIB complex-packing missing values")
            array[missing] = np.nan
        if get(handle, "bitmapPresent", 0):
            bitmap = ec.codes_get_array(handle, "bitmap").reshape(self.shape)
            array = np.where(bitmap, array, np.nan)
        return np.where(self.inside, array[self.ys, self.xs], np.nan)

    def stations(self, stations, bounds):
        geod = Geod(ellps="WGS84")
        west, south, east, north = bounds
        for name, (lat, lon, elevation) in stations.items():
            if not (south <= lat <= north and west <= lon <= east):
                continue
            _, _, distances = geod.inv(np.full(self.longitude.shape, lon),
                                       np.full(self.latitude.shape, lat), self.longitude, self.latitude)
            row, col = np.unravel_index(np.argmin(np.where(self.inside, distances, np.inf)), distances.shape)
            yield (int(row), int(col)), {
                "station": name, "requested_lat": lat, "requested_lon": lon,
                "station_elevation_m": elevation, "sample_lat": self.latitude[row, col],
                "sample_lon": self.longitude[row, col], "sampling": "nearest_in_domain",
                "sample_distance_m": distances[row, col],
            }

    def dataset(self):
        dataset = xr.Dataset(
            coords={
                "latitude": (("y", "x"), self.latitude, {"standard_name": "latitude", "units": "degrees_north"}),
                "longitude": (("y", "x"), self.longitude, {"standard_name": "longitude", "units": "degrees_east"}),
                "x": np.arange(self.xs.start, self.xs.stop),
                "y": np.arange(self.ys.start, self.ys.stop),
            }
        )
        dataset["crs"] = xr.DataArray(0, attrs=self.projection)
        return dataset


def accumulation_hours(period):
    """Normalize the exact wgrib2 interval including day-labelled windows."""
    interval = re.fullmatch(r"(\d+)-(\d+) (hour|day) acc fcst", period)
    if interval is None:
        return None
    multiplier = 24 if interval[3] == "day" else 1
    return int(interval[1]) * multiplier, int(interval[2]) * multiplier


def identity(handle, record, codes, cycle, lead):
    actual = tuple(get(handle, key) for key in ("discipline", "parameterCategory", "parameterNumber"))
    allowed = list(zip(codes[::3], codes[1::3], codes[2::3], strict=True))
    if actual not in allowed:
        raise ValueError(f"{record.mnemonic} encoded as {actual}, expected {allowed}")
    if (get(handle, "dataDate"), get(handle, "dataTime")) != (
        int(cycle.strftime("%Y%m%d")), cycle.hour * 100,
    ):
        raise ValueError("GRIB initialization differs from requested cycle")
    valid = datetime.strptime(f"{get(handle, 'validityDate')}{get(handle, 'validityTime'):04d}", "%Y%m%d%H%M")
    if (valid - cycle.replace(tzinfo=None)).total_seconds() != lead * 3600:
        raise ValueError("GRIB valid time differs from requested lead")
    kind = get(handle, "typeOfLevel")
    level = get(handle, "level")
    match = re.fullmatch(r"(\d+) (mb|hybrid level|m above ground)", record.level)
    if match:
        expected = {"mb": "isobaricInhPa", "hybrid level": "hybrid", "m above ground": "heightAboveGround"}
        if (kind, level) != (expected[match[2]], int(match[1])):
            raise ValueError(f"Unexpected GRIB level {kind}/{level} for {record.level}")
    elif layer := re.fullmatch(r"(\d+)-(\d+) m above ground", record.level):
        expected = sorted(map(int, layer.groups()))
        actual = [get(handle, "bottomLevel"), get(handle, "topLevel")]
        if kind != "heightAboveGroundLayer" or None in actual or sorted(actual) != expected:
            raise ValueError(f"Unexpected GRIB height layer {kind}/{actual} for {record.level}")
    elif layer := re.fullmatch(r"(\d+)-(\d+) mb above ground", record.level):
        expected = sorted(int(bound) * 100 for bound in layer.groups())
        actual = [get(handle, "bottomLevel"), get(handle, "topLevel")]
        if kind != "pressureFromGroundLayer" or None in actual or sorted(actual) != expected:
            raise ValueError(f"Unexpected GRIB pressure-offset layer {kind}/{actual} for {record.level}")
    elif depth := re.fullmatch(r"(\d+(?:\.\d+)?)-(\d+(?:\.\d+)?) m below ground", record.level):
        expected = sorted(Decimal(d) for d in depth.groups())
        actual = sorted(
            Decimal(get(handle, f"scaledValueOf{end}FixedSurface")).scaleb(
                -get(handle, f"scaleFactorOf{end}FixedSurface"))
            for end in ("First", "Second")
        ) if kind == "depthBelowLandLayer" and all(
            get(handle, f"{key}Of{end}FixedSurface") is not None
            for end in ("First", "Second") for key in ("scaledValue", "scaleFactor")
        ) else []
        if actual != expected:
            raise ValueError(f"Unexpected encoded soil depth for {record.level}")
        level = float(expected[0])
    elif record.level in {"entire atmosphere", "entire atmosphere (considered as a single layer)"}:
        if kind not in {"atmosphere", "atmosphereSingleLayer", "entireAtmosphere"}:
            raise ValueError(f"Expected entire atmosphere, got {kind}")
    else:
        type_by_label = {"surface": "surface", "mean sea level": "meanSea", "cloud ceiling": "cloudCeiling",
                         "low cloud layer": "lowCloudLayer", "middle cloud layer": "middleCloudLayer",
                         "high cloud layer": "highCloudLayer", "cloud base": "cloudBase",
                         "0C isotherm": "isothermZero",
                         "level of free convection": "freeConvection",
                         "highest tropospheric freezing level": "highestTroposphericFreezing",
                         "lowest level of the wet bulb zero": "lowestLevelWetBulb0"}
        if record.level not in type_by_label or kind != type_by_label[record.level]:
            raise ValueError(f"Unverified GRIB level {kind} for {record.level}")
    interval = accumulation_hours(record.period)
    maximum = re.fullmatch(r"(\d+)-(\d+) hour max fcst", record.period)
    if interval or maximum:
        start, end = interval if interval else (int(maximum[1]), int(maximum[2]))
        encoded_units = get(handle, "stepUnits")
        multiplier = {None: 1, 1: 1, 2: 24}.get(encoded_units)
        bounds = get(handle, "startStep"), get(handle, "endStep")
        if (multiplier is None or not all(isinstance(step, int) for step in bounds)
                or tuple(step * multiplier for step in bounds) != (start, end)
                or get(handle, "stepType") != ("max" if maximum else "accum")
                or get(handle, "typeOfStatisticalProcessing") != (2 if maximum else 1)):
            raise ValueError(f"GRIB statistical period differs from {record.period}")
        if maximum and (start, end) != (lead - 1, lead):
            raise ValueError("Expected an exact hourly maximum")
        return kind, level, start
    if (record.period != f"{lead} hour fcst" and not (lead == 0 and record.period == "anl")) or get(handle, "stepType") != "instant":
        raise ValueError(f"Expected instantaneous GRIB data for {record.period}")
    return kind, level, lead


def fields(path, records):
    """Pair submessages in order, including RAP's co-packed U and V."""
    ec.codes_grib_multi_support_on()
    with path.open("rb") as stream:
        for record in records:
            handle = ec.codes_grib_new_from_file(stream)
            if handle is None:
                raise ValueError("Inventory has more submessages than GRIB")
            try:
                yield record, handle
            finally:
                ec.codes_release(handle)
        extra = ec.codes_grib_new_from_file(stream)
        if extra is not None:
            ec.codes_release(extra)
            raise ValueError("GRIB has more submessages than inventory")
