"""Point wet-bulb diagnostics from same-cell near-surface model fields."""

import metpy.calc as mp
import numpy as np
from metpy.units import units


def wet_bulb_2m(points, *, station, model, initialization, valid_time):
    fields = ("temperature_2m", "dewpoint_2m", "surface_pressure")
    selected = points.loc[
        points.station.eq(station) & points.model.eq(model) &
        points.initialization.eq(initialization) & points.valid_time.eq(valid_time) &
        points.qc.eq("pass") & points.parameter.isin(fields)
    ]
    columns = ["sample_lat", "sample_lon", "source", "native_grid_id"]
    if not set(columns) <= set(selected) or len(selected) != len(fields) or set(selected.parameter) != set(fields):
        raise ValueError("Need unique 2-m temperature, 2-m dewpoint and surface pressure with native provenance")
    lineage = selected[columns].drop_duplicates()
    if len(lineage) != 1 or lineage.isna().any(axis=None):
        raise ValueError("Wet bulb requires all inputs from a single documented native sample")
    table = selected.set_index("parameter")
    p = units.Quantity(table.value.surface_pressure, table.units.surface_pressure).to("hPa")
    t = units.Quantity(table.value.temperature_2m, table.units.temperature_2m).to("K")
    td = units.Quantity(table.value.dewpoint_2m, table.units.dewpoint_2m).to("K")
    if not np.isfinite([p.m, t.m, td.m]).all() or p.m <= 0 or t.m <= 0 or td.m <= 0 or td > t:
        raise ValueError("Require finite physical near-surface pressure, temperature and dewpoint at or below temperature")
    wet = mp.wet_bulb_temperature(p, t, td).to("K")
    return {"parameter": "wet_bulb_temperature_2m", "units": "K", "value": float(wet.m),
            "model": model, "station": station, "initialization": initialization, "valid_time": valid_time,
            "derived": True, "source_parameters": fields, **lineage.iloc[0].to_dict(),
            "method": "MetPy Normand method using native surface pressure as a 2-m pressure approximation"}
