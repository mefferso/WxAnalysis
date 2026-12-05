"""Summarize independently sampled hourly reflectivity on each native grid."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from december06 import subset


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("directories", nargs="+", type=Path)
    args = parser.parse_args()
    rows = []
    boxes = {"corridor": (-91.55, 30.30, -89.95, 31.50),
             "west": (-94, 28, -91.55, 31.50),
             "south": (-91.55, 28, -89.95, 30.30)}
    for root in args.directories:
        for path in sorted((root / "grids").glob("*.nc")):
            with xr.open_dataset(path) as ds:
                if "reflectivity" not in ds:
                    continue
                row = {key: ds.attrs[key] for key in ("model", "initialization", "valid_time", "lead_hour")}
                for name, bounds in boxes.items():
                    echoes = ds.reflectivity.where(subset(ds, bounds))
                    finite = np.isfinite(echoes.values)
                    if not finite.any():
                        continue
                    row[f"{name}_fraction_ge35"] = (echoes.values[finite] >= 35).mean()
                    iy, ix = np.unravel_index(np.nanargmax(echoes.values), echoes.shape)
                    row[f"{name}_max_dbz"] = echoes.values[iy, ix]
                    row[f"{name}_peak_lat"] = ds.latitude.values[iy, ix]
                    row[f"{name}_peak_lon"] = ds.longitude.values[iy, ix]
                rows.append(row)
    pd.DataFrame(rows).sort_values(["model", "valid_time"]).to_csv(args.output, index=False, float_format="%.5g")


if __name__ == "__main__":
    main()
