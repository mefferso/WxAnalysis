"""Physical-grid identity and model provenance for native calculations."""

from hashlib import sha256

import numpy as np
from pyproj import CRS


def physical_grid_id(dataset):
    """Hash the exported native grid geometry, independent of GRIB product identifiers."""
    crs = CRS.from_cf(dataset.crs.attrs)
    digest = sha256(crs.to_wkt().encode())
    for name in ("latitude", "longitude"):
        coordinate = np.asarray(dataset[name].values, dtype="<f8")
        digest.update(f"{name}:{coordinate.shape}".encode())
        digest.update(np.round(coordinate, 10).tobytes())
    return digest.hexdigest()
