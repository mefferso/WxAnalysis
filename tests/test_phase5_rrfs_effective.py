import numpy as np
import pytest
import xarray as xr

from test_phase2 import lambert
from wxanalysis.diagnostics import NativeDiagnostics


def test_native_effective_shear_magnitude_checks_grid_and_orientation():
    grid, _ = lambert()
    grid = grid.isel(pressure=0, drop=True).assign_attrs(model="rrfs")
    metadata = dict(source="same RRFS native object", native_grid_id="same",
                    wind_orientation="grid_relative", units="kt")
    for component, value in (("u", 3), ("v", 4)):
        grid[f"effective_bulk_shear_{component}_native"] = xr.full_like(grid.u, value).assign_attrs(metadata)
    grid.effective_bulk_shear_u_native.values[0, 0] = np.nan
    result = NativeDiagnostics(grid).native_effective_shear_magnitude()
    assert result.values[1, 1] == pytest.approx(5)
    assert np.isnan(result.values[0, 0])
    grid.effective_bulk_shear_u_native.attrs["wind_orientation"] = "earth_relative"
    with pytest.raises(ValueError, match="consistently oriented"):
        NativeDiagnostics(grid).native_effective_shear_magnitude()
