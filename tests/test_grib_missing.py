import eccodes as ec
import numpy as np
import pytest

from wxanalysis.grib import Grid


@pytest.mark.parametrize("packing", ["grid_simple", "grid_complex"])
def test_only_encoded_missing_values_are_masked(packing):
    handle = ec.codes_grib_new_from_samples("regular_ll_sfc_grib2")
    try:
        shape = (ec.codes_get(handle, "Ny"), ec.codes_get(handle, "Nx"))
        ec.codes_set(handle, "packingType", packing)
        ec.codes_set(handle, "bitsPerValue", 24)
        values = np.full(np.prod(shape), 12000.)
        values[0] = 9999.
        values[1] = -9999.0
        if packing == "grid_complex":
            ec.codes_set(handle, "missingValue", -9999.0)
        ec.codes_set_values(handle, values)
        encoded = ec.codes_new_from_message(ec.codes_get_message(handle))
        try:
            full = slice(None)
            grid = Grid(None, None, np.ones(shape, dtype=bool), full, full, shape, {})
            result = grid.extract(encoded).ravel()
            assert result[0] == 9999
            assert result[2] == 12000
            if packing == "grid_complex":
                assert np.isnan(result[1])
            else:
                assert result[1] == -9999
        finally:
            ec.codes_release(encoded)
    finally:
        ec.codes_release(handle)
