# Phase 3 independent QA remediation

## Reproduce the reliability checks

- Run `python -m pytest -q tests/test_phase3_qa.py tests/test_pipeline.py`. The KAEX fixture comes from the station CSV published at main commit `47bec20`. With an explicit one-hour window, 2.54 mm has no sampled exceedance. The first six-hour exceedance is 4.97 mm at 09Z December 5, while the simultaneous one-hour sample is 0.003 mm. `no_coverage` indicates that the requested series has no usable samples. For a completely absent series the result is empty.
- For each of `hrrr` and `rrfs`, run `wxanalysis --models MODEL --exact MODEL=2026-12-05T00:00Z --valid 2026-12-06T12:00Z --vertical pressure --parameters surface_pressure,u --pressure-levels 1000,975,950,925 --domain=-100,27,-89,34 --output OUT`. Open the NetCDF pressure and surface Datasets. A proper RRFS pair works with `NativeDiagnostics(pressure, surface)`. HRRR pressure with RRFS surface fails even though both have the same physical grid fingerprint. Directly comparing the two above-ground masks changes 2,590, 685, 482, and zero cells at 1000, 975, 950, and 925 hPa, respectively. The pressure lineage appears on derived fields. An extracted new surface DataArray carries provenance too. For older exports, supply the original surface Dataset.
- Run HRRR exact 00Z December 5 with valid times `2026-12-06T21:00Z,2026-12-07T03:00Z`. F045 is processed and F051 is listed as outside the model horizon. Expect exit 2 with a usable F045 in the partial artifact. An entirely unavailable request fails. `latest.json` only advances for complete events. Every requested exact model/cycle/time and its per-product result is recorded.
- Run `wxanalysis --models rap --exact rap=2026-12-04T21:00Z --leads 0,36,39 --vertical pressure --parameters qpf,convective_qpf --domain=-92,29,-89.8,32 --output OUT`. F000 has an expected accumulation omission. Run `convective_partition(pd.read_parquet("OUT/points.parquet"))` from `wxanalysis.precipitation`. Filter on the explicit one-hour intervals below. Compare kg m⁻² divided by 25.4 to inches.

| Station | UTC hour ending Dec 6 | Total in | Scheme-generated in | Fraction |
| --- | --- | --- | --- | --- |
| KBTR | 09Z | 0.13287 | 0.11565 | 87.0% |
| KMCB | 12Z | 0.12795 | 0.09843 | 76.9% |

The RAP fractions require the same model, native file/product, station and sampled cell, cycle, exact interval and units. Rows without a compatible counterpart, zero totals, and invalid amounts receive explicit status and missing fractions. A residual is total minus scheme-generated amount. It does not establish whether precipitation was rooted at the surface or whether the remaining amount traces a particular storm object.
