# Pinned input coverage and native diagnostic provenance

A pinned initialization selects an exact cycle. Explicit parameters and
pressure levels retain the same requirements as automatic discovery. A known
omission marks the exact-time coverage row `incomplete_requested_fields` and
records the missing field or levels. A partial request can retain usable
fields in its artifact. Default package limitations are still reported in
`parameter_limitations` and keep their expected behavior.

```sh
wxanalysis --models hrrr --exact hrrr=2026-12-05T18:00Z \
  --valid 2026-12-06T18:00Z --vertical pressure --domain=-92,29,-89,32 \
  --parameters temperature_2m,vertical_velocity --output exact-fields
wxanalysis --models rap --exact rap=2026-12-05T21:00Z \
  --valid 2026-12-06T00:00Z --vertical pressure --domain=-92,29,-89,32 \
  --parameters absolute_vorticity_native --pressure-levels 500,700 --output exact-levels
```

In the first replay the baseline called the request complete after writing 11
temperature rows with geometric vertical velocity absent. Both remediated runs
retain 11 point rows and give partial manifests. RAP carries the 500 hPa field
and identifies 700 hPa as unsatisfied.

## Source identity

Positive indexes used in discovery can come from the ten-minute index cache.
An absent or empty inventory remains eligible for an immediate retry. Ingestion
revalidates through an independent NOAA request with a fresh query and no-cache
semantics. For common valid-time discovery, the original and new normalized
inventory digests must agree before publication. The manifest records the
origin revalidation and the ingestion digest.

A ranged probe records the GRIB object's total size, strong ETag, and version ID
where supplied. Each range GET must match that size and those available validators.
It sends `If-Match` for a strong ETag and pins the version when supplied. A lost or
different validator fails that product. If NOAA supplies neither a strong ETag
nor a version, the manifest explicitly records `unverified_no_strong_validator`.
In that case exact byte counts and decoded message identity still apply.
The index and GRIB objects have independent revision histories. This validates
the in-run inventory comparison and ties the selected GRIB byte ranges to a
single validated object revision. See the
[S3 GetObject specification](https://docs.aws.amazon.com/AmazonS3/latest/API/API_GetObject.html).

Warm discovery still avoids repeat index search I/O. Ingestion intentionally
adds one origin index GET and one object probe per product when necessary.
Use `WXANALYSIS_CACHE_DIR` with an exact valid-time discovery command and compare
the manifest timings plus the source digests and point values across runs.
In one NOAA HRRR/RAP/RRFS replay, discovery took 27.7 s cold and 7.6 s warm.
Both sets of six products independently confirmed their GRIB range identity.
Point values and sample coordinates agreed exactly.

## Matched environmental levels

Each named variable must define its physical vertical identity. Samples must
agree on pressure or height and reference surface. Native scalars and explicitly
documented interpolation to the same physical level can be compared. The output
records the normalized identity and the method metadata for each input.
A true surface field needs no pressure coordinate. A 2-D isobaric field with its
scalar pressure discarded and no explicit level is rejected, as is a comparison
of equal numerical heights on AGL and mean-sea-level surfaces.

The adverse fixture reproduced the baseline result of 293 K at HRRR 925 hPa
versus 285 K at RAP 850 hPa in a common 63-cell sample. The same-level case
remains 293 K in both models. The 925-versus-850 hPa call now fails before
producing a matched mean. Run `python -m pytest -q tests/test_operational_integrity.py`
to reproduce the exact-cycle, inventory/object revision and vertical tests.

The real HRRR 04Z and RRFS 03Z December 5 case at 06Z retained 2,278 common
quiet lattice points at 925 hPa, with temperatures of 292.125 K and 292.824 K.
Holding HRRR at 925 hPa and selecting RRFS 850 hPa triggered the vertical veto.
To reproduce, ingest common 05Z/06Z valid times with
`--parameters reflectivity,qpf,temperature --pressure-levels 850,925
--vertical pressure --domain=-92,29,-89,32`. Use the HRRR grid and RRFS
surface products for history and the pressure grids for temperature.
Use bounds −91.8,29.5,−89.4,31, spacing 4 km and buffer 2 km.
