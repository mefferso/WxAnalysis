# WxAnalysis

See the [current capability guide](docs/capabilities.md) for supported models, terrain screening, diagnostic commands, installed usage and caching. The [Phase 4.3/4.4 audit register](docs/phase43-44-audit.md) links findings to validation evidence.

WxAnalysis packages real HRRR, RAP, and operational RRFS guidance for quantitative forecast analysis. It preserves the model initialization, actual valid time, original grid, vertical coordinate, and precipitation accumulation window. The GitHub Actions workflow runs on demand.

## Generate an event dataset

Open [Actions → Generate event dataset](https://github.com/mefferso/WxAnalysis/actions/workflows/generate-dataset.yml) and select **Run workflow** on `main`. The default regional run requests one recent available cycle per model, leads 0, 3 and 6, and selected native profiles. Select **inventory_only** first for a larger event to estimate GRIB byte ranges and see field availability. The workflow retains artifacts for 30 days by default.

| Input | Accepted values |
| --- | --- |
| Domain | `regional` (100–82°W, 25–37°N), `local` (93–87°W, 28–33°N), or a west,south,east,north bounding box |
| Models | Any comma-separated combination of `hrrr,rap,rrfs` |
| Leads | Comma-separated forecast leads such as `0,3,6`, or exact UTC valid timestamps with exact initialization for each model |
| Initialization | Blank for discovery, a UTC discovery anchor, or space-separated `MODEL=ISO_TIMESTAMP` entries |
| Vertical detail | `pressure` or `selected` (selected HRRR/RAP native levels as well as the pressure grids) |
| Package | `general` contains surface, pressure, wind and moisture fields. `smoke` selects a smaller set for a fast check. |

A complete run uploads its artifact and atomically updates [published/latest.json](published/latest.json) and the current point CSVs on `main`. Partial runs retain their successful fields and QC reports in the Actions artifact without moving the pointer. The manifest reports model/product coverage, requested and missing fields, and model-horizon exclusions. RRFS native profiles and forecast-hour-zero QPF are explicitly outside the current package capability.

## Read and analyze

1. Read [published/latest.json](published/latest.json) to find the event, UTC coverage, status, manifest and exact artifact.
2. Read the station CSV path listed in the pointer for a bounded text view of the actual data. The manifest shows the exported row count and any truncation.
3. Use the manifest's `artifact.download` command in an authenticated GitHub CLI for full grids, point profiles, and regional extrema. GitHub requires sign-in for artifact downloads. After the binary artifact expires, the most recently published station files remain in the repository.
4. Align models on valid time and compare each cycle explicitly. See [AGENTS.md](AGENTS.md) and the [data schema](docs/data.md).

Build locally with Python 3.12:

```bash
python -m pip install -e '.[test]'
python -m pytest -q
wxanalysis --inventory-only --domain local --output output/inventory
wxanalysis --event 'Dec 6 Gulf Coast' --domain regional --package smoke \
  --exact hrrr=2026-12-05T00:00Z --exact rap=2026-12-04T21:00Z \
  --exact rrfs=2026-12-05T00:00Z --valid 2026-12-06T06:00Z \
  --output output/dec06
```

Use a new output directory for each invocation. The [source and QC notes](docs/data.md) describe product choices, field matching, and the actual scope of the comparison utilities.

## Phase 2 analysis

Use `general` for a bounded overview, `synoptic` for 24 pressure levels, `convection` for pressure and surface fields around initiation, `fog` for near-surface and radiation fields, or `soundings` for the 50-level HRRR/RAP native profile subset. Override the requested gridded fields or pressure levels with `--parameters` and `--pressure-levels`. Check large requests with `--inventory-only` before downloading. The default artifact retention is now 30 days. Repositories can set the `WXANALYSIS_RETENTION_DAYS` Actions variable within their retention policy.

A partial run keeps the available products in an artifact and reports nonzero status. A complete grid-only run can publish even when there are no station points. See the [diagnostic methods](docs/diagnostics.md) and [AI retrieval workflow](AGENTS.md).

## Operational discovery and verification

See [Phase 4 operational integration](docs/phase4-operational.md) for automatic
cycle selection by common UTC valid time, NOAA/AWC METAR verification, searching
previous datasets, the optional index cache, operational REFS products and
real-data reproduction commands.
