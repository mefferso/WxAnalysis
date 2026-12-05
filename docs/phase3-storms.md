# Native-grid storm-object QA

## Repeat the December 6 check

Use HRRR and RRFS initialized December 5 at 00Z, and RAP initialized December 4 at 21Z. For each model, run `wxanalysis --models MODEL --exact MODEL=CYCLE --vertical pressure --parameters reflectivity,qpf --domain=-96,28,-88,34 --output CASE/objects-MODEL`. Use leads 18–45 inclusive for HRRR and RRFS, and 21–48 inclusive for RAP, with every hour listed in `--leads`. All three have the same 28 valid times from 18Z December 5 through 21Z December 6. Use the same model, cycle and domain in a second run with `--valid 2026-12-06T04:00Z --parameters temperature_2m,dewpoint_2m,u_10m,v_10m --output CASE/env-MODEL`. Each case directory is an ordinary WxAnalysis export.

Run `python examples/phase3_storms.py CASE summary.json --tracks tracks.json`. The summary includes lineage and threshold-dependent event counts. The optional graph lists every native object, cell-area sum, corridor-intersecting area, centroid, proposed parents and children, and overlap. The script analyzes 25, 35 and 40 dBZ at a common 100 km² physical minimum. The corridor is 91.55–89.95°W and 30.30–31.50°N. The western domain includes upstream eastern Texas. See the [machine-readable case results](phase3-storm-summary.json).

## Interpret the graph

Label eight-connected cells above the configurable threshold. Sum their physical areas from projected spacing divided by the directional map-scale product. Values stay on their native grids. This applies the same physical minimum to 3-km and 13-km products, though differing resolution still changes the objects and their sampled amplitudes.

Compare adjacent snapshots on the same model, cycle, product, and verified physical grid. Keep all overlapping or speed-feasible links. The default horizontal search permits up to 30 m/s over one hour, with distances bounded conservatively by the native map scales. A distance-only link is explicitly uncertain. Positive overlaps on multiple branches produce split/merge **candidates**. Other many-to-many associations stay ambiguous. There is no extrapolation across a time gap. Coverage edges and missing grid cells inside the displacement envelope veto an interior-development or dissipation interpretation. An unlinked new interior object can be a local initiation candidate after a quiet previous footprint, or a redevelopment candidate when there is older threshold coverage and a sampled lull. These labels describe reflectivity objects at this threshold and resolution, not uninterrupted cell identity or physical causes. A unique link crossing into the corridor is an upstream-arrival candidate. Domain entry and exit labels retain the possibility of coverage gain or loss.

## Matched environment

The case samples the 04Z environment on a common 15-km equal-area lattice, with 03Z and 04Z histories. Each model must have both reflectivity and native one-hour total precipitation ending at each history time. No multi-hour total fills a missing hour. For every model and time, exclude history cells at or above 20 dBZ or 0.254 mm and buffer activity and coverage edges by 20 km. Use nearest native cells on the lattice within a native cell-distance bound and intersect the surviving geographic samples. The comparison requires at least 10 common samples and 50% common coverage. The JSON reports the usable area and coordinates, per-model eligible counts and either matched means or a coverage veto. Speed is calculated from the 10-m wind pair. This comparison describes a common largely quiet sample before the 05Z snapshot. Earlier modification and sub-hourly motion remain unresolved.

The method is limited to regular native Lambert grids and sampled object topology. It does not establish observed storm evolution, continuous ancestry, unambiguous sub-hourly motion, or environmental causality. Use higher frequency data and observations where available.

## December 6 results

At 35 dBZ and 100 km², the first qualifying object intersected the corridor at 21Z December 5 in RRFS, 23Z in HRRR, and 00Z December 6 in RAP. All three had qualifying corridor objects at 21Z December 6. That ordering differs from the earlier box-maximum-only method because small echoes can cross the intensity threshold without forming a qualifying object. The graph retained unresolved associations for all corridor detections at this threshold with the 30 m/s search. It did not identify a unique upstream arrival in the default corridor comparison. Candidate counts are sampled objects and can include multiple detection times for one echo system.

The 04Z environmental test had 90 lattice points. HRRR, RAP and RRFS individually retained 72, 3 and 36 quiet points, respectively. Their intersection retained **one out of 90 points**, approximately 225 km². The comparison correctly declined to report matched means. Individual-model means from different geographic samples cannot resolve the timing mechanism in this case.

Repeat with `--thresholds 35 --maximum-speed-ms 15` to test sensitivity. Reducing the search bound from 30 to 15 m/s produced one possible RRFS corridor entry and more unlinked interior growth candidates, without resolving associations. The summary includes both settings. This sensitivity is a reason to preserve alternative links and avoid describing any particular object as continuously tracked through the lull.

## Phase 4 graph and quiet-history checks

A qualifying detection within motion range of a previously sub-area echo now receives
`sub_area_precursor_candidate` when no qualifying parent can be linked and coverage
permits the comparison. The graph still applies the configured physical-area minimum to
its nodes. Multiple canonical exact-hour total-precipitation fields veto the matched
sample, even when their values happen to agree. The status `ambiguous_hourly_qpf`
includes the model, valid time and sorted variable names.

Graph IDs include a lineage hash over the model, product, cycle, physical grid,
all tracking settings and corridor, followed by the valid UTC time and label.
Repeat exports of the same lineage and frame use the same ID. An export combining
different configurations should preserve the `lineage_id` and parent/child references.

A fresh NOAA rerun of the 84 hourly model frames and three 04Z environmental
snapshots produced 7,705 unique IDs from 7,705 nodes and 57,592 candidate edges.
Every edge resolved within its lineage in both directions. Fifty-three qualifying
detections had an ambiguous sub-area precursor across the three thresholds.
The 35 dBZ corridor ordering and counts were preserved (RRFS 21Z, 28; HRRR 23Z,
82; RAP 00Z, 57). The matched-environment calculation still retained one of 90
lattice points and withheld the means.

## Loss of a qualifying footprint

When a parent has an observable movement envelope and no qualifying child,
above-threshold objects that fall below the area minimum can still be
plausible successors. The parent gets `sub_area_successor_candidate` and
`end_association_uncertain`. Its evidence lists the successor footprints'
physical area, nearest distance, overlap and peak reflectivity. Qualifying
nodes and their ordinary graph edges retain the configured area filter.
Coverage gaps and domain edges retain their existing vetoes. These are
candidate associations and cannot identify uninterrupted storm identity.

Reproduce with NOAA HRRR initialized December 5 at 18Z and leads 26–27.

```sh
wxanalysis --models hrrr --exact hrrr=2026-12-05T18:00Z \
  --leads 26,27 --parameters reflectivity --vertical pressure \
  --domain=-96,28,-88,34 --output shrink-case
```

Open the two `shrink-case/grids/*.nc` exports and call
`track_echoes(frames, StormConfig(40, 100, 15))`. The 20Z UTC December 6 parent
centered at 31.29545°N, 90.64937°W covers 141.8 km². The following hour
includes a 79.8 km² candidate with 17.7 km² of overlap and a 48.75 dBZ
peak. The parent now reports a sub-area successor with uncertain association.

The two-frame replay took a median 0.17 s across seven repeats in the
validation environment, compared with 0.17 s before the change (0.172 s
and 0.165 s before rounding). Both graphs retained the same 49 qualifying
nodes. The additional footprint scan only applies when a qualifying
parent has no qualifying child and the motion envelope is observable.
