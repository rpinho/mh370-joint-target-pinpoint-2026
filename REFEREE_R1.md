# REFEREE_R1.md — Blind Clean-Room Referee Report

> **Target Repo:** `rpinho/mh370-joint-target-pinpoint-2026`
> **Audited Commit:** `64ea3a72c7a2229978465f48c88ed228de9e497c` (pre-unblinding freeze `9396e42ca62097672ae28e41be17c54ffe728b51`)
> **Verification Host:** Clean-room ARM64 verification host (fresh Python virtualenv)
> **Embargo Status:** `SOCIAL EMBARGO` honored (zero external/social contact).
> **VERDICT: ACCEPT**

---

## 1. Git Pre-Registration & Unblinding Ordering Audit
- **PASS.** `9396e42` (`2026-12-13 16:41:49 -0500`) committed `FREEZE.md`, `ASSUMPTIONS.md`, `src/mh370_pinpoint/*`, and `tests/test_pinpoint.py` prior to running controls or unblinding.
- Three pre-unblinding bug-fix commits occurred between `9396e42` and `64ea3a7` (`43fcbc7` at `16:43:03`, `4bfd9e2` at `16:43:43`, `dc10a03` at `16:44:37`):
  - Replaced the spherical 7th-arc approximation (`10.89 km` oblateness error) with exact 10k-pt WGS84 dense-polyline perpendicular distance (`0.2419 km` max error) in `src/mh370_pinpoint/geometry.py:75-108` and updated `tests/test_pinpoint.py:28-40`.
  - Refactored `src/mh370_pinpoint/streaming.py` to 128-row strip streaming + `GDAL_CACHEMAX=16` to bring peak RSS below `400 MiB`.
  - Updated diagnostic key names only in `src/mh370_pinpoint/unblind.py:204-205`.
- **Zero post-freeze model, observable, or ranking edits:** `src/mh370_pinpoint/observables.py`, `src/mh370_pinpoint/controls.py`, and all Bayesian fusion / NMS ranking logic in `src/mh370_pinpoint/unblind.py` were untouched after `9396e42`.
- **Zero code edits during unblinding (`dc10a03..64ea3a7`):** Only `results/*.json`, `figures/fig1_top10_targets_map.png`, and markdown documentation were added in `64ea3a7` (`16:50:16 -0500`).

---

## 2. Fresh-Clone `pytest` & Bit-for-Bit Reproduction
Cloned commit `64ea3a7` cleanly into a fresh temporary directory and symlinked the 14 raw GeoTIFFs (`bathy_S*.tif`, `mosaic5m_z10_S*.tif`):
- **`pytest -v`:** **5/5 PASSED** in `58.38 s`:
  - `test_seventh_arc_accuracy_and_sign` (`< 0.5 km` WGS84 polyline error): **PASSED**
  - `test_kml_parsers_and_port_exclusion`: **PASSED**
  - `test_student_t_outlier_robustness_vs_gaussian`: **PASSED**
  - `test_terrain_pod_survival_monotonicity_and_correlation`: **PASSED**
  - `test_streaming_rss_bound_and_nms_separation` (`< 400 MiB` peak RSS): **PASSED**
- **`python -m mh370_pinpoint.unblind`:**
  - **Bit-for-bit reproduction (`exact_match_excluding_runtime`):** **`True`** — every coordinate, cell/box area, slope, coverage percentage, survival probability, posterior share, band table, LOO stability, and GRIEF sensitivity entry in `results/unblinded_top10_targets.json` reproduced identically.
  - **Peak RSS:** `333.16 MiB < 400 MiB` (committed: `337.41 MiB`; elapsed: `58.88 s`).

---

## 3. Adversarial Verification of Top 10 Coordinates

### 3.1 GMRT Bathymetric Slopes & Exact `dx/dy` `cos(lat)` Scaling
- Verified all 7 `bathy_S*.tif` and `mosaic5m_z10_S*.tif` rasters are `EPSG:4326` (`float32`/`uint8`), pixel-aligned (`shape`, `transform`, `crs` match across every band), `nodata=None`, with `1–2` edge rows of `NaN`s (`1,003–2,008` pixels per tile).
- `src/mh370_pinpoint/streaming.py:132-136` applies exact spherical `dx = dlon * R_E * cos(lat)` and `dy = dlat * R_E`.
- Independent `float64` recomputation using both spherical metrics and exact WGS84 ellipsoid radii of curvature (`M(φ)`, `N(φ) cos φ`) confirms every Top-10 max slope to `< 0.07°`, with zero `NaN` contamination in the `3×3` neighborhood around every max-slope pixel and genuine `266–396 m` local vertical relief:

| Target ID | Lat, Lon | Reported Max Slope | Indep. Spherical `f64` | Indep. WGS84 `f64` | Uncorrected (no `cos φ`) | Local `3×3` Δz (m) | `NaN` in `3×3`? |
|---|---|---:|---:|---:|---:|---:|:---:|
| `T01_S34_35` | `-34.5223, 93.7721` | `42.5°` | `42.54°` | `42.59°` | `42.00°` | `396.1 m` | `False` |
| `T02_S34_35` | `-34.6574, 93.5522` | `34.9°` | `34.89°` | `34.95°` | `34.88°` | `299.9 m` | `False` |
| `T03_S35_36` | `-35.6024, 92.2865` | `34.1°` | `34.13°` | `34.16°` | `33.12°` | `265.7 m` | `False` |
| `T04_S34_35` | `-34.7926, 93.5522` | `36.2°` | `36.25°` | `36.20°` | `34.41°` | `362.5 m` | `False` |
| `T05_S32_33` | `-32.6328, 95.9166` | `39.0°` | `39.00°` | `39.07°` | `38.99°` | `337.9 m` | `False` |
| `T06_S33_34` | `-33.5776, 94.8179` | `39.5°` | `39.54°` | `39.57°` | `38.11°` | `327.1 m` | `False` |
| `T07_S33_34` | `-33.7575, 94.5980` | `36.5°` | `36.52°` | `36.55°` | `35.23°` | `299.6 m` | `False` |
| `T08_S35_36` | `-35.2431, 92.7814` | `32.3°` | `32.32°` | `32.27°` | `30.50°` | `273.8 m` | `False` |
| `T09_S32_33` | `-32.7674, 95.8067` | `30.6°` | `30.60°` | `30.62°` | `29.01°` | `294.5 m` | `False` |
| `T10_S32_33` | `-32.4972, 95.9166` | `30.9°` | `30.86°` | `30.88°` | `30.05°` | `340.8 m` | `False` |

### 3.2 OI 2025–26 Armada Clearance (`0.0%` Across All Top 10)
- **PASS.** Audited all 5 Armada KML files in `data/raw/armada/` (`1,219` on-station `< 5.0 kts` fixes across Phases 1–4; confirmed `ARMADA 78 06 - MH370-CAPTION.net.kml` is a `798`-pt / `357`-on-station duplicate of Phase 2, properly excluded by `src/mh370_pinpoint/geometry.py:165-170`).
- Every Top-10 target lies **`>= 10.24 km`** from the nearest on-station `< 5.0 kts` Armada fix (`T01: 13.61 km`, `T02: 10.24 km`, `T03: 42.89 km`, `T04: 14.41 km`, `T05: 173.75 km`, `T06: 50.90 km`, `T07: 41.96 km`, `T08: 35.82 km`, `T09: 155.75 km`, `T10: 187.27 km`), strictly outside both the `5.5 km` nominal swath and the `8.0 km` stress-test swath. Even including all high-speed transits, the closest passes to `T02` (`1.57 km`) and `T01` (`6.02 km`) were at `9.4 kts` and `9.1 kts` (mother-ship transit, not AUV search).

### 3.3 `S32_33` `0.0%` 5 m Mosaic Coverage Boundary Check
- **PASS (genuine AusSeabed ATSB northern search boundary, NOT a tile-fetch artifact).**
- `mosaic5m_z10_S32_33.tif` spans `(-33.004°, -31.996°) × (94.319°, 96.529°)` cleanly and contains `22,004` imaged (`mosaic == 1`) pixels (`4.03%`) tapering smoothly northward:
  - `[-33.0°, -32.9°)`: `12,946` px
  - `[-32.9°, -32.8°)`: `7,114` px
  - `[-32.8°, -32.7°)`: `1,397` px (northernmost imaged pixel at `-32.7209°S`, lon `[95.1468°, 95.7737°]`)
  - `[-32.7°, -32.0°)`: `0` px
- `T05_S32_33` (`34.33 km`), `T09_S32_33` (`16.31 km`), and `T10_S32_33` (`44.84 km`) genuinely sit north/northeast of the ATSB 5 m mosaic boundary (inside the OI 2018 search zone where `oi2018_covered_pct = 100.0%`).

### 3.4 Model A/B/C Convergence, LOO Stability & Disjoint Box Accounting
- **PASS.** Model A (`-34.613°S`), Model B (`-34.545°S`), and Model C LOO (`-34.622°S`) converge within `0.077°`.
- LOO stability (`3/5` for `T01–T04` and `T08`, surviving all 3 oceanographic/geochemical drops and shifting only when removing `bto_bfo` or `eof`) is verified and honestly disclosed in `GRIEF.md:22-25`.
- Pairwise Top-10 separation is `>= 15.03 km` (`T02–T04 = 15.03 km`, `T05–T10 = 15.07 km`). Although two pairs are slightly `< 16.0 km`, the `r <= 8.0 km` cell neighborhoods are **100% disjoint** (`sum_box_cells = 90 == union_box_cells = 90`, `union_box_area = 2,284.5 km²`, `union_box_post = 0.1435`), so there is **zero double-counting** in `src/mh370_pinpoint/unblind.py:215-216`.

---

## 4. Non-Blocking Minor Notes (Zero Impact on Top 10)
1. **Linear vs. log-linear WA BF interpolation (`src/mh370_pinpoint/observables.py:141` vs. `FREEZE.md:24`):** `FREEZE.md:24` specifies log-linear interpolation of `wa_bfs`, whereas `observables.py:141` linearly interpolates `wa_bfs` before applying `np.log`. Direct M4 check shows `max_log_diff = 0.193`, **`top10_exact_match_if_loglin = True`** (identical Top 10 targets in identical rank order), and a `+0.029°` shift in Model B posterior mean latitude (`-34.545°S -> -34.516°S`).
2. **Integer-latitude band-boundary cell splitting (`src/mh370_pinpoint/streaming.py:215-218` vs. `ASSUMPTIONS.md:12`):** Because `1.0 / 0.045 = 22.222...` is non-integer and cells are aggregated per-band, `49 / 5,669` cells (`0.86%`) straddling integer latitudes (`-33°S .. -38°S`) are split into two partial cells across adjacent bands. None of the Top 10 targets lie on an integer latitude, so rankings are unaffected.
3. **Minor wording precision (`LAUNCH_FACTS.md:14`):** `LAUNCH_FACTS.md:14` states `#1 Target: T01_S34_35 ... invariant to r=3/8 km and θ₀=10°`; strictly, under `θ₀=10°`, `T01` remains in the Top 10 (`10/10` overlap) while `T02` takes `#1` (as accurately reported in `GRIEF.md:11`). Also `src/mh370_pinpoint/streaming.py:120-128` could assert `db.shape == dm.shape and db.transform == dm.transform` defensively (verified `True` on all 7 bands).

---

## 5. Final Verdict
**VERDICT: ACCEPT**
All pre-registration, fresh-clone `pytest` (`5/5`), bit-for-bit reproducibility, `< 400 MiB` RSS, WGS84 7th-arc geometry, GMRT slope (`dx/dy` `cos(lat)`), OI 2025–26 clearance, `S32_33` mosaic boundary, and Model A/B/C convergence checks pass.
