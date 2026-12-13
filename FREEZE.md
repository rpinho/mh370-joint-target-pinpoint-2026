# FREEZE.md — Pre-Registration Protocol (MH370 Joint Target Pinpointing Map)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light.**
> **Status:** FROZEN BEFORE UNBLINDING. Committed to git prior to scoring real MH370 target coordinates.

## 1. Objective & Spatial Domain
Fuse all verified physical, oceanographic, geochemical, acoustic-search, and bathymetric constraints into a pixel-level Bayesian post-search survival posterior across the 7th-arc corridor:
- **Latitude domain:** `32.0°S` to `39.0°S` (7 exact 1° bands: `S32_33` through `S38_39`), streamed band-by-band so peak RSS `< 400 MiB`.
- **Cross-arc domain:** `[-40 NM, +40 NM]` (`±74.08 km`) around the 00:19:29 UTC 7th arc (Inmarsat-3F1 sub-satellite point `1.648°N, 64.467°E`, geocentric range angle matching Ashton et al. 2015 / `Arc 7 at 20000ft` to `< 1 km`).
- **Native pixel streaming:** Every `~200 m` pixel of the 7 GMRT bathymetry GeoTIFFs (`bathy_S32_33.tif` .. `bathy_S38_39.tif`) and aligned 4-layer 5 m AusSeabed mosaic coverage masks (`mosaic5m_z10_S32_33.tif` .. `mosaic5m_z10_S38_39.tif`) is processed band-by-band and aggregated onto a `0.045° lat × 0.055° lon` (`~25 km²`, `5 km × 5 km`) target grid.
- **Target Extraction Rule:** Greedy non-maximum suppression on the `~25 km²` post-search posterior grid with minimum `15.0 km` center-to-center great-circle separation, extracting the **Top 10 Ranked Search Targets** (`box_km2` = local `3×3` / connected high-posterior neighborhood or exact `25 km²` cell area, reported transparently alongside its `3×3` `~225 km²` search box).

## 2. Fused Verified Observables (All Locked Before Unblinding)
1. **Exact 7-Arc BTO+BFO Kinematic Likelihood (`bto_bfo_unblind.json`):**
   - 3-mode autopilot mixture across viable trajectories:
     - `const_true_track`: `μ = -37.768°`, `σ = 0.40°`, weight `0.45`
     - `single_turn`: `μ = -34.601°`, `σ = 0.85°`, weight `0.40`
     - `const_true_heading`: `μ = -35.570°`, `σ = 0.35°`, weight `0.15`
2. **End-of-Flight Energy / Spiral-Dive Cross-Arc Spread (`eof_energy_bounds.json`):**
   - Two-component physical mixture over signed cross-arc distance `d_cross` (NM, positive = southeast / outside arc):
     - `75%` uncontrolled spiral dive: `μ = +7.0 NM`, `σ = 5.6 NM` (combining `2.3–17.5 NM` physical dive spread and `±2.5 NM` BTO arc uncertainty)
     - `25%` RAT-only / brief glide: `μ = +11.9 NM`, `σ = 14.0 NM`
3. **WA Beach-Search Negative Evidence (`wa_beach_unblind.json`):**
   - Exact empirical Bayes factor profile `BF(lat)` from `model_c_bayes.primary_on_model_a` (`-40°S: 0.0510`, `-38°S: 0.1853`, `-36°S: 0.5024`, `-34°S: 0.7994`, `-32°S: 0.9631`, `-30°S: 0.5769`), log-linearly interpolated in latitude.
4. **3-Class Debris Windage Backtrack (`windage_backtrack_unblind.json`):**
   - `model_b_preregistered`: `μ = -32.406°`, `σ = 4.652°` (verified parametric summary of the 3-class posterior whose C1 airfoil MAP is `-35.0°`).
5. **Barnacle δ¹⁸O + Argo/MEOP Isoscape Shift (`barnacle_sst_unblind.json` + `argo_seal_sst_unblind.json`):**
   - `Extended_ATSB_DeDeckker_24_18_25` Model C Hierarchical: `μ_raw = -30.940°`, `σ_stat = 2.689°`.
   - Argo/MEOP empirical OISST + salinity isoscape shift: `Δlat = 1.206°` (`+1.17°`–`1.21°` systematic sensitivity). Combined uncertainty `σ_eff = sqrt(2.689² + 1.206²) = 2.947°`; primary center `μ = -30.940°` with sensitivity check at shifted `-32.146°`.
6. **Seabed Search Survival `S(lat, lon)` (Real 4-Layer 5 m AusSeabed Mosaic + OI 2018 + OI 2025–26 + GMRT Slope):**
   - Local bathymetric slope `θ(lat, lon)` computed from GMRT `bathy_S*.tif` via exact spherical metric central differences (`dx = dlon·R_E·cos(lat)`, `dy = dlat·R_E`).
   - ATSB 4-layer 5 m mosaic (`mosaic5m_z10_S*.tif`): `POD_atsb(θ) = 0.90 / (1 + exp((θ - 15.0°)/3.5°))` where `mosaic == 1`, else `0`.
   - OI 2018 polygon (`doc.kml` -> `'Ocean Infinity 2018 search'`): `POD_oi18(θ) = 0.85 / (1 + exp((θ - 18.0°)/4.0°))` where inside polygon, else `0`.
   - OI 2025–26 Armada Phases 1–4 (`ARMADA 78 06` P1–P2, `ARMADA 86 05` P3–P4 on-station fixes with speed `< 5.0 kts`, effective AUV-fleet swath radius `r = 5.5 km`): `POD_oi2526(θ) = 0.90 / (1 + exp((θ - 18.0°)/4.0°))` where cleared, else `0`.
   - Pixel survival probability: `S(lat, lon) = (1 - POD_atsb) * (1 - POD_oi18) * (1 - POD_oi2526)`.

## 3. Three Competing Fusion Models (Swarm It)
- **Model A (Gaussian Log-Linear Fusion × Terrain-POD Survival):**
  Standard Gaussian log-likelihood sum across all 5 prior observables × pixel survival `S(lat, lon)`.
- **Model B (Robust Student-t Fusion × Terrain-POD Survival — Primary):**
  Student-t (`ν = 3`) heavy-tailed likelihoods on latitude observables (`BTO+BFO` mixture components, `Windage`, `Barnacle+Argo`), bounded `WA beach` log-BF (`floor = 0.05`), exact 2-component `EOF` cross-arc mixture × pixel survival `S(lat, lon)`.
- **Model C (Leave-One-Observable-Out [LOO] Sensitivity Ensemble):**
  Runs Model B dropping each of the 5 prior observables in turn (`drop_bto_bfo`, `drop_eof`, `drop_wa_beach`, `drop_windage`, `drop_barnacle`). Reports `loo_stability` (`k/5` LOO runs keeping target in Top 10) and LOO-mean posterior share.

## 4. Pre-Unblinding Synthetic Recovery Gates (`N = 4,800 >= 4,500`)
Before touching real MH370 target rankings, run `4,800` synthetic hidden-wreck recovery trials across 4 regimes (`1,200` each):
1. **Regime 1 (Real `S34_35` Holes, `N = 1,200`):** Planted wrecks inside real un-imaged `S34_35` mosaic holes. Gate: Top-10 search-area efficiency gain `>= 5.0×` vs uniform corridor search and Model B recovery rate `>= 50%` within `25 km` of a Top-10 target.
2. **Regime 2 (Steep `>= 15°` Escarpments, `N = 1,200`):** Planted wrecks on real `>= 15°` GMRT slopes. Gate: terrain-POD model recovers `>= 40%` within `25 km` and beats a flat-POD ablation (`POD = 0.90` everywhere) by `>= +10` percentage points.
3. **Regime 3 (Corrupted Observable, `N = 1,200`):** Planted wrecks in unsearched margins with 1 observable biased by `±5.0°`. Gate: Model B (Student-t) strictly beats Model A (Gaussian) in Top-10 recovery rate and median localization error.
4. **Regime 4 (Scrambled Nulls, `N = 1,200`):** Randomly scrambled observable-to-location mappings. Gate: search efficiency drops to near-chance (`<= 2.0×`) and recovery rate is strictly below Regimes 1–3.

## 5. Resource & Reproducibility Gates
- Peak RSS during full 7-band streaming + fusion + controls: `< 400 MiB` (verified in `pytest`).
- Deterministic fixed seeds (`seed = 20261213`); fresh git clone rerun must reproduce identical Top-10 coordinates and posterior shares to `1e-6`.
