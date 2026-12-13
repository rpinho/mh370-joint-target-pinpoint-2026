# MH370 Joint Target Pinpointing Map (Pixel-Level Bayesian Synthesis)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25167714.svg)](https://doi.org/10.5281/zenodo.25167714)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light.**

## Overview
This repository fuses 7 verified physical, oceanographic, geochemical, acoustic-search, and bathymetric constraints into a single reproducible, pixel-streamed (`< 400 MiB` peak RSS) Bayesian post-search survival posterior across the `32°S–39°S × ±40 NM` 7th-arc corridor (`135,647.4 km²`, `5,669` equal-area-tracked `~25 km²` cells), outputting the **Top 10 Ranked Search Targets** where MH370 is most likely still hiding.

Audited by an independent blind `CLEAN_ROOM` referee (**R1 `VERDICT: ACCEPT`**; see [REFEREE_R1.md](REFEREE_R1.md)).

## Key Results
- **Pre-Unblinding Synthetic Controls (`4,800` trials, seed `20261213`):** **`8/8` control gates passed** (`peak_rss_mib = 291.2 MiB < 400 MiB`). Model B (Robust Student-$t$ × Terrain-POD) achieves **76.75%** Top-10 recovery (`19.17×` efficiency) in real `S34_35` holes, **80.33%** steep-escarpment recovery (`>= 15°`, `+12.50 pp` over flat-POD), **73.17%** (`+6.09 pp` over Gaussian) under `±5°` single-observable corruption, and drops to **1.02×** chance on scrambled nulls.
- **3-Model Unblinded Convergence:** Model A (Gaussian: **`-34.613°S`**), Model B (Robust Student-$t$: **`-34.545°S`**), and Model C (LOO Ensemble: **`-34.622°S`**) converge within `0.077°` (`~8.5 km`) on the `34.5°S–35.6°S` Broken Ridge / Diamantina escarpment zone.
- **Top-10 Target Concentration:** `2,284.5 km²` (**`1.68%`** of corridor area) captures **`14.35%`** of total post-search Bayesian posterior (**`8.52×`** concentration vs uniform search).
- **OI 2025–26 Armada Clearance:** **`0.0%`** across all 10 targets (every target lies `>= 10.24 km` from the nearest on-station `< 5.0 kts` Armada fix).

## Top 10 Ranked Search Targets (Model B Primary)

| Rank | Target ID | Lat (°S) | Lon (°E) | Cross-Arc (NM) | Box (km²) | Depth (m) | Max Slope (°) | 5m Mosaic (%) | OI 2018 (%) | OI 25–26 (%) | Survival S | Robust Post. Share | LOO Stab. | Model A? | Why Missed |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|---|
| **1** | `T01_S34_35` | **-34.5223** | **93.7721** | `+10.80` | `228.6` | `-4231` | **`42.5°`** | `98.9%` | `100.0%` | **`0.0%`** | `0.2829` | **`1.861%`** | `3/5` | Yes | Steep escarpment (`42.5°` max slope -> sonar shadow); Not re-cleared by OI 2025–26 |
| **2** | `T02_S34_35` | **-34.6574** | **93.5522** | `+9.01` | `225.2` | `-4320` | **`34.9°`** | `98.3%` | `100.0%` | **`0.0%`** | `0.2699` | **`1.875%`** | `3/5` | Yes | Steep escarpment (`34.9°` max slope -> sonar shadow); Not re-cleared by OI 2025–26 |
| **3** | `T03_S35_36` | **-35.6024** | **92.2865** | `+8.11` | `225.9` | `-4027` | **`34.1°`** | `100.0%` | `18.5%` | **`0.0%`** | `0.3934` | **`1.863%`** | `3/5` | Yes | Steep escarpment (`34.1°` max slope -> sonar shadow); Not re-cleared by OI 2025–26 |
| **4** | `T04_S34_35` | **-34.7926** | **93.5522** | `+14.84` | `227.9` | `-4379` | **`36.2°`** | `99.4%` | `100.0%` | **`0.0%`** | `0.4107` | **`1.207%`** | `3/5` | Yes | Steep escarpment (`36.2°` max slope -> sonar shadow); Not re-cleared by OI 2025–26 |
| **5** | `T05_S32_33` | **-32.6328** | **95.9166** | `+10.15` | `229.6` | `-4195` | **`39.0°`** | **`0.0%`** | `100.0%` | **`0.0%`** | `0.5375` | **`1.760%`** | `3/5` | No | Un-imaged in 5m mosaic (`0%` cov); Steep escarpment (`39.0°`); Not re-cleared by OI 2025–26 |
| **6** | `T06_S33_34` | **-33.5776** | **94.8179** | `+7.99` | `227.7` | `-4303` | **`39.5°`** | `98.7%` | `100.0%` | **`0.0%`** | `0.1826` | **`1.053%`** | `2/5` | Yes | Steep escarpment (`39.5°` max slope -> sonar shadow); Not re-cleared by OI 2025–26 |
| **7** | `T07_S33_34` | **-33.7575** | **94.5980** | `+7.57` | `227.2` | `-4372` | **`36.5°`** | `99.7%` | `100.0%` | **`0.0%`** | `0.1322` | **`1.035%`** | `2/5` | Yes | Steep escarpment (`36.5°` max slope -> sonar shadow); Not re-cleared by OI 2025–26 |
| **8** | `T08_S35_36` | **-35.2431** | **92.7814** | `+8.46` | `226.9` | `-4131` | **`32.3°`** | `100.0%` | `100.0%` | **`0.0%`** | `0.1730` | **`0.829%`** | `3/5` | Yes | Steep escarpment (`32.3°` max slope -> sonar shadow); Not re-cleared by OI 2025–26 |
| **9** | `T09_S32_33` | **-32.7674** | **95.8067** | `+11.40` | `232.4` | `-4471` | **`30.6°`** | **`0.0%`** | `100.0%` | **`0.0%`** | `0.3759` | **`1.351%`** | `1/5` | No | Un-imaged in 5m mosaic (`0%` cov); Steep escarpment (`30.6°`); Not re-cleared by OI 2025–26 |
| **10** | `T10_S32_33` | **-32.4972** | **95.9166** | `+4.74` | `233.1` | `-3899` | **`30.9°`** | **`0.0%`** | `100.0%` | **`0.0%`** | `0.4098` | **`1.520%`** | `1/5` | No | Un-imaged in 5m mosaic (`0%` cov); Steep escarpment (`30.9°`); Not re-cleared by OI 2025–26 |

![Top 10 Ranked MH370 Search Targets Map](figures/fig1_top10_targets_map.png)

## Reproduction
```bash
pytest -v
```
Raw GMRT bathymetry and AusSeabed 5 m mosaic GeoTIFF tiles (`data/raw/sonar/*.tif`) are excluded from this repository to keep the bundle lightweight (`~2 MB`). When those rasters are not staged locally, `pytest -v` executes the geometry, KML parser, observable likelihood, and terrain-POD survival tests and cleanly skips the raw-raster streaming test. With the 14 GeoTIFFs staged under `data/raw/sonar/`, the full pipeline reproduces `results/pre_unblinding_controls.json` and `results/unblinded_top10_targets.json` bit-for-bit:
```bash
PYTHONPATH=src python -m mh370_pinpoint.controls
PYTHONPATH=src python -m mh370_pinpoint.unblind
```

See [FREEZE.md](FREEZE.md), [ASSUMPTIONS.md](ASSUMPTIONS.md), [RESULTS.md](RESULTS.md), [GRIEF.md](GRIEF.md), [LAUNCH_FACTS.md](LAUNCH_FACTS.md), and [REFEREE_R1.md](REFEREE_R1.md) for pre-registration, assumptions, full tables, adversarial sensitivity tests, and the blind clean-room referee audit.

## Authorship & AI-Assistance Disclosure
Directed by **Ricardo Pinho** (ORCID: [0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599)). Analysis, code implementation, pre-unblinding control verification, and independent blind `CLEAN_ROOM` refereeing were performed with AI agent assistance. All reported numbers and tables were reproduced bit-for-bit from a fresh clone by the blind referee. AI systems are not listed as authors. This work has not undergone external journal peer review.

## Citation
If you use this code, data provenance, or analysis, please cite:
- **Version DOI (v1.0.0):** [10.5281/zenodo.25167714](https://doi.org/10.5281/zenodo.25167714)
- **Concept DOI (all versions):** [10.5281/zenodo.25167713](https://doi.org/10.5281/zenodo.25167713)

```bibtex
@software{pinho_2026_mh370_joint_target_pinpoint,
  author       = {Pinho, Ricardo},
  title        = {{MH370 Joint Target Pinpointing Map: Pixel-Level Bayesian Fusion of Seven Physical, Oceanographic, Geochemical, Acoustic-Search, and Bathymetric Constraints}},
  year         = 2026,
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.25167714},
  url          = {https://doi.org/10.5281/zenodo.25167714}
}
```

## License
Released under [CC-BY-4.0](LICENSE).
