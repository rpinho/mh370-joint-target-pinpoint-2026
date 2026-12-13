# RESULTS.md — MH370 Joint Target Pinpointing Map

> **SOCIAL EMBARGO: no X/social until Ricardo's green light.**

## 1. Pre-Unblinding Synthetic Hidden-Wreck Recovery Controls (`N = 4,800`)
All 8/8 frozen pre-unblinding gates passed on M4 (`peak_rss_mib = 291.2 MiB < 400 MiB`, `seed = 20261213`, `5,669` corridor cells totaling `135,647.4 km²` across `32°S–39°S × ±40 NM`):

| Control Regime (`N = 1,200` each) | Model A (Gaussian) Top-10 Rec / Eff | Model B (Student-$t$) Top-10 Rec / Eff | Flat-POD Ablation Top-10 Rec / Eff | Gate Status |
|---|---|---|---|---|
| **R1: Real `S34_35` Interior Holes** (`213` pool cells) | `76.75%` / `19.85×` (`14.03 km`) | **`76.75%` / `19.17×`** (`14.10 km`) | `70.75%` / `17.15×` (`15.13 km`) | **PASS** (`>= 50%`, `>= 5×`) |
| **R2: Steep `>= 15°` Escarpments** (`1,957` pool cells) | `79.50%` / `17.55×` (`11.21 km`) | **`80.33%` / `17.18×`** (`11.22 km`) | `67.83%` / `11.77×` (`15.75 km`) | **PASS** (`+12.50 pp` over flat-POD) |
| **R3: Corrupted Observable (`±5°` bias)** (`611` pool cells) | `67.08%` / `39.01×` (`9.99 km`) | **`73.17%` / `45.95×`** (`9.59 km`) | `74.50%` / `48.47×` (`7.24 km`) | **PASS** (`+6.09 pp` over Gaussian) |
| **R4: Scrambled Nulls** (`5,669` pool cells) | `8.25%` / `1.03×` (`238.07 km`) | **`8.33%` / `1.02×`** (`229.12 km`) | `7.67%` / `1.02×` (`230.19 km`) | **PASS** (`<= 2.0×` chance) |

- **Why Model B (Robust Student-$t$ × Terrain-POD) won:** Matches Gaussian on clean holes (`76.75%`), beats flat-POD by `+12.50 pp` on steep `>= 15°` escarpments (`80.33%` vs `67.83%`), beats Gaussian by `+6.09 pp` (`73.17%` vs `67.08%`) and `+6.94×` efficiency (`45.95×` vs `39.01×`) under single-observable corruption, and drops cleanly to `1.02×` chance under scrambled nulls.

---

## 2. Unblinded Top 10 Ranked MH370 Search Targets (Model B Primary)
All three models converge tightly in posterior mean latitude:
- **Model A (Gaussian):** `-34.613°S`
- **Model B (Robust Student-$t$):** `-34.545°S`
- **Model C (LOO Ensemble Mean):** `-34.622°S`
- **Concentration:** The Top 10 `~228 km²` target boxes (`2,284.5 km²` total = `1.68%` of the `135,647.4 km²` corridor) capture **14.35%** of the total post-search Bayesian posterior (**8.52×** concentration vs uniform search). Every single Top 10 target has **`oi2526_cleared_pct = 0.0%`**.

| Rank | Target ID | Lat (°S) | Lon (°E) | Cross-Arc (NM) | Box (km²) | Depth (m) | Max Slope (°) | 5m Mosaic (%) | OI 2018 (%) | OI 25–26 (%) | Survival $S$ | Robust Post. Share | LOO Stab. | Model A? | Why Missed |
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

---

## 3. Band-Level Coverage & Post-Search Posterior Share (`32°S–39°S × ±40 NM`)
| Band | Corridor (km²) | 5m Mosaic (km²) | OI 2018 (km²) | OI 25–26 (km²) | Steep `>=15°` (km²) | Model A Share | Model B Share | Model C (LOO) Share |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `S32_33` | `18,575.7` | `909.5` | `15,078.0` | `0.0` | `1,453.9` | `12.15%` | `21.52%` | `24.31%` |
| `S33_34` | `19,045.2` | `6,151.7` | `15,557.1` | `56.7` | `537.1` | `22.81%` | `17.94%` | `16.23%` |
| `S34_35` | `19,419.1` | `8,064.8` | `16,367.9` | `3,166.5` | `1,173.6` | **`29.38%`** | **`24.35%`** | `20.53%` |
| `S35_36` | `19,661.7` | `12,461.1` | `9,535.8` | `3,333.9` | `805.2` | `27.05%` | `22.87%` | `20.41%` |
| `S36_37` | `19,832.0` | `18,158.5` | `0.0` | `0.0` | `475.1` | `3.06%` | `5.04%` | `5.75%` |
| `S37_38` | `19,939.3` | `18,494.8` | `0.0` | `0.0` | `833.7` | `4.93%` | `7.03%` | `10.28%` |
| `S38_39` | `19,890.5` | `18,552.4` | `0.0` | `0.0` | `694.0` | `0.62%` | `1.25%` | `2.49%` |

- **Key Synthesis Finding:** `S34_35` + `S35_36` together hold **47.22%** of Model B posterior (`56.43%` of Model A), while `S38_39` holds only **1.25%** (WA beach negative evidence + Barnacle δ¹⁸O + full 5 m mosaic coverage suppress `38°S–39°S`).
- **Peak RSS:** `337.41 MiB < 400 MiB` during full unblinded streaming + Figure 1 rendering; `291.20 MiB` during 4,800-trial controls.
- **Visual Map:** See [fig1_top10_targets_map.png](figures/fig1_top10_targets_map.png).
