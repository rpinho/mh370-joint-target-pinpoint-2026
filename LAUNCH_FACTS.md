# LAUNCH_FACTS.md — Verified Numbers & Embargo Notice

> **SOCIAL EMBARGO: no X/social until Ricardo's green light.**

- **Study:** MH370 Joint Target Pinpointing Map (Pixel-Level Bayesian Fusion of 7 Verified Physical & Search Constraints)
- **Domain:** `32.0°S–39.0°S × ±40 NM` along 00:19:29 UTC 7th arc (`135,647.4 km²`, `5,669` cells, WGS84 polyline error `0.242 km`)
- **Pre-Unblinding Controls (`4,800` trials, seed `20261213`):** `8/8` gates passed; `peak_rss_mib = 291.2 MiB < 400 MiB`.
  - Real `S34_35` holes: `76.75%` Top-10 recovery, `19.17×` efficiency gain vs uniform search.
  - Steep `>= 15°` escarpments: `80.33%` Top-10 recovery (`+12.50 pp` over flat-POD ablation).
  - Corrupted observable (`±5°` bias): `73.17%` Student-$t$ vs `67.08%` Gaussian (`+6.09 pp`).
  - Scrambled nulls: `8.33%` recovery, `1.02×` efficiency (chance baseline).
- **Unblinded Posterior Mean Latitude:** Model A `-34.613°S`, Model B `-34.545°S`, Model C LOO `-34.622°S`.
- **Top 10 Targets Total:** `2,284.5 km²` (`1.68%` of corridor) holds `14.35%` of posterior (`8.52×` concentration); `0.0%` OI 2025–26 clearance on all 10 targets.
- **#1 Target:** `T01_S34_35` (`-34.5223°S, 93.7721°E`, `-4,231 m`, `42.5°` max slope, `1.861%` box share, LOO `3/5`; invariant as `#1` under `r=3/8 km`, and remains in the Top 10 under `θ₀=10°` with `10/10` overlap while `T02` takes `#1`).
- **Cleanest Dual-Uncovered Target:** `T03_S35_36` (`-35.6024°S, 92.2865°E`, `-4,027 m`, `34.1°` max slope, only `18.5%` OI 2018, `0.0%` OI 25–26, `1.863%` share, #1 under Argo `-1.21°` shift).
- **Primary Figure:** `figures/fig1_top10_targets_map.png`.
- **Tests:** `5/5` permanent `pytest` tests passing (`100%`), including `< 400 MiB` RSS bound and `< 0.5 km` WGS84 7th-arc accuracy.
