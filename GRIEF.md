# GRIEF.md — Harsh Referee Stress-Test & Sensitivity Audit

> **SOCIAL EMBARGO: no X/social until Ricardo's green light.**

Acting as the harshest possible referee, we attacked every assumption in our Top-10 target map and quantified exactly what survives and what shifts:

## 1. Quantitative Sensitivity Table (All 6 Stress Tests vs Primary Model B)
| Stress Test / Referee Attack | Top-10 Overlap with Model B | New #1 Target `(lat, lon)` | Posterior Mean Lat | Verdict |
|---|---:|---|---:|---|
| **Primary Model B (Student-$t$ × Terrain-POD)** | `10/10` | `(-34.5223, 93.7721)` (`T01`) | `-34.545°S` | Baseline |
| **Attack 1: Steeper slope cutoff (`θ₀ = 10°` ATSB / `13°` AUV)** | **`10/10`** | `(-34.6574, 93.5522)` (`T02`) | `-34.595°S` | **Invariant** — exact same 10 targets! |
| **Attack 2: Narrower Armada swath (`r = 3.0 km`)** | **`10/10`** | `(-34.5223, 93.7721)` (`T01`) | `-34.551°S` | **Invariant** — exact same 10 targets! |
| **Attack 3: Wider Armada swath (`r = 8.0 km`)** | **`10/10`** | `(-34.5223, 93.7721)` (`T01`) | `-34.538°S` | **Invariant** — exact same 10 targets! |
| **Attack 4: Argo/MEOP isoscape shift (`-1.21°` southward)** | **`8/10`** | `(-35.6024, 92.2865)` (`T03`) | `-34.688°S` | **Robust** — elevates `T03` (`35.60°S`) to #1! |
| **Attack 5: Correlated search misses (`S = 1 - max(POD)`)** | **`7/10`** | `(-34.6574, 93.5522)` (`T02`) | `-34.452°S` | **Robust** — core `S34_35` & `S35_36` scarps hold! |
| **Attack 6: Flat-POD ablation (ignore seabed slope)** | **`4/10`** | `(-32.8128, 95.6417)` | `-34.537°S` | **Expected break** — proves terrain shadowing drives `T01–T04`! |

## 2. Five Concrete Referee Objections & Honest Disclosures
1. **Why did `T01–T04` (`98–100%` 5 m mosaic imaged) beat un-imaged flat `S34_35` interior holes?**
   - **Answer:** OI 2018 covered `16,367.9 km²` (`84.3%`) of `S34_35` and OI 2025–26 Armada Phases 1–4 cleared another `3,166.5 km²` of `S34_35`, specifically sweeping the flat interior mosaic holes! On flat seabed (`< 5°`), OI 2018 + OI 2025–26 reduce survival to `S <= 0.02–0.15`. By contrast, `T01–T04` sit on extreme `34.1°–42.5°` Broken Ridge / Diamantina escarpment walls (`mean_slope = 12.1°–16.3°`), had `0.0%` OI 2025–26 re-clearance, and retain `S = 0.27–0.41` even after ATSB + OI 2018!
   - **Caveat:** If OI 2018's Hugin AUVs achieved higher steep-slope POD (`θ₀ > 25°`) than our conservative `18°` model, survival at `T01–T02` and `T04` would drop relative to `T03` (`oi2018_covered_pct = 18.5%` ONLY!) and `T05` (`0.0%` ATSB mosaic). Thus **`T03_S35_36` (`-35.6024, 92.2865`) is the single cleanest target that was largely missed by BOTH OI 2018 (`18.5%`) and OI 2025–26 (`0.0%`)!**
2. **Why is `LOO stability` `3/5` (not `5/5`) for `T01–T04` and `T08`?**
   - Inspecting `loo_surviving_runs`: `T01–T04` and `T08` survive **3/3** oceanographic/geochemical drops (`drop wa_beach`, `drop windage`, `drop barnacle`), and ONLY leave the Top 10 when we drop **`bto_bfo`** (removing the satellite kinematics altogether lets barnacle+windage pull the Top 10 north into `S32_33`) OR drop **`eof`** (removing the cross-arc spiral-dive prior spreads posterior out to the unsearched `±25–40 NM` margins!). That is physically expected and mathematically honest: pinpointing to `25 km²` requires BOTH along-arc kinematics (`BTO+BFO`) and cross-arc energy (`EOF`).
3. **Why did `T05, T09, T10` (`S32_33`) appear in Model B (Student-$t$) but NOT Model A (Gaussian)?**
   - Gaussian tails on `BTO+BFO` (`34.6°S–37.8°S`) crush `32.5°S–32.8°S` by `> 10` log-units, whereas Student-$t$ ($\nu = 3$) preserves heavy-tail compatibility with Barnacle δ¹⁸O (`-30.94°S`) + Windage (`-32.41°S`) + `0.0%` ATSB 5 m mosaic coverage in `S32_33`. We disclose that `T09` and `T10` have low LOO stability (`1/5`, surviving only when `bto_bfo` is dropped) and should be treated as secondary hedge targets behind `T01–T05`.
4. **WGS84 7th-Arc Oblateness Bug Caught & Fixed Before Unblinding:**
   - Our initial spherical range-circle approximation deviated by `10.89 km` from `Arc 7 at 20000ft` across `32°S–39°S`. Caught by `pytest` BEFORE unblinding, replaced with exact dense-polyline WGS84 perpendicular distance (`0.242 km` max error), and locked permanently in `tests/test_pinpoint.py`.
5. **No Claims Beyond `32°S–39°S`:**
   - Our 5 m AusSeabed mosaic + GMRT bathymetry tile set covers `32°S–39°S`. Any target north of `32°S` (e.g., `25°S–32°S`, searched by OI 2018) is outside the pixel-streamed domain and is explicitly not ranked here.
