"""Unblinded pixel-streamed MH370 Joint Target Pinpointing Map + LOO + GRIEF sensitivities + Figure."""
from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Dict, List, Optional

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import logsumexp

from .geometry import SeventhArc, haversine_km
from .observables import ObservableParams, compute_prior_loglik, load_verified_observables
from .streaming import BANDS, CorridorGrid, current_max_rss_mib, select_top_k_targets, stream_corridor_grid

LOO_OBSERVABLES = ["bto_bfo", "eof", "wa_beach", "windage", "barnacle"]


def _posterior_on_grid(
    grid: CorridorGrid,
    params: ObservableParams,
    model: str = "B_student_t",
    drop_observable: Optional[str] = None,
    surv_key: str = "surv_ind",
    barnacle_shift_override: float = 0.0,
) -> np.ndarray:
    ll = compute_prior_loglik(
        grid.lat,
        grid.d_cross_nm,
        params,
        model=model,
        drop_observable=drop_observable,
        barnacle_shift_override=barnacle_shift_override,
    )
    surv = getattr(grid, surv_key)
    log_post = ll + np.log(np.maximum(surv, 1e-6)) + np.log(grid.area_km2)
    log_post -= logsumexp(log_post)
    return np.exp(log_post)


def _classify_why_missed(
    mosaic_pct: float,
    oi18_pct: float,
    oi25_pct: float,
    max_slope: float,
    d_cross_nm: float,
    band_name: str,
) -> str:
    reasons = []
    if mosaic_pct < 20.0:
        if band_name == "S34_35" and abs(d_cross_nm) <= 25.0:
            reasons.append("Real S34_35 5m mosaic interior hole")
        else:
            reasons.append(f"Un-imaged in 5m mosaic ({mosaic_pct:.0f}% cov)")
    elif mosaic_pct < 85.0:
        reasons.append(f"Partial 5m mosaic gap ({100.0 - mosaic_pct:.0f}% un-imaged)")

    if max_slope >= 15.0:
        reasons.append(f"Steep escarpment ({max_slope:.1f}° max slope -> sonar shadow)")
    elif max_slope >= 10.0:
        reasons.append(f"Moderate-steep terrain ({max_slope:.1f}° max slope)")

    if oi18_pct < 15.0 and oi25_pct < 15.0:
        reasons.append("Uncovered by OI 2018 & OI 2025-26")
    elif oi25_pct < 15.0:
        reasons.append("Not re-cleared by OI 2025-26")

    return "; ".join(reasons) if reasons else "Residual post-search POD margin"


def _local_box_stats(grid: CorridorGrid, idx: int, post: np.ndarray, radius_km: float = 8.0) -> Dict[str, float]:
    """Aggregate exact ~200 km^2 (r <= 8 km) actionable search box around target cell."""
    dists = haversine_km(grid.lat[idx], grid.lon[idx], grid.lat, grid.lon)
    mask = dists <= radius_km
    box_area = float(np.sum(grid.area_km2[mask]))
    box_post = float(np.sum(post[mask]))
    return {"box_km2": round(box_area, 1), "box_posterior_share": round(box_post, 5)}


def run_unblinded_pinpoint(data_raw_dir: Path, out_dir: Path, fig_path: Path) -> Dict:
    """Execute full unblinded fusion (Models A, B, C + GRIEF sensitivities) and generate Figure 1."""
    t0 = time.time()
    grid = stream_corridor_grid(data_raw_dir)
    params = load_verified_observables(data_raw_dir / "observables")
    arc = SeventhArc(data_raw_dir / "armada" / "doc.kml")

    post_a = _posterior_on_grid(grid, params, model="A_gaussian", surv_key="surv_ind")
    post_b = _posterior_on_grid(grid, params, model="B_student_t", surv_key="surv_ind")

    # Model C: Leave-One-Observable-Out (LOO) ensemble on Model B
    loo_posts: Dict[str, np.ndarray] = {}
    loo_top10: Dict[str, List[int]] = {}
    for obs in LOO_OBSERVABLES:
        lp = _posterior_on_grid(grid, params, model="B_student_t", drop_observable=obs, surv_key="surv_ind")
        loo_posts[obs] = lp
        loo_top10[obs] = select_top_k_targets(grid.lat, grid.lon, lp, k=10, min_sep_km=15.0)
    post_c_loo_mean = np.mean(np.stack(list(loo_posts.values()), axis=0), axis=0)

    # Extract Top 10 targets for Model B (primary) and Model A (comparison)
    top10_b = select_top_k_targets(grid.lat, grid.lon, post_b, k=10, min_sep_km=15.0)
    top10_a = select_top_k_targets(grid.lat, grid.lon, post_a, k=10, min_sep_km=15.0)

    # GRIEF sensitivity variants
    sens_specs = {
        "correlated_survival": dict(model="B_student_t", surv_key="surv_corr"),
        "steep_threshold_10deg": dict(model="B_student_t", surv_key="surv_steep10"),
        "argo_shifted_minus_1p21deg": dict(
            model="B_student_t", surv_key="surv_ind", barnacle_shift_override=-params.argo_shift_deg
        ),
        "armada_radius_3km": dict(model="B_student_t", surv_key="surv_r3"),
        "armada_radius_8km": dict(model="B_student_t", surv_key="surv_r8"),
        "flat_pod_ablation": dict(model="B_student_t", surv_key="surv_flat"),
    }
    sens_results: Dict[str, Dict] = {}
    for s_name, kwargs in sens_specs.items():
        sp = _posterior_on_grid(grid, params, **kwargs)
        s_top10 = select_top_k_targets(grid.lat, grid.lon, sp, k=10, min_sep_km=15.0)
        # Overlap with primary Model B Top 10 (within 15 km)
        overlap = 0
        for idx in top10_b:
            d = haversine_km(grid.lat[idx], grid.lon[idx], grid.lat[s_top10], grid.lon[s_top10])
            if np.min(d) <= 15.0:
                overlap += 1
        sens_results[s_name] = {
            "top10_overlap_with_model_b": overlap,
            "top1_lat": round(float(grid.lat[s_top10[0]]), 4),
            "top1_lon": round(float(grid.lon[s_top10[0]]), 4),
            "posterior_mean_lat": round(float(np.sum(grid.lat * sp)), 3),
        }

    # Build exact Top 10 table for Model B
    top10_table: List[Dict] = []
    for rank, idx in enumerate(top10_b, start=1):
        lat_v = float(grid.lat[idx])
        lon_v = float(grid.lon[idx])
        dc_v = float(grid.d_cross_nm[idx])
        band_name = BANDS[int(grid.band_idx[idx])][0]

        # Count how many of the 5 LOO runs keep a Top-10 target within 15 km of this coordinate
        loo_hits = []
        for obs in LOO_OBSERVABLES:
            l_idx = loo_top10[obs]
            d = haversine_km(lat_v, lon_v, grid.lat[l_idx], grid.lon[l_idx])
            if np.min(d) <= 15.0:
                loo_hits.append(obs)

        # Also check if Model A keeps it in Top-10 within 15 km
        in_model_a = bool(np.min(haversine_km(lat_v, lon_v, grid.lat[top10_a], grid.lon[top10_a])) <= 15.0)
        box = _local_box_stats(grid, idx, post_b, radius_km=8.0)

        mos_pct = round(float(grid.mosaic_imaged_pct[idx]), 1)
        oi18_pct = round(float(grid.oi2018_covered_pct[idx]), 1)
        oi25_pct = round(float(grid.oi2526_cleared_pct[idx]), 1)
        max_slp = round(float(grid.max_slope_deg[idx]), 1)

        why = _classify_why_missed(mos_pct, oi18_pct, oi25_pct, max_slp, dc_v, band_name)
        top10_table.append(
            {
                "rank": rank,
                "target_id": f"T{rank:02d}_{band_name}",
                "band": band_name,
                "lat": round(lat_v, 4),
                "lon": round(lon_v, 4),
                "d_cross_nm": round(dc_v, 2),
                "cell_km2": round(float(grid.area_km2[idx]), 1),
                "box_km2": box["box_km2"],
                "mean_depth_m": round(float(grid.mean_depth_m[idx]), 0),
                "max_slope_deg": max_slp,
                "mean_slope_deg": round(float(grid.mean_slope_deg[idx]), 1),
                "mosaic_imaged_pct": mos_pct,
                "oi2018_covered_pct": oi18_pct,
                "oi2526_cleared_pct": oi25_pct,
                "survival_prob": round(float(grid.surv_ind[idx]), 4),
                "cell_posterior_share": round(float(post_b[idx]), 5),
                "robust_posterior_share": box["box_posterior_share"],
                "loo_mean_cell_share": round(float(post_c_loo_mean[idx]), 5),
                "loo_stability": f"{len(loo_hits)}/5",
                "loo_surviving_runs": loo_hits,
                "in_model_a_top10": in_model_a,
                "why_missed": why,
            }
        )

    # Band-level posterior summary for Models A, B, C
    band_posteriors = {}
    for b_idx, (b_name, _, _) in enumerate(BANDS):
        m = grid.band_idx == b_idx
        band_posteriors[b_name] = {
            "model_a_share": round(float(np.sum(post_a[m])), 4),
            "model_b_share": round(float(np.sum(post_b[m])), 4),
            "model_c_loo_mean_share": round(float(np.sum(post_c_loo_mean[m])), 4),
        }

    # Plot Figure 1: Publication-quality 2-panel Top 10 Target Pinpointing Map
    _make_figure_1(grid, post_b, top10_table, arc, fig_path)

    report = {
        "social_embargo": "SOCIAL EMBARGO: no X/social until Ricardo's green light",
        "elapsed_sec": round(time.time() - t0, 2),
        "peak_rss_mib": round(current_max_rss_mib(), 2),
        "arc7_polyline_max_err_km": round(arc.max_polyline_err_km, 4),
        "arc7_spherical_vs_wgs84_km": round(arc.max_spherical_vs_wgs84_km, 3),
        "corridor_cells": int(len(grid.lat)),
        "corridor_total_area_km2": round(float(np.sum(grid.area_km2)), 1),
        "armada_on_station_fixes": grid.armada_fix_counts,
        "band_coverage_stats": grid.band_stats,
        "band_posteriors": band_posteriors,
        "model_summary": {
            "model_a_mean_lat": round(float(np.sum(grid.lat * post_a)), 3),
            "model_b_mean_lat": round(float(np.sum(grid.lat * post_b)), 3),
            "model_c_loo_mean_lat": round(float(np.sum(grid.lat * post_c_loo_mean)), 3),
            "top10_total_box_km2": round(float(sum(t["box_km2"] for t in top10_table)), 1),
            "top10_total_box_posterior_share": round(float(sum(t["robust_posterior_share"] for t in top10_table)), 4),
            "top10_overlap_model_a_vs_b": int(sum(1 for t in top10_table if t["in_model_a_top10"])),
        },
        "grief_sensitivities": sens_results,
        "top10_targets": top10_table,
    }
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "unblinded_top10_targets.json", "w") as f:
        json.dump(report, f, indent=2)
    return report


def _make_figure_1(
    grid: CorridorGrid,
    post_b: np.ndarray,
    top10_table: List[Dict],
    arc: SeventhArc,
    fig_path: Path,
) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 7.5), dpi=180)

    # Panel A: Full 32S-39S Corridor Post-Search Posterior Density + Top 10 Targets
    density = post_b / np.maximum(grid.area_km2, 1.0) * 1e4  # posterior per 10,000 km^2
    sc = ax1.scatter(
        grid.lon,
        grid.lat,
        c=np.log10(np.maximum(density, 1e-4)),
        s=7,
        cmap="inferno",
        alpha=0.88,
        edgecolors="none",
    )
    lat_line = np.linspace(-39.0, -32.0, 200)
    ax1.plot(arc.lon_at_lat(lat_line), lat_line, "c--", lw=1.4, label="7th Arc (00:19:29 UTC)")

    for t in top10_table:
        ax1.scatter(t["lon"], t["lat"], s=95, facecolors="none", edgecolors="#00ff88", lw=1.8, zorder=5)
        ax1.text(
            t["lon"] + 0.14,
            t["lat"] + 0.04,
            f"#{t['rank']}",
            color="#00ff88",
            fontsize=8.5,
            fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.12", fc="black", ec="none", alpha=0.65),
            zorder=6,
        )

    cbar = plt.colorbar(sc, ax=ax1, fraction=0.046, pad=0.04)
    cbar.set_label(r"$\log_{10}$(Posterior density per $10^4\ \mathrm{km}^2$)", fontsize=9)
    ax1.set_title("A. Post-Search Robust Student-t Posterior (32°S–39°S)\n& Top 10 Ranked Targets", fontsize=11, fontweight="bold")
    ax1.set_xlabel("Longitude (°E)")
    ax1.set_ylabel("Latitude (°S)")
    ax1.set_xlim(86.0, 97.0)
    ax1.set_ylim(-39.1, -31.9)
    ax1.grid(True, ls=":", alpha=0.35)
    ax1.legend(loc="lower right", fontsize=8.5)

    # Panel B: Zoom on Primary High-Posterior Zone (33.5S–36.5S) showing Holes + Steep Slopes
    zoom = (grid.lat >= -36.5) & (grid.lat <= -33.5)
    sc2 = ax2.scatter(
        grid.lon[zoom],
        grid.lat[zoom],
        c=grid.surv_ind[zoom],
        s=14,
        cmap="viridis",
        vmin=0.0,
        vmax=1.0,
        alpha=0.9,
        edgecolors="none",
    )
    zlat = np.linspace(-36.5, -33.5, 100)
    ax2.plot(arc.lon_at_lat(zlat), zlat, "w--", lw=1.5, label="7th Arc")

    for t in top10_table:
        if -36.5 <= t["lat"] <= -33.5:
            ax2.scatter(t["lon"], t["lat"], s=130, facecolors="none", edgecolors="#ff3366", lw=2.0, zorder=5)
            ax2.text(
                t["lon"] + 0.08,
                t["lat"] + 0.03,
                f"#{t['rank']} ({t['loo_stability']})",
                color="white",
                fontsize=8.5,
                fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.15", fc="#aa1133", ec="none", alpha=0.85),
                zorder=6,
            )

    cbar2 = plt.colorbar(sc2, ax=ax2, fraction=0.046, pad=0.04)
    cbar2.set_label("Post-Search Survival Probability $S(\\mathrm{lat},\\mathrm{lon})$", fontsize=9)
    ax2.set_title("B. Zoom 33.5°S–36.5°S: Seabed Survival $S$ (5m Holes + Steep Slopes)\n& LOO Stability (k/5)", fontsize=11, fontweight="bold")
    ax2.set_xlabel("Longitude (°E)")
    ax2.set_ylabel("Latitude (°S)")
    ax2.set_ylim(-36.5, -33.5)
    ax2.grid(True, ls=":", alpha=0.35)
    ax2.legend(loc="lower right", fontsize=8.5)

    fig.suptitle(
        "MH370 Joint Target Pinpointing Map (Pixel-Streamed 5m AusSeabed + OI 2018/2025-26 + GMRT Slope + 5-Observable Student-t Fusion)",
        fontsize=11.5,
        fontweight="bold",
        y=0.98,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    fig_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(fig_path, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[2]
    rep = run_unblinded_pinpoint(
        root / "data" / "raw",
        root / "results",
        root / "figures" / "fig1_top10_targets_map.png",
    )
    print(json.dumps(rep["model_summary"], indent=2))
    for t in rep["top10_targets"]:
        print(
            f"#{t['rank']:2d} {t['target_id']:10s} ({t['lat']:.4f}, {t['lon']:.4f}) "
            f"depth={t['mean_depth_m']:.0f}m maxSlope={t['max_slope_deg']:.1f}° "
            f"mos={t['mosaic_imaged_pct']:.1f}% oi25={t['oi2526_cleared_pct']:.1f}% "
            f"share={t['robust_posterior_share']:.4f} LOO={t['loo_stability']} | {t['why_missed']}"
        )
