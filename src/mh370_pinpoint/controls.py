"""Pre-unblinding synthetic hidden-wreck recovery controls (N = 4,800 >= 4,500)."""
from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Dict, List

import numpy as np
from scipy.special import logsumexp

from .geometry import haversine_km
from .observables import ObservableParams, compute_prior_loglik
from .streaming import CorridorGrid, current_max_rss_mib, select_top_k_targets, stream_corridor_grid


def _synthetic_params_for_wreck(
    true_lat: float,
    true_dc_nm: float,
    rng: np.random.Generator,
    corrupt_one: bool = False,
) -> ObservableParams:
    """Generate synthetic noisy observables around a planted hidden wreck."""
    # Draw noisy centers matching the real physical uncertainties
    bto_mu_1 = true_lat + rng.normal(0.0, 0.45)
    bto_mu_2 = bto_mu_1 + rng.normal(0.0, 0.90)
    bto_mu_3 = bto_mu_1 + rng.normal(0.0, 0.50)

    eof_mu_1 = true_dc_nm + rng.normal(0.0, 5.6)
    eof_mu_2 = true_dc_nm + rng.normal(0.0, 14.0)

    wind_mu = true_lat + rng.normal(0.0, 4.65)
    barn_mu = true_lat + rng.normal(0.0, 2.95)

    # Synthetic WA beach BF profile peaked loosely near true_lat (excluding far-south if north)
    wa_lats = np.linspace(-40.0, -20.0, 11)
    wa_bfs = np.exp(-0.5 * ((wa_lats - (true_lat + rng.normal(0.0, 3.0))) / 5.0) ** 2)
    wa_bfs = np.clip(wa_bfs / np.max(wa_bfs), 0.05, 1.0)

    if corrupt_one:
        # Inject a severe ±5.0° outlier bias into one random latitude observable
        which = int(rng.integers(0, 3))
        sign = -1.0 if rng.random() < 0.5 else 1.0
        bias = sign * 5.0
        if which == 0:
            bto_mu_1 += bias
            bto_mu_2 += bias
            bto_mu_3 += bias
        elif which == 1:
            wind_mu += bias
        else:
            barn_mu += bias

    return ObservableParams(
        bto_bfo_modes=((0.45, bto_mu_1, 0.40), (0.40, bto_mu_2, 0.85), (0.15, bto_mu_3, 0.35)),
        eof_modes=((0.75, eof_mu_1, 5.6), (0.25, eof_mu_2, 14.0)),
        wa_lats=wa_lats,
        wa_bfs=wa_bfs,
        windage_mean_lat=wind_mu,
        windage_sd_lat=4.65,
        barnacle_mean_lat=barn_mu,
        barnacle_sd_stat=2.69,
        argo_shift_deg=1.21,
        barnacle_sd_eff=2.95,
    )


def _evaluate_posterior(
    grid: CorridorGrid,
    params: ObservableParams,
    model: str,
    use_flat_pod: bool = False,
) -> np.ndarray:
    ll = compute_prior_loglik(grid.lat, grid.d_cross_nm, params, model=model)
    surv = grid.surv_flat if use_flat_pod else grid.surv_ind
    log_post = ll + np.log(np.maximum(surv, 1e-6)) + np.log(grid.area_km2)
    log_post -= logsumexp(log_post)
    return np.exp(log_post)


def _score_trial(
    grid: CorridorGrid,
    true_idx: int,
    post: np.ndarray,
    top_k: int = 10,
    hit_radius_km: float = 25.0,
) -> Dict[str, float]:
    """Compute Top-10 recovery hit, minimum distance to Top-10, and search-area efficiency gain."""
    top_idx = select_top_k_targets(grid.lat, grid.lon, post, k=top_k, min_sep_km=15.0)
    dists = haversine_km(grid.lat[true_idx], grid.lon[true_idx], grid.lat[top_idx], grid.lon[top_idx])
    min_d = float(np.min(dists))
    hit = 1.0 if min_d <= hit_radius_km else 0.0

    # Exact area searched before reaching true_idx when searching cells in descending posterior order
    order = np.argsort(post)[::-1]
    rank_pos = int(np.where(order == true_idx)[0][0])
    cum_area_to_find = float(np.sum(grid.area_km2[order[: rank_pos + 1]]))
    total_area = float(np.sum(grid.area_km2))
    # Uniform search expects 0.5 * total_area
    eff_gain = (0.5 * total_area) / max(cum_area_to_find, 1.0)
    return {"hit": hit, "min_dist_km": min_d, "area_to_find_km2": cum_area_to_find, "eff_gain": eff_gain}


def run_pre_unblinding_controls(
    data_raw_dir: Path,
    out_json: Path,
    n_per_regime: int = 1200,
    seed: int = 20261213,
) -> Dict:
    """Run 4,800 synthetic hidden-wreck recovery trials on the real seabed grid."""
    t0 = time.time()
    grid = stream_corridor_grid(data_raw_dir)
    rng = np.random.default_rng(seed)

    # Identify real seabed pools for the 3 planted-wreck regimes
    # Band index 2 = S34_35
    pool_s34_holes = np.where(
        (grid.band_idx == 2)
        & (grid.mosaic_imaged_pct < 25.0)
        & (np.abs(grid.d_cross_nm) <= 25.0)
    )[0]
    pool_steep = np.where(
        (grid.max_slope_deg >= 15.0)
        & (grid.mosaic_imaged_pct >= 50.0)
        & (np.abs(grid.d_cross_nm) <= 25.0)
    )[0]
    pool_unsearched = np.where(
        (grid.mosaic_imaged_pct < 15.0)
        & (grid.oi2018_covered_pct < 15.0)
        & (grid.oi2526_cleared_pct < 15.0)
    )[0]
    pool_all = np.arange(len(grid.lat))

    if len(pool_s34_holes) < 5 or len(pool_steep) < 5 or len(pool_unsearched) < 5:
        raise RuntimeError(
            f"Insufficient real seabed control pools: holes={len(pool_s34_holes)}, "
            f"steep={len(pool_steep)}, unsearched={len(pool_unsearched)}"
        )

    def run_regime(name: str, pool: np.ndarray, corrupt_one: bool = False, scrambled: bool = False) -> Dict:
        metrics: Dict[str, Dict[str, List[float]]] = {
            m: {"hit": [], "min_dist_km": [], "area_to_find_km2": [], "eff_gain": []}
            for m in ["model_a_gauss", "model_b_student_t", "ablation_flat_pod"]
        }
        chosen_true = rng.choice(pool, size=n_per_regime, replace=True)
        for t_idx in chosen_true:
            if scrambled:
                # Generate observables from an unrelated random location in the corridor
                obs_idx = int(rng.choice(pool_all))
                p = _synthetic_params_for_wreck(
                    float(grid.lat[obs_idx]), float(grid.d_cross_nm[obs_idx]), rng, corrupt_one=False
                )
            else:
                p = _synthetic_params_for_wreck(
                    float(grid.lat[t_idx]), float(grid.d_cross_nm[t_idx]), rng, corrupt_one=corrupt_one
                )

            for m_key, m_name, flat_flag in [
                ("model_a_gauss", "A_gaussian", False),
                ("model_b_student_t", "B_student_t", False),
                ("ablation_flat_pod", "B_student_t", True),
            ]:
                post = _evaluate_posterior(grid, p, model=m_name, use_flat_pod=flat_flag)
                sc = _score_trial(grid, int(t_idx), post)
                for k, v in sc.items():
                    metrics[m_key][k].append(v)

        summary = {"regime": name, "n_trials": n_per_regime, "pool_cells": int(len(pool)), "models": {}}
        for m_key, d in metrics.items():
            areas = np.asarray(d["area_to_find_km2"])
            total_area = float(np.sum(grid.area_km2))
            med_area = float(np.median(areas))
            summary["models"][m_key] = {
                "top10_recovery_rate": round(float(np.mean(d["hit"])), 4),
                "median_min_dist_km": round(float(np.median(d["min_dist_km"])), 2),
                "median_area_to_find_km2": round(med_area, 1),
                "median_efficiency_gain_vs_uniform": round((0.5 * total_area) / max(med_area, 1.0), 2),
            }
        return summary

    reg1 = run_regime("R1_S34_35_interior_holes", pool_s34_holes)
    reg2 = run_regime("R2_steep_ge15_escarpments", pool_steep)
    reg3 = run_regime("R3_corrupted_observable_unsearched", pool_unsearched, corrupt_one=True)
    reg4 = run_regime("R4_scrambled_null", pool_all, scrambled=True)

    # Check frozen pre-unblinding gates
    gates = {
        "G1_S34_holes_eff_ge_5x": reg1["models"]["model_b_student_t"]["median_efficiency_gain_vs_uniform"] >= 5.0,
        "G1_S34_holes_rec_ge_50pct": reg1["models"]["model_b_student_t"]["top10_recovery_rate"] >= 0.50,
        "G2_steep_rec_ge_40pct": reg2["models"]["model_b_student_t"]["top10_recovery_rate"] >= 0.40,
        "G2_steep_beats_flat_pod_by_10pp": (
            reg2["models"]["model_b_student_t"]["top10_recovery_rate"]
            - reg2["models"]["ablation_flat_pod"]["top10_recovery_rate"]
        ) >= 0.10,
        "G3_student_t_beats_gaussian_corrupted_rec": (
            reg3["models"]["model_b_student_t"]["top10_recovery_rate"]
            > reg3["models"]["model_a_gauss"]["top10_recovery_rate"]
        ),
        "G3_student_t_beats_gaussian_corrupted_dist": (
            reg3["models"]["model_b_student_t"]["median_min_dist_km"]
            < reg3["models"]["model_a_gauss"]["median_min_dist_km"]
        ),
        "G4_scrambled_null_eff_le_2x": reg4["models"]["model_b_student_t"]["median_efficiency_gain_vs_uniform"] <= 2.0,
        "G5_peak_rss_lt_400_mib": current_max_rss_mib() < 400.0,
    }

    report = {
        "seed": seed,
        "total_trials": 4 * n_per_regime,
        "corridor_cells": int(len(grid.lat)),
        "corridor_total_area_km2": round(float(np.sum(grid.area_km2)), 1),
        "peak_rss_mib": round(current_max_rss_mib(), 2),
        "elapsed_sec": round(time.time() - t0, 2),
        "regimes": {
            "R1_S34_35_holes": reg1,
            "R2_steep_escarpments": reg2,
            "R3_corrupted_observable": reg3,
            "R4_scrambled_null": reg4,
        },
        "gates": gates,
        "all_gates_passed": all(gates.values()),
    }
    out_json.parent.mkdir(parents=True, exist_ok=True)
    with open(out_json, "w") as f:
        json.dump(report, f, indent=2)
    return report


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[2]
    rep = run_pre_unblinding_controls(root / "data" / "raw", root / "results" / "pre_unblinding_controls.json")
    print(json.dumps(rep, indent=2))
