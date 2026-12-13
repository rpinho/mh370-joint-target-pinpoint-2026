"""Verified physical observable likelihoods and terrain-degraded POD survival models."""
from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.special import gammaln, logsumexp


@dataclass(frozen=True)
class ObservableParams:
    """Exact pre-registered parameters loaded from verified study JSONs."""
    # 1. BTO+BFO 3-mode autopilot mixture: list of (weight, mean_lat, sigma_lat)
    bto_bfo_modes: Tuple[Tuple[float, float, float], ...]
    # 2. EOF energy cross-arc mixture (NM, positive = outside 7th arc): (weight, mean_nm, sigma_nm)
    eof_modes: Tuple[Tuple[float, float, float], ...]
    # 3. WA beach negative evidence empirical Bayes factors (lats ascending, bfs)
    wa_lats: np.ndarray
    wa_bfs: np.ndarray
    # 4. 3-class windage backtrack
    windage_mean_lat: float
    windage_sd_lat: float
    # 5. Barnacle d18O + Argo/MEOP isoscape shift
    barnacle_mean_lat: float
    barnacle_sd_stat: float
    argo_shift_deg: float
    barnacle_sd_eff: float


def load_verified_observables(obs_dir: Path) -> ObservableParams:
    """Load exact verified parameters directly from the 6 study output JSONs."""
    with open(obs_dir / "bto_bfo_unblind.json") as f:
        bto = json.load(f)["by_mode_solvers"]
    lat_ctt = float(bto["const_true_track"]["tempered_smc"]["arc7_lat_p50"])
    lat_st = float(bto["single_turn"]["tempered_smc"]["arc7_lat_p50"])
    lat_cth = float(bto["const_true_heading"]["tempered_smc"]["arc7_lat_p50"])

    with open(obs_dir / "eof_energy_bounds.json") as f:
        eof = json.load(f)["mc_envelope_model_a_ncep"]
    spiral_med = float(eof["spiral_dive"]["cross_arc"]["p50_nm"])
    rat_med = float(eof["rat_only_glide"]["cross_arc"]["p50_nm"])

    with open(obs_dir / "wa_beach_unblind.json") as f:
        wa = json.load(f)["model_c_bayes"]["primary_on_model_a"]
    wa_lats = np.asarray(wa["lats"], dtype=np.float64)
    wa_bfs = np.asarray(wa["bf_vs_best"], dtype=np.float64)
    order = np.argsort(wa_lats)
    wa_lats = wa_lats[order]
    wa_bfs = wa_bfs[order]

    with open(obs_dir / "windage_backtrack_unblind.json") as f:
        wind = json.load(f)["model_b_preregistered"]
    wind_mu = float(wind["combined_mean_lat"])
    wind_sd = float(wind["combined_sd_lat"])

    with open(obs_dir / "barnacle_sst_unblind.json") as f:
        barn = json.load(f)["targets"]["Extended_ATSB_DeDeckker_24_18_25"]["C"]
    barn_mu = float(barn["mean_lat"])
    barn_sd = float(barn["sd_lat"])

    with open(obs_dir / "argo_seal_sst_unblind.json") as f:
        argo = json.load(f)["model_c_primary_kn1982_io"]
    argo_shift = float(argo["dlat_combined_local"]["est"])
    barn_sd_eff = float(np.hypot(barn_sd, argo_shift))

    return ObservableParams(
        bto_bfo_modes=(
            (0.45, lat_ctt, 0.40),
            (0.40, lat_st, 0.85),
            (0.15, lat_cth, 0.35),
        ),
        eof_modes=(
            (0.75, spiral_med, 5.6),
            (0.25, rat_med, 14.0),
        ),
        wa_lats=wa_lats,
        wa_bfs=wa_bfs,
        windage_mean_lat=wind_mu,
        windage_sd_lat=wind_sd,
        barnacle_mean_lat=barn_mu,
        barnacle_sd_stat=barn_sd,
        argo_shift_deg=argo_shift,
        barnacle_sd_eff=barn_sd_eff,
    )


def _log_gauss(x: np.ndarray, mu: float, sigma: float) -> np.ndarray:
    z = (x - mu) / sigma
    return -0.5 * z * z - np.log(sigma * np.sqrt(2.0 * np.pi))


def _log_student_t(x: np.ndarray, mu: float, sigma: float, df: float = 3.0) -> np.ndarray:
    z = (x - mu) / sigma
    c = gammaln(0.5 * (df + 1.0)) - gammaln(0.5 * df) - 0.5 * np.log(df * np.pi) - np.log(sigma)
    return c - 0.5 * (df + 1.0) * np.log1p((z * z) / df)


def _log_mixture(
    x: np.ndarray,
    modes: Sequence[Tuple[float, float, float]],
    robust: bool = False,
    df: float = 3.0,
) -> np.ndarray:
    terms = []
    for w, mu, sig in modes:
        lp = _log_student_t(x, mu, sig, df=df) if robust else _log_gauss(x, mu, sig)
        terms.append(np.log(w) + lp)
    return logsumexp(np.stack(terms, axis=0), axis=0)


def compute_prior_loglik(
    lat: np.ndarray,
    d_cross_nm: np.ndarray,
    params: ObservableParams,
    model: str = "B_student_t",
    drop_observable: Optional[str] = None,
    barnacle_shift_override: float = 0.0,
    df: float = 3.0,
) -> np.ndarray:
    """Compute fused pre-search log-prior density on (lat, d_cross_nm).

    model: 'A_gaussian' or 'B_student_t'
    drop_observable: None or one of {'bto_bfo', 'eof', 'wa_beach', 'windage', 'barnacle'}
    """
    robust = model == "B_student_t"
    ll = np.zeros_like(lat, dtype=np.float64)

    # 1. Exact 7-arc BTO+BFO kinematic likelihood
    if drop_observable != "bto_bfo":
        ll = ll + _log_mixture(lat, params.bto_bfo_modes, robust=robust, df=df)

    # 2. End-of-flight energy / spiral-dive cross-arc spread
    if drop_observable != "eof":
        ll = ll + _log_mixture(d_cross_nm, params.eof_modes, robust=False)

    # 3. WA beach-search negative evidence
    if drop_observable != "wa_beach":
        bf = np.interp(lat, params.wa_lats, params.wa_bfs)
        if robust:
            bf = np.maximum(bf, 0.05)
        ll = ll + np.log(np.maximum(bf, 1e-6))

    # 4. 3-class windage debris backtrack
    if drop_observable != "windage":
        if robust:
            ll = ll + _log_student_t(lat, params.windage_mean_lat, params.windage_sd_lat, df=df)
        else:
            ll = ll + _log_gauss(lat, params.windage_mean_lat, params.windage_sd_lat)

    # 5. Barnacle d18O + Argo/MEOP isoscape shift
    if drop_observable != "barnacle":
        mu_b = params.barnacle_mean_lat + barnacle_shift_override
        if robust:
            ll = ll + _log_student_t(lat, mu_b, params.barnacle_sd_eff, df=df)
        else:
            ll = ll + _log_gauss(lat, mu_b, params.barnacle_sd_eff)

    return ll


def terrain_pod(
    slope_deg: np.ndarray,
    pod_flat: float,
    theta0_deg: float,
    delta_theta_deg: float,
) -> np.ndarray:
    """Logistic terrain-degraded sonar POD as a function of seabed slope."""
    x = np.clip((slope_deg - theta0_deg) / delta_theta_deg, -40.0, 40.0)
    return pod_flat / (1.0 + np.exp(x))


def compute_pixel_survival(
    slope_deg: np.ndarray,
    mosaic_imaged: np.ndarray,
    oi2018_covered: np.ndarray,
    oi2526_cleared: np.ndarray,
    theta0_atsb: float = 15.0,
    dtheta_atsb: float = 3.5,
    theta0_auv: float = 18.0,
    dtheta_auv: float = 4.0,
    correlated: bool = False,
    flat_pod: bool = False,
) -> np.ndarray:
    """Compute post-search survival probability S(lat, lon) = P(undetected | wreck here)."""
    if flat_pod:
        p_atsb = np.where(mosaic_imaged > 0, 0.90, 0.0)
        p_oi18 = np.where(oi2018_covered > 0, 0.85, 0.0)
        p_oi25 = np.where(oi2526_cleared > 0, 0.90, 0.0)
    else:
        p_atsb = np.where(
            mosaic_imaged > 0,
            terrain_pod(slope_deg, 0.90, theta0_atsb, dtheta_atsb),
            0.0,
        )
        p_oi18 = np.where(
            oi2018_covered > 0,
            terrain_pod(slope_deg, 0.85, theta0_auv, dtheta_auv),
            0.0,
        )
        p_oi25 = np.where(
            oi2526_cleared > 0,
            terrain_pod(slope_deg, 0.90, theta0_auv, dtheta_auv),
            0.0,
        )

    if correlated:
        return 1.0 - np.maximum(np.maximum(p_atsb, p_oi18), p_oi25)
    return (1.0 - p_atsb) * (1.0 - p_oi18) * (1.0 - p_oi25)
