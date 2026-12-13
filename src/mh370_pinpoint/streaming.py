"""Band-by-band streaming of 4-layer 5 m AusSeabed mosaic + GMRT bathymetry (< 400 MiB RSS)."""
from __future__ import annotations

import gc
import resource
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import rasterio

from .geometry import (
    EARTH_RADIUS_KM,
    SeventhArc,
    build_armada_kdtree,
    load_armada_on_station_fixes,
    load_oi2018_polygon,
    points_in_polygon,
    query_armada_cleared,
)
from .observables import compute_pixel_survival

BANDS: List[Tuple[str, float, float]] = [
    ("S32_33", -33.0, -32.0),
    ("S33_34", -34.0, -33.0),
    ("S34_35", -35.0, -34.0),
    ("S35_36", -36.0, -35.0),
    ("S36_37", -37.0, -36.0),
    ("S37_38", -38.0, -37.0),
    ("S38_39", -39.0, -38.0),
]

CELL_DLAT = 0.045  # ~5.0 km
CELL_DLON = 0.055  # ~5.0 km at 35S
CORRIDOR_HALF_NM = 40.0


def current_max_rss_mib() -> float:
    """Return process peak RSS in MiB (macOS ru_maxrss is in bytes; Linux is KiB)."""
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform == "darwin":
        return float(rss) / (1024.0 * 1024.0)
    return float(rss) / 1024.0


@dataclass
class CorridorGrid:
    """Compact cell-level seabed table aggregated from pixel-level band streaming."""
    lat: np.ndarray
    lon: np.ndarray
    d_cross_nm: np.ndarray
    area_km2: np.ndarray
    n_pixels: np.ndarray
    mean_depth_m: np.ndarray
    max_slope_deg: np.ndarray
    mean_slope_deg: np.ndarray
    frac_steep_ge15: np.ndarray
    mosaic_imaged_pct: np.ndarray
    oi2018_covered_pct: np.ndarray
    oi2526_cleared_pct: np.ndarray
    surv_ind: np.ndarray
    surv_corr: np.ndarray
    surv_steep10: np.ndarray
    surv_flat: np.ndarray
    surv_r3: np.ndarray
    surv_r8: np.ndarray
    band_idx: np.ndarray
    band_stats: Dict[str, Dict[str, float]]
    armada_fix_counts: Dict[str, int]
    peak_rss_mib: float


def stream_corridor_grid(data_raw_dir: Path) -> CorridorGrid:
    """Stream all 7 latitude bands one by one and build the ~25 km^2 corridor grid."""
    sonar_dir = data_raw_dir / "sonar"
    armada_dir = data_raw_dir / "armada"
    doc_kml = armada_dir / "doc.kml"

    arc = SeventhArc(doc_kml)
    oi18_poly = load_oi2018_polygon(doc_kml)
    armada_fixes, fix_counts = load_armada_on_station_fixes(armada_dir, max_speed_kts=5.0)
    armada_tree = build_armada_kdtree(armada_fixes)

    # Accumulate per-band cell tables (small: ~700 cells per band => ~5000 cells total)
    chunks: Dict[str, List[np.ndarray]] = {
        k: []
        for k in [
            "lat",
            "lon",
            "d_cross_nm",
            "area_km2",
            "n_pixels",
            "mean_depth_m",
            "max_slope_deg",
            "mean_slope_deg",
            "frac_steep_ge15",
            "mosaic_imaged_pct",
            "oi2018_covered_pct",
            "oi2526_cleared_pct",
            "surv_ind",
            "surv_corr",
            "surv_steep10",
            "surv_flat",
            "surv_r3",
            "surv_r8",
            "band_idx",
        ]
    }
    band_stats: Dict[str, Dict[str, float]] = {}

    m_per_deg_lat = (np.pi / 180.0) * EARTH_RADIUS_KM * 1000.0

    for b_idx, (band_name, lat_lo, lat_hi) in enumerate(BANDS):
        bathy_path = sonar_dir / f"bathy_{band_name}.tif"
        mosaic_path = sonar_dir / f"mosaic5m_z10_{band_name}.tif"

        with rasterio.Env(GDAL_CACHEMAX=16):
            with rasterio.open(bathy_path) as db, rasterio.open(mosaic_path) as dm:
                bathy = db.read(1).astype(np.float32)
                mosaic = dm.read(1).astype(np.uint8)
                h, w = bathy.shape
                t = db.transform
                lons_1d = (t.c + (np.arange(w, dtype=np.float64) + 0.5) * t.a).astype(np.float32)
                lats_1d = (t.f + (np.arange(h, dtype=np.float64) + 0.5) * t.e).astype(np.float32)
                dlat_deg = abs(float(t.e))
                dlon_deg = abs(float(t.a))

        # Compute exact spherical metric bathymetric slope (degrees) in float32
        bathy_clean = np.where(np.isfinite(bathy), bathy, np.nan).astype(np.float32)
        dy_m = np.float32(dlat_deg * m_per_deg_lat)
        dx_m_row = (dlon_deg * m_per_deg_lat * np.cos(np.deg2rad(lats_1d))).astype(np.float32)[:, None]
        dz_dy = np.gradient(bathy_clean, dy_m, axis=0)
        dz_dx = np.gradient(bathy_clean, axis=1) / np.maximum(dx_m_row, np.float32(1.0))
        slope_deg = np.rad2deg(np.arctan(np.hypot(dz_dx, dz_dy))).astype(np.float32)
        slope_deg = np.where(np.isfinite(slope_deg), slope_deg, np.float32(0.0))
        del dz_dy, dz_dx

        # Stream in 128-row horizontal strips to keep peak RSS well under 400 MiB
        lat_p_list, lon_p_list, dc_p_list, dep_p_list, slp_p_list, mos_p_list = [], [], [], [], [], []
        strip_rows = 128
        for r0 in range(0, h, strip_rows):
            r1 = min(h, r0 + strip_rows)
            l_strip = lats_1d[r0:r1]
            if b_idx == 0:
                row_ok = (l_strip >= lat_lo) & (l_strip <= lat_hi)
            else:
                row_ok = (l_strip >= lat_lo) & (l_strip < lat_hi)
            if not np.any(row_ok):
                continue
            lon_2d, lat_2d = np.meshgrid(lons_1d, l_strip)
            dc_strip = arc.signed_cross_arc_nm(lat_2d, lon_2d).astype(np.float32)
            b_strip = bathy_clean[r0:r1]
            m_ok = row_ok[:, None] & (np.abs(dc_strip) <= CORRIDOR_HALF_NM) & np.isfinite(b_strip)
            if not np.any(m_ok):
                continue
            lat_p_list.append(lat_2d[m_ok].astype(np.float32))
            lon_p_list.append(lon_2d[m_ok].astype(np.float32))
            dc_p_list.append(dc_strip[m_ok].astype(np.float32))
            dep_p_list.append(b_strip[m_ok].astype(np.float32))
            slp_p_list.append(slope_deg[r0:r1][m_ok].astype(np.float32))
            mos_p_list.append((mosaic[r0:r1][m_ok] > 0).astype(np.uint8))

        del bathy, mosaic, bathy_clean, slope_deg
        lat_p = np.concatenate(lat_p_list)
        lon_p = np.concatenate(lon_p_list)
        dc_p = np.concatenate(dc_p_list)
        dep_p = np.concatenate(dep_p_list)
        slp_p = np.concatenate(slp_p_list)
        mos_p = np.concatenate(mos_p_list)
        del lat_p_list, lon_p_list, dc_p_list, dep_p_list, slp_p_list, mos_p_list

        # Pixel area in km^2 (float32)
        px_area_km2 = (
            (dlat_deg * (np.pi / 180.0) * EARTH_RADIUS_KM)
            * (dlon_deg * (np.pi / 180.0) * EARTH_RADIUS_KM * np.cos(np.deg2rad(lat_p)))
        ).astype(np.float32)

        # Rasterize OI 2018 & OI 2025-26 on corridor pixels in 65k chunks
        n_p = len(lat_p)
        oi18_p = np.zeros(n_p, dtype=np.uint8)
        oi25_p = np.zeros(n_p, dtype=np.uint8)
        oi25_r3 = np.zeros(n_p, dtype=np.uint8)
        oi25_r8 = np.zeros(n_p, dtype=np.uint8)
        chunk_n = 65536
        for c0 in range(0, n_p, chunk_n):
            c1 = min(n_p, c0 + chunk_n)
            oi18_p[c0:c1] = points_in_polygon(lon_p[c0:c1], lat_p[c0:c1], oi18_poly).astype(np.uint8)
            oi25_p[c0:c1] = query_armada_cleared(lat_p[c0:c1], lon_p[c0:c1], armada_tree, radius_km=5.5).astype(np.uint8)
            oi25_r3[c0:c1] = query_armada_cleared(lat_p[c0:c1], lon_p[c0:c1], armada_tree, radius_km=3.0).astype(np.uint8)
            oi25_r8[c0:c1] = query_armada_cleared(lat_p[c0:c1], lon_p[c0:c1], armada_tree, radius_km=8.0).astype(np.uint8)

        # Pixel-level survival probabilities
        s_ind = compute_pixel_survival(slp_p, mos_p, oi18_p, oi25_p).astype(np.float32)
        s_corr = compute_pixel_survival(slp_p, mos_p, oi18_p, oi25_p, correlated=True).astype(np.float32)
        s_steep10 = compute_pixel_survival(slp_p, mos_p, oi18_p, oi25_p, theta0_atsb=10.0, theta0_auv=13.0).astype(np.float32)
        s_flat = compute_pixel_survival(slp_p, mos_p, oi18_p, oi25_p, flat_pod=True).astype(np.float32)
        s_r3 = compute_pixel_survival(slp_p, mos_p, oi18_p, oi25_r3).astype(np.float32)
        s_r8 = compute_pixel_survival(slp_p, mos_p, oi18_p, oi25_r8).astype(np.float32)

        # Band summary diagnostics
        tot_area = float(px_area_km2.sum())
        band_stats[band_name] = {
            "corridor_area_km2": round(tot_area, 1),
            "mosaic_imaged_km2": round(float(px_area_km2[mos_p > 0].sum()), 1),
            "mosaic_unimaged_km2": round(float(px_area_km2[mos_p == 0].sum()), 1),
            "oi2018_km2": round(float(px_area_km2[oi18_p > 0].sum()), 1),
            "oi2526_km2": round(float(px_area_km2[oi25_p > 0].sum()), 1),
            "steep_ge15_km2": round(float(px_area_km2[slp_p >= 15.0].sum()), 1),
            "mean_survival_ind": round(float(np.average(s_ind, weights=px_area_km2)), 4),
        }

        # Aggregate corridor pixels into ~25 km^2 grid cells
        iy = np.floor((lat_p - (-39.0)) / CELL_DLAT).astype(np.int32)
        ix = np.floor((lon_p - 85.0) / CELL_DLON).astype(np.int32)
        cell_key = iy * 10000 + ix
        uniq_keys, inv = np.unique(cell_key, return_inverse=True)
        n_cells = len(uniq_keys)

        cnt = np.bincount(inv, minlength=n_cells).astype(np.float64)
        area_c = np.bincount(inv, weights=px_area_km2, minlength=n_cells)
        # Keep cells with at least 25% of nominal cell area (~6 km^2) to avoid tiny edge slivers
        keep = area_c >= 6.0

        def wavg(arr: np.ndarray) -> np.ndarray:
            return np.bincount(inv, weights=arr * px_area_km2, minlength=n_cells) / np.maximum(area_c, 1e-9)

        max_slp = np.zeros(n_cells, dtype=np.float64)
        np.maximum.at(max_slp, inv, slp_p)

        chunks["lat"].append(wavg(lat_p)[keep])
        chunks["lon"].append(wavg(lon_p)[keep])
        chunks["d_cross_nm"].append(wavg(dc_p)[keep])
        chunks["area_km2"].append(area_c[keep])
        chunks["n_pixels"].append(cnt[keep].astype(np.int32))
        chunks["mean_depth_m"].append(wavg(dep_p)[keep])
        chunks["max_slope_deg"].append(max_slp[keep])
        chunks["mean_slope_deg"].append(wavg(slp_p)[keep])
        chunks["frac_steep_ge15"].append(wavg((slp_p >= 15.0).astype(np.float64))[keep])
        chunks["mosaic_imaged_pct"].append((100.0 * wavg(mos_p.astype(np.float64)))[keep])
        chunks["oi2018_covered_pct"].append((100.0 * wavg(oi18_p.astype(np.float64)))[keep])
        chunks["oi2526_cleared_pct"].append((100.0 * wavg(oi25_p.astype(np.float64)))[keep])
        chunks["surv_ind"].append(wavg(s_ind)[keep])
        chunks["surv_corr"].append(wavg(s_corr)[keep])
        chunks["surv_steep10"].append(wavg(s_steep10)[keep])
        chunks["surv_flat"].append(wavg(s_flat)[keep])
        chunks["surv_r3"].append(wavg(s_r3)[keep])
        chunks["surv_r8"].append(wavg(s_r8)[keep])
        chunks["band_idx"].append(np.full(int(keep.sum()), b_idx, dtype=np.int32))

        # Explicitly free band arrays before next band
        del lat_p, lon_p, dc_p, dep_p, slp_p, mos_p, px_area_km2, oi18_p, oi25_p, oi25_r3, oi25_r8
        del s_ind, s_corr, s_steep10, s_flat, s_r3, s_r8
        gc.collect()

    return CorridorGrid(
        lat=np.concatenate(chunks["lat"]),
        lon=np.concatenate(chunks["lon"]),
        d_cross_nm=np.concatenate(chunks["d_cross_nm"]),
        area_km2=np.concatenate(chunks["area_km2"]),
        n_pixels=np.concatenate(chunks["n_pixels"]),
        mean_depth_m=np.concatenate(chunks["mean_depth_m"]),
        max_slope_deg=np.concatenate(chunks["max_slope_deg"]),
        mean_slope_deg=np.concatenate(chunks["mean_slope_deg"]),
        frac_steep_ge15=np.concatenate(chunks["frac_steep_ge15"]),
        mosaic_imaged_pct=np.concatenate(chunks["mosaic_imaged_pct"]),
        oi2018_covered_pct=np.concatenate(chunks["oi2018_covered_pct"]),
        oi2526_cleared_pct=np.concatenate(chunks["oi2526_cleared_pct"]),
        surv_ind=np.concatenate(chunks["surv_ind"]),
        surv_corr=np.concatenate(chunks["surv_corr"]),
        surv_steep10=np.concatenate(chunks["surv_steep10"]),
        surv_flat=np.concatenate(chunks["surv_flat"]),
        surv_r3=np.concatenate(chunks["surv_r3"]),
        surv_r8=np.concatenate(chunks["surv_r8"]),
        band_idx=np.concatenate(chunks["band_idx"]),
        band_stats=band_stats,
        armada_fix_counts=fix_counts,
        peak_rss_mib=round(current_max_rss_mib(), 2),
    )


def select_top_k_targets(
    lat: np.ndarray,
    lon: np.ndarray,
    posterior: np.ndarray,
    k: int = 10,
    min_sep_km: float = 15.0,
) -> List[int]:
    """Greedy non-maximum suppression selecting k distinct high-posterior target cells."""
    from .geometry import haversine_km

    order = np.argsort(posterior)[::-1]
    chosen: List[int] = []
    for idx in order:
        if len(chosen) >= k:
            break
        if not chosen:
            chosen.append(int(idx))
            continue
        c_lats = lat[chosen]
        c_lons = lon[chosen]
        dists = haversine_km(lat[idx], lon[idx], c_lats, c_lons)
        if np.all(dists >= min_sep_km):
            chosen.append(int(idx))
    return chosen
