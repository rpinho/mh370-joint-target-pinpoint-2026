"""Permanent pytest regression suite for MH370 Joint Target Pinpointing Map."""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pytest

from mh370_pinpoint.geometry import (
    SeventhArc,
    build_armada_kdtree,
    haversine_km,
    load_armada_on_station_fixes,
    load_oi2018_polygon,
    points_in_polygon,
    query_armada_cleared,
)
from mh370_pinpoint.observables import (
    compute_pixel_survival,
    compute_prior_loglik,
    load_verified_observables,
)
from mh370_pinpoint.streaming import current_max_rss_mib, select_top_k_targets, stream_corridor_grid

ROOT = Path(__file__).resolve().parents[1]
DATA_RAW = ROOT / "data" / "raw"


def test_seventh_arc_accuracy_and_sign():
    arc = SeventhArc(DATA_RAW / "armada" / "doc.kml")
    # Regression test: WGS84 oblateness causes ~10.9 km deviation from a spherical range circle,
    # so exact polyline perpendicular distance must be < 0.5 km across 32S-39S!
    assert arc.max_polyline_err_km < 0.5
    lat = np.array([-34.5, -34.5, -34.5])
    lon_arc = arc.lon_at_lat(lat)
    # Moving east/southeast (+lon) increases distance from Inmarsat-3F1 (64.47E) -> positive d_cross
    dc = arc.signed_cross_arc_nm(lat, np.array([lon_arc[0] - 0.5, lon_arc[0], lon_arc[0] + 0.5]))
    # At 34.5S, 0.5 deg lon = 24.7 NM EW; projected perpendicular to NE-SW arc (~46 deg) => ~17.1 NM
    assert -20.0 < dc[0] < -15.0
    assert abs(dc[1]) < 0.5
    assert 15.0 < dc[2] < 20.0


def test_kml_parsers_and_port_exclusion():
    poly = load_oi2018_polygon(DATA_RAW / "armada" / "doc.kml")
    assert poly.shape[0] > 50
    assert np.allclose(poly[0], poly[-1])
    # Point inside OI 2018 (~31S, 97.5E) vs far outside (38.5S, 87E)
    res = points_in_polygon(np.array([97.5, 87.0]), np.array([-31.0, -38.5]), poly)
    assert bool(res[0]) is True
    assert bool(res[1]) is False

    fixes, counts = load_armada_on_station_fixes(DATA_RAW / "armada", max_speed_kts=5.0)
    assert len(fixes) > 500
    assert all(v > 0 for v in counts.values())
    # No Perth/Fremantle port fixes (> 104E)
    assert float(np.max(fixes[:, 1])) <= 104.0

    tree = build_armada_kdtree(fixes)
    # Querying exact fix locations must return cleared=True
    cleared = query_armada_cleared(fixes[:5, 0], fixes[:5, 1], tree, radius_km=5.5)
    assert np.all(cleared)


def test_student_t_outlier_robustness_vs_gaussian():
    params = load_verified_observables(DATA_RAW / "observables")
    # At -34.5S (within corridor), Student-t vs Gaussian both finite; at extreme outlier (-25S),
    # Student-t drops off much more gently than Gaussian
    lats = np.array([-34.5, -25.0])
    dc = np.array([7.0, 7.0])
    ll_g = compute_prior_loglik(lats, dc, params, model="A_gaussian")
    ll_t = compute_prior_loglik(lats, dc, params, model="B_student_t")
    assert np.all(np.isfinite(ll_g)) and np.all(np.isfinite(ll_t))
    # Relative log-likelihood penalty at outlier (-25S vs -34.5S) is much milder for Student-t
    assert (ll_t[1] - ll_t[0]) > (ll_g[1] - ll_g[0]) + 10.0


def test_terrain_pod_survival_monotonicity_and_correlation():
    slopes = np.array([0.0, 10.0, 15.0, 20.0, 25.0])
    mos = np.ones_like(slopes)
    zero = np.zeros_like(slopes)
    s_ind = compute_pixel_survival(slopes, mos, zero, zero, correlated=False)
    assert np.all(np.diff(s_ind) > 0.0)
    assert s_ind[0] < 0.15
    assert s_ind[2] > 0.50
    assert s_ind[-1] > 0.90

    # Correlated survival is always >= independent survival when multiple campaigns overlap
    s_multi_ind = compute_pixel_survival(slopes, mos, mos, zero, correlated=False)
    s_multi_corr = compute_pixel_survival(slopes, mos, mos, zero, correlated=True)
    assert np.all(s_multi_corr >= s_multi_ind - 1e-12)


def test_streaming_rss_bound_and_nms_separation():
    if not (DATA_RAW / "sonar" / "bathy_S34_35.tif").exists():
        pytest.skip("Raw sonar GeoTIFFs not staged")
    grid = stream_corridor_grid(DATA_RAW)
    # Hard RAM bound: peak RSS < 400 MiB
    assert grid.peak_rss_mib < 400.0
    assert current_max_rss_mib() < 400.0
    # Corridor covers all 7 bands with > 3000 cells and real S34_35 holes
    assert len(grid.lat) > 3000
    assert grid.band_stats["S34_35"]["mosaic_unimaged_km2"] > 100.0

    # Non-maximum suppression enforces >= 15 km separation
    dummy_post = np.linspace(1.0, 2.0, len(grid.lat))
    top10 = select_top_k_targets(grid.lat, grid.lon, dummy_post, k=10, min_sep_km=15.0)
    assert len(top10) == 10
    for i in range(len(top10)):
        for j in range(i + 1, len(top10)):
            d = float(haversine_km(grid.lat[top10[i]], grid.lon[top10[i]], grid.lat[top10[j]], grid.lon[top10[j]]))
            assert d >= 15.0 - 1e-6
