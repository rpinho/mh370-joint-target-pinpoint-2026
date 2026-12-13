"""Spherical/WGS84 7th-arc geometry, KML parsing, and vectorized rasterization."""
from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.spatial import cKDTree

EARTH_RADIUS_KM = 6371.0088
NM_TO_KM = 1.852
# Inmarsat-3F1 sub-satellite point at 00:19:29 UTC (Ashton et al. 2015)
SAT_LAT_DEG = 1.648
SAT_LON_DEG = 64.467
KML_NS = {"k": "http://www.opengis.net/kml/2.2"}


def latlon_to_ecef_km(lat_deg: np.ndarray, lon_deg: np.ndarray) -> np.ndarray:
    """Convert spherical (lat, lon) in degrees to 3D ECEF coordinates in km."""
    lat = np.deg2rad(lat_deg)
    lon = np.deg2rad(lon_deg)
    cl = np.cos(lat)
    x = EARTH_RADIUS_KM * cl * np.cos(lon)
    y = EARTH_RADIUS_KM * cl * np.sin(lon)
    z = EARTH_RADIUS_KM * np.sin(lat)
    return np.stack([x, y, z], axis=-1)


def haversine_km(lat1: np.ndarray, lon1: np.ndarray, lat2: np.ndarray, lon2: np.ndarray) -> np.ndarray:
    """Great-circle distance in km."""
    p1 = np.deg2rad(lat1)
    p2 = np.deg2rad(lat2)
    dp = p2 - p1
    dl = np.deg2rad(lon2 - lon1)
    a = np.sin(dp / 2.0) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2.0) ** 2
    return 2.0 * EARTH_RADIUS_KM * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))


def parse_kml_coords(text: str) -> np.ndarray:
    """Parse KML coordinate string into shape (N, 2) array of (lon, lat)."""
    pts = []
    for tok in text.strip().split():
        parts = tok.split(",")
        if len(parts) >= 2:
            pts.append((float(parts[0]), float(parts[1])))
    return np.asarray(pts, dtype=np.float64)


class SeventhArc:
    """Exact 7th-arc representation anchored on KML 'Arc 7 at 20000ft' + Inmarsat-3F1 range."""

    def __init__(self, doc_kml_path: Path):
        tree = ET.parse(doc_kml_path)
        root = tree.getroot()
        arc_pts = None
        for pm in root.findall(".//k:Placemark", KML_NS):
            nm = pm.findtext("k:name", "", KML_NS)
            if nm == "Arc 7 at 20000ft":
                ls = pm.find(".//k:LineString/k:coordinates", KML_NS)
                if ls is not None and ls.text:
                    arc_pts = parse_kml_coords(ls.text)
                    break
        if arc_pts is None or len(arc_pts) < 10:
            raise ValueError(f"Could not find 'Arc 7 at 20000ft' in {doc_kml_path}")

        # Filter Southern Indian Ocean segment (-43 to -15 deg) sorted ascending by lat
        mask = (arc_pts[:, 1] >= -43.0) & (arc_pts[:, 1] <= -15.0) & (arc_pts[:, 0] > 70.0)
        seg = arc_pts[mask]
        order = np.argsort(seg[:, 1])
        self.arc_lon = seg[order, 0]
        self.arc_lat = seg[order, 1]

        # Densify Arc 7 polyline to ~0.0028 deg spacing for < 0.25 km exact perpendicular distance
        dense_lat = np.linspace(self.arc_lat[0], self.arc_lat[-1], 10000)
        dense_lon = np.interp(dense_lat, self.arc_lat, self.arc_lon)
        self._dense_lat = dense_lat
        self._dense_lon = dense_lon
        self._dense_sat_km = haversine_km(SAT_LAT_DEG, SAT_LON_DEG, dense_lat, dense_lon)
        self._arc_tree = cKDTree(latlon_to_ecef_km(dense_lat, dense_lon))

        # Record WGS84 vs spherical great-circle deviation across 32S-39S for diagnostics
        m_band = (self.arc_lat >= -39.0) & (self.arc_lat <= -32.0)
        d_sat = haversine_km(SAT_LAT_DEG, SAT_LON_DEG, self.arc_lat[m_band], self.arc_lon[m_band])
        self.sat_arc_dist_km = float(np.median(d_sat))
        self.max_spherical_vs_wgs84_km = float(np.max(np.abs(d_sat - self.sat_arc_dist_km)))
        # Exact residual of our dense polyline tree on original KML vertices
        v_xyz = latlon_to_ecef_km(self.arc_lat[m_band], self.arc_lon[m_band])
        v_d, _ = self._arc_tree.query(v_xyz, k=1)
        self.max_polyline_err_km = float(np.max(v_d))

    def lon_at_lat(self, lat_deg: np.ndarray) -> np.ndarray:
        """Interpolate exact 7th-arc longitude at given latitude(s)."""
        return np.interp(lat_deg, self.arc_lat, self.arc_lon)

    def signed_cross_arc_nm(self, lat_deg: np.ndarray, lon_deg: np.ndarray) -> np.ndarray:
        """Exact signed perpendicular distance in NM from WGS84 7th arc (+ = outside/SE)."""
        orig_shape = np.shape(lat_deg)
        lat_f = np.asarray(lat_deg, dtype=np.float64).ravel()
        lon_f = np.asarray(lon_deg, dtype=np.float64).ravel()
        xyz = latlon_to_ecef_km(lat_f, lon_f)
        chord_km, idx = self._arc_tree.query(xyz, k=1)
        # Convert chord distance to exact great-circle distance
        gc_km = 2.0 * EARTH_RADIUS_KM * np.arcsin(np.clip(chord_km / (2.0 * EARTH_RADIUS_KM), 0.0, 1.0))
        d_sat = haversine_km(SAT_LAT_DEG, SAT_LON_DEG, lat_f, lon_f)
        sign = np.where(d_sat >= self._dense_sat_km[idx], 1.0, -1.0)
        return (sign * gc_km / NM_TO_KM).reshape(orig_shape)


def load_oi2018_polygon(doc_kml_path: Path) -> np.ndarray:
    """Return closed (N, 2) array of (lon, lat) vertices for 'Ocean Infinity 2018 search'."""
    tree = ET.parse(doc_kml_path)
    root = tree.getroot()
    for pm in root.findall(".//k:Placemark", KML_NS):
        nm = pm.findtext("k:name", "", KML_NS)
        if nm == "Ocean Infinity 2018 search":
            ls = pm.find(".//k:LineString/k:coordinates", KML_NS)
            if ls is not None and ls.text:
                pts = parse_kml_coords(ls.text)
                if not np.allclose(pts[0], pts[-1]):
                    pts = np.vstack([pts, pts[0:1]])
                return pts
    raise ValueError(f"'Ocean Infinity 2018 search' not found in {doc_kml_path}")


def points_in_polygon(lon: np.ndarray, lat: np.ndarray, poly: np.ndarray) -> np.ndarray:
    """Vectorized ray-casting point-in-polygon for arbitrary-shaped (lon, lat) arrays."""
    orig_shape = lon.shape
    x = lon.ravel()
    y = lat.ravel()
    inside = np.zeros(x.shape, dtype=bool)
    # Bounding box pre-filter
    xmin, ymin = poly[:, 0].min(), poly[:, 1].min()
    xmax, ymax = poly[:, 0].max(), poly[:, 1].max()
    in_bb = (x >= xmin) & (x <= xmax) & (y >= ymin) & (y <= ymax)
    if not np.any(in_bb):
        return inside.reshape(orig_shape)

    xb = x[in_bb]
    yb = y[in_bb]
    ins = np.zeros(xb.shape, dtype=bool)
    px = poly[:, 0]
    py = poly[:, 1]
    n = len(poly) - 1
    for i in range(n):
        x1, y1 = px[i], py[i]
        x2, y2 = px[i + 1], py[i + 1]
        cond = (y1 > yb) != (y2 > yb)
        if np.any(cond):
            x_int = x1 + (yb[cond] - y1) * (x2 - x1) / (y2 - y1 + 1e-30)
            ins[cond] ^= xb[cond] < x_int
    inside[in_bb] = ins
    return inside.reshape(orig_shape)


_SPEED_RE = re.compile(r"([0-9]+(?:\.[0-9]+)?)\s*kts", re.IGNORECASE)


def load_armada_on_station_fixes(
    armada_dir: Path,
    max_speed_kts: float = 5.0,
) -> Tuple[np.ndarray, Dict[str, int]]:
    """Parse Armada 2025-26 Phases 1-4 KMLs and return on-station (lat, lon) fixes."""
    phase_files = {
        "Phase_1_Armada_78_06": armada_dir / "ARMADA 78 06 - Phase 1 - MH370-CAPTION.net.kml",
        "Phase_2_Armada_78_06": armada_dir / "ARMADA 78 06 - Phase 2 - MH370-CAPTION.net.kml",
        "Phase_3_Armada_86_05": armada_dir / "ARMADA 86 05 - Phase 3 - MH370-CAPTION.net.kml",
        "Phase_4_Armada_86_05": armada_dir / "tracking_MH370-CAPTION.net.kml",
    }
    all_pts: List[Tuple[float, float]] = []
    counts: Dict[str, int] = {}
    for label, path in phase_files.items():
        if not path.exists():
            raise FileNotFoundError(f"Missing Armada KML: {path}")
        tree = ET.parse(path)
        root = tree.getroot()
        n_on = 0
        for pm in root.findall(".//k:Placemark", KML_NS):
            pt = pm.find(".//k:Point/k:coordinates", KML_NS)
            if pt is None or not pt.text:
                continue
            nm = pm.findtext("k:name", "", KML_NS)
            m = _SPEED_RE.search(nm)
            if m is None:
                continue
            spd = float(m.group(1))
            coords = parse_kml_coords(pt.text)
            if len(coords) == 0:
                continue
            lon_v, lat_v = float(coords[0, 0]), float(coords[0, 1])
            # Restrict to SIO search domain (exclude Fremantle/Perth port calls > 105E)
            if spd < max_speed_kts and -41.0 <= lat_v <= -25.0 and 82.0 <= lon_v <= 104.0:
                all_pts.append((lat_v, lon_v))
                n_on += 1
        counts[label] = n_on
    return np.asarray(all_pts, dtype=np.float64), counts


def build_armada_kdtree(fixes_latlon: np.ndarray) -> cKDTree:
    """Build 3D ECEF cKDTree for fast exact radius clearance queries."""
    xyz = latlon_to_ecef_km(fixes_latlon[:, 0], fixes_latlon[:, 1])
    return cKDTree(xyz)


def query_armada_cleared(
    lat_grid: np.ndarray,
    lon_grid: np.ndarray,
    tree: cKDTree,
    radius_km: float = 5.5,
) -> np.ndarray:
    """Return boolean mask of pixels within `radius_km` of any Armada on-station fix."""
    # Exact chord distance for great-circle radius
    chord_km = 2.0 * EARTH_RADIUS_KM * np.sin(radius_km / (2.0 * EARTH_RADIUS_KM))
    xyz = latlon_to_ecef_km(lat_grid.ravel(), lon_grid.ravel())
    dists, _ = tree.query(xyz, k=1, distance_upper_bound=chord_km)
    return np.isfinite(dists).reshape(lat_grid.shape)
