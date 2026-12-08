"""Geodesic geometry, crater distance, and bearing helpers."""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
from rasterio.transform import Affine, xy

from .config import CFG
from .raster import RasterGrid


def file_md5(path: str | Path) -> str:
    """Return the MD5 digest of a file."""
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def geodesic_row_area(grid: RasterGrid) -> np.ndarray:
    """Return WGS84 geodesic pixel area (m2) for each raster row."""
    t = grid.transform
    rows = np.arange(grid.shape[0], dtype=np.int64)
    cols = np.zeros_like(rows)
    _, lat_top = xy(t, rows, cols)
    _, lat_bottom = xy(t, rows + 1, cols)
    lat_top = np.asarray(lat_top, dtype=np.float64)
    lat_bottom = np.asarray(lat_bottom, dtype=np.float64)

    phi = np.radians(lat_top)
    a = 6378137.0
    e2 = 0.00669437999014
    denom = 1.0 - e2 * np.sin(phi) ** 2
    meridional = a * (1.0 - e2) / denom**1.5
    prime_vertical = a / np.sqrt(denom)
    dphi = np.radians(np.abs(lat_top - lat_bottom))
    dlambda = np.radians(abs(t.a))
    return (meridional * prime_vertical * np.cos(phi) * dphi * dlambda).astype(np.float32)


def area_hectares(mask: np.ndarray, row_area_m2: np.ndarray) -> float:
    """Convert a boolean mask to hectares using per-row pixel areas."""
    return float((mask.sum(axis=1).astype(np.float64) * row_area_m2).sum() / 10000.0)


def crater_mask(
    shape: tuple[int, int],
    transform: Affine,
    lat: float,
    lon: float,
    radius_m: float,
) -> np.ndarray:
    """Return pixels within ``radius_m`` of a crater coordinate."""
    rows, cols = np.indices(shape)
    lon_grid, lat_grid = xy(transform, rows.ravel(), cols.ravel())
    lat_rad = np.radians(np.asarray(lat_grid).reshape(shape))
    lon_rad = np.radians(np.asarray(lon_grid).reshape(shape))

    lat0, lon0 = np.radians(lat), np.radians(lon)
    hav = np.sin((lat_rad - lat0) / 2) ** 2 + np.cos(lat0) * np.cos(lat_rad) * np.sin(
        (lon_rad - lon0) / 2
    ) ** 2
    return 2 * 6_371_000 * np.arcsin(np.sqrt(hav)) <= radius_m


_DISTANCE_CACHE: dict[tuple, np.ndarray] = {}


def crater_distance_grid(grid: RasterGrid) -> np.ndarray:
    """Return float32 haversine distance to the crater for every pixel."""
    key = (grid.shape, tuple(np.round(np.array(tuple(grid.transform)[:6]), 12)))
    if key in _DISTANCE_CACHE:
        return _DISTANCE_CACHE[key]

    rows, cols = np.indices(grid.shape, dtype=np.int32)
    lon, lat = xy(grid.transform, rows.ravel(), cols.ravel())
    lat = np.radians(np.asarray(lat, dtype=np.float32))
    lon = np.radians(np.asarray(lon, dtype=np.float32))
    lat0 = np.float32(np.radians(CFG.CRATER_LAT))
    lon0 = np.float32(np.radians(CFG.CRATER_LON))
    hav = np.sin((lat - lat0) / 2.0) ** 2 + np.cos(lat0) * np.cos(lat) * np.sin(
        (lon - lon0) / 2.0
    ) ** 2
    distance = (2.0 * 6371000.0 * np.arcsin(np.sqrt(hav))).reshape(grid.shape).astype(np.float32)
    _DISTANCE_CACHE[key] = distance
    return distance


def bearing_from_crater(lon: np.ndarray, lat: np.ndarray) -> np.ndarray:
    """Return clockwise bearing (degrees from north) from crater to points."""
    dlon = np.radians(np.asarray(lon, dtype=np.float64) - CFG.CRATER_LON)
    dlat = np.radians(np.asarray(lat, dtype=np.float64) - CFG.CRATER_LAT)
    return (
        (np.degrees(np.arctan2(dlon * np.cos(np.radians(CFG.CRATER_LAT)), dlat)) + 360.0)
        % 360.0
    ).astype(np.float32)


def sector_counts(bearings: np.ndarray) -> np.ndarray:
    """Count bearings in eight 45-degree sectors."""
    sectors = ((bearings + 22.5) // 45.0).astype(np.int32) % CFG.SWIR_BEARING_SECTORS
    return np.bincount(sectors, minlength=CFG.SWIR_BEARING_SECTORS)


def radius_zone_masks(distance: np.ndarray) -> list[tuple[str, np.ndarray]]:
    """Return the four analysis zones in their reporting order."""
    return [
        ("AOI", np.ones(distance.shape, dtype=bool)),
        ("dalam_2km", distance <= CFG.CRATER_RADIUS_TEST_M),
        ("annulus_2_3_5km", (distance > CFG.CRATER_RADIUS_TEST_M) & (distance <= CFG.CRATER_RADIUS_M)),
        ("luar_3_5km", distance > CFG.CRATER_RADIUS_M),
    ]
