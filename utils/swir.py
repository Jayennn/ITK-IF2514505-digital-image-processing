"""Per-date SWIR thermal anomaly detection and crater geometry."""

from __future__ import annotations

import gc
from dataclasses import dataclass
from typing import Iterable

import numpy as np
import pandas as pd
from rasterio.transform import xy
from skimage import measure

from .config import CFG, Scene
from .s2scene import Sentinel2Scene
from .spatial import area_hectares, bearing_from_crater, sector_counts

SWIR_SECTORS = ("N", "NE", "E", "SE", "S", "SW", "W", "NW")
SECTOR_WORDS = (
    "north", "northeast", "east", "southeast",
    "south", "southwest", "west", "northwest",
)

SCL_CHECK_COLUMNS = [
    "scene_date", "scene_folder", "b12_hot_raw_px", "b12_hot_cloud_labeled_px",
    "b12_hot_cloud_labeled_pct", "b12_hot_cloud_valid_px",
    "b12_hot_within_3500m_px", "b12_hot_cloud_labeled_within_3500m_px",
    "b12_hot_cloud_labeled_within_3500m_pct",
    "b12_hot_cloud_valid_within_3500m_px",
    "b12_hot_within_2000m_px", "dist_crater_median_within_3500m_m",
    "dominant_bearing_sector_within_3500m",
    "b12_max_raw_reflectance", "b12_max_cloud_valid_reflectance",
    "scl3_b12_hot_px", "scl8_b12_hot_px", "scl9_b12_hot_px", "scl10_b12_hot_px",
    "scl4_b12_hot_px", "scl5_b12_hot_px",
]

DIRECTION_COLUMNS = [
    "scene_date", "scene_folder", "scene_period", "b12_hot_raw_px",
    "b12_hot_raw_ha", "b12_hot_cloud_valid_px", "b12_hot_cloud_valid_ha",
    "b12_hot_within_3500m_px", "b12_hot_within_3500m_ha",
    "b12_hot_cloud_valid_within_3500m_px", "b12_hot_cloud_valid_within_3500m_ha",
    "b12_hot_within_2000m_px", "dist_crater_nearest_m", "dist_crater_median_m",
    "dist_crater_p95_m", "dist_crater_median_within_3500m_m",
    "dist_crater_p95_within_3500m_m", "bearing_crater_median_within_3500m_deg",
    "dominant_bearing_sector_within_3500m", "dominant_bearing_sector_cloud_valid",
    "cluster_count", "largest_cluster_px", "largest_cluster_ha",
]


@dataclass
class SwirAnalysis:
    """Result bundle for the eight-date SWIR analysis."""

    rows: pd.DataFrame
    clusters: pd.DataFrame
    hot_masks: dict[str, np.ndarray]

    def scl_audit(self) -> pd.DataFrame:
        """Return the explicit SCL-versus-hot-pixel audit table."""
        return self.rows[SCL_CHECK_COLUMNS].copy()

    def direction_table(self) -> pd.DataFrame:
        """Return the distance/direction summary table."""
        return self.rows[DIRECTION_COLUMNS].copy()


def _distance_fields(
    scene: Sentinel2Scene,
    hot: np.ndarray,
    valid: np.ndarray,
    distance: np.ndarray,
) -> tuple[dict, np.ndarray]:
    hot_px = int(hot.sum())
    if hot_px == 0:
        empty = np.zeros(CFG.SWIR_BEARING_SECTORS, dtype=int)
        return (
            dict(
                dist_crater_nearest_m=float("nan"), dist_crater_median_m=float("nan"),
                dist_crater_p95_m=float("nan"),
                dist_crater_median_within_3500m_m=float("nan"),
                dist_crater_p95_within_3500m_m=float("nan"),
                bearing_crater_median_deg=float("nan"),
                bearing_crater_median_within_3500m_deg=float("nan"),
                bearing_crater_median_cloud_valid_deg=float("nan"),
                dominant_bearing_sector="", dominant_bearing_sector_within_3500m="",
                dominant_bearing_sector_cloud_valid="",
            ),
            empty,
        )

    rows, cols = np.nonzero(hot)
    lon, lat = xy(scene.ref_transform, rows, cols)
    distances = distance[rows, cols]
    bearings = bearing_from_crater(lon, lat)
    all_sectors = sector_counts(bearings)

    in_35 = distances <= CFG.CRATER_RADIUS_M
    distances_35 = distances[in_35]
    bearings_35 = bearings[in_35]
    sectors_35 = sector_counts(bearings_35)
    valid_bearings = bearings[valid[rows, cols]]
    sectors_valid = sector_counts(valid_bearings) if valid_bearings.size else np.zeros(8, dtype=int)

    fields = dict(
        dist_crater_nearest_m=float(distances.min()),
        dist_crater_median_m=float(np.median(distances)),
        dist_crater_p95_m=float(np.percentile(distances, 95)),
        dist_crater_median_within_3500m_m=float(np.median(distances_35)) if distances_35.size else float("nan"),
        dist_crater_p95_within_3500m_m=float(np.percentile(distances_35, 95)) if distances_35.size else float("nan"),
        bearing_crater_median_deg=float(np.median(bearings)),
        bearing_crater_median_within_3500m_deg=float(np.median(bearings_35)) if bearings_35.size else float("nan"),
        bearing_crater_median_cloud_valid_deg=float(np.median(valid_bearings)) if valid_bearings.size else float("nan"),
        dominant_bearing_sector=SWIR_SECTORS[int(np.argmax(all_sectors))],
        dominant_bearing_sector_within_3500m=SWIR_SECTORS[int(np.argmax(sectors_35))] if distances_35.size else "",
        dominant_bearing_sector_cloud_valid=SWIR_SECTORS[int(np.argmax(sectors_valid))] if valid_bearings.size else "",
    )
    return fields, all_sectors


def _cluster_fields(
    scene: Sentinel2Scene,
    meta: Scene,
    cloud: np.ndarray,
    valid: np.ndarray,
    hot_35km: np.ndarray,
    distance: np.ndarray,
    row_area_m2: np.ndarray,
) -> tuple[list[dict], dict]:
    labels = measure.label(hot_35km, connectivity=2)
    clusters = [p for p in measure.regionprops(labels) if p.area >= CFG.SWIR_MIN_CLUSTER_PX]
    clusters.sort(key=lambda p: p.area, reverse=True)
    largest = clusters[0] if clusters else None

    rows: list[dict] = []
    for prop in clusters[:20]:
        row, col = prop.centroid
        lon, lat = xy(scene.ref_transform, row, col)
        rows.append(
            dict(
                scene_date=meta.date,
                scene_folder=meta.folder,
                cluster_scope="dalam_3_5km",
                cluster_id=int(prop.label),
                cluster_area_px=int(prop.area),
                cluster_area_ha=area_hectares(labels == prop.label, row_area_m2),
                centroid_longitude_deg=float(lon),
                centroid_latitude_deg=float(lat),
                dist_crater_centroid_m=float(distance[int(round(row)), int(round(col))]),
                bearing_crater_deg=float(bearing_from_crater(lon, lat)),
                dist_crater_nearest_m=float(distance[labels == prop.label].min()),
                cloud_labeled_pct=float(100.0 * cloud[labels == prop.label].mean()),
                cloud_valid_pct=float(100.0 * valid[labels == prop.label].mean()),
            )
        )
    summary = dict(
        cluster_count=int(len(clusters)),
        largest_cluster_px=int(largest.area) if largest else 0,
        largest_cluster_ha=area_hectares(labels == largest.label, row_area_m2) if largest else 0.0,
    )
    return rows, summary


def _scl_fields(scl: np.ndarray, hot: np.ndarray, hot_px: int) -> dict:
    counts = (
        np.bincount(scl[hot].astype(np.int32), minlength=12)
        if hot_px
        else np.zeros(12, dtype=int)
    )
    return dict(
        scl3_b12_hot_px=int(counts[3]),
        scl4_b12_hot_px=int(counts[4]),
        scl5_b12_hot_px=int(counts[5]),
        scl8_b12_hot_px=int(counts[8]),
        scl9_b12_hot_px=int(counts[9]),
        scl10_b12_hot_px=int(counts[10]),
        scl_other_b12_hot_px=int(hot_px - counts[[2, 3, 4, 5, 6, 7, 8, 9, 10, 11]].sum()),
    )


def _sector_fields(sector_counts_all: np.ndarray, sector_counts_35: np.ndarray) -> dict:
    fields = {
        f"b12_hot_bearing_{word}_aoi_px": int(sector_counts_all[i])
        for i, word in enumerate(SECTOR_WORDS)
    }
    fields.update({
        f"b12_hot_bearing_{word}_within_3500m_px": int(sector_counts_35[i])
        for i, word in enumerate(SECTOR_WORDS)
    })
    return fields


def analyze_scene(
    meta: Scene,
    distance: np.ndarray,
    row_area_m2: np.ndarray,
) -> tuple[dict, list[dict], np.ndarray]:
    """Analyze one Sentinel-2 date for B12 thermal anomalies."""
    scene = Sentinel2Scene(meta)
    scl = scene.decode_scl_aligned()
    b11 = scene.load_band("B11")
    b12 = scene.load_band("B12")
    cloud = np.isin(scl, CFG.SCL_CLOUD)
    valid = scene.cloud_mask
    finite = np.isfinite(b11) & np.isfinite(b12)

    hot = (b12 > CFG.SWIR_B12_HOT) & finite
    hot_mask = hot.copy()
    inverted = (b12 > b11) & (b12 > 0) & finite
    hot_cloud = hot & cloud
    hot_valid = hot & valid
    hot_px = int(hot.sum())

    inside_2km = distance <= CFG.CRATER_RADIUS_TEST_M
    inside_35km = distance <= CFG.CRATER_RADIUS_M
    hot_35km = hot & inside_35km
    hot_cloud_35km = hot_35km & cloud
    hot_valid_35km = hot_35km & valid

    distance_fields, sector_all = _distance_fields(scene, hot, valid, distance)
    cluster_rows, cluster_summary = _cluster_fields(
        scene, meta, cloud, valid, hot_35km, distance, row_area_m2
    )
    scl_fields = _scl_fields(scl, hot, hot_px)
    if hot_px:
        rows, cols = np.nonzero(hot)
        lon, lat = xy(scene.ref_transform, rows, cols)
        bearings = bearing_from_crater(lon, lat)
        sector_35 = sector_counts(bearings[distance[hot] <= CFG.CRATER_RADIUS_M])
    else:
        sector_35 = np.zeros(CFG.SWIR_BEARING_SECTORS, dtype=int)
    sector_fields = _sector_fields(sector_all, sector_35)

    row = dict(
        scene_date=meta.date,
        scene_folder=meta.folder,
        scene_period=meta.group,
        scene_role=meta.role,
        b12_hot_raw_px=hot_px,
        b12_hot_raw_ha=area_hectares(hot, row_area_m2),
        b12_hot_cloud_labeled_px=int(hot_cloud.sum()),
        b12_hot_cloud_labeled_pct=(100.0 * hot_cloud.sum() / hot_px if hot_px else 0.0),
        b12_hot_cloud_valid_px=int(hot_valid.sum()),
        b12_hot_cloud_valid_ha=area_hectares(hot_valid, row_area_m2),
        b12_gt_b11_raw_px=int(inverted.sum()),
        b12_gt_b11_raw_ha=area_hectares(inverted, row_area_m2),
        b12_hot_within_2000m_px=int((hot & inside_2km).sum()),
        b12_hot_within_3500m_px=int(hot_35km.sum()),
        b12_hot_within_3500m_ha=area_hectares(hot_35km, row_area_m2),
        b12_hot_cloud_labeled_within_3500m_px=int(hot_cloud_35km.sum()),
        b12_hot_cloud_labeled_within_3500m_pct=(100.0 * hot_cloud_35km.sum() / hot_35km.sum() if hot_35km.sum() else 0.0),
        b12_hot_cloud_valid_within_3500m_px=int(hot_valid_35km.sum()),
        b12_hot_cloud_valid_within_3500m_ha=area_hectares(hot_valid_35km, row_area_m2),
        b12_max_raw_reflectance=float(np.nanmax(b12)),
        b12_max_cloud_valid_reflectance=float(np.nanmax(b12[valid])) if valid.any() else float("nan"),
        **distance_fields,
        **cluster_summary,
        **scl_fields,
        **sector_fields,
    )

    del scl, b11, b12, cloud, valid, finite, hot, inverted, hot_cloud, hot_valid
    del hot_35km, hot_cloud_35km, hot_valid_35km, inside_2km, inside_35km
    del distance_fields, cluster_summary, scl_fields, sector_fields
    gc.collect()
    return row, cluster_rows, hot_mask


def analyze_swir(
    scenes: Iterable[Scene] = CFG.SCENES,
    distance: np.ndarray | None = None,
    row_area_m2: np.ndarray | None = None,
) -> SwirAnalysis:
    """Run the SWIR anomaly pipeline for every available date."""
    if distance is None:
        from .spatial import crater_distance_grid
        from .s2scene import Sentinel2Scene as _Scene

        distance = crater_distance_grid(_Scene(CFG.SCENES[0]).grid)
    if row_area_m2 is None:
        from .spatial import geodesic_row_area
        from .s2scene import Sentinel2Scene as _Scene

        row_area_m2 = geodesic_row_area(_Scene(CFG.SCENES[0]).grid)

    rows: list[dict] = []
    clusters: list[dict] = []
    hot_masks: dict[str, np.ndarray] = {}
    for meta in scenes:
        row, cluster_rows, hot = analyze_scene(meta, distance, row_area_m2)
        rows.append(row)
        clusters.extend(cluster_rows)
        hot_masks[meta.date] = hot
    return SwirAnalysis(pd.DataFrame(rows), pd.DataFrame(clusters), hot_masks)


def save_swir_tables(analysis: SwirAnalysis) -> None:
    """Write the Stage 4 SWIR tables with raw and cloud-valid metrics."""
    analysis.rows.to_csv(CFG.TABLES_DIR / "04_swir_anomalies_per_date.csv", index=False)
    analysis.scl_audit().to_csv(CFG.TABLES_DIR / "04_swir_scl_misclassification.csv", index=False)
    analysis.clusters.to_csv(CFG.TABLES_DIR / "04_swir_cluster_distance_bearing.csv", index=False)
