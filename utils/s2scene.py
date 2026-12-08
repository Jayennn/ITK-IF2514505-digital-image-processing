"""Sentinel-2 scene facade and dataset-level table builders."""

from __future__ import annotations

from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
import rasterio

from .composites import CompositeRenderer
from .config import CFG, Scene
from .masking import CloudMasker
from .raster import RasterGrid


def decode_scl(path: str | Path) -> tuple[np.ndarray, object]:
    """Decode an SCL RGB GeoTIFF in its native grid (compatibility helper)."""
    with rasterio.open(path) as src:
        rgb = np.round(src.read() * 255).astype(np.int64)
        transform = src.transform
        shape = (src.height, src.width)

    key = rgb[0] * 65536 + rgb[1] * 256 + rgb[2]
    scl = np.full(shape, 255, dtype=np.uint8)
    for (red, green, blue), code in CFG.SCL_PALETTE.items():
        scl[key == red * 65536 + green * 256 + blue] = code
    return scl, transform


class Sentinel2Scene:
    """Facade composing a reference grid, cloud masker, and composite renderer."""

    def __init__(
        self,
        scene: Scene,
        ref_band: str = "B04",
        mask_dilation: int = 1,
    ) -> None:
        self.scene = scene
        self.files = scene.files
        self.grid = RasterGrid.from_path(self.files[ref_band])
        self.masker = CloudMasker(self.grid, self.files["SCL"], dilation=mask_dilation)
        self.composites = CompositeRenderer()

        self.meta = self.grid.meta
        self.ref_shape = self.grid.shape
        self.ref_transform = self.grid.transform
        self.ref_crs = self.grid.crs

    def _read_aligned(self, path: str | Path) -> np.ndarray:
        return self.grid.read_aligned(path)

    def decode_scl_aligned(self) -> np.ndarray:
        return self.masker.decode_scl()

    def get_cloud_mask(self, dilation: int | None = None) -> np.ndarray:
        return self.masker.cloud_mask(dilation)

    @property
    def cloud_mask(self) -> np.ndarray:
        return self.masker.cloud_mask()

    def apply_cloud_mask(
        self,
        array: np.ndarray,
        mask: np.ndarray | None = None,
        *,
        drop_nonpositive: bool = False,
    ) -> np.ndarray:
        return self.masker.apply(array, mask=mask, drop_nonpositive=drop_nonpositive)

    def load_band(
        self,
        key: str,
        *,
        mask_clouds: bool = False,
        drop_nonpositive: bool = False,
    ) -> np.ndarray:
        band = self.grid.read_aligned(self.files[key])[0]
        if mask_clouds:
            band = self.apply_cloud_mask(band, drop_nonpositive=drop_nonpositive)
        return band

    def stack_bands(
        self,
        band_keys: Iterable[str],
        *,
        mask_clouds: bool = False,
        drop_nonpositive: bool = False,
    ) -> np.ndarray:
        return np.stack(
            [
                self.load_band(
                    key,
                    mask_clouds=mask_clouds,
                    drop_nonpositive=drop_nonpositive,
                )
                for key in band_keys
            ],
            axis=0,
        )

    def clean_stack(
        self,
        band_keys: Iterable[str] | None = None,
        dilation: int | None = None,
        *,
        drop_nonpositive: bool = True,
    ) -> np.ndarray:
        keys = CFG.SPECTRAL_BANDS if band_keys is None else tuple(band_keys)
        valid = self.get_cloud_mask(dilation=dilation)
        raw = self.stack_bands(keys, mask_clouds=False)
        return self.apply_cloud_mask(raw, mask=valid, drop_nonpositive=drop_nonpositive)

    def get_composite(self, stack: np.ndarray, indices: Iterable[int]) -> np.ndarray:
        return self.composites.stretch(stack, indices)


def audit_scene_files(scenes: Iterable[Scene] = CFG.SCENES) -> list[str]:
    """Return paths of required files that are missing from the dataset."""
    return [
        str(scene.file(key))
        for scene in scenes
        for key in CFG.REQUIRED_KEYS
        if not scene.file(key).exists()
    ]


def channel_statistics(pairs: dict[str, tuple[str, str]] = CFG.REFERENCE_PAIRS) -> pd.DataFrame:
    """Build per-band descriptive statistics for the reference pairs."""
    rows: list[dict] = []
    for pair_id, (before_folder, after_folder) in pairs.items():
        for role_label, folder in (("Before", before_folder), ("After", after_folder)):
            meta = CFG.scene(folder)
            scene = Sentinel2Scene(meta)
            for band in CFG.SPECTRAL_BANDS:
                arr = scene.load_band(band, mask_clouds=False).astype(np.float64)
                p5, p25, p50, p75, p95 = np.nanpercentile(arr, [5, 25, 50, 75, 95])
                rows.append(
                    dict(
                        pair_id=pair_id,
                        scene_period=role_label,
                        scene_folder=meta.folder,
                        scene_date=meta.date,
                        band_id=band,
                        reflectance_min=round(float(np.nanmin(arr)), 4),
                        reflectance_max=round(float(np.nanmax(arr)), 4),
                        reflectance_mean=round(float(np.nanmean(arr)), 4),
                        reflectance_std=round(float(np.nanstd(arr)), 4),
                        reflectance_p05=round(float(p5), 4),
                        reflectance_p25=round(float(p25), 4),
                        reflectance_p50=round(float(p50), 4),
                        reflectance_p75=round(float(p75), 4),
                        reflectance_p95=round(float(p95), 4),
                    )
                )
                del arr
    return pd.DataFrame(rows)


def scl_scene_summary(scenes: Iterable[Scene] = CFG.SCENES) -> pd.DataFrame:
    """Build the NoData and SCL composition audit for every scene."""
    rows: list[dict] = []
    for meta in scenes:
        scene = Sentinel2Scene(meta)
        scl = scene.decode_scl_aligned()
        n_scl = scl.size

        nan_count, nonpositive_count, total_pixels = 0, 0, 0
        for band in CFG.SPECTRAL_BANDS:
            arr = scene.load_band(band, mask_clouds=False)
            nan_count += int(np.isnan(arr).sum())
            nonpositive_count += int((arr <= 0).sum())
            total_pixels += arr.size
            del arr

        vegetated = 100.0 * np.sum(scl == 4) / n_scl
        bare = 100.0 * np.sum(scl == 5) / n_scl
        cloud = 100.0 * np.sum(np.isin(scl, [8, 9])) / n_scl
        cirrus = 100.0 * np.sum(scl == 10) / n_scl
        shadow = 100.0 * np.sum(scl == 3) / n_scl
        other = 100.0 - (vegetated + bare + cloud + cirrus + shadow)

        rows.append(
            dict(
                scene_folder=meta.folder,
                scene_date=meta.date,
                six_band_pixel_count=total_pixels,
                nan_pixel_count=nan_count,
                nonpositive_pixel_count=nonpositive_count,
                nonpositive_pixel_pct=100.0 * nonpositive_count / total_pixels,
                vegetation_pct=vegetated,
                bare_land_pct=bare,
                medium_thick_cloud_pct=cloud,
                cirrus_pct=cirrus,
                cloud_shadow_pct=shadow,
                water_other_pct=other,
            )
        )
        del scl
    return pd.DataFrame(rows).sort_values("scene_date").reset_index(drop=True)


def scene_cloud_table(
    scenes: Iterable[Scene],
    mask_2km: np.ndarray,
    mask_35km: np.ndarray,
) -> pd.DataFrame:
    """Build cloud fractions for the AOI and both crater radii."""
    rows: list[dict] = []
    for meta in scenes:
        scene = Sentinel2Scene(meta)
        scl = scene.decode_scl_aligned()
        cloud = np.isin(scl, CFG.SCL_CLOUD)
        rows.append(
            dict(
                scene_folder=meta.folder,
                scene_period=meta.group,
                scene_role=meta.role,
                scene_date=meta.date,
                cloud_aoi_pct=100.0 * cloud.sum() / scl.size,
                cloud_within_2000m_pct=100.0 * cloud[mask_2km].mean(),
                cloud_within_3500m_pct=100.0 * cloud[mask_35km].mean(),
                scl_invalid_pct=100.0 * np.isin(scl, CFG.SCL_INVALID).mean(),
            )
        )
        del scl, cloud
    return pd.DataFrame(rows)


def pair_gate_table(cloud_table: pd.DataFrame) -> pd.DataFrame:
    """Evaluate every comparison pair against the cloud/duration gate."""
    lookup = cloud_table.set_index("scene_folder")["cloud_within_3500m_pct"].to_dict()
    rows: list[dict] = []
    for number, (before, after) in enumerate(CFG.comparison_pairs(), start=1):
        days = (CFG.scene(after).acquired - CFG.scene(before).acquired).days
        cloud_before = lookup[before]
        cloud_after = lookup[after]
        rows.append(
            dict(
                pair_id=f"P{number}",
                before_scene_folder=before,
                after_scene_folder=after,
                scene_interval_days=days,
                cloud_before_within_3500m_pct=cloud_before,
                cloud_after_within_3500m_pct=cloud_after,
                passes_cloud_gate=bool(
                    cloud_before <= CFG.MAX_CLOUD_PCT
                    and cloud_after <= CFG.MAX_CLOUD_PCT
                    and days <= CFG.MAX_PAIR_DAYS
                ),
            )
        )
    return pd.DataFrame(rows)


def select_analysis_pairs(pair_table: pd.DataFrame) -> dict[str, tuple[str, str]]:
    """Return reference pairs that pass the gate, preserving CFG order."""
    selected: dict[str, tuple[str, str]] = {}
    for pair_id, (before, after) in CFG.REFERENCE_PAIRS.items():
        match = pair_table.loc[
            (pair_table.before_scene_folder == before)
            & (pair_table.after_scene_folder == after),
            "passes_cloud_gate",
        ]
        if bool(match.iloc[0]):
            selected[pair_id] = (before, after)
    return selected


def read_true_color(anchor: Scene) -> tuple[np.ndarray, object]:
    """Read and clip the True Colour raster used as the AOI basemap."""
    with rasterio.open(anchor.file("TCI")) as src:
        tci = np.clip(np.transpose(src.read(), (1, 2, 0)), 0, 1)
        return tci, src.bounds
