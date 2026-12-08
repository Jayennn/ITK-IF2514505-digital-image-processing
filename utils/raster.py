"""Reference raster grid and aligned GeoTIFF reading."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import rasterio
from rasterio.crs import CRS
from rasterio.transform import Affine
from rasterio.warp import Resampling, reproject


@dataclass(frozen=True)
class RasterGrid:
    """Reference grid shared by every band in one Sentinel-2 scene."""

    shape: tuple[int, int]
    transform: Affine
    crs: CRS
    meta: dict[str, Any]

    @classmethod
    def from_path(cls, path: str | Path) -> "RasterGrid":
        """Build a reference grid from the B04 (or other reference) GeoTIFF."""
        with rasterio.open(path) as src:
            return cls(
                shape=(src.height, src.width),
                transform=src.transform,
                crs=src.crs,
                meta=src.meta.copy(),
            )

    @property
    def extent(self) -> list[float]:
        """Return ``[left, right, bottom, top]`` in CRS coordinates."""
        t = self.transform
        left = float(t.c)
        top = float(t.f)
        return [
            left,
            left + float(t.a) * self.shape[1],
            top + float(t.e) * self.shape[0],
            top,
        ]

    def read_aligned(
        self,
        path: str | Path,
        *,
        resampling: Resampling = Resampling.bilinear,
        dtype: np.dtype = np.float32,
    ) -> np.ndarray:
        """Read a GeoTIFF and reproject it onto this grid when necessary."""
        with rasterio.open(path) as src:
            data = src.read()
            is_aligned = (
                (src.height, src.width) == self.shape
                and src.transform == self.transform
                and src.crs == self.crs
            )
            if is_aligned:
                return data.astype(dtype)

            out = np.empty((src.count, *self.shape), dtype=dtype)
            reproject(
                source=data,
                destination=out,
                src_transform=src.transform,
                src_crs=src.crs,
                dst_transform=self.transform,
                dst_crs=self.crs,
                resampling=resampling,
            )
            return out
