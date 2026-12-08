"""SCL decoding and cloud-shadow masking."""

from __future__ import annotations

from pathlib import Path

import numpy as np
from rasterio.warp import Resampling
from scipy.ndimage import binary_dilation

from .config import CFG
from .raster import RasterGrid


class CloudMasker:
    """Decode the RGB-looking SCL product and cache dilated validity masks."""

    def __init__(
        self,
        grid: RasterGrid,
        scl_path: str | Path,
        dilation: int = 1,
    ) -> None:
        self.grid = grid
        self.scl_path = Path(scl_path)
        self.dilation = int(dilation)
        self._scl: np.ndarray | None = None
        self._mask_cache: dict[int, np.ndarray] = {}

    def decode_scl(self) -> np.ndarray:
        """Decode SCL RGB colours into Sentinel-2 class codes."""
        if self._scl is not None:
            return self._scl

        rgb = np.round(
            self.grid.read_aligned(self.scl_path, resampling=Resampling.nearest) * 255
        ).astype(np.int64)
        key = rgb[0] * 65536 + rgb[1] * 256 + rgb[2]
        scl = np.full(self.grid.shape, 255, dtype=np.uint8)
        for (red, green, blue), code in CFG.SCL_PALETTE.items():
            scl[key == red * 65536 + green * 256 + blue] = code
        self._scl = scl
        return scl

    def cloud_mask(self, dilation: int | None = None) -> np.ndarray:
        """Return ``True`` for usable pixels after SCL exclusion and dilation."""
        iterations = self.dilation if dilation is None else int(dilation)
        if iterations in self._mask_cache:
            return self._mask_cache[iterations]

        invalid = np.isin(self.decode_scl(), CFG.SCL_INVALID)
        if iterations > 0:
            invalid = binary_dilation(
                invalid,
                structure=np.ones((3, 3), dtype=bool),
                iterations=iterations,
            )
        mask = ~invalid
        self._mask_cache[iterations] = mask
        return mask

    def apply(
        self,
        array: np.ndarray,
        mask: np.ndarray | None = None,
        *,
        drop_nonpositive: bool = False,
    ) -> np.ndarray:
        """Copy an array to float32 and replace invalid pixels with NaN."""
        valid = self.cloud_mask() if mask is None else mask
        out = np.array(array, dtype=np.float32, copy=True)
        out[..., ~valid] = np.nan
        if drop_nonpositive:
            out[out <= 0] = np.nan
        return out
