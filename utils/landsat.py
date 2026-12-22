"""Optional Landsat 8/9 Collection 2 Level-2 (L2SP) cross-sensor comparison."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from rasterio.warp import Resampling

from .config import CFG
from .raster import RasterGrid
from .vegetation import safe_norm_diff

BAND_ALIASES = {
    "SR_B4": ("SR_B4", "_B04_", "_B4_"),
    "SR_B5": ("SR_B5", "_B05_", "_B5_"),
    "SR_B6": ("SR_B6", "_B06_", "_B6_"),
    "SR_B7": ("SR_B7", "_B07_", "_B7_"),
}
REQUIRED_BANDS = tuple(BAND_ALIASES.keys())
QA_INVALID_BITS = (1 << 0) | (1 << 1) | (1 << 2) | (1 << 3) | (1 << 4)


def _find_band(files: list[Path], tag: str) -> Path | None:
    candidates = BAND_ALIASES.get(tag, (tag,))
    for candidate in candidates:
        upper = candidate.upper()
        for path in files:
            if upper in path.name.upper():
                return path
    return None


def _scale_l2sp(array: np.ndarray) -> np.ndarray:
    """Convert Landsat C2 L2SP DN to surface reflectance when integer-scaled."""
    out = array.astype(np.float32, copy=True)
    if np.isfinite(out).any() and float(np.nanmax(out)) > 2.0:
        out = out * np.float32(0.0000275) - np.float32(0.2)
    out[(~np.isfinite(out)) | (out <= 0)] = np.nan
    return out


def _load_landsat_period(period_dir: Path, grid: RasterGrid) -> dict | None:
    if not period_dir.exists():
        return None
    tifs = sorted([*period_dir.glob("*.tif"), *period_dir.glob("*.tiff")])
    if not tifs:
        return None

    band_paths = {tag: _find_band(tifs, tag) for tag in REQUIRED_BANDS}
    if any(path is None for path in band_paths.values()):
        missing = [tag for tag, path in band_paths.items() if path is None]
        return dict(incomplete=True, missing=missing, files=len(tifs))

    qa_path = _find_band(tifs, "QA_PIXEL")
    if qa_path is not None:
        qa = grid.read_aligned(qa_path, resampling=Resampling.nearest)[0].astype(np.uint16)
        valid = (qa & QA_INVALID_BITS) == 0
    else:
        valid = np.ones(grid.shape, dtype=bool)

    bands: dict[str, np.ndarray] = {}
    for tag, path in band_paths.items():
        arr = _scale_l2sp(grid.read_aligned(path, resampling=Resampling.bilinear)[0])
        arr[~valid] = np.nan
        bands[tag] = arr

    ndvi = safe_norm_diff(bands["SR_B5"], bands["SR_B4"])
    swir_diff = (bands["SR_B7"] - bands["SR_B6"]).astype(np.float32)
    return dict(
        incomplete=False,
        valid=valid,
        ndvi=ndvi,
        b7=bands["SR_B7"],
        swir_diff=swir_diff,
    )


def run_landsat_comparison(
    grid: RasterGrid,
    landsat_dir: Path = CFG.LANDSAT_DIR,
    s2_ndvi_before: np.ndarray | None = None,
    s2_ndvi_after: np.ndarray | None = None,
) -> dict:
    """Align Landsat 8/9 L2SP before/after scenes to the AOI grid and compare with Sentinel-2."""
    before_dir = landsat_dir / "before"
    after_dir = landsat_dir / "after"
    before = _load_landsat_period(before_dir, grid)
    after = _load_landsat_period(after_dir, grid)

    if before is None or after is None:
        return dict(
            available=False,
            message=(
                f"Data Landsat 8/9 belum tersedia di {landsat_dir}. "
                "Letakkan GeoTIFF L2SP (SR_B4, SR_B5, SR_B6, SR_B7, QA_PIXEL) "
                "ke subfolder before/ dan after/."
            ),
        )
    if before.get("incomplete") or after.get("incomplete"):
        return dict(
            available=False,
            message=(
                f"Berkas Landsat belum lengkap: before={before.get('missing')}, "
                f"after={after.get('missing')}."
            ),
        )

    valid_pair = before["valid"] & after["valid"]
    ls_dndvi = np.where(
        valid_pair & np.isfinite(before["ndvi"]) & np.isfinite(after["ndvi"]),
        before["ndvi"] - after["ndvi"],
        np.nan,
    ).astype(np.float32)

    rows = []
    for label, period in [("Landsat_before", before), ("Landsat_after", after)]:
        ndvi_vals = period["ndvi"][np.isfinite(period["ndvi"])]
        b7_vals = period["b7"][np.isfinite(period["b7"])]
        rows.append(
            dict(
                period=label,
                valid_px=int(period["valid"].sum()),
                ndvi_median=float(np.nanmedian(ndvi_vals)) if ndvi_vals.size else float("nan"),
                b7_max=float(np.nanmax(b7_vals)) if b7_vals.size else float("nan"),
                b7_hot_px=int(np.nansum(period["b7"] > CFG.SWIR_B12_HOT)),
            )
        )

    corr_before = float("nan")
    corr_after = float("nan")
    if s2_ndvi_before is not None:
        m = np.isfinite(before["ndvi"]) & np.isfinite(s2_ndvi_before)
        if m.sum() > 10:
            corr_before = float(np.corrcoef(before["ndvi"][m], s2_ndvi_before[m])[0, 1])
    if s2_ndvi_after is not None:
        m = np.isfinite(after["ndvi"]) & np.isfinite(s2_ndvi_after)
        if m.sum() > 10:
            corr_after = float(np.corrcoef(after["ndvi"][m], s2_ndvi_after[m])[0, 1])

    table = pd.DataFrame(rows)
    out_csv = CFG.TABLES_DIR / "05_landsat_comparison.csv"
    CFG.TABLES_DIR.mkdir(parents=True, exist_ok=True)
    table.to_csv(out_csv, index=False)

    dndvi_median = float(np.nanmedian(ls_dndvi[np.isfinite(ls_dndvi)]))
    from .plotting import plot_landsat_comparison

    out_fig = plot_landsat_comparison(
        extent=grid.extent,
        ls_ndvi_before=before["ndvi"],
        ls_ndvi_after=after["ndvi"],
        ls_b7_before=before["b7"],
        ls_b7_after=after["b7"],
        s2_ndvi_before=s2_ndvi_before,
        s2_ndvi_after=s2_ndvi_after,
        corr_before=corr_before,
        corr_after=corr_after,
        ls_dndvi_median=dndvi_median,
    )

    return dict(
        available=True,
        table=table,
        out_csv=out_csv,
        out_fig=out_fig,
        dndvi_median=dndvi_median,
        corr_ndvi_before=corr_before,
        corr_ndvi_after=corr_after,
    )
