"""PIF normalization, NDVI change, Otsu segmentation, and pair analysis."""

from __future__ import annotations

import gc
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from skimage.filters import threshold_otsu

from . import plotting
from .config import CFG
from .patches import (
    PATCH_COLUMNS,
    clean_small_components,
    extract_patch_rows,
    geometry_summary,
    hypothesis_test,
)
from .raster import RasterGrid
from .s2scene import Sentinel2Scene
from .spatial import area_hectares, radius_zone_masks


@dataclass
class PairAnalysis:
    """Compact result bundle for one before/after pair."""

    pair: str
    pif_stats: list[dict]
    valid_stats: dict
    otsu_row: dict
    area_rows: list[dict]
    patch_rows: list[dict]
    hypo_row: dict
    geo_row: dict


def safe_norm_diff(band_a: np.ndarray, band_b: np.ndarray) -> np.ndarray:
    """Compute ``(a - b) / (a + b)`` with safe division."""
    numerator = band_a.astype(np.float32) - band_b.astype(np.float32)
    denominator = band_a.astype(np.float32) + band_b.astype(np.float32)
    valid = np.isfinite(numerator) & np.isfinite(denominator) & (np.abs(denominator) > 1e-6)
    out = np.full(band_a.shape, np.nan, dtype=np.float32)
    out[valid] = numerator[valid] / denominator[valid]
    return out


def safe_ratio(band_a: np.ndarray, band_b: np.ndarray) -> np.ndarray:
    """Compute ``a / b`` with safe division."""
    valid = np.isfinite(band_a) & np.isfinite(band_b) & (np.abs(band_b) > 1e-6)
    out = np.full(band_a.shape, np.nan, dtype=np.float32)
    out[valid] = band_a[valid] / band_b[valid]
    return out


def normalize_pif_pair(
    scene_before: Sentinel2Scene,
    scene_after: Sentinel2Scene,
    band_keys: tuple[str, ...] = CFG.SPECTRAL_BANDS,
) -> tuple[np.ndarray, np.ndarray, list[dict]]:
    """Normalize the before stack to the after scene using stable PIF pixels."""
    scl_before = scene_before.decode_scl_aligned()
    scl_after = scene_after.decode_scl_aligned()
    valid_both = scene_before.cloud_mask & scene_after.cloud_mask
    stable = ((scl_before == 4) & (scl_after == 4)) | ((scl_before == 5) & (scl_after == 5))
    pif_base = valid_both & stable

    stack_before = np.empty((len(band_keys), *scene_before.ref_shape), dtype=np.float32)
    stack_after = np.empty_like(stack_before)
    stats: list[dict] = []

    for index, band in enumerate(band_keys):
        before = scene_before.load_band(band, mask_clouds=True, drop_nonpositive=True)
        after = scene_after.load_band(band, mask_clouds=True, drop_nonpositive=True)
        mask = pif_base & np.isfinite(before) & np.isfinite(after)

        difference = after[mask] - before[mask]
        median = np.median(difference)
        mad = np.median(np.abs(difference - median)) * 1.4826
        inlier = np.abs(difference - median) <= 2.0 * max(mad, 1e-4)

        x_in = before[mask][inlier].astype(np.float64)
        y_in = after[mask][inlier].astype(np.float64)
        design = np.column_stack([x_in, np.ones_like(x_in)])
        coefficients, *_ = np.linalg.lstsq(design, y_in, rcond=None)
        slope, intercept = float(coefficients[0]), float(coefficients[1])
        predicted = slope * x_in + intercept
        ss_res = float(np.sum((y_in - predicted) ** 2))
        ss_tot = float(np.sum((y_in - y_in.mean()) ** 2))
        r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")

        normalized = (slope * before + intercept).astype(np.float32)
        normalized[normalized <= 0] = np.nan
        stack_before[index] = normalized
        stack_after[index] = after

        stats.append(
            dict(
                band_id=band,
                pif_pixel_count=int(inlier.sum()),
                pif_slope=slope,
                pif_intercept_reflectance=intercept,
                pif_r_squared=r2,
                before_reflectance_mean_raw=float(np.nanmean(before)),
                before_reflectance_mean_normalized=float(np.nanmean(normalized)),
                after_reflectance_mean=float(np.nanmean(after)),
                rmse_before_normalization=float(np.sqrt(np.mean((y_in - x_in) ** 2))),
                rmse_after_normalization=float(np.sqrt(np.mean((y_in - predicted) ** 2))),
            )
        )
        del before, after, mask, difference, x_in, y_in, design, coefficients, predicted, normalized
    return stack_before, stack_after, stats


def otsu_thresholds(dndvi: np.ndarray, vegetation: np.ndarray) -> tuple[float, float, float]:
    """Return signed Otsu, magnitude Otsu, and the effective loss threshold."""
    signed = float(threshold_otsu(dndvi[vegetation]))
    magnitude = float(threshold_otsu(np.abs(dndvi[vegetation])))
    return signed, magnitude, float(max(magnitude, CFG.OTSU_MIN_DNDVI))


def compute_indices(
    stack_before: np.ndarray,
    stack_after: np.ndarray,
    valid_pair: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute NDVI before/after, dNDVI, and the valid-vegetation mask."""
    ndvi_before = safe_norm_diff(stack_before[3], stack_before[2])
    ndvi_after = safe_norm_diff(stack_after[3], stack_after[2])
    dndvi = np.where(
        valid_pair & np.isfinite(ndvi_before) & np.isfinite(ndvi_after),
        ndvi_before - ndvi_after,
        np.nan,
    ).astype(np.float32)
    vegetation = (
        valid_pair & np.isfinite(ndvi_before) & (ndvi_before >= CFG.VEG_NDVI_MIN)
    )
    return ndvi_before, ndvi_after, dndvi, vegetation


def compute_complementary_indices(
    stack_before: np.ndarray,
    stack_after: np.ndarray,
    valid_pair: np.ndarray,
) -> dict[str, np.ndarray]:
    """Compute NDBI and MNDWI before/after and their after-minus-before deltas."""
    ndbi_before = safe_norm_diff(stack_before[4], stack_before[3])
    ndbi_after = safe_norm_diff(stack_after[4], stack_after[3])
    dndbi = np.where(
        valid_pair & np.isfinite(ndbi_before) & np.isfinite(ndbi_after),
        ndbi_after - ndbi_before,
        np.nan,
    ).astype(np.float32)

    mndwi_before = safe_norm_diff(stack_before[1], stack_before[4])
    mndwi_after = safe_norm_diff(stack_after[1], stack_after[4])
    dmndwi = np.where(
        valid_pair & np.isfinite(mndwi_before) & np.isfinite(mndwi_after),
        mndwi_after - mndwi_before,
        np.nan,
    ).astype(np.float32)

    return dict(
        ndbi_before=ndbi_before,
        ndbi_after=ndbi_after,
        dndbi=dndbi,
        mndwi_before=mndwi_before,
        mndwi_after=mndwi_after,
        dmndwi=dmndwi,
    )


def summarize_spectral_indices(
    pair_id: str,
    valid_pair: np.ndarray,
    ndvi_before: np.ndarray,
    ndvi_after: np.ndarray,
    dndvi: np.ndarray,
    comp: dict[str, np.ndarray],
) -> list[dict]:
    """Summarize NDVI, NDBI, MNDWI and their deltas over valid paired pixels."""
    series = [
        ("NDVI_before", ndvi_before),
        ("NDVI_after", ndvi_after),
        ("dNDVI_before_minus_after", dndvi),
        ("NDBI_before", comp["ndbi_before"]),
        ("NDBI_after", comp["ndbi_after"]),
        ("dNDBI_after_minus_before", comp["dndbi"]),
        ("MNDWI_before", comp["mndwi_before"]),
        ("MNDWI_after", comp["mndwi_after"]),
        ("dMNDWI_after_minus_before", comp["dmndwi"]),
    ]
    rows: list[dict] = []
    for name, arr in series:
        mask = valid_pair & np.isfinite(arr)
        vals = arr[mask]
        if vals.size == 0:
            rows.append(dict(pair_id=pair_id, index_name=name, valid_px=0,
                             mean=float("nan"), median=float("nan"),
                             p05=float("nan"), p95=float("nan")))
        else:
            p05, median, p95 = np.nanpercentile(vals, [5, 50, 95])
            rows.append(dict(pair_id=pair_id, index_name=name, valid_px=int(vals.size),
                             mean=float(np.nanmean(vals)), median=float(median),
                             p05=float(p05), p95=float(p95)))
    return rows


def damage_components(
    dndvi: np.ndarray,
    vegetation: np.ndarray,
    threshold: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Apply Otsu threshold, 3x3 morphology, and minimum-component filtering."""
    damage_raw = vegetation & (dndvi > threshold)
    structure = np.ones((CFG.MORPH_KERNEL_PX, CFG.MORPH_KERNEL_PX), dtype=bool)
    opened = ndi.binary_opening(damage_raw, structure=structure)
    closed = ndi.binary_closing(opened, structure=structure)
    damage, labels = clean_small_components(closed)
    del opened, closed
    gc.collect()
    return damage_raw, damage, labels


def area_rows(
    pair_id: str,
    vegetation: np.ndarray,
    damage: np.ndarray,
    distance: np.ndarray,
    row_area_m2: np.ndarray,
) -> list[dict]:
    """Summarize vegetation and damage area per radial zone."""
    rows: list[dict] = []
    for zone_name, zone in radius_zone_masks(distance):
        vegetation_px = int((vegetation & zone).sum())
        damage_px = int((damage & zone).sum())
        rows.append(
            dict(
                pair_id=pair_id,
                radial_zone_name=zone_name,
                vegetation_px=vegetation_px,
                vegetation_ha=area_hectares(vegetation & zone, row_area_m2),
                damaged_px=damage_px,
                damaged_area_ha=area_hectares(damage & zone, row_area_m2),
                damaged_vegetation_pct=100.0 * damage_px / vegetation_px if vegetation_px else 0.0,
            )
        )
    return rows


def _assign_valid_stats(
    pair_id: str,
    before_folder: str,
    after_folder: str,
    scene_before: Sentinel2Scene,
    scene_after: Sentinel2Scene,
    valid_pair: np.ndarray,
    row_area_m2: np.ndarray,
) -> dict:
    scl_before = scene_before.decode_scl_aligned()
    scl_after = scene_after.decode_scl_aligned()
    stats = dict(
        pair=pair_id,
        before=before_folder,
        after=after_folder,
        days=(CFG.scene(after_folder).acquired - CFG.scene(before_folder).acquired).days,
        valid_px=int(valid_pair.sum()),
        valid_ha=area_hectares(valid_pair, row_area_m2),
        cloud_before_pct=100.0 * np.isin(scl_before, CFG.SCL_CLOUD).mean(),
        cloud_after_pct=100.0 * np.isin(scl_after, CFG.SCL_CLOUD).mean(),
    )
    del scl_before, scl_after
    return stats


def _write_pair_tables(
    pair_id: str,
    otsu_row: dict,
    area_table: list[dict],
    patch_rows: list[dict],
    geo_row: dict,
    hypo_row: dict,
    pif_stats: list[dict],
) -> None:
    pair = pair_id.lower()
    pd.DataFrame(pif_stats).to_csv(
        CFG.TABLES_DIR / f"02_pif_normalization_{pair}.csv", index=False
    )
    pd.DataFrame(area_table).to_csv(
        CFG.TABLES_DIR / f"02_vegetation_loss_area_{pair}.csv", index=False
    )
    pd.DataFrame([otsu_row]).to_csv(
        CFG.TABLES_DIR / f"02_otsu_threshold_{pair}.csv", index=False
    )
    pd.DataFrame([geo_row]).to_csv(
        CFG.TABLES_DIR / f"03_patch_geometry_summary_{pair}.csv", index=False
    )
    pd.DataFrame([hypo_row]).to_csv(
        CFG.TABLES_DIR / f"03_radius_hypothesis_{pair}.csv", index=False
    )
    pd.DataFrame(patch_rows, columns=PATCH_COLUMNS).to_csv(
        CFG.TABLES_DIR / f"03_damage_patches_{pair}.csv", index=False
    )


def _save_damage_npz(
    scene_after: Sentinel2Scene,
    ndvi_before: np.ndarray,
    ndvi_after: np.ndarray,
    dndvi: np.ndarray,
    comp: dict[str, np.ndarray],
    damage: np.ndarray,
    vegetation: np.ndarray,
    valid_pair: np.ndarray,
    row_area_m2: np.ndarray,
    otsu_signed: float,
    otsu_magnitude: float,
    otsu_effective: float,
) -> None:
    extent = scene_after.grid.extent
    np.savez_compressed(
        CFG.FINAL_ARRAYS_NPZ,
        NDVI_before=ndvi_before,
        NDVI_after=ndvi_after,
        dNDVI=dndvi,
        NDBI_before=comp["ndbi_before"],
        NDBI_after=comp["ndbi_after"],
        dNDBI=comp["dndbi"],
        MNDWI_before=comp["mndwi_before"],
        MNDWI_after=comp["mndwi_after"],
        dMNDWI=comp["dmndwi"],
        damage_mask=damage,
        veg_mask=vegetation,
        valid_pair=valid_pair,
        pixel_area_m2=row_area_m2,
        transform=np.array(tuple(scene_after.ref_transform)[:6], dtype=np.float64),
        crs=np.array(str(scene_after.ref_crs)),
        bounds=np.array([extent[0], extent[2], extent[1], extent[3]], dtype=np.float64),
        crater_lat=np.array(CFG.CRATER_LAT, dtype=np.float64),
        crater_lon=np.array(CFG.CRATER_LON, dtype=np.float64),
        radius_2km=np.array(CFG.CRATER_RADIUS_TEST_M, dtype=np.float64),
        radius_35km=np.array(CFG.CRATER_RADIUS_M, dtype=np.float64),
        otsu_threshold=np.array(otsu_magnitude, dtype=np.float64),
        otsu_threshold_signed=np.array(otsu_signed, dtype=np.float64),
        otsu_threshold_effective=np.array(otsu_effective, dtype=np.float64),
        convention=np.array("NDVI_before - NDVI_after"),
    )


def _prepare_vegetation(
    pair_id: str,
    before_folder: str,
    after_folder: str,
    scene_before: Sentinel2Scene,
    scene_after: Sentinel2Scene,
    valid_pair: np.ndarray,
    valid_stats: dict,
    row_area_m2: np.ndarray,
) -> dict:
    """Normalize the pair and compute NDVI change indices."""
    stack_before, stack_after, pif_stats = normalize_pif_pair(scene_before, scene_after)
    ndvi_before, ndvi_after, dndvi, vegetation = compute_indices(
        stack_before, stack_after, valid_pair
    )
    comp = compute_complementary_indices(stack_before, stack_after, valid_pair)
    valid_stats["valid_vegetation_px"] = int(vegetation.sum())
    valid_stats["valid_vegetation_ha"] = area_hectares(vegetation, row_area_m2)
    if vegetation.sum() == 0:
        raise RuntimeError(f"{pair_id}: no valid vegetation pixels")
    return dict(
        stack_before=stack_before, stack_after=stack_after, pif_stats=pif_stats,
        ndvi_before=ndvi_before, ndvi_after=ndvi_after, dndvi=dndvi,
        vegetation=vegetation, comp=comp,
    )


def _segment_damage(dndvi: np.ndarray, vegetation: np.ndarray) -> dict:
    """Apply Otsu thresholding and morphological cleaning."""
    otsu_signed, otsu_magnitude, otsu_effective = otsu_thresholds(dndvi, vegetation)
    damage_raw, damage, labels = damage_components(dndvi, vegetation, otsu_effective)
    return dict(
        otsu_signed=otsu_signed, otsu_magnitude=otsu_magnitude,
        otsu_effective=otsu_effective, damage_raw=damage_raw,
        damage=damage, labels=labels,
    )


def _pair_tables(
    pair_id: str,
    before_folder: str,
    after_folder: str,
    scene_after: Sentinel2Scene,
    vegetation: np.ndarray,
    damage: np.ndarray,
    distance: np.ndarray,
    row_area_m2: np.ndarray,
    state: dict,
    segmentation: dict,
) -> tuple[list[dict], list[dict], dict, dict, dict]:
    """Build area, patch, geometry, hypothesis, and Otsu tables."""
    area_table = area_rows(pair_id, vegetation, damage, distance, row_area_m2)
    patch_rows = extract_patch_rows(
        pair_id, segmentation["labels"], scene_after.grid, row_area_m2, distance
    )
    geometry = geometry_summary(pair_id, patch_rows)
    hypothesis = hypothesis_test(pair_id, damage, vegetation, distance, geometry)

    values = state["dndvi"][vegetation]
    otsu_row = dict(
        pair_id=pair_id,
        before_scene_folder=before_folder,
        after_scene_folder=after_folder,
        otsu_threshold_abs_dndvi=segmentation["otsu_magnitude"],
        otsu_threshold_signed_dndvi=segmentation["otsu_signed"],
        otsu_threshold_effective_dndvi=segmentation["otsu_effective"],
        otsu_threshold_domain="abs(dNDVI) pada vegetasi valid",
        vegetation_px=int(vegetation.sum()),
        vegetation_ha=area_hectares(vegetation, row_area_m2),
        dndvi_before_minus_after_mean=float(np.nanmean(values)),
        dndvi_before_minus_after_median=float(np.nanmedian(values)),
        dndvi_before_minus_after_p05=float(np.nanpercentile(values, 5)),
        dndvi_before_minus_after_p95=float(np.nanpercentile(values, 95)),
        damaged_pre_morphology_px=int(segmentation["damage_raw"].sum()),
        damaged_px=int(damage.sum()),
        damaged_area_ha=area_hectares(damage, row_area_m2),
        damaged_vegetation_pct=100.0 * damage.sum() / vegetation.sum(),
        minimum_patch_px=CFG.MIN_PATCH_PX,
    )
    return area_table, patch_rows, geometry, hypothesis, otsu_row


def _persist_pair(
    pair_id: str,
    before_folder: str,
    after_folder: str,
    scene_after: Sentinel2Scene,
    valid_pair: np.ndarray,
    row_area_m2: np.ndarray,
    state: dict,
    segmentation: dict,
    area_table: list[dict],
    patch_rows: list[dict],
    geometry: dict,
    hypothesis: dict,
    otsu_row: dict,
) -> None:
    """Write pair CSVs, figures, and the P6 damage archive."""
    suffix = f"_{pair_id.lower()}"
    _write_pair_tables(
        pair_id, otsu_row, area_table, patch_rows, geometry, hypothesis,
        state["pif_stats"],
    )
    index_rows = summarize_spectral_indices(
        pair_id, valid_pair, state["ndvi_before"], state["ndvi_after"], state["dndvi"], state["comp"]
    )
    pd.DataFrame(index_rows).to_csv(
        CFG.TABLES_DIR / f"02_spectral_indices_summary{suffix}.csv", index=False
    )
    values = state["dndvi"][state["vegetation"]]
    plotting.plot_otsu_histogram(
        pair_id, before_folder, after_folder, values,
        segmentation["otsu_magnitude"], segmentation["otsu_signed"],
        segmentation["otsu_effective"], suffix,
    )
    plotting.plot_damage_verification(
        pair_id, state["ndvi_before"], state["ndvi_after"], state["dndvi"],
        segmentation["damage"], area_hectares(segmentation["damage"], row_area_m2),
        scene_after.grid.extent, suffix,
    )
    plotting.plot_spectral_indices(
        pair_id, state["ndvi_before"], state["ndvi_after"], state["dndvi"],
        state["comp"], scene_after.grid.extent, suffix,
    )
    plotting.plot_patch_geometry(
        pair_id, segmentation["damage"], segmentation["labels"], patch_rows, geometry, suffix
    )
    if pair_id == "P6":
        _save_damage_npz(
            scene_after, state["ndvi_before"], state["ndvi_after"], state["dndvi"],
            state["comp"], segmentation["damage"], state["vegetation"], valid_pair, row_area_m2,
            segmentation["otsu_signed"], segmentation["otsu_magnitude"],
            segmentation["otsu_effective"],
        )


def run_pair_analysis(
    pair_id: str,
    before_folder: str,
    after_folder: str,
    row_area_m2: np.ndarray,
    distance: np.ndarray,
) -> PairAnalysis:
    """Run the complete vegetation-change pipeline for one scene pair."""
    scene_before = Sentinel2Scene(CFG.scene(before_folder), mask_dilation=1)
    scene_after = Sentinel2Scene(CFG.scene(after_folder), mask_dilation=1)
    valid_pair = scene_before.cloud_mask & scene_after.cloud_mask
    valid_stats = _assign_valid_stats(
        pair_id, before_folder, after_folder, scene_before, scene_after, valid_pair, row_area_m2
    )
    state = _prepare_vegetation(
        pair_id, before_folder, after_folder, scene_before, scene_after,
        valid_pair, valid_stats, row_area_m2,
    )
    segmentation = _segment_damage(state["dndvi"], state["vegetation"])
    area_table, patch_rows, geometry, hypothesis, otsu_row = _pair_tables(
        pair_id, before_folder, after_folder, scene_after, state["vegetation"],
        segmentation["damage"], distance, row_area_m2, state, segmentation,
    )
    _persist_pair(
        pair_id, before_folder, after_folder, scene_after, valid_pair, row_area_m2,
        state, segmentation, area_table, patch_rows, geometry, hypothesis, otsu_row,
    )

    pif_stats = state["pif_stats"]
    del scene_before, scene_after, valid_pair, state, segmentation
    gc.collect()
    return PairAnalysis(
        pair=pair_id,
        pif_stats=pif_stats,
        valid_stats=valid_stats,
        otsu_row=otsu_row,
        area_rows=area_table,
        patch_rows=patch_rows,
        hypo_row=hypothesis,
        geo_row=geometry,
    )
