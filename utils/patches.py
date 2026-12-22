"""Connected-component geometry and crater-radius hypothesis testing."""

from __future__ import annotations

import numpy as np
import pandas as pd
from rasterio.transform import xy
from scipy.stats import chi2_contingency, fisher_exact
from skimage import measure

from .config import CFG
from .raster import RasterGrid

PATCH_COLUMNS = [
    "pair_id", "patch_id", "patch_area_px", "patch_area_ha", "centroid_row_px", "centroid_col_px",
    "centroid_longitude_deg", "centroid_latitude_deg", "dist_crater_nearest_m", "dist_crater_mean_m", "dist_crater_centroid_m",
    "major_axis_length_px", "minor_axis_length_px", "elongation_ratio", "major_axis_orientation_deg", "major_axis_azimuth_deg",
    "perimeter_px", "perimeter_m", "compactness", "eccentricity",
]


def clean_small_components(mask: np.ndarray, min_pixels: int = CFG.MIN_PATCH_PX) -> tuple[np.ndarray, np.ndarray]:
    """Remove components smaller than ``min_pixels`` using bincount filtering."""
    initial_labels = measure.label(mask, connectivity=2)
    counts = np.bincount(initial_labels.ravel())
    keep = counts >= min_pixels
    keep[0] = False
    cleaned = keep[initial_labels]
    labels = measure.label(cleaned, connectivity=2)
    return cleaned, labels


def extract_patch_rows(
    pair_id: str,
    labels: np.ndarray,
    grid: RasterGrid,
    row_area_m2: np.ndarray,
    distance: np.ndarray,
) -> list[dict]:
    """Extract one geometric row per damage component."""
    rows: list[dict] = []
    for prop in measure.regionprops(labels):
        sl = prop.slice
        sub = labels[sl] == prop.label
        local_rows, _ = np.nonzero(sub)
        absolute_rows = local_rows + sl[0].start
        distances = distance[sl][sub]
        centroid_row, centroid_col = prop.centroid
        lon, lat = xy(grid.transform, centroid_row, centroid_col)
        elongation = (
            float(prop.axis_major_length / prop.axis_minor_length)
            if prop.axis_minor_length > 0
            else float("nan")
        )
        perimeter_px = float(prop.perimeter)
        px_side_m = float(np.sqrt(row_area_m2[min(int(round(centroid_row)), len(row_area_m2) - 1)]))
        perimeter_m = perimeter_px * px_side_m
        compactness = (
            float(min(1.0, (4.0 * np.pi * prop.area) / (perimeter_px ** 2)))
            if perimeter_px > 0
            else float("nan")
        )
        rows.append(
            dict(
                pair_id=pair_id,
                patch_id=int(prop.label),
                patch_area_px=int(prop.area),
                patch_area_ha=float(row_area_m2[absolute_rows].sum() / 10000.0),
                centroid_row_px=float(centroid_row),
                centroid_col_px=float(centroid_col),
                centroid_longitude_deg=float(lon),
                centroid_latitude_deg=float(lat),
                dist_crater_nearest_m=float(distances.min()),
                dist_crater_mean_m=float(distances.mean()),
                dist_crater_centroid_m=float(distance[int(round(centroid_row)), int(round(centroid_col))]),
                major_axis_length_px=float(prop.axis_major_length),
                minor_axis_length_px=float(prop.axis_minor_length),
                elongation_ratio=elongation,
                major_axis_orientation_deg=float(np.degrees(prop.orientation)),
                major_axis_azimuth_deg=float((90.0 - np.degrees(prop.orientation)) % 180.0),
                perimeter_px=perimeter_px,
                perimeter_m=perimeter_m,
                compactness=compactness,
                eccentricity=float(prop.eccentricity),
            )
        )
    return rows


def geometry_summary(pair_id: str, patch_rows: list[dict]) -> dict:
    """Summarize patch size, elongation, and circular orientation statistics."""
    frame = pd.DataFrame(patch_rows, columns=PATCH_COLUMNS)
    azimuth = frame["major_axis_azimuth_deg"].to_numpy(dtype=float) if len(frame) else np.array([])
    elongation = frame["elongation_ratio"].to_numpy(dtype=float) if len(frame) else np.array([])
    finite = np.isfinite(azimuth)

    if finite.any():
        vector = np.mean(np.exp(1j * np.radians(2.0 * azimuth[finite])))
        resultant = float(abs(vector))
        mean_angle = float((0.5 * np.degrees(np.angle(vector))) % 180.0)
    else:
        resultant, mean_angle = 0.0, float("nan")

    return dict(
        pair_id=pair_id,
        patch_count=int(len(frame)),
        total_patch_area_ha=float(frame["patch_area_ha"].sum()) if len(frame) else 0.0,
        median_patch_area_ha=float(frame["patch_area_ha"].median()) if len(frame) else 0.0,
        elongated_patch_count=int((elongation >= CFG.ELONGATION_MIN).sum()) if len(elongation) else 0,
        elongated_patch_share=float((elongation >= CFG.ELONGATION_MIN).mean()) if len(elongation) else 0.0,
        elongation_median_ratio=float(np.nanmedian(elongation)) if len(elongation) else 0.0,
        major_axis_azimuth_mean_deg=mean_angle,
        major_axis_azimuth_resultant_ratio=resultant,
        passes_azimuth_concentration=bool(resultant >= CFG.ORIENTATION_RESULTANT_MIN),
    )


def _risk_ratio_ci(damaged_in: int, vegetation_in: int, damaged_out: int, vegetation_out: int) -> tuple[float, float, float]:
    if damaged_in <= 0 or damaged_out <= 0 or vegetation_in <= damaged_in or vegetation_out <= damaged_out:
        return float("nan"), float("nan"), float("nan")
    ratio = (damaged_in / vegetation_in) / (damaged_out / vegetation_out)
    standard_error = np.sqrt(
        1.0 / damaged_in - 1.0 / vegetation_in
        + 1.0 / damaged_out - 1.0 / vegetation_out
    )
    return (
        float(ratio),
        float(np.exp(np.log(ratio) - 1.96 * standard_error)),
        float(np.exp(np.log(ratio) + 1.96 * standard_error)),
    )


def _contingency_test(damaged_a: int, vegetation_a: int, damaged_b: int, vegetation_b: int) -> tuple[float, float, str]:
    table = [[damaged_a, vegetation_a - damaged_a], [damaged_b, vegetation_b - damaged_b]]
    if min(damaged_a, vegetation_a - damaged_a, damaged_b, vegetation_b - damaged_b) > 0:
        statistic, p_value, _, _ = chi2_contingency(table, correction=False)
        return float(statistic), float(p_value), "chi2"
    _, p_value = fisher_exact(table)
    return float("nan"), float(p_value), "fisher"


def hypothesis_test(
    pair_id: str,
    damage: np.ndarray,
    vegetation: np.ndarray,
    distance: np.ndarray,
    geometry: dict,
) -> dict:
    """Compare damage inside 2 km / the 2-3.5 km annulus against outside 3.5 km."""
    inside = distance <= CFG.CRATER_RADIUS_TEST_M
    annulus = (distance > CFG.CRATER_RADIUS_TEST_M) & (distance <= CFG.CRATER_RADIUS_M)
    outside = distance > CFG.CRATER_RADIUS_M

    def counts(zone: np.ndarray) -> tuple[int, int]:
        return int((damage & zone).sum()), int((vegetation & zone).sum())

    damaged_in, vegetation_in = counts(inside)
    damaged_annulus, vegetation_annulus = counts(annulus)
    damaged_out, vegetation_out = counts(outside)

    chi_inside, p_inside, test_inside = _contingency_test(
        damaged_in, vegetation_in, damaged_out, vegetation_out
    )
    chi_annulus, p_annulus, test_annulus = _contingency_test(
        damaged_annulus, vegetation_annulus, damaged_out, vegetation_out
    )
    pct_inside = 100.0 * damaged_in / vegetation_in if vegetation_in else 0.0
    pct_annulus = 100.0 * damaged_annulus / vegetation_annulus if vegetation_annulus else 0.0
    pct_outside = 100.0 * damaged_out / vegetation_out if vegetation_out else 0.0
    ratio, ratio_low, ratio_high = _risk_ratio_ci(
        damaged_in, vegetation_in, damaged_out, vegetation_out
    )

    concentrated = (p_inside < 0.05 and pct_inside > pct_outside) or (
        p_annulus < 0.05 and pct_annulus > pct_outside
    )
    elongation_ok = bool(
        geometry["elongated_patch_share"] >= 0.5
        and geometry["major_axis_azimuth_resultant_ratio"] >= CFG.ORIENTATION_RESULTANT_MIN
    )
    supported = bool(concentrated and elongation_ok)
    return dict(
        pair_id=pair_id,
        damaged_vegetation_pct_within_2000m=pct_inside,
        damaged_vegetation_pct_between_2000m_3500m=pct_annulus,
        damaged_vegetation_pct_outside_3500m=pct_outside,
        chi_square_within_2000m_vs_outside=chi_inside,
        p_value_within_2000m_vs_outside=p_inside,
        test_type_within_2000m_vs_outside=test_inside,
        chi_square_between_2000m_3500m_vs_outside=chi_annulus,
        p_value_between_2000m_3500m_vs_outside=p_annulus,
        test_type_between_2000m_3500m_vs_outside=test_annulus,
        risk_ratio_within_2000m_vs_outside=ratio,
        risk_ratio_ci95_low=ratio_low,
        risk_ratio_ci95_high=ratio_high,
        passes_concentration_test=bool(concentrated),
        passes_elongation_criterion=elongation_ok,
        passes_radius_hypothesis=supported,
        decision_note=(
            "Hipotesis terbukti: kerusakan terkonsentrasi dekat kawah dan patch memanjang dengan orientasi terpusat"
            if supported
            else (
                f"Hipotesis tidak terbukti: konsentrasi={concentrated}; "
                f"elongasi>={CFG.ELONGATION_MIN} frac={geometry['elongated_patch_share']:.3f}; "
                f"R orientasi={geometry['major_axis_azimuth_resultant_ratio']:.3f} "
                f"(ambang {CFG.ORIENTATION_RESULTANT_MIN})"
            )
        ),
    )


__all__ = [
    "PATCH_COLUMNS",
    "clean_small_components",
    "extract_patch_rows",
    "geometry_summary",
    "hypothesis_test",
]
