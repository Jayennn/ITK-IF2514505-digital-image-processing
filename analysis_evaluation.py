from __future__ import annotations

from pathlib import Path
from typing import Iterable

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from skimage import measure
from skimage.feature import graycomatrix, graycoprops, local_binary_pattern

REPO_ROOT = Path(__file__).resolve().parent
OUTPUT_DIR = REPO_ROOT / "output"
TABLES_DIR = OUTPUT_DIR / "tables"
FIGURES_DIR = OUTPUT_DIR / "figures"
ARRAYS_NPZ = OUTPUT_DIR / "arrays" / "05_mount_ibu_analysis_arrays.npz"

ANALYSIS_DIR = REPO_ROOT / "docs" / "analysis"
ANALYSIS_TABLES = ANALYSIS_DIR / "tables"
ANALYSIS_FIGURES = ANALYSIS_DIR / "figures"

PAIR_LABELS = {"P6": "P6 (6 Sep → 21 Okt)", "P7": "P7 (22 Agu → 21 Okt)"}
SECTORS = ("N", "NE", "E", "SE", "S", "SW", "W", "NW")
SECTOR_ANGLES = np.deg2rad(np.arange(0, 360, 45))
SECTOR_COLORS = (
    "#4C72B0", "#55A868", "#C44E52", "#8172B2",
    "#CCB974", "#64B5CD", "#DD8452", "#937860",
)
DAMAGE_COLOR = "#D62728"
VEGETATION_COLOR = "#2CA02C"


def ensure_dirs() -> None:
    ANALYSIS_TABLES.mkdir(parents=True, exist_ok=True)
    ANALYSIS_FIGURES.mkdir(parents=True, exist_ok=True)


def load_arrays() -> dict[str, np.ndarray]:
    if not ARRAYS_NPZ.exists():
        raise FileNotFoundError(
            f"{ARRAYS_NPZ} belum ada. Jalankan main.ipynb sampai selesai dulu."
        )
    with np.load(ARRAYS_NPZ, allow_pickle=True) as archive:
        return {key: archive[key] for key in archive.files}


def load_tables() -> dict[str, pd.DataFrame]:
    tables: dict[str, pd.DataFrame] = {}
    for path in sorted(TABLES_DIR.glob("*.csv")):
        tables[path.stem] = pd.read_csv(path)
    return tables


def area_ha(mask: np.ndarray, row_area_m2: np.ndarray) -> float:
    return float((mask.sum(axis=1).astype(np.float64) * row_area_m2).sum() / 10000.0)


def grid_geometry(arrays: dict[str, np.ndarray]) -> dict[str, np.ndarray | float]:
    transform = np.asarray(arrays["transform"], dtype=np.float64)
    a, b, c, d, e, f = transform[:6]
    rows, cols = np.indices(arrays["damage_mask"].shape, dtype=np.float64)
    lon = c + (cols + 0.5) * a + (rows + 0.5) * b
    lat = f + (cols + 0.5) * d + (rows + 0.5) * e

    crater_lat = float(arrays["crater_lat"])
    crater_lon = float(arrays["crater_lon"])
    lat0 = np.radians(crater_lat)
    lon0 = np.radians(crater_lon)
    lat_rad = np.radians(lat)
    lon_rad = np.radians(lon)
    hav = (
        np.sin((lat_rad - lat0) / 2.0) ** 2
        + np.cos(lat0) * np.cos(lat_rad) * np.sin((lon_rad - lon0) / 2.0) ** 2
    )
    distance = 2.0 * 6_371_000.0 * np.arcsin(np.sqrt(hav))
    bearing = (
        np.degrees(np.arctan2(np.sin(lon_rad - lon0) * np.cos(lat_rad),
                              np.cos(lat0) * np.sin(lat_rad)
                              - np.sin(lat0) * np.cos(lat_rad) * np.cos(lon_rad - lon0)))
        + 360.0
    ) % 360.0
    return {
        "lon": lon.astype(np.float32),
        "lat": lat.astype(np.float32),
        "distance": distance.astype(np.float32),
        "bearing": bearing.astype(np.float32),
        "crater_lat": crater_lat,
        "crater_lon": crater_lon,
    }


def sector_name(bearing: np.ndarray) -> np.ndarray:
    index = ((np.asarray(bearing) + 22.5) // 45.0).astype(np.int32) % 8
    return np.asarray(SECTORS)[index]


def clean_mask(
    raw: np.ndarray,
    kernel_px: int = 3,
    min_px: int = 10,
) -> tuple[np.ndarray, np.ndarray]:
    structure = np.ones((kernel_px, kernel_px), dtype=bool)
    opened = ndi.binary_opening(raw, structure=structure)
    closed = ndi.binary_closing(opened, structure=structure)
    labels = measure.label(closed, connectivity=2)
    counts = np.bincount(labels.ravel())
    keep = counts >= min_px
    keep[0] = False
    cleaned = keep[labels]
    labels = measure.label(cleaned, connectivity=2)
    return cleaned, labels


def mask_stats(
    mask: np.ndarray,
    row_area_m2: np.ndarray,
    vegetation: np.ndarray,
) -> dict[str, float | int]:
    labels = measure.label(mask, connectivity=2)
    counts = np.bincount(labels.ravel())[1:]
    return {
        "damaged_px": int(mask.sum()),
        "damaged_area_ha": area_ha(mask, row_area_m2),
        "damaged_vegetation_pct": 100.0 * float(mask.sum()) / float(vegetation.sum())
        if vegetation.sum()
        else 0.0,
        "patch_count": int(counts.size),
        "largest_patch_ha": float(counts.max() * float(np.mean(row_area_m2)) / 10000.0)
        if counts.size
        else 0.0,
        "median_patch_ha": float(np.median(counts) * float(np.mean(row_area_m2)) / 10000.0)
        if counts.size
        else 0.0,
    }


def threshold_sensitivity(
    arrays: dict[str, np.ndarray],
    thresholds: Iterable[float] | None = None,
    kernel_px: int = 3,
    min_px: int = 10,
) -> pd.DataFrame:
    if thresholds is None:
        thresholds = (0.05, 0.075, 0.10, 0.125, 0.15, 0.20, 0.25, 0.30)
    dndvi = arrays["dNDVI"]
    vegetation = arrays["veg_mask"].astype(bool)
    row_area = arrays["pixel_area_m2"]
    otsu = float(arrays["otsu_threshold_effective_p6"])
    values = sorted(set([float(t) for t in thresholds] + [otsu]))
    rows = []
    for threshold in values:
        raw = vegetation & (dndvi > threshold)
        damage, _ = clean_mask(raw, kernel_px=kernel_px, min_px=min_px)
        stats = mask_stats(damage, row_area, vegetation)
        rows.append(
            {
                "threshold_dndvi": threshold,
                "is_otsu": bool(np.isclose(threshold, otsu)),
                "raw_px": int(raw.sum()),
                "raw_area_ha": area_ha(raw, row_area),
                **stats,
            }
        )
    return pd.DataFrame(rows).sort_values("threshold_dndvi").reset_index(drop=True)


def morphology_sensitivity(
    arrays: dict[str, np.ndarray],
    kernels: Iterable[int] = (3, 5, 7),
    min_px: int = 10,
) -> pd.DataFrame:
    dndvi = arrays["dNDVI"]
    vegetation = arrays["veg_mask"].astype(bool)
    row_area = arrays["pixel_area_m2"]
    threshold = float(arrays["otsu_threshold_effective_p6"])
    raw = vegetation & (dndvi > threshold)
    rows = []
    for kernel in kernels:
        damage, _ = clean_mask(raw, kernel_px=int(kernel), min_px=min_px)
        stats = mask_stats(damage, row_area, vegetation)
        rows.append({"kernel_px": int(kernel), "min_px": min_px, **stats})
    return pd.DataFrame(rows)


def min_area_sensitivity(
    arrays: dict[str, np.ndarray],
    min_areas: Iterable[int] = (5, 10, 20, 50),
    kernel_px: int = 3,
) -> pd.DataFrame:
    dndvi = arrays["dNDVI"]
    vegetation = arrays["veg_mask"].astype(bool)
    row_area = arrays["pixel_area_m2"]
    threshold = float(arrays["otsu_threshold_effective_p6"])
    raw = vegetation & (dndvi > threshold)
    rows = []
    for min_px in min_areas:
        damage, _ = clean_mask(raw, kernel_px=kernel_px, min_px=int(min_px))
        stats = mask_stats(damage, row_area, vegetation)
        rows.append({"kernel_px": kernel_px, "min_px": int(min_px), **stats})
    return pd.DataFrame(rows)


def patch_size_summary(patches: pd.DataFrame, pair_id: str) -> dict[str, float | int | str]:
    area = patches["patch_area_ha"].sort_values(ascending=False).to_numpy()
    total = float(area.sum())
    top1 = float(area[: max(1, int(np.ceil(0.01 * len(area))))].sum())
    top5 = float(area[: max(1, int(np.ceil(0.05 * len(area))))].sum())
    top10 = float(area[: max(1, int(np.ceil(0.10 * len(area))))].sum())
    return {
        "pair_id": pair_id,
        "patch_count": int(len(area)),
        "total_area_ha": total,
        "mean_area_ha": float(area.mean()),
        "median_area_ha": float(np.median(area)),
        "p90_area_ha": float(np.percentile(area, 90)),
        "max_area_ha": float(area.max()),
        "share_top1pct": top1 / total if total else 0.0,
        "share_top5pct": top5 / total if total else 0.0,
        "share_top10pct": top10 / total if total else 0.0,
        "patches_ge_1ha": int((area >= 1.0).sum()),
        "area_share_ge_1ha": float(area[area >= 1.0].sum() / total) if total else 0.0,
        "median_distance_m": float(patches["dist_crater_centroid_m"].median()),
        "elongated_share": float((patches["elongation_ratio"] >= 1.5).mean()),
        "orientation_resultant_ratio": float(
            np.hypot(
                np.mean(np.cos(np.deg2rad(2.0 * patches["major_axis_azimuth_deg"]))),
                np.mean(np.sin(np.deg2rad(2.0 * patches["major_axis_azimuth_deg"]))),
            )
        ),
    }


def bearing_sector_summary(
    patches: pd.DataFrame,
    pair_id: str,
    crater_lat: float = 1.49496,
    crater_lon: float = 127.63281,
) -> pd.DataFrame:
    df = patches.copy()
    lat0 = np.radians(crater_lat)
    lon0 = np.radians(crater_lon)
    patch_lat = np.radians(df["centroid_latitude_deg"])
    patch_lon = np.radians(df["centroid_longitude_deg"])
    df["bearing_deg"] = (
        np.degrees(
            np.arctan2(
                np.sin(patch_lon - lon0) * np.cos(patch_lat),
                np.cos(lat0) * np.sin(patch_lat)
                - np.sin(lat0) * np.cos(patch_lat) * np.cos(patch_lon - lon0),
            )
        )
        + 360.0
    ) % 360.0
    df["sector"] = sector_name(df["bearing_deg"])
    grouped = (
        df.groupby("sector", observed=False)
        .agg(
            patch_count=("patch_id", "size"),
            patch_area_ha=("patch_area_ha", "sum"),
            median_distance_m=("dist_crater_centroid_m", "median"),
            median_area_ha=("patch_area_ha", "median"),
        )
        .reindex(SECTORS)
        .fillna(0.0)
        .reset_index()
    )
    grouped.insert(0, "pair_id", pair_id)
    grouped["area_share_pct"] = 100.0 * grouped["patch_area_ha"] / grouped["patch_area_ha"].sum()
    return grouped


def distance_zone_summary(
    area_table: pd.DataFrame,
    grid: dict[str, np.ndarray | float],
    arrays: dict[str, np.ndarray],
    pair_id: str,
) -> pd.DataFrame:
    distance = np.asarray(grid["distance"])
    row_area = arrays["pixel_area_m2"]
    zone_masks = {
        "AOI": np.ones(distance.shape, dtype=bool),
        "dalam_2km": distance <= 2000.0,
        "annulus_2_3_5km": (distance > 2000.0) & (distance <= 3500.0),
        "luar_3_5km": distance > 3500.0,
    }
    df = area_table.copy()
    df["zone_area_ha"] = df["radial_zone_name"].map(
        {name: area_ha(mask, row_area) for name, mask in zone_masks.items()}
    )
    df["damage_density_ha_per_100ha_zone"] = 100.0 * df["damaged_area_ha"] / df["zone_area_ha"]
    df["vegetation_share_of_zone_pct"] = 100.0 * df["vegetation_ha"] / df["zone_area_ha"]
    df["pair_id"] = pair_id
    cols = ["pair_id"] + [c for c in df.columns if c != "pair_id"]
    return df[cols]


def swir_validity_summary(swir: pd.DataFrame) -> pd.DataFrame:
    columns = [
        "scene_date",
        "scene_folder",
        "scene_period",
        "scene_role",
        "b12_hot_raw_px",
        "b12_hot_raw_ha",
        "b12_hot_cloud_labeled_pct",
        "b12_hot_cloud_valid_px",
        "b12_hot_cloud_valid_ha",
        "b12_hot_within_3500m_px",
        "b12_hot_cloud_valid_within_3500m_px",
        "b12_hot_cloud_labeled_within_3500m_pct",
        "dominant_bearing_sector_within_3500m",
        "dist_crater_median_within_3500m_m",
        "b12_max_raw_reflectance",
        "b12_max_cloud_valid_reflectance",
    ]
    df = swir[columns].copy()
    df["valid_share_of_raw_pct"] = 100.0 * df["b12_hot_cloud_valid_px"] / df["b12_hot_raw_px"].replace(0, np.nan)
    df["valid_share_within_3500m_pct"] = (
        100.0
        * df["b12_hot_cloud_valid_within_3500m_px"]
        / df["b12_hot_within_3500m_px"].replace(0, np.nan)
    )
    # Scene dianggap layak untuk interpretasi dekat kawah hanya jika masih
    # menyisakan sedikitnya 30 piksel panas valid-awan di dalam radius audit
    # 3,5 km. Ini mencegah scene disebut layak saat hanya tersisa beberapa
    # piksel.
    df["swir_usable_for_interpretation"] = df["b12_hot_cloud_valid_within_3500m_px"] >= 30
    return df.sort_values("scene_date").reset_index(drop=True)


def pif_summary(pif: pd.DataFrame, pair_id: str) -> dict[str, float | str]:
    before = pif["rmse_before_normalization"].to_numpy()
    after = pif["rmse_after_normalization"].to_numpy()
    reduction = 100.0 * (before - after) / before
    return {
        "pair_id": pair_id,
        "mean_r2": float(pif["pif_r_squared"].mean()),
        "min_r2": float(pif["pif_r_squared"].min()),
        "mean_rmse_before": float(before.mean()),
        "mean_rmse_after": float(after.mean()),
        "mean_rmse_reduction_pct": float(reduction.mean()),
        "min_rmse_reduction_pct": float(reduction.min()),
        "worst_band": str(pif.loc[int(np.argmin(reduction)), "band_id"]),
    }


def pair_comparison(tables: dict[str, pd.DataFrame]) -> pd.DataFrame:
    rows = []
    for pair in ("P6", "P7"):
        otsu = tables[f"02_otsu_threshold_{pair.lower()}"].iloc[0]
        geo = tables[f"03_patch_geometry_summary_{pair.lower()}"].iloc[0]
        hypo = tables[f"03_radius_hypothesis_{pair.lower()}"].iloc[0]
        rows.append(
            {
                "pair_id": pair,
                "before_scene": otsu["before_scene_folder"],
                "after_scene": otsu["after_scene_folder"],
                "threshold_abs_dndvi": otsu["otsu_threshold_abs_dndvi"],
                "threshold_signed_dndvi": otsu["otsu_threshold_signed_dndvi"],
                "threshold_effective": otsu["otsu_threshold_effective_dndvi"],
                "vegetation_ha": otsu["vegetation_ha"],
                "damaged_area_ha": otsu["damaged_area_ha"],
                "damaged_vegetation_pct": otsu["damaged_vegetation_pct"],
                "patch_count": geo["patch_count"],
                "median_patch_ha": geo["median_patch_area_ha"],
                "elongated_share": geo["elongated_patch_share"],
                "orientation_resultant_ratio": geo["major_axis_azimuth_resultant_ratio"],
                "damage_pct_within_2km": hypo["damaged_vegetation_pct_within_2000m"],
                "damage_pct_annulus_2_3_5km": hypo["damaged_vegetation_pct_between_2000m_3500m"],
                "damage_pct_outside_3_5km": hypo["damaged_vegetation_pct_outside_3500m"],
                "risk_ratio_within_2km": hypo["risk_ratio_within_2000m_vs_outside"],
                "risk_ratio_ci95_low": hypo["risk_ratio_ci95_low"],
                "risk_ratio_ci95_high": hypo["risk_ratio_ci95_high"],
                "passes_concentration_test": bool(hypo["passes_concentration_test"]),
                "passes_elongation_criterion": bool(hypo["passes_elongation_criterion"]),
                "passes_radius_hypothesis": bool(hypo["passes_radius_hypothesis"]),
            }
        )
    df = pd.DataFrame(rows).set_index("pair_id")
    numeric = df.select_dtypes(include=[np.number]).columns
    difference = pd.Series(np.nan, index=df.columns, dtype=object)
    difference.loc[numeric] = (df.loc["P7", numeric] - df.loc["P6", numeric]).astype(float)
    difference.loc["before_scene"] = ""
    difference.loc["after_scene"] = ""
    df.loc["selisih_P7_minus_P6"] = difference
    return df.reset_index()


def threshold_equivalence(
    arrays: dict[str, np.ndarray],
    tables: dict[str, pd.DataFrame],
) -> pd.DataFrame:
    p6 = tables["02_otsu_threshold_p6"].iloc[0]
    p7 = tables["02_otsu_threshold_p7"].iloc[0]
    row_area = arrays["pixel_area_m2"]
    vegetation = arrays["veg_mask"].astype(bool)
    rows = []
    for label, threshold in (
        ("P6 pada ambang P6", float(p6["otsu_threshold_effective_dndvi"])),
        ("P6 pada ambang P7", float(p7["otsu_threshold_effective_dndvi"])),
    ):
        raw = vegetation & (arrays["dNDVI"] > threshold)
        damage, _ = clean_mask(raw, kernel_px=3, min_px=10)
        stats = mask_stats(damage, row_area, vegetation)
        rows.append({"scenario": label, "threshold_dndvi": threshold, **stats})
    rows.append(
        {
            "scenario": "P7 pada ambang P7",
            "threshold_dndvi": float(p7["otsu_threshold_effective_dndvi"]),
            "damaged_px": int(p7["damaged_px"]),
            "damaged_area_ha": float(p7["damaged_area_ha"]),
            "damaged_vegetation_pct": float(p7["damaged_vegetation_pct"]),
            "patch_count": int(tables["03_patch_geometry_summary_p7"].iloc[0]["patch_count"]),
            "largest_patch_ha": float(tables["03_damage_patches_p7"]["patch_area_ha"].max()),
            "median_patch_ha": float(tables["03_damage_patches_p7"]["patch_area_ha"].median()),
        }
    )
    df = pd.DataFrame(rows)
    base = df.loc[df["scenario"] == "P6 pada ambang P6", "damaged_area_ha"].iloc[0]
    same = df.loc[df["scenario"] == "P6 pada ambang P7", "damaged_area_ha"].iloc[0]
    p7_area = df.loc[df["scenario"] == "P7 pada ambang P7", "damaged_area_ha"].iloc[0]
    df["difference_vs_p6_own_threshold_ha"] = df["damaged_area_ha"] - base
    df["difference_vs_p6_same_threshold_ha"] = df["damaged_area_ha"] - same
    df["p7_minus_p6_own_threshold_ha"] = p7_area - base
    df["p7_minus_p6_same_threshold_ha"] = p7_area - same
    return df


GLCM_PROPS = ("contrast", "dissimilarity", "homogeneity", "energy", "correlation")
TEXTURE_VMIN = -0.5
TEXTURE_VMAX = 0.8
TEXTURE_LEVELS = 32


def _quantize_dndvi_for_texture(
    dndvi: np.ndarray,
    vmin: float = TEXTURE_VMIN,
    vmax: float = TEXTURE_VMAX,
    levels: int = TEXTURE_LEVELS,
) -> np.ndarray:
    """Quantize dNDVI to ``levels`` gray levels, same convention as utils/features_extended.py."""
    scaled = np.clip(
        (np.nan_to_num(dndvi, nan=vmin) - vmin) / max(vmax - vmin, 1e-6),
        0.0,
        1.0,
    )
    return np.clip((scaled * (levels - 1)).astype(np.uint8), 0, levels - 1)


def extended_patch_attributes(
    arrays: dict[str, np.ndarray],
    patches: pd.DataFrame,
) -> pd.DataFrame:
    """Per-patch shape and texture attributes for P6.

    Shape columns follow ``utils/patches.py`` (perimeter_m, compactness,
    eccentricity); texture columns follow ``utils/features_extended.py``
    (GLCM on the quantized dNDVI bounding box, LBP uniform per patch mask).
    Only P6 is available because the NPZ stores a single damage mask.
    """
    row_area = np.asarray(arrays["pixel_area_m2"], dtype=np.float64)
    dndvi = np.asarray(arrays["dNDVI"], dtype=np.float32)
    labels = measure.label(np.asarray(arrays["damage_mask"], dtype=bool), connectivity=2)
    quantized = _quantize_dndvi_for_texture(dndvi)
    lbp_map = local_binary_pattern(quantized, P=8, R=1, method="uniform")
    meta = patches.set_index("patch_id")

    rows: list[dict[str, float | int | str]] = []
    for prop in measure.regionprops(labels):
        sl = prop.slice
        sub = labels[sl] == prop.label
        perimeter_px = float(prop.perimeter)
        centroid_row = min(int(round(prop.centroid[0])), row_area.size - 1)
        px_side_m = float(np.sqrt(row_area[centroid_row]))
        compactness = (
            float(min(1.0, (4.0 * np.pi * prop.area) / (perimeter_px ** 2)))
            if perimeter_px > 0
            else float("nan")
        )
        area_px = int(prop.area)
        area_h = (
            float(meta.loc[prop.label, "patch_area_ha"])
            if prop.label in meta.index and "patch_area_ha" in meta.columns
            else float(area_px * row_area[centroid_row] / 10000.0)
        )
        row: dict[str, float | int | str] = {
            "pair_id": "P6",
            "patch_id": int(prop.label),
            "patch_area_px": area_px,
            "patch_area_ha": area_h,
            "perimeter_px": perimeter_px,
            "perimeter_m": perimeter_px * px_side_m,
            "compactness": compactness,
            "eccentricity": float(prop.eccentricity),
        }
        if prop.label in meta.index:
            for col in ("elongation_ratio", "major_axis_azimuth_deg", "dist_crater_nearest_m"):
                if col in meta.columns:
                    row[col] = float(meta.loc[prop.label, col])
        glcm = graycomatrix(
            quantized[sl],
            distances=[1],
            angles=[0.0, np.pi / 4, np.pi / 2, 3.0 * np.pi / 4.0],
            levels=TEXTURE_LEVELS,
            symmetric=True,
            normed=True,
        )
        for name in GLCM_PROPS:
            row[f"glcm_{name}"] = float(graycoprops(glcm, name).mean())
        lbp_values = lbp_map[sl][sub]
        row["lbp_mean"] = float(lbp_values.mean()) if lbp_values.size else float("nan")
        row["lbp_std"] = float(lbp_values.std()) if lbp_values.size else float("nan")
        rows.append(row)
    return pd.DataFrame(rows)


def patch_shape_texture_summary(attrs: pd.DataFrame) -> pd.DataFrame:
    numeric = [
        "patch_area_ha",
        "perimeter_m",
        "compactness",
        "eccentricity",
        "elongation_ratio",
        *[f"glcm_{name}" for name in GLCM_PROPS],
        "lbp_mean",
        "lbp_std",
    ]
    area = attrs["patch_area_ha"].to_numpy(dtype=np.float64)
    weights = area / area.sum() if area.sum() else np.zeros_like(area)
    rows = []
    for col in numeric:
        if col not in attrs.columns:
            continue
        values = attrs[col].to_numpy(dtype=np.float64)
        finite = values[np.isfinite(values)]
        if finite.size == 0:
            continue
        rows.append(
            {
                "feature": col,
                "count": int(finite.size),
                "mean": float(finite.mean()),
                "median": float(np.median(finite)),
                "p10": float(np.percentile(finite, 10)),
                "p90": float(np.percentile(finite, 90)),
                "min": float(finite.min()),
                "max": float(finite.max()),
                "area_weighted_mean": float(np.nansum(values * weights)),
            }
        )
    return pd.DataFrame(rows)


def segmentation_method_comparison(
    arrays: dict[str, np.ndarray],
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, np.ndarray]]:
    """Compare Otsu (skimage/manual/OpenCV), K-Means 1-D, and adaptive threshold on P6."""
    from utils import segmentation_methods as seg_methods

    dndvi = np.asarray(arrays["dNDVI"], dtype=np.float32)
    vegetation = np.asarray(arrays["veg_mask"], dtype=bool)
    row_area = np.asarray(arrays["pixel_area_m2"], dtype=np.float64)
    methods_df, masks = seg_methods.compare_segmentation_methods(dndvi, vegetation, row_area)
    otsu_impl_df = seg_methods.compare_otsu_implementations(dndvi, vegetation)
    return methods_df, otsu_impl_df, masks


def landsat_summary(tables: dict[str, pd.DataFrame]) -> pd.DataFrame | None:
    """Summarize output/tables/05_landsat_comparison.csv when available."""
    table = tables.get("05_landsat_comparison")
    if table is None or table.empty:
        return None
    df = table.copy()
    before = df.loc[df["period"].astype(str).str.contains("before", case=False)]
    if len(before) == 1 and "ndvi_median" in df.columns:
        base = float(before["ndvi_median"].iloc[0])
        df["ndvi_median_delta_vs_before"] = df["ndvi_median"] - base
    return df


def build_analysis_summary(
    tables: dict[str, pd.DataFrame],
    pair_df: pd.DataFrame,
    threshold_df: pd.DataFrame,
    swir_df: pd.DataFrame,
    gt_count: int,
    threshold_equiv: pd.DataFrame | None = None,
    shape_texture_df: pd.DataFrame | None = None,
    patch_attrs: pd.DataFrame | None = None,
    seg_methods_df: pd.DataFrame | None = None,
    otsu_impl_df: pd.DataFrame | None = None,
) -> pd.DataFrame:
    p6 = pair_df.set_index("pair_id").loc["P6"]
    p7 = pair_df.set_index("pair_id").loc["P7"]
    p6_area = tables["02_vegetation_loss_area_p6"].set_index("radial_zone_name")
    p7_area = tables["02_vegetation_loss_area_p7"].set_index("radial_zone_name")
    rows = []

    def add(section: str, metric: str, value, unit: str = "", note: str = "") -> None:
        if isinstance(value, (float, np.floating)):
            value = round(float(value), 6)
        rows.append({"section": section, "metric": metric, "value": value, "unit": unit, "note": note})

    add("Data", "Jumlah scene", 8, "scene", "8 scene Sentinel-2 L2A")
    add("Data", "Pasangan utama", "P6", "", "6 Sep 2026 → 21 Okt 2026 (45 hari)")
    add("Data", "Pasangan sensitivitas", "P7", "", "22 Agu 2026 → 21 Okt 2026 (60 hari)")
    add("Data", "Piksel area geodesik rata-rata", 99.2542, "m2/piksel", "Bukan 10×10 m")
    add("Data", "Luas AOI", 31500.74, "ha", "315,007 km²")

    add("P6", "Ambang Otsu |dNDVI|", float(p6["threshold_abs_dndvi"]), "dNDVI", "Otsu pada |dNDVI| vegetasi")
    add("P6", "Ambang Otsu signed", float(p6["threshold_signed_dndvi"]), "dNDVI", "Tidak dipakai sebagai ambang loss")
    add("P6", "Luas vegetasi valid", float(p6["vegetation_ha"]), "ha", "NDVI sebelum ≥ 0,30")
    add("P6", "Luas vegetasi terdampak", float(p6["damaged_area_ha"]), "ha", f"{p6['damaged_vegetation_pct']:.2f}% vegetasi valid")
    add("P6", "Jumlah patch", int(p6["patch_count"]), "patch", "Minimal 10 piksel")
    add("P6", "Median luas patch", float(p6["median_patch_ha"]), "ha", "")
    add("P6", "Kerusakan dalam 2 km", float(p6_area.loc["dalam_2km", "damaged_area_ha"]), "ha", f"{p6_area.loc['dalam_2km', 'damaged_vegetation_pct']:.2f}% vegetasi zona")
    add("P6", "Kerusakan annulus 2–3,5 km", float(p6_area.loc["annulus_2_3_5km", "damaged_area_ha"]), "ha", f"{p6_area.loc['annulus_2_3_5km', 'damaged_vegetation_pct']:.2f}% vegetasi zona")
    add("P6", "Kerusakan luar 3,5 km", float(p6_area.loc["luar_3_5km", "damaged_area_ha"]), "ha", f"{p6_area.loc['luar_3_5km', 'damaged_vegetation_pct']:.2f}% vegetasi zona")
    add("P6", "Risk ratio dalam 2 km vs luar", float(p6["risk_ratio_within_2km"]), "", f"CI95 {p6['risk_ratio_ci95_low']:.3f}–{p6['risk_ratio_ci95_high']:.3f}")
    add("P6", "Orientasi R", float(p6["orientation_resultant_ratio"]), "", "Ambang 0,30; makin kecil makin acak")
    add("P6", "Hipotesis radius terbukti", bool(p6["passes_radius_hypothesis"]), "", "Konsentrasi spasial saja tidak cukup")

    add("P7", "Luas vegetasi terdampak", float(p7["damaged_area_ha"]), "ha", f"{p7['damaged_vegetation_pct']:.2f}% vegetasi valid")
    add("P7", "Jumlah patch", int(p7["patch_count"]), "patch", "")
    add("P7", "Kerusakan dalam 2 km", float(p7_area.loc["dalam_2km", "damaged_area_ha"]), "ha", f"{p7_area.loc['dalam_2km', 'damaged_vegetation_pct']:.2f}% vegetasi zona")
    add("P7", "Risk ratio dalam 2 km vs luar", float(p7["risk_ratio_within_2km"]), "", f"CI95 {p7['risk_ratio_ci95_low']:.3f}–{p7['risk_ratio_ci95_high']:.3f}")
    add("P7", "Orientasi R", float(p7["orientation_resultant_ratio"]), "", "Tidak ada orientasi dominan")
    add("P7", "Hipotesis radius terbukti", bool(p7["passes_radius_hypothesis"]), "", "Konsentrasi spasial saja tidak cukup")

    if threshold_equiv is not None:
        p6_same = threshold_equiv.loc[threshold_equiv["scenario"] == "P6 pada ambang P7"].iloc[0]
        p7_row = threshold_equiv.loc[threshold_equiv["scenario"] == "P7 pada ambang P7"].iloc[0]
        add("P6 vs P7", "P6 pada ambang P7", float(p6_same["damaged_area_ha"]), "ha",
            f"{p6_same['patch_count']} patch; ambang {p6_same['threshold_dndvi']:.4f}")
        add("P6 vs P7", "Selisih P7 − P6 pada ambang sama", float(p7_row["p7_minus_p6_same_threshold_ha"]), "ha",
            "Efek skenario/tanggal setelah ambang disamakan")
        add("P6 vs P7", "Selisih P7 − P6 pada ambang masing-masing", float(p7_row["p7_minus_p6_own_threshold_ha"]), "ha",
            "Sebagian besar berasal dari perbedaan ambang Otsu")

    add("Sensitivitas", "Luas minimum pada sweep threshold", float(threshold_df["damaged_area_ha"].min()), "ha", "Ambang tinggi")
    add("Sensitivitas", "Luas maksimum pada sweep threshold", float(threshold_df["damaged_area_ha"].max()), "ha", "Ambang rendah")
    add("Sensitivitas", "Rentang luas P6", f"{threshold_df['damaged_area_ha'].min():.2f}–{threshold_df['damaged_area_ha'].max():.2f}", "ha", "Bergantung ambang; laporkan sebagai rentang")

    usable = swir_df[swir_df["swir_usable_for_interpretation"]]
    add("SWIR", "Scene SWIR layak di r3,5 km (≥30 px valid)", int(len(usable)), "scene",
        ", ".join(usable["scene_date"].astype(str)) if len(usable) else "Tidak ada")
    for date in ("2026-08-22", "2026-09-06", "2026-10-21", "2026-11-30"):
        sub = swir_df[swir_df["scene_date"].astype(str) == date]
        if len(sub):
            row = sub.iloc[0]
            add("SWIR", f"Hot valid {date} (r3,5 km)", int(row["b12_hot_cloud_valid_within_3500m_px"]), "px",
                f"{row['valid_share_within_3500m_pct']:.1f}% dari hot mentah di r3,5 km")
    add("SWIR", "Hot valid 21 Okt 2026 (seluruh AOI)", int(swir_df.loc[swir_df["scene_date"].astype(str) == "2026-10-21", "b12_hot_cloud_valid_px"].sum()), "px",
        "Hanya 11 px di antaranya berada dalam r3,5 km")

    if shape_texture_df is not None and not shape_texture_df.empty:
        st = shape_texture_df.set_index("feature")
        add("Fitur patch P6", "Median compactness", float(st.loc["compactness", "median"]), "",
            "Skala 0–1; 1 = paling kompak (dibatasi maksimum 1)")
        add("Fitur patch P6", "Rata-rata compactness tertimbang luas", float(st.loc["compactness", "area_weighted_mean"]), "",
            "Jauh di bawah mean biasa karena didominasi patch besar")
        add("Fitur patch P6", "Median eccentricity", float(st.loc["eccentricity", "median"]), "",
            "0 = bulat, 1 = memanjang")
        add("Fitur patch P6", "Median perimeter patch", float(st.loc["perimeter_m", "median"]), "m", "")
        add("Fitur patch P6", "Median GLCM homogeneity", float(st.loc["glcm_homogeneity", "median"]), "",
            "GLCM bounding box dNDVI terkuantisasi 32 level")
        add("Fitur patch P6", "Median GLCM contrast", float(st.loc["glcm_contrast", "median"]), "", "")
    if patch_attrs is not None and not patch_attrs.empty:
        add("Fitur patch P6", "Patch compactness ≥ 0,5", f"{100.0 * float((patch_attrs['compactness'] >= 0.5).mean()):.2f}%", "",
            f"{int((patch_attrs['compactness'] >= 0.5).sum())} dari {len(patch_attrs)} patch")
        small = patch_attrs.loc[patch_attrs["patch_area_ha"] < 1.0, "compactness"]
        large = patch_attrs.loc[patch_attrs["patch_area_ha"] >= 1.0, "compactness"]
        add("Fitur patch P6", "Median compactness patch < 1 ha", float(small.median()) if len(small) else None, "",
            f"{len(small)} patch")
        add("Fitur patch P6", "Median compactness patch ≥ 1 ha", float(large.median()) if len(large) else None, "",
            f"{len(large)} patch")
        add("Fitur patch P6", "Spearman compactness vs eccentricity",
            float(patch_attrs[["compactness", "eccentricity"]].corr(method="spearman").iloc[0, 1]), "",
            "Kedua fitur mengukur aspek bentuk berbeda")

    if seg_methods_df is not None and not seg_methods_df.empty:
        km = seg_methods_df.loc[seg_methods_df["method"].str.startswith("K-Means")].iloc[0]
        adp = seg_methods_df.loc[seg_methods_df["method"].str.startswith("Adaptive")].iloc[0]
        add("Segmentasi", "K-Means 1-D (k=2) luas", float(km["damaged_area_ha"]), "ha",
            f"{int(km['object_count'])} objek; IoU vs Otsu {km['iou_vs_otsu']:.3f}; Dice {km['dice_vs_otsu']:.3f}")
        add("Segmentasi", "Adaptive threshold luas", float(adp["damaged_area_ha"]), "ha",
            f"{int(adp['object_count'])} objek; IoU vs Otsu {adp['iou_vs_otsu']:.3f}; Dice {adp['dice_vs_otsu']:.3f}")
    if otsu_impl_df is not None and not otsu_impl_df.empty:
        cv = otsu_impl_df.loc[otsu_impl_df["method"].str.startswith("cv2")].iloc[0]
        add("Segmentasi", "Selisih ambang Otsu OpenCV uint8 vs skimage", float(cv["diff_vs_skimage"]), "dNDVI",
            f"IoU {cv['iou_vs_skimage']:.3f}; Otsu manual identik dengan skimage")

    add("Evaluasi", "Jumlah titik ground truth", gt_count, "titik", "Terstratifikasi; label manual belum diisi")
    add("Evaluasi", "Metrik akurasi", "belum tersedia", "", "Menunggu label manual 0/1/2")
    return pd.DataFrame(rows)


def sample_ground_truth(
    arrays: dict[str, np.ndarray],
    grid: dict[str, np.ndarray | float],
    n_per_zone: int = 33,
    n_damage: int = 30,
    n_veg: int = 21,
    seed: int = 42,
) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    valid = arrays["valid_pair_p6"].astype(bool)
    damage = arrays["damage_mask"].astype(bool)
    vegetation = arrays["veg_mask"].astype(bool)
    distance = np.asarray(grid["distance"])
    bearing = np.asarray(grid["bearing"])
    lon = np.asarray(grid["lon"])
    lat = np.asarray(grid["lat"])
    dndvi = arrays["dNDVI"]
    ndvi_before = arrays["NDVI_before"]
    ndvi_after = arrays["NDVI_after"]

    zones = {
        "dalam_2km": distance <= 2000.0,
        "annulus_2_3_5km": (distance > 2000.0) & (distance <= 3500.0),
        "luar_3_5km": distance > 3500.0,
    }
    chosen: list[tuple[int, int, str]] = []
    used: set[tuple[int, int]] = set()

    for zone_name, zone in zones.items():
        candidates = np.flatnonzero(valid & zone)
        take = min(n_per_zone, candidates.size)
        picks = rng.choice(candidates, size=take, replace=False)
        for index in picks:
            row, col = np.unravel_index(int(index), valid.shape)
            chosen.append((row, col, f"random_valid::{zone_name}"))
            used.add((row, col))

    for stratum, mask, n in (
        ("damage_enriched", damage, n_damage),
        ("vegetation_non_damage", vegetation & ~damage, n_veg),
    ):
        candidates = np.array(
            [index for index in np.flatnonzero(mask) if tuple(np.unravel_index(int(index), valid.shape)) not in used],
            dtype=np.int64,
        )
        take = min(n, candidates.size)
        picks = rng.choice(candidates, size=take, replace=False) if take else np.array([], dtype=np.int64)
        for index in picks:
            row, col = np.unravel_index(int(index), valid.shape)
            chosen.append((row, col, stratum))
            used.add((row, col))

    rows = []
    for i, (row, col, stratum) in enumerate(chosen, start=1):
        rows.append(
            {
                "sample_id": f"S{i:03d}",
                "stratum": stratum,
                "row": int(row),
                "col": int(col),
                "longitude_deg": float(lon[row, col]),
                "latitude_deg": float(lat[row, col]),
                "distance_crater_m": float(distance[row, col]),
                "bearing_deg": float(bearing[row, col]),
                "bearing_sector": str(sector_name(np.array([bearing[row, col]]))[0]),
                "ndvi_before": float(ndvi_before[row, col]),
                "ndvi_after": float(ndvi_after[row, col]),
                "dndvi_before_minus_after": float(dndvi[row, col]),
                "predicted_damage": int(damage[row, col]),
                "suggested_class": 1 if damage[row, col] else 0,
                "label": "",
                "confidence": "",
                "labeler": "",
                "notes": "",
            }
        )
    return pd.DataFrame(rows)


def plot_threshold_sensitivity(df: pd.DataFrame, out_path: Path) -> Path:
    fig, ax1 = plt.subplots(figsize=(9, 5.2))
    ax1.plot(df["threshold_dndvi"], df["damaged_area_ha"], color=DAMAGE_COLOR, marker="o", lw=2)
    otsu = df[df["is_otsu"]].iloc[0]
    ax1.axvline(otsu["threshold_dndvi"], color="black", ls="--", lw=1)
    ax1.scatter([otsu["threshold_dndvi"]], [otsu["damaged_area_ha"]], color="black", zorder=5)
    ax1.annotate(
        f"Otsu = {otsu['threshold_dndvi']:.4f}\n{otsu['damaged_area_ha']:.1f} ha",
        xy=(otsu["threshold_dndvi"], otsu["damaged_area_ha"]),
        xytext=(12, 18),
        textcoords="offset points",
        arrowprops=dict(arrowstyle="->", color="black", lw=1),
        fontsize=9,
    )
    ax1.set_xlabel("Ambang dNDVI (NDVI sebelum − sesudah)")
    ax1.set_ylabel("Luas terdampak (ha)", color=DAMAGE_COLOR)
    ax1.tick_params(axis="y", labelcolor=DAMAGE_COLOR)
    ax1.grid(alpha=0.25)

    ax2 = ax1.twinx()
    ax2.plot(df["threshold_dndvi"], df["patch_count"], color="#1F77B4", marker="s", lw=1.5, alpha=0.8)
    ax2.set_ylabel("Jumlah patch", color="#1F77B4")
    ax2.tick_params(axis="y", labelcolor="#1F77B4")

    fig.suptitle("Sensitivitas ambang dNDVI — P6 (6 Sep → 21 Okt 2026)", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out_path


def plot_patch_size_distribution(p6: pd.DataFrame, p7: pd.DataFrame, out_path: Path) -> Path:
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    for ax, df, label, color in (
        (axes[0], p6, "P6", "#4C72B0"),
        (axes[0], p7, "P7", "#DD8452"),
    ):
        ax.hist(np.log10(df["patch_area_ha"].clip(lower=1e-4)), bins=35, alpha=0.5, label=label, color=color)
    axes[0].set_xlabel("log10 luas patch (ha)")
    axes[0].set_ylabel("Jumlah patch")
    axes[0].set_title("Distribusi ukuran patch")
    axes[0].legend()
    axes[0].grid(alpha=0.25)

    for df, label, color in ((p6, "P6", "#4C72B0"), (p7, "P7", "#DD8452")):
        area = df["patch_area_ha"].sort_values(ascending=False).to_numpy()
        share = np.cumsum(area) / area.sum()
        x = 100.0 * np.arange(1, len(area) + 1) / len(area)
        axes[1].plot(x, 100.0 * share, label=label, color=color, lw=2)
    axes[1].set_xlabel("Persentase jumlah patch terbesar (%)")
    axes[1].set_ylabel("Persentase luas terdampak (%)")
    axes[1].set_title("Konsentrasi luas pada patch besar")
    axes[1].set_ylim(0, 102)
    axes[1].legend()
    axes[1].grid(alpha=0.25)
    fig.suptitle("Ukuran patch kerusakan vegetasi", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out_path


def plot_distance_bearing(
    zone_df: pd.DataFrame,
    sector_df: pd.DataFrame,
    out_path: Path,
) -> Path:
    fig = plt.figure(figsize=(12, 5))
    ax1 = fig.add_subplot(1, 2, 1)
    order = ["dalam_2km", "annulus_2_3_5km", "luar_3_5km"]
    labels = ["≤ 2 km", "2–3,5 km", "> 3,5 km"]
    width = 0.36
    x = np.arange(len(order))
    for offset, pair, color in ((-width / 2, "P6", "#4C72B0"), (width / 2, "P7", "#DD8452")):
        values = [
            zone_df[(zone_df["pair_id"] == pair) & (zone_df["radial_zone_name"] == zone)]["damaged_vegetation_pct"].iloc[0]
            for zone in order
        ]
        ax1.bar(x + offset, values, width=width, label=pair, color=color)
    ax1.set_xticks(x, labels)
    ax1.set_ylabel("Vegetasi terdampak dalam zona (%)")
    ax1.set_title("Intensitas kerusakan per zona jarak")
    ax1.legend()
    ax1.grid(axis="y", alpha=0.25)

    ax2 = fig.add_subplot(1, 2, 2, projection="polar")
    for pair, color in (("P6", "#4C72B0"), ("P7", "#DD8452")):
        sub = sector_df[sector_df["pair_id"] == pair].set_index("sector").reindex(SECTORS)
        values = sub["patch_area_ha"].to_numpy()
        angles = SECTOR_ANGLES
        ax2.bar(angles, values, width=np.deg2rad(40), alpha=0.55, label=pair, color=color)
    ax2.set_theta_zero_location("N")
    ax2.set_theta_direction(-1)
    ax2.set_xticks(SECTOR_ANGLES)
    ax2.set_xticklabels(SECTORS)
    ax2.set_title("Luas patch per arah dari kawah")
    ax2.legend(loc="upper right", bbox_to_anchor=(1.25, 1.1))
    fig.suptitle("Distribusi spasial kerusakan vegetasi", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out_path


def plot_swir_validity(df: pd.DataFrame, out_path: Path) -> Path:
    df = df.sort_values("scene_date").reset_index(drop=True)
    x = np.arange(len(df))
    fig, axes = plt.subplots(2, 1, figsize=(12, 7), sharex=True)

    ax = axes[0]
    ax.bar(x, df["b12_hot_raw_px"], color="#B0B0B0", label="Hot mentah")
    ax.set_yscale("log")
    ax.set_ylabel("Hot mentah (px, skala log)")
    ax.set_title("Validitas sinyal SWIR terhadap mask awan")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="upper left")
    ax2 = ax.twinx()
    ax2.plot(x, df["b12_hot_cloud_labeled_pct"], color="black", marker="o", lw=1.5,
             label="Hot berlabel awan")
    ax2.set_ylabel("Hot berlabel awan (%)")
    ax2.set_ylim(0, 108)
    ax2.legend(loc="upper right")
    for i, row in df.iterrows():
        ax2.annotate(f"{row['b12_hot_cloud_labeled_pct']:.0f}%",
                     (i, row["b12_hot_cloud_labeled_pct"]),
                     textcoords="offset points", xytext=(0, 8), ha="center", fontsize=8)

    ax = axes[1]
    colors = ["#D62728" if usable else "#F4A6A6" for usable in df["swir_usable_for_interpretation"]]
    ax.bar(x, df["b12_hot_cloud_valid_px"], color=colors, label="Hot valid (seluruh AOI)")
    ax.bar(x, df["b12_hot_cloud_valid_within_3500m_px"], color="#8B0000",
           alpha=0.75, label="Hot valid di r3,5 km")
    for i, row in df.iterrows():
        if row["b12_hot_cloud_valid_px"] > 0:
            ax.annotate(f"{int(row['b12_hot_cloud_valid_px'])}", (i, row["b12_hot_cloud_valid_px"]),
                        textcoords="offset points", xytext=(0, 5), ha="center", fontsize=8)
    ax.set_xticks(x, df["scene_date"], rotation=45, ha="right")
    ax.set_ylabel("Hot valid setelah mask awan (px)")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="upper left")

    fig.tight_layout()
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out_path


def plot_pif_rmse(tables: dict[str, pd.DataFrame], out_path: Path) -> Path:
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True)
    for ax, pair, color in ((axes[0], "P6", "#4C72B0"), (axes[1], "P7", "#DD8452")):
        df = tables[f"02_pif_normalization_{pair.lower()}"]
        x = np.arange(len(df))
        width = 0.38
        ax.bar(x - width / 2, df["rmse_before_normalization"], width, label="Sebelum", color="#B0B0B0")
        ax.bar(x + width / 2, df["rmse_after_normalization"], width, label="Sesudah", color=color)
        ax.set_xticks(x, df["band_id"])
        ax.set_title(f"{pair} — RMSE PIF per kanal")
        ax.set_ylabel("RMSE reflektans")
        ax.grid(axis="y", alpha=0.25)
        ax.legend()
    fig.tight_layout()
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out_path


def plot_ground_truth_map(
    arrays: dict[str, np.ndarray],
    grid: dict[str, np.ndarray | float],
    samples: pd.DataFrame,
    out_path: Path,
) -> Path:
    damage = arrays["damage_mask"].astype(bool)
    vegetation = arrays["veg_mask"].astype(bool)
    valid = arrays["valid_pair_p6"].astype(bool)
    rgb = np.ones((*damage.shape, 3), dtype=np.float32)
    rgb[valid] = (0.92, 0.92, 0.92)
    rgb[vegetation] = (0.80, 0.92, 0.80)
    rgb[damage] = (0.85, 0.10, 0.10)

    extent = [
        float(arrays["bounds"][0]),
        float(arrays["bounds"][2]),
        float(arrays["bounds"][1]),
        float(arrays["bounds"][3]),
    ]
    fig, ax = plt.subplots(figsize=(9, 8))
    ax.imshow(rgb, extent=extent, origin="upper")
    style = {
        "random_valid::dalam_2km": ("o", "#1F77B4", "Acak valid ≤2 km"),
        "random_valid::annulus_2_3_5km": ("o", "#17BECF", "Acak valid 2–3,5 km"),
        "random_valid::luar_3_5km": ("o", "#2CA02C", "Acak valid >3,5 km"),
        "damage_enriched": ("^", "#FF7F0E", "Pengayaan kerusakan"),
        "vegetation_non_damage": ("s", "#9467BD", "Vegetasi tanpa kerusakan"),
    }
    for stratum, (marker, color, label) in style.items():
        sub = samples[samples["stratum"] == stratum]
        if len(sub):
            ax.scatter(sub["longitude_deg"], sub["latitude_deg"], s=30, marker=marker,
                       c=color, edgecolors="black", linewidths=0.4, label=label, zorder=3)
    ax.scatter([float(grid["crater_lon"])], [float(grid["crater_lat"])], marker="*", s=260,
               c="gold", edgecolors="black", linewidths=0.8, label="Kawah", zorder=4)
    ax.set_xlabel("Bujur")
    ax.set_ylabel("Lintang")
    ax.set_title("Titik ground truth terstratifikasi — P6")
    ax.legend(loc="lower left", fontsize=8, framealpha=0.9)
    ax.set_aspect("equal")
    fig.tight_layout()
    fig.savefig(out_path, dpi=220, bbox_inches="tight")
    plt.close(fig)
    return out_path


def _binary_scores(y_true: np.ndarray, y_pred: np.ndarray) -> dict[str, float]:
    tp = int(((y_true == 1) & (y_pred == 1)).sum())
    tn = int(((y_true == 0) & (y_pred == 0)).sum())
    fp = int(((y_true == 0) & (y_pred == 1)).sum())
    fn = int(((y_true == 1) & (y_pred == 0)).sum())
    precision = tp / (tp + fp) if tp + fp else np.nan
    recall = tp / (tp + fn) if tp + fn else np.nan
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else np.nan
    iou = tp / (tp + fp + fn) if tp + fp + fn else np.nan
    accuracy = (tp + tn) / len(y_true) if len(y_true) else np.nan
    return {
        "tp": tp,
        "tn": tn,
        "fp": fp,
        "fn": fn,
        "precision": precision,
        "recall": recall,
        "f1": f1,
        "iou": iou,
        "overall_accuracy": accuracy,
        "balanced_accuracy": 0.5 * (recall + tn / (tn + fp)) if tn + fp else np.nan,
    }


def _binary_metric_row(df: pd.DataFrame, sample_set: str) -> dict[str, float | int | str] | None:
    binary = df[df["label"].isin([0, 1])].copy()
    if binary.empty:
        return None
    y_true = binary["label"].astype(int).to_numpy()
    y_pred = binary["predicted_damage"].astype(int).to_numpy()
    point = _binary_scores(y_true, y_pred)
    row: dict[str, float | int | str] = {
        "sample_set": sample_set,
        "n_labeled_binary": len(binary),
        "n_uncertain_excluded": int((df["label"] == 2).sum()),
        **point,
    }

    # Interval kepercayaan bootstrap persentil. Dengan jumlah titik positif
    # yang sedikit, intervalnya sengaja lebar dan harus dilaporkan bersama
    # estimasi titik.
    rng = np.random.default_rng(42)
    boot: dict[str, list[float]] = {
        key: [] for key in ("precision", "recall", "f1", "iou", "overall_accuracy", "balanced_accuracy")
    }
    n = len(binary)
    for _ in range(2000):
        index = rng.integers(0, n, n)
        scores = _binary_scores(y_true[index], y_pred[index])
        for key in boot:
            boot[key].append(float(scores[key]))
    for key, values in boot.items():
        finite = np.asarray([v for v in values if np.isfinite(v)], dtype=float)
        if finite.size:
            row[f"{key}_ci95_low"] = float(np.percentile(finite, 2.5))
            row[f"{key}_ci95_high"] = float(np.percentile(finite, 97.5))
        else:
            row[f"{key}_ci95_low"] = np.nan
            row[f"{key}_ci95_high"] = np.nan
    return row


def evaluate_ground_truth(samples: pd.DataFrame, out_dir: Path) -> tuple[pd.DataFrame | None, Path | None]:
    df = samples.copy()
    df["label"] = pd.to_numeric(df["label"], errors="coerce")
    labeled = df[df["label"].isin([0, 1, 2])].copy()
    if labeled.empty:
        return None, None

    random = labeled[labeled["stratum"].astype(str).str.startswith("random_valid")]
    subsets: list[tuple[str, pd.DataFrame]] = []
    if not random.empty:
        subsets.append(("random_valid (tidak bias)", random))
    subsets.append(("semua_berlabel (termasuk pengayaan)", labeled))

    rows = []
    for name, subset in subsets:
        row = _binary_metric_row(subset, name)
        if row is not None:
            rows.append(row)
    if not rows:
        return None, None
    metrics = pd.DataFrame(rows)
    metrics.to_csv(out_dir / "12_ground_truth_evaluation.csv", index=False)

    cm_source = random if not random.empty else labeled
    binary = cm_source[cm_source["label"].isin([0, 1])]
    if binary.empty:
        return metrics, None
    y_true = binary["label"].astype(int).to_numpy()
    y_pred = binary["predicted_damage"].astype(int).to_numpy()
    tn = int(((y_true == 0) & (y_pred == 0)).sum())
    fp = int(((y_true == 0) & (y_pred == 1)).sum())
    fn = int(((y_true == 1) & (y_pred == 0)).sum())
    tp = int(((y_true == 1) & (y_pred == 1)).sum())
    cm = np.array([[tn, fp], [fn, tp]], dtype=int)
    fig, ax = plt.subplots(figsize=(5.2, 4.4))
    im = ax.imshow(cm, cmap="Blues")
    ax.set_xticks([0, 1], ["Prediksi 0", "Prediksi 1"])
    ax.set_yticks([0, 1], ["Aktual 0", "Aktual 1"])
    for i in range(2):
        for j in range(2):
            ax.text(j, i, str(cm[i, j]), ha="center", va="center", fontsize=14,
                    color="white" if cm[i, j] > cm.max() / 2 else "black")
    ax.set_title("Matriks konfusi — ground truth")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    fig.tight_layout()
    cm_path = out_dir / "07_ground_truth_confusion_matrix.png"
    fig.savefig(cm_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return metrics, cm_path


def plot_patch_shape_texture(attrs: pd.DataFrame, out_path: Path) -> Path:
    area = attrs["patch_area_ha"].to_numpy(dtype=np.float64)
    log_area = np.log10(np.clip(area, 1e-4, None))
    small = area < 1.0
    large = ~small
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.8))

    for ax, col, ylabel, title in (
        (axes[0, 0], "compactness", "Compactness (0–1)", "Compactness vs luas patch"),
        (axes[0, 1], "eccentricity", "Eccentricity (0–1)", "Eccentricity vs luas patch"),
    ):
        ax.scatter(log_area[small], attrs[col].to_numpy()[small], s=12, alpha=0.45,
                   color="#4C72B0", label=f"< 1 ha (n={int(small.sum())})")
        ax.scatter(log_area[large], attrs[col].to_numpy()[large], s=26, alpha=0.85,
                   color="#DD8452", label=f"≥ 1 ha (n={int(large.sum())})")
        ax.set_xlabel("log10 luas patch (ha)")
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8)

    ax = axes[1, 0]
    bins = np.linspace(0.0, 1.0, 26)
    ax.hist(attrs.loc[small, "compactness"], bins=bins, density=True, histtype="stepfilled",
            alpha=0.45, color="#4C72B0", label="< 1 ha")
    ax.hist(attrs.loc[large, "compactness"], bins=bins, density=True, histtype="stepfilled",
            alpha=0.45, color="#DD8452", label="≥ 1 ha")
    ax.set_xlabel("Compactness")
    ax.set_ylabel("Kepadatan")
    ax.set_title("Distribusi compactness per kelompok ukuran")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)

    ax = axes[1, 1]
    x = np.arange(2)
    width = 0.36
    unweighted = [
        float(attrs["compactness"].mean()),
        float(attrs["eccentricity"].mean()),
    ]
    area_weights = area / area.sum() if area.sum() else np.zeros_like(area)
    weighted = [
        float(np.nansum(attrs["compactness"].to_numpy(dtype=np.float64) * area_weights)),
        float(np.nansum(attrs["eccentricity"].to_numpy(dtype=np.float64) * area_weights)),
    ]
    b1 = ax.bar(x - width / 2, unweighted, width, color="#4C72B0", label="Rata-rata biasa")
    b2 = ax.bar(x + width / 2, weighted, width, color="#DD8452", label="Rata-rata tertimbang luas")
    for bars in (b1, b2):
        for bar in bars:
            ax.annotate(f"{bar.get_height():.3f}", (bar.get_x() + bar.get_width() / 2.0, bar.get_height()),
                        textcoords="offset points", xytext=(0, 4), ha="center", fontsize=8)
    ax.set_xticks(x, ["Compactness", "Eccentricity"])
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("Nilai rata-rata")
    ax.set_title("Rata-rata biasa vs tertimbang luas")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=8)

    fig.suptitle("Fitur bentuk patch kerusakan vegetasi — P6 (821 patch)", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out_path


def plot_segmentation_method_comparison(
    methods_df: pd.DataFrame,
    otsu_impl_df: pd.DataFrame,
    out_path: Path,
) -> Path:
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.2))
    colors = ["#D62728", "#1F77B4", "#FF7F0E"]

    ax = axes[0]
    labels = ["Otsu", "K-Means 1-D", "Adaptive"]
    areas = methods_df["damaged_area_ha"].to_numpy(dtype=np.float64)
    bars = ax.bar(labels, areas, color=colors, width=0.55)
    for bar, (_, row) in zip(bars, methods_df.iterrows()):
        ax.annotate(
            f"{row['damaged_area_ha']:.1f} ha\n{int(row['object_count'])} objek\nIoU {row['iou_vs_otsu']:.3f}",
            (bar.get_x() + bar.get_width() / 2.0, bar.get_height()),
            textcoords="offset points", xytext=(0, 4), ha="center", va="bottom", fontsize=8,
        )
    ax.set_ylabel("Luas terdampak (ha)")
    ax.set_ylim(0, areas.max() * 1.32 if areas.max() > 0 else 1.0)
    ax.set_title("Luas kerusakan per metode segmentasi (P6)")
    ax.grid(axis="y", alpha=0.25)

    ax = axes[1]
    impl_labels = ["skimage", "Otsu manual", "OpenCV uint8"]
    thresholds = otsu_impl_df["threshold_abs_dndvi"].to_numpy(dtype=np.float64)
    bars = ax.bar(impl_labels, thresholds, color=["#4C72B0", "#55A868", "#C44E52"], width=0.55)
    for bar, (_, row) in zip(bars, otsu_impl_df.iterrows()):
        ax.annotate(
            f"{row['threshold_abs_dndvi']:.6f}\nIoU {row['iou_vs_skimage']:.3f}",
            (bar.get_x() + bar.get_width() / 2.0, bar.get_height()),
            textcoords="offset points", xytext=(0, 4), ha="center", va="bottom", fontsize=8,
        )
    lo = max(0.0, thresholds.min() - 0.004)
    hi = thresholds.max() + 0.004
    ax.set_ylim(lo, hi)
    ax.set_ylabel("Ambang Otsu |dNDVI|")
    ax.set_title("Kesetaraan implementasi Otsu")
    ax.grid(axis="y", alpha=0.25)

    fig.suptitle("Perbandingan metode segmentasi kerusakan vegetasi — P6", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out_path


def run_all(write: bool = True) -> dict[str, object]:
    ensure_dirs()
    arrays = load_arrays()
    tables = load_tables()
    grid = grid_geometry(arrays)

    threshold_df = threshold_sensitivity(arrays)
    morph_df = morphology_sensitivity(arrays)
    min_area_df = min_area_sensitivity(arrays)
    threshold_equiv = threshold_equivalence(arrays, tables)
    pair_df = pair_comparison(tables)
    zone_p6 = distance_zone_summary(tables["02_vegetation_loss_area_p6"], grid, arrays, "P6")
    zone_p7 = distance_zone_summary(tables["02_vegetation_loss_area_p7"], grid, arrays, "P7")
    zone_df = pd.concat([zone_p6, zone_p7], ignore_index=True)
    sector_p6 = bearing_sector_summary(
        tables["03_damage_patches_p6"], "P6", float(grid["crater_lat"]), float(grid["crater_lon"])
    )
    sector_p7 = bearing_sector_summary(
        tables["03_damage_patches_p7"], "P7", float(grid["crater_lat"]), float(grid["crater_lon"])
    )
    sector_df = pd.concat([sector_p6, sector_p7], ignore_index=True)
    patch_summary_df = pd.DataFrame(
        [
            patch_size_summary(tables["03_damage_patches_p6"], "P6"),
            patch_size_summary(tables["03_damage_patches_p7"], "P7"),
        ]
    )
    swir_df = swir_validity_summary(tables["04_swir_anomalies_per_date"])
    pif_df = pd.DataFrame(
        [
            pif_summary(tables["02_pif_normalization_p6"], "P6"),
            pif_summary(tables["02_pif_normalization_p7"], "P7"),
        ]
    )
    samples = sample_ground_truth(arrays, grid)
    patch_attrs = extended_patch_attributes(arrays, tables["03_damage_patches_p6"])
    shape_texture_df = patch_shape_texture_summary(patch_attrs)
    seg_methods_df, otsu_impl_df, _seg_masks = segmentation_method_comparison(arrays)
    landsat_df = landsat_summary(tables)
    summary_df = build_analysis_summary(
        tables, pair_df, threshold_df, swir_df, len(samples), threshold_equiv,
        shape_texture_df=shape_texture_df,
        patch_attrs=patch_attrs,
        seg_methods_df=seg_methods_df,
        otsu_impl_df=otsu_impl_df,
    )

    paths: dict[str, Path] = {}
    if write:
        summary_df.to_csv(ANALYSIS_TABLES / "01_analysis_summary.csv", index=False)
        pair_df.to_csv(ANALYSIS_TABLES / "02_pair_comparison.csv", index=False)
        threshold_df.to_csv(ANALYSIS_TABLES / "03_threshold_sensitivity_p6.csv", index=False)
        threshold_equiv.to_csv(ANALYSIS_TABLES / "03b_threshold_equivalence.csv", index=False)
        morph_df.to_csv(ANALYSIS_TABLES / "04_morphology_sensitivity_p6.csv", index=False)
        min_area_df.to_csv(ANALYSIS_TABLES / "05_min_area_sensitivity_p6.csv", index=False)
        patch_summary_df.to_csv(ANALYSIS_TABLES / "06_patch_size_summary.csv", index=False)
        sector_df.to_csv(ANALYSIS_TABLES / "07_bearing_sector_summary.csv", index=False)
        zone_df.to_csv(ANALYSIS_TABLES / "08_distance_zone_summary.csv", index=False)
        swir_df.to_csv(ANALYSIS_TABLES / "09_swir_validity_summary.csv", index=False)
        pif_df.to_csv(ANALYSIS_TABLES / "10_pif_summary.csv", index=False)
        samples.to_csv(ANALYSIS_TABLES / "11_ground_truth_samples.csv", index=False)
        patch_attrs.to_csv(ANALYSIS_TABLES / "13_patch_attributes_p6.csv", index=False)
        shape_texture_df.to_csv(ANALYSIS_TABLES / "14_patch_shape_texture_summary_p6.csv", index=False)
        seg_methods_df.to_csv(ANALYSIS_TABLES / "15_segmentation_method_comparison_p6.csv", index=False)
        otsu_impl_df.to_csv(ANALYSIS_TABLES / "16_otsu_implementation_equivalence_p6.csv", index=False)
        if landsat_df is not None:
            landsat_df.to_csv(ANALYSIS_TABLES / "17_landsat_comparison_summary.csv", index=False)
        paths["threshold"] = plot_threshold_sensitivity(threshold_df, ANALYSIS_FIGURES / "01_threshold_sensitivity.png")
        paths["patch_size"] = plot_patch_size_distribution(
            tables["03_damage_patches_p6"], tables["03_damage_patches_p7"],
            ANALYSIS_FIGURES / "02_patch_size_distribution.png",
        )
        paths["distance_bearing"] = plot_distance_bearing(zone_df, sector_df, ANALYSIS_FIGURES / "03_distance_bearing_summary.png")
        paths["swir"] = plot_swir_validity(swir_df, ANALYSIS_FIGURES / "04_swir_validity.png")
        paths["pif"] = plot_pif_rmse(tables, ANALYSIS_FIGURES / "05_pif_rmse.png")
        paths["gt_map"] = plot_ground_truth_map(arrays, grid, samples, ANALYSIS_FIGURES / "06_ground_truth_sample_map.png")
        paths["patch_shape_texture"] = plot_patch_shape_texture(patch_attrs, ANALYSIS_FIGURES / "08_patch_shape_texture.png")
        paths["segmentation_methods"] = plot_segmentation_method_comparison(
            seg_methods_df, otsu_impl_df, ANALYSIS_FIGURES / "09_segmentation_method_comparison.png"
        )
        metrics, cm_path = evaluate_ground_truth(samples, ANALYSIS_TABLES)
        if metrics is not None:
            paths["gt_metrics"] = ANALYSIS_TABLES / "12_ground_truth_evaluation.csv"
            if cm_path:
                paths["gt_cm"] = cm_path
    return {
        "arrays": arrays,
        "tables": tables,
        "grid": grid,
        "threshold": threshold_df,
        "threshold_equivalence": threshold_equiv,
        "morphology": morph_df,
        "min_area": min_area_df,
        "pair": pair_df,
        "zones": zone_df,
        "sectors": sector_df,
        "patch_summary": patch_summary_df,
        "swir": swir_df,
        "pif": pif_df,
        "samples": samples,
        "summary": summary_df,
        "patch_attributes": patch_attrs,
        "shape_texture": shape_texture_df,
        "segmentation_methods": seg_methods_df,
        "otsu_implementations": otsu_impl_df,
        "landsat": landsat_df,
        "paths": paths,
    }


if __name__ == "__main__":
    result = run_all(write=True)
    print("Analisis ditulis ke", ANALYSIS_DIR)
    print("Jumlah baris ringkasan:", len(result["summary"]))
    print("Jumlah titik ground truth:", len(result["samples"]))
    print(result["summary"][["section", "metric", "value", "unit"]].to_string(index=False).encode("ascii", "replace").decode("ascii"))
