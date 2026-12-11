"""Quantitative summary, dataset tables, and final NPZ export."""

from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np
import pandas as pd

from .config import CFG
from .vegetation import PairAnalysis

LEGACY_ROOT_FILES = (
    "sentinel2_scl_summary.csv", "statictics_channel.csv",
    "statistik_awan_scene.csv", "pasangan_valid.csv",
    "pif_normalization_stats.csv", "valid_pair_summary.csv",
    "otsu_dndvi.csv", "luas_vegetasi_terdampak.csv",
    "patch_kerusakan.csv", "hipotesis_radius.csv", "ringkasan_geometri_patch.csv",
    "swir_anomali_per_tanggal.csv", "swir_jarak_arah.csv", "swir_klaster.csv",
    "verifikasi_scl_hot_pixel.csv", "ringkasan_kuantitatif.csv",
)


def purge_legacy_outputs() -> None:
    """Remove flat legacy artifacts from the output folder and repository root."""
    for child in CFG.OUTPUT_DIR.iterdir():
        if child.is_file():
            child.unlink()
    legacy_statistics = CFG.OUTPUT_DIR / "statistics"
    if legacy_statistics.exists():
        shutil.rmtree(legacy_statistics)
    for name in LEGACY_ROOT_FILES:
        (CFG.ROOT / name).unlink(missing_ok=True)


def write_dataset_tables(statistics: pd.DataFrame, scl_summary: pd.DataFrame) -> None:
    """Write the Stage 0 channel statistics and SCL audit tables."""
    statistics.to_csv(CFG.TABLES_DIR / "00_channel_statistics.csv", index=False)
    scl_summary.to_csv(CFG.TABLES_DIR / "00_scene_scl_summary.csv", index=False)


def write_audit_tables(cloud_table: pd.DataFrame, pair_table: pd.DataFrame) -> None:
    """Write the Stage 1 scene-cloud and pair-gate tables."""
    cloud_table.to_csv(CFG.TABLES_DIR / "01_scene_cloud_audit.csv", index=False)
    pair_table.to_csv(CFG.TABLES_DIR / "01_comparison_pairs_gate.csv", index=False)


def build_summary(
    pair_results: dict[str, PairAnalysis],
    swir_rows: pd.DataFrame,
    row_area_m2: np.ndarray,
    analysis_pairs: dict[str, tuple[str, str]],
) -> pd.DataFrame:
    """Build the long-form quantitative summary in its established row order."""
    rows: list[dict] = []

    def add(metric: str, value, unit: str = "", note: str = "") -> None:
        rows.append(dict(metric=metric, value=value, unit=unit, notes=note))

    add("Jumlah scene", len(CFG.SCENES), "scene", "8 folder final di datasets/")
    add("Pasangan lulus gate cloud 20% r3,5 km", ", ".join(analysis_pairs), "", "P6 utama; P7 sensitivitas")
    add("Piksel area geodesik rata-rata", round(float(row_area_m2.mean()), 4), "m2/piksel", "Bukan 10x10 m")
    add("Luas AOI", round(float(row_area_m2.sum() * CFG.SHAPE[1] / 10000.0), 2), "ha", "315,007 km2")

    for pair_id in ("P6", "P7"):
        result = pair_results[pair_id]
        otsu = result.otsu_row
        add(f"{pair_id} Otsu threshold", round(otsu["otsu_threshold_abs_dndvi"], 6), "dNDVI",
            f"efektif {otsu['otsu_threshold_effective_dndvi']:.6f}")
        add(f"{pair_id} luas vegetasi terdampak", round(otsu["damaged_area_ha"], 2), "ha",
            f"{otsu['damaged_px']:,} px; {otsu['damaged_vegetation_pct']:.2f}% vegetasi valid")
        for zone in result.area_rows:
            add(f"{pair_id} kerusakan zona {zone['radial_zone_name']}", round(zone["damaged_area_ha"], 2), "ha",
                f"{zone['damaged_px']:,} px; {zone['damaged_vegetation_pct']:.2f}% vegetasi zona")
        geometry = result.geo_row
        add(f"{pair_id} jumlah patch", geometry["patch_count"], "patch", f"min {CFG.MIN_PATCH_PX} px")
        add(f"{pair_id} elongasi >= 1,5", round(geometry["elongated_patch_share"], 4), "fraksi",
            f"median elongasi {geometry['elongation_median_ratio']:.3f}")
        add(f"{pair_id} orientasi R", round(geometry["major_axis_azimuth_resultant_ratio"], 4), "",
            f"mean azimut {geometry['major_axis_azimuth_mean_deg']:.1f} deg")
        hypothesis = result.hypo_row
        add(f"{pair_id} p-value dalam 2 km vs luar", hypothesis["p_value_within_2000m_vs_outside"], "p",
            hypothesis["test_type_within_2000m_vs_outside"])
        ratio = hypothesis["risk_ratio_within_2000m_vs_outside"]
        add(f"{pair_id} risk ratio dalam 2 km vs luar",
            round(ratio, 4) if np.isfinite(ratio) else ratio, "",
            f"CI {hypothesis['risk_ratio_ci95_low']:.3f}-{hypothesis['risk_ratio_ci95_high']:.3f}"
            if np.isfinite(hypothesis["risk_ratio_ci95_low"]) else "CI tidak tersedia")
        add(f"{pair_id} hipotesis terbukti", bool(hypothesis["passes_radius_hypothesis"]), "",
            hypothesis["decision_note"])

    for row in swir_rows.to_dict("records"):
        add(f"SWIR {row['scene_date']} hot B12>0,5 r3,5 km", row["b12_hot_within_3500m_px"], "px",
            f"{row['b12_hot_within_3500m_ha']:.2f} ha; cloud-labeled {row['b12_hot_cloud_labeled_within_3500m_pct']:.2f}%")
        add(f"SWIR {row['scene_date']} hot valid r3,5 km", row["b12_hot_cloud_valid_within_3500m_px"], "px",
            f"{row['b12_hot_cloud_valid_within_3500m_ha']:.2f} ha")
        add(f"SWIR {row['scene_date']} jarak median r3,5 km",
            round(row["dist_crater_median_within_3500m_m"], 1) if np.isfinite(row["dist_crater_median_within_3500m_m"])
            else row["dist_crater_median_within_3500m_m"], "m", f"dominan {row['dominant_bearing_sector_within_3500m']}")
        add(f"SWIR {row['scene_date']} hot B12>0,5 AOI", row["b12_hot_raw_px"], "px",
            f"{row['b12_hot_raw_ha']:.2f} ha; cloud-labeled {row['b12_hot_cloud_labeled_pct']:.2f}%")

    return pd.DataFrame(rows, columns=["metric", "value", "unit", "notes"])


def write_final_npz(
    pair_results: dict[str, PairAnalysis],
    hot_masks: dict[str, np.ndarray],
) -> Path:
    """Write the final analysis archive with compatibility keys."""
    with np.load(CFG.FINAL_ARRAYS_NPZ) as archive:
        dndvi = archive["dNDVI"].copy()
        ndvi_before = archive["NDVI_before"].copy()
        ndvi_after = archive["NDVI_after"].copy()
        damage = archive["damage_mask"].copy()
        vegetation = archive["veg_mask"].copy()
        valid_pair = archive["valid_pair"].copy()
        row_area = archive["pixel_area_m2"].copy()
        transform = archive["transform"].copy()
        crs = str(archive["crs"])
        bounds = archive["bounds"].copy()
        crater_lat = float(archive["crater_lat"])
        crater_lon = float(archive["crater_lon"])
        radius_2km = float(archive["radius_2km"])
        radius_35km = float(archive["radius_35km"])
        otsu_threshold = float(archive["otsu_threshold"])
        otsu_effective = float(archive["otsu_threshold_effective"])
        comp_keys = {
            key: archive[key].copy()
            for key in ("NDBI_before", "NDBI_after", "dNDBI", "MNDWI_before", "MNDWI_after", "dMNDWI")
            if key in archive
        }

    payload = dict(
        NDVI_before=ndvi_before,
        NDVI_after=ndvi_after,
        dNDVI=dndvi,
        dNDVI_after_minus_before=(-dndvi).astype(np.float32),
        damage_mask=damage,
        veg_mask=vegetation,
        valid_pair_p6=valid_pair,
        pixel_area_m2=row_area,
        transform=transform,
        crs=np.array(crs),
        bounds=bounds,
        crater_lat=np.array(crater_lat),
        crater_lon=np.array(crater_lon),
        radius_2km=np.array(radius_2km),
        radius_35km=np.array(radius_35km),
        otsu_threshold_p6=np.array(otsu_threshold),
        otsu_threshold_effective_p6=np.array(otsu_effective),
        pair_ids=np.array(["P6", "P7"]),
        convention=np.array("dNDVI = NDVI_before - NDVI_after"),
        **comp_keys,
    )
    for date, mask in hot_masks.items():
        payload[f"hot_raw_{date.replace('-', '')}"] = mask
    for pair_id in ("P6", "P7"):
        otsu = pair_results[pair_id].otsu_row
        payload[f"otsu_threshold_{pair_id.lower()}"] = np.array(otsu["otsu_threshold_abs_dndvi"], dtype=np.float64)
        payload[f"damage_ha_{pair_id.lower()}"] = np.array(otsu["damaged_area_ha"], dtype=np.float64)

    np.savez_compressed(CFG.FINAL_ARRAYS_NPZ, **payload)
    return CFG.FINAL_ARRAYS_NPZ


def output_tree(peak_rss_mb: float | None = None) -> str:
    """Return one compact tree of the staged output directories."""
    lines = ["output/"]
    for directory in (CFG.TABLES_DIR, CFG.FIGURES_DIR, CFG.ARRAYS_DIR):
        lines.append(f"  {directory.name}/")
        for path in sorted(directory.iterdir()):
            if path.is_file():
                lines.append(f"    {path.name}  ({path.stat().st_size:,} bytes)")
    flat = [path.name for path in CFG.OUTPUT_DIR.iterdir() if path.is_file()]
    stray_root = [
        path.name for path in CFG.ROOT.iterdir()
        if path.is_file() and path.suffix.lower() in {".csv", ".png", ".npz"}
    ]
    lines.append(f"  flat output files: {len(flat)}")
    lines.append(f"  stray root artifacts: {len(stray_root)}")
    if peak_rss_mb is not None:
        lines.append(f"  peak RSS: {peak_rss_mb:.1f} MB | open figures: 0")
    return "\n".join(lines)
