"""Extended segmentation methods and quantitative comparison (Member 2)."""

from __future__ import annotations

from pathlib import Path

import cv2
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from skimage.filters import threshold_otsu

from .config import CFG
from .patches import clean_small_components
from .spatial import area_hectares
from .vegetation import damage_components


def otsu_manual(values: np.ndarray, nbins: int = 256) -> float:
    """Compute Otsu threshold from scratch using histogram and between-class variance."""
    vals = np.asarray(values, dtype=np.float64)
    vals = vals[np.isfinite(vals)]
    if vals.size == 0:
        return float("nan")
    vmin, vmax = float(vals.min()), float(vals.max())
    if vmax <= vmin:
        return vmin

    hist, bin_edges = np.histogram(vals, bins=nbins, range=(vmin, vmax))
    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])
    prob = hist.astype(np.float64) / hist.sum()

    weight1 = np.cumsum(prob)
    weight2 = 1.0 - weight1
    mean1 = np.cumsum(prob * bin_centers) / np.maximum(weight1, 1e-12)
    total_mean = float(np.sum(prob * bin_centers))
    mean2 = (total_mean - np.cumsum(prob * bin_centers)) / np.maximum(weight2, 1e-12)

    valid = (weight1[:-1] > 0) & (weight2[:-1] > 0)
    between_var = np.zeros(nbins - 1, dtype=np.float64)
    between_var[valid] = weight1[:-1][valid] * weight2[:-1][valid] * (mean1[:-1][valid] - mean2[:-1][valid]) ** 2
    idx = int(np.argmax(between_var))
    return float(bin_centers[idx])


def compare_otsu_implementations(
    dndvi: np.ndarray,
    vegetation: np.ndarray,
) -> pd.DataFrame:
    """Compare manual Otsu, OpenCV THRESH_OTSU, and skimage threshold_otsu on abs(dNDVI)."""
    vals = np.abs(dndvi[vegetation]).astype(np.float64)
    vals = vals[np.isfinite(vals)]
    vmin, vmax = float(vals.min()), float(vals.max())

    t_manual = otsu_manual(vals, nbins=256)
    t_skimage = float(threshold_otsu(vals))

    scaled = np.clip(np.round((vals - vmin) / max(vmax - vmin, 1e-9) * 255.0), 0, 255).astype(np.uint8)
    t_u8, _ = cv2.threshold(scaled.reshape(-1, 1), 0, 255, cv2.THRESH_BINARY + cv2.THRESH_OTSU)
    t_opencv = float(vmin + (t_u8 / 255.0) * (vmax - vmin))

    mask_sk = vegetation & (dndvi > t_skimage)
    mask_man = vegetation & (dndvi > t_manual)
    mask_cv = vegetation & (dndvi > t_opencv)

    def _iou(a: np.ndarray, b: np.ndarray) -> float:
        inter = int((a & b).sum())
        union = int((a | b).sum())
        return float(inter / union) if union else 1.0

    rows = [
        dict(
            method="skimage.filters.threshold_otsu",
            threshold_abs_dndvi=t_skimage,
            diff_vs_skimage=0.0,
            raw_damage_px=int(mask_sk.sum()),
            iou_vs_skimage=1.0,
        ),
        dict(
            method="otsu_manual (between-class variance)",
            threshold_abs_dndvi=t_manual,
            diff_vs_skimage=abs(t_manual - t_skimage),
            raw_damage_px=int(mask_man.sum()),
            iou_vs_skimage=_iou(mask_sk, mask_man),
        ),
        dict(
            method="cv2.threshold (THRESH_OTSU uint8)",
            threshold_abs_dndvi=t_opencv,
            diff_vs_skimage=abs(t_opencv - t_skimage),
            raw_damage_px=int(mask_cv.sum()),
            iou_vs_skimage=_iou(mask_sk, mask_cv),
        ),
    ]
    return pd.DataFrame(rows)


def segment_kmeans(
    dndvi: np.ndarray,
    vegetation: np.ndarray,
    k: int = 2,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Segment vegetation loss using 1D OpenCV K-means on positive dNDVI values."""
    pos_mask = vegetation & np.isfinite(dndvi) & (dndvi > 0.0)
    samples = dndvi[pos_mask].astype(np.float32).reshape(-1, 1)
    criteria = (cv2.TERM_CRITERIA_EPS + cv2.TERM_CRITERIA_MAX_ITER, 50, 1e-4)
    _, labels_1d, centers = cv2.kmeans(samples, k, None, criteria, 3, cv2.KMEANS_PP_CENTERS)
    high_cluster = int(np.argmax(centers.ravel()))
    cluster_vals = samples.ravel()[labels_1d.ravel() == high_cluster]
    eff_thresh = float(cluster_vals.min()) if cluster_vals.size else float("nan")

    raw = np.zeros_like(vegetation, dtype=bool)
    raw[pos_mask] = labels_1d.ravel() == high_cluster

    structure = np.ones((CFG.MORPH_KERNEL_PX, CFG.MORPH_KERNEL_PX), dtype=bool)
    opened = ndi.binary_opening(raw, structure=structure)
    closed = ndi.binary_closing(opened, structure=structure)
    cleaned, labels = clean_small_components(closed)
    return raw, cleaned, labels, eff_thresh


def segment_adaptive_threshold(
    dndvi: np.ndarray,
    vegetation: np.ndarray,
    block_size: int = 51,
    offset: float = 0.06,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Segment local vegetation anomalies using neighborhood mean adaptive thresholding."""
    filled = np.where(vegetation & np.isfinite(dndvi), dndvi, 0.0).astype(np.float32)
    valid_f = (vegetation & np.isfinite(dndvi)).astype(np.float32)

    local_sum = cv2.boxFilter(filled, ddepth=-1, ksize=(block_size, block_size), borderType=cv2.BORDER_REFLECT)
    local_cnt = cv2.boxFilter(valid_f, ddepth=-1, ksize=(block_size, block_size), borderType=cv2.BORDER_REFLECT)
    local_mean = np.where(local_cnt > 0, local_sum / np.maximum(local_cnt, 1.0), 0.0)

    raw = vegetation & np.isfinite(dndvi) & (dndvi > np.maximum(local_mean + offset, 0.05))
    structure = np.ones((CFG.MORPH_KERNEL_PX, CFG.MORPH_KERNEL_PX), dtype=bool)
    opened = ndi.binary_opening(raw, structure=structure)
    closed = ndi.binary_closing(opened, structure=structure)
    cleaned, labels = clean_small_components(closed)
    return raw, cleaned, labels


def compare_segmentation_methods(
    dndvi: np.ndarray,
    vegetation: np.ndarray,
    row_area_m2: np.ndarray,
) -> tuple[pd.DataFrame, dict[str, np.ndarray]]:
    """Compare Otsu (baseline), K-means (k=2), and Adaptive Threshold on the same AOI."""
    t_otsu = float(threshold_otsu(np.abs(dndvi[vegetation])))
    _, mask_otsu, lbl_otsu = damage_components(dndvi, vegetation, t_otsu)
    _, mask_km, lbl_km, t_km = segment_kmeans(dndvi, vegetation, k=2)
    _, mask_adp, lbl_adp = segment_adaptive_threshold(dndvi, vegetation, block_size=51, offset=0.06)

    methods = [
        ("Otsu (abs dNDVI)", mask_otsu, lbl_otsu, t_otsu),
        ("K-Means (k=2, dNDVI>0)", mask_km, lbl_km, t_km),
        ("Adaptive Threshold (51x51, +0.06)", mask_adp, lbl_adp, float("nan")),
    ]
    rows: list[dict] = []
    for name, mask, lbl, thr in methods:
        inter = int((mask & mask_otsu).sum())
        union = int((mask | mask_otsu).sum())
        denom = int(mask.sum() + mask_otsu.sum())
        rows.append(
            dict(
                method=name,
                effective_threshold=thr,
                object_count=int(lbl.max()),
                damaged_px=int(mask.sum()),
                damaged_area_ha=area_hectares(mask, row_area_m2),
                damaged_vegetation_pct=100.0 * float(mask.sum()) / float(vegetation.sum()),
                iou_vs_otsu=float(inter / union) if union else 1.0,
                dice_vs_otsu=float(2.0 * inter / denom) if denom else 1.0,
            )
        )
    masks = {"Otsu": mask_otsu, "K-Means": mask_km, "Adaptive": mask_adp}
    return pd.DataFrame(rows), masks


def plot_segmentation_comparison(
    dndvi: np.ndarray,
    masks: dict[str, np.ndarray],
    metrics_df: pd.DataFrame,
    extent: list[float] | tuple[float, float, float, float],
    out_path: Path,
) -> Path:
    """Plot spatial masks and quantitative bar comparison across segmentation methods."""
    fig, axes = plt.subplots(2, 2, figsize=(13, 10), dpi=180)
    titles = [
        ("Otsu (Baseline)", "Otsu"),
        ("K-Means (k=2, dNDVI > 0)", "K-Means"),
        ("Adaptive Threshold (51x51, +0.06)", "Adaptive"),
    ]
    for ax, (title, key) in zip(axes.ravel()[:3], titles):
        ax.imshow(dndvi, cmap="RdYlGn_r", vmin=-0.35, vmax=0.35, extent=extent)
        overlay = np.ma.masked_where(~masks[key], masks[key])
        ax.imshow(overlay, cmap="autumn", alpha=0.85, extent=extent)
        row = metrics_df.loc[metrics_df["method"].str.startswith(key.split()[0])].iloc[0]
        ax.set_title(f"{title}\n{row['object_count']} objek | {row['damaged_area_ha']:.1f} ha | IoU={row['iou_vs_otsu']:.3f}", fontsize=10)
        ax.set_xlabel("Bujur (°E)")
        ax.set_ylabel("Lintang (°N)")

    ax_bar = axes[1, 1]
    x = np.arange(len(metrics_df))
    bars = ax_bar.bar(x, metrics_df["damaged_area_ha"], color=["#D62728", "#1F77B4", "#FF7F0E"], width=0.55)
    ax_bar.set_xticks(x)
    ax_bar.set_xticklabels(["Otsu", "K-Means", "Adaptive"], fontsize=10)
    ax_bar.set_ylabel("Luas Kerusakan (ha)")
    ax_bar.set_title("Perbandingan Luas & Jumlah Objek per Metode", fontsize=10)
    ax_bar.grid(axis="y", linestyle="--", alpha=0.4)
    for bar, (_, r) in zip(bars, metrics_df.iterrows()):
        ax_bar.text(
            bar.get_x() + bar.get_width() / 2.0,
            bar.get_height(),
            f"{r['damaged_area_ha']:.1f} ha\n({r['object_count']} obj)",
            ha="center",
            va="bottom",
            fontsize=8.5,
        )

    fig.suptitle("Perbandingan Metode Segmentasi Kerusakan Vegetasi Gunung Ibu (P6)", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    return out_path
