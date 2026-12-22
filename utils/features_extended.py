"""Extended spectral, GLCM/LBP texture, and feature selection (Member 2)."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from skimage import measure
from skimage.feature import graycomatrix, graycoprops, local_binary_pattern


def _quantize_for_glcm(arr: np.ndarray, vmin: float = -0.5, vmax: float = 0.8, levels: int = 32) -> np.ndarray:
    scaled = np.clip((np.nan_to_num(arr, nan=vmin) - vmin) / max(vmax - vmin, 1e-6), 0.0, 1.0)
    return np.clip((scaled * (levels - 1)).astype(np.uint8), 0, levels - 1)


def extract_extended_object_features(
    arrays: dict[str, np.ndarray],
    patch_df: pd.DataFrame,
    labels: np.ndarray,
) -> pd.DataFrame:
    """Compute per-object spectral (mean/median) and GLCM/LBP texture features."""
    dndvi = arrays["dNDVI"]
    dndvi_q = _quantize_for_glcm(dndvi, vmin=-0.5, vmax=0.8, levels=32)
    lbp_map = local_binary_pattern(dndvi_q, P=8, R=1, method="uniform")

    spectral_layers = {
        "ndvi_before": arrays["NDVI_before"],
        "ndvi_after": arrays["NDVI_after"],
        "dndvi": dndvi,
        "ndbi": arrays["dNDBI"],
        "mndwi": arrays["dMNDWI"],
    }

    rows: list[dict] = []
    for prop in measure.regionprops(labels):
        sl = prop.slice
        sub_mask = labels[sl] == prop.label
        row: dict[str, float | int] = {"patch_id": int(prop.label)}

        for key, layer in spectral_layers.items():
            vals = layer[sl][sub_mask]
            vals = vals[np.isfinite(vals)]
            row[f"{key}_mean"] = float(np.mean(vals)) if vals.size else float("nan")
            row[f"{key}_median"] = float(np.median(vals)) if vals.size else float("nan")

        patch_q = dndvi_q[sl]
        glcm = graycomatrix(patch_q, distances=[1], angles=[0, np.pi / 4, np.pi / 2, 3 * np.pi / 4], levels=32, symmetric=True, normed=True)
        for prop_name in ("contrast", "dissimilarity", "homogeneity", "energy", "correlation"):
            row[f"glcm_{prop_name}"] = float(graycoprops(glcm, prop_name).mean())

        lbp_vals = lbp_map[sl][sub_mask]
        row["lbp_mean"] = float(np.mean(lbp_vals)) if lbp_vals.size else float("nan")
        row["lbp_std"] = float(np.std(lbp_vals)) if lbp_vals.size else float("nan")
        rows.append(row)

    ext_df = pd.DataFrame(rows)
    return patch_df.merge(ext_df, on="patch_id", how="left")


def run_feature_selection(
    features_df: pd.DataFrame,
    arrays: dict[str, np.ndarray],
    corr_fig_path: Path,
) -> pd.DataFrame:
    """Evaluate variance, pairwise correlation redundancy, and Cohen's d discriminability."""
    candidate_cols = [
        "patch_area_ha", "perimeter_m", "compactness", "eccentricity", "elongation_ratio",
        "dist_crater_nearest_m", "ndvi_before_mean", "ndvi_after_mean", "dndvi_mean",
        "ndbi_mean", "mndwi_mean", "glcm_contrast", "glcm_homogeneity", "glcm_energy",
        "glcm_correlation", "lbp_mean", "lbp_std",
    ]
    available = [c for c in candidate_cols if c in features_df.columns]
    numeric_df = features_df[available].apply(pd.to_numeric, errors="coerce")

    # Sample non-damaged vegetation windows for discriminability benchmark on spectral/texture features
    veg_only = arrays["veg_mask"] & (~arrays["damage_mask"])
    dndvi = arrays["dNDVI"]
    dndvi_q = _quantize_for_glcm(dndvi, vmin=-0.5, vmax=0.8, levels=32)
    lbp_map = local_binary_pattern(dndvi_q, P=8, R=1, method="uniform")

    rng = np.random.default_rng(42)
    ys, xs = np.nonzero(veg_only)
    sample_idx = rng.choice(len(ys), size=min(400, len(ys)), replace=False)
    h, w = dndvi.shape
    non_dmg_stats: dict[str, list[float]] = {k: [] for k in ("ndvi_before_mean", "ndvi_after_mean", "dndvi_mean", "ndbi_mean", "mndwi_mean", "glcm_contrast", "glcm_homogeneity", "glcm_energy", "glcm_correlation", "lbp_mean", "lbp_std")}
    for r, c in zip(ys[sample_idx], xs[sample_idx]):
        r0, r1 = max(0, r - 3), min(h, r + 4)
        c0, c1 = max(0, c - 3), min(w, c + 4)
        sub_d = dndvi[r0:r1, c0:c1]
        if not np.isfinite(sub_d).any():
            continue
        non_dmg_stats["ndvi_before_mean"].append(float(np.nanmean(arrays["NDVI_before"][r0:r1, c0:c1])))
        non_dmg_stats["ndvi_after_mean"].append(float(np.nanmean(arrays["NDVI_after"][r0:r1, c0:c1])))
        non_dmg_stats["dndvi_mean"].append(float(np.nanmean(sub_d)))
        non_dmg_stats["ndbi_mean"].append(float(np.nanmean(arrays["dNDBI"][r0:r1, c0:c1])))
        non_dmg_stats["mndwi_mean"].append(float(np.nanmean(arrays["dMNDWI"][r0:r1, c0:c1])))
        glcm = graycomatrix(dndvi_q[r0:r1, c0:c1], distances=[1], angles=[0], levels=32, symmetric=True, normed=True)
        for p in ("contrast", "homogeneity", "energy", "correlation"):
            non_dmg_stats[f"glcm_{p}"].append(float(graycoprops(glcm, p).mean()))
        non_dmg_stats["lbp_mean"].append(float(np.nanmean(lbp_map[r0:r1, c0:c1])))
        non_dmg_stats["lbp_std"].append(float(np.nanstd(lbp_map[r0:r1, c0:c1])))

    corr_mat = numeric_df.corr().abs()
    fig, ax = plt.subplots(figsize=(10, 8), dpi=180)
    im = ax.imshow(corr_mat.values, cmap="YlOrRd", vmin=0.0, vmax=1.0)
    ax.set_xticks(range(len(available)))
    ax.set_yticks(range(len(available)))
    ax.set_xticklabels(available, rotation=45, ha="right", fontsize=8)
    ax.set_yticklabels(available, fontsize=8)
    ax.set_title("Matriks Korelasi Absolut Fitur Objek (Seleksi Fitur P6)", fontsize=11, fontweight="bold")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="|r|")
    fig.tight_layout()
    fig.savefig(corr_fig_path, bbox_inches="tight")
    plt.close(fig)

    selected_set = {
        "patch_area_ha", "compactness", "eccentricity", "dist_crater_nearest_m",
        "dndvi_mean", "ndbi_mean", "glcm_homogeneity", "glcm_contrast", "lbp_mean",
    }

    rows: list[dict] = []
    for col in available:
        vals = numeric_df[col].dropna()
        other_corr = corr_mat[col].drop(labels=[col])
        max_corr_feat = str(other_corr.idxmax())
        max_corr_val = float(other_corr.max())

        cohens_d = float("nan")
        if col in non_dmg_stats and len(non_dmg_stats[col]) > 10:
            ctrl = np.asarray(non_dmg_stats[col], dtype=np.float64)
            ctrl = ctrl[np.isfinite(ctrl)]
            pooled = np.sqrt(0.5 * (vals.var(ddof=1) + np.var(ctrl, ddof=1)))
            if pooled > 1e-9:
                cohens_d = float(abs(vals.mean() - np.mean(ctrl)) / pooled)

        keep = col in selected_set
        reason = (
            "Dipilih: non-redundan dan relevan secara fisik/spektral"
            if keep
            else f"Dieliminasi/sekunder: korelasi tinggi dengan {max_corr_feat} (|r|={max_corr_val:.2f}) atau redundan"
        )
        rows.append(
            dict(
                feature=col,
                mean=float(vals.mean()),
                std=float(vals.std(ddof=1)),
                variance=float(vals.var(ddof=1)),
                max_abs_corr_with_other=max_corr_val,
                most_correlated_feature=max_corr_feat,
                cohens_d_vs_nondamage=cohens_d,
                selected=keep,
                selection_reason=reason,
            )
        )
    return pd.DataFrame(rows)
