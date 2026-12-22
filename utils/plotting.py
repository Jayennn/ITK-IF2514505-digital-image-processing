"""Reusable Matplotlib figure builders for the Mount Ibu analysis."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Iterable

import matplotlib

matplotlib.use("Agg")

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rasterio.transform import rowcol
from skimage import measure

from .composites import CompositeRenderer
from .config import CFG, Scene, format_date_id

SECTOR_LABELS = ("N", "NE", "E", "SE", "S", "SW", "W", "NW")
SECTOR_WORDS = (
    "north", "northeast", "east", "southeast",
    "south", "southwest", "west", "northwest",
)

BAND_COMBINATIONS = [
    ("1. Natural color (4-3-2)", [2, 1, 0]),
    ("2. False-color urban (12-11-4)", [5, 4, 2]),
    ("3. Color infrared (8-4-3)", [3, 2, 1]),
    ("4. Agriculture (11-8-2)", [4, 3, 0]),
    ("5. Atmospheric penetration (12-11-8)", [5, 4, 3]),
    ("6. Healthy vegetation (8-11-2)", [3, 4, 0]),
    ("7. Land / water (8-11-4)", [3, 4, 2]),
    ("8. Natural with atmosphere removal (12-8-3)", [5, 3, 1]),
    ("9. Shortwave infrared (12-8-4)", [5, 3, 2]),
    ("10. Vegetation analysis (11-8-4)", [4, 3, 2]),
]


def _save(fig: plt.Figure, filename: str, dpi: int = 150) -> Path:
    CFG.FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    path = CFG.FIGURES_DIR / filename
    fig.savefig(path, dpi=dpi)
    plt.close(fig)
    return path


def draw_crater_rings(ax: plt.Axes) -> None:
    """Draw the 2 km and 3.5 km crater rings plus the crater marker."""
    for radius, color, label in [
        (CFG.CRATER_RADIUS_TEST_M, "#00e5ff", "2 km"),
        (CFG.CRATER_RADIUS_M, "#ffd700", "3.5 km"),
    ]:
        width = 2.0 * radius / (111319.5 * np.cos(np.radians(CFG.CRATER_LAT)))
        height = 2.0 * radius / 110574.0
        ax.add_patch(
            mpatches.Ellipse(
                (CFG.CRATER_LON, CFG.CRATER_LAT), width, height,
                fill=False, edgecolor=color, linewidth=1.5, label=label,
            )
        )
    ax.scatter(
        [CFG.CRATER_LON], [CFG.CRATER_LAT], marker="^", s=70,
        facecolor="white", edgecolor="black", linewidth=1.0, zorder=6, label="Crater",
    )


def plot_aoi(tci: np.ndarray, bounds: object, anchor: Scene) -> Path:
    """Save the AOI basemap with crater and boundary overlay."""
    with open(CFG.AOI_PATH, encoding="utf-8") as handle:
        coordinates = json.load(handle)["features"][0]["geometry"]["coordinates"][0]
    lon, lat = zip(*coordinates)
    padding = 0.008

    fig, ax = plt.subplots(figsize=(10, 9.5))
    ax.set_facecolor("#f2f4f7")
    ax.imshow(tci, extent=[bounds.left, bounds.right, bounds.bottom, bounds.top], origin="upper")
    ax.plot(lon, lat, color="#FFD700", linewidth=2.6, zorder=3)
    ax.scatter(
        [CFG.CRATER_LON], [CFG.CRATER_LAT], marker="^", s=100,
        facecolor="#FF2A2A", edgecolor="white", linewidth=1.5,
    )
    ax.set_xlim(bounds.left - padding, bounds.right + padding)
    ax.set_ylim(bounds.bottom - padding, bounds.top + padding)
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°N)")
    ax.grid(True, linestyle="--", linewidth=0.7, color="#444444", alpha=0.55)
    ax.set_title(f"Area of Interest — {anchor.folder}", fontsize=13, fontweight="bold")
    fig.text(0.99, 0.01, CFG.ATTRIBUTION, ha="right", va="bottom", fontsize=9, color="#333333")
    return _save(fig, "00_aoi_map.png", dpi=200)


def plot_band_combination(scene, combinations: Iterable[tuple[str, list[int]]]) -> Path:
    """Save a 2x5 grid of band composites for one scene."""
    stack = scene.stack_bands(CFG.SPECTRAL_BANDS, mask_clouds=False)
    renderer = CompositeRenderer()
    fig, axes = plt.subplots(2, 5, figsize=(25, 12.6))
    for ax, (title, indices) in zip(axes.flat, combinations):
        ax.imshow(renderer.as_uint8(renderer.stretch(stack, indices)))
        ax.set_title(title, fontsize=12)
        ax.axis("off")

    acquired = scene.scene.acquired
    fig.suptitle(
        f"{scene.scene.group.capitalize()} ({scene.scene.role_label}): "
        f"{acquired.day} {CFG.MONTHS_ID[acquired.month - 1]} {acquired.year}",
        fontsize=20, fontweight="bold",
    )
    fig.text(0.99, 0.01, CFG.ATTRIBUTION, ha="right", va="bottom", fontsize=11, color="#333333")
    fig.subplots_adjust(left=0.015, right=0.985, top=0.90, bottom=0.045, hspace=0.14, wspace=0.04)
    return _save(fig, f"00_band_combination_{scene.scene.folder}.png")


def plot_exploration_histograms(
    before_scene,
    after_scene,
) -> Path:
    """Save per-band reflectance histograms for the primary comparison."""
    fig, axes = plt.subplots(2, 3, figsize=(16, 9.2))
    bins = np.linspace(0.0, 0.55, 70)
    for ax, band in zip(axes.flat, CFG.SPECTRAL_BANDS):
        before = before_scene.load_band(band, mask_clouds=False).ravel()
        after = after_scene.load_band(band, mask_clouds=False).ravel()
        ax.hist(before[(before >= 0) & (before <= 0.55)], bins=bins, density=True,
                alpha=0.45, color="#1f77b4",
                label=f"{before_scene.scene.group.capitalize()} ({format_date_id(before_scene.scene.acquired)})")
        ax.hist(after[(after >= 0) & (after <= 0.55)], bins=bins, density=True,
                alpha=0.45, color="#d62728",
                label=f"{after_scene.scene.group.capitalize()} ({format_date_id(after_scene.scene.acquired)})")
        ax.axvline(np.median(before), color="#1f77b4", linestyle="--", linewidth=1.4)
        ax.axvline(np.median(after), color="#d62728", linestyle="-.", linewidth=1.4)
        ax.set_title(CFG.BAND_LABELS[band], fontsize=12, fontweight="bold")
        ax.set_xlabel("Reflectance (display range 0.00–0.55)", fontsize=9.5)
        ax.set_ylabel("Probability density", fontsize=9.5)
        ax.grid(True, linestyle=":", alpha=0.5)
        ax.legend(fontsize=8.2, loc="upper right")
        del before, after

    fig.suptitle("Reflectance distributions — P6 before vs after", fontsize=14.5, fontweight="bold")
    fig.text(0.985, 0.01, CFG.ATTRIBUTION, ha="right", va="bottom", fontsize=10, color="#333333")
    fig.tight_layout(rect=[0, 0.03, 1, 0.94])
    return _save(fig, "00_exploration_reflectance_histograms.png", dpi=160)


def plot_scl_composition(summary: pd.DataFrame) -> Path:
    """Save the stacked SCL composition chart for all scenes."""
    records = summary.to_dict("records")
    labels = [record["scene_folder"].replace("_", "\n") for record in records]
    categories = [
        ("vegetation_pct", "Vegetation (SCL 4)", "#2ca02c"),
        ("bare_land_pct", "Bare land (SCL 5)", "#e6c229"),
        ("water_other_pct", "Water / dark / other", "#1f77b4"),
        ("cloud_shadow_pct", "Cloud shadow (SCL 3)", "#8c564b"),
        ("medium_thick_cloud_pct", "Medium & thick cloud (SCL 8-9)", "#bdbdbd"),
        ("cirrus_pct", "Cirrus (SCL 10)", "#5bc0de"),
    ]
    fig, ax = plt.subplots(figsize=(14, 7.2))
    x = np.arange(len(records))
    bottom = np.zeros(len(records))
    for key, label, color in categories:
        values = np.array([record[key] for record in records])
        ax.bar(x, values, bottom=bottom, width=0.62, color=color,
               edgecolor="white", linewidth=0.6, label=label)
        bottom += values

    clean = {CFG.REFERENCE_PAIRS["P6"][0], CFG.REFERENCE_PAIRS["P7"][0], CFG.REFERENCE_PAIRS["P6"][1]}
    for index, record in enumerate(records):
        if record["scene_folder"] in clean:
            total = record["medium_thick_cloud_pct"] + record["cirrus_pct"] + record["cloud_shadow_pct"]
            ax.text(index, 101.5, f"Cloud {total:.1f}%", ha="center", va="bottom",
                    fontsize=8.5, fontweight="bold", color="#0b5345")

    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=9.5)
    ax.set_ylim(0, 113)
    ax.set_ylabel("Pixel proportion (%)", fontsize=11)
    ax.set_title("SCL composition of the eight final scenes", fontsize=13.5, fontweight="bold")
    ax.grid(axis="y", linestyle="--", alpha=0.45)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.11), ncol=3, fontsize=9.5)
    fig.text(0.985, 0.01, CFG.ATTRIBUTION, ha="right", va="bottom", fontsize=10, color="#333333")
    fig.tight_layout(rect=[0, 0.04, 1, 0.98])
    return _save(fig, "00_exploration_scl_composition.png", dpi=160)


def plot_visual_comparison(scenes: dict[str, object]) -> Path:
    """Save the P6/P7 true-colour and false-colour comparison panel."""
    p6_before = scenes["p6_before"]
    p6_after = scenes["p6_after"]
    p7_before = scenes["p7_before"]
    stack_p6_before = p6_before.stack_bands(CFG.SPECTRAL_BANDS, mask_clouds=False)
    stack_p6_after = p6_after.stack_bands(CFG.SPECTRAL_BANDS, mask_clouds=False)
    stack_p7_before = p7_before.stack_bands(CFG.SPECTRAL_BANDS, mask_clouds=False)
    renderer = CompositeRenderer()

    panels = [
        (stack_p6_before, [2, 1, 0], "P6 before — true colour"),
        (stack_p6_after, [2, 1, 0], "P6 after — true colour"),
        (stack_p6_before, [5, 3, 2], "P6 before — false colour"),
        (stack_p6_after, [5, 3, 2], "P6 after — false colour"),
        (stack_p7_before, [2, 1, 0], "P7 before — true colour"),
        (stack_p6_after, [2, 1, 0], "P7 after — true colour"),
        (stack_p7_before, [5, 3, 2], "P7 before — false colour"),
        (stack_p6_after, [5, 3, 2], "P7 after — false colour"),
    ]
    fig, axes = plt.subplots(2, 4, figsize=(21, 11.4))
    for ax, (stack, indices, title) in zip(axes.flat, panels):
        ax.imshow(renderer.as_uint8(renderer.stretch(stack, indices)))
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.axis("off")

    fig.suptitle("Before/after visual comparison — P6 (45 days) and P7 (60 days)",
                 fontsize=16, fontweight="bold")
    fig.text(0.99, 0.01, CFG.ATTRIBUTION, ha="right", va="bottom", fontsize=10.5, color="#333333")
    fig.subplots_adjust(left=0.015, right=0.985, top=0.89, bottom=0.04, hspace=0.18, wspace=0.04)
    path = _save(fig, "00_exploration_visual_comparison.png")
    del stack_p6_before, stack_p6_after, stack_p7_before
    return path


def plot_cloud_grid(scenes: Iterable[object], cloud_table: pd.DataFrame) -> Path:
    """Save SCL class maps with crater rings for all scenes."""
    fig, axes = plt.subplots(2, 4, figsize=(22, 11))
    for ax, scene in zip(axes.flat, scenes):
        scl = scene.decode_scl_aligned()
        ax.imshow(scl, cmap="tab20", vmin=0, vmax=11, interpolation="nearest")
        row, col = rowcol(scene.ref_transform, CFG.CRATER_LON, CFG.CRATER_LAT)
        ax.add_patch(mpatches.Circle((col, row), CFG.CRATER_RADIUS_M / 9.95,
                                     fill=False, color="#00e5ff", lw=1.2))
        ax.add_patch(mpatches.Circle((col, row), CFG.CRATER_RADIUS_TEST_M / 9.95,
                                     fill=False, color="#ffd700", lw=1.2))
        cloud_pct = cloud_table.loc[cloud_table.scene_folder == scene.scene.folder, "cloud_within_3500m_pct"].iloc[0]
        ax.set_title(f"{scene.scene.folder}\nSCL cloud r3.5 km = {cloud_pct:.2f}%", fontsize=9.5)
        ax.axis("off")
        del scl
    fig.suptitle("SCL classes and crater rings — eight final scenes", fontsize=15, fontweight="bold")
    fig.text(0.99, 0.01, CFG.ATTRIBUTION, ha="right", va="bottom", fontsize=10, color="#333333")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.90, bottom=0.03, hspace=0.12, wspace=0.04)
    return _save(fig, "01_scene_cloud_verification.png")


def plot_otsu_histogram(
    pair_id: str,
    before_folder: str,
    after_folder: str,
    values: np.ndarray,
    threshold: float,
    signed_threshold: float,
    effective: float,
    suffix: str,
) -> Path:
    """Save the dNDVI histogram with Otsu thresholds."""
    fig, ax = plt.subplots(figsize=(9.5, 5.2))
    ax.hist(values, bins=140, range=(-0.6, 0.6), color="#4c72b0", alpha=0.8)
    ax.axvline(effective, color="#d62728", linestyle="--", linewidth=1.8,
               label=f"Otsu |dNDVI| t={threshold:.4f}; signed={signed_threshold:.4f}")
    ax.set_xlabel("dNDVI = NDVI before - NDVI after (positive = vegetation loss)")
    ax.set_ylabel("Valid vegetation pixels")
    ax.set_title(f"dNDVI histogram — {pair_id} ({before_folder} → {after_folder})",
                 fontsize=11, fontweight="bold")
    ax.grid(True, linestyle=":", alpha=0.5)
    ax.legend()
    fig.tight_layout()
    return _save(fig, f"02_otsu_histogram{suffix}.png", dpi=160)


def plot_damage_verification(
    pair_id: str,
    ndvi_before: np.ndarray,
    ndvi_after: np.ndarray,
    dndvi: np.ndarray,
    damage: np.ndarray,
    damage_ha: float,
    extent: list[float],
    suffix: str,
) -> Path:
    """Save the NDVI/dNDVI/damage verification panel."""
    fig, axes = plt.subplots(2, 2, figsize=(15, 12.5))
    panels = [
        (axes[0, 0], ndvi_before, "NDVI before", "RdYlGn", -0.2, 0.85),
        (axes[0, 1], ndvi_after, "NDVI after", "RdYlGn", -0.2, 0.85),
        (axes[1, 0], dndvi, "dNDVI = before - after", "RdBu", -0.5, 0.5),
    ]
    for ax, array, title, cmap, vmin, vmax in panels:
        image = ax.imshow(array, extent=extent, origin="upper", cmap=cmap, vmin=vmin, vmax=vmax)
        ax.set_title(title, fontsize=11, fontweight="bold")
        ax.set_xticks([])
        ax.set_yticks([])
        draw_crater_rings(ax)
        fig.colorbar(image, ax=ax, fraction=0.046, pad=0.02)

    ax = axes[1, 1]
    ax.imshow(ndvi_after, extent=extent, origin="upper", cmap="Greys", vmin=-0.1, vmax=0.7)
    overlay = np.where(damage, 1.0, np.nan).astype(np.float32)
    cmap_damage = plt.get_cmap("Reds").copy()
    cmap_damage.set_bad((0, 0, 0, 0))
    ax.imshow(overlay, extent=extent, origin="upper", cmap=cmap_damage, vmin=0, vmax=1, alpha=0.85)
    ax.set_title(f"Damage mask (Otsu + morphology, min {CFG.MIN_PATCH_PX} px)\n"
                 f"{int(damage.sum()):,} px = {damage_ha:.2f} ha",
                 fontsize=11, fontweight="bold")
    ax.set_xticks([])
    ax.set_yticks([])
    draw_crater_rings(ax)
    ax.legend(loc="lower right", fontsize=8)
    fig.suptitle(f"Vegetation damage verification — {pair_id}", fontsize=15, fontweight="bold")
    fig.text(0.99, 0.01, CFG.ATTRIBUTION, ha="right", va="bottom", fontsize=9.5, color="#333333")
    fig.tight_layout(rect=[0, 0.03, 1, 0.94])
    return _save(fig, f"02_vegetation_damage_map{suffix}.png")


def plot_spectral_indices(
    pair_id: str,
    ndvi_before: np.ndarray,
    ndvi_after: np.ndarray,
    dndvi: np.ndarray,
    comp: dict[str, np.ndarray],
    extent: list[float],
    suffix: str,
) -> Path:
    """Save the complementary NDVI, NDBI, and MNDWI comparison panel."""
    fig, axes = plt.subplots(2, 3, figsize=(18, 11.5))
    panels = [
        (axes[0, 0], ndvi_after, "NDVI after", "RdYlGn", -0.2, 0.85),
        (axes[1, 0], dndvi, "dNDVI (before - after)", "RdBu", -0.5, 0.5),
        (axes[0, 1], comp["ndbi_after"], "NDBI after", "YlOrBr", -0.5, 0.5),
        (axes[1, 1], comp["dndbi"], "dNDBI (after - before)", "PuOr_r", -0.4, 0.4),
        (axes[0, 2], comp["mndwi_after"], "MNDWI after", "BrBG", -0.6, 0.6),
        (axes[1, 2], comp["dmndwi"], "dMNDWI (after - before)", "BrBG", -0.4, 0.4),
    ]
    for ax, array, title, cmap, vmin, vmax in panels:
        image = ax.imshow(array, extent=extent, origin="upper", cmap=cmap, vmin=vmin, vmax=vmax)
        ax.set_title(title, fontsize=11, fontweight="bold")
        ax.set_xticks([])
        ax.set_yticks([])
        draw_crater_rings(ax)
        fig.colorbar(image, ax=ax, fraction=0.046, pad=0.02)

    axes[0, 0].legend(loc="lower right", fontsize=8)
    fig.suptitle(f"Spectral indices (NDVI, NDBI, MNDWI) — {pair_id}", fontsize=15, fontweight="bold")
    fig.text(0.99, 0.01, CFG.ATTRIBUTION, ha="right", va="bottom", fontsize=9.5, color="#333333")
    fig.tight_layout(rect=[0, 0.03, 1, 0.94])
    return _save(fig, f"02_spectral_indices{suffix}.png")


def plot_patch_geometry(
    pair_id: str,
    damage: np.ndarray,
    labels: np.ndarray,
    patch_rows: list[dict],
    geometry: dict,
    suffix: str,
) -> Path:
    """Save the patch map with major axes and the orientation histogram."""
    azimuth = (
        pd.DataFrame(patch_rows)["major_axis_azimuth_deg"].to_numpy(dtype=float)
        if patch_rows else np.array([])
    )
    fig, axes = plt.subplots(1, 2, figsize=(18, 8))
    axes[0].imshow(np.where(damage, labels, np.nan), origin="upper", cmap="nipy_spectral")
    for prop in measure.regionprops(labels):
        if prop.area < CFG.MIN_PATCH_PX:
            continue
        row, col = prop.centroid
        length = 0.5 * prop.axis_major_length
        dr = length * np.cos(prop.orientation)
        dc = -length * np.sin(prop.orientation)
        axes[0].plot([col - dc, col + dc], [row - dr, row + dr], color="white", linewidth=0.6, alpha=0.8)
    axes[0].set_title(
        f"Damage patches and major axes — {pair_id}\n"
        f"{geometry['patch_count']} patches, {geometry['total_patch_area_ha']:.2f} ha",
        fontsize=11, fontweight="bold",
    )
    axes[0].axis("off")
    axes[1].hist(azimuth, bins=np.arange(0, 195, 15), color="#8c564b", edgecolor="white")
    axes[1].set_xlim(0, 180)
    axes[1].set_xlabel("Major-axis azimuth (° from north, 0–180)")
    axes[1].set_ylabel("Patch count")
    axes[1].set_title(
        f"Patch orientation — R={geometry['major_axis_azimuth_resultant_ratio']:.3f}, "
        f"mean={geometry['major_axis_azimuth_mean_deg']:.1f}°",
        fontsize=11, fontweight="bold",
    )
    axes[1].grid(True, linestyle=":", alpha=0.5)
    fig.tight_layout()
    return _save(fig, f"03_patch_geometry{suffix}.png")


def plot_scl_vs_b12(scenes: dict[str, object], hot_masks: dict[str, np.ndarray]) -> Path:
    """Save the SCL-versus-hot-pixel verification figure."""
    fig, axes = plt.subplots(2, 2, figsize=(15, 13))
    for row_index, date in enumerate(["2026-10-21", "2026-08-22"]):
        scene = scenes[date]
        scl = scene.decode_scl_aligned()
        b12 = scene.load_band("B12")
        hot = hot_masks[date]
        extent = scene.grid.extent

        ax = axes[row_index, 0]
        image = ax.imshow(scl, extent=extent, origin="upper", cmap="tab20",
                          vmin=0, vmax=11, interpolation="nearest")
        ax.set_title(f"SCL {date}; classes 8/9/10 = cloud, 3 = shadow", fontsize=10.5, fontweight="bold")
        ax.set_xlim(CFG.CRATER_LON - 0.04, CFG.CRATER_LON + 0.04)
        ax.set_ylim(CFG.CRATER_LAT - 0.04, CFG.CRATER_LAT + 0.04)
        draw_crater_rings(ax)
        fig.colorbar(image, ax=ax, fraction=0.046, pad=0.02)

        ax = axes[row_index, 1]
        image = ax.imshow(b12, extent=extent, origin="upper", cmap="inferno", vmin=0.0, vmax=1.2)
        overlay = np.where(hot, 1.0, np.nan).astype(np.float32)
        cmap_hot = plt.get_cmap("autumn").copy()
        cmap_hot.set_bad((0, 0, 0, 0))
        ax.imshow(overlay, extent=extent, origin="upper", cmap=cmap_hot, vmin=0, vmax=1, alpha=0.75)
        ax.set_title(f"B12 {date}; hot B12>{CFG.SWIR_B12_HOT:g} = {int(hot.sum()):,} px",
                     fontsize=10.5, fontweight="bold")
        ax.set_xlim(CFG.CRATER_LON - 0.04, CFG.CRATER_LON + 0.04)
        ax.set_ylim(CFG.CRATER_LAT - 0.04, CFG.CRATER_LAT + 0.04)
        draw_crater_rings(ax)
        fig.colorbar(image, ax=ax, fraction=0.046, pad=0.02)
        del scl, b12, hot

    fig.suptitle("SCL versus SWIR hot pixels at Mount Ibu", fontsize=15, fontweight="bold")
    fig.text(0.99, 0.01, CFG.ATTRIBUTION, ha="right", va="bottom", fontsize=9.5, color="#333333")
    fig.tight_layout(rect=[0, 0.03, 1, 0.94])
    return _save(fig, "04_swir_scl_check.png")


def plot_swir_maps(scenes: Iterable[object], hot_masks: dict[str, np.ndarray], swir_table: pd.DataFrame) -> Path:
    """Save eight B12 anomaly maps zoomed to the crater."""
    fig, axes = plt.subplots(2, 4, figsize=(22, 11))
    for ax, scene in zip(axes.flat, scenes):
        b12 = scene.load_band("B12")
        hot = hot_masks[scene.scene.date]
        extent = scene.grid.extent
        image = ax.imshow(b12, extent=extent, origin="upper", cmap="inferno", vmin=0.0, vmax=1.2)
        overlay = np.where(hot, 1.0, np.nan).astype(np.float32)
        cmap_hot = plt.get_cmap("autumn").copy()
        cmap_hot.set_bad((0, 0, 0, 0))
        ax.imshow(overlay, extent=extent, origin="upper", cmap=cmap_hot, vmin=0, vmax=1, alpha=0.75)
        ax.set_xlim(CFG.CRATER_LON - 0.04, CFG.CRATER_LON + 0.04)
        ax.set_ylim(CFG.CRATER_LAT - 0.04, CFG.CRATER_LAT + 0.04)
        draw_crater_rings(ax)
        record = swir_table.loc[swir_table.scene_date == scene.scene.date].iloc[0]
        ax.set_title(f"{scene.scene.date} ({scene.scene.group})\n"
                     f"hot={int(record.b12_hot_raw_px):,} px | cloud={record.b12_hot_cloud_labeled_pct:.2f}%",
                     fontsize=9.5)
        ax.tick_params(labelsize=7)
        del b12, hot

    fig.suptitle("SWIR thermal anomalies (B12 > 0.5) per date — 2 km / 3.5 km rings",
                 fontsize=15, fontweight="bold")
    fig.text(0.99, 0.01, CFG.ATTRIBUTION, ha="right", va="bottom", fontsize=9.5, color="#333333")
    fig.tight_layout(rect=[0, 0.03, 1, 0.94])
    return _save(fig, "04_swir_maps_per_date.png")


def plot_swir_direction(swir_table: pd.DataFrame) -> Path:
    """Save the eight-sector direction bar chart."""
    fig, axes = plt.subplots(2, 4, figsize=(20, 9))
    for idx, (ax, (_, record)) in enumerate(zip(axes.flat, swir_table.iterrows())):
        counts = [
            int(record[f"b12_hot_bearing_{word}_within_3500m_px"])
            for word in SECTOR_WORDS
        ]
        ax.bar(range(8), counts, color="#d35400", edgecolor="white")
        ax.set_xticks(range(8))
        ax.set_xticklabels(SECTOR_LABELS, fontsize=8)
        ax.set_title(str(record["scene_date"]), fontsize=10, fontweight="bold")
        ax.set_ylabel("Pixel count" if idx == 0 else "")
        ax.grid(axis="y", linestyle=":", alpha=0.5)
    fig.suptitle("SWIR hot-pixel direction relative to the crater (8 sectors)",
                 fontsize=15, fontweight="bold")
    fig.tight_layout(rect=[0, 0.03, 1, 0.94])
    return _save(fig, "04_swir_direction_rose.png")


def plot_landsat_comparison(
    extent: tuple[float, float, float, float],
    ls_ndvi_before: np.ndarray,
    ls_ndvi_after: np.ndarray,
    ls_b7_before: np.ndarray,
    ls_b7_after: np.ndarray,
    s2_ndvi_before: np.ndarray | None = None,
    s2_ndvi_after: np.ndarray | None = None,
    corr_before: float = float("nan"),
    corr_after: float = float("nan"),
    ls_dndvi_median: float = float("nan"),
) -> Path:
    """Save a 2x3 cross-sensor comparison panel (Sentinel-2 vs Landsat 8/9)."""
    fig, axes = plt.subplots(2, 3, figsize=(18, 11))
    ndvi_panels = [
        (axes[0, 0], s2_ndvi_before, "Sentinel-2 NDVI (Before)"),
        (axes[0, 1], ls_ndvi_before, "Landsat 9 NDVI (Before, 2026-09-18)"),
        (axes[1, 0], s2_ndvi_after, "Sentinel-2 NDVI (After)"),
        (axes[1, 1], ls_ndvi_after, "Landsat 9 NDVI (After, 2026-10-20)"),
    ]
    for ax, arr, title in ndvi_panels:
        if arr is not None:
            im = ax.imshow(arr, extent=extent, origin="upper", cmap="RdYlGn", vmin=-0.2, vmax=0.9)
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
        else:
            ax.text(0.5, 0.5, "N/A", ha="center", va="center", transform=ax.transAxes)
        draw_crater_rings(ax)
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.tick_params(labelsize=8)

    swir_panels = [
        (axes[0, 2], ls_b7_before, "Landsat 9 SWIR-2 B7 (Before, Crater Zoom)"),
        (axes[1, 2], ls_b7_after, "Landsat 9 SWIR-2 B7 (After, Crater Zoom)"),
    ]
    for ax, arr, title in swir_panels:
        im = ax.imshow(arr, extent=extent, origin="upper", cmap="inferno", vmin=0.0, vmax=1.2)
        ax.set_xlim(CFG.CRATER_LON - 0.04, CFG.CRATER_LON + 0.04)
        ax.set_ylim(CFG.CRATER_LAT - 0.04, CFG.CRATER_LAT + 0.04)
        draw_crater_rings(ax)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.tick_params(labelsize=8)

    fig.suptitle(
        f"Cross-Sensor Comparison: Sentinel-2 L2A vs Landsat 9 L1TP "
        f"(r_before={corr_before:.4f}, r_after={corr_after:.4f}, Landsat dNDVI_med={ls_dndvi_median:+.4f})",
        fontsize=13.5,
        fontweight="bold",
    )
    fig.text(0.99, 0.01, f"{CFG.ATTRIBUTION} | Landsat: USGS/Copernicus", ha="right", va="bottom", fontsize=9, color="#333333")
    fig.tight_layout(rect=[0, 0.03, 1, 0.94])
    return _save(fig, "05_landsat_comparison.png")
