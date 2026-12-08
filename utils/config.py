"""Project configuration for the Mount Ibu land-change analysis.

All paths, constants, and scene metadata live here so notebook cells never
carry duplicated numbers or folder names.
"""

from dataclasses import dataclass
from datetime import date
from pathlib import Path


@dataclass(frozen=True)
class Scene:
    """One final Sentinel-2 L2A scene and its Copernicus catalogue metadata."""

    folder: str       # "2026-09-06_alternate2"
    group: str        # "before" | "after"
    role: str         # "primary" | "alternate1..3"
    date: str         # "YYYY-MM-DD"
    utc: str          # UTC acquisition time
    mission: str      # "S2B" | "S2C"
    baseline: str     # "N0512" | "N0513"
    product_id: str   # Copernicus .SAFE product name

    @property
    def stem(self) -> str:
        return f"{self.date}-00_00_{self.date}-23_59_Sentinel-2_L2A"

    @property
    def path(self) -> Path:
        return CFG.DATASET_DIR / self.group / self.folder

    def file(self, key: str) -> Path:
        return self.path / f"{self.stem}_{CFG.FILE_SUFFIX[key]}"

    @property
    def files(self) -> dict[str, Path]:
        return {key: self.file(key) for key in CFG.FILE_SUFFIX}

    @property
    def acquired(self) -> date:
        return date.fromisoformat(self.date)

    @property
    def group_label(self) -> str:
        return CFG.GROUP_LABELS[self.group]

    @property
    def role_label(self) -> str:
        return self.role.replace("alternate", "alternate ").title()


class CFG:
    """Single source of truth for paths, bands, scenes, and analysis thresholds."""
    ROOT = Path.cwd()
    DATASET_DIR = ROOT / "datasets"
    OUTPUT_DIR = ROOT / "output"
    TABLES_DIR = OUTPUT_DIR / "tables"
    FIGURES_DIR = OUTPUT_DIR / "figures"
    ARRAYS_DIR = OUTPUT_DIR / "arrays"
    FINAL_SUMMARY_CSV = TABLES_DIR / "05_quantitative_summary.csv"
    FINAL_ARRAYS_NPZ = ARRAYS_DIR / "05_mount_ibu_analysis_arrays.npz"
    AOI_PATH = ROOT / "aoi_gunung_ibu.geojson"
    # AUDIT_CSV = DATASET_DIR / "audit_kandidat.csv"
    LANDSAT_DIR = DATASET_DIR / "landsat_comparison"

    SPECTRAL_BANDS = ("B02", "B03", "B04", "B08", "B11", "B12")
    FILE_SUFFIX = {
        "B02": "B02_(Raw).tiff",
        "B03": "B03_(Raw).tiff",
        "B04": "B04_(Raw).tiff",
        "B08": "B08_(Raw).tiff",
        "B11": "B11_(Raw).tiff",
        "B12": "B12_(Raw).tiff",
        "SCL": "Scene_classification_map_.tiff",
        "TCI": "True_color.tiff",
    }
    REQUIRED_KEYS = SPECTRAL_BANDS + ("SCL", "TCI")
    BAND_LABELS = {
        "B02": "B02 (Blue)",
        "B03": "B03 (Green)",
        "B04": "B04 (Red)",
        "B08": "B08 (NIR)",
        "B11": "B11 (SWIR 1)",
        "B12": "B12 (SWIR 2)",
    }

    CRS = "EPSG:4326"
    SHAPE = (1782, 1781)  # (rows, columns)
    PIXEL_M = 10.0


    CRATER_LAT, CRATER_LON = 1.49496, 127.63281  # crater centre for the 3.5 km audit
    CRATER_RADIUS_M = 3500
    CRATER_MARKER = (1.49496, 127.63281)  # crater marker on the AOI map


    MAX_CLOUD_PCT = 20.0
    MAX_PAIR_DAYS = 120

    # Analysis thresholds for stages 4-6; existing attributes remain unchanged.
    VEG_NDVI_MIN = 0.30
    OTSU_MIN_DNDVI = 0.0
    MORPH_KERNEL_PX = 3
    MIN_PATCH_PX = 10
    ELONGATION_MIN = 1.5
    ORIENTATION_RESULTANT_MIN = 0.30
    CRATER_RADIUS_TEST_M = 2000
    SWIR_B12_HOT = 0.50
    SWIR_MIN_CLUSTER_PX = 5
    SWIR_BEARING_SECTORS = 8


    SCL_PALETTE = {
        (0, 0, 0): 0, (255, 0, 0): 1, (47, 47, 47): 2, (100, 50, 0): 3,
        (0, 160, 0): 4, (255, 230, 90): 5, (0, 0, 255): 6, (128, 128, 128): 7,
        (192, 192, 192): 8, (255, 255, 255): 9, (100, 200, 255): 10, (255, 150, 255): 11,
    }
    SCL_CLOUD = (3, 8, 9, 10)
    SCL_INVALID = (0, 1, 3, 8, 9, 10, 255)

    ATTRIBUTION = "Contains modified Copernicus Sentinel data 2026"
    GROUP_LABELS = {"before": "Sebelum", "after": "Sesudah"}
    MONTHS_ID = (
        "Januari", "Februari", "Maret", "April", "Mei", "Juni",
        "Juli", "Agustus", "September", "Oktober", "November", "Desember",
    )
    MONTHS_ABBR = (
        "Jan", "Feb", "Mar", "Apr", "Mei", "Jun",
        "Jul", "Agu", "Sep", "Okt", "Nov", "Des",
    )

    SCENES = (
        Scene("2026-09-21_primary", "before", "primary", "2026-09-21", "01:54:01 UTC", "S2C", "N0512",
              "S2C_MSIL2A_20260921T015401_N0512_R117_T52NCG_20260921T054819.SAFE"),
        Scene("2026-09-26_alternate1", "before", "alternate1", "2026-09-26", "01:53:59 UTC", "S2B", "N0513",
              "S2B_MSIL2A_20260926T015359_N0513_R117_T52NCG_20260926T044215.SAFE"),
        Scene("2026-09-06_alternate2", "before", "alternate2", "2026-09-06", "01:53:59 UTC", "S2B", "N0512",
              "S2B_MSIL2A_20260906T015359_N0512_R117_T52NCG_20260906T044739.SAFE"),
        Scene("2026-08-22_alternate3", "before", "alternate3", "2026-08-22", "01:54:01 UTC", "S2C", "N0512",
              "S2C_MSIL2A_20260822T015401_N0512_R117_T52NCG_20260822T054809.SAFE"),
        Scene("2026-10-21_primary", "after", "primary", "2026-10-21", "01:54:01 UTC", "S2C", "N0513",
              "S2C_MSIL2A_20261021T015401_N0513_R117_T52NCG_20261021T054755.SAFE"),
        Scene("2026-11-30_alternate1", "after", "alternate1", "2026-11-30", "01:56:21 UTC", "S2C", "N0513",
              "S2C_MSIL2A_20261130T015621_N0513_R117_T52NCG_20261130T053303.SAFE"),
        Scene("2026-10-26_alternate2", "after", "alternate2", "2026-10-26", "01:53:59 UTC", "S2B", "N0513",
              "S2B_MSIL2A_20261026T015359_N0513_R117_T52NCG_20261026T043733.SAFE"),
        Scene("2026-11-10_alternate3", "after", "alternate3", "2026-11-10", "01:56:21 UTC", "S2C", "N0513",
              "S2C_MSIL2A_20261110T015621_N0513_R117_T52NCG_20261110T054604.SAFE"),
    )

    REFERENCE_PAIRS = {
        "P6": ("2026-09-06_alternate2", "2026-10-21_primary"),
        "P7": ("2026-08-22_alternate3", "2026-10-21_primary"),
    }

    @classmethod
    def scene(cls, folder: str) -> Scene:
        return next(s for s in cls.SCENES if s.folder == folder)

    @classmethod
    def by_role(cls, group: str, role: str) -> Scene:
        return next(s for s in cls.SCENES if s.group == group and s.role == role)

    @classmethod
    def comparison_pairs(cls) -> list[tuple[str, str]]:
        alternates = ("alternate1", "alternate2", "alternate3")
        before_primary = cls.by_role("before", "primary").folder
        after_primary = cls.by_role("after", "primary").folder
        return (
            [(before_primary, after_primary)]
            + [(before_primary, cls.by_role("after", r).folder) for r in alternates]
            + [(cls.by_role("before", r).folder, after_primary) for r in alternates]
        )


def format_date_id(value: date, with_year: bool = True) -> str:
    text = f"{value.day} {CFG.MONTHS_ABBR[value.month - 1]}"
    return f"{text} {value.year}" if with_year else text


for _output_directory in (CFG.TABLES_DIR, CFG.FIGURES_DIR, CFG.ARRAYS_DIR):
    _output_directory.mkdir(parents=True, exist_ok=True)
