# Mount Ibu Land-Change Analysis with Sentinel-2

## 1. Project Overview

This project measures vegetation change and short-wave infrared (SWIR) anomalies around Mount Ibu. The analysis compares Sentinel-2 L2A scenes from before and after the 2026 eruption sequence.

The project answers four questions:

- How much vegetation does the eruption damage?
- Does the damage concentrate near the crater?
- Do the damage patches have a preferred orientation?
- Do SWIR thermal anomalies appear near the crater?

**Study area.** Mount Ibu is a stratovolcano in West Halmahera Regency, North Maluku, Indonesia. The crater reference point is `1.49496° N, 127.63281° E`. The area of interest (AOI) spans `127.5519° E–127.7119° E` and `1.4177° N–1.5777° N`.

**Data source.** The project uses Sentinel-2 L2A surface-reflectance products. Each scene provides six spectral bands (`B02`, `B03`, `B04`, `B08`, `B11`, `B12`), the Scene Classification Layer (SCL), and a true-colour image. The pixel size is 10 m. The coordinate reference system is WGS 84 (`EPSG:4326`).

**Attribution.** `Contains modified Copernicus Sentinel data 2026`

**Google Drive archive.** Project visual attachments and backup files: [Google Drive Kelompok](https://drive.google.com/drive/folders/17BSy2HVY5dx6iPkwHhSPfrp5L0LBYhD8?usp=sharing)

## 2. Repository and Module Structure

| Path | Purpose |
| --- | --- |
| `main.ipynb` | Runs the full workflow from data audit to final archive. |
| `datasets/` | Stores eight scene folders. Each folder holds eight GeoTIFF files. |
| `datasets/README.md` | Documents the bands, scene metadata, and comparison pairs. |
| `aoi_gunung_ibu.geojson` | Defines the AOI boundary in `EPSG:4326`. |
| `utils/config.py` | Defines paths, scene metadata, crater coordinates, and thresholds. |
| `utils/raster.py` | Reads GeoTIFF files and aligns them to one reference grid. |
| `utils/masking.py` | Decodes SCL colours and builds the cloud mask. |
| `utils/s2scene.py` | Provides the scene facade and dataset audit tables. |
| `utils/composites.py` | Renders percentile-stretched RGB composites. |
| `utils/spatial.py` | Computes geodesic pixel area, crater distance, and bearing. |
| `utils/vegetation.py` | Runs PIF normalization, NDVI change, Otsu segmentation, and damage analysis. |
| `utils/patches.py` | Extracts damage patches and tests the crater-radius hypothesis. |
| `utils/swir.py` | Detects B12 thermal anomalies and cluster geometry. |
| `utils/landsat.py` | Aligns optional Landsat 8/9 L2SP scenes to the AOI grid for cross-sensor comparison. |
| `utils/plotting.py` | Builds every PNG figure. |
| `utils/reporting.py` | Writes the summary table, the final NPZ archive, and the output tree. |
| `output/` | Holds all generated tables, figures, and arrays. |
| `output/README.md` | Maps every output file by stage and type. |
| `docs/` | Holds report drafts. |

## 3. How to Run

1. Open a terminal in the project root.
2. Create the virtual environment: `python -m venv .venv`.
3. Activate the environment on Linux or macOS: `source .venv/bin/activate`.
4. Activate the environment on Windows: `.venv\Scripts\activate`.
5. Install the dependencies: `pip install -r requirements.txt`.
6. Start Jupyter Lab: `jupyter lab main.ipynb`.
7. Select the `.venv` kernel.
8. Run all cells from top to bottom.

The notebook clears flat files in `output/` at the start. It then regenerates every table, figure, and array. Run the complete notebook to keep the outputs consistent.

Caution: the cleanup step also removes `output/README.md`. Keep a copy outside `output/` before a full run. The subfolder README files stay in place.

Optional: the `.envrc` file activates `.venv` on directory entry. Run `direnv allow .` once to enable it.

### Core Environment Versions

Pinned in `requirements.txt` (tested on `Python 3.12.10`):

- `numpy==2.5.5`
- `pandas==3.1.2`
- `scipy==1.18.1`
- `rasterio==1.5.2`
- `opencv-python==5.1.0.95`
- `scikit-image==0.26.0`
- `matplotlib==3.11.2`

## 4. Analysis Workflow

The notebook processes the data in six stages. Each stage writes files with a matching numeric prefix.

| Stage | Name | Main input | Main output |
| --- | --- | --- | --- |
| `00` | Data audit and exploration | Raw scenes and AOI | Dataset tables, AOI map, band composites, exploration figures |
| `01` | Cloud audit and pair gate | SCL maps | Cloud table, pair gate table, SCL verification figure |
| `02` | Vegetation loss | Primary pair and sensitivity pair | PIF tables, Otsu tables, area tables, damage maps |
| `03` | Patch geometry and radius test | Damage masks | Patch tables, geometry summary, hypothesis table, patch figure |
| `04` | SWIR thermal anomalies | B11 and B12 bands | Per-date SWIR tables, cluster table, SWIR figures |
| `05` | Consolidation | All stage results | Summary CSV and NPZ archive |

**Primary pair (P6).** `2026-09-06_alternate2` to `2026-10-21_primary`, 45 days.

**Sensitivity pair (P7).** `2026-08-22_alternate3` to `2026-10-21_primary`, 60 days.

Both pairs pass the cloud gate. The gate requires cloud cover at or below 20% within 3.5 km of the crater. The gate also requires a scene interval of at most 120 days.

**Sign convention.** `dNDVI = NDVI_before - NDVI_after`. A positive value means vegetation loss. A negative value means vegetation gain.

## 5. Output Directory Guide

`output/` contains 43 generated data files in three subfolders.

| Subfolder | Content | Count | Documentation |
| --- | --- | ---: | --- |
| `output/tables/` | CSV tables with statistics and test results | 20 | [`output/tables/README.md`](output/tables/README.md) |
| `output/figures/` | PNG maps, panels, and charts | 22 | [`output/figures/README.md`](output/figures/README.md) |
| `output/arrays/` | One compressed NumPy archive | 1 | [`output/arrays/README.md`](output/arrays/README.md) |

The filename prefix gives the stage: `00_` to `05_`. A file with prefix `02_` belongs to the vegetation-loss stage. A file with prefix `05_` belongs to the consolidation stage.

`00_` covers the audit and exploration stage. The remaining prefixes follow the analysis order.

## 6. Detailed Output Documentation

Read [`output/README.md`](output/README.md) for the file index and the stage map. Each subfolder README gives the purpose and content of every file, plus reading guidance for figures and arrays.

## 7. Analysis and Evaluation (Member 3)

The downstream analysis notebook is [`03_analysis_evaluation.ipynb`](03_analysis_evaluation.ipynb). It reads `output/` and writes its own tables, figures, and a 150-point ground-truth worksheet to [`docs/analysis/`](docs/analysis/).

Run it after `main.ipynb`:

```powershell
python analysis_evaluation.py
jupyter lab 03_analysis_evaluation.ipynb
```

The narrative draft is [`docs/analisis_orang3.md`](docs/analisis_orang3.md). It covers threshold and morphology sensitivity, spatial distribution, patch geometry, SWIR cloud-validity, P6-vs-P7 consistency, and the ground-truth protocol. It does not modify `main.ipynb` or `utils/`.
