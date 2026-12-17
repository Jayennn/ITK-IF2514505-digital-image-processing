# `landsat_comparison` — Pembanding Landsat 8/9 Collection 2 Level-2 (`L2SP`)

Folder ini disiapkan untuk menampung **1 pasang citra Landsat 8/9 OLI/TIRS Collection 2 Level-2 (`L2SP`, Surface Reflectance)** sebagai data pembanding lintas-sensor terhadap rangkaian citra utama Sentinel-2 L2A Gunung Ibu.

## Spesifikasi AOI (Identik dengan Sentinel-2)

| Parameter | Nilai |
| --- | --- |
| Referensi GeoJSON | `../../aoi_gunung_ibu.geojson` |
| Lokasi | Gunung Ibu, Kab. Halmahera Barat, Maluku Utara |
| CRS | `EPSG:4326` (atau `WGS 84 / UTM Zone 52N`, lalu reproject/clip ke AOI) |
| Bounding Box (lon/lat) | `127.5519, 1.4177` s.d. `127.7119, 1.5777` |
| Titik Kawah | `1.488° LU, 127.630° BT` |

## Rentang Tanggal Target

| Kelompok | Target Utama | Rentang Tanggal Kandidat | Keterangan |
| --- | --- | --- | --- |
| `before` | Mendekati `2026-09-21` | `2026-08-22` s.d. `2026-09-26` | Pilih 1 scene paling bebas awan di sekitar kawah (WRS-2 Path/Row mencakup Halmahera Barat) |
| `after` | Mendekati `2026-10-21` | `2026-10-21` s.d. `2026-11-30` | Pilih 1 scene paling bebas awan dengan selisih ≤ 120 hari dari pasangan `Sebelum` |

## Sumber Unduhan & Kanal yang Diperlukan

Unduh produk **Landsat 8/9 OLI/TIRS C2 L2 (`L2SP`)** melalui [USGS EarthExplorer](https://earthexplorer.usgs.gov/) atau [Copernicus Browser](https://browser.dataspace.copernicus.eu/):

- **Kanal spektral Surface Reflectance (`SR`):**
  - `SR_B2` (Blue), `SR_B3` (Green), `SR_B4` (Red), `SR_B5` (NIR), `SR_B6` (SWIR 1), `SR_B7` (SWIR 2)
- **Kanal kualitas / cloud masking:**
  - `QA_PIXEL` (bitmask awan, bayangan awan, dan cirrus)

## Rencana Struktur Penempatan File

```text
datasets/landsat_comparison/
├── README.md
├── before/     # Letakkan file GeoTIFF Landsat 8/9 L2SP sebelum erupsi di sini
└── after/      # Letakkan file GeoTIFF Landsat 8/9 L2SP sesudah erupsi di sini
```

## Data Pembanding yang Sudah Terpasang

Folder `before/` dan `after/` telah diisi 1 pasang citra **Landsat 8/9 OLI/TIRS Collection 2 Level-1 (`L1TP`, reflektans TOA 32-bit float)** yang diekspor melalui Copernicus Browser (*Analytical*, terpotong sesuai `aoi_gunung_ibu.geojson` dalam `EPSG:4326`, ukuran `594 × 594` piksel):

| Kelompok | Tanggal | Waktu UTC | Path / Row | Produk / Level | Kanal Tersedia |
| --- | --- | --- | --- | --- | --- |
| `before/` | `2026-09-18` | `01:43:54` | `110 / 059` | Landsat 9 OLI/TIRS `L1TP` (TOA) | `B04`, `B05`, `B06`, `B07`, `True_color` |
| `after/` | `2026-10-20` | `01:44:03` | `110 / 059` | Landsat 9 OLI/TIRS `L1TP` (TOA) | `B04`, `B05`, `B06`, `B07`, `True_color` |

> Catatan: Karena ekspor *Analytical* Copernicus Browser untuk `Landsat 8-9 L1` tidak menyertakan berkas bitmask `QA_PIXEL` (`L2SP`), `utils/landsat.py` tetap mendukung baik penamaan `SR_B4`–`SR_B7` (`L2SP`) maupun `_B04_`–`_B07_` (`L1`) tanpa masking awan `QA_PIXEL`. Hasil perbandingan otomatis tersimpan di `output/tables/05_landsat_comparison.csv`.

> Catatan Git: `.gitignore` proyek mengabaikan `*.tif` dan `*.tiff` di luar pengecualian `!datasets/**`; ukuran tiap berkas Landsat yang sudah terpotong AOI adalah `~1,2 MB` (`~3,6 MB` untuk `True_color`).
