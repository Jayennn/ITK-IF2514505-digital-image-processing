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

> Catatan: `.gitignore` proyek mengabaikan `*.tif` dan `*.tiff` di luar pengecualian `!datasets/**`, sehingga jika folder `before/` dan `after/` diisi file GeoTIFF mentah, pastikan ukuran file tetap dalam batas repositori Git atau simpan arsip mentahnya di Google Drive kelompok.
