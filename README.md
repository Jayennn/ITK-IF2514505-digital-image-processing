# Analisis Perubahan Lahan Gunung Ibu dengan Citra Sentinel-2

Tugas besar mata kuliah Pengolahan Citra Digital (IF2514505).
Proyek ini membandingkan citra Sentinel-2 L2A sebelum dan sesudah aktivitas erupsi Gunung Ibu
(Kab. Halmahera Barat, Maluku Utara) melalui komposit band, cloud masking, dan indeks spektral (NDVI, NDBI, MNDWI).

## Latar Belakang & Sitasi Kejadian

Gunung Ibu merupakan gunung api aktif tipe stratovolcano di Kabupaten Halmahera Barat, Provinsi Maluku Utara (`1.488° LU, 127.630° BT`). Sepanjang tahun 2026, aktivitas vulkanik Gunung Ibu dipantau secara intensif oleh **Pusat Vulkanologi dan Mitigasi Bencana Geologi (PVMBG), Badan Geologi – Kementerian Energi dan Sumber Daya Mineral (ESDM)** yang mencatat rangkaian erupsi eksplosif dan emisi kolom abu vulkanik di sekitar kawah puncak. Kondisi ini mendorong perlunya pemantauan perubahan tutupan lahan, vegetasi terdampak, serta sebaran material vulkanik menggunakan citra penginderaan jauh multispektral sebelum dan sesudah periode erupsi (September–November 2026).

**Sitasi & Sumber Data:**
- **Kejadian Erupsi:** Pusat Vulkanologi dan Mitigasi Bencana Geologi (PVMBG), Badan Geologi Kementerian ESDM (2026). *Laporan Aktivitas Gunung Api Ibu (Halmahera Barat, Maluku Utara) melalui MAGMA Indonesia*.
- **Citra Satelit:** European Space Agency (ESA) / Copernicus Sentinel-2 L2A (2026), diunduh melalui Copernicus Data Space Ecosystem (`Contains modified Copernicus Sentinel data 2026`).

## Tautan Google Drive / Arsip Lampiran

Arsip lengkap visualisasi lampiran laporan (peta lokasi AOI dan 8 grid kombinasi band) serta cadangan file pendukung tersedia pada tautan Google Drive kelompok berikut:

- **Google Drive Kelompok:** `https://drive.google.com/drive/folders/17BSy2HVY5dx6iPkwHhSPfrp5L0LBYhD8?usp=sharing`

## Struktur Proyek

```
.
├── main.ipynb               # Notebook utama: audit data, peta AOI, pembacaan band, komposit, indeks
├── aoi_gunung_ibu.geojson   # Batas AOI (EPSG:4326), pusat 1.4977, 127.6319
├── datasets/
│   ├── README.md            # Penjelasan band, metadata lengkap scene, susunan final, matriks pasangan
│   ├── audit_kandidat.csv   # Output sel audit lengkap di main.ipynb
│   ├── Sebelum_Utama/       # 2026-09-21  (+ Sebelum_Cadangan1..3)
│   ├── Sesudah_Utama/       # 2026-10-21  (+ Sesudah_Cadangan1..3)
│   └── Landsat_Pembanding/  # Panduan akuisisi 1 pasang pembanding Landsat 8/9 L2SP
├── output/                  # Hasil gambar: peta_aoi_gunung_ibu.png & 8 band-combination_*.png (tidak dilacak git)
└── requirements.txt
```

Setiap folder scene berisi 8 GeoTIFF: `B02`, `B03`, `B04`, `B08`, `B11`, `B12`, `Scene_classification_map_` (SCL) dan `True_color`.
Penjelasan band dan hasil audit ada di [`datasets/README.md`](datasets/README.md).

## Instalasi

```powershell
python -m venv venv
venv\Scripts\activate
pip install -r requirements.txt
```

Buka `main.ipynb` dengan kernel dari `venv`, lalu jalankan sel dari atas ke bawah.

## Alur Notebook

1. **Import library**: OpenCV, NumPy, Matplotlib, scikit-image, rasterio.
2. **Audit Akuisisi Data**: memeriksa 8 folder final, yaitu kelengkapan 8 file, dimensi 1781×1782, ukuran piksel 10 m (0,01 ha), CRS EPSG:4326, Product ID & jam akuisisi UTC (katalog Copernicus), level pemrosesan Sentinel-2 L2A, duplikasi antar-folder, tutupan awan (seluruh AOI dan radius 3,5 km dari kawah), serta matriks 7 pasangan.
   Hasilnya ditulis ke `datasets/audit_kandidat.csv`.
3. **Peta Lokasi AOI**: memuat `aoi_gunung_ibu.geojson` di atas citra *True Color* `Sesudah_Utama` (21 Okt 2026) lengkap dengan penanda kawah Gunung Ibu (`1.488° LU, 127.630° BT`), grid `EPSG:4326`, *scale bar* (km), dan atribusi Copernicus ke `output/peta_aoi_gunung_ibu.png`.
4. **`Sentinel2Scene`**: memuat band, menyelaraskan resolusi ke B04, serta menyediakan `cloud_mask` (dilasi 1 piksel dari SCL), `apply_cloud_mask()`, dan `clean_stack()`.
5. **Komposit band**: grid 10 kombinasi band dibuat untuk ke-8 scene (`SCENE_FOLDERS`), masing-masing disimpan ke
   `output/band-combination_<nama_folder>.png` dengan judul peran, tanggal akuisisi, dan atribusi `"Contains modified Copernicus Sentinel data 2026"`.
   `SCENE_DIR` (default `Sebelum_Utama`) menentukan scene aktif untuk analisis satu scene (`scene`, `stack`).
6. **Eksplorasi Dataset (Tahap 2)**: statistik deskriptif 6 kanal pada **P6** & **P7** (`output/statistik_kanal_eksplorasi.csv`), audit piksel NoData/`<= 0` & kelas SCL pada 8 scene, serta 3 grafik (`output/eksplorasi_1_histogram_kanal.png`, `output/eksplorasi_2_komposisi_scl_awan.png`, `output/eksplorasi_3_perbandingan_visual_p6_p7.png`).
7. **Prapemrosesan (Tahap 3)**: verifikasi presisi AOI & skala BOA L2A, cloud masking SCL + dilasi 1 piksel, normalisasi radiometrik antarwaktu berbasis regresi linear *Pseudo-Invariant Features* (PIF) untuk **P6** & **P7**, serta bukti visual `output/prapemrosesan_before_after.png`.
8. **Indeks Spektral & Anomali Panas SWIR (Tahap 4 Bagian 1)**: menghitung `NDVI`, `NDBI`, `MNDWI`, `ΔNDVI`, `ΔNDBI`, metrik SWIR (`B12 - B11`, `B12 / B11`, kandidat anomali `B12 > 0,5`), menghasilkan `output/peta_indeks_ndvi_ndbi_mndwi.png` dan `output/peta_anomali_panas_swir.png`, serta mengekspor array bersih ke `output/indeks_siap_segmentasi_p6_p7.npz`.

## Struktur Array Siap Segmentasi (`output/indeks_siap_segmentasi_p6_p7.npz`)

Untuk melanjutkan ke **Tahap 4 (Bagian 2: Segmentasi Otsu, Morfologi & Ekstraksi Fitur)**, jalankan `main.ipynb` hingga sel terakhir untuk menghasilkan `output/indeks_siap_segmentasi_p6_p7.npz` (~179 MB). Seluruh array spasial berdimensi `(1782, 1781)` (`CRS = EPSG:4326`, nilai tak valid/awan/bayangan bertanda `np.nan`):

| Kelompok Kunci | Nama Kunci | Tipe | Keterangan |
| --- | --- | --- | --- |
| Indeks P6 (Utama) | `NDVI_before`, `NDVI_after`, `dNDVI`, `NDBI_before`, `NDBI_after`, `dNDBI`, `MNDWI_after`, `MNDWI_before_p6` | `float32` | Indeks bersih & ter-normalisasi PIF untuk **P6** (`6 Sep → 21 Okt`) |
| Indeks P7 (Pembanding) | `NDVI_before_p7`, `dNDVI_p7`, `NDBI_before_p7`, `dNDBI_p7`, `MNDWI_before_p7` | `float32` | Indeks bersih & ter-normalisasi PIF untuk **P7** (`22 Agu → 21 Okt`) |
| Kanal & Metrik SWIR | `B12_before`, `B12_after`, `SWIR_diff_after`, `SWIR_diff_before_p6`, `SWIR_ratio_after`, `B12_before_p7`, `SWIR_diff_before_p7` | `float32` | Reflektans `B12`, selisih `B12 - B11`, dan rasio `B12 / B11` |
| Mask Boolean | `valid_mask_p6`, `valid_mask_p7`, `mask_radius_35km` | `bool` | `True` = piksel bersih bersama / dalam radius `3,5 km` dari kawah |
| Metadata Geospasial | `transform` (`float64[6]`), `crs` (`"EPSG:4326"`), `bounds` (`[left, bottom, right, top]`), `pixel_area_ha`, `crater_lat`, `crater_lon`, `radius_m` | `float64`/`str` | Parameter transformasi afine, luas efektif `~0,00993 ha/piksel`, dan koordinat kawah (`1.488, 127.630`) |

```python
import numpy as np
data = np.load("output/indeks_siap_segmentasi_p6_p7.npz")
dndvi = data["dNDVI"]               # siap untuk Otsu pada piksel data["valid_mask_p6"]
px_ha = float(data["pixel_area_ha"])
```

## Dataset: 1 Utama + 3 Cadangan

| Folder | Tanggal | Misi | Baseline | Awan AOI | Awan radius 3,5 km |
| --- | --- | --- | --- | ---: | ---: |
| `Sebelum_Utama` | 2026-09-21 | S2C | N0512 | 69,87% | 80,49% |
| `Sebelum_Cadangan1` | 2026-09-26 | S2B | N0513 | 49,86% | 74,90% |
| `Sebelum_Cadangan2` | 2026-09-06 | S2B | N0512 | 7,96% | 18,07% |
| `Sebelum_Cadangan3` | 2026-08-22 | S2C | N0512 | 16,35% | 14,34% |
| `Sesudah_Utama` | 2026-10-21 | S2C | N0513 | 2,86% | 11,94% |
| `Sesudah_Cadangan1` | 2026-11-30 | S2C | N0513 | 40,72% | 55,42% |
| `Sesudah_Cadangan2` | 2026-10-26 | S2B | N0513 | 28,39% | 59,39% |
| `Sesudah_Cadangan3` | 2026-11-10 | S2C | N0513 | 53,22% | 82,86% |

**7 pasangan perbandingan, semuanya ≤ 120 hari:**

| Pasangan | Sebelum | Sesudah | Selisih |
| --- | --- | --- | ---: |
| P1 | `Sebelum_Utama` | `Sesudah_Utama` | 30 hari |
| P2 | `Sebelum_Utama` | `Sesudah_Cadangan1` | 70 hari |
| P3 | `Sebelum_Utama` | `Sesudah_Cadangan2` | 35 hari |
| P4 | `Sebelum_Utama` | `Sesudah_Cadangan3` | 50 hari |
| P5 | `Sebelum_Cadangan1` | `Sesudah_Utama` | 25 hari |
| P6 | `Sebelum_Cadangan2` | `Sesudah_Utama` | 45 hari |
| P7 | `Sebelum_Cadangan3` | `Sesudah_Utama` | 60 hari |

Detail lengkap dan catatan awan ada di [`datasets/README.md`](datasets/README.md).
