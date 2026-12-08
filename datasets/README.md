## Penting!
Sebelum ngoding baca dulu ya `README.md` ini. Kita harus mengenali fungsi setiap file pada table di bawah ini ya.

| Nama File | Jenis Band | Fungsi Utama |
| --- | --- | --- |
| `B02_(RAW)` | Blue (Biru) | Visual warna asli, deteksi air dangkal dan atmosfer |
| `B03_(Raw)` | Green (Hijau) | Kesehatan vegetasi, indeks badan air (NDWI/MNDWI) |
| `B04_(Raw)` | Red (Merah) | Klorofil tanaman, indeks vegetasi (NDVI) |
| `B08_(Raw)` | NIR (Inframerah Dekat) | Biomassa vegetasi, batas darat dan air |
| `B11_(Raw)` | SWIR 1 (Inframerah Pendek 1) | Kelembapan tanah/tanaman, area terbangun (NDBI) |
| `B12_(Raw)` | SWIR 2 (Inframerah Pendek 2) | Deteksi panas/material vulkanik, burn area, mineral |
| `Scene_classification_map_` | SCL (Peta Klasifikasi) | Mendeteksi awan, bayangan awan, dan air untuk cloud masking |
| `True_color` | Komposit RGB | Hanya untuk dilihat sebagai peta dasar visual (jangan dipakai menghitung indeks) |

## Spesifikasi Data

| Item | Nilai |
| --- | --- |
| Sumber & Level Pemrosesan | **Sentinel-2 L2A** (Copernicus Data Space Ecosystem / Browser), unduhan GeoTIFF float32 |
| AOI | `aoi_gunung_ibu.geojson` (root proyek), Gunung Ibu, Halmahera Barat, Maluku Utara |
| Bounding box (lon/lat) | 127.5519, 1.4177 – 127.7119, 1.5777 |
| CRS | `EPSG:4326` |
| Dimensi | `1781 × 1782` piksel (lebar × tinggi) |
| Ukuran piksel | `10 m (0,01 ha)` (resolusi spasial ~0,00009°) |
| Kanal spektral + SCL | 6 kanal spektral (`B02`, `B03`, `B04`, `B08`, `B11`, `B12`) + `SCL` (`Scene_classification_map_`), dilengkapi `True_color` (total 8 file/scene) |
| Pusat kawah untuk audit | lat 1.49, lon 127.63, radius 3,5 km (titik kawah peta AOI: `1.488° LU, 127.630° BT`) |
| Pembanding lintas-sensor | Lihat [`datasets/landsat_comparison/README.md`](landsat_comparison/README.md) untuk panduan 1 pasang Landsat 8/9 L2SP |

> **Catatan SCL:** file `Scene_classification_map_` **tidak** berisi kode kelas. Isinya RGB visualisasi (3 band, nilai 0–1).
> Kelas didapat dengan memetakan warnanya: bayangan awan (100,50,0) = 3, awan sedang (192,192,192) = 8,
> awan tebal (255,255,255) = 9, cirrus (100,200,255) = 10, vegetasi (0,160,0) = 4, tanah terbuka (255,230,90) = 5,
> air (0,0,255) = 6, area gelap (47,47,47) = 2, tak terklasifikasi (128,128,128) = 7.
> Tutupan awan = kelas 3 + 8 + 9 + 10.

## Susunan Final Dataset & Metadata Lengkap Scene (1 primary + 3 alternate)

Semua folder scene dikelompokkan per fase: `datasets/before/` untuk scene pra-erupsi (*Sebelum*) dan `datasets/after/` untuk pasca-erupsi (*Sesudah*).
Nama folder memakai pola `<tanggal_akuisisi>_<peran>`, dengan peran `primary` (akuisisi prioritas) atau `alternate1..3` (kandidat cadangan), mis. `datasets/before/2026-09-06_alternate2`. Peran menandai prioritas akuisisi, bukan pilihan akhir analisis: pasangan acuan **P6/P7** justru memakai scene `alternate` yang paling bebas awan.

Hasil sel **Audit Akuisisi Data** di `main.ipynb` (7 Desember 2026). Detail lengkap tersedia di `datasets/audit_kandidat.csv`.
Product ID, jam akuisisi UTC, misi, dan baseline diambil dari katalog Copernicus Data Space (tile `T52NCG`, orbit relatif `R117`), karena ekspor GeoTIFF Copernicus Browser hanya menyertakan rentang tanggal pada nama dasar file.

| Folder | Kelompok | Tanggal | Jam UTC | Misi | Baseline | Product ID (Copernicus `.SAFE`) | Level | Kanal Spektral + SCL | Dimensi | Piksel | CRS | Awan AOI | Awan R3,5 km | Status audit |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | ---: | ---: | --- |
| `2026-09-21_primary` | Sebelum | 2026-09-21 | 01:54:01 UTC | S2C | N0512 | `S2C_MSIL2A_20260921T015401_N0512_R117_T52NCG_20260921T054819.SAFE` | Sentinel-2 L2A | `B02, B03, B04, B08, B11, B12, SCL` | 1781×1782 | 10 m (0,01 ha) | EPSG:4326 | 69,87% | 80,49% | Lengkap, awan kawah > 20% |
| `2026-09-26_alternate1` | Sebelum | 2026-09-26 | 01:53:59 UTC | S2B | N0513 | `S2B_MSIL2A_20260926T015359_N0513_R117_T52NCG_20260926T044215.SAFE` | Sentinel-2 L2A | `B02, B03, B04, B08, B11, B12, SCL` | 1781×1782 | 10 m (0,01 ha) | EPSG:4326 | 49,86% | 74,90% | Lengkap, awan kawah > 20% |
| `2026-09-06_alternate2` | Sebelum | 2026-09-06 | 01:53:59 UTC | S2B | N0512 | `S2B_MSIL2A_20260906T015359_N0512_R117_T52NCG_20260906T044739.SAFE` | Sentinel-2 L2A | `B02, B03, B04, B08, B11, B12, SCL` | 1781×1782 | 10 m (0,01 ha) | EPSG:4326 | 7,96% | 18,07% | Lengkap |
| `2026-08-22_alternate3` | Sebelum | 2026-08-22 | 01:54:01 UTC | S2C | N0512 | `S2C_MSIL2A_20260822T015401_N0512_R117_T52NCG_20260822T054809.SAFE` | Sentinel-2 L2A | `B02, B03, B04, B08, B11, B12, SCL` | 1781×1782 | 10 m (0,01 ha) | EPSG:4326 | 16,35% | 14,34% | Lengkap |
| `2026-10-21_primary` | Sesudah | 2026-10-21 | 01:54:01 UTC | S2C | N0513 | `S2C_MSIL2A_20261021T015401_N0513_R117_T52NCG_20261021T054755.SAFE` | Sentinel-2 L2A | `B02, B03, B04, B08, B11, B12, SCL` | 1781×1782 | 10 m (0,01 ha) | EPSG:4326 | 2,86% | 11,94% | Lengkap |
| `2026-11-30_alternate1` | Sesudah | 2026-11-30 | 01:56:21 UTC | S2C | N0513 | `S2C_MSIL2A_20261130T015621_N0513_R117_T52NCG_20261130T053303.SAFE` | Sentinel-2 L2A | `B02, B03, B04, B08, B11, B12, SCL` | 1781×1782 | 10 m (0,01 ha) | EPSG:4326 | 40,72% | 55,42% | Lengkap, awan kawah > 20% |
| `2026-10-26_alternate2` | Sesudah | 2026-10-26 | 01:53:59 UTC | S2B | N0513 | `S2B_MSIL2A_20261026T015359_N0513_R117_T52NCG_20261026T043733.SAFE` | Sentinel-2 L2A | `B02, B03, B04, B08, B11, B12, SCL` | 1781×1782 | 10 m (0,01 ha) | EPSG:4326 | 28,39% | 59,39% | Lengkap, awan kawah > 20% |
| `2026-11-10_alternate3` | Sesudah | 2026-11-10 | 01:56:21 UTC | S2C | N0513 | `S2C_MSIL2A_20261110T015621_N0513_R117_T52NCG_20261110T054604.SAFE` | Sentinel-2 L2A | `B02, B03, B04, B08, B11, B12, SCL` | 1781×1782 | 10 m (0,01 ha) | EPSG:4326 | 53,22% | 82,86% | Lengkap, awan kawah > 20% |

Kedelapan folder lengkap 8 file (`nama_dasar_file`: `<YYYY-MM-DD>-00_00_<YYYY-MM-DD>-23_59_Sentinel-2_L2A`), berdimensi `1781×1782`, ukuran piksel `10 m (0,01 ha)`, ber-CRS `EPSG:4326`, dan tidak ada file kembar antar-folder.

Asal file:

| Folder | Diambil dari |
| --- | --- |
| `2026-09-21_primary` | folder lama `Sebelum2` |
| `2026-09-26_alternate1` | `Browser_images(7)`. `Browser_images(2)` tidak dipakai karena tidak punya B03/B04 |
| `2026-09-06_alternate2` | `Browser_images(3)` |
| `2026-08-22_alternate3` | `Browser_images(1)` |
| `2026-10-21_primary` | `Browser_images(5)` |
| `2026-11-30_alternate1` | `Browser_images(4)` |
| `2026-10-26_alternate2` | `Browser_images(6)` |
| `2026-11-10_alternate3` | unduhan terpisah 2026-11-10 (Copernicus Browser) |

Scene yang tidak dipakai dan sudah dihapus dari folder kerja: 2026-08-04 (`sebelum1` lama) dan 2026-11-25 (`Sesudah1`/`Sesudah2`, kembar).
Keduanya masih bisa diambil dari riwayat git (commit `9b108d3`).

## Matriks 7 Pasangan Perbandingan (≤ 120 hari)

Ada 7 pasangan: `primary`–`primary`, `2026-09-21_primary` dengan tiap `alternate` *Sesudah*, dan tiap `alternate` *Sebelum* dengan `2026-10-21_primary`.

| Pasangan | Sebelum | Sesudah | Selisih | Status |
| --- | --- | --- | ---: | --- |
| P1 | `2026-09-21_primary` (2026-09-21) | `2026-10-21_primary` (2026-10-21) | 30 hari | OK |
| P2 | `2026-09-21_primary` (2026-09-21) | `2026-11-30_alternate1` (2026-11-30) | 70 hari | OK |
| P3 | `2026-09-21_primary` (2026-09-21) | `2026-10-26_alternate2` (2026-10-26) | 35 hari | OK |
| P4 | `2026-09-21_primary` (2026-09-21) | `2026-11-10_alternate3` (2026-11-10) | 50 hari | OK |
| P5 | `2026-09-26_alternate1` (2026-09-26) | `2026-10-21_primary` (2026-10-21) | 25 hari | OK |
| P6 | `2026-09-06_alternate2` (2026-09-06) | `2026-10-21_primary` (2026-10-21) | 45 hari | OK |
| P7 | `2026-08-22_alternate3` (2026-08-22) | `2026-10-21_primary` (2026-10-21) | 60 hari | OK |

> **Perhatian:** `2026-09-21_primary` (21 Sep) tertutup awan 80,49% di radius 3,5 km dari kawah, dan sebagian besar awannya cirrus.
> Analisis di sekitar kawah pada pasangan P1–P4 perlu memakai cloud masking. P4 yang paling berat, karena
> `2026-11-10_alternate3` (10 Nov) juga tertutup awan 82,86% di area kawah. Kalau hasilnya tidak cukup, gunakan P6 atau P7
> (`2026-09-06_alternate2`/`3`, awan kawah < 20%) sebagai pembanding.
