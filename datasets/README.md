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
| Sumber | Sentinel-2 L2A (Copernicus Browser), unduhan GeoTIFF float32 |
| AOI | `aoi_gunung_ibu.geojson` (root proyek), Gunung Ibu, Halmahera Barat, Maluku Utara |
| Bounding box (lon/lat) | 127.5519, 1.4177 – 127.7119, 1.5777 |
| CRS | EPSG:4326 |
| Dimensi | 1781 × 1782 piksel (lebar × tinggi), resolusi 0,00009° (~10 m) |
| Isi tiap folder | 8 file: `B02`, `B03`, `B04`, `B08`, `B11`, `B12`, `Scene_classification_map_`, `True_color` |
| Pusat kawah untuk audit | lat 1.49, lon 127.63, radius 3,5 km |

> **Catatan SCL:** file `Scene_classification_map_` **tidak** berisi kode kelas. Isinya RGB visualisasi (3 band, nilai 0–1).
> Kelas didapat dengan memetakan warnanya: bayangan awan (100,50,0) = 3, awan sedang (192,192,192) = 8,
> awan tebal (255,255,255) = 9, cirrus (100,200,255) = 10, vegetasi (0,160,0) = 4, tanah terbuka (255,230,90) = 5,
> air (0,0,255) = 6, area gelap (47,47,47) = 2, tak terklasifikasi (128,128,128) = 7.
> Tutupan awan = kelas 3 + 8 + 9 + 10.

## Susunan Final Dataset (1 Utama + 3 Cadangan)

Hasil sel **Audit Akuisisi Data** di `main.ipynb` (7 Desember 2026). Detailnya ada di `datasets/audit_kandidat.csv`.
Misi dan baseline diambil dari katalog Copernicus. Metadata GeoTIFF unduhan Browser tidak menyimpan informasi ini.

| Folder | Kelompok | Tanggal | Misi | Baseline | File | Awan AOI | Awan radius 3,5 km | Status audit |
| --- | --- | --- | --- | --- | ---: | ---: | ---: | --- |
| `Sebelum_Utama` | Sebelum | 2026-09-21 | S2C | N0512 | 8 | 69,87% | 80,49% | Lengkap, awan kawah > 20% |
| `Sebelum_Cadangan1` | Sebelum | 2026-09-26 | S2B | N0513 | 8 | 49,86% | 74,90% | Lengkap, awan kawah > 20% |
| `Sebelum_Cadangan2` | Sebelum | 2026-09-06 | S2B | N0512 | 8 | 7,96% | 18,07% | Lengkap |
| `Sebelum_Cadangan3` | Sebelum | 2026-08-22 | S2C | N0512 | 8 | 16,35% | 14,34% | Lengkap |
| `Sesudah_Utama` | Sesudah | 2026-10-21 | S2C | N0513 | 8 | 2,86% | 11,94% | Lengkap |
| `Sesudah_Cadangan1` | Sesudah | 2026-11-30 | S2C | N0513 | 8 | 40,72% | 55,42% | Lengkap, awan kawah > 20% |
| `Sesudah_Cadangan2` | Sesudah | 2026-10-26 | S2B | N0513 | 8 | 28,39% | 59,39% | Lengkap, awan kawah > 20% |
| `Sesudah_Cadangan3` | Sesudah | 2026-11-10 | S2C | N0513 | 8 | 53,22% | 82,86% | Lengkap, awan kawah > 20% |

Kedelapan folder lengkap 8 file, berdimensi 1781×1782, ber-CRS EPSG:4326, dan tidak ada file kembar antar-folder.

Asal file:

| Folder | Diambil dari |
| --- | --- |
| `Sebelum_Utama` | folder lama `Sebelum2` |
| `Sebelum_Cadangan1` | `Browser_images(7)`. `Browser_images(2)` tidak dipakai karena tidak punya B03/B04 |
| `Sebelum_Cadangan2` | `Browser_images(3)` |
| `Sebelum_Cadangan3` | `Browser_images(1)` |
| `Sesudah_Utama` | `Browser_images(5)` |
| `Sesudah_Cadangan1` | `Browser_images(4)` |
| `Sesudah_Cadangan2` | `Browser_images(6)` |
| `Sesudah_Cadangan3` | unduhan terpisah 2026-11-10 (Copernicus Browser) |

Scene yang tidak dipakai dan sudah dihapus dari folder kerja: 2026-08-04 (`sebelum1` lama) dan 2026-11-25 (`Sesudah1`/`Sesudah2`, kembar).
Keduanya masih bisa diambil dari riwayat git (commit `9b108d3`).

## Matriks 7 Pasangan Perbandingan (≤ 120 hari)

Ada 7 pasangan: pasangan Utama–Utama, `Sebelum_Utama` dengan tiap cadangan *Sesudah*, dan tiap cadangan *Sebelum* dengan `Sesudah_Utama`.

| Pasangan | Sebelum | Sesudah | Selisih | Status |
| --- | --- | --- | ---: | --- |
| P1 | `Sebelum_Utama` (2026-09-21) | `Sesudah_Utama` (2026-10-21) | 30 hari | OK |
| P2 | `Sebelum_Utama` (2026-09-21) | `Sesudah_Cadangan1` (2026-11-30) | 70 hari | OK |
| P3 | `Sebelum_Utama` (2026-09-21) | `Sesudah_Cadangan2` (2026-10-26) | 35 hari | OK |
| P4 | `Sebelum_Utama` (2026-09-21) | `Sesudah_Cadangan3` (2026-11-10) | 50 hari | OK |
| P5 | `Sebelum_Cadangan1` (2026-09-26) | `Sesudah_Utama` (2026-10-21) | 25 hari | OK |
| P6 | `Sebelum_Cadangan2` (2026-09-06) | `Sesudah_Utama` (2026-10-21) | 45 hari | OK |
| P7 | `Sebelum_Cadangan3` (2026-08-22) | `Sesudah_Utama` (2026-10-21) | 60 hari | OK |

> **Perhatian:** `Sebelum_Utama` (21 Sep) tertutup awan 80,49% di radius 3,5 km dari kawah, dan sebagian besar awannya cirrus.
> Analisis di sekitar kawah pada pasangan P1–P4 perlu memakai cloud masking. P4 yang paling berat, karena
> `Sesudah_Cadangan3` (10 Nov) juga tertutup awan 82,86% di area kawah. Kalau hasilnya tidak cukup, gunakan P6 atau P7
> (`Sebelum_Cadangan2`/`3`, awan kawah < 20%) sebagai pembanding.
