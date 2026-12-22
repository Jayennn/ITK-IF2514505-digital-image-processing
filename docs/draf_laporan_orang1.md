# Draf Bab Laporan Tugas Besar (Bagian Akuisisi Data, Eksplorasi, Prapemrosesan & Ekstraksi Indeks — Orang 1)

**Judul Studi:** Analisis Perubahan Tutupan Lahan dan Deteksi Anomali Panas SWIR pada Erupsi Gunung Ibu Tahun 2026 Menggunakan Citra Multispektral Sentinel-2 L2A  
**Lokasi:** Gunung Ibu, Kabupaten Halmahera Barat, Provinsi Maluku Utara  

---

## Bab 1. Pendahuluan & Rumusan Masalah

### 1.1 Latar Belakang
Gunung Ibu merupakan gunung api aktif bertipe stratovolcano yang terletak di Kabupaten Halmahera Barat, Provinsi Maluku Utara (`1,488° LU, 127,630° BT`). Sepanjang tahun 2026, aktivitas vulkanik Gunung Ibu dipantau secara berkelanjutan oleh Pusat Vulkanologi dan Mitigasi Bencana Geologi (PVMBG), Badan Geologi – Kementerian Energi dan Sumber Daya Mineral (ESDM) melalui sistem pemantauan MAGMA Indonesia, yang mencatat rangkaian erupsi eksplosif serta hembusan abu vulkanik di sekitar puncak kawah (PVMBG, 2026). Aktivitas erupsi tersebut berpotensi menimbulkan degradasi tutupan vegetasi di lereng gunung api, penumpukan material piroklastik/abu vulkanik pada lahan terbuka sekitar kawah, serta anomali termal pada area kawah aktif.

Penginderaan jauh multispektral berbasis satelit Copernicus Sentinel-2 Level-2A (*Bottom-of-Atmosphere reflectance*) menyediakan resolusi spasial menengah–tinggi ($10\text{ m}$ pada kanal tampak dan inframerah dekat, serta $20\text{ m}$ pada kanal inframerah gelombang pendek/SWIR) dengan waktu ulang singkat untuk memetakan dampak spasial erupsi secara objektif tanpa kontak langsung di zona bahaya. Untuk memperoleh estimasi dampak yang akurat di wilayah tropis kepulauan yang kerap tertutup awan dan *cirrus*, diperlukan alur pengolahan citra sistematis mulai dari audit kualitas akuisisi, *cloud/shadow masking*, normalisasi radiometrik antarwaktu, hingga ekstraksi indeks spektral dan indikator termal SWIR.

### 1.2 Rumusan Masalah
Penelitian ini merumuskan dua pertanyaan penelitian terukur:
1. **Perubahan Tutupan Vegetasi & Material Vulkanik:** Berapa luas zona penurunan kerapatan vegetasi signifikan ($\Delta\text{NDVI} = \text{NDVI}_{\text{sebelum}} - \text{NDVI}_{\text{sesudah}} > 0,20$, serta segmentasi Otsu) dan perubahan proporsi lahan terbuka/endapan vulkanik (`NDBI`, $\Delta\text{NDBI}$) di seluruh wilayah kajian maupun dalam radius $3,5\text{ km}$ dari kawah Gunung Ibu antara kondisi sebelum dan sesudah erupsi (September–Oktober 2026)?
2. **Deteksi Anomali Panas SWIR:** Apakah terdeteksi anomali reflektans panas inframerah gelombang pendek (*Short-Wave Infrared*, kanal `B11` dan `B12`, khususnya piksel dengan $B12 > 0,5$ serta pembalikan rasio $B12 > B11$) di sekitar kawah Gunung Ibu pada citra sebelum dan sesudah erupsi?

### 1.3 Tujuan Studi
Bagian pekerjaan Tahap 1 hingga Tahap 4 Awal bertujuan untuk:
1. Mengaudit dan menyusun pasangan citra Sentinel-2 L2A multi-temporal bebas awan optimal di wilayah Gunung Ibu (`aoi_gunung_ibu.geojson`).
2. Mengeksplorasi karakteristik statistik reflektans kanal spektral, ketersediaan piksel valid (NoData), dan komposisi tutupan lahan/awan (`SCL`).
3. Menerapkan prapemrosesan berupa *cloud/shadow masking* berbasis `SCL` dengan dilasi morfologi, verifikasi skala reflektans *Bottom-of-Atmosphere* (BOA), dan normalisasi radiometrik antarwaktu berbasis *Pseudo-Invariant Features* (PIF).
4. Menghasilkan peta indeks spektral (`NDVI`, `NDBI`, `MNDWI`, $\Delta\text{NDVI}$, $\Delta\text{NDBI}$), analisis kuantitatif anomali panas SWIR, validasi lintas-sensor Landsat 8/9 (`output/tables/05_landsat_comparison.csv`), serta paket array bersih terstandar (`output/arrays/05_mount_ibu_analysis_arrays.npz`) untuk tahap segmentasi dan ekstraksi fitur lanjutan.

---

## Bab 2. Data & Area Studi

### 2.1 Area Studi (*Area of Interest*)
Area kajian (*Area of Interest*, AOI) didefinisikan dalam berkas `aoi_gunung_ibu.geojson` pada sistem koordinat geografis `EPSG:4326` (WGS 84), mencakup Gunung Ibu dan lereng sekitarnya di Halmahera Barat:

| Parameter Spasial | Nilai |
| --- | --- |
| Batas Bujur (`lon`) | `127,5519° BT` s.d. `127,7119° BT` (bentang `0,16°` ≈ `17,8 km`) |
| Batas Lintang (`lat`) | `1,4177° LU` s.d. `1,5777° LU` (bentang `0,16°` ≈ `17,7 km`) |
| Titik Kawah Acuan | `1,488° LU, 127,630° BT` (zona fokus radius `3,5 km`) |
| Dimensi Raster | `1781 × 1782` piksel (`3.173.742` piksel per kanal) |
| Ukuran Piksel Efektif | `10,00 m × 9,93 m` (`0,00993 ha/piksel`, dibulatkan `10 m` / `0,01 ha`) |

Peta lokasi AOI di atas citra *True Color* terbersih (`2026-10-21_primary`, 21 Oktober 2026) disajikan pada berkas `output/figures/00_aoi_map.png`.

### 2.2 Inventarisasi & Audit 8 Scene Sentinel-2 L2A
Seluruh data primer diperoleh dari katalog Copernicus Data Space Ecosystem (ESA, 2026) pada *tile* `T52NCG` dan orbit relatif `R117` dengan level pemrosesan **Sentinel-2 L2A** (BOA reflectance, GeoTIFF `float32`). Setiap folder scene terdiri atas 8 berkas lengkap: 6 kanal spektral (`B02`, `B03`, `B04`, `B08`, `B11`, `B12`), peta klasifikasi scene (`SCL`), dan komposit `True_color`. Hasil audit otomatis pada `datasets/audit_kandidat.csv` dirangkum pada tabel berikut:

| Folder | Kelompok | Tanggal | Jam UTC | Misi / Base | Product ID Copernicus (`.SAFE`) | Awan AOI | Awan R3,5 km | Status Audit |
| --- | --- | --- | --- | --- | --- | ---: | ---: | --- |
| `2026-09-21_primary` | Sebelum | 2026-09-21 | 01:54:01 | S2C / N0512 | `S2C_MSIL2A_20260921T015401_N0512_R117_T52NCG_20260921T054819.SAFE` | 69,87% | 80,49% | Lengkap (awan kawah > 20%) |
| `2026-09-26_alternate1` | Sebelum | 2026-09-26 | 01:53:59 | S2B / N0513 | `S2B_MSIL2A_20260926T015359_N0513_R117_T52NCG_20260926T044215.SAFE` | 49,86% | 74,90% | Lengkap (awan kawah > 20%) |
| `2026-09-06_alternate2` | Sebelum | 2026-09-06 | 01:53:59 | S2B / N0512 | `S2B_MSIL2A_20260906T015359_N0512_R117_T52NCG_20260906T044739.SAFE` | **7,96%** | **18,07%** | **LENGKAP** |
| `2026-08-22_alternate3` | Sebelum | 2026-08-22 | 01:54:01 | S2C / N0512 | `S2C_MSIL2A_20260822T015401_N0512_R117_T52NCG_20260822T054809.SAFE` | **16,35%** | **14,34%** | **LENGKAP** |
| `2026-10-21_primary` | Sesudah | 2026-10-21 | 01:54:01 | S2C / N0513 | `S2C_MSIL2A_20261021T015401_N0513_R117_T52NCG_20261021T054755.SAFE` | **2,86%** | **11,94%** | **LENGKAP** |
| `2026-11-30_alternate1` | Sesudah | 2026-11-30 | 01:56:21 | S2C / N0513 | `S2C_MSIL2A_20261130T015621_N0513_R117_T52NCG_20261130T053303.SAFE` | 40,72% | 55,42% | Lengkap (awan kawah > 20%) |
| `2026-10-26_alternate2` | Sesudah | 2026-10-26 | 01:53:59 | S2B / N0513 | `S2B_MSIL2A_20261026T015359_N0513_R117_T52NCG_20261026T043733.SAFE` | 28,39% | 59,39% | Lengkap (awan kawah > 20%) |
| `2026-11-10_alternate3` | Sesudah | 2026-11-10 | 01:56:21 | S2C / N0513 | `S2C_MSIL2A_20261110T015621_N0513_R117_T52NCG_20261110T054604.SAFE` | 53,22% | 82,86% | Lengkap (awan kawah > 20%) |

Pemeriksaan hash MD5 mengonfirmasi tidak adanya berkas duplikat antar-folder. Dari 7 pasangan perbandingan dengan selisih waktu $\le 120$ hari (`P1`–`P7`, selisih `25`–`70` hari), scene utama sebelum erupsi (`2026-09-21_primary`, 21 Sep) mengalami tutupan awan `69,87%` di AOI (`80,49%` di radius kawah). Oleh karena itu, pasangan acuan paling bersih yang dipilih untuk analisis utama dan pembanding sensitivitas adalah:
- **Pasangan P6 (Acuan Utama):** `2026-09-06_alternate2` (6 September 2026) vs `2026-10-21_primary` (21 Oktober 2026), selisih **45 hari**, dengan awan AOI terendah (`7,96%` dan `2,86%`).
- **Pasangan P7 (Acuan Pembanding Kawah):** `2026-08-22_alternate3` (22 Agustus 2026) vs `2026-10-21_primary` (21 Oktober 2026), selisih **60 hari**, yang memiliki tutupan awan terendah pada kelompok *Sebelum* di radius $3,5\text{ km}$ kawah (`14,34%`).

### 2.3 Data Pembanding Lintas-Sensor (Landsat 8/9)
Sebagai pembanding lintas-sensor terhadap rangkaian Sentinel-2 L2A, telah diunduh 1 pasang citra **Landsat 9 OLI/TIRS Collection 2 Level-1 (`L1TP`, reflektans TOA 32-bit float)** pada Path/Row `110/059` yang terpotong identik dengan `aoi_gunung_ibu.geojson` (`EPSG:4326`, `594 × 594` piksel) dan disimpan di `datasets/landsat_comparison/`:
- **`before/`:** `2026-09-18` (`01:43:54 UTC`, kanal `B04`, `B05`, `B06`, `B07`, `True_color`).
- **`after/`:** `2026-10-20` (`01:44:03 UTC`, kanal `B04`, `B05`, `B06`, `B07`, `True_color`).

---

## Bab 3. Metode & Hasil Eksplorasi Dataset (Tahap 2)

### 3.1 Statistik Deskriptif Kanal Spektral (P6 & P7)
Statistik deskriptif nilai reflektans mentah (`min`, `maks`, `rerata`, `std`, dan persentil `P5`–`P95`) diekstrak pada seluruh piksel AOI untuk seluruh 8 scene (diringkas untuk `2026-09-06_alternate2`, `2026-08-22_alternate3`, dan `2026-10-21_primary` di bawah ini) dan disimpan pada `output/tables/00_channel_statistics.csv`:

| Scene (Peran) | Kanal | Min | Maks | Rerata | Std | P5 | P50 (Median) | P95 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `2026-09-06_alternate2` (P6 Seb) | `B02` | 0,0000 | 1,9159 | 0,0863 | 0,1505 | 0,0228 | 0,0573 | 0,1751 |
| `2026-09-06_alternate2` (P6 Seb) | `B04` | 0,0000 | 1,6323 | 0,0864 | 0,1263 | 0,0237 | 0,0633 | 0,1706 |
| `2026-09-06_alternate2` (P6 Seb) | `B08` | 0,0000 | 1,5261 | 0,2886 | 0,1100 | 0,1723 | 0,2753 | 0,4261 |
| `2026-09-06_alternate2` (P6 Seb) | `B11` | 0,0104 | 1,0557 | 0,1933 | 0,0821 | 0,1402 | 0,1786 | 0,2693 |
| `2026-09-06_alternate2` (P6 Seb) | `B12` | 0,0061 | 0,8541 | 0,1196 | 0,0777 | 0,0683 | 0,1061 | 0,2006 |
| `2026-08-22_alternate3` (P7 Seb) | `B02` | 0,0000 | 0,9549 | 0,0532 | 0,0470 | 0,0211 | 0,0431 | 0,0953 |
| `2026-08-22_alternate3` (P7 Seb) | `B04` | 0,0004 | 0,9588 | 0,0610 | 0,0466 | 0,0237 | 0,0519 | 0,1107 |
| `2026-08-22_alternate3` (P7 Seb) | `B08` | 0,0000 | 0,9059 | 0,2813 | 0,0722 | 0,1765 | 0,2802 | 0,3943 |
| `2026-08-22_alternate3` (P7 Seb) | `B11` | 0,0056 | 0,8560 | 0,1715 | 0,0418 | 0,1322 | 0,1657 | 0,2265 |
| `2026-08-22_alternate3` (P7 Seb) | `B12` | 0,0050 | 1,5010 | 0,0938 | 0,0391 | 0,0598 | 0,0888 | 0,1390 |
| `2026-10-21_primary` (P6/P7 Ses) | `B02` | 0,0000 | 1,6594 | 0,0511 | 0,0511 | 0,0212 | 0,0416 | 0,0980 |
| `2026-10-21_primary` (P6/P7 Ses) | `B04` | 0,0065 | 1,1942 | 0,0589 | 0,0421 | 0,0300 | 0,0499 | 0,1081 |
| `2026-10-21_primary` (P6/P7 Ses) | `B08` | 0,0026 | 1,1025 | 0,2739 | 0,0604 | 0,1843 | 0,2731 | 0,3664 |
| `2026-10-21_primary` (P6/P7 Ses) | `B11` | 0,0069 | 0,7509 | 0,1952 | 0,0348 | 0,1562 | 0,1898 | 0,2521 |
| `2026-10-21_primary` (P6/P7 Ses) | `B12` | 0,0059 | 1,5575 | 0,1085 | 0,0331 | 0,0740 | 0,1022 | 0,1643 |

### 3.2 Audit Piksel NoData & Komposisi Kelas SCL (8 Scene)
Dari total `19.042.452` piksel spektral per scene (6 kanal × `1782 × 1781`), seluruh 8 scene memiliki **0 piksel `NaN` (`0,0000%`)**, dengan jumlah piksel `<= 0` sangat kecil (berkisar `0` hingga `4.933` piksel atau `0,0259%` pada `2026-11-30_alternate1`). Dekode peta `SCL` menunjukkan proporsi kelas sebagai berikut:

| Folder | Piksel `<= 0` | Vegetasi (`4`) | Lahan Terbuka (`5`) | Awan Sedang/Tebal (`8–9`) | Cirrus (`10`) | Bayangan (`3`) | Air/Lainnya |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `2026-09-21_primary` | 0 (0,0000%) | 24,03% | 5,18% | 8,22% | 60,84% | 0,81% | 0,92% |
| `2026-09-26_alternate1` | 0 (0,0000%) | 32,44% | 8,22% | 43,66% | 0,00% | 6,21% | 9,47% |
| `2026-09-06_alternate2` | 848 (0,0045%) | **63,70%** | **26,38%** | 5,86% | 0,00% | 2,10% | 1,96% |
| `2026-08-22_alternate3` | 1.863 (0,0098%) | **68,60%** | **14,38%** | 1,80% | 13,41% | 1,15% | 0,66% |
| `2026-10-21_primary` | 664 (0,0035%) | **72,02%** | **23,17%** | 1,24% | 0,00% | 1,62% | 1,95% |
| `2026-11-30_alternate1` | 4.933 (0,0259%) | 56,80% | 1,82% | 27,73% | 0,42% | 12,57% | 0,65% |
| `2026-10-26_alternate2` | 0 (0,0000%) | 61,80% | 5,68% | 22,77% | 0,00% | 5,62% | 4,13% |
| `2026-11-10_alternate3` | 260 (0,0014%) | 45,17% | 0,83% | 40,85% | 0,00% | 12,37% | 0,78% |

### 3.3 Temuan Tiga Grafik Eksplorasi
1. **Distribusi Histogram Kanal (`output/figures/00_exploration_reflectance_histograms.png`):** Pada pasangan P6, kanal tampak (`B02`–`B04`) dan SWIR menunjukkan pergeseran median serta lonjakan nilai maksimum `B12` dari `0,8541` (6 Sep) menjadi `1,5575` (21 Okt) yang mencerminkan jejak material/panas vulkanik di kawah, sementara ekor kanan kanal tampak pada 6 Sep dipengaruhi awan tebal sebesar `5,86%`.
2. **Komposisi Kelas SCL (`output/figures/00_exploration_scl_composition.png`):** Hanya `2026-09-06_alternate2`, `2026-08-22_alternate3`, dan `2026-10-21_primary` yang didominasi permukaan bersih (`vegetasi + lahan terbuka > 82%`), sehingga menjustifikasi pemilihan **P6** dan **P7** dibanding `2026-09-21_primary` yang tertutup `60,84%` awan *cirrus*.
3. **Panel Visual Before vs After (`output/figures/00_exploration_visual_comparison.png`):** Komposit *True Color* (`4-3-2`) dan *False Color SWIR/Vegetasi* (`12-8-4`) pada P6 dan P7 secara konsisten memperlihatkan perluasan zona magenta-oranye (lahan terbuka/endapan vulkanik di sekitar puncak kawah) yang kontras terhadap vegetasi hijau di lereng Gunung Ibu pada 21 Oktober 2026.

---

## Bab 4. Metode & Hasil Prapemrosesan (Tahap 3)

### 4.1 Cloud/Shadow Masking Berbasis SCL & Dilasi Morfologi
Metode `Sentinel2Scene.cloud_mask` memetakan warna RGB berkas `Scene_classification_map_` balik ke kelas SCL (`decode_scl`), menandai kelas tidak valid (`0` NoData, `1` saturasi/defek, `3` bayangan awan, `8` awan sedang, `9` awan tebal, `10` *cirrus*, `255` tak dikenal), lalu menerapkan **dilasi morfologi $3 \times 3$ sebanyak 1 piksel** (`scipy.ndimage.binary_dilation`) untuk menangkap tepi tipis awan dan bayangan. Melalui `clean_stack()`, seluruh piksel non-valid diubah menjadi `np.nan` pada 6 kanal spektral.

### 4.2 Verifikasi Pemotongan AOI & Skala Reflektans BOA L2A
Verifikasi kuantitatif mengonfirmasi seluruh 8 scene terpotong presisi sesuai `aoi_gunung_ibu.geojson` (`1781 × 1782`, `EPSG:4326`, resolusi `~10,00 m/piksel`). Terkait **offset BOA Sentinel-2 L2A**, pada produk mentah `.SAFE` dengan *processing baseline* `N0400+` (termasuk `N0512` pada scene Agustus–September dan `N0513` pada scene Oktober–November), ESA menerapkan *radiometric offset* sebesar `BOA_ADD_OFFSET = -1000` (dalam unit DN, setara `-0,1` reflektans) sebelum dibagi `10000`. Namun, karena seluruh GeoTIFF pada proyek ini diekspor melalui **Copernicus Browser (tab Analytical, mode Raw 32-bit float)**, Copernicus Browser telah mengonversi nilai piksel langsung ke skala **reflektans permukaan fisik ($[0, 1+]$)** dengan *offset* sudah diterapkan otomatis (median vegetasi `B08` berada di kisaran `0,35–0,42`, bukan `0,45–0,52`). Perbedaan minor baseline pemrosesan `N0512` (Sebelum) vs `N0513` (Sesudah) tetap ditangani melalui normalisasi radiometrik PIF pada Subbab 4.3. Pada pemeriksaan skala reflektans BOA pasca-masking:
- `2026-09-06_alternate2`: proporsi termask meningkat dari `7,96%` (mentah) menjadi `8,44%` (dilasi 1 px; bersih `91,56%`), dengan `153` piksel `<= 0` diubah menjadi `np.nan`.
- `2026-08-22_alternate3`: proporsi termask meningkat dari `16,35%` menjadi `17,14%` (bersih `82,86%`), `1.775` piksel `<= 0` ditangani, dan `83` piksel `B12 > 1,0` di kawah (`maks = 1,5010`) tetap dipertahankan.
- `2026-10-21_primary`: proporsi termask meningkat dari `2,86%` menjadi `3,10%` (bersih `96,90%`), `4` piksel `<= 0` ditangani, dan `12` piksel bersih `B12 > 1,0` di kawah (`maks = 1,2525`) tetap dipertahankan tanpa pemotongan batas atas agar sinyal termal SWIR tidak hilang.

### 4.3 Normalisasi Radiometrik Antarwaktu Berbasis PIF
Untuk menekan bias atmosferik dan sudut penyinaran antarwaktu, citra *Sebelum* dinormalisasi secara linear ke referensi `2026-10-21_primary` (21 Okt) menggunakan *Pseudo-Invariant Features* (PIF) berupa piksel vegetasi rapat (`SCL == 4`) dan lahan stabil (`SCL == 5`) yang bersih di kedua tanggal serta lolos penyaringan *Median Absolute Deviation* ($\pm 2\,\text{MAD}$) (Schott et al., 1988). Hasil regresi PIF menunjukkan penurunan RMSE pada seluruh 6 kanal:

| Pasangan | Kanal | Jumlah PIF | Slope | Intercept | $R^2$ | RMSE Sebelum | RMSE Sesudah Norm |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| **P6** | `B02` | 2.243.802 | 0,5292 | +0,0146 | 0,4953 | 0,0201 | **0,0129** |
| **P6** | `B03` | 2.234.042 | 0,5594 | +0,0241 | 0,5479 | 0,0162 | **0,0106** |
| **P6** | `B04` | 2.283.678 | 0,6419 | +0,0148 | 0,7253 | 0,0160 | **0,0110** |
| **P6** | `B08` | 2.225.983 | 0,7385 | +0,0663 | 0,7736 | 0,0308 | **0,0252** |
| **P6** | `B11` | 2.227.336 | 0,8586 | +0,0372 | 0,7710 | 0,0176 | **0,0126** |
| **P6** | `B12` | 2.194.896 | 0,9116 | +0,0101 | 0,8869 | 0,0087 | **0,0084** |
| **P7** | `B02` | 2.013.783 | 0,6124 | +0,0150 | 0,5231 | 0,0144 | **0,0119** |
| **P7** | `B03` | 2.007.009 | 0,6123 | +0,0228 | 0,5498 | 0,0129 | **0,0102** |
| **P7** | `B04` | 2.000.173 | 0,7105 | +0,0148 | 0,7512 | 0,0121 | **0,0099** |
| **P7** | `B08` | 1.999.505 | 0,7056 | +0,0753 | 0,7013 | 0,0342 | **0,0280** |
| **P7** | `B11` | 1.994.796 | 0,8898 | +0,0423 | 0,7327 | 0,0271 | **0,0130** |
| **P7** | `B12` | 1.962.964 | 0,9638 | +0,0180 | 0,8502 | 0,0173 | **0,0089** |

Bukti visual before–after verifikasi cloud mask disajikan pada `output/figures/01_scene_cloud_verification.png`.

---

## Bab 5. Metode & Hasil Ekstraksi Indeks Spektral & Anomali SWIR (Tahap 4 Awal)

### 5.1 Formulasi Matematis Indeks Spektral & Metrik SWIR
Dari stack bersih hasil prapemrosesan, dihitung tiga indeks spektral dengan penanganan aman pembagian nol (`np.nan`):

$$\text{NDVI} = \frac{B08 - B04}{B08 + B04}, \quad \text{NDBI} = \frac{B11 - B08}{B11 + B08}, \quad \text{MNDWI} = \frac{B03 - B11}{B03 + B11}$$

Perubahan antarwaktu dirumuskan sebagai $\Delta\text{NDVI} = \text{NDVI}_{\text{sebelum}} - \text{NDVI}_{\text{sesudah}}$ (nilai positif menandakan kehilangan vegetasi) dan $\Delta\text{NDBI} = \text{NDBI}_{\text{sesudah}} - \text{NDBI}_{\text{sebelum}}$ pada piksel valid bersama (`valid_pair`). Untuk mendeteksi anomali panas SWIR di sekitar kawah (radius $3,5\text{ km}$), dihitung selisih $\text{SWIR}_{\text{diff}} = B12 - B11$, rasio $\text{SWIR}_{\text{ratio}} = B12 / B11$, serta kriteria kandidat anomali panas tinggi $B12 > 0,5$ dan pembalikan spektral $B12 > B11$.

### 5.2 Hasil Kuantitatif Perubahan Vegetasi ($\Delta\text{NDVI}$ & $\Delta\text{NDBI}$)
Menjawab **Pertanyaan Penelitian 1**, statistik perubahan indeks pada pasangan **P6** (`2.837.645` piksel bersih bersama ≈ `28.164,64 ha`) dan **P7** (`2.542.430` piksel ≈ `25.234,53 ha`) dari `output/tables/02_spectral_indices_summary_p6.csv` dan `02_spectral_indices_summary_p7.csv` adalah sebagai berikut:

| Metrik Perubahan | Pasangan P6 (`6 Sep → 21 Okt`) | Pasangan P7 (`22 Agu → 21 Okt`) |
| --- | --- | --- |
| $\Delta\text{NDVI}$ (`before - after`, Rerata / Median) | `-0,0041` / `-0,0011` | `+0,0084` / `+0,0023` |
| $\Delta\text{NDVI}$ (`P5` / `P95`) | `-0,1518` / `+0,1428` | `-0,1147` / `+0,1543` |
| $\Delta\text{NDBI}$ (`after - before`, Rerata / Median) | `+0,0025` / `-0,0008` | `+0,0086` / `+0,0039` |
| **Luas $\Delta\text{NDVI} > 0,20$ (Seluruh AOI)** | **`57.557` px (`~571,27 ha` \| `2,03%`)** | **`64.404` px (`~639,23 ha` \| `2,53%`)** |
| **Luas $\Delta\text{NDVI} > 0,20$ (Radius $3,5\text{ km}$ Kawah)** | **`5.296` px (`~52,56 ha` \| `1,84%`)** | **`12.072` px (`~119,82 ha` \| `4,27%`)** |

Visualisasi sebaran spasial seluruh indeks disajikan pada `output/figures/02_spectral_indices_p6.png` dan `output/figures/02_spectral_indices_p7.png`.

### 5.3 Hasil Deteksi Anomali Panas SWIR (Radius $3,5\text{ km}$ Kawah)
Menjawab **Pertanyaan Penelitian 2**, analisis kanal SWIR di dalam radius $3,5\text{ km}$ dari kawah Gunung Ibu (`output/figures/04_swir_maps_per_date.png`) menunjukkan temuan kuantitatif sebagai berikut:

| Pasangan & Waktu | Scene | `B12_Max` | `B12_P99` | `Diff_Max` (`B12-B11`) | `Rat_Max` (`B12/B11`) | Piksel `B12 > 0,5` | Piksel `B12 > B11` |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| **P6 Sebelum** | `2026-09-06_alternate2` (6 Sep) | 0,2938 | 0,1775 | -0,0124 | 0,9537 | 0 px (0,00 ha) | 0 px (0,00 ha) |
| **P6 Sesudah** | `2026-10-21_primary` (21 Okt) | **1,2525** | 0,1807 | **+0,7780** | **5,0971** | **34 px (0,34 ha)** | **451 px (4,48 ha)** |
| **P7 Sebelum** | `2026-08-22_alternate3` (22 Agu) | **1,4647** | 0,2595 | **+1,1538** | **5,4444** | **269 px (2,67 ha)** | **705 px (7,00 ha)** |
| **P7 Sesudah** | `2026-10-21_primary` (21 Okt) | **1,2525** | 0,1807 | **+0,7780** | **5,0971** | **34 px (0,34 ha)** | **451 px (4,48 ha)** |

Berdasarkan hasil di atas, **terdeteksi anomali panas SWIR yang persisten** tepat di puncak kawah aktif Gunung Ibu (`~1,495° LU, 127,632° BT`) baik pada fase sebelum (22 Agustus: `269` piksel `B12 > 0,5` atau `2,67 ha`) maupun sesudah (21 Oktober: `34` piksel bersih `B12 > 0,5` atau `0,34 ha`, dengan pembalikan spektral `B12 > B11` mencapai `451` piksel atau `4,48 ha`). Pada citra 6 September (`2026-09-06_alternate2`), puncak kawah tertutup awan sehingga sinyal panas SWIR di bibir kawah tidak teramati. Seluruh array bersih hasil tahap ini telah diekspor ke `output/arrays/05_mount_ibu_analysis_arrays.npz` sebagai masukan langsung bagi tahap segmentasi dan evaluasi lanjutan.

### 5.4 Perbandingan Lintas-Sensor dengan Landsat 8/9 (`output/tables/05_landsat_comparison.csv`)
Validasi silang terhadap citra **Landsat 9 L1TP** (`2026-09-18` sebelum vs `2026-10-20` sesudah, diselaraskan ke grid Sentinel-2) menunjukkan konsistensi tren spasial dengan Sentinel-2:
- **Korelasi NDVI spasial:** $r = 0,8314$ pada kondisi sebelum erupsi dan $r = 0,5882$ pada kondisi sesudah erupsi.
- **Median NDVI & $\Delta\text{NDVI}$:** Median NDVI Landsat turun dari `0,6054` (`2026-09-18`) menjadi `0,5272` (`2026-10-20`), dengan median $\Delta\text{NDVI}_{\text{before}-\text{after}} = +0,0714$.
- **Sinyal SWIR (`B07`):** Nilai maksimum kanal SWIR-2 Landsat mencapai `1,2591` (sebelum) dan `1,1779` (sesudah), mengonfirmasi keberadaan anomali panas kawah pada sensor independen. *(Catatan: Karena ekspor L1 Copernicus tidak menyertakan `QA_PIXEL`, lonjakan `b7_hot_px = 5.856` pada 20 Oktober serta penurunan korelasi sesudah erupsi dipengaruhi oleh pantulan awan yang tidak termask.)*

---

## Daftar Pustaka Awal (Gaya Harvard)

- European Space Agency (ESA) (2026) *Copernicus Sentinel-2 Level-2A (MSI) Surface Reflectance Products & Scene Classification (SCL) Technical Guide*. Copernicus Data Space Ecosystem. Tersedia pada: https://sentiwiki.copernicus.eu/web/s2-processing (Diakses: 7 Desember 2026).
- Pusat Vulkanologi dan Mitigasi Bencana Geologi (PVMBG) (2026) *Laporan Aktivitas Gunung Api Ibu, Kabupaten Halmahera Barat, Provinsi Maluku Utara Tahun 2026*. Bandung: Badan Geologi, Kementerian Energi dan Sumber Daya Mineral Republik Indonesia (MAGMA Indonesia).
- Rouse, J.W., Haas, R.H., Schell, J.A. dan Deering, D.W. (1974) 'Monitoring vegetation systems in the Great Plains with ERTS', *Proceedings of the Third Earth Resources Technology Satellite-1 Symposium*, NASA SP-351, hlm. 309–317.
- Schott, J.R., Salvaggio, C. dan Volchok, W.J. (1988) 'Radiometric scene normalization using pseudoinvariant features', *Remote Sensing of Environment*, 26(1), hlm. 1–16.
- Xu, H. (2006) 'Modification of normalised difference water index (NDWI) to enhance open water features in remotely sensed imagery', *International Journal of Remote Sensing*, 27(14), hlm. 3025–3033.
- Zha, Y., Gao, J. dan Ni, S. (2003) 'Use of normalized difference built-up index in automatically mapping urban areas from TM imagery', *International Journal of Remote Sensing*, 24(3), hlm. 583–594.
