# Draf Bab Laporan Tugas Besar (Bagian Segmentasi, Morfologi, Ekstraksi Fitur Geometri & Representasi — Orang 2)

> **Catatan Konteks:** Draf ini melanjutkan bab yang disusun oleh **Orang 1** (`docs/draf_laporan_orang1.md` — Akuisisi Data, Eksplorasi, Prapemrosesan PIF, & Ekstraksi Indeks Awal) dan menjadi masukan langsung bagi **Orang 3** (`03_analysis_evaluation.ipynb` — Uji Sensitivitas, Evaluasi Lanjutan, & Validasi *Ground Truth*). Seluruh metode, ambang, dan angka di bawah ini diambil langsung dari implementasi `utils/vegetation.py`, `utils/patches.py`, `utils/swir.py`, `utils/reporting.py`, serta tabel keluaran pada `output/tables/`.

---

## Bab 6. Metode & Hasil Segmentasi Otsu dan Operasi Morfologi (Tahap 4 Lanjutan)

### 6.1 Definisi Domain Vegetasi & Penentuan Ambang Otsu
Segmentasi kerusakan vegetasi dilakukan pada fungsi `compute_indices()` dan `otsu_thresholds()` di `utils/vegetation.py`. Sebelum segmentasi, piksel kandidat dibatasi pada **mask vegetasi awal yang valid** (`veg_mask`):

$$\text{veg\_mask} = \text{valid\_pair} \land (\text{NDVI}_{\text{sebelum}} \ge 0,30)$$

di mana `CFG.VEG_NDVI_MIN = 0,30` memastikan area non-vegetasi (awan, badan air, awan sisa, dan batuan kawah gundul) tidak ikut tersegmentasi sebagai kehilangan vegetasi.

Karena nilai $\Delta\text{NDVI} = \text{NDVI}_{\text{sebelum}} - \text{NDVI}_{\text{sesudah}}$ tersebar simetris di sekitar nol, `otsu_thresholds()` menghitung dua kandidat ambang menggunakan `skimage.filters.threshold_otsu`:
1. **Ambang Otsu bertanda (*signed*):** dihitung langsung pada `dNDVI[veg_mask]`.
2. **Ambang Otsu magnitudo (*abs*):** dihitung pada `|dNDVI[veg_mask]|` agar pemisahan kelas *berubah* vs *tidak berubah* tidak bias oleh ekor negatif (penghijauan/*regrowth*).

Ambang efektif yang dipilih adalah $\max(\tau_{\text{abs}}, 0,0)$ (`CFG.OTSU_MIN_DNDVI = 0,0`), lalu piksel kerusakan mentah didefinisikan sebagai $\text{veg\_mask} \land (\Delta\text{NDVI} > \tau_{\text{efektif}})$.

### 6.2 Operasi Morfologi & Pembersihan Komponen Kecil
Untuk menekan *salt-and-pepper noise* akibat misregistrasi sub-piksel atau tepi awan, fungsi `damage_components()` (`utils/vegetation.py`) dan `clean_small_components()` (`utils/patches.py`) menerapkan tiga langkah berurutan:
1. **Morphological Opening** (`scipy.ndimage.binary_opening`) dengan *structuring element* persegi $3 \times 3$ (`CFG.MORPH_KERNEL_PX = 3`) untuk menghapus piksel terisolasi dan jembatan tipis 1–2 piksel.
2. **Morphological Closing** (`scipy.ndimage.binary_closing`) dengan kernel $3 \times 3$ yang sama untuk menutup celah kecil di dalam patch kerusakan.
3. **Penyaringan Komponen Terhubung:** pelabelan 8-ketetanggaan (`skimage.measure.label(..., connectivity=2)`) diikuti penghapusan komponen dengan luas $< 10$ piksel (`CFG.MIN_PATCH_PX = 10`, setara $< 0,10\text{ ha}$).

### 6.3 Hasil Kuantitatif Segmentasi & Luas Kerusakan Per Zona
Berdasarkan `output/tables/02_otsu_threshold_p6.csv`, `02_otsu_threshold_p7.csv`, `02_vegetation_loss_area_p6.csv`, dan `02_vegetation_loss_area_p7.csv` (menggunakan luas piksel geodesik rata-rata `99,2542 m²/piksel`), hasil segmentasi untuk pasangan utama **P6** (`6 Sep → 21 Okt`, 45 hari) dan pasangan sensitivitas **P7** (`22 Agu → 21 Okt`, 60 hari) dirangkum sebagai berikut:

| Parameter / Zona | Pasangan P6 (`6 Sep → 21 Okt`) | Pasangan P7 (`22 Agu → 21 Okt`) |
| --- | ---: | ---: |
| Vegetasi Awal Valid (`NDVI_before >= 0,30`) | `2.824.118` px (`28.030,54 ha`) | `2.528.215` px (`25.093,61 ha`) |
| Ambang Otsu Bertanda (*signed*) | `-0,019309` | `+0,030684` |
| **Ambang Otsu Efektif (`abs(dNDVI)`)** | **`0,102374`** | **`0,093827`** |
| Kerusakan Pra-Morfologi (`damage_raw`) | `252.916` px | `298.536` px |
| **Kerusakan Akhir Pasca-Morfologi (AOI)** | **`194.827` px (`1.933,75 ha` \| `6,90%`)** | **`229.476` px (`2.277,65 ha` \| `9,08%`)** |
| Zona Dalam ($\le 2\text{ km}$ dari kawah) | `5.922` px (`58,78 ha` \| `10,41%`) | `20.142` px (`199,92 ha` \| `33,23%`) |
| Zona Anulus ($2\text{–}3,5\text{ km}$ dari kawah) | `30.379` px (`301,52 ha` \| `13,37%`) | `27.607` px (`274,01 ha` \| `12,96%`) |
| Zona Luar ($> 3,5\text{ km}$ dari kawah) | `158.526` px (`1.573,45 ha` \| `6,24%`) | `181.727` px (`1.803,72 ha` \| `8,06%`) |

Penyaringan morfologi $3 \times 3$ dan batas minimum 10 piksel menyusutkan jumlah piksel kerusakan sebesar `22,97%` pada P6 (`252.916 → 194.827` px) dan `23,13%` pada P7 (`298.536 → 229.476` px), sehingga hanya menyisakan patch kerusakan yang koheren secara spasial.

Visualisasi histogram Otsu dan peta sebaran kerusakan vegetasi tersaji pada `output/figures/02_otsu_histogram_p6.png`, `02_otsu_histogram_p7.png`, `02_vegetation_damage_map_p6.png`, dan `02_vegetation_damage_map_p7.png`.

---

## Bab 7. Metode & Hasil Ekstraksi Fitur Geometri Patch dan Uji Hipotesis Radius (Tahap 5)

### 7.1 Ekstraksi Fitur Geometri Tiap Patch (`utils/patches.py`)
Setiap komponen terhubung pada `labels` diekstrak propertinya melalui `extract_patch_rows()` menggunakan `skimage.measure.regionprops`. Atribut yang dihitung meliputi:
- **Luas geodesik (`patch_area_ha`):** penjumlahan `row_area_m2` per piksel patch dibagi `10.000`.
- **Posisi & jarak ke kawah:** koordinat sentroid `(lon, lat)` serta jarak terdekat (`dist_crater_nearest_m`), rata-rata (`dist_crater_mean_m`), dan sentroid (`dist_crater_centroid_m`) terhadap pusat kawah (`1,49496° LU, 127,63281° BT`).
- **Rasio elongasi (`elongation_ratio`):** perbandingan `axis_major_length / axis_minor_length`, dengan ambang patch memanjang $\ge 1,5$ (`CFG.ELONGATION_MIN = 1,5`).
- **Orientasi & statistik sirkular (`geometry_summary`):** azimut sumbu mayor $\theta_{\text{az}} = (90^\circ - \text{orientation}) \bmod 180^\circ$ (rentang aksial $[0^\circ, 180^\circ)$). Kekompakan arah diukur menggunakan panjang vektor resultan rata-rata (*mean resultant length*):

$$R = \left| \frac{1}{N} \sum_{i=1}^{N} e^{j \cdot 2\theta_i} \right|, \quad \bar{\theta} = \frac{1}{2} \arg\!\left(\sum_{i=1}^{N} e^{j \cdot 2\theta_i}\right) \bmod 180^\circ$$

dengan ambang konsentrasi orientasi $R \ge 0,30$ (`CFG.ORIENTATION_RESULTANT_MIN = 0,30`).

### 7.2 Ringkasan Geometri Patch & Patch Terbesar
Dari `output/tables/03_patch_geometry_summary_p6.csv`, `03_patch_geometry_summary_p7.csv`, `03_damage_patches_p6.csv`, dan `03_damage_patches_p7.csv`, diperoleh karakteristik patch sebagai berikut:

| Metrik Geometri Patch | Pasangan P6 (`6 Sep → 21 Okt`) | Pasangan P7 (`22 Agu → 21 Okt`) |
| --- | ---: | ---: |
| Jumlah Patch ($\ge 10$ px) | `821` patch | `1.104` patch |
| Total Luas Seluruh Patch | `1.933,75 ha` | `2.277,65 ha` |
| Median Luas Patch | `0,278 ha` (`~28` px) | `0,303 ha` (`~30` px) |
| Jumlah & Fraksi Patch Memanjang ($\text{elongasi} \ge 1,5$) | `454` patch (`55,30%`) | `620` patch (`56,16%`) |
| Median Rasio Elongasi | `1,550` | `1,572` |
| Rata-rata Azimut Sumbu Mayor ($\bar{\theta}$) | `130,0°` | `114,9°` |
| **Resultant Ratio Orientasi ($R$)** | **`0,0300`** *(di bawah ambang `0,30`)* | **`0,0238`** *(di bawah ambang `0,30`)* |

Contoh patch terbesar pada **P6** adalah `patch_id = 175` seluas `608,27 ha` (`61.285` px, jarak terdekat ke kawah `1.652,8 m`, elongasi `1,88`, azimut `144,0°`), diikuti `patch_id = 723` (`304,96 ha`, jarak terdekat `8.964,3 m`) dan `patch_id = 468` (`220,84 ha`, jarak terdekat `7.438,0 m`, elongasi `3,33`). Pada **P7**, patch terbesar adalah `patch_id = 194` seluas `538,09 ha` (`54.214` px, jarak terdekat `3.010,4 m`) dan `patch_id = 430` (`219,28 ha`, jarak terdekat `1.107,4 m`). Hal ini menunjukkan adanya patch besar dekat lereng kawah sekaligus sejumlah patch luas di luar radius $3,5\text{ km}$.

### 7.3 Uji Hipotesis Konsentrasi Radius Kawah (`hypothesis_test()`)
Hipotesis kerja menyatakan bahwa kerusakan vegetasi lebih terkonsentrasi di sekitar kawah ($\le 2\text{ km}$ dan anulus $2\text{–}3,5\text{ km}$) serta membentuk patch memanjang dengan orientasi terpusat. Pengujian dilakukan dengan uji $\chi^2$ kontingensi $2 \times 2$ (*chi-square* tanpa koreksi Yates) dan *Risk Ratio* (RR, CI 95%) pada `output/tables/03_radius_hypothesis_p6.csv` dan `03_radius_hypothesis_p7.csv`:

| Pengujian Statistik | Pasangan P6 | Pasangan P7 |
| --- | ---: | ---: |
| Kerusakan Zona $\le 2\text{ km}$ vs $> 3,5\text{ km}$ | `10,41%` vs `6,24%` | `33,23%` vs `8,06%` |
| $\chi^2$ / *p-value* ($\le 2\text{ km}$ vs luar) | $\chi^2 = 1.631,75$, $p < 0,0001$ | $\chi^2 = 46.975,56$, $p < 0,0001$ |
| **Risk Ratio (CI 95%)** ($\le 2\text{ km}$ vs luar) | **`1,6683` (`1,628–1,710`)** | **`4,1222` (`4,073–4,172`)** |
| Kerusakan Anulus $2\text{–}3,5\text{ km}$ vs $> 3,5\text{ km}$ | `13,37%` vs `6,24%` ($\chi^2 = 16.671,67$, $p < 0,0001$) | `12,96%` vs `8,06%` ($\chi^2 = 6.018,49$, $p < 0,0001$) |
| Kriteria Konsentrasi Spasial (`passes_concentration_test`) | **Terpenuhi (`True`)** | **Terpenuhi (`True`)** |
| Kriteria Elongasi & Orientasi (`passes_elongation_criterion`) | **Tidak Terpenuhi (`False`)** | **Tidak Terpenuhi (`False`)** |
| **Keputusan Hipotesis Gabungan (`passes_radius_hypothesis`)** | **Tidak Terbukti (`False`)** | **Tidak Terbukti (`False`)** |

**Interpretasi:** Secara keruangan, **kerusakan vegetasi terbukti sangat terkonsentrasi di dekat kawah** (risiko kerusakan di dalam radius $2\text{ km}$ mencapai `1,67×` lipat pada P6 dan `4,12×` lipat pada P7 dibanding area $> 3,5\text{ km}$, signifikan pada $p < 0,0001$). Sebanyak $>55\%$ patch juga berbentuk memanjang ($\text{elongasi} \ge 1,5$). Namun, karena arah sumbu mayor seluruh patch di AOI menyebar ke berbagai arah lereng dan tidak mengumpul pada satu arah tunggal ($R = 0,030$ pada P6 dan $R = 0,024$ pada P7, jauh di bawah ambang `0,30`), maka kriteria gabungan `passes_radius_hypothesis` dinyatakan **tidak terbukti** secara penuh.

Visualisasi geometri patch dan orientasi tersaji pada `output/figures/03_patch_geometry_p6.png` dan `03_patch_geometry_p7.png`.

---

## Bab 8. Representasi Klaster SWIR & Konsolidasi Output Akhir (Tahap 5–6)

### 8.1 Ekstraksi Klaster Panas SWIR & Arah Terhadap Kawah (`utils/swir.py`)
Untuk melengkapi temuan piksel panas `B12 > 0,50` (`CFG.SWIR_B12_HOT = 0,50`), fungsi `_cluster_fields()` mengelompokkan piksel panas di dalam radius $3,5\text{ km}$ menggunakan pelabelan 8-ketetanggaan (`SWIR_MIN_CLUSTER_PX = 5`), lalu menghitung posisi sentroid, jarak ke kawah, *bearing* (8 sektor arah mata angin: N, NE, E, SE, S, SW, W, NW), serta proporsi piksel klaster yang bersih dari awan (`cloud_valid_pct`).

Dari `output/tables/04_swir_cluster_distance_bearing.csv` dan `05_quantitative_summary.csv`, klaster panas SWIR **yang benar-benar bersih dari awan (`cloud_valid_pct > 0%`)** hanya muncul pada dua tanggal cerah di puncak kawah:
- **`2026-08-22_alternate3`:** terdapat 3 klaster bersih utama di kawah, yakni `cluster_id = 1` (`1,32 ha`, `133` px, jarak `824,1 m`, *bearing* `16,8°` NNE, `100%` bebas awan), `cluster_id = 2` (`1,29 ha`, `130` px, jarak `57,1 m` tepat di bibir kawah, *bearing* `221,4°` SW, `100%` bebas awan), dan `cluster_id = 3` (`0,07 ha`, `7` px, jarak `208,0 m`, *bearing* `91,1°` E, `71,4%` bebas awan).
- **`2026-10-21_primary`:** terdapat 1 klaster bersih di bibir kawah (`cluster_id = 4`, `0,15 ha`, `15` px, jarak `208,0 m`, *bearing* `90,7°` E, `73,3%` bebas awan), sedangkan `cluster_id = 3` (`1,01 ha`, jarak `73,9 m`) terdeteksi di balik tutupan awan tipis/asap (`cloud_labeled_pct = 100%`).

Sementara itu, pada tanggal berawan tebal (`2026-09-26`, `2026-10-26`, `2026-11-10`, dan sebagian besar `2026-11-30`), tingginya jumlah piksel `B12 > 0,50` (misalnya `79.961` px pada 26 Sep atau `61.725` px pada 26 Okt) memiliki `cloud_labeled_pct = 99,96%–100,0%`, sehingga merupakan pantulan puncak awan dan bukan sinyal termal permukaan yang valid. Distribusi jarak dan mawar arah (*rose diagram*) SWIR disajikan pada `output/figures/04_swir_direction_rose.png` dan `04_swir_scl_check.png`.

### 8.2 Konsolidasi Tabel Ringkasan & Arsip Array (`utils/reporting.py`)
Seluruh hasil dari Tahap `00` hingga `04` dikonsolidasikan oleh `build_summary()` dan `write_final_npz()` menjadi dua artefak utama di `output/`:
1. **`output/tables/05_quantitative_summary.csv`:** tabel ringkasan terstruktur berisi `60` baris metrik kunci (cakupan AOI `31.500,74 ha`, ambang Otsu, luas kerusakan per zona, statistik patch, hasil uji hipotesis $\chi^2$ dan *Risk Ratio*, serta ringkasan SWIR 8 tanggal).
2. **`output/arrays/05_mount_ibu_analysis_arrays.npz`:** arsip biner terkompresi berisi array 2D (`NDVI_before`, `NDVI_after`, `dNDVI`, `damage_mask`, `veg_mask`, `valid_pair_p6`, `pixel_area_m2`, masker panas SWIR per tanggal, serta metadata geospasial `transform`, `crs`, dan `bounds`) yang menjadi input langsung bagi notebook analisis lanjutan Orang 3 (`03_analysis_evaluation.ipynb`).
