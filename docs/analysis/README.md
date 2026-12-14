# Analisis & Evaluasi — Output Orang 3

Folder ini berisi output analisis lanjutan yang dihasilkan oleh
`03_analysis_evaluation.ipynb` dan `analysis_evaluation.py`. Semua input berasal
dari `output/` hasil `main.ipynb`; tidak ada perubahan pada preprocessing,
segmentasi, maupun `utils/`.

Jalankan ulang dari root repo:

```powershell
python analysis_evaluation.py
```

atau buka dan jalankan `03_analysis_evaluation.ipynb` dari atas ke bawah.

## Konvensi

- `dNDVI = NDVI_before - NDVI_after`; nilai positif berarti kehilangan vegetasi.
- P6 = `2026-09-06_alternate2` → `2026-10-21_primary` (45 hari), pasangan utama.
- P7 = `2026-08-22_alternate3` → `2026-10-21_primary` (60 hari), sensitivitas.
- Luas memakai luas piksel geodesik (rata-rata ±99,25 m²/piksel), bukan 10×10 m.
- Otsu dihitung pada `abs(dNDVI)` vegetasi; ambang efektif = magnitudo Otsu.

## Tabel

| File | Isi |
| --- | --- |
| `tables/01_analysis_summary.csv` | Ringkasan angka utama untuk laporan |
| `tables/02_pair_comparison.csv` | Perbandingan P6 vs P7 |
| `tables/03_threshold_sensitivity_p6.csv` | Sweep ambang dNDVI P6 |
| `tables/03b_threshold_equivalence.csv` | P6 pada ambang P7 (perbandingan adil) |
| `tables/04_morphology_sensitivity_p6.csv` | Sweep kernel morfologi |
| `tables/05_min_area_sensitivity_p6.csv` | Sweep minimum patch |
| `tables/06_patch_size_summary.csv` | Konsentrasi ukuran patch |
| `tables/07_bearing_sector_summary.csv` | Luas patch per sektor arah |
| `tables/08_distance_zone_summary.csv` | Zona jarak + densitas kerusakan |
| `tables/09_swir_validity_summary.csv` | Validitas hot pixel SWIR terhadap awan |
| `tables/10_pif_summary.csv` | Kualitas normalisasi PIF |
| `tables/11_ground_truth_samples.csv` | 150 titik ground truth (label manual) |
| `tables/12_ground_truth_evaluation.csv` | Metrik akurasi (setelah label diisi) |

## Gambar

| File | Isi |
| --- | --- |
| `figures/01_threshold_sensitivity.png` | Luas dan jumlah patch vs ambang |
| `figures/02_patch_size_distribution.png` | Distribusi dan konsentrasi ukuran patch |
| `figures/03_distance_bearing_summary.png` | Intensitas per zona jarak + sektor arah |
| `figures/04_swir_validity.png` | Hot mentah vs hot valid setelah mask awan |
| `figures/05_pif_rmse.png` | RMSE PIF sebelum vs sesudah normalisasi |
| `figures/06_ground_truth_sample_map.png` | Peta 150 titik ground truth |
| `figures/07_ground_truth_confusion_matrix.png` | Confusion matrix (setelah label diisi) |

## Ground truth

`tables/11_ground_truth_samples.csv` berisi 150 titik:

- 99 titik `random_valid::*` (33 per zona jarak) untuk estimasi akurasi tidak bias.
- 30 titik `damage_enriched` untuk uji visual/feature.
- 21 titik `vegetation_non_damage` untuk kontrol visual.

Isi kolom `label` dengan `0` (tidak berubah), `1` (kehilangan vegetasi/endapan),
atau `2` (tidak yakin/awan). Setelah itu jalankan ulang sel evaluasi di notebook.
Metrik dihitung terpisah untuk subset `random_valid` dan seluruh titik berlabel.
Panduan labeling ada di [`ground_truth_guide.md`](ground_truth_guide.md).
