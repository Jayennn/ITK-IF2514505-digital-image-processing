# Panduan Labeling Ground Truth (150 Titik)

File: `docs/analysis/tables/11_ground_truth_samples.csv`

## Aturan label

Isi kolom `label` dengan angka:

| Label | Arti | Contoh |
| ---: | --- | --- |
| `0` | Tidak ada perubahan/kerusakan | Vegetasi tetap hijau/rapat; tidak ada endapan baru |
| `1` | Kehilangan vegetasi/endapan vulkanik | Vegetasi hilang, tanah terbuka, abu/piroklastik, lahar |
| `2` | Tidak yakin/tertutup awan | Piksel gelap, bayangan, awan tipis, batas ambigu |

Kolom lain:

- `confidence`: `tinggi`, `sedang`, atau `rendah`.
- `labeler`: inisial/nama pelabel.
- `notes`: alasan singkat, terutama untuk label `2`.

## Cara melabeli

1. Buka `06_ground_truth_sample_map.png` untuk melihat posisi titik.
2. Buka citra before/after yang sesuai di QGIS/Google Earth/notebook.
3. Untuk setiap `sample_id`, bandingkan citra sebelum dan sesudah pada koordinat tersebut.
4. Isi `label`, `confidence`, `labeler`, dan `notes`.
5. Jangan mengubah kolom `predicted_damage`; kolom itu adalah prediksi model yang akan dievaluasi.
6. Setelah selesai, jalankan ulang sel evaluasi di `03_analysis_evaluation.ipynb`.

## Pembagian tugas

Total 150 titik. Bagi rata:

- Orang 1: `S001`–`S050`
- Orang 2: `S051`–`S100`
- Orang 3: `S101`–`S150`

Setiap pelabel harus memeriksa ulang 10% titik milik pelabel lain untuk konsistensi.

## Subset untuk metrik akurasi

- `random_valid::*` (99 titik): subset **tidak bias** untuk precision, recall, F1, IoU, dan overall accuracy.
- `damage_enriched` (30 titik): untuk uji visual/feature; jangan dipakai sebagai sampel akurasi tanpa pembobotan.
- `vegetation_non_damage` (21 titik): kontrol visual.

Karena prevalensi kerusakan hanya ±7%, subset `random_valid` diperkirakan hanya berisi ±7 titik positif. Laporkan confidence interval dan jangan mengklaim presisi tinggi dari sampel sekecil itu.
