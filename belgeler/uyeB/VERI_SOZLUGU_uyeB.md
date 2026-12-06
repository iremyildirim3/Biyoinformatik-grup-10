# Veri Sözlüğü – Üye B katkıları

| Dosya | Kaynak / türetim | Sürüm / tarih | Boyut / satır | Sütunlar ve anlamları | Notlar |
|-------|------------------|---------------|---------------|-----------------------|--------|
| data/islenmis/chr21_bolge2_UyeB.fa.gz | Veri hazırlığı (Üye A); chr21.fa.gz'den kesildi | hg38, 05.12.2026 | ~2,4 MB | FASTA, tek kayıt; başlıkta koordinat | 14.578.925–22.596.649; N yok; büyük harf |
| data/islenmis/chr21_cpgIslands_bolge2_UyeB.bed | UCSC cpgIslandExt → chr21 → bölge ataması (Üye A) | hg38, 05.12.2026 | 8 satır | chrom, start, end, name | 4 sütun; 0 tabanlı, yarı açık |
| data/ham/chr21.fa.gz | UCSC hg38 (Üye A indirdi) | 05.12.2026 | 46.709.983 bp | FASTA; küçük harf = tekrar | Yalnızca tekrar oranı için okunur |
| results/uyeB/kural_adalari_bolge2.bed | Kural tabanlı tarama | 06.12.2026 | 420 satır | chrom, start, end, name, score | score = o/e × 500 (en fazla 1000) |
| results/uyeB/kural_adalari_bolge2.csv | Aynı adalar + istatistik | 06.12.2026 | 420 satır | + length (bp), gc (%), oe, cpg (CpG sayısı) | Rapor tabloları için |
| results/uyeB/ucsc_karsilastirma.json | Kural adaları × UCSC adaları | 06.12.2026 | – | yakalanan ada, kesişim bp, duyarlılık, kesinlik, Jaccard, tekrar oranı | bedtools intersect/jaccard karşılığı |
| results/uyeB/pencere_istatistik.csv | Tüm pencerelerin GC ve o/e özeti | 06.12.2026 | 8 satır | count, mean, std, min, %25, %50, %75, max | |
| results/uyeB/sekil_kayan_pencere_ucsc_cevresi.png | Matplotlib | 06.12.2026 | – | – | İlk 4 UCSC adasının ±2,5 kb çevresi |
| results/uyeB/sekil_ada_uzunluk_dagilimi.png | Matplotlib | 06.12.2026 | – | – | Histogram |
| results/uyeB/ozet.json | Betik özeti | 06.12.2026 | – | parametreler + sayılar | Tekrarlanabilirlik |
| results/uyeB/yazilim_surumleri.json | Çalışma ortamı | 06.12.2026 | – | python, numpy, pandas, matplotlib | Rapor için |

**Parametreler (kural):**
- Pencere: 200 bp, adım 50 bp
- Eşik: GC > %50, CpG o/e > 0,6
- Minimum ada uzunluğu: 200 bp
- Formül: o/e = (CpG sayısı × pencere uzunluğu) / (C sayısı × G sayısı)

**Koordinat:** Tüm BED'ler 0 tabanlı, yarı açık (UCSC uyumlu).
