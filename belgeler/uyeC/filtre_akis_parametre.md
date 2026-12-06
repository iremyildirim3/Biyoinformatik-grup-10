# Parametre tahmini akış tablosu – Üye C (tüm chr21)

| Adım | İşlem | Girdi | Çıktı | Not |
|------|-------|-------|-------|-----|
| 1 | Kromozom dizisini oku | chr21.fa.gz | 46.709.983 bp | |
| 2 | N bazlarını dışla | dizi | 40.088.619 A/C/G/T bazı | 6.621.364 N sayılmaz |
| 3 | UCSC adalarını oku | chr21_cpgIslands.bed | 446 ada | 0 tabanlı, yarı açık |
| 4 | Baz etiketleme | dizi + ada koordinatları | her baz ∈ {DISI, ADA} | ADA = 348.484 baz |
| 5 | Geçiş sayımı | ardışık etiket çiftleri | 2×2 sayım | N'ye komşu çiftler hariç; 446 giriş, 446 çıkış |
| 6 | Geçiş olasılığı | sayım + 1 | 2×2 olasılık | satır normalize |
| 7 | Basit yayılım | (etiket, baz) | 2×4 | +1 pseudocount |
| 8 | Dinükleotit yayılım | (etiket, önceki baz, baz) | 2×4×4 | +1 pseudocount |
| 9 | JSON / CSV yaz | olasılıklar + sayımlar | hmm_parametreleri.json + tablolar | Üye D girdisi |

**Kritik gözlem:** P(G|C, ADA) / P(G|C, DISI) = 0,294 / 0,053 ≈ 5,6 → dinükleotit model CpG'yi ayırt eder.
