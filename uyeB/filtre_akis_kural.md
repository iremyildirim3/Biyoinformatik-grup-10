# Filtre akış tablosu – Kural tabanlı tarama (Bölge 2)

| Adım | İşlem | Önce | Sonra | Elenen | Gerekçe |
|------|-------|------|-------|--------|---------|
| 1 | Ham bölge dizisi (FASTA) | 8.017.724 bp | 8.017.724 bp | 0 | N yok, hazırlıkta temizlenmiş |
| 2 | 200 bp pencere / 50 bp adım | – | 160.351 pencere | – | ⌊(L − 200) / 50⌋ + 1 |
| 3 | N içeren pencereler | 160.351 | 160.351 | 0 | Bölgede N yok |
| 4 | GC > %50 ve o/e > 0,6 | 160.351 | 1.358 aday | 158.993 | Gardiner-Garden & Frommer (1987) eşiği |
| 5 | Örtüşen/ardışık birleştirme | 1.358 pencere | 420 ada | – | Komşu pencereler tek adada birleşir |
| 6 | Uzunluk ≥ 200 bp | 420 | 420 | 0 | Birleşik adalar en az bir pencere (200 bp) uzunluğunda |

**UCSC ile karşılaştırma** (`results/uyeB/ucsc_karsilastirma.json`):
- UCSC adası (bölge 2): 8; kural adası: 420
- Yakalanan UCSC adası: 8/8; UCSC ile örtüşen kural adası: 7/420 (bir kural adası iki UCSC adasını kapsıyor)
- Baz düzeyinde duyarlılık 0,998, kesinlik 0,059; Jaccard 0,059
- Kural adası bazlarının %83,1'i tekrar bölgesinde; 420 adanın 399'u çoğunlukla tekrar

Fark, kural yönteminin tekrar (Alu vb.) bölgelerini maskelemeden çalışmasından kaynaklanır; UCSC `cpgIslandExt` tekrarları maskelenmiş diziden hesaplanır. Tartışmada belirtilecek.
