# Filtre akış tablosu – Kural tabanlı tarama (tüm chr21)

Kaynak: `results/uyeB/tum_chr21/filtre_akis_tum.csv` (betik üretir). Dizi uzunluğu 46.709.983 bp.

| Adım | İşlem | Maskesiz | Maskeli | Gerekçe |
|---|---|---|---|---|
| 1 | 200 bp pencere / 50 bp adım (0. bazdan) | 934.196 pencere | 934.196 pencere | ⌊(L − 200) / 50⌋ + 1 |
| 2 | N içeren pencereler atlandı | 801.571 | 263.678 | Bilinmeyen baz; maskelide tekrarlar da N sayılır |
| 3 | GC > %50 ve o/e > 0,6 | 17.732 aday | 7.376 aday | Gardiner-Garden & Frommer (1987) |
| 4 | Örtüşen/bitişik pencereler birleştirildi | 4.336 bölge | 1.723 bölge | Komşu pencereler tek ada |
| 5 | Uzunluk ≥ 200 bp | **4.336 ada** | **1.723 ada** | Birleşik bölgeler en az bir pencere uzunluğunda olduğu için elenen yok |

**UCSC ile karşılaştırma** (`ozet_tum.json`, 446 UCSC adası):

| | Maskesiz | Maskeli |
|---|---|---|
| Yakalanan UCSC adası | 439 | 434 |
| Baz duyarlılığı | 0,956 | 0,830 |
| Baz kesinliği | 0,208 | 0,443 |
| Jaccard | 0,206 | 0,406 |

Maskesiz taramada kural adası bazlarının %49,6'sı tekrar bölgesinde ve 4.336 adanın 2.556'sı çoğunlukla tekrardan oluşuyor. Tekrarlar maskelenince ada sayısı 4.336'dan 1.723'e iniyor, kesinlik ve Jaccard yaklaşık iki katına çıkıyor; buna karşılık duyarlılık 0,96'dan 0,83'e düşüyor, çünkü bazı UCSC adaları tekrarlara bitişik ya da kısmen tekrar içinde.
