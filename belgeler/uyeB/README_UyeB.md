# Üye B – Kural Tabanlı CpG Adası Taraması (Eylem Alkın)

**Grup 10 · MBG403 Biyoinformatik · Güncelleme 21.12.2026**

## Asıl sonuç: tüm chr21

| Dosya | İçerik |
|---|---|
| **`results/kural_tabanli_adalar.bed`** | Tüm kromozomda kural tabanlı adalar (maskesiz tarama, 4.336 ada). Üye E değerlendirmede bu dosyayı kullanır. |
| `results/uyeB/tum_chr21/` | Maskeli tarama BED'i, iki taramanın ada tabloları, filtre akış tablosu, özet, üç şekil, yazılım sürümleri |
| `scripts/kural_tabanli_tarama_tum_uyeB.py` | Yukarıdaki her dosyayı bu betik üretir |

```bash
python scripts/kural_tabanli_tarama_tum_uyeB.py     # depo kök klasöründen, ~10 sn
```

Girdiler: `data/ham/chr21.fa.gz` (küçük harfler tekrarlar için gerekir) ve `data/islenmis/chr21_cpgIslands.bed`. Gerekenler: Python 3, NumPy, pandas, Matplotlib.

**Yöntem:** 200 bp pencere, 50 bp adım; N içeren pencereler atlanır; GC > %50 ve CpG o/e > 0,6 olan pencereler aday; örtüşen ya da bitişik adaylar birleştirilir; ≥ 200 bp olanlar tutulur (Gardiner-Garden & Frommer 1987). Pencere ızgarası kromozomun 0. bazından başlar, bölge sınırlarına bağlı değildir. Tarama iki kez yapılır: maskesiz (bütün bazlar) ve maskeli (tekrar bölgeleri N sayılır).

| | Maskesiz | Maskeli |
|---|---|---|
| Ada | **4.336** | 1.723 |
| Medyan / en uzun | 300 / 13.750 bp | 300 / 3.400 bp |
| Yakalanan UCSC adası (446) | 439 | 434 |
| Baz duyarlılığı / kesinliği | 0,956 / 0,208 | 0,830 / 0,443 |
| Jaccard | 0,206 | 0,406 |
| Ada bazlarında tekrar oranı | %49,6 | – |

## Ara kontrol sonucu: bölge 2

İlk tarama yalnızca bölge 2'de yapılmıştı (chr21:14.578.925–22.596.649; 420 ada). Bu dosyalar `scripts/kural_tabanli_tarama_uyeB.py` ve `results/uyeB/` altında duruyor; ara kontrolün kaydı olarak değiştirilmedi.

## Belgeler

- `belgeler/uyeB/ilerleme_notu_uyeB.md`: ilerleme notu (21.12 güncel)
- `belgeler/uyeB/filtre_akis_kural_tum.md`: tüm kromozom filtre akışı
- `belgeler/uyeB/filtre_akis_kural.md`: bölge 2 filtre akışı
- `belgeler/uyeB/VERI_SOZLUGU_uyeB.md`: dosyalar ve sütunlar
- YZ kayıtları depo kökündeki `YZ_GUNLUGU.md` dosyasındadır.
