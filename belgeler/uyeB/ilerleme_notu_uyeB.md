# Üye B – İlerleme Notu (güncelleme 21.12.2026)

**Rol:** Kural tabanlı tarama (kayan pencere + ada birleştirme)
**Üye:** Eylem Alkın
**Kapsam:** Tüm chr21 (hg38) · 46.709.983 bp

## Ara kontrol (06.12.2026)

Tarama önce bölge 2'de (chr21:14.578.925–22.596.649) yapıldı: 160.351 pencere, 1.358 aday, 420 ada; bölgedeki 8 UCSC adasının 8'i yakalandı. Bu sonuç `results/uyeB/` altında duruyor.

## Tüm kromozom taraması (21.12.2026)

1. **Veri:** `data/ham/chr21.fa.gz` ve 446 UCSC adası (`data/islenmis/chr21_cpgIslands.bed`).
2. **Yöntem:** 200 bp pencere, 50 bp adım; N içeren pencereler atlandı; GC > %50 ve o/e > 0,6 olan pencereler birleştirildi; ≥ 200 bp olanlar tutuldu. Pencere ızgarası kromozomun 0. bazından başlıyor; böylece bölge sınırları sonucu etkilemiyor.
3. **İki tarama:** maskesiz (bütün bazlar) ve maskeli (ham dizideki küçük harfli tekrar bazları N sayılarak). Maskeli tarama 5 ve 6 Aralık toplantılarındaki karar üzerine eklendi.
4. **Sonuçlar:**

| | Maskesiz | Maskeli |
|---|---|---|
| Aday pencere | 17.732 | 7.376 |
| Ada | **4.336** | 1.723 |
| Medyan / en uzun | 300 / 13.750 bp | 300 / 3.400 bp |
| Ortalama GC / o/e | %56,1 / 0,68 | %60,5 / 0,70 |
| Yakalanan UCSC adası (446) | 439 | 434 |
| Baz duyarlılığı / kesinliği | 0,956 / 0,208 | 0,830 / 0,443 |
| Jaccard | 0,206 | 0,406 |

5. **Çıktılar** (hepsi `scripts/kural_tabanli_tarama_tum_uyeB.py` ile üretilir):
   - `results/kural_tabanli_adalar.bed`: asıl teslim, maskesiz tarama
   - `results/uyeB/tum_chr21/`: maskeli BED, ada tabloları, filtre akış tablosu, özet, üç şekil
6. **Doğrulama:**
   - Bölge 2'deki 420 ada, tüm kromozom taramasının o bölgeye düşen adalarıyla aynı çıktı (ilk sürümde).
   - İlk tüm kromozom sürümü 5 bölgeyi ayrı ayrı tarayıp birleştiriyordu (4.312 ada). Pencere ızgarası her bölgenin başında yeniden başladığı için ada sınırları birkaç baz kayıyordu; tek geçişli taramaya geçilince 4.336 ada bulundu. İlk sürümün tarama fonksiyonu kromozoma tek parça olarak uygulandığında da aynı 4.336 ada çıkıyor.
   - BED sıralı, çakışmasız ve 5 sütunlu ortak şemaya uygun.
   - UCSC örtüşmesi ve tekrar oranı ayrı bir hesapla yeniden bulundu.

## Yorum

Kural tabanlı tarama UCSC adalarının neredeyse hepsini yakalıyor ama UCSC'den yaklaşık 10 kat fazla ada buluyor. Fazla adaların büyük kısmı tekrar dizilerinden geliyor (ada bazlarının %49,6'sı tekrar; 2.556 ada çoğunlukla tekrardan oluşuyor). UCSC adaları tekrarları maskelenmiş diziden hesaplandığı için tekrarlar maskelenince kesinlik ve Jaccard yaklaşık iki katına çıkıyor. Kalan fark, UCSC'nin farklı bir algoritma (`cpg_lh`) kullanmasından kaynaklanıyor olabilir. Kromozom boyunca dağılım şeklinde adaların 41 Mb sonrasında yoğunlaştığı görülüyor; UCSC adaları da aynı bölgede yoğun.

## Sonraki adımlar

- `results/kural_tabanli_adalar.bed` dosyasını Üye E'ye iletmek (duyarlılık, kesinlik, TSS yakınlığı).
- Eşik duyarlılığı: GC 45–55, o/e 0,5–0,7, pencere 100–500 bp.
- Kod incelemesi: bir arkadaşın betiğini incelemek.
