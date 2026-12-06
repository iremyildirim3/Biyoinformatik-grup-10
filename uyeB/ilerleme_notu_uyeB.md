# Üye B – İlerleme Notu (Ara Kontrol 06.12.2026)

**Rol:** Kural tabanlı tarama (kayan pencere + ada birleştirme)
**Üye:** Eylem Alkın
**Bölge:** bolge2_UyeB · chr21:14.578.925–22.596.649 (0 tabanlı, yarı açık) · 8.017.724 bp (N yok)

## Yapılanlar

1. **Veri:** Veri hazırlığı (Üye A) çıktılarından `data/islenmis/chr21_bolge2_UyeB.fa.gz` ve bölgeye düşen UCSC adaları (`chr21_cpgIslands_bolge2_UyeB.bed`, 8 ada) alındı.
2. **Kayan pencere:** 200 bp pencere, 50 bp adım; her pencerede GC% ve CpG gözlenen/beklenen (o/e) hesaplandı. Bölgede N olmadığı için hiçbir pencere dışlanmadı.
   - Toplam pencere: **160.351**
   - Aday (GC > %50 **ve** o/e > 0,6): **1.358**
3. **Birleştirme:** Örtüşen/ardışık aday pencereler birleştirildi → 420 bölge.
4. **Uzunluk filtresi:** ≥ 200 bp olanlar tutuldu → **420 kural tabanlı ada**.
5. **Çıktılar** (hepsi `betikler/kural_tabanli_tarama_uyeB.py` ile üretilir):
   - `results/uyeB/kural_adalari_bolge2.bed` (chrom, start, end, name, score)
   - `results/uyeB/kural_adalari_bolge2.csv` (ek: uzunluk, GC, o/e, CpG sayısı)
   - `results/uyeB/ucsc_karsilastirma.json` (UCSC ile örtüşme ve tekrar oranı)
   - `results/uyeB/sekil_kayan_pencere_ucsc_cevresi.png` (ilk 4 UCSC adasının çevresi)
   - `results/uyeB/sekil_ada_uzunluk_dagilimi.png`
   - `results/uyeB/ozet.json`, `pencere_istatistik.csv`, `yazilim_surumleri.json`
6. **Doğrulama:**
   - 700 bp'lik yapay dizi (ortada 300 bp CG-zengin): birleşik ada doğru konumda (150–550, 400 bp) bulundu.
   - 8 UCSC adasının **hepsi** en az bir kural adasıyla örtüşüyor; UCSC ada bazlarının %99,8'i kural adalarının içinde.
   - Jaccard indeksi düşük (0,059); kural adası bazlarının yalnızca %5,9'u bir UCSC adasına denk geliyor.
   - Betik, Üye A tarafından depodaki dosyalarla yeniden çalıştırıldı; BED ve CSV çıktıları birebir aynı çıktı.
7. **Özet istatistik (kural adaları):**
   - Medyan uzunluk: 300 bp; en uzun: 1.900 bp
   - Ortalama GC: %53,7; ortalama o/e: 0,71

## İlk bulgu: fazla adaların kaynağı

Ham dizideki küçük harfler (RepeatMasker/TRF tekrarları) kullanılarak bakıldığında kural adası bazlarının **%83,1'i** tekrar bölgesinde; **420 adanın 399'u** çoğunlukla tekrardan oluşuyor (bölgenin tamamında bu oran %49,6). UCSC `cpgIslandExt` tekrarları maskelenmiş diziden hesaplandığı için bu adaları içermez. Fazla adaların çoğu bu nedenle "yanlış pozitif" olmaktan çok, maskeleme farkından kaynaklanıyor.

## Sonraki adımlar (07–11 Aralık planı)

- Taramayı tüm kromozoma genişletmek ve `results/kural_tabanli_adalar.bed` dosyasını üretmek.
- Taramayı küçük harfleri N yapılmış (maskeli) dizide de çalıştırıp maskesiz sonuçla karşılaştırmak.
- Eşik duyarlılık tablosu (GC 45–55, o/e 0,5–0,7, pencere 100–500).
- Kod incelemesi: Üye A veya C'nin betiğini incelemek.

## Yazılım

Python 3 · NumPy · pandas · Matplotlib (sürümler `results/uyeB/yazilim_surumleri.json` dosyasında)

## Notlar / kararlar

- BED şeması ortak: chrom, start, end, name, score (0 tabanlı, yarı açık).
- Ham veriye dokunulmadı; tüm işlemler kopya üzerinde kodla yapıldı.
- Kural yöntemi, HMM (Üye C/D) ve UCSC karşılaştırması Üye E'de tüm kromozom üzerinde birleştirilecek.
