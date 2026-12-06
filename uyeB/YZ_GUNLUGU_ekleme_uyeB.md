<!-- Bu kayıtlar depodaki YZ_GUNLUGU.md dosyasının sonuna, olduğu gibi eklenecek. -->

## 2026-12-06 – Kayan pencere ve ada birleştirme kodu (Üye B)
- **Amaç:** Bölge 2'de kural tabanlı CpG adası taraması.
- **İstem:** "chr21 bölge2 FASTA (8 Mb) için 200 bp / 50 bp kayan pencere ile GC% ve CpG o/e hesapla; GC>50 ve o/e>0.6 aday işaretle; örtüşenleri birleştir, ≥200 bp tut; BED yaz. Önce 20–700 bp yapay dizide doğrula."
- **Sonuç:** `betikler/kural_tabanli_tarama_uyeB.py`; 160.351 pencere, 1.358 aday, 420 ada. Yapay dizide ada doğru bulundu.
- **Doğrulama:** Elle seçilen 200 bp'lik CG-zengin bir pencerenin GC ve o/e değeri elle hesaplandı ve kodla eşleşti. 8 UCSC adasının 8'i kural adalarıyla örtüştü.

## 2026-12-06 – Kayan pencere grafiği (Üye B)
- **Amaç:** UCSC adalarının çevresinde GC% ve o/e izlerini göstermek.
- **İstem:** "UCSC adalarının ±2.5 kb çevresinde GC% ve o/e izlerini çiz, UCSC ve kural adalarını gölgele."
- **Sonuç:** `results/uyeB/sekil_kayan_pencere_ucsc_cevresi.png`.
- **Doğrulama:** Görsel kontrol: UCSC adalarında GC ve o/e eşikleri aşıyor.

## 2026-12-06 – Paketin kontrolü ve düzeltilmesi (Üye A, Üye B için)
- **Amaç:** Üye B paketinin depoya girmeden önce kontrolü.
- **İstem:** Üye A, Claude'dan paketi kontrol edip eksikleri düzeltmesini istedi.
- **Sonuç:** Betik, sonuçlardaki her dosyayı (ozet.json, UCSC karşılaştırması, yazılım sürümleri) üretecek şekilde tamamlandı; Biopython bağımlılığı kaldırıldı; grafiklerde Türkçe karakterler ve açıklama kutusu düzeltildi; ham dizideki küçük harflerle ada bazlarının tekrar oranı eklendi; ilerleme notundaki üye adı düzeltildi.
- **Doğrulama:** Düzeltilmiş betik depodaki dosyalarla çalıştırıldı; BED ve CSV çıktıları ilk sürümle birebir aynı çıktı. UCSC örtüşmesi ve tekrar oranı ayrı bir betikle yeniden hesaplanıp aynı bulundu.

**Not:** Yapay zekâ yalnızca kod iskeleti, hata ayıklama ve kontrol için kullanıldı. Tüm sayılar çalıştırılan Python kodundan alındı.
