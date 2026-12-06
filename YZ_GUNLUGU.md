# YZ günlüğü

Ödev kuralı gereği yapay zekâ ile yapılan her oturum burada kısaca not edilir: amaç, istem, sonuç ve doğrulama yöntemi. Her üye kendi oturumlarını bu dosyanın sonuna, aynı biçimde ekler.

## 2026-12-05 – Veri hazırlığı defteri (Üye A)
- **Amaç:** chr21 dizisini indirmek, N bölgelerini maskelemek, bileşimi özetlemek ve kromozomu 5 üyeye bölmek.
- **İstem:** Claude'dan, ödev sayfasındaki veri hazırlığı görevini yapan, Colab'da çalışan, Türkçe açıklamalı bir defter istendi.
- **Sonuç:** `notebooks/UyeA_Veri_Hazirligi_1.ipynb`, bölüm 1–10. Tüm sayılar ve şekiller defterin Colab'da çalıştırılmasıyla üretildi; YZ hiçbir sayıyı kendisi vermedi.
- **Doğrulama:** (1) Fonksiyonlar, elle sayılmış 16 bazlık bir test dizisinde `assert` ile sınandı. (2) Bölgelerin uzunluk ve N dışı baz toplamlarının tüm kromozoma eşit olduğu kontrol edildi. (3) N blokları bağımsız kontrol betiğiyle yeniden bulundu ve BED dosyasıyla birebir aynı çıktı.

## 2026-12-05 – CpG adası bölümü (Üye A)
- **Amaç:** UCSC `cpgIslandExt` tablosunu indirip chr21 adalarını BED'e çevirmek, üyelere dağıtmak ve özelliklerini çizmek.
- **İstem:** Önce Colab'daki Gemini'den istendi. Gemini dosyayı bulamayınca uydurma 5 satırlık bir örnek tablo üretti; bu fark edildi ve kod tamamen silindi. Bölüm Claude ile gerçek UCSC verisi kullanılarak yeniden yazıldı.
- **Sonuç:** Defterin 11. bölümü (11a–11e, 11g); chr21'de 446 ada, ada BED'leri ve Şekil 4–6.
- **Doğrulama:** (1) Ada uzunluğunun `chromEnd − chromStart`'a eşit olduğu, koordinatların kromozom içinde kaldığı ve adaların çakışmadığı `assert` ile kontrol edildi. (2) Her adanın CpG sayısı kendi dizimizden yeniden sayıldı; adaların %76,5'inde UCSC ile aynı, tamamında UCSC'ninkine eşit ya da büyük çıktı (UCSC tekrarları maskeleyerek sayar). (3) 446 adanın tamamı UCSC REST API'sinden alınan kayıtlarla koordinat, uzunluk, CpG/GC sayısı ve o/e bakımından birebir aynı çıktı. (4) Üç ada Genome Browser'da gözle kontrol edildi: chr21:5.020.208–5.023.177, chr21:8.431.969–8.441.142 ve chr21:44.371.264–44.371.487 (tarayıcı 1 tabanlı gösterir).

## 2026-12-06 – Bölge 1 QC, kayan pencere ve indirme kaydı (Üye A)
- **Amaç:** Ödevdeki "her üye kendi bölgesinde QC ve kayan pencere yapar" maddesi; Colab yeniden indirdiğinde ilk indirme tarihinin korunması.
- **İstem:** Claude'dan bölge QC'si ve 200 bp pencere / 50 bp adımlı kayan pencere hücresi (11f) istendi; indirme hücrelerinin ilk indirmenin tarihini ve MD5'ini sabit tutması istendi.
- **Sonuç:** 291.575 pencere; QC tablosu, pencere tablosu ve Şekil 7–8. İndirme kayıtlarında ilk tarih korunuyor, yeniden indirme tarihi ayrıca yazılıyor.
- **Doğrulama:** (1) Rastgele pencereler bileşim fonksiyonuyla yeniden hesaplanıp `assert` ile karşılaştırıldı. (2) Yeniden indirilen iki dosyanın MD5'i ilk indirmeyle aynı çıktı. (3) 10,9–13,0 Mb arasındaki düz desen, GRCh38'deki modellenmiş sentromer dizisiyle ilgili literatürle karşılaştırıldı.

## 2026-12-06 – Bağımsız kontrol betiği (Üye A)
- **Amaç:** Veri hazırlığının tüm çıktılarını defterin kodunu kullanmadan doğrulamak.
- **İstem:** Claude'dan, ham dosyalardan her şeyi farklı yöntemlerle (düz metin sayımı, düzenli ifadeler, döngüyle pencere hesabı) yeniden hesaplayıp çıktılarla karşılaştıran bir betik istendi.
- **Sonuç:** `scripts/bagimsiz_kontrol.py`. İlk çalıştırmada yalnızca bir kontrol geçmedi: veri sözlüğünde Şekil 1–3 eksikti; sözlük düzeltildi. Depodaki son halde 44 kontrolün 44'ü geçiyor.
- **Doğrulama:** Betiğin bulduğu eksik veri sözlüğünde elle kontrol edilerek doğrulandı.

## 2026-12-06 – GitHub deposu ve görev belgesi (Üye A)
- **Amaç:** Ödevin istediği depo yapısını kurmak ve diğer üyelerin görevlerini tek belgede toplamak.
- **İstem:** Claude'dan veri hazırlığı çıktılarını depoya yerleştirmesi, README, `GOREVLER.md` ve ilk toplantı notunu yazması istendi.
- **Sonuç:** Depo yapısı, `README.md`, `GOREVLER.md`, `toplantilar/2026-11-21.md`.
- **Doğrulama:** Rol dağılımı, toplantı tarihi ve kararları grup tarafından verildi; görev tanımları ödev sayfasıyla karşılaştırıldı. Kontrol betiği depo üzerinde çalıştırılarak tüm dosyaların tutarlı olduğu doğrulandı.

## 2026-12-06 – Kayan pencere ve ada birleştirme kodu (Üye B)
- **Amaç:** Bölge 2'de kural tabanlı CpG adası taraması.
- **İstem:** "chr21 bölge2 FASTA (8 Mb) için 200 bp / 50 bp kayan pencere ile GC% ve CpG o/e hesapla; GC>50 ve o/e>0.6 aday işaretle; örtüşenleri birleştir, ≥200 bp tut; BED yaz. Önce 20–700 bp yapay dizide doğrula."
- **Sonuç:** `scripts/kural_tabanli_tarama_uyeB.py`; 160.351 pencere, 1.358 aday, 420 ada. Yapay dizide ada doğru bulundu.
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
