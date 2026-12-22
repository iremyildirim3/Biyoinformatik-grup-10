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

## 2026-12-06 – HMM geçiş ve yayılım sayımı (Üye C)
- **Amaç:** HMM parametrelerini UCSC adalarından sayımla tahmin etmek.
- **İstem:** "UCSC adalarını ADA etiketi kabul edip chr21 bölge3 dizisinde başlangıç, geçiş ve emisyon (basit + dinükleotit) olasılıklarını sayımla tahmin et. Pseudocount=1 kullan. JSON ve CSV yaz."
- **Sonuç:** Bölge 3 için parametreler; P(G|C, ADA) ≈ 0,27, P(G|C, DISI) ≈ 0,038.
- **Doğrulama:** ADA baz sayısı UCSC ada uzunluklarının toplamıyla eşleşti; ada giriş sayısı ada sayısına (19) eşit çıktı.

## 2026-12-06 – Viterbi için JSON biçimi (Üye C)
- **Amaç:** Parametreleri Üye D'nin Viterbi kodunun doğrudan okuyacağı biçimde yazmak.
- **İstem:** "Parametreleri Üye D'nin Viterbi kodunun doğrudan okuyacağı iç içe dict formatında yaz."
- **Sonuç:** `hmm_parametreleri.json`.
- **Doğrulama:** Anahtarlar (start_probs, transition_probs, emission_*) tutarlı.

## 2026-12-06 – Paketin kontrolü ve tüm kromozoma genişletilmesi (Üye A, Üye C için)
- **Amaç:** Üye C paketinin depoya girmeden önce kontrolü.
- **İstem:** Üye A, Claude'dan paketi kontrol edip eksikleri düzeltmesini istedi.
- **Sonuç:** Görev tanımı tüm kromozomu istediği için betik tüm chr21'de, N bazlarını dışlayarak çalışacak şekilde değiştirildi; bütün çıktıları (ham sayımlar, sürümler dahil) betiğin üretmesi sağlandı; Biopython bağımlılığı kaldırıldı; pseudocount gerekçesi ve Bölge 3 / tüm kromozom karşılaştırması eklendi.
- **Doğrulama:** Yeni betik Bölge 3'e uygulandığında ilk sürümün sayıları birebir elde edildi. ADA baz sayısı 446 adanın uzunluk toplamına eşit; tüm olasılık satırlarının toplamı 1. Tüm kromozom değerleri ayrı bir betikle yeniden hesaplanıp aynı bulundu.

**Not:** Yapay zekâ kod iskeleti ve kontrol için kullanıldı. Tüm sayılar çalıştırılan koddan alındı.

## 2026-12-07 – Viterbi kodu ve tüm kromozom çalıştırması (Üye D)
- **Amaç:** Üye C'nin parametreleriyle Viterbi'yi yazmak, doğrulamak, tüm chr21'de çalıştırıp BED çıktısı ve süre notu üretmek.
- **İstem:** Rumeysa, Claude'dan görev tanımına (GOREVLER.md, Üye D) uyan bir betik istedi: log-olasılıklı Viterbi, basit ve dinükleotit model, N bloklarında yeniden başlatma, ada birleştirme ve BED, elle hesaplanabilen test, süre ölçümü.
- **Sonuç:** `scripts/viterbi_uyeD.py`; basit model 3.953, gelişmiş model 4.158 ada. Kod Claude tarafından yazıldı.
- **Doğrulama:** (1) 4 bazlık "AACG" örneği elle hesaplandı, betikle aynı çıktı. (2) 12 bazlık 400 rastgele dizide tüm yollar kaba kuvvetle denendi, Viterbi her seferinde en iyi yolu buldu. (3) Ayrı yazılmış ikinci bir Viterbi 500 kb'lık bir parçada aynı adaları verdi. (4) BED'lerin sıralı, çakışmasız ve N bloklarıyla kesişmeyen olduğu kontrol edildi. (5) Rumeysa betiği kendi bilgisayarında çalıştırıp testlerin geçtiğini ve çıktıların paketteki dosyalarla aynı olduğunu kontrol etti.

## 2026-12-21 – Tüm kromozom taraması (Üye B)
- **Amaç:** Bölge 2 için yapılan kural tabanlı taramayı chr21'in tamamına genişletmek.
- **İstem:** Çalışma Google Colab'da yapıldı. Önce kromozomun bir kısmı (bölge 2) tarandı; ardından Claude'dan aynı tarama kodunu beş bölgenin her birine uygulaması ve sonuçları tek bir tüm kromozom listesinde birleştirmesi istendi.
- **Sonuç:** `scan_one_region.py`; N içermeyen 801.555 pencerenin 17.659'u eşiği geçti ve birleştirilince 4.312 ada çıktı (bölge 1–5: 733 / 420 / 477 / 808 / 1.874). UCSC adalarının 442'si bu adalarla örtüştü.
- **Doğrulama:** (1) Bölge 2'nin sonucu (160.351 pencere, 1.358 aday, 420 ada) önceki bölge 2 taramasıyla aynı çıktı. (2) Bölge 3, 4 ve 5'te eşiği geçen pencere sayıları (1.553 / 3.278 / 7.208), üyelerin kendi bölge QC'lerinde bulduğu sayılarla aynı. (3) Bölge sınırlarında birleşen ada olmadığı kontrol edildi.

## 2026-12-21 – Tüm kromozom taramasının incelenmesi (Üye A, Üye B için)
- **Amaç:** Üye B'nin tüm chr21 tarama paketini depoya girmeden önce incelemek ve kontrol etmek.
- **İstem:** Üye A, Claude'dan paketi incelemesini, sonuçları kontrol etmesini ve bulunan eksikleri gidermesini istedi.
- **Sonuç:** İncelemede paketteki 4.312 adalık sonuç doğrulandı; bölgeleri birleştiren kodun eksik olduğu, pencere ızgarasının her bölgede yeniden başladığı, maskeli taramanın yapılmadığı ve teslim dosyasının adının görev tanımından farklı olduğu görüldü. Bu eksikleri gideren `scripts/kural_tabanli_tarama_tum_uyeB.py` betiği Claude tarafından yazıldı.
- **Doğrulama:** Üye B'nin kendi tarama fonksiyonu kromozoma tek parça olarak uygulandığında yeni betikle aynı 4.336 ada çıktı. UCSC örtüşmesi (439/446 ada, Jaccard 0,206) ve tekrar oranı (%49,6) ayrı bir hesapla yeniden bulundu. BED'in sıralı, çakışmasız ve 5 sütunlu olduğu kontrol edildi.

## 2026-12-21 – Rapor ve sunum hazırlığı

**Rapor ve sunum hazırlığı:** Hazırlık sürecinde Claude'dan yardım alındı (bölüm düzeni, metin taslağı, slayt yerleşimi). Bütün sayılar ve şekiller depodaki çıktılardan alındı; her bölüm sahibi tarafından gözden geçirilip düzenlendi. Kaynakçadaki künyeler yayıncı ve PubMed/Crossref kayıtlarıyla tek tek kontrol edildi.

## 2026-12-22 – Değerlendirme, eşik duyarlılığı, TSS analizi ve bölge 5 QC (Üye E)

- **Araç:** Claude (Anthropic)
- **Amaç:** Dört yöntemin UCSC adalarıyla karşılaştırılması, eşik duyarlılık tablosu, ada uzunluk dağılımı, TSS–ada örtüşmesi ve bölge 5 QC'si.
- **Yapılan:** `scripts/degerlendirme_uyeE.py` betiği, `belgeler/uyeE/` belgeleri ve UCSC özel iz dosyası Claude ile hazırlandı. Bölge 5 QC'si defterin 11f hücresi değiştirilmeden (`UYE = "UyeE"`) çalıştırılarak üretildi.
- **Kontrol:** Bedtools yerine Python ile yapılan hesaplar, depodaki önceki sonuçlarla karşılaştırıldı: kural tabanlı ve HMM için duyarlılık, kesinlik ve Jaccard değerleri Üye B ve Üye D'nin özetleriyle aynı çıktı. Eşik taraması Üye B'nin tarama fonksiyonunu kullanıyor; varsayılan ayar onun sonucunu (4.336 / 1.723 ada) birebir verdi. Bölge 5 QC kodu, bölge 2 için çalıştırıldığında Üye B'nin yüklediği dosyalarla aynı içeriği üretti. TSS adımının kodu önce yapay bir TSS listesiyle denendi; rastgele karıştırmanın beklenen değeri, adaların kapladığı alan oranıyla tutarlı çıktı.
- **TSS verisi:** Çalışma ortamı UCSC'ye bağlanamadığı için veri, Claude tarafından bilgisayardaki tarayıcı üzerinden UCSC REST API'den okundu ve TSS listesine çevrildi. Tarayıcıda hesaplanan SHA-256 değeri, aktarılan listeyle karşılaştırılarak doğrulandı. Kaynak, tarih ve kontrol değerleri `data/ham/TSS_INDIRME_BILGISI.json` dosyasında.
- **Elle yapılan:** Özel iz UCSC Genome Browser'a elle yüklendi ve ekran görüntüsü elle alındı; görüntü yalnızca kırpıldı.

## 2026-12-22 – Bölge 3 QC ve kayan pencere (Üye C)
- **Amaç:** Ödevdeki "her üye kendi bölgesinde QC ve kayan pencere analizi yapar" maddesi.
- **İstem:** Claude'dan veri hazırlığı defterindeki 11f hücresini `UYE = "UyeC"` ile çalıştırması istendi. Hücrenin kodu değiştirilmedi.
- **Sonuç:** `results/hazirlik/bolge3_UyeC_QC.csv`, `bolge3_UyeC_kayan_pencere_200_50.tsv.gz` ve Şekil 7–8. 160.351 pencere, hepsi N içermiyor. Eşiği geçen 1.553 pencere (%0,97); bunların %19,4'ü bir UCSC adasıyla örtüşüyor ve bölgedeki 19 UCSC adasını içeren pencerelerin %82,2'si eşiği geçiyor. Bölgenin GC oranı %36,97, CpG o/e 0,210.
- **Doğrulama:** Hücrenin kendi kontrolü (rastgele pencerelerin ayrı bir hesapla karşılaştırılması) geçti. GC, o/e ve ada sayısı raporun Tablo 1'iyle aynı. Eşiği geçen pencere sayısı (1.553), Üye B'nin tüm kromozom taramasında bölge 3 için bulduğu aday pencere sayısıyla aynı.

## 2026-12-22 – Bölge 4 QC ve kayan pencere (Üye D)
- **Amaç:** Ödevdeki "her üye kendi bölgesinde QC ve kayan pencere analizi yapar" maddesi.
- **İstem:** Claude'dan veri hazırlığı defterindeki 11f hücresini `UYE = "UyeD"` ile çalıştırması istendi. Hücrenin kodu değiştirilmedi.
- **Sonuç:** `results/hazirlik/bolge4_UyeD_QC.csv`, `bolge4_UyeD_kayan_pencere_200_50.tsv.gz` ve Şekil 7–8. 160.352 pencere, 160.342'si N içermiyor (bölgede 2 N koşusu, 30 baz). Eşiği geçen 3.278 pencere (%2,04); bunların %44,0'ü bir UCSC adasıyla örtüşüyor ve bölgedeki 67 UCSC adasını içeren pencerelerin %83,4'ü eşiği geçiyor. Bölgenin GC oranı %42,97, CpG o/e 0,256.
- **Doğrulama:** Hücrenin kendi kontrolü (rastgele pencerelerin ayrı bir hesapla karşılaştırılması) geçti. GC, o/e ve ada sayısı raporun Tablo 1'iyle aynı. Eşiği geçen pencere sayısı (3.278), Üye B'nin tüm kromozom taramasında bölge 4 için bulduğu aday pencere sayısıyla aynı.

## 2026-12-22 – Bonus analizler: Baum–Welch ve fare (mm39) ortolog bölgesi (Üye A)
- **Araç:** Claude (Anthropic)
- **Amaç:** Ödevdeki iki isteğe bağlı maddeyi yapmak: HMM parametrelerini Baum–Welch ile etiketsiz diziden öğrenmek ve aynı analizi farenin kromozom 21 karşılığı olan bölgede tekrarlamak.
- **İstem:** Üye A, Claude'dan bonusları cevaplamasını istedi.
- **Baum–Welch:** `scripts/baum_welch_bonus.py` ve hız için C çekirdeği `scripts/hmm_cekirdek.c` Claude tarafından yazıldı. Basit ve dinükleotit model, UCSC'den bağımsız kaba bir başlangıçtan ve Üye C'nin parametrelerinden eğitildi; ek olarak geçişleri sabit tutan bir koşu yapıldı. Sonuç: iki başlangıç aynı çözüme vardı, ama öğrenilen "ADA" durumu CpG adası değil GC'ce zengin bölgeler (kromozomun %29–32'si, F1 0,05–0,06). Çıktılar `results/bonus/baum_welch/`.
- **Fare:** Çalışma ortamının interneti olmadığı için veri, Claude tarafından bilgisayardaki tarayıcı üzerinden UCSC REST API'sinden okundu ve analiz tarayıcıda çalışan `scripts/fare_mm39_tarayici.js` ile yapıldı. İnsan chr21 genleriyle aynı adı taşıyan fare genleri mm39 chr16, chr17 ve chr10'da üç blok verdi (173 gen, 26,4 Mb). HMM için insandan kestirilen parametreler kullanıldı. Sonuçlar `results/bonus/fare_mm39/`.
- **Doğrulama:** (1) Baum–Welch'in E adımı ve Viterbi, küçük dizilerde bütün yolları sayan kaba kuvvet hesabıyla karşılaştırıldı (en büyük fark 4×10⁻¹⁴). (2) C Viterbi, Üye C'nin parametreleriyle Üye D'nin iki BED dosyasını birebir üretti. (3) Log-olabilirlik her iterasyonda arttı. (4) Tarayıcı betiği önce bu ortamda depodaki chr21 dizisiyle, sonra tarayıcıda UCSC'den indirilen hg38 chr21 ile çalıştırıldı; iki seferde de dört yöntemin sonucu (4.336 / 1.723 / 3.953 / 4.158 ada) depodaki Python sonuçlarıyla birebir aynı çıktı. (5) Bölgeyi birden çok bloğa bölen kodun, chr21'i iki bloğa bölünce aynı sonucu verdiği kontrol edildi.
- **Sınır:** Fare analizinin ada listeleri (BED) depoya alınmadı; yalnızca özet sayılar `sonuclar.json` dosyasında. Betik tarayıcı konsolunda yeniden çalıştırılarak listeler üretilebilir.
