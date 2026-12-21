## 2026-12-21 – Veri hazırlığı defteri
- **Amaç:** chr21 için N maskeleme, bileşim özeti ve 5 bölgeye bölme kodunu yazmak.
- **İstem:** Claude'dan ödev sayfasındaki veri hazırlama görevini yapan, Colab'da çalışan, Türkçe açıklamalı bir defter istendi.
- **Sonuça:** `Veri_Hazirligi.ipynb`. Tüm sayılar ve şekiller bu defterin Colab'da çalıştırılmasıyla üretildi; YZ hiçbir sayı vermedi.
- **Doğrulama:** (1) 16 bazlık elle sayılmış test dizisinde fonksiyonlar `assert` ile doğrulandı. (2) Bölgelerin uzunluk ve ACGT toplamlarının tüm kromozoma eşit olduğu kontrol edildi. (3) N bölgeleri UCSC Genome Browser'daki "Gap" iziyle göz kontrolü yapılmalı. (4) Bölge sınırları, ilk/son N koşusu ve en uzun N bölgesi elle kontrol edildi: ______

## 2026-12-21 – CpG adası bölümü
- **Amaç:** UCSC `cpgIslandExt` tablosunu indirip chr21 adalarını BED'e çevirmek, üyelere dağıtmak ve özelliklerini çizmek.
- **İstem:** Önce Colab'daki Gemini'den istendi; Gemini dosyayı bulamayınca uydurma 5 satırlık örnek tablo üretti. Bu kod tamamen silindi. Bölümün kodu Claude ile yeniden yazıldı.
- **Sonuç:** 11. bölüm (11a–11g). Tüm sayılar ve şekiller defterin Colab'da çalıştırılmasıyla üretildi.
- **Doğrulama:** (1) `length = chromEnd − chromStart`, koordinatların kromozom içinde olması ve adaların çakışmaması `assert` ile kontrol edildi. (2) Her adanın CpG ve GC sayısı kendi FASTA'mızdan yeniden hesaplandı; bizim sayımız adaların %100,0'inde UCSC'ninkine eşit ya da büyük. (3) Adalar UCSC ile karşılaştırıldı: UCSC API'sinden (api.genome.ucsc.edu, hg38 cpgIslandExt, chr21) alınan 446 adanın hepsi BED ve CSV dosyalarımızla koordinat, uzunluk, CpG/GC sayısı ve o/e değerlerinde birebir aynı çıktı. Üç ada Genome Browser'da ayrıca görsel olarak kontrol edildi: chr21:5.020.208–5.023.177 (bölge 1, CpG: 261, o/e 0,78), chr21:8.431.969–8.441.142 (en uzun ada, 9.174 bp, CpG: 1046) ve chr21:44.371.264–44.371.487 (bölge 5, CpG: 20). Tarayıcı 1 tabanlı gösterdiği için başlangıçlar BED'dekinden 1 fazladır.

## 2026-12-06 – Bölge 1 QC, kayan pencere ve indirme kaydı
- **Amaç:** Ödevdeki "her üye kendi bölgesinde QC ve kayan pencere yapar" maddesi; Colab yeniden indirmelerinde ilk indirme tarihinin korunması.
- **İstem:** Claude'a bölge QC'si ve 200 bp / 50 bp kayan pencere hücresi (11f) yazdırıldı; indirme hücreleri ilk indirmenin tarihini ve MD5'ini sabit tutacak şekilde değiştirildi.
- **Sonuç:** 160,351 pencere; QC tablosu, pencere tablosu ve Şekil 7–8. İndirme kayıtlarında ilk tarih korunuyor, yeniden indirme tarihi ayrıca yazılıyor.
- **Doğrulama:** (1) Rastgele pencereler bileşim fonksiyonuyla yeniden hesaplanıp `assert` ile karşılaştırıldı. (2) Yeniden indirilen dosyaların MD5'i ilk indirmeyle karşılaştırıldı; ikisi de aynı. (3) Sentromer bölgesindeki düz desen literatürle (GRCh38 sentromer modelleri) karşılaştırıldı.
