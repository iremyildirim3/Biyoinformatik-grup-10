# YZ günlüğü

Ödev kuralı gereği yapay zekâ ile yapılan her oturum burada kısaca not edilir: amaç, istem, sonuç ve doğrulama yöntemi. Her üye kendi oturumlarını bu dosyanın sonuna ekler.

## 2026-12-05 – Veri hazırlığı defteri (Üye A)
- **Amaç:** chr21 için N maskeleme, bileşim özeti ve 5 bölgeye bölme kodunu yazmak.
- **İstem:** Claude'dan ödev sayfasındaki veri hazırlama görevini yapan, Colab'da çalışan, Türkçe açıklamalı bir defter istendi.
- **Sonuç:** `notebooks/UyeA_Veri_Hazirligi_1.ipynb`. Tüm sayılar ve şekiller bu defterin Colab'da çalıştırılmasıyla üretildi; YZ hiçbir sayı vermedi.
- **Doğrulama:** (1) 16 bazlık elle sayılmış test dizisinde fonksiyonlar `assert` ile doğrulandı. (2) Bölgelerin uzunluk ve ACGT toplamlarının tüm kromozoma eşit olduğu kontrol edildi. (3) N blokları, bağımsız kontrol betiğiyle (`scripts/bagimsiz_kontrol.py`) düzenli ifadeyle yeniden bulundu ve BED dosyasıyla birebir aynı çıktı. (4) N bölgelerinin UCSC Genome Browser'daki "Gap" iziyle göz kontrolü: ______

## 2026-12-05 – CpG adası bölümü (Üye A)
- **Amaç:** UCSC `cpgIslandExt` tablosunu indirip chr21 adalarını BED'e çevirmek, üyelere dağıtmak ve özelliklerini çizmek.
- **İstem:** Önce Colab'daki Gemini'den istendi; Gemini dosyayı bulamayınca uydurma 5 satırlık örnek tablo üretti. Bu kod tamamen silindi. Bölümün kodu Claude ile yeniden yazıldı.
- **Sonuç:** 11. bölüm (11a–11g). Tüm sayılar ve şekiller defterin Colab'da çalıştırılmasıyla üretildi.
- **Doğrulama:** (1) `length = chromEnd − chromStart`, koordinatların kromozom içinde olması ve adaların çakışmaması `assert` ile kontrol edildi. (2) Her adanın CpG ve GC sayısı kendi FASTA'mızdan yeniden hesaplandı; bizim sayımız adaların %100,0'inde UCSC'ninkine eşit ya da büyük. (3) Adalar UCSC ile karşılaştırıldı: UCSC API'sinden (api.genome.ucsc.edu, hg38 cpgIslandExt, chr21) alınan 446 adanın hepsi BED ve CSV dosyalarımızla koordinat, uzunluk, CpG/GC sayısı ve o/e değerlerinde birebir aynı çıktı. Üç ada Genome Browser'da ayrıca görsel olarak kontrol edildi: chr21:5.020.208–5.023.177 (bölge 1, CpG: 261, o/e 0,78), chr21:8.431.969–8.441.142 (en uzun ada, 9.174 bp, CpG: 1046) ve chr21:44.371.264–44.371.487 (bölge 5, CpG: 20). Tarayıcı 1 tabanlı gösterdiği için başlangıçlar BED'dekinden 1 fazladır.

## 2026-12-06 – Bölge 1 QC, kayan pencere ve indirme kaydı
- **Amaç:** Ödevdeki "her üye kendi bölgesinde QC ve kayan pencere yapar" maddesi; Colab yeniden indirmelerinde ilk indirme tarihinin korunması.
- **İstem:** Claude'a bölge QC'si ve 200 bp / 50 bp kayan pencere hücresi (11f) yazdırıldı; indirme hücreleri ilk indirmenin tarihini ve MD5'ini sabit tutacak şekilde değiştirildi.
- **Sonuç:** 291,575 pencere; QC tablosu, pencere tablosu ve Şekil 7–8. İndirme kayıtlarında ilk tarih korunuyor, yeniden indirme tarihi ayrıca yazılıyor.
- **Doğrulama:** (1) Rastgele pencereler bileşim fonksiyonuyla yeniden hesaplanıp `assert` ile karşılaştırıldı. (2) Yeniden indirilen dosyaların MD5'i ilk indirmeyle karşılaştırıldı; ikisi de aynı. (3) Sentromer bölgesindeki düz desen literatürle (GRCh38 sentromer modelleri) karşılaştırıldı.

## 2026-12-06 – Bağımsız kontrol (Üye A)
- **Amaç:** Veri hazırlığının tüm çıktılarını defterin kodundan bağımsız olarak doğrulamak.
- **İstem:** Claude'a, ham dosyalardan her şeyi farklı yöntemlerle (düz metin sayımı, düzenli ifadeler, döngüyle pencere hesabı) yeniden hesaplayıp zip'teki çıktılarla karşılaştıran bir betik yazdırıldı.
- **Sonuç:** `scripts/bagimsiz_kontrol.py`; 45 kontrolün 44'ü ilk çalıştırmada geçti. Geçmeyen kontrol, veri sözlüğünde Şekil 1–3'ün eksik olmasıydı; sözlük düzeltildi.
- **Doğrulama:** Betik ham dosyaların MD5'ini, N bloklarını, bileşimi, 16 dinükleotidi, 5 bölge FASTA'sını, 446 adayı, Bölge 1 QC'sini ve rastgele 2.000 pencereyi yeniden hesaplar.

## 2026-12-05/06 – Rapor taslağı ve belgeler (Üye A)
- **Amaç:** Rapor taslağı (özet, giriş, yöntem, bulgular, tartışma), ara kontrol ilerleme notu, ham veri belgesi ve sunum için defter açıklaması.
- **İstem:** Claude'dan ödev sayfasına uygun bilimsel bir taslak istendi.
- **Sonuç:** Claude Docs belgeleri. Rapordaki sayılar defterin çıktılarından alındı.
- **Doğrulama:** Kaynakçadaki künyelerin çoğu PubMed/PMC ya da yayıncı sayfalarından kontrol edildi; † işaretli olanlar teslimden önce grup tarafından açılıp kontrol edilmeli. Ödev kuralı gereği YZ'nin ürettiği kaynakça doğrudan kullanılmaz: her künye orijinal kaynağından doğrulanmalıdır.
