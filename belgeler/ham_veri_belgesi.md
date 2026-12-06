# Grup 10 – Ham Veri Belgesi

**CpG Adaları Avı: İnsan 21. Kromozomunda Kural Tabanlı Tarama ve Gizli Markov Modeli** · MBG403 · 06.12.2026  
Hazırlayan: İrem Yıldırım (Üye A, veri hazırlığı) · Depo: https://github.com/iremyildirim3/Biyoinformatik-grup-10

Projenin ham verisi UCSC Genome Browser'dan indirilen iki dosyadan oluşur: kromozom 21 dizisi ve CpG adası referans tablosu. İki dosya da indirildiği haliyle depoda `data/ham/` klasöründe saklanır ve hiçbir adımda değiştirilmez; bütün işlemler kodla, türetilmiş kopyalar üzerinde yapılır.

## Özet

| Dosya | İçerik | Sürüm | İlk indirme (UTC) | Boyut (bayt) | MD5 |
|---|---|---|---|---|---|
| `chr21.fa.gz` | İnsan kromozom 21 dizisi (FASTA) | hg38 / GRCh38 | 2026-12-05 18:35 | 12.709.705 | `184df2bd9b812b6e6b6da16c6021369e` |
| `cpgIslandExt.txt.gz` | UCSC CpG adası tablosu (tüm kromozomlar) | hg38, `cpgIslandExt` | 2026-12-05 20:06 | 717.984 | `17da03fd8be6e33d2c09228df677a0f8` |

Kaynak adresler:

- `chr21.fa.gz`: https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr21.fa.gz
- `cpgIslandExt.txt.gz`: https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cpgIslandExt.txt.gz

## 1. Kromozom dizisi: `chr21.fa.gz`

**Biçim:** gzip ile sıkıştırılmış FASTA; tek kayıt. Başlık satırı `>chr21`, ardından dizi satırları gelir.

| Özellik | Değer |
|---|---|
| Dizi uzunluğu | 46.709.983 bp |
| Kullanılan harfler | A, C, G, T ve N; başka IUPAC kodu yok |
| N (bilinmeyen baz) | 6.621.364 bp, 52 blok (%14,18) |
| En uzun N bloğu | 0–5.010.000 (kısa kolun referansta temsil edilmeyen kısmı) |
| Analiz edilebilir baz (A, C, G, T) | 40.088.619 |
| Küçük harfli baz oranı | %51,7 (N dışı bazlar içinde) |

**Küçük harfler:** UCSC, RepeatMasker ve Tandem Repeats Finder ile bulunan tekrar dizilerini küçük harfle yazar (yumuşak maske). Bu bazlar bilinir, yalnızca tekrar olarak işaretlenmiştir. Analizde harfler büyük harfe çevrilerek sayılır; tekrar bilgisi gerektiğinde ham dosyadaki küçük harfler kullanılır.

**Koordinatlar:** GRCh38 referans koordinatlarıdır; dizideki ilk baz 0. konumdur (0 tabanlı, yarı açık).

**Not:** 10,9–13,0 Mb arasındaki sentromer, GRCh38'de gerçek dizi yerine alfa uydu tekrarlarından üretilmiş bir modelle temsil edilir.

## 2. CpG adası tablosu: `cpgIslandExt.txt.gz`

**Biçim:** gzip ile sıkıştırılmış, sekmeyle ayrılmış metin; başlık satırı yok. Her satır bir CpG adasıdır.

**İçerik:** Tüm genomda 32.038 ada; bunların 446'sı `chr21` üzerindedir. `chr21_..._alt` ve `chr21_..._fix` gibi alternatif ve düzeltme parçalarındaki satırlar analize alınmaz.

**Nasıl üretilmiş:** UCSC adaları, tekrarları maskelenmiş diziden `cpg_lh` programıyla bulur; GC ≥ %50, uzunluk > 200 bp ve CpG gözlenen/beklenen > 0,6 ölçütlerini sağlayanlar listeye alınır.

| # | Sütun | Açıklama |
|---|---|---|
| 1 | `bin` | UCSC'nin hızlı arama için kullandığı iç indeks; analizde kullanılmaz |
| 2 | `chrom` | Kromozom adı (ör. `chr21`) |
| 3 | `chromStart` | Başlangıç, 0 tabanlı |
| 4 | `chromEnd` | Bitiş, aralığa dahil değil (yarı açık) |
| 5 | `name` | Ada adı, `CpG: <CpG sayısı>` biçiminde |
| 6 | `length` | Uzunluk (bp) = `chromEnd − chromStart` |
| 7 | `cpgNum` | Adadaki CpG sayısı |
| 8 | `gcNum` | Adadaki C ve G sayısı |
| 9 | `perCpg` | CpG'lerdeki baz yüzdesi |
| 10 | `perGc` | GC yüzdesi |
| 11 | `obsExp` | CpG gözlenen/beklenen oranı |

Örnek satır: `585  chr1  28735  29737  CpG: 111  1002  111  731  22.2  73  0.85`

## 3. İndirme, saklama ve bütünlük

- Dosyalar Google Colab defterinde (`notebooks/UyeA_Veri_Hazirligi_1.ipynb`, bölüm 2 ve 11a) Python ile indirilir ve `data/ham/` klasörüne yazılır.
- Her dosyanın kaynağı, ilk indirme tarihi, boyutu ve MD5 değeri `data/ham/INDIRME_BILGISI.json` ve `data/ham/CPG_INDIRME_BILGISI.json` dosyalarında kayıtlıdır.
- Colab ortamı her oturumda sıfırlandığı için dosyalar gerektiğinde yeniden indirilir. Defter her yeniden indirmede MD5'i ilk indirmeyle karşılaştırır; fark çıkarsa çalışmayı durdurur. Son yeniden indirme 2026-12-06 09:03 UTC'de yapılmış, iki dosyanın MD5 değeri de ilk indirmeyle aynı çıkmıştır.
- Saat bilgileri UTC'dir; Türkiye saati için 3 saat eklenir.

## 4. Doğrulama

- `chr21.fa.gz`: Dizi uzunluğu, başlık satırı ve harf bileşimi okunduktan sonra kontrol edildi; N dışında IUPAC kodu bulunmadı.
- `cpgIslandExt.txt.gz`: Tablonun 32.038 satırının hepsinde uzunluk `chromEnd − chromStart`'a eşit. chr21'deki adaların koordinatlarının kromozom içinde kaldığı ve adaların çakışmadığı da denetlendi. chr21'deki 446 adanın tamamı UCSC REST API'sinden alınan canlı kayıtlarla birebir karşılaştırıldı.
- İki dosya birlikte: Her adanın CpG ve GC sayısı kromozom dizisinden yeniden hesaplandı. Sayıların %76,5'i aynı çıktı; kalanların hepsinde bizim saydığımız değer daha büyüktü. Bu fark UCSC'nin tekrarları maskeleyerek saymasından kaynaklanır ve iki dosyanın aynı koordinat sisteminde olduğunu doğrular.
- Bütün çıktılar defterin kodundan bağımsız bir betikle (`scripts/bagimsiz_kontrol.py`) yeniden hesaplanmış, 44 kontrolün 44'ü geçmiştir.

## 5. Bu dosyalardan türetilenler

| Ham dosya | Türetilen dosyalar |
|---|---|
| `chr21.fa.gz` | N blokları BED'i, 5 bölge FASTA'sı ve bölge BED'i, bileşim ve dinükleotit tabloları, filtre akış tablosu, Bölge 1 kayan pencere tablosu, Şekil 1–3 ve 7–8 |
| `cpgIslandExt.txt.gz` | chr21 CpG adaları BED'i, üye başına 5 BED, ada ve bölge özet tabloları, Şekil 4–6 |

Ayrıntılı dosya listesi ve sütun açıklamaları depodaki `VERI_SOZLUGU.md` dosyasındadır.

## 6. Henüz indirilmemiş veri

TSS analizi için gereken chr21 gen/transkript koordinatları (UCSC Table Browser veya GENCODE) henüz indirilmedi; ödevdeki rol dağılımına göre Üye E tarafından indirilip bu belgeye eklenecek.
