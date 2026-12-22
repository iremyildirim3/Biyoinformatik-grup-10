# Üye E – Değerlendirme ve biyolojik bağlam (Seren Özkan)

Bu klasör, dört yöntemin (kural tabanlı maskesiz/maskeli, HMM basit/dinükleotit) bulduğu CpG adalarının UCSC listesiyle karşılaştırılmasını, eşik duyarlılığını, ada uzunluk dağılımını, TSS–ada örtüşmesini ve bölge 5 QC'sini anlatır.

## Dosyalar

| Dosya | İçerik |
|---|---|
| `scripts/degerlendirme_uyeE.py` | Bütün analizler; `--adim` ile tek tek ya da `hepsi` |
| `results/uyeE/degerlendirme_tablosu.csv` | Baz ve ada düzeyinde duyarlılık, kesinlik, F1, Jaccard |
| `results/uyeE/sekil_degerlendirme.png` | Aynı sonuçların çubuk grafiği |
| `results/uyeE/esik_duyarlilik_tablosu.csv` | Pencere boyu ve eşikler değişince kural tabanlı sonuç |
| `results/uyeE/uzunluk_ozeti.csv`, `sekil_uzunluk_dagilimi.png` | Ada uzunluk dağılımı |
| `results/uyeE/tss_ada_ortusmesi.csv`, `sekil_tss.png` | TSS–ada örtüşmesi ve rastgele karşılaştırma |
| `data/islenmis/chr21_TSS.bed`, `data/ham/TSS_INDIRME_BILGISI.json` | TSS listesi ve indirme kaydı |
| `results/uyeE/ucsc_ozel_iz.bed` | UCSC Genome Browser'a yüklenecek özel iz |
| `results/uyeE/sekil_ucsc_genom_tarayici.png` | UCSC ekran görüntüsü (elle alınır, aşağıya bkz.) |
| `results/hazirlik/bolge5_UyeE_*` | Bölge 5 QC dosyaları (defterin 11f hücresi, `UYE = "UyeE"`) |

## Çalıştırma

Deponun kök klasöründen:

```
python scripts/degerlendirme_uyeE.py --adim hepsi
```

`esik` adımı Üye B'nin `kural_tabanli_tarama_tum_uyeB.py` dosyasındaki tarama fonksiyonunu kullanır, yani aynı kodla farklı parametreler denenir. Tüm adımlar birlikte yaklaşık 1 dakika sürer.

bedtools yerine aynı hesaplar Python ile yapıldı:
- Baz düzeyi kesişim = `bedtools intersect`. Jaccard = kesişim / birleşim, yani `bedtools jaccard`.
- Ada düzeyi: en az 1 baz örtüşen ada sayısı = `bedtools intersect -u`.
- Rastgele karşılaştırma: her ada aynı uzunlukla, N bölgelerine taşmadan kromozomda rastgele bir yere konur = `bedtools shuffle -excl chr21_N_bolgeleri.bed -chrom`. 1.000 tekrar yapılır, tohum 2026.

## Ölçütler

- **Baz duyarlılığı:** UCSC ada bazlarının yöntemin adalarında kalan payı.
- **Baz kesinliği:** Yöntemin ada bazlarının bir UCSC adasında kalan payı.
- **Ada duyarlılığı:** En az 1 bazı yakalanan UCSC adası / 446.
- **Ada kesinliği:** En az 1 baz UCSC ile örtüşen ada / yöntemin ada sayısı.
- **F1:** 2·D·K/(D+K). **Jaccard:** kesişim / birleşim.

Hepsi tüm kromozom üzerinden hesaplandı, bölge bölge değil.

## Sonuçlar (tüm chr21)

| Yöntem | Ada | Yakalanan UCSC | Baz duyarlılık | Baz kesinlik | Baz F1 | Jaccard | Ada duyarlılık | Ada kesinlik | Ada F1 |
|---|---|---|---|---|---|---|---|---|---|
| Kural, maskesiz | 4.336 | 439 | 0,956 | 0,208 | 0,342 | 0,206 | 0,984 | 0,112 | 0,201 |
| Kural, maskeli | 1.723 | 434 | 0,830 | 0,443 | 0,578 | 0,406 | 0,973 | 0,360 | 0,525 |
| HMM, basit | 3.953 | 436 | 0,945 | 0,112 | 0,199 | 0,111 | 0,978 | 0,112 | 0,202 |
| HMM, dinükleotit | 4.158 | 445 | 0,972 | 0,129 | 0,227 | 0,128 | 0,998 | 0,109 | 0,196 |
| HMM, dinükleotit + filtre (≥200 bp, o/e > 0,6) | 839 | 255 | 0,755 | 0,460 | 0,572 | 0,401 | 0,572 | 0,330 | 0,419 |

- Ada düzeyinde dört yöntem de UCSC adalarının %97–100'ünü yakalıyor. Ama yöntemlerin adalarının yalnızca %11–36'sı bir UCSC adasına dokunuyor.
- Dinükleotit HMM'nin adalarına son bir filtre koyunca (≥200 bp, o/e > 0,6) baz F1 0,227'den 0,572'ye çıkıyor ve maskeli kural tabanlı taramaya yaklaşıyor. Buna karşılık yakalanan UCSC adası 445'ten 255'e düşüyor.

### Eşik duyarlılığı (kural tabanlı, baz düzeyi)

| Ayar | Maskesiz: ada / F1 | Maskeli: ada / F1 |
|---|---|---|
| Varsayılan (200 bp, GC > %50, o/e > 0,6) | 4.336 / 0,342 | 1.723 / 0,578 |
| Pencere 100 bp | 2.764 / 0,462 | 1.275 / 0,671 |
| Pencere 300 bp | 2.736 / 0,364 | 1.044 / 0,611 |
| Pencere 500 bp | 1.096 / 0,445 | 543 / 0,611 |
| GC > %45 | 5.516 / 0,279 | 2.019 / 0,526 |
| GC > %55 | 2.900 / 0,455 | 1.397 / 0,641 |
| o/e > 0,5 | 7.033 / 0,233 | 2.824 / 0,424 |
| o/e > 0,7 | 2.495 / 0,453 | 1.044 / 0,664 |
| Takai–Jones (500 bp, GC %55, o/e 0,65) | 516 / 0,624 | 370 / 0,660 |

Eşikleri gevşetmek (GC %45, o/e 0,5) ada sayısını artırıp kesinliği düşürüyor. Sıkılaştırmak ise kesinliği artırıp bazı UCSC adalarını kaçırıyor. Ada sayısı ayara göre 370 ile 7.033 arasında değişiyor. Tam tablo: `esik_duyarlilik_tablosu.csv`.

### Ada uzunlukları

Medyan uzunluk UCSC'de 476 bp. Kural tabanlı taramalarda 300 bp, basit HMM'de 408 bp, dinükleotit HMM'de 298 bp. Kural tabanlı adalar 200 bp'den başlıyor. HMM adalarına uzunluk sınırı konmadığı için dinükleotit HMM'nin 1.234 adası 200 bp'den kısa.

## TSS analizi

**Veri:** UCSC REST API, hg38, `ncbiRefSeqCurated` izi (NCBI RefSeq'in yalnız NM_/NR_ kayıtları), chr21.
`https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeqCurated;chrom=chr21`

- UCSC'nin veri tarihi 13.08.2025, indirme 22.12.2026 10:40 UTC.
- 1.078 transkript var. TSS, + iplikte `txStart`, − iplikte `txEnd − 1` olarak alındı.
- Aynı konum ve iplikteki transkriptler tek TSS sayıldı: 577 farklı TSS, 428 gen (`data/islenmis/chr21_TSS.bed`). Bunların hiçbiri N bölgesine düşmüyor.
- Ham JSON (523.766 karakter) tarayıcıda okunup TSS listesine çevrildi, depoya konmadı. SHA-256 değeri, indirme tarihi ve türetilen dosyanın MD5'i `data/ham/TSS_INDIRME_BILGISI.json` dosyasında.
- Veriyi UCSC'den yeniden indirip aynı listeyi üretmek için: `python scripts/degerlendirme_uyeE.py --adim tss --tss-dosya indir`

**Yöntem:** Her yöntemin adaları, aynı uzunlukları korunarak ve N bölgelerine taşmadan 1.000 kez rastgele yerleştirildi (`bedtools shuffle -excl` karşılığı, tohum 2026). Gözlenen oran bu rastgele dağılımla karşılaştırıldı.

| Yöntem | Ada | Ada içindeki TSS | Rastgele beklenti | Kat | p | TSS'ye ≤1 kb ada | Medyan uzaklık (bp) |
|---|---|---|---|---|---|---|---|
| UCSC adaları | 446 | %36,6 | %0,9 | 42,9 | 0,001 | %38,1 | 5.602 |
| Kural, maskesiz | 4.336 | %48,7 | %3,9 | 12,5 | 0,001 | %8,0 | 18.231 |
| Kural, maskeli | 1.723 | %35,2 | %1,6 | 21,5 | 0,001 | %21,4 | 10.691 |
| HMM, basit | 3.953 | %59,5 | %7,1 | 8,3 | 0,001 | %9,9 | 15.391 |
| HMM, dinükleotit | 4.158 | %58,1 | %6,4 | 9,1 | 0,001 | %9,3 | 15.831 |
| HMM, dinükleotit + filtre | 839 | %41,6 | %1,4 | 29,1 | 0,001 | %22,7 | 13.517 |

**Yorum:**
- Bütün yöntemlerde TSS'ler adalarda rastgele beklentiden 8–43 kat fazla. 1.000 karıştırmanın hiçbiri gözleneni geçmedi; bu yüzden p, 1.000 tekrarla ulaşılabilecek en küçük değer olan 0,001 çıktı.
- UCSC adalarının bulunduğu yerlerin TSS ile ilişkisi en güçlü: 42,9 kat. Adalarının %38'i bir TSS'ye en fazla 1 kb uzaklıkta.
- HMM'ler TSS'lerin en büyük kısmını kapsıyor (%58–60). Bunun nedeni çok sayıda ada bulmaları. Adaların yalnızca %9–10'u bir TSS'ye yakın, zenginleşme de en düşük (8–9 kat).
- Maskeleme ve HMM'ye son filtre, zenginleşmeyi 2–3 katına çıkarıyor ve TSS'ye yakın ada oranını artırıyor. Yani fazladan bulunan adaların çoğu promotörlerle ilgisiz bölgeler.
- TSS'lerin yalnızca %37'si bir UCSC adası içinde. Listede CpG adası taşımayan pek çok kodlamayan RNA, miRNA, rRNA ve dokuya özgü gen var (ör. KRTAP kümesi). Bu genlerin promotörleri genellikle CpG'ce fakir [Saxonov vd., 2006].

## UCSC Genome Browser ekran görüntüsü

`results/uyeE/sekil_ucsc_genom_tarayici.png`: dört yöntemin adaları, UCSC Genome Browser'a (hg38) özel iz olarak yüklendi ve chr21:44.890.000–44.950.000 aralığı (60 kb, q22.3 bandı) yakınlaştırılarak görüntülendi. İzlerin altında GENCODE V50 ve RefSeq Curated genleri var (ITGB2, ITGB2-AS1, LINC01547, SLX9).

Görüntüde kural tabanlı adalar kısa ve ayrık parçalar halinde görünüyor; maskeli izde bunların bir kısmı kayboluyor. İki HMM izi ise bölgenin çok büyük bir kısmını, özellikle ITGB2 ve SLX9 genlerinin üzerini uzun bloklar halinde ada sayıyor. Bu da HMM'lerin kesinliğinin neden düşük çıktığını gözle gösteriyor.

**Yeniden üretmek için:**
1. https://genome.ucsc.edu/cgi-bin/hgCustom?db=hg38 adresinden `results/uyeE/ucsc_ozel_iz.bed` dosyasını yükle (Choose File, sonra Submit).
2. Konum kutusuna `chr21:44,890,000-44,950,000` yazıp Search'e bas.
