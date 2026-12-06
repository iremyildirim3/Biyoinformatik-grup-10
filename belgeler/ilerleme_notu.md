## Veri hazırlığı (ara kontrol)

**Yapılanlar**
- UCSC hg38 `chr21.fa.gz` indirildi (2026-12-05 18:35 UTC, MD5 `184df2bd9b812b6e6b6da16c6021369e`); ham dosya salt okunur saklanıyor.
- Dizi uzunluğu 46.709.983 bp. 52 N koşusu toplam 6.621.364 bp (%14,18) maskelendi; en uzunu 0–5.010.000 arasında 5.010.000 bp.
- Analiz edilebilir baz: 40.088.619. GC oranı %40,94; CpG sayısı 462.299; CpG gözlenen/beklenen oranı 0,275.
- Tekrar (yumuşak maskeli) baz oranı %51,7.
- Kromozom, N dışı baz sayısı eşit olacak şekilde 5 bölgeye bölündü ve üyelere dağıtıldı:

| Bölge | Üye | Koordinat (0 tabanlı) | N dışı baz | GC% | CpG o/e |
|---|---|---|---|---|---|
| bolge1_UyeA | UyeA | 0–14.578.925 | 8.017.724 | 40,67 | 0,327 |
| bolge2_UyeB | UyeB | 14.578.925–22.596.649 | 8.017.724 | 36,05 | 0,207 |
| bolge3_UyeC | UyeC | 22.596.649–30.614.373 | 8.017.724 | 36,97 | 0,210 |
| bolge4_UyeD | UyeD | 30.614.373–38.632.127 | 8.017.724 | 42,97 | 0,256 |
| bolge5_UyeE | UyeE | 38.632.127–46.709.983 | 8.017.723 | 48,02 | 0,319 |

**Filtre akışı**

| Adım | Kalan baz | Çıkarılan baz | Kalan (%) |
|---|---|---|---|
| 1. Ham FASTA (UCSC hg38 chr21) | 46.709.983 | 0 | 100,00 |
| 2. N bazları maskelendi | 40.088.619 | 6.621.364 | 85,82 |
| 3. Diğer IUPAC kodları çıkarıldı | 40.088.619 | 0 | 85,82 |
| 4. 5 bölgeye bölündü (kayıp yok) | 40.088.619 | 0 | 85,82 |

**Şekiller:** `sekil1_chr21_genel_iz.png` (100 kb pencerede N, GC%, CpG o/e), `sekil2_bolge_bilesimi.png`, `sekil3_dinukleotit_oe.png`.

**CpG adaları**
- UCSC hg38 `cpgIslandExt` tablosu indirildi (2026-12-05 20:06 UTC, MD5 `17da03fd8be6e33d2c09228df677a0f8`).
- chr21 üzerinde 446 ada var; hiçbiri N bölgesinde değil, 0 ada bölge sınırını kesiyor. Ortanca uzunluk 476 bp; adalar N dışı bazın %0,87'ini kaplıyor.
- UCSC değerleri kendi FASTA'mızdan yeniden hesaplandı: CpG sayısı adaların %76,5'inde birebir aynı, %100,0'inde bizim sayımız ≥ UCSC (UCSC tekrarları maskeleyerek sayar).

| Bölge | Üye | Ada sayısı | Ada / Mb | Ortanca uzunluk (bp) | Ortanca GC% | Ortanca o/e |
|---|---|---|---|---|---|---|
| bolge1_UyeA | UyeA | 105 | 13,10 | 391 | 66,7 | 0,780 |
| bolge2_UyeB | UyeB | 8 | 1,00 | 1.051 | 70,1 | 0,945 |
| bolge3_UyeC | UyeC | 19 | 2,37 | 636 | 65,8 | 0,850 |
| bolge4_UyeD | UyeD | 67 | 8,36 | 864 | 66,0 | 0,880 |
| bolge5_UyeE | UyeE | 247 | 30,81 | 367 | 67,1 | 0,800 |

**CpG şekilleri:** `sekil4_cpg_ada_dagilimlari.png`, `sekil5_cpg_ada_konumlari.png`, `sekil6_bolge_cpg_yogunlugu.png`.

**Kullanılan yazılım:** Python 3.13.18, NumPy 2.4.6, pandas 2.2.3, Matplotlib 3.10.0 (Google Colab).

**Sıradaki adımlar:** Her üye kendi bölgesinde QC ve kayan pencere analizi yapacak (Bölge 1 tamamlandı). B kural tabanlı tarama, C HMM parametreleri, D Viterbi, E değerlendirme ve TSS analizi; ayrıntılar `GOREVLER.md` dosyasında.
