# Veri sözlüğü

## Veri hazırlığı dosyaları

**Ham veri**

| Dosya | Kaynak | Sürüm | İlk indirme (UTC) | MD5 |
|---|---|---|---|---|
| `data/ham/chr21.fa.gz` | https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr21.fa.gz | UCSC hg38 (GRCh38) | 2026-12-05 18:35 | `184df2bd9b812b6e6b6da16c6021369e` |

Colab ortamı sıfırlandığında dosya yeniden indirilir; her seferinde MD5 ilk indirmeyle karşılaştırılır (son yeniden indirme: 2026-12-21 16:39, MD5 aynı).

Ham dosya değiştirilmez (salt okunur). Küçük harfler UCSC yumuşak maskesidir (RepeatMasker/TRF tekrarları).

**Türetilmiş dosyalar** (tümü 0 tabanlı, yarı açık koordinat; BED dosyalarında başlık satırı yok)

| Dosya | Satır | Açıklama |
|---|---|---|
| `data/islenmis/chr21_N_bolgeleri.bed` | 52 | N koşuları (sentromer, boşluklar). Sonraki analizlerde dışarıda bırakılır. |
| `data/islenmis/chr21_bolgeler_5.bed` | 5 | Üyelere dağıtılan 5 bölge (N dışı baz sayısına göre eşit). |
| `data/islenmis/chr21_N_disi_bolgeler.bed` | 50 | N koşularının tümleyeni: N içermeyen aralıklar (karıştırma testinde ve bağımsız kontrolde kullanılır). |
| `data/islenmis/chr21_bolge{1-5}_Uye{A-E}.fa.gz` | – | Bölge dizileri; başlıkta genom koordinatı. Pencere konumuna bölge `start` değeri eklenerek genom koordinatına geçilir. |
| `results/hazirlik/chr21_bilesim_ozeti.csv` | – | Tüm kromozom baz sayıları, GC%, CpG o/e. |
| `results/hazirlik/chr21_bolge_ozeti.csv` | 5 | Bölge bazında aynı özet. |
| `results/hazirlik/chr21_dinukleotit.csv` | 16 | Dinükleotit sayıları ve gözlenen/beklenen oranları. |
| `results/hazirlik/filtre_akis_tablosu.csv` | 4 | Ham diziden analiz edilebilir baza kadar adımlar. |
| `results/hazirlik/sekil1_chr21_genel_iz.png` | – | 100 kb pencerelerde N oranı, GC% ve CpG o/e; yeşil çizgiler bölge sınırları. |
| `results/hazirlik/sekil2_bolge_bilesimi.png` | – | Bölgelere göre N dışı baz, GC% ve CpG o/e. |
| `results/hazirlik/sekil3_dinukleotit_oe.png` | – | 16 dinükleotidin gözlenen/beklenen oranı. |

**BED sütunları:** `chrom` (kromozom adı, `chr21`) · `start` (0 tabanlı başlangıç, dahil) · `end` (bitiş, hariç) · `name` (bölge adı) · `score` (kullanılmıyor, 0).

**Bileşim sütunları:** `uzunluk` (bp) · `A,C,G,T,N` (sayı) · `diger_IUPAC` · `ACGT` (N dışı baz) · `N_yuzde` · `GC_yuzde` = 100·(C+G)/ACGT · `CpG_sayisi` (CG dinükleotidi) · `CpG_oe` = CpG·ACGT/(C·G) (Gardiner-Garden & Frommer 1987).

**Not:** Bölge sınırına denk gelen bir ada iki üyede yarım görünebilir. Birleştirilmiş ada listesi tüm kromozom koordinatlarında üretilmelidir.

## CpG adası dosyaları

**Ham veri**

| Dosya | Kaynak | Sürüm | İlk indirme (UTC) | MD5 |
|---|---|---|---|---|
| `data/ham/cpgIslandExt.txt.gz` | https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cpgIslandExt.txt.gz | UCSC hg38 `cpgIslandExt` tablosu | 2026-12-05 20:06 | `17da03fd8be6e33d2c09228df677a0f8` |

Tüm kromozomları içerir; başlık satırı yoktur. Sütunlar: `bin, chrom, chromStart, chromEnd, name, length, cpgNum, gcNum, perCpg, perGc, obsExp`.
Koordinatlar 0 tabanlı, yarı açıktır. UCSC bu adaları tekrarları maskelenmiş diziden hesaplar.

**Türetilmiş dosyalar**

| Dosya | Satır | Açıklama |
|---|---|---|
| `data/islenmis/chr21_cpgIslands.bed` | 446 | chr21 CpG adaları (`chrom, start, end, name`); `name` = `CpG:<CpG sayısı>_<bölge>`. |
| `data/islenmis/chr21_cpgIslands_bolge{1-5}_Uye{A-E}.bed` | – | Her üyenin bölgesindeki adalar (ada orta noktasına göre atandı). |
| `results/hazirlik/chr21_cpg_adalari.csv` | 446 | UCSC sütunları + `kendi_cpgNum`, `kendi_gcNum`, `kendi_obsExp` (bizim FASTA'dan), `bolge`, `uye`, `sinir_kesiyor`. |
| `results/hazirlik/chr21_bolge_cpg_ozeti.csv` | 5 | Bölge başına ada sayısı, ada/Mb, ortanca uzunluk, GC% ve o/e. |
| `results/hazirlik/sekil4_cpg_ada_dagilimlari.png` | – | Ada uzunluğu (log), GC% ve o/e histogramları. |
| `results/hazirlik/sekil5_cpg_ada_konumlari.png` | – | Adaların kromozom üzerindeki konumu ve 100 kb GC%. |
| `results/hazirlik/sekil6_bolge_cpg_yogunlugu.png` | – | Bölge başına ada yoğunluğu. |
| `results/hazirlik/bolge1_UyeA_QC.csv` | 10 | Üye A bölgesinin QC özeti (11f). |
| `results/hazirlik/bolge1_UyeA_kayan_pencere_200_50.tsv.gz` | 291,575 | 200 bp / 50 bp kayan pencere: `chrom, start, end, GC_yuzde, CpG_oe, CpG_sayisi, N, esik_gecti`; genom koordinatı, N içeren pencerelerde değerler boş. |
| `results/hazirlik/sekil7_bolge1_UyeA_kayan_pencere.png` | – | Bölge boyunca GC% ve CpG o/e izi; N blokları ve UCSC adaları. |
| `results/hazirlik/sekil8_bolge1_UyeA_bilinen_adalar.png` | – | Üç bilinen UCSC adasının ±3 kb çevresi. |
| `results/hazirlik/bolge2_UyeB_QC.csv` | 10 | Üye B bölgesinin QC özeti (11f). |
| `results/hazirlik/bolge2_UyeB_kayan_pencere_200_50.tsv.gz` | 160,351 | Üye B bölgesinde 200 bp / 50 bp kayan pencere; sütunlar Bölge 1 tablosuyla aynı. Bölgede N yok. |
| `results/hazirlik/sekil7_bolge2_UyeB_kayan_pencere.png` | – | Üye B bölgesi boyunca GC% ve CpG o/e izi; UCSC adaları. |
| `results/hazirlik/sekil8_bolge2_UyeB_bilinen_adalar.png` | – | Üye B bölgesindeki bilinen UCSC adalarının ±3 kb çevresi. |
| `results/hazirlik/bolge3_UyeC_QC.csv` | 10 | Üye C bölgesinin QC özeti (11f). |
| `results/hazirlik/bolge3_UyeC_kayan_pencere_200_50.tsv.gz` | 160,351 | Üye C bölgesinde 200 bp / 50 bp kayan pencere; sütunlar Bölge 1 tablosuyla aynı. |
| `results/hazirlik/sekil7_bolge3_UyeC_kayan_pencere.png` | – | Üye C bölgesi boyunca GC% ve CpG o/e izi; UCSC adaları. |
| `results/hazirlik/sekil8_bolge3_UyeC_bilinen_adalar.png` | – | Üye C bölgesindeki bilinen UCSC adalarının ±3 kb çevresi. |
| `results/hazirlik/bolge4_UyeD_QC.csv` | 10 | Üye D bölgesinin QC özeti (11f). |
| `results/hazirlik/bolge4_UyeD_kayan_pencere_200_50.tsv.gz` | 160,352 | Üye D bölgesinde 200 bp / 50 bp kayan pencere; sütunlar Bölge 1 tablosuyla aynı. |
| `results/hazirlik/sekil7_bolge4_UyeD_kayan_pencere.png` | – | Üye D bölgesi boyunca GC% ve CpG o/e izi; UCSC adaları. |
| `results/hazirlik/sekil8_bolge4_UyeD_bilinen_adalar.png` | – | Üye D bölgesindeki bilinen UCSC adalarının ±3 kb çevresi. |
| `results/hazirlik/bolge5_UyeE_QC.csv` | 10 | Üye E bölgesinin QC özeti (11f). |
| `results/hazirlik/bolge5_UyeE_kayan_pencere_200_50.tsv.gz` | 161,554 | Üye E bölgesinde 200 bp / 50 bp kayan pencere; sütunlar Bölge 1 tablosuyla aynı. |
| `results/hazirlik/sekil7_bolge5_UyeE_kayan_pencere.png` | – | Üye E bölgesi boyunca GC% ve CpG o/e izi; UCSC adaları. |
| `results/hazirlik/sekil8_bolge5_UyeE_bilinen_adalar.png` | – | Üye E bölgesindeki bilinen UCSC adalarının ±3 kb çevresi. |

**Çapraz kontrol:** Adaların %76,5'inde CpG sayısı UCSC ile birebir aynıdır; adaların %100,0'inde bizim sayımız UCSC'ninkine eşit ya da ondan büyüktür. Fark, UCSC'nin tekrar bölgelerini maskeleyerek saymasından kaynaklanır.

## Üyelerin dosyaları

Her üyenin ürettiği dosyalar kendi veri sözlüğünde anlatılır:

| Üye | Veri sözlüğü | Ana sonuç |
|---|---|---|
| B – Eylem Alkın | [belgeler/uyeB/VERI_SOZLUGU_uyeB.md](belgeler/uyeB/VERI_SOZLUGU_uyeB.md) | `results/kural_tabanli_adalar.bed` |
| C – Nida Koşmat | [belgeler/uyeC/VERI_SOZLUGU_uyeC.md](belgeler/uyeC/VERI_SOZLUGU_uyeC.md) | `results/uyeC/hmm_parametreleri.json` |
| D – Rumeysa Şimşek | [belgeler/uyeD/VERI_SOZLUGU_uyeD.md](belgeler/uyeD/VERI_SOZLUGU_uyeD.md) | `results/hmm_adalari_basit.bed`, `results/hmm_adalari_gelismis.bed` |
| E – Seren Özkan | [belgeler/uyeE/VERI_SOZLUGU_UyeE.md](belgeler/uyeE/VERI_SOZLUGU_UyeE.md) | `results/uyeE/degerlendirme_tablosu.csv` |

Üye E'nin şekilleri: `results/uyeE/sekil_degerlendirme.png` (yöntemlerin UCSC ile karşılaştırması), `results/uyeE/sekil_tss.png` (TSS–ada örtüşmesi ve TSS'ye uzaklık), `results/uyeE/sekil_ucsc_genom_tarayici.png` (UCSC Genome Browser görüntüsü), `results/uyeE/sekil_uzunluk_dagilimi.png` (ada uzunluğu dağılımları).

## Bonus analizler

| Dosya | Açıklama |
|---|---|
| `results/bonus/baum_welch/parametreler.json` | UCSC'den sayılan parametreler ve beş Baum–Welch koşusunun öğrendiği parametreler (`scripts/baum_welch_bonus.py`). |
| `results/bonus/baum_welch/iterasyonlar_<model>_<başlangıç>.csv` | Her iterasyonda log-olabilirlik ve seçili parametreler. |
| `results/bonus/baum_welch/bw_<model>_<başlangıç>.bed.gz` | Öğrenilen parametrelerle Viterbi'nin bulduğu adalar (BED, gzip). |
| `results/bonus/baum_welch/karsilastirma.csv` | Koşuların UCSC ile karşılaştırması ve TSS zenginleşmesi. |
| `results/bonus/baum_welch/sekil_log_olabilirlik.png` | İterasyonlar boyunca log-olabilirlik. |
| `results/bonus/baum_welch/ozet.json` | Çalıştırma tarihi, doğrulama sonuçları ve yazılım sürümleri. |
| `results/bonus/fare_mm39/sonuclar.json` | Fare ortolog bölgesi ve hg38 chr21 için bütün sonuçlar (`scripts/fare_mm39_tarayici.js`). |
| `results/bonus/fare_mm39/karsilastirma.csv` | İnsan ve fare sonuçlarının özet tablosu (raporda Tablo 4). |

`<model>`: `basit` ya da `dinukleotit`; `<başlangıç>`: `etiketsiz`, `ucsc` ya da `gecis_sabit`.

Beş koşu: `basit_etiketsiz`, `basit_ucsc`, `dinukleotit_etiketsiz`, `dinukleotit_ucsc`, `dinukleotit_gecis_sabit`. Dosyalar: `iterasyonlar_basit_etiketsiz.csv`, `iterasyonlar_basit_ucsc.csv`, `iterasyonlar_dinukleotit_etiketsiz.csv`, `iterasyonlar_dinukleotit_ucsc.csv`, `iterasyonlar_dinukleotit_gecis_sabit.csv`; `bw_basit_etiketsiz.bed.gz`, `bw_basit_ucsc.bed.gz`, `bw_dinukleotit_etiketsiz.bed.gz`, `bw_dinukleotit_ucsc.bed.gz`, `bw_dinukleotit_gecis_sabit.bed.gz`.
