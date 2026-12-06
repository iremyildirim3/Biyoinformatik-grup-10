# Ara kontrol ilerleme notu – Grup 10

**CpG Adaları Avı: İnsan 21. Kromozomunda Kural Tabanlı Tarama ve Gizli Markov Modeli** · MBG403 · 06.12.2026  
Depo: https://github.com/iremyildirim3/Biyoinformatik-grup-10

## Veri hazırlığı (Üye A – İrem Yıldırım)

**Yapılanlar**

- UCSC hg38 `chr21.fa.gz` indirildi (2026-12-05 18:35 UTC, MD5 `184df2bd9b812b6e6b6da16c6021369e`); ham dosya salt okunur saklanıyor.
- Dizi uzunluğu 46.709.983 bp. 52 N koşusu toplam 6.621.364 bp (%14,18) maskelendi; en uzunu 0–5.010.000 arasında 5.010.000 bp.
- Analiz edilebilir baz: 40.088.619. GC oranı %40,94; CpG sayısı 462.299; CpG gözlenen/beklenen oranı 0,275; tekrar (yumuşak maskeli) baz oranı %51,7.
- Kromozom, N dışı baz sayısı eşit olacak şekilde 5 bölgeye bölündü ve üyelere dağıtıldı:

| Bölge | Koordinat (0 tabanlı) | N dışı baz | GC% | CpG o/e |
|---|---|---|---|---|
| bolge1_UyeA | 0–14.578.925 | 8.017.724 | 40,67 | 0,327 |
| bolge2_UyeB | 14.578.925–22.596.649 | 8.017.724 | 36,05 | 0,207 |
| bolge3_UyeC | 22.596.649–30.614.373 | 8.017.724 | 36,97 | 0,210 |
| bolge4_UyeD | 30.614.373–38.632.127 | 8.017.724 | 42,97 | 0,256 |
| bolge5_UyeE | 38.632.127–46.709.983 | 8.017.723 | 48,02 | 0,319 |

**Filtre akışı:** 46.709.983 bp ham dizi → N maskesi sonrası 40.088.619 bp (%85,82); başka IUPAC kodu yok, bölgelere bölmede kayıp yok (`belgeler/filtre_akis_tablosu.md`).

**CpG adaları**

- UCSC hg38 `cpgIslandExt` tablosu indirildi (2026-12-05 20:06 UTC, MD5 `17da03fd8be6e33d2c09228df677a0f8`).
- chr21 üzerinde 446 ada var; hiçbiri N bölgesinde değil, 0 ada bölge sınırını kesiyor. Ortanca uzunluk 476 bp; adalar N dışı bazın %0,87'ini kaplıyor.
- UCSC değerleri kendi FASTA'mızdan yeniden hesaplandı: CpG sayısı adaların %76,5'inde birebir aynı, tamamında bizim sayımız UCSC'ninkine eşit ya da büyük (UCSC tekrarları maskeleyerek sayar).

| Bölge | Ada sayısı | Ada / Mb | Ortanca uzunluk (bp) | Ortanca GC% | Ortanca o/e |
|---|---|---|---|---|---|
| bolge1_UyeA | 105 | 13,10 | 391 | 66,7 | 0,780 |
| bolge2_UyeB | 8 | 1,00 | 1.051 | 70,1 | 0,945 |
| bolge3_UyeC | 19 | 2,37 | 636 | 65,8 | 0,850 |
| bolge4_UyeD | 67 | 8,36 | 864 | 66,0 | 0,880 |
| bolge5_UyeE | 247 | 30,81 | 367 | 67,1 | 0,800 |

**Şekiller:** `results/hazirlik/` klasöründe Şekil 1–8 (genel iz, bölge bileşimi, dinükleotit o/e, ada dağılımları ve konumları, Bölge 1 QC ve kayan pencere).

## Diğer üyelerin durumu

- **B – Eylem Alkın (kural tabanlı tarama):** Bölge 2'de 200 bp / 50 bp kayan pencereyle 420 ada bulundu; bölgedeki 8 UCSC adasının 8'i yakalandı, Jaccard 0,059. Fazla adaların bazlarının %83'ü tekrar bölgesinde. Sıradaki adım tüm kromozom ve maskeli dizi (`results/uyeB/`).
- **C – Nida Koşmat (HMM parametreleri):** Geçiş ve yayılım olasılıkları tüm kromozomda 446 UCSC adasından sayımla kestirildi (pseudocount 1). P(G|C) adada 0,294, ada dışında 0,053 (`results/uyeC/hmm_parametreleri.json`).
- **D – Rumeysa Şimşek (Viterbi):** C'nin parametreleriyle çalışacak Viterbi kodu hazırlanıyor.
- **E – Seren Özkan (değerlendirme):** TSS verisi ve değerlendirme adımları hazırlanıyor.

Ayrıntılı görevler `GOREVLER.md`, toplantı notları `toplantilar/` klasöründe.
