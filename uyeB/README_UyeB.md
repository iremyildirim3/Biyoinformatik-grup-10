# Üye B Paketi – Kural Tabanlı CpG Adası Taraması

**Grup 10 · MBG403 Biyoinformatik · Üye B: Eylem Alkın · Ara kontrol 06.12.2026**

## İçerik

```
UyeB_paket/
├── README_UyeB.md
├── belgeler_uyeB/
│   ├── ilerleme_notu_uyeB.md          ← ara kontrol ilerleme notu
│   ├── YZ_GUNLUGU_ekleme_uyeB.md      ← depodaki YZ_GUNLUGU.md'nin sonuna eklenecek
│   ├── VERI_SOZLUGU_uyeB.md
│   └── filtre_akis_kural.md
├── betikler/
│   └── kural_tabanli_tarama_uyeB.py   ← results/uyeB/ içindeki her dosyayı bu betik üretir
├── results/uyeB/
│   ├── kural_adalari_bolge2.bed
│   ├── kural_adalari_bolge2.csv
│   ├── ucsc_karsilastirma.json
│   ├── pencere_istatistik.csv
│   ├── sekil_kayan_pencere_ucsc_cevresi.png
│   ├── sekil_ada_uzunluk_dagilimi.png
│   ├── ozet.json
│   └── yazilim_surumleri.json
└── data_ornek/
    ├── chr21_cpgIslands_bolge2_UyeB.bed
    └── chr21_bolgeler_5.bed
```

## Nasıl çalıştırılır

Betik grubun depo kök klasöründen çalıştırılır; girdiler depodaki `data/` klasöründen okunur:

```bash
python betikler/kural_tabanli_tarama_uyeB.py
```

Varsayılan girdiler:

| Girdi | Dosya |
|---|---|
| Bölge dizisi | `data/islenmis/chr21_bolge2_UyeB.fa.gz` |
| UCSC adaları | `data/islenmis/chr21_cpgIslands_bolge2_UyeB.bed` |
| Tekrar oranı için ham dizi | `data/ham/chr21.fa.gz` (küçük harfler tekrarlardır; bölge FASTA'ları büyük harfe çevrilmiştir) |

Gerekenler: Python 3, NumPy, pandas, Matplotlib. Biopython ve bedtools gerekmez; UCSC karşılaştırması betik içinde yapılır.

## Kısa sonuç

| Metrik | Değer |
|--------|-------|
| Bölge | chr21:14.578.925–22.596.649 (8.017.724 bp, N yok) |
| Pencere (200 bp / 50 bp) | 160.351 |
| Aday pencere (GC > %50 ve o/e > 0,6) | 1.358 |
| Kural tabanlı ada (≥ 200 bp) | **420** |
| UCSC adası (bölge) | 8 |
| UCSC adası yakalanan | 8/8 |
| Baz düzeyinde duyarlılık / kesinlik | 0,998 / 0,059 |
| Jaccard | 0,059 |
| Medyan / en uzun ada | 300 bp / 1.900 bp |
| Ada bazlarında tekrar oranı | %83,1 (420 adanın 399'u çoğunlukla tekrar) |

Kural yöntemi tekrar dizilerini maskelemeden çalıştığı için UCSC'ye göre çok daha fazla ada bulur. Ham dizideki küçük harflere göre bulunan adaların büyük çoğunluğu tekrar bölgesindedir; UCSC `cpgIslandExt` ise tekrarları maskelenmiş diziden hesaplanır.

## Ortak BED şeması

`chrom  start  end  name  score` · 0 tabanlı, yarı açık. `score` = o/e × 500 (en fazla 1000).
