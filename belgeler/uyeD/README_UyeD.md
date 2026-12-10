# Üye D Paketi – Viterbi ile CpG Adası Tahmini (Rumeysa Şimşek)

**Grup 10 · MBG403 Biyoinformatik**

## Rol

Üye C'nin HMM parametreleriyle (`results/uyeC/hmm_parametreleri.json`) iki durumlu (ADA_DISI / ADA) HMM'in en olası durum yolunu Viterbi algoritmasıyla bulmak, ardışık ADA durumlarını birleştirip ada olarak BED'e yazmak, çalışma süresini ölçmek.

## Depodaki dosyalar

```
scripts/viterbi_uyeD.py                  ← aşağıdaki her dosyayı bu betik üretir
results/hmm_adalari_basit.bed            ← basit model (tek baz yayılımı)
results/hmm_adalari_gelismis.bed         ← gelişmiş model (dinükleotit yayılımı)
results/uyeD/
├── hmm_adalari_basit.csv / hmm_adalari_gelismis.csv   ← adalar + uzunluk, GC, o/e, CpG
├── viterbi_test.json                    ← doğrulama testleri
├── ozet.json                            ← sayılar, kaba UCSC karşılaştırması, süreler
└── yazilim_surumleri.json
belgeler/uyeD/
├── README_UyeD.md
├── ilerleme_notu_uyeD.md
├── calisma_suresi_notu.md
└── VERI_SOZLUGU_uyeD.md
```

YZ kayıtları depo kökündeki `YZ_GUNLUGU.md` dosyasındadır.

## Çalıştırma (depo kök klasöründen)

```bash
python scripts/viterbi_uyeD.py               # testler + tüm kromozom (~30 sn)
python scripts/viterbi_uyeD.py --sadece-test # yalnızca doğrulama testleri (~8 sn)
```

Gerekenler: Python 3, NumPy, pandas. Testlerden biri geçmezse betik tüm kromozomu çalıştırmadan durur.

## Kısa sonuç (tüm chr21)

| | Basit model | Gelişmiş model |
|---|---|---|
| HMM adası | 3.953 | 4.158 |
| Toplam uzunluk | 2,95 Mb | 2,63 Mb |
| Medyan uzunluk | 408 bp | 298 bp |
| Medyan GC / o/e | %63,4 / 0,37 | %64,4 / 0,50 |
| Yakalanan UCSC adası (446) | 436 | 445 |
| UCSC bazlarının kapsanan oranı | %94,5 | %97,2 |
| HMM bazlarının UCSC içindeki oranı | %11,2 | %12,9 |
| Viterbi süresi | 8,2 sn | 9,3 sn |

Gelişmiş (dinükleotit) model UCSC adalarını daha iyi yakalıyor ve bulduğu adaların o/e değeri daha yüksek. İki model de UCSC'den çok daha fazla ada buluyor; bu adaların çoğu GC'ce zengin ama CpG o/e'si düşük bölgeler (ayrıntı ilerleme notunda). Ayrıntılı değerlendirme Üye E'nindir.
