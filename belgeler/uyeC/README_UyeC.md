# Üye C Paketi – HMM Parametre Tahmini (Nida Koşmat)

**Grup 10 · MBG403 Biyoinformatik · Ara kontrol 06.12.2026**

## Rol

Denetimli HMM parametre tahmini: UCSC adalarını doğru etiket kabul edip başlangıç, geçiş ve yayılım (basit + dinükleotit) olasılıklarını sayımla hesaplamak. Parametreler Üye D'nin (Rümeysa Şimşek) Viterbi koduna girdi olur.

## İçerik

Dosyalar depodaki yerlerindedir. YZ kayıtları depo kökündeki `YZ_GUNLUGU.md` dosyasındadır.

```
scripts/hmm_parametre_tahmini_uyeC.py      ← results/uyeC/ içindeki her dosyayı bu betik üretir
results/uyeC/
├── hmm_parametreleri.json                 ← Viterbi (Üye D) için tam parametre seti + ham sayımlar
├── gecis_sayimlari.csv / gecis_olasiliklari.csv
├── emisyon_basit_sayim.csv / emisyon_basit.csv
├── emisyon_dinukleotit.csv
├── bolge_karsilastirma.json               ← Bölge 3'ten kestirilseydi parametreler ne olurdu
├── ozet.json
└── yazilim_surumleri.json
belgeler/uyeC/
├── README_UyeC.md
├── ilerleme_notu_uyeC.md
├── VERI_SOZLUGU_uyeC.md
└── filtre_akis_parametre.md
```

## Çalıştırma (depo kök klasöründen)

```bash
python scripts/hmm_parametre_tahmini_uyeC.py
```

Girdiler: `data/ham/chr21.fa.gz`, `data/islenmis/chr21_cpgIslands.bed`, `data/islenmis/chr21_bolgeler_5.bed`. Gerekenler: Python 3, NumPy, pandas (Biopython gerekmez). Süre: ~10 saniye.

## Kısa sonuç (tüm chr21)

| Metrik | Değer |
|--------|-------|
| A/C/G/T bazı (N hariç) | 40.088.619 |
| UCSC adası | 446 |
| ADA bazı | 348.484 (%0,87) |
| Pseudocount | 1 |
| GC (basit yayılım) | DISI %40,7 · ADA %69,5 |
| P(G \| C) | DISI 0,053 · ADA 0,294 (≈ 5,6 kat) |
| DISI → ADA / ADA → DISI | 1,12 × 10⁻⁵ / 1,28 × 10⁻³ |

Dinükleotit yayılım CpG sinyalini yakalar; basit yayılım yalnızca GC zenginliğini görür.
