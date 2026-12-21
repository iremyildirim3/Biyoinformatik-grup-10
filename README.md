# CpG Adaları Avı: İnsan 21. Kromozomunda Kural Tabanlı Tarama ve Gizli Markov Modeli

MBG403 Biyoinformatik · 2026–2027 Güz · Sivas Cumhuriyet Üniversitesi · **Grup 10**

İnsan 21. kromozomunda (hg38) CpG adalarını iki yolla buluyoruz: Gardiner-Garden ve Frommer ölçütlerini kayan pencereyle uygulayan kural tabanlı bir tarama ve iki durumlu (ada / ada dışı) bir gizli Markov modeli. Sonuçlar UCSC `cpgIslandExt` iziyle karşılaştırılacak ve adaların TSS'lerle ilişkisi incelenecek.

## Ara kontrol (06.12.2026)

| İstenen | Dosya |
|---|---|
| Bir sayfalık ilerleme notu | [ilerleme_notu.pdf](belgeler/ilerleme_notu.pdf) · [ilerleme_notu.md](belgeler/ilerleme_notu.md) |
| Ham verinin indirilip belgelenmesi | [ham_veri_belgesi.pdf](belgeler/ham_veri_belgesi.pdf) · [ham_veri_belgesi.md](belgeler/ham_veri_belgesi.md) · [indirme kaydı (dizi)](data/ham/INDIRME_BILGISI.json) · [indirme kaydı (CpG tablosu)](data/ham/CPG_INDIRME_BILGISI.json) |
| Temizleme | [veri hazırlığı defteri](notebooks/UyeA_Veri_Hazirligi_1.ipynb) · [işlenmiş veri](data/islenmis/) |
| Filtre akış tablosu | [filtre_akis_tablosu.md](belgeler/filtre_akis_tablosu.md) · [csv](results/hazirlik/filtre_akis_tablosu.csv) |
| Veri sözlüğü | [VERI_SOZLUGU.md](VERI_SOZLUGU.md) |
| İlk grafikler | [Şekil 1](results/hazirlik/sekil1_chr21_genel_iz.png) · [Şekil 2](results/hazirlik/sekil2_bolge_bilesimi.png) · [Şekil 3](results/hazirlik/sekil3_dinukleotit_oe.png) · [Şekil 4](results/hazirlik/sekil4_cpg_ada_dagilimlari.png) · [Şekil 5](results/hazirlik/sekil5_cpg_ada_konumlari.png) · [Şekil 6](results/hazirlik/sekil6_bolge_cpg_yogunlugu.png) · [Şekil 7](results/hazirlik/sekil7_bolge1_UyeA_kayan_pencere.png) · [Şekil 8](results/hazirlik/sekil8_bolge1_UyeA_bilinen_adalar.png) · [tüm şekiller](results/hazirlik/) |
| Toplantı notları | [21.11](toplantilar/2026-11-21.md) · [05.12](toplantilar/2026-12-05.md) · [06.12](toplantilar/2026-12-06.md) |
| YZ günlüğü | [YZ_GUNLUGU.md](YZ_GUNLUGU.md) |

## Üyeler ve roller

| Üye | Ad soyad | Rol | Teslim |
|---|---|---|---|
| A | İrem Yıldırım | Veri hazırlığı | chr21 bileşim özeti, veri sözlüğü, filtre akış tablosu |
| B | Eylem Alkın | Kural tabanlı tarama | Kural tabanlı ada listesi (BED), kayan pencere grafikleri |
| C | Nida Koşmat | HMM parametreleri | Parametre tablosu ve tahminin gerekçesi |
| D | Rumeysa Şimşek | Viterbi | HMM ada listesi (BED), çalışma süresi notu |
| E | Seren Özkan | Değerlendirme ve bağlam | Değerlendirme tablosu, TSS–ada örtüşmesi, UCSC ekran görüntüsü |

Her üyenin ayrıntılı görevi, girdi ve teslim dosyaları: [GOREVLER.md](GOREVLER.md)

## Durum

| Tarih | Aşama | Durum |
|---|---|---|
| 06.12.2026 | Ara kontrol | Ham veri indirildi ve belgelendi, temizleme bitti, filtre akış tablosu, veri sözlüğü ve ilk grafikler hazır ([ilerleme notu](belgeler/ilerleme_notu.md), [ham veri belgesi](belgeler/ham_veri_belgesi.md)) |
| 18.12.2026 | Taslak sonuçlar | – |
| 24.12.2026 | Teslim | – |

Çalışma **tüm kromozom 21** üzerinde yapılıyor; 10 Mb'lık bölgeye inilmedi.

## Depo yapısı

```
README.md                 bu dosya
GOREVLER.md               üyelerin görevleri, girdi ve teslim dosyaları
VERI_SOZLUGU.md           her dosyanın kaynağı, sütunları ve koordinat sistemi
YZ_GUNLUGU.md             yapay zekâ oturumlarının kaydı
data/ham/                 indirildiği haliyle ham veri (değiştirilmez) ve indirme kayıtları
data/islenmis/            N maskesi, 5 bölge (BED + FASTA), CpG adası BED'leri
notebooks/                Colab defterleri
scripts/                  üyelerin analiz betikleri ve bağımsız kontrol betiği
results/hazirlik/         veri hazırlığı tabloları ve şekilleri
results/uyeB/             kural tabanlı tarama ayrıntıları (Üye B); tüm chr21 adaları: results/kural_tabanli_adalar.bed
results/uyeC/             HMM parametreleri (Üye C)
results/uyeD/             Viterbi ayrıntıları (Üye D); HMM adaları: results/hmm_adalari_basit.bed, results/hmm_adalari_gelismis.bed
belgeler/                 ilerleme notu (md + pdf), ham veri belgesi (md + pdf), filtre akış tablosu; üyelerin belgeleri alt klasörlerde (belgeler/uyeB/, belgeler/uyeC/, belgeler/uyeD/)
toplantilar/              toplantı notları (YYYY-AA-GG.md)
```

## Veri kaynakları

| Veri | Kaynak | Sürüm | İlk indirme (UTC) | MD5 |
|---|---|---|---|---|
| Kromozom 21 dizisi | [UCSC `chr21.fa.gz`](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr21.fa.gz) | hg38 (GRCh38) | 2026-12-05 18:35 | `184df2bd9b812b6e6b6da16c6021369e` |
| CpG adası referansı | [UCSC `cpgIslandExt.txt.gz`](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cpgIslandExt.txt.gz) | hg38 `cpgIslandExt` | 2026-12-05 20:06 | `17da03fd8be6e33d2c09228df677a0f8` |
| TSS koordinatları | UCSC Table Browser veya GENCODE | – | henüz indirilmedi (Üye E) | – |

Tüm koordinatlar 0 tabanlı ve yarı açıktır (`[start, end)`), BED standardındadır.

## Veri hazırlığı özeti

| Adım | Kalan baz | Kalan (%) |
|---|---|---|
| Ham FASTA | 46.709.983 | 100,00 |
| N bazları maskelendi (52 blok, 6.621.364 bp) | 40.088.619 | 85,82 |
| 5 bölgeye bölündü (kayıp yok) | 40.088.619 | 85,82 |

| Bölge | Üye | Koordinat | GC (%) | CpG o/e | UCSC adası |
|---|---|---|---|---|---|
| 1 | A (İrem) | 0–14.578.925 | 40,67 | 0,327 | 105 |
| 2 | B (Eylem) | 14.578.925–22.596.649 | 36,05 | 0,207 | 8 |
| 3 | C (Nida) | 22.596.649–30.614.373 | 36,97 | 0,210 | 19 |
| 4 | D (Rumeysa) | 30.614.373–38.632.127 | 42,97 | 0,256 | 67 |
| 5 | E (Seren) | 38.632.127–46.709.983 | 48,02 | 0,319 | 247 |

Her bölge yaklaşık 8,02 Mb analiz edilebilir baz içerir. Her üye kendi bölgesinin dosyalarını kullanır:

- `data/islenmis/chr21_bolgeX_UyeY.fa.gz` – bölge dizisi (başlıkta genom koordinatı)
- `data/islenmis/chr21_cpgIslands_bolgeX_UyeY.bed` – bölgedeki UCSC adaları
- `data/islenmis/chr21_N_bolgeleri.bed` – dışarıda bırakılacak N blokları

Bölge FASTA'sındaki konumlar bölgenin başından sayılır; genom koordinatı için bölgenin başlangıcı eklenir.

## Nasıl çalıştırılır

1. `notebooks/UyeA_Veri_Hazirligi_1.ipynb` defterini Google Colab'da açın.
2. **Çalışma zamanı → Tümünü çalıştır.** Defter ham verileri UCSC'den indirir, MD5'lerini ilk indirmeyle karşılaştırır ve tüm çıktıları üretir.
3. Kendi bölgenizde QC ve kayan pencere için 11f hücresindeki `UYE = "UyeA"` satırını kendi harfinizle değiştirin.

Bağımsız kontrol (defterin kodunu kullanmadan tüm çıktıları yeniden hesaplar):

```bash
python scripts/bagimsiz_kontrol.py .
```

## Kullanılan yazılım

Python 3.13.18, NumPy 2.4.6, pandas 2.2.3, Matplotlib 3.10.0 (Google Colab).

## Yapay zekâ kullanımı

Kod yazımında yapay zekâ kullanıldı; her oturum [YZ_GUNLUGU.md](YZ_GUNLUGU.md) dosyasında amaç, istem, sonuç ve doğrulama yöntemiyle kayıtlıdır. Rapordaki her sayı ve şekil grubun kendi çalıştırdığı koddan gelir.
