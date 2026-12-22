# Veri sözlüğü – Üye E

Koordinatlar 0 tabanlı, yarı açık (BED). Ondalık ayırıcı dosyalarda nokta.

## `results/uyeE/degerlendirme_tablosu.csv`

| Sütun | Açıklama |
|---|---|
| `yontem`, `aciklama` | Yöntemin kısa adı ve açıklaması |
| `ada_sayisi`, `toplam_bp` | Yöntemin ada sayısı ve adaların kapladığı baz |
| `baz_TP`, `baz_FP`, `baz_FN` | UCSC ile ortak, yalnız yöntemde, yalnız UCSC'de olan baz sayısı |
| `baz_duyarlilik`, `baz_kesinlik`, `baz_F1` | TP/(TP+FN), TP/(TP+FP), harmonik ortalama |
| `jaccard` | TP / (TP+FP+FN) |
| `ucsc_yakalanan_ada` | En az 1 bazı yakalanan UCSC adası |
| `ucsc_yarisi_kapsanan_ada` | Bazlarının en az yarısı yakalanan UCSC adası |
| `ada_duyarlilik` | `ucsc_yakalanan_ada` / 446 |
| `ucsc_ile_ortusen_ada` | En az 1 baz UCSC ile örtüşen yöntem adası |
| `ada_kesinlik`, `ada_F1` | `ucsc_ile_ortusen_ada` / `ada_sayisi`, harmonik ortalama |

## `results/uyeE/esik_duyarlilik_tablosu.csv`

| Sütun | Açıklama |
|---|---|
| `tarama` | `maskesiz` ya da `maskeli` (küçük harfli tekrar bazları N) |
| `ayar` | Değiştirilen parametre |
| `pencere`, `adim`, `gc_esik`, `oe_esik`, `min_uzunluk` | Kullanılan parametreler (GC yüzde olarak) |
| `ada_sayisi` … `jaccard` | Yukarıdaki tabloyla aynı anlamda |

## `results/uyeE/uzunluk_ozeti.csv`

`yontem, ada, min, Q1, medyan, Q3, max, ortalama, ge200, ge500`: ada uzunluğu özetleri (bp). `ge200` ve `ge500`, 200 ve 500 bp'den uzun ada sayısıdır.

## `results/uyeE/tss_ada_ortusmesi.csv`

| Sütun | Açıklama |
|---|---|
| `tss_ada_icinde_orani` | Bir adanın içine düşen TSS oranı (N içindeki TSS'ler hariç) |
| `rastgele_ortalama`, `rastgele_sd` | Adalar 1.000 kez rastgele yerleştirildiğinde aynı oranın ortalaması ve sapması |
| `kat_zenginlesme` | Gözlenen / rastgele ortalama |
| `p_empirik` | (1 + rastgele ≥ gözlenen sayısı) / 1.001 |
| `tss_1kb_icindeki_ada_orani` | En yakın TSS'ye uzaklığı ≤ 1.000 bp olan ada oranı |
| `medyan_tss_uzakligi_bp` | Adaların en yakın TSS'ye medyan uzaklığı (TSS ada içindeyse 0) |

## `data/islenmis/chr21_TSS.bed`

577 satır, başlık yok. Sütunlar `chrom, start, end, gen, skor, strand`:
- Her satır bir farklı TSS'dir (1 bp).
- `skor`, o konumdan başlayan transkript sayısıdır.
- `gen`, o konumdaki ilk transkriptin gen adıdır.

Kaynak UCSC `ncbiRefSeqCurated` (hg38). TSS, + iplikte `txStart`, − iplikte `txEnd − 1` olarak alındı.

## `data/ham/TSS_INDIRME_BILGISI.json`

`kaynak, url, iz, genom, kromozom, ucsc_veri_tarihi, indirme_tarihi, transkript_sayisi, ham_json_sha256, ham_json_karakter, turetilen_dosya, turetilen_satir, turetilen_gen, turetilen_md5, not`

## `results/uyeE/ucsc_ozel_iz.bed`

UCSC Genome Browser özel iz dosyası. Bir `browser position` satırı ve her yöntem için bir `track` satırıyla başlayan dört bölümden oluşur. Satırlar `chrom, start, end, ad` biçimindedir.

## `results/hazirlik/bolge5_UyeE_*`

Defterin 11f hücresinin bölge 5 çıktıları. Sütunlar ana `VERI_SOZLUGU.md` dosyasında bölge 1 ve 2 için anlatıldığı gibidir.
