# Üye görevleri

Veri hazırlığı (Üye A, İrem Yıldırım) tamamlandı; herkesin kullanacağı dosyalar `data/islenmis/` klasöründe hazır. Görevler ödev sayfasındaki rol tanımlarına göre yazılmıştır.

## Herkesin ortak görevi

- **Kendi bölgende QC ve kayan pencere:** `notebooks/UyeA_Veri_Hazirligi_1.ipynb` defterindeki 11f hücresinde `UYE = "UyeA"` satırını kendi harfinle değiştirip çalıştır (200 bp pencere, 50 bp adım).
- **En az bir başka üyenin kodunu incele** ve notunu `toplantilar/` klasörüne ya da GitHub yorumu olarak bırak.
- **YZ kullandıysan** her oturumu `YZ_GUNLUGU.md` dosyasının sonuna ekle: amaç, istem, sonuç, doğrulama.
- **Kendi işini kendi hesabından yükle**; işbirliği notu depodaki katkı geçmişine bakar.
- Üyelerin üreteceği BED dosyaları: `chrom, start, end, name, score`; 0 tabanlı, yarı açık. Hazır UCSC ada BED'leri (`chr21_cpgIslands*.bed`) 4 sütunludur (`score` yok). Bölge FASTA'sındaki konumlara bölgenin başlangıcı eklenerek genom koordinatına geçilir.

| Üye | Bölge | Koordinat (chr21, 0 tabanlı) | UCSC adası | Bölge dosyaları |
|---|---|---|---|---|
| A – İrem Yıldırım | 1 | 0–14.578.925 | 105 | `chr21_bolge1_UyeA.fa.gz`, `chr21_cpgIslands_bolge1_UyeA.bed` |
| B – Eylem Alkın | 2 | 14.578.925–22.596.649 | 8 | `chr21_bolge2_UyeB.fa.gz`, `chr21_cpgIslands_bolge2_UyeB.bed` |
| C – Nida Koşmat | 3 | 22.596.649–30.614.373 | 19 | `chr21_bolge3_UyeC.fa.gz`, `chr21_cpgIslands_bolge3_UyeC.bed` |
| D – Rumeysa Şimşek | 4 | 30.614.373–38.632.127 | 67 | `chr21_bolge4_UyeD.fa.gz`, `chr21_cpgIslands_bolge4_UyeD.bed` |
| E – Seren Özkan | 5 | 38.632.127–46.709.983 | 247 | `chr21_bolge5_UyeE.fa.gz`, `chr21_cpgIslands_bolge5_UyeE.bed` |

## Üye A – İrem Yıldırım: Veri hazırlığı (tamamlandı)

**Görev:** chr21 dizisini ve UCSC CpG adası tablosunu indirip belgelemek, temizlemek, özetlemek ve kromozomu beş üyeye bölmek.

1. hg38 chr21 dizisi ve UCSC `cpgIslandExt` tablosu indirildi; kaynak, sürüm, indirme tarihi ve MD5 kaydedildi.
2. N bölgeleri bulunup BED'e yazıldı; kromozomun baz bileşimi, GC oranı ve CpG o/e değeri özetlendi.
3. Kromozom, N dışı baz sayısı eşit olacak şekilde 5 bölgeye bölündü; her üyeye bölge FASTA'sı ve ada BED'i hazırlandı.
4. Bölge 1'de QC ve 200 bp pencere / 50 bp adımlı kayan pencere analizi yapıldı.
5. Tüm çıktılar bağımsız kontrol betiğiyle doğrulandı.

**Teslim:** `notebooks/UyeA_Veri_Hazirligi_1.ipynb`, `data/islenmis/`, `results/hazirlik/`, `VERI_SOZLUGU.md`, `belgeler/filtre_akis_tablosu.md`, `scripts/bagimsiz_kontrol.py`

## Üye B – Eylem Alkın: Kural tabanlı tarama

**Görev:** Kayan pencere analizi ve ada birleştirme.

1. Tüm kromozomda 200 bp pencere, 50 bp adımla her pencerede GC% ve CpG gözlenen/beklenen oranını hesapla. N içeren pencereleri dışla (`data/islenmis/chr21_N_bolgeleri.bed`).
2. GC% ve o/e izlerini çiz; bilinen birkaç UCSC adasının çevresi için ayrıca grafik üret (`data/islenmis/chr21_cpgIslands.bed`).
3. GC > %50 ve o/e > 0,6 koşulunu sağlayan ardışık pencereleri birleştir; uzunluğu en az 200 bp olanları tut.
4. Sonucu genom koordinatında BED olarak yaz.

**Girdi:** `data/ham/chr21.fa.gz`, `data/islenmis/chr21_N_bolgeleri.bed`, `data/islenmis/chr21_cpgIslands.bed`
**Teslim:** `results/kural_tabanli_adalar.bed`, kayan pencere grafikleri
**Not:** UCSC adaları tekrarları maskelenmiş diziden hesaplanır; ham dizideki (`data/ham/chr21.fa.gz`) küçük harfler tekrarlardır. Bölge FASTA'ları büyük harfe çevrildiği için tekrar bilgisi yalnızca ham dizide vardır. Taramayı hem maskesiz dizide hem de küçük harfler N yapılmış dizide çalıştırıp ikisini karşılaştırmak, ödevin "UCSC izi mutlak doğru mu?" sorusu için iyi bir bulgu olur. 10,9–13,0 Mb arası modellenmiş sentromer dizisidir; buradaki adayları ayrı göster.

## Üye C – Nida Koşmat: HMM parametreleri

**Görev:** İki durumlu (ada / ada dışı) HMM'in geçiş ve yayılım olasılıklarını sayımla tahmin etmek (denetimli öğrenme).

1. UCSC adalarını etiket olarak kullan: ada içindeki bazlar "ada", dışındakiler "ada dışı". N bazlarını sayıma katma.
2. **Geçiş olasılıkları:** ada→ada, ada→dışı, dışı→ada, dışı→dışı geçişlerini say ve olasılığa çevir.
3. **Yayılım olasılıkları – basit sürüm:** her durumda A, C, G, T sıklığı.
4. **Yayılım olasılıkları – gelişmiş sürüm:** her durumda bir önceki baza koşullu dinükleotit olasılıkları (4×4 tablo); CpG'yi yakalayan sürüm budur.
5. Sıfır sayımlar için küçük bir sözde sayım (pseudocount) ekle ve gerekçesini yaz.

**Girdi:** `data/ham/chr21.fa.gz`, `data/islenmis/chr21_cpgIslands.bed`, `data/islenmis/chr21_N_bolgeleri.bed`
**Teslim:** parametre tablosu (`results/hmm_parametreleri.csv` ya da `.json`) ve tahminin gerekçesi
**Not:** Rumeysa (D) bu tabloyu bekliyor; tablo biçimini onunla birlikte belirleyin.

## Üye D – Rumeysa Şimşek: Viterbi

**Görev:** Viterbi kodu, hız iyileştirmesi ve BED çıktısı.

1. Log-olasılıklarla çalışan Viterbi algoritmasını yaz (çarpımlar yerine toplamlar; çok küçük sayılarda taşmayı önler).
2. Kodu önce elle hesaplanabilecek kısa bir test dizisinde doğrula; C'nin tablosu gelene kadar deneme parametreleriyle çalışabilirsin.
3. C'nin parametreleriyle tüm kromozomda çalıştır; N bloklarında modeli durdurup yeniden başlat.
4. Ardışık "ada" durumlarını tek ada olarak birleştirip genom koordinatında BED'e yaz.
5. Çalışma süresini ölç; NumPy ile vektörleştirme gibi hız iyileştirmelerini not et.

**Girdi:** `data/ham/chr21.fa.gz`, `data/islenmis/chr21_N_bolgeleri.bed`, C'nin parametre tablosu
**Teslim:** `results/hmm_adalari_basit.bed`, `results/hmm_adalari_gelismis.bed`, çalışma süresi notu

## Üye E – Seren Özkan: Değerlendirme ve biyolojik bağlam

**Görev:** bedtools analizi, TSS analizi ve genom tarayıcısı izi.

1. **Değerlendirme:** B'nin ve D'nin BED'lerini UCSC adalarıyla `bedtools intersect` ve `bedtools jaccard` kullanarak baz ve ada düzeyinde karşılaştır; duyarlılık ve kesinliği hesapla.
2. **Duyarlılık tablosu:** pencere boyu ve eşikler değiştiğinde sonuçların nasıl değiştiğini tabloya dök (B ile birlikte).
3. **TSS verisi:** chr21 gen/transkript koordinatlarını UCSC Table Browser ya da GENCODE'dan indir; kaynağını, sürümünü, indirme tarihini ve MD5'ini `README.md` ve `VERI_SOZLUGU.md` dosyalarına ekle.
4. **TSS–ada örtüşmesi:** TSS'lerin yüzde kaçının bir adayla örtüştüğünü bul; `bedtools shuffle` ile rastgele beklentiyle karşılaştır (N bloklarını `-excl` ile dışla).
5. Ada uzunluk dağılımını çıkar; UCSC Genome Browser'da kendi BED'lerimizi özel iz olarak yükleyip ekran görüntüsü al.

**Girdi:** `data/islenmis/chr21_cpgIslands.bed`, `data/islenmis/chr21_N_bolgeleri.bed`, B'nin ve D'nin BED'leri, TSS verisi
**Teslim:** değerlendirme tablosu, TSS–ada örtüşme analizi, UCSC ekran görüntüsü
**Not:** Bölgeler arasında ada sayısı çok farklı (Bölge 2'de 8, Bölge 5'te 247). Duyarlılık ve kesinliği bölge bölge değil, tüm kromozom üzerinde hesaplamak gerekir.

## İş sırası ve takvim

```
A (bitti) ──► B: kural tabanlı tarama ─────────────┐
          ├─► C: parametreler ──► D: Viterbi ──────┼─► E: değerlendirme
          └─► E: TSS verisi ve analizi ────────────┘
```

| Tarih | Beklenen |
|---|---|
| 18.12.2026 | Taslak sonuçlar: tüm temel şekiller hazır |
| 24.12.2026, 23:59 | Teslim: PDF rapor, GitHub deposu, sunum dosyası; akran değerlendirme formu |
| 25.12.2026 | Sunum: 10 dk + 5 dk soru-cevap; her üye söz alır |
